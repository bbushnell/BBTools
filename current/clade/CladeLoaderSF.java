package clade;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import bin.AdjustEntropy;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import prok.GeneCaller;
import bin.GeneTools;
import shared.Shared;
import shared.Tools;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Read;
import structures.ListNum;
import template.Accumulator;
import template.ThreadWaiter;
import tracker.EntropyTracker;

/**
 * Loads a single file using multiple threads sharing one Streamer.
 * Designed for large single-file inputs (e.g., large genome assemblies or bins)
 * where multithreading within a single file provides speedup.
 * In non-perContig mode, each thread accumulates k-mer counts into a private
 * partial Clade; results are merged after all threads complete.
 * In perContig mode, each thread produces individual Clades per sequence;
 * results are collected and sorted by numericID to preserve input order.
 *
 * @author Chloe
 * @date February 23, 2026
 */
public class CladeLoaderSF extends CladeObject implements Accumulator<CladeLoaderSF.ProcessThread> {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Default constructor. Loads entropy model if needed.
	 */
	public CladeLoaderSF() {
		if(AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150) {
			AdjustEntropy.load(4, 150);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Load clades from a single file using multiple threads.
	 * For clade-format files, delegates to CladeLoaderMF.loadCladesFromClade().
	 * For non-perContig mode, all reads are merged into one Clade.
	 * For perContig mode, returns one Clade per sequence, in input order.
	 * @param fname File to load
	 * @param perContig Whether to treat each contig as a separate clade
	 * @param minContig Minimum contig length to process
	 * @param maxReads Maximum reads to process (-1 means no limit)
	 * @param finish Whether to call finish() on completed Clades
	 * @return List of Clades loaded from the file
	 */
	public ArrayList<Clade> loadFile(String fname, boolean perContig,
			int minContig, long maxReads, boolean finish) {
		return loadFile(fname, perContig, minContig, maxReads, finish, Shared.threads());
	}

	public ArrayList<Clade> loadFile(String fname, boolean perContig,
			int minContig, long maxReads, boolean finish, int maxThreads) {
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, false);
		if(ff.clade()) {
			return CladeLoaderMF.loadCladesFromClade(ff, maxReads);
		}
		ArrayList<Clade> result=spawnThreads(ff, perContig, minContig, maxReads, finish, maxThreads);
		return result;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Opens a Streamer for the file, spawns threads to process it,
	 * then merges results.
	 */
	private ArrayList<Clade> spawnThreads(FileFormat ff, boolean perContig,
			int minContig, long maxReads, boolean finish, int maxThreads) {

		Streamer cris=StreamerFactory.getReadInputStream(maxReads, true, ff, null, -1);
		cris.start();

		final int threads=Tools.min(Shared.threads(), maxThreads);
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++) {
			alpt.add(new ProcessThread(cris, i, perContig, minContig, finish));
		}

		boolean success=ThreadWaiter.startAndWait(alpt, this);
		errorState|=!success;//correct |= (accumulates errors); NOT the errorState&=!success bug swept in prok/2ba43793. accumulate() L154 also uses |=. Clean.
		ReadWrite.closeStream(cris);

		ArrayList<Clade> result=new ArrayList<Clade>();

		if(!perContig) {
			//Merge all partial Clades into one.
			//Manual merge bypasses the taxID>0 assertion in Clade.add(Clade),
			//which is designed for merging known-organism Clades.
			Clade merged=new Clade(-1, -1, ff.simpleName());
			ArrayList<Clade.SsuCopy> copies=new ArrayList<>();
			for(ProcessThread pt : alpt) {
				Clade partial=pt.partialClade;
				if(partial.bases==0) {continue;}
				Tools.add(merged.counts, partial.counts);
				if(merged.bases+partial.bases>0) {
					merged.entropy=(merged.entropy*merged.bases+partial.entropy*partial.bases)
							/(float)(merged.bases+partial.bases);
				}
				merged.incrementBases(partial.bases);
				merged.contigs+=partial.contigs;
				merged.addDDL(partial.ddl);
				if(pt.ssuCopies!=null) {copies.addAll(pt.ssuCopies);}
			}
			// Restore input order before choosing a primary and assigning copy ordinals.
			copies.sort(Comparator.comparingLong((Clade.SsuCopy copy) -> copy.contigOrdinal)
					.thenComparingInt(copy -> copy.featureOrdinal));
			merged.addSsuCopies(copies);
			if(finish && merged.bases>0) {merged.finish();}//bases>0 skips truly-empty merges, but does NOT catch all-N (Clade.add counts N into bases) -- the zero-3mer NaN is guarded at the source now (Clade#002 in toFrequencies).
			if(merged.bases>0) {result.add(merged);}
		} else {
			//Collect per-contig Clades from all threads and sort by numericID
			//to restore input order.
			ArrayList<long[]> entries=new ArrayList<long[]>(); // {numericID, threadIdx, cladeIdx}
			for(int t=0; t<alpt.size(); t++) {
				ProcessThread pt=alpt.get(t);
				for(int j=0; j<pt.perContigClades.size(); j++) {
					entries.add(new long[]{pt.numericIDs.get(j), t, j});
				}
			}
			entries.sort((a, b) -> Long.compare(a[0], b[0]));
			for(long[] entry : entries) {
				result.add(alpt.get((int)entry[1]).perContigClades.get((int)entry[2]));
			}
		}

		return result;
	}

	/**
	 * Accumulate statistics from a completed ProcessThread.
	 */
	@Override
	public final void accumulate(ProcessThread pt) {
		synchronized(pt) {
			readsProcessed+=pt.readsProcessedT;
			basesProcessed+=pt.basesProcessedT;
			errorState|=(!pt.success);
		}
	}

	/**
	 * Check if processing was successful.
	 */
	@Override
	public final boolean success() {return !errorState;}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Thread that reads batches from a shared Streamer.
	 * In non-perContig mode, accumulates reads into a private partial Clade.
	 * In perContig mode, creates one Clade per sequence and tracks numericIDs.
	 */
	static class ProcessThread extends Thread {

		ProcessThread(Streamer cris_, int tid_,
				boolean perContig_, int minContig_, boolean finish_) {
			cris=cris_;
			tid=tid_;
			perContig=perContig_;
			minContig=minContig_;
			finish=finish_;
		}

		@Override
		public void run() {
			runInner();
		}
		
		public void runInner() {
			partialClade=new Clade(-1, -1, "partial_"+tid);
			et=(calcCladeEntropy ? new EntropyTracker(entropyK, entropyWindow, false) : null);
			final GeneCaller caller=(Clade.callSSU ? GeneTools.makeGeneCaller() : null);
			ListNum<Read> ln=cris.nextList();
			while(ln!=null && ln.size()>0) {
				for(Read r : ln) {
					if(r.bases==null || r.bases.length<minContig) {continue;}
					if(!perContig) {
						partialClade.add(r.bases, et);
						ssuCopies=Clade.collectSsuCopies(r, caller, ssuCopies);
					} else {
						int taxID=CladeObject.resolveTaxID(r.id);
						Clade c=new Clade(taxID<1 ? -1 : taxID, -1, r.id);
						c.add(r, et, caller);
						//NOTE [clade/Clade#002]: perContig finish() with no zero-3mer guard. An all-N contig (length>=minContig) has bases>0 (Clade.add counts N into bases) but zero 3-mers. SAFE NOW: Clade#002 fixed at source (toFrequencies guards sum==0; ABSCOMP default already safe via Vector.compensate). bases>0 guards do NOT catch all-N -- the fix had to be in toFrequencies.
						if(finish) {c.finish();}
						perContigClades.add(c);
						numericIDs.add(r.numericID);
					}
					readsProcessedT++;
					basesProcessedT+=r.bases.length;
				}
				ln=cris.nextList();
			}
			success=true;
		}

		/** Number of reads processed by this thread */
		long readsProcessedT=0;
		/** Number of bases processed by this thread */
		long basesProcessedT=0;
		/** True only if this thread completed successfully */
		boolean success=false;

		/** Partial Clade accumulating k-mer counts in non-perContig mode */
		Clade partialClade;
		ArrayList<Clade.SsuCopy> ssuCopies;
		/** Per-contig Clades produced in perContig mode */
		final ArrayList<Clade> perContigClades=new ArrayList<Clade>();
		/** numericIDs parallel to perContigClades, for sorting into input order */
		final ArrayList<Long> numericIDs=new ArrayList<Long>();

		/** Shared input stream - Streamer is thread-safe */
		private final Streamer cris;
		/** Thread ID */
		final int tid;
		private final boolean perContig;
		private final int minContig;
		private final boolean finish;
		/** Per-thread entropy tracker - not thread-safe, must not be shared */
		private EntropyTracker et;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Number of reads processed */
	public long readsProcessed=0;
	/** Number of bases processed */
	public long basesProcessed=0;
	/** True if an error was encountered */
	public boolean errorState=false;

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public final ReadWriteLock rwlock() {return rwlock;}
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();

}
