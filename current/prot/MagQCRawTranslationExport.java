package prot;

import java.io.IOException;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import prok.GeneSequenceMetrics;
import structures.ByteBuilder;

/** Streams exact final CallGenes CDS translations for an external fixed-family counterfactual.
 * The export writes those translations in bin order.
 * @author Nilou */
public final class MagQCRawTranslationExport implements AutoCloseable{

	public MagQCRawTranslationExport(final FileFormat ffout, final FileFormat ffsummary,
			final ByteBuilder provenance, final int bins){
		this(ffout, ffsummary, provenance, bins, false);
	}

	/** Optional CDS metrics require raw DNA at the same final-translation callback.
	 * That callback supplies the CDS used for the translation.
	 */
	public MagQCRawTranslationExport(final FileFormat ffout, final FileFormat ffsummary,
			final ByteBuilder provenance, final int bins, final boolean metrics){
		if(ffout==null || ffsummary==null || !ffout.canWrite() || !ffsummary.canWrite()
				|| !ffout.ordered() || provenance==null || bins<0){
			throw new IllegalArgumentException("Raw translation export requires ordered raw rows, a writable summary, and caller provenance");
		}
		ByteStreamWriter writer_=null, summary_=null;
		try{
			summary_=new ByteStreamWriter(ffsummary);
			writer_=new ByteStreamWriter(ffout);
			final ByteBuilder header=new ByteBuilder(4096);
			header.append(metrics ? "#schema_version\tmagqc_raw_translations_v2\n" : "#schema_version\tmagqc_raw_translations_v1\n");
			header.append("#translation_source\tCallGenes.translate output accepted by ProteinSequence before baseline assignment\n");
			header.append("#raw_aa\tASCII amino acids before ProteinSequence removes one conventional terminal stop\n");
			header.append("#normalized_aa_length\tProteinSequence length used by MagQCExpandedAssignment\n");
			header.append("#escape\tbin_id and query_id use MagQCReplayText percent escaping; raw_aa is the exact CallGenes byte field\n");
			if(metrics){header.append("#gene_metrics\tGC valid-base fraction; HH/CAGA raw KmerTracker dimers; inclusive CDS span including stop; GC NA if no valid bases\n");}
			header.append("#columns\tbin_id\tquery_id\tnormalized_aa_length\traw_aa");
			if(metrics){header.append("\tgc\thh\tcaga");}
			header.nl();
			writer_.forcePrint(header.toBytes());
			writer_.start();
			final ByteBuilder summaryHeader_=new ByteBuilder(4096);
			summaryHeader_.append("#schema_version\tmagqc_raw_translation_summary_v1\n");
			summaryHeader_.append(provenance);
			if(metrics){summaryHeader_.append("#gene_metrics\tgene_cds_raw_dimers_v1\n");}
			memberMetrics=metrics;
			expectedBins=bins; summary=summary_; writer=writer_; summaryHeader=summaryHeader_;
			pending=new Pending[bins];
		}catch(Throwable failure){
			closePartial(writer_, failure);
			closePartial(summary_, failure);
			throw failure;
		}
	}

	/** Creates one worker-local sink for a single input assembly.
	 * Call {@link Sink#finish()} to submit its ordered job, even if the assembly has no rows.
	 */
	public Sink sink(final String binId, final long jobID){return new Sink(this, binId, jobID);}
	/** The owner joins the producers, then calls this once to finish the writer and summary. */
	@Override public void close() throws IOException{
		RuntimeException failure=null;
		IOException validation=null;
		boolean failed=false;
		synchronized(this){
			closed=true;
			// JCL-010: a missing ordered ID leaves a buffered suffix the writer never received.
			// Drop it so the writer sees only the contiguous prefix it was fed. The bins!=expectedBins
			// check below is the missing-bin diagnostic. notifyAll wakes any producer backpressured in write().
			if(bins!=expectedBins){
				for(int i=nextID; i<pending.length; i++){pending[i]=null;}
				pendingCount=0;
			}
			this.notifyAll();
		}
		try{failed|=writer.poisonAndWait();}
		catch(RuntimeException e){failure=e;}
		synchronized(this){
			if(bins!=expectedBins){
				validation=new IOException("Raw translation writer saw "+bins+" of "+expectedBins+" bins");
			}else if(failure==null && !failed){
				summaryHeader.append("#summary\tbins\t").append(bins).nl()
					.append("#summary\texpected_bins\t").append(expectedBins).nl()
					.append("#summary\tqueries\t").append(queries).nl()
					.append("#summary\ttotal_normalized_aa\t").append(normalizedAminoAcids).nl()
					.append("#summary\tmin_normalized_aa_length\t").append(queries==0 ? 0 : minNormalized).nl()
					.append("#summary\tmax_normalized_aa_length\t").append(maxNormalized).nl();
			}
			summary.forcePrint(summaryHeader.toBytes());
			summary.start();
		}
		try{failed|=summary.poisonAndWait();}
		catch(RuntimeException e){
			if(failure==null){failure=e;}
			else{failure.addSuppressed(e);}
		}
		if(failure!=null){throw failure;}
		if(validation!=null){throw validation;}
		if(failed){throw new IOException("Raw translation writer failed");}
	}

	/** Releases ordered producers after an upstream worker has failed before publishing every bin.
	 * Closes admission and requests writer shutdown. The owner still joins producers
	 * and calls {@link #close()} to finish the summary.
	 */
	public void abort(){
		synchronized(this){
			if(closed){return;}
			closed=true;
			// JCL-010: drop the exporter-buffered out-of-order suffix (never handed to the writer)
			// and wake any producer backpressured in write(). Awakened producers observe that
			// admission is closed and leave the wait.
			for(int i=nextID; i<pending.length; i++){pending[i]=null;}
			pendingCount=0;
			this.notifyAll();
		}
		writer.errorState=true;
		try{writer.poison();}catch(RuntimeException expected){}
	}

	private void write(final ByteBuilder rows, final long jobID, final long queries_, final long normalizedAminoAcids_,
			final int minNormalized_, final int maxNormalized_){
		synchronized(this){
			if(jobID<0 || jobID>=expectedBins){throw new IllegalArgumentException("Raw translation jobID out of range: "+jobID);}
			final int id=(int)jobID;
			// JCL-010: out-of-order backpressure waits on THIS monitor (released during wait()).
			// Keeping that wait outside ByteStreamWriter.add() lets abort()/close() enter,
			// drop the buffered suffix, wake this producer, and poison the writer.
			// For this out-of-order wait, nothing is left blocked where shutdown cannot reach it.
			// Each awakened producer checks both admission and buffer space again.
			while(!closed && id>nextID && pendingCount>=ADD_LIMIT){
				try{this.wait();}catch(InterruptedException e){/* re-check the predicate and keep waiting */}
			}
			if(closed){throw new IllegalStateException("Raw translation export is closed");}
			if(id<nextID || pending[id]!=null){throw new IllegalStateException("Raw translation jobID already supplied: "+jobID);}
			pending[id]=new Pending(rows, queries_, normalizedAminoAcids_, minNormalized_, maxNormalized_);
			pendingCount++;
			// Hand the ordered writer ONLY the contiguous prefix. The consumer is alive here
			// under this exporter's shutdown protocol: abort serializes on this monitor and
			// poisons only after an in-flight prefix is queued. That ordering keeps abort
			// from stranding a job behind a stopped consumer.
			// Update per-bin totals after the writer accepts each row buffer.
			// Later completed bins stay buffered until the missing index arrives.
			final int previousNextID=nextID;
			while(nextID<expectedBins && pending[nextID]!=null){
				final Pending p=pending[nextID];
				writer.add(p.rows, nextID);
				pending[nextID]=null; pendingCount--;
				bins++; queries+=p.queries; normalizedAminoAcids+=p.normalizedAminoAcids;
				if(p.queries>0){
					minNormalized=Math.min(minNormalized, p.minNormalized);
					maxNormalized=Math.max(maxNormalized, p.maxNormalized);
				}
				nextID++;
			}
			if(nextID!=previousNextID || pendingCount<HALF_LIMIT){this.notifyAll();}
		}
	}

	/** Worker-local row buffer. CallGenes reuses raw Read storage after the callback returns.
	 * Each translation is copied before the caller reuses its input.
	 */
	public static final class Sink implements FastaInCacheRowBuilder.RawTranslationSink{
		private Sink(final MagQCRawTranslationExport owner_, final String binId_, final long jobID_){
			owner=owner_; binId=binId_; jobID=jobID_;
			metrics=owner.memberMetrics ? new GeneSequenceMetrics() : null;
		}
		@Override public boolean needsGeneMetrics(){return metrics!=null;}
		@Override public void protein(final String contig, final ProteinSequence query, final byte[] rawAminoAcids){
			require(metrics==null, "Enabled gene metrics require the translated gene's own CDS bases");
			append(contig, query, rawAminoAcids);
		}
		@Override public void protein(final String contig, final ProteinSequence query, final byte[] rawAminoAcids,
				final byte[] bases, final int start, final int stop){
			if(metrics!=null){metrics.measure(bases, start, stop, query.length());}
			append(contig, query, rawAminoAcids);
		}
		private void append(final String contig, final ProteinSequence query, final byte[] rawAminoAcids){
			if(done){throw new IllegalStateException("Raw translation sink is finished");}
			require(contig!=null && binId!=null && query!=null && rawAminoAcids!=null && rawAminoAcids.length>0,
				"Raw translation rows require bin, contig, query and raw amino acids");
			final int normalized=query.length();
			require(rawAminoAcids.length==normalized ||
				rawAminoAcids.length==normalized+1 && rawAminoAcids[rawAminoAcids.length-1]=='*',
				"Raw translation length must match the validated ProteinSequence");
			text(row, binId).tab(); text(row, query.id).tab();
			row.append(normalized).tab(); raw(row, rawAminoAcids);
			if(metrics!=null){
				row.tab().append(metrics.hasGc() ? Double.toString(metrics.gc) : "NA");
				row.tab().append(Float.toString(metrics.hh)).tab().append(Float.toString(metrics.caga));
			}
			row.nl();
			queries++; total+=normalized; min=Math.min(min, normalized); max=Math.max(max, normalized);
		}
		/** Submits one job, including an empty assembly. Successful submission closes this sink to later appends. */
		public void finish(){
			if(done){return;}
			owner.write(row, jobID, queries, total, min, max);
			done=true;
		}
		private final MagQCRawTranslationExport owner;
		private final String binId;
		private final long jobID;
		private final GeneSequenceMetrics metrics;
		private final ByteBuilder row=new ByteBuilder(INITIAL_BYTES);
		private boolean done;
		private long queries, total;
		private int min=Integer.MAX_VALUE, max;
	}

	private static ByteBuilder text(final ByteBuilder out, final String value){return MagQCReplayText.appendCapture(out, value);}
	private static void closePartial(final ByteStreamWriter writer, final Throwable failure){
		if(writer!=null){
			try{if(writer.getState()==Thread.State.NEW){writer.closeBeforeStart();}else{writer.poisonAndWait();}}
			catch(Throwable closing){if(closing!=failure){failure.addSuppressed(closing);}}
		}
	}
	private static ByteBuilder raw(final ByteBuilder out, final byte[] raw){
		for(final byte b:raw){
			if(b<=' ' || b>=127){throw new IllegalArgumentException("Raw amino-acid payload cannot fit one TSV field");}
			out.append(b);
		}
		return out;
	}
	private static void require(final boolean ok, final String why){if(!ok){throw new IllegalArgumentException(why);}}

	private final ByteStreamWriter writer;
	private final ByteStreamWriter summary;
	private final ByteBuilder summaryHeader;
	private final int expectedBins;
	private final boolean memberMetrics;
	// JCL-010: the exporter owns ordered buffering so backpressure waits on THIS monitor.
	// pending[id] holds a finished worker's rows until its ordered ID becomes contiguous.
	// Its monitor guards pending, nextID, pendingCount, closed, and the summary counters.
	// Producers wait on this same monitor when the out-of-order buffer is full.
	private final Pending[] pending;
	private int nextID;
	private int pendingCount;
	private boolean closed;
	private int bins;
	private long queries, normalizedAminoAcids;
	private int minNormalized=Integer.MAX_VALUE, maxNormalized;
	private static final int INITIAL_BYTES=256;
	// Mirror ByteStreamWriter's ordered flow-control thresholds: a later ID waits once 128 entries
	// are buffered. The next required ID may be submitted regardless of the buffered count.
	// Advancing the required ID or draining below 32 wakes waiters. The threshold bounds
	// the exporter's pending buffer. Awakened producers recheck
	// the 128-entry limit; ByteStreamWriter's triggered wait instead checks the 32-entry low-water mark.
	private static final int ADD_LIMIT=128, HALF_LIMIT=32;

	/** One finished worker's rows and length rollup, buffered until its ordered ID is contiguous. */
	private static final class Pending{
		Pending(final ByteBuilder rows_, final long queries_, final long normalizedAminoAcids_,
				final int minNormalized_, final int maxNormalized_){
			rows=rows_; queries=queries_; normalizedAminoAcids=normalizedAminoAcids_;
			minNormalized=minNormalized_; maxNormalized=maxNormalized_;
		}
		final ByteBuilder rows;
		final long queries, normalizedAminoAcids;
		final int minNormalized, maxNormalized;
	}
}
