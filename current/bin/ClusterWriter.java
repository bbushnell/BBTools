package bin;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collections;

import fileIO.ByteStreamWriter;
import shared.Timer;
import shared.Tools;
import structures.ByteBuilder;

public class ClusterWriter{
	//=== Eru review 2026-06-20 (V3) === LIVE output path: QuickBin.process -> outputClusters (writeThreads<2 branch).
	//#001 LOW QUESTION [float to Brian]: the single-file branch (no '%' in pattern, 93-104) writes EVERY cluster with NO
	//  minBases/minContigs filter, whereas the per-bin '%' branch (74-91) filters (sub-threshold -> chaff or dropped). So
	//  `out=all.fa mincluster=50000` would still emit tiny bins. Intent (single-file = dump-all) or oversight? Not patched.
	//NOTE: writeChaff=f + small bin -> printBin(a, null, ...) builds bb then discards (bsw null-guarded) = correct drop, minor
	//  wasted formatting. cpct/bpct (105-106) float-divide by loader.contigsLoaded/basesLoaded -> NaN% on empty input (no
	//  crash, latent). printCluster does Collections.sort(a.contigs) IN PLACE (mutates the cluster; harmless at output time).
	//CLEVER [verified]: pattern resolution fixes the '#'->'%' typo (43), does %contam/%comp filename substitution, routes
	//  sub-threshold bins to a separate chaff file, and buffers via a shared 32KB ByteBuilder flushed at 64KB.

	ClusterWriter(PrintStream outstream_, boolean writeChaff_, boolean loud_, boolean overwrite_, boolean append_){
		outstream=outstream_;
		overwrite=overwrite_;
		append=append_;
		writeChaff=writeChaff_;
		loud=loud_;
	}

	/**
	 * Writes clustered contigs to output files using specified pattern.
	 * Supports individual bin files with % substitution or single combined output.
	 * Optionally writes small clusters to a separate chaff file.
	 *
	 * @param pattern Output file pattern with % for bin numbering
	 * @param clusters List of bins/clusters to output
	 * @param minBases Minimum base count threshold for main output
	 * @param minContigs Minimum contig count threshold for main output
	 */
	void outputClusters(String pattern, String sizeHist, ArrayList<? extends Bin> clusters,
			long minBases, int minContigs, Binner binner, DataLoader loader) {
		Timer t=new Timer();
		
		final BinOutputPaths paths=new BinOutputPaths(pattern);
		if(paths.pattern!=null){outstream.println("Writing clusters to "+paths.pattern);}
		if(paths.perBin()) {
			
			try(FastaWriter chaff=writeChaff ? new FastaWriter(paths.directory+paths.chaffName(), overwrite, append, true) : null){
				final ByteBuilder bb=new ByteBuilder(32768);
				for(int i=0; i<clusters.size(); i++) {
					Bin a=clusters.get(i);
					if(a.size()>=minBases && a.numContigs()>=minContigs) {
						String fname=paths.directory+paths.binName(i, a.contam, a.completeness);
						try(FastaWriter bsw=new FastaWriter(fname, overwrite, append, a.size()>=MIN_SIZE_FOR_SUBPROCESS)){
							printBin(a, bsw, bb, -1);
						}
						clustersWritten++;
						contigsWritten+=a.numContigs();
						basesWritten+=a.size();
					}else {
						printBin(a, chaff, bb, i+1);
					}
				}
			}
		}else {
			final ByteBuilder bb=new ByteBuilder(32768);
			final ByteStreamWriter bsw=ByteStreamWriter.makeBSW(paths.pattern, overwrite, append, true);
			for(int i=0; i<clusters.size(); i++) {
				Bin a=clusters.get(i);
				printBin(a, bsw, bb, i+1);
				clustersWritten++;
				contigsWritten+=a.numContigs();
				basesWritten+=a.size();
			}
			if(bsw!=null && bsw.poisonAndWait()){throw new IllegalStateException("Error writing bin FASTA "+paths.pattern);}
		}
		float cpct=contigsWritten*100f/loader.contigsLoaded;
		float bpct=basesWritten*100f/loader.basesLoaded;
		if(loud) {
			outstream.println("\nMetric   \t        In\t       Out\tPercent");
			outstream.println("Clusters \t"+Tools.padLeft(0, 10)+"\t"+Tools.padLeft(clustersWritten, 10));
			outstream.println("Contigs  \t"+Tools.padLeft(loader.contigsLoaded, 10)+"\t"+
					Tools.padLeft(contigsWritten, 10)+"\t"+Tools.format("%.2f%%", cpct));
			outstream.println("Bases    \t"+Tools.padLeft(loader.basesLoaded, 10)+"\t"+
					Tools.padLeft(basesWritten, 10)+"\t"+Tools.format("%.2f%%", bpct));
		}
		if(sizeHist!=null) {
			final ByteStreamWriter bsw=ByteStreamWriter.makeBSW(sizeHist, overwrite, append, true);
			bsw.print("#Size\tGood\tBad\n");
			for(int i=0; i<binner.goodMergeSize.length; i++) {
				long size=1L<<i;
				bsw.print(size).tab().print(binner.goodMergeSize[i]).tab().print(binner.badMergeSize[i]).nl();
			}
			if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing bin size histogram "+sizeHist);}
		}
		t.stop("Time:");
	}
	
	/**
	 * Prints a bin to output stream, handling both clusters and single contigs.
	 * Dispatches to appropriate print method based on bin type.
	 *
	 * @param a Bin to print (cluster or single contig)
	 * @param bsw Output stream writer (may be null)
	 * @param bb Byte buffer for efficient output
	 * @param id Numeric identifier for the bin
	 */
	private void printBin(Bin a, ByteStreamWriter bsw, ByteBuilder bb, int id) {
		if(a.isCluster()) {printCluster((Cluster)a, bsw, bb, id);}
		else {printContig((Contig)a, bsw, bb, id);}
	}
	
	/**
	 * Prints all contigs in a cluster to the output stream.
	 * Sorts contigs within cluster and buffers output for efficiency.
	 *
	 * @param a Cluster containing multiple contigs
	 * @param bsw Output stream writer (may be null)
	 * @param bb Byte buffer for batched output
	 * @param id Numeric identifier for the cluster
	 */
	private void printCluster(Cluster a, ByteStreamWriter bsw, ByteBuilder bb, int id) {
		ArrayList<Contig> contigs=a.contigs;
		Collections.sort(contigs);
		for(Contig c : contigs) {
			c.appendTo(bb, id);
			if(bb.length>=65536) {
				if(bsw!=null) {bsw.print(bb);}
				bb.clear();
			}
		}
		if(bsw!=null && !bb.isEmpty()) {bsw.print(bb);}
		bb.clear();
	}
	
	/**
	 * Prints a single contig to the output stream.
	 *
	 * @param c Contig to print
	 * @param bsw Output stream writer (may be null)
	 * @param bb Byte buffer for output formatting
	 * @param id Numeric identifier for the contig
	 */
	private void printContig(Contig c, ByteStreamWriter bsw, ByteBuilder bb, int id) {
		c.appendTo(bb, id);
		if(bsw!=null && !bb.isEmpty()) {bsw.print(bb);}
		bb.clear();
	}
	
	private PrintStream outstream;
	
	long clustersWritten=0;
	long contigsWritten=0;
	long basesWritten=0;
	final boolean overwrite;
	final boolean append;
	final boolean writeChaff;
	final boolean loud;

	/** Owns a bin or chaff file until its final flush has been checked. */
	static final class FastaWriter extends ByteStreamWriter implements AutoCloseable {
		FastaWriter(String path, boolean overwrite, boolean append, boolean allowSubprocess){
			super(path, overwrite, append, allowSubprocess);
			start();
		}

		@Override
		public void close(){
			if(poisonAndWait()){throw new IllegalStateException("Error writing bin FASTA "+fname);}
		}
	}

	static int MIN_SIZE_FOR_SUBPROCESS=1000000;
	
}
