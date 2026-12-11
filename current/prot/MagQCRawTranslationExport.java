package prot;

import java.io.IOException;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import prok.GeneSequenceMetrics;
import structures.ByteBuilder;

/** Streams exact final CallGenes CDS translations for an external fixed-family counterfactual.
 * @author Nilou */
public final class MagQCRawTranslationExport implements AutoCloseable {

	public MagQCRawTranslationExport(final FileFormat ffout, final FileFormat ffsummary,
			final ByteBuilder provenance, final int bins){
		this(ffout, ffsummary, provenance, bins, false);
	}

	/** Optional CDS metrics require raw DNA at the same final-translation callback. */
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
		}catch(Throwable failure){
			closePartial(writer_, failure);
			closePartial(summary_, failure);
			throw failure;
		}
	}

	/** Creates one worker-local sink for a single input assembly. */
	public Sink sink(final String binId, final long jobID){return new Sink(this, binId, jobID);}

	@Override public void close() throws IOException{
		RuntimeException failure=null;
		IOException validation=null;
		boolean failed=false;
		synchronized(this){
			if(!closed){
				closed=true;
			}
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

	/** Releases ordered producers after an upstream worker has failed before publishing every bin. */
	public void abort(){
		synchronized(this){closed=true;}
		writer.errorState=true;
		try{writer.poison();}catch(RuntimeException expected){}
	}

	private void write(final ByteBuilder rows, final long jobID, final long queries_, final long normalizedAminoAcids_,
			final int minNormalized_, final int maxNormalized_){
		synchronized(this){
			if(closed){throw new IllegalStateException("Raw translation export is closed");}
			if(jobID<0 || jobID>=expectedBins){throw new IllegalArgumentException("Raw translation jobID out of range: "+jobID);}
		}
		writer.add(rows, jobID);
		synchronized(this){
			if(closed){throw new IllegalStateException("Raw translation export is closed");}
			bins++; queries+=queries_; normalizedAminoAcids+=normalizedAminoAcids_;
			if(queries_>0){
				minNormalized=Math.min(minNormalized, minNormalized_);
				maxNormalized=Math.max(maxNormalized, maxNormalized_);
			}
		}
	}

	/** Worker-local row buffer; CallGenes reuses raw Read storage after the callback returns. */
	public static final class Sink implements FastaInCacheRowBuilder.RawTranslationSink{
		private Sink(final MagQCRawTranslationExport owner_, final String binId_, final long jobID_){
			owner=owner_; binId=binId_; jobID=jobID_;
			metrics=owner.memberMetrics ? new GeneSequenceMetrics() : null;
		}
		@Override public boolean needsGeneMetrics(){return metrics!=null;}
		@Override public void protein(final String contig, final ProteinSequence query, final byte[] rawAminoAcids){
			require(metrics==null,"Enabled gene metrics require the translated gene's own CDS bases");
			append(contig,query,rawAminoAcids);
		}
		@Override public void protein(final String contig, final ProteinSequence query, final byte[] rawAminoAcids,
				final byte[] bases, final int start, final int stop){
			if(metrics!=null){metrics.measure(bases,start,stop,query.length());}
			append(contig,query,rawAminoAcids);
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
		private long queries,total;
		private int min=Integer.MAX_VALUE,max;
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
	private boolean closed;
	private int bins;
	private long queries,normalizedAminoAcids;
	private int minNormalized=Integer.MAX_VALUE,maxNormalized;
	private static final int INITIAL_BYTES=256;
}
