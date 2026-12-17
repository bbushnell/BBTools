package bin;

import clade.Clade;
import structures.ByteBuilder;

/**
 * Represents statistical metadata and quality classification for genomic bins.
 * Captures bin characteristics like size, contamination, completeness, and RNA marker gene counts
 * for metagenomic assembly evaluation and quality assessment.
 * @author Brian Bushnell
 */
public class BinStats implements Comparable<BinStats>{
	// Eru's June 2026 review traced these statistics from GradeBins.toBinStats to the cluster report.

	/**
	 * Constructs BinStats from a Bin object and name.
	 * Extracts bin metadata: size, contamination, completeness, GC, and depth.
	 * @param b The bin to extract statistics from
	 * @param name_ Identifier for this bin
	 */
	BinStats(Bin b, String name_){
		name=name_;
		id=b.id();
		taxid=b.taxid;
		if(taxid<1){taxid=b.labelTaxid;}
		size=b.size();
		contigs=b.numContigs();
		contam=b.contam;
		complt=b.completeness;
		truthSource=b.truthSource;
		badContigs=b.badContigs;
		gc=b.gc();
		depth=b.depth();
		minDepth=b.minContigDepth();
		maxDepth=b.maxContigDepth();
		lineage=b.lineage;
		clade=b.clade;

		assert(size==0 || (gc>=0 && gc<=1)) : "GC bases must be a fraction of the nonempty bin "+name+
				" (size="+size+", GC fraction="+gc+")";
	}
	
	/** Orders reports by decreasing bin size, breaking ties by ascending name. */
	@Override
	public int compareTo(BinStats b){
		if(size!=b.size){return size>b.size ? -1 : 1;}
		return name.compareTo(b.name);
	}
	
	/**
	 * Determines bin quality type using completeness, contamination, and RNA markers.
	 * @param useRNA Whether RNA markers are required for high-quality classification
	 * @return Quality type (UHQ, VHQ, HQ, MQ, LQ, VLQ, or HCN),
	 * or {@code NA} if completeness or contamination is nonfinite
	 */
	String type(boolean useRNA){
		return type(complt, contam, r16Scount, r23Scount, r5Scount, trnaCount, useRNA);
	}

	/**
	 * Checks if this bin qualifies as high quality (UHQ, VHQ, or HQ).
	 * @param useRNA Whether to require RNA marker genes for classification
	 * @return true if bin type ends with "HQ"
	 */
	public boolean hq(boolean useRNA){
		String type=type(useRNA);
		return type.endsWith("HQ");
	}
	/**
	 * Checks if this bin qualifies as medium quality (MQ).
	 * @param useRNA Whether to require RNA marker genes for classification
	 * @return true if bin type equals "MQ"
	 */
	public boolean mq(boolean useRNA){
		String type=type(useRNA);
		return type.equals("MQ");
	}
	/**
	 * @return true if classification by completeness and contamination alone yields LQ or VLQ
	 */
	public boolean lq(){
		String type=type(false);
		return type.endsWith("LQ");
	}
	
	/**
	 * Classifies bin quality based on completeness, contamination, and RNA marker gene counts.
	 * Returns the most specific qualifying tier. UHQ requires at least 99% completeness
	 * and at most 1% contamination. VHQ requires at least 95% and at most 2%.
	 * HQ requires over 90% completeness and under 5% contamination. Below 10%
	 * contamination, remaining bins are MQ at 50% completeness or higher,
	 * VLQ below 20%, and LQ otherwise. HCN starts at 10% contamination.
	 * When {@code useRNA} is true, UHQ, VHQ and HQ require at least one each of 16S,
	 * 23S and 5S rRNA and at least 18 tRNA genes. The report tracks 18S separately.
	 *
	 * @param complt Completeness fraction (0.0-1.0)
	 * @param contam Contamination fraction (0.0-1.0)
	 * @param r16S Count of 16S ribosomal RNA genes
	 * @param r23S Count of 23S ribosomal RNA genes
	 * @param r5S Count of 5S ribosomal RNA genes
	 * @param trna Count of tRNA genes
	 * @param useRNA Whether RNA markers are required for high quality classification
	 * @return Quality type string (UHQ, VHQ, HQ, MQ, LQ, VLQ, or HCN),
	 * or {@code NA} if completeness or contamination is nonfinite
	 */
	public static String type(float complt, float contam, int r16S, int r23S, int r5S, int trna, boolean useRNA){
		if(!Float.isFinite(complt) || !Float.isFinite(contam)){return "NA";}
		boolean rnaOK=!useRNA || (r16S>0 && r23S>0 && r5S>0 && trna>=18);
		if(contam<0.05f && complt>0.90f && rnaOK){
			if(contam<=0.01f && complt>=0.99f){return "UHQ";}
			if(contam<=0.02f && complt>=0.95f){return "VHQ";}
			return "HQ";
		}
		if(contam<0.10f && complt>=0.50f){return "MQ";}
		if(contam<0.10f && complt<0.50f){
			if(complt<0.20f){return "VLQ";}
			return "LQ";
		}
		assert(contam>=0.10f) : "All bins below 10% contamination should already have a tier"+
				" (completeness="+complt+", contamination="+contam+")";
		return "HCN";
	}
	
	/** Returns the newline-delimited debug summary produced by {@link #toBytes(ByteBuilder)}. */
	@Override
	public String toString(){return toBytes(null).toString();}
	
	/**
	 * Appends a debug summary of bin identity, size, contig counts, quality estimates,
	 * GC fraction, depth statistics and lineage, with one value per line.
	 * The tab-delimited cluster report includes gene counts and output filenames.
	 * @param bb Destination buffer, or null to allocate one
	 * @return The buffer containing the appended summary
	 */
	public ByteBuilder toBytes(ByteBuilder bb){
		if(bb==null){bb=new ByteBuilder();}
		bb.appendln(name);
		bb.appendln(id);
		bb.appendln(taxid);
		bb.appendln(size);
		bb.appendln(contigs);
		bb.appendln(badContigs);
		bb.append(contam, 4).nl();
		bb.append(complt, 4).nl();
		bb.append(gc, 4).nl();
		bb.append(depth, 4).nl();
		bb.append(minDepth, 4).nl();
		bb.append(maxDepth, 4).nl();
		bb.appendln(lineage);
		return bb;
	}
	
	/** Bin name identifier */
	final String name;
	/** Numeric bin identifier */
	int id;
	/** Taxonomic ID assigned to this bin */
	int taxid;
	/** Total size of bin in base pairs */
	long size;
	/** Number of contigs in this bin */
	int contigs;
	/** Number of positively labeled contigs assigned a different taxon from the bin */
	int badContigs;
	/** Contamination level as fraction (0.0-1.0) */
	float contam;
	/** Completeness level as fraction (0.0-1.0) */
	float complt;
	int truthSource=0;
	/** GC content as fraction (0.0-1.0) */
	float gc;
	/** Average sequencing depth across the bin */
	float depth;
	float minDepth, maxDepth;

	/** Count of 5S ribosomal RNA genes detected */
	int r5Scount=0;
	/** Count of 16S ribosomal RNA genes detected */
	int r16Scount=0;
	/** Count of 18S ribosomal RNA genes detected */
	int r18Scount=0;
	/** Count of 23S ribosomal RNA genes detected */
	int r23Scount=0;
	/** Count of transfer RNA genes detected */
	int trnaCount=0;
	/** Count of coding sequences detected */
	int cdsCount=0;
	/** Total length of coding sequences in base pairs */
	long cdsLength=0;
	/** Clade object associated with this bin's taxonomic classification */
	Clade clade;
	/** Taxonomic lineage string for this bin */
	String lineage;
	/** Short filename for this bin (e.g. "bin_0.fa"), set when loaded from files */
	String filename;
	/** Position in the writer's bin list, before sorting report rows. */
	int outputIndex=-1;
	/** Name of the first contig in this bin */
	String contigName;

}
