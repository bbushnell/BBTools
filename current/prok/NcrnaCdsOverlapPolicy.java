package prok;

import java.util.EnumSet;

import shared.Shared;

/** Immutable permission for inserting an RNA across a selected CDS.
 * Coordinates are zero-based, inclusive and in the genomic frame.
 * @author Brian, Raiden
 */
public final class NcrnaCdsOverlapPolicy {

	public enum Strand { SAME, OPPOSITE }
	public enum CdsEnd { START_ONLY, STOP_ONLY, INTERIOR, BOTH_ENDS }
	public enum Containment { EQUAL, RNA_INSIDE_CDS, CDS_INSIDE_RNA, CROSSING }

	public enum Decision {
		DISJOINT, ALLOWED, STRAND_FORBIDDEN, CDS_END_FORBIDDEN, CONTAINMENT_FORBIDDEN;

		public boolean compatible(){return this==DISJOINT || this==ALLOWED;}
	}

	/** Ordinary path participation. Only enabled policies enter post-path insertion. */
	public static final NcrnaCdsOverlapPolicy NONE=new NcrnaCdsOverlapPolicy();

	private NcrnaCdsOverlapPolicy(){
		strands=EnumSet.noneOf(Strand.class);
		cdsEnds=EnumSet.noneOf(CdsEnd.class);
		containments=EnumSet.noneOf(Containment.class);
	}

	public NcrnaCdsOverlapPolicy(final EnumSet<Strand> strands_, final EnumSet<CdsEnd> cdsEnds_,
			final EnumSet<Containment> containments_){
		strands=strands_.clone();
		cdsEnds=cdsEnds_.clone();
		containments=containments_.clone();
	}

	public boolean enabled(){return this!=NONE;}

	@Override
	public String toString(){return "strand="+strands+";cds_end="+cdsEnds+";containment="+containments;}

	/** Report the first failed policy dimension, if any. A disjoint CDS needs no grant. */
	public Decision decide(final int rnaStart, final int rnaStop, final int rnaStrand,
			final int cdsStart, final int cdsStop, final int cdsStrand){
		if(!enabled()){
			throw new IllegalStateException("Only enabled RNA policies enter post-path overlap checks");
		}
		assert(rnaStart>=0 && rnaStop>=rnaStart && cdsStart>=0 && cdsStop>=cdsStart)
			: "Post-path insertion compares ascending inclusive genomic spans: RNA="+rnaStart+".."+rnaStop+
				" CDS="+cdsStart+".."+cdsStop;
		assert((rnaStrand==Shared.PLUS || rnaStrand==Shared.MINUS) && (cdsStrand==Shared.PLUS || cdsStrand==Shared.MINUS))
			: "CDS biological-end classification requires explicit strands: RNA="+rnaStrand+" CDS="+cdsStrand;
		if(rnaStop<cdsStart || cdsStop<rnaStart){return Decision.DISJOINT;}
		if(!strands.contains(rnaStrand==cdsStrand ? Strand.SAME : Strand.OPPOSITE)){
			return Decision.STRAND_FORBIDDEN;
		}
		final boolean touchesLow=rnaStart<=cdsStart;
		final boolean touchesHigh=rnaStop>=cdsStop;
		final boolean touchesStart=cdsStrand==Shared.PLUS ? touchesLow : touchesHigh;
		final boolean touchesStop=cdsStrand==Shared.PLUS ? touchesHigh : touchesLow;
		final CdsEnd cdsEnd=touchesStart ? (touchesStop ? CdsEnd.BOTH_ENDS : CdsEnd.START_ONLY)
			: (touchesStop ? CdsEnd.STOP_ONLY : CdsEnd.INTERIOR);
		if(!cdsEnds.contains(cdsEnd)){return Decision.CDS_END_FORBIDDEN;}

		final Containment containment;
		if(rnaStart==cdsStart && rnaStop==cdsStop){containment=Containment.EQUAL;}
		else if(rnaStart>=cdsStart && rnaStop<=cdsStop){containment=Containment.RNA_INSIDE_CDS;}
		else if(touchesLow && touchesHigh){containment=Containment.CDS_INSIDE_RNA;}
		else{containment=Containment.CROSSING;}
		return containments.contains(containment) ? Decision.ALLOWED : Decision.CONTAINMENT_FORBIDDEN;
	}

	private final EnumSet<Strand> strands;
	private final EnumSet<CdsEnd> cdsEnds;
	private final EnumSet<Containment> containments;
}
