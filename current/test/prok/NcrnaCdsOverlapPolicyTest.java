package test.prok;

import java.util.EnumSet;

import prok.NcrnaCdsOverlapPolicy;
import prok.NcrnaCdsOverlapPolicy.CdsEnd;
import prok.NcrnaCdsOverlapPolicy.Containment;
import prok.NcrnaCdsOverlapPolicy.Decision;
import prok.NcrnaCdsOverlapPolicy.Strand;
import shared.Shared;

/** Exhaustive synthetic intervals for strand, biological ends and containment.
 * @author Brian, Raiden
 */
public final class NcrnaCdsOverlapPolicyTest {

	public static void main(final String[] args){
		check(args.length==0, "The synthetic overlap fixture takes no arguments");
		check(!NcrnaCdsOverlapPolicy.NONE.enabled(), "Ordinary path participation remains disabled");
		for(Strand strand : Strand.values()){
			for(CdsEnd end : CdsEnd.values()){
				for(Containment containment : Containment.values()){
					checkIntervals(strand, end, containment);
				}
			}
		}
		final EnumSet<Strand> strands=EnumSet.of(Strand.SAME);
		final EnumSet<CdsEnd> ends=EnumSet.of(CdsEnd.START_ONLY);
		final EnumSet<Containment> containments=EnumSet.of(Containment.CROSSING);
		final NcrnaCdsOverlapPolicy policy=new NcrnaCdsOverlapPolicy(strands, ends, containments);
		strands.clear();
		ends.clear();
		containments.clear();
		check(policy.decide(0, 1, Shared.PLUS, 1, 2, Shared.PLUS)==Decision.ALLOWED,
			"The single shared base is still allowed after modifying the caller's sets");
		check(policy.decide(0, 1, Shared.MINUS, 2, 3, Shared.PLUS)==Decision.DISJOINT,
			"Adjacent calls are compatible without overlap permission");
		System.out.println("NCRNA_CDS_OVERLAP_POLICY_TEST_PASS");
	}

	private static void checkIntervals(final Strand strand, final CdsEnd end, final Containment containment){
		final NcrnaCdsOverlapPolicy policy=new NcrnaCdsOverlapPolicy(
			EnumSet.of(strand), EnumSet.of(end), EnumSet.of(containment));
		assert(policy.enabled()) : "Each synthetic fixture evaluates one explicit enabled policy";
		for(int rnaLow=0; rnaLow<5; rnaLow++){
			for(int rnaHigh=rnaLow; rnaHigh<5; rnaHigh++){
				for(int cdsLow=0; cdsLow<5; cdsLow++){
					for(int cdsHigh=cdsLow; cdsHigh<5; cdsHigh++){
						checkStrands(policy, strand, end, containment, rnaLow, rnaHigh, cdsLow, cdsHigh);
					}
				}
			}
		}
	}

	private static void checkStrands(final NcrnaCdsOverlapPolicy policy, final Strand strand, final CdsEnd end,
			final Containment containment, final int rnaLow, final int rnaHigh, final int cdsLow, final int cdsHigh){
		final int rnaBases=occupiedBases(rnaLow, rnaHigh);
		final int cdsBases=occupiedBases(cdsLow, cdsHigh);
		final int intersection=rnaBases & cdsBases;
		for(int cdsStrand=Shared.PLUS; cdsStrand<=Shared.MINUS; cdsStrand++){
			final int biologicalStart=cdsStrand==Shared.PLUS ? cdsLow : cdsHigh;
			final int biologicalStop=cdsStrand==Shared.PLUS ? cdsHigh : cdsLow;
			final boolean containsStart=(intersection & (1<<biologicalStart))!=0;
			final boolean containsStop=(intersection & (1<<biologicalStop))!=0;
			final CdsEnd actualEnd=containsStart && containsStop ? CdsEnd.BOTH_ENDS
				: containsStart ? CdsEnd.START_ONLY : containsStop ? CdsEnd.STOP_ONLY : CdsEnd.INTERIOR;
			final Containment actualContainment=rnaBases==cdsBases ? Containment.EQUAL
				: intersection==rnaBases ? Containment.RNA_INSIDE_CDS
				: intersection==cdsBases ? Containment.CDS_INSIDE_RNA : Containment.CROSSING;
			for(int rnaStrand=Shared.PLUS; rnaStrand<=Shared.MINUS; rnaStrand++){
				final Strand actualStrand=cdsStrand==rnaStrand ? Strand.SAME : Strand.OPPOSITE;
				final Decision expected=intersection==0 ? Decision.DISJOINT : strand!=actualStrand ? Decision.STRAND_FORBIDDEN
					: end!=actualEnd ? Decision.CDS_END_FORBIDDEN : containment!=actualContainment ? Decision.CONTAINMENT_FORBIDDEN
					: Decision.ALLOWED;
				final Decision actual=policy.decide(rnaLow, rnaHigh, rnaStrand, cdsLow, cdsHigh, cdsStrand);
				if(actual!=expected){
					throw new AssertionError("RNA "+rnaLow+".."+rnaHigh+" strand "+rnaStrand+" CDS "+cdsLow+".."+cdsHigh+
						" strand "+cdsStrand+" policy "+strand+"/"+end+"/"+containment+" expected "+expected+" got "+actual);
				}
			}
		}
	}

	private static int occupiedBases(final int low, final int high){
		assert(low>=0 && high>=low && high<5) : "The independent oracle represents five bases as a bit set";
		int bases=0;
		for(int base=low; base<=high; base++){bases|=1<<base;}
		return bases;
	}

	private static void check(final boolean ok, final String why){
		if(!ok){throw new AssertionError(why);}
	}
}
