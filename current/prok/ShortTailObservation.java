package prok;

import prot.FamilyTailCascade;
import structures.ByteBuilder;

/**
 * Immutable observation of an already searched SHORT family set and its accepted interval.
 * No classifier, alignment, candidate selection or score computation occurs here.
 *
 * @author Brian Bushnell, Fischl
 */
public final class ShortTailObservation{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Copy only the explicitly recorded per-set result for this physical stop. */
	public static ShortTailObservation capture(final StopTailCascadeSupport.ContigEvidence evidence,
			final int stopLeft, final int strand){
		if(strand!=0 && strand!=1){
			throw new IllegalArgumentException("SHORT observation requires strand0 or1");
		}
		if(evidence==null || !evidence.searchesAllFamilySets()){return UNKNOWN;}
		final int ordinal=evidence.ordinalAtStop(stopLeft, strand);
		if(ordinal<0){return UNKNOWN;}
		final FamilyTailCascade.Assignment assignment=evidence.familySetAssignment(ordinal, true);
		final String primary=evidence.primaryFamilySet(ordinal);
		if(assignment==null){
			return new ShortTailObservation(primary, null, -1, stopLeft, strand, evidence.length);
		}
		return new ShortTailObservation(primary, assignment, evidence.familySetQueryLength(ordinal, true),
			stopLeft, strand, evidence.length);
	}

	/** Unknown is distinct from a searched rejection and from an assigned score-only shortcut. */
	private ShortTailObservation(final String primary, final FamilyTailCascade.Assignment assignment,
			final int length, final int stopLeft, final int strand, final int contigLength){
		primarySet=primary;
		searched=assignment!=null;
		assigned=searched && assignment.assigned();
		terminal=searched ? assignment.terminal : null;
		familyId=assigned ? assignment.familyId : null;
		familyOrdinal=assigned ? assignment.liveFamilyOrdinal : -1;
		queryLength=searched ? length : -1;
		intervalAvailable=assigned && assignment.alignmentIntervalAvailable;
		queryStart=intervalAvailable ? assignment.queryStart : -1;
		queryEnd=intervalAvailable ? assignment.queryEnd : -1;
		referenceStart=intervalAvailable ? assignment.referenceStart : -1;
		referenceEnd=intervalAvailable ? assignment.referenceEnd : -1;
		if(searched && length<=0){
			throw new IllegalArgumentException("A searched SHORT result needs its actual query length");
		}
		if(intervalAvailable){
			if(queryStart<0 || queryEnd<queryStart || queryEnd>=length || referenceStart<0 ||
					referenceEnd<referenceStart){
				throw new IllegalArgumentException(
					"Accepted SHORT residue bounds must fit the recorded query and reference");
			}
			genomicStart=projectBoundary(stopLeft, strand, length, strand==0 ? queryStart : queryEnd+1);
			genomicEnd=projectBoundary(stopLeft, strand, length, strand==0 ? queryEnd+1 : queryStart);
			if(genomicStart<0 || genomicEnd<=genomicStart || genomicEnd>contigLength){
				throw new IllegalArgumentException("SHORT genomic interval must lie inside its classified contig");
			}
		}else{genomicStart=genomicEnd=-1;}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Convert a query boundary (not a residue index) to a zero-based genomic boundary.
	 * The stop codon is excluded: plus queries end at stopLeft, minus queries start at stopLeft+3.
	 */
	private static int projectBoundary(final int stopLeft, final int strand, final int length, final int boundary){
		if(stopLeft<0 || (strand!=0 && strand!=1) || length<=0 || boundary<0 || boundary>length){
			throw new IllegalArgumentException("SHORT projection requires a physical stop and an in-query residue boundary");
		}
		final long coordinate=strand==0 ? (long)stopLeft-3L*length+3L*boundary :
			(long)stopLeft+3L+3L*(length-boundary);
		return Math.toIntExact(coordinate);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * True only when all three bases of this start codon lie within the accepted interval.
	 * Callers must inspect intervalAvailable before interpreting false as observed noncoverage.
	 */
	public boolean containsStartCodon(final int startLeft){
		return intervalAvailable && startLeft>=genomicStart && (long)startLeft+3<=genomicEnd;
	}

	/** Append one fixed-schema diagnostic suffix; unavailable coordinates remain literal -1. */
	public void append(final ByteBuilder out, final int startLeft){
		assert(out!=null) : "SHORT diagnostic suffix requires its caller-owned output buffer";
		out.tab().append(searched ? 1 : 0).tab().append(assigned ? 1 : 0)
			.tab().append(familyId==null ? "." : familyId).tab().append(familyOrdinal)
			.tab().append(terminal==null ? "." : terminal).tab().append(queryLength)
			.tab().append(primarySet).tab().append(intervalAvailable ? 1 : 0)
			.tab().append(queryStart).tab().append(queryEnd)
			.tab().append(referenceStart).tab().append(referenceEnd)
			.tab().append(genomicStart).tab().append(genomicEnd)
			.tab().append(intervalAvailable ? 1 : 0).tab().append(containsStartCodon(startLeft) ? 1 : 0);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	public final boolean searched, assigned, intervalAvailable;
	public final String primarySet, terminal, familyId;
	public final int familyOrdinal, queryLength;
	/** Zero-based inclusive amino-acid bounds, including gaps; not a per-residue pairing mask. */
	public final int queryStart, queryEnd, referenceStart, referenceEnd;
	/** Zero-based half-open genomic bounds, with the terminal stop codon excluded. */
	public final int genomicStart, genomicEnd;
	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	public static final ShortTailObservation UNKNOWN=new ShortTailObservation(".", null, -1, 0, 0, 0);
	public static final String HEADER="\tshort_set_searched\tshort_family_assigned\tshort_family_id\tshort_family_ordinal"+
		"\tshort_terminal\tshort_query_length\tprimary_family_set\tshort_interval_available"+
		"\tshort_query_start_aa0\tshort_query_end_aa0_inclusive\tshort_reference_start_aa0"+
		"\tshort_reference_end_aa0_inclusive\tshort_genomic_start0\tshort_genomic_end0_exclusive"+
		"\tshort_start_coverage_available\tshort_start_codon_covered";
}
