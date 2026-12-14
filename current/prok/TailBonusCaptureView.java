package prok;

import prot.FamilyMatchInformation.View;
import prot.FamilyTailCascade.Assignment;

/**
 * Synchronously borrowed, read-only candidate state for bounded bonus capture.
 * One view belongs to one caller. Consumers must finish before the callback
 * returns and must never retain the view, its caller or its sequence arrays.
 * Reference annotations are deliberately absent from this interface.
 *
 * @author Fischl
 */
public final class TailBonusCaptureView{

	/*--------------------------------------------------------------*/
	/*----------------           Lifetime           ----------------*/
	/*--------------------------------------------------------------*/

	/** Snapshot only immutable threshold settings; candidate storage is borrowed later. */
	TailBonusCaptureView(final int minimumLength, final float minimumStart, final float minimumStop,
			final float minimumInner, final float minimumOrf, final float minimumAverage){
		minLength=minimumLength;
		minStart=minimumStart;
		minStop=minimumStop;
		minInner=minimumInner;
		minOrf=minimumOrf;
		minAverage=minimumAverage;
	}

	/** Caller-only lease; oriented DNA and physical coordinates have different conventions. */
	void bind(final Orf candidate, final byte[] oriented,
			final StopTailCascadeSupport.ContigEvidence stops, final int ordinal, final int length){
		assert(orf==null && candidate!=null && oriented!=null && stops!=null && length>0) :
			"A capture callback borrows exactly one admitted candidate and its unchanged contig evidence";
		orf=candidate;
		bases=oriented;
		evidence=stops;
		stopOrdinal=ordinal;
		aaLength=length;
	}

	/** Remove all borrowed references on normal and exceptional callback return. */
	void release(){
		assert(orf!=null) : "Release must pair with one active candidate callback";
		orf=null;
		bases=null;
		evidence=null;
	}

	/** Access is valid only inside the synchronous callback, never from retained output tasks. */
	private Orf current(){
		assert(orf!=null) : "The candidate view expired when its synchronous callback returned";
		return orf;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Observed fields       ----------------*/
	/*--------------------------------------------------------------*/

	public int left(){return current().start;}
	public int right(){return current().stop;}
	public int strand(){return current().strand;}
	public boolean startTruncated(){return current().startTruncated;}
	public boolean stopTruncated(){return current().stopTruncated;}
	public int aminoAcids(){current();return aaLength;}
	public int nucleotideSpan(){return current().length();}
	public int ordinal(){current();return stopOrdinal;}
	public int terminalLeft(){return GeneCaller.tailTerminalLeft(current());}
	public int startLeft(){return strand()==0 ? left() : right()-2;}
	public float nativeScore(){return current().tailCascadeNativeScore;}
	public float startScore(){return current().startScore;}
	public float stopScore(){return current().stopScore;}
	public float innerScore(){return current().averageKmerScore();}
	public float finalScore(){return current().orfScore;}
	public float appliedTailBonus(){return current().tailCascadeRawBonus;}
	public boolean tailProtected(){return current().tailCascadeProtected;}
	public Assignment tail(){return current().tailCascadeAssignment;}
	public View primaryView(){return current().tailCascadePrimaryView;}

	/** Only the selected family's actual searched segment supplies a coverage denominator. */
	public int tailQueryLength(){
		final Assignment a=tail();
		if(a==null || !a.assigned()){return -1;}
		assert(stopOrdinal>=0 && primaryView()!=null) : "Assigned capture rows require their actual stop/view provenance";
		return evidence.familySetQueryLength(stopOrdinal, primaryView()==View.SHORT);
	}

	/** Fixed per-caller thresholds, in the same units used by native admission/pruning. */
	public final int minLength;
	public final float minStart, minStop, minInner, minOrf, minAverage;
	private Orf orf;
	private byte[] bases;
	private StopTailCascadeSupport.ContigEvidence evidence;
	private int stopOrdinal, aaLength;

	/*--------------------------------------------------------------*/
	/*----------------     Diagnostic HEADS only    ----------------*/
	/*--------------------------------------------------------------*/

	/** Separate ordinary HEADS measurements for retained rows; never attaches to a caller.
	 * One probe belongs to one capture worker. Its cache is discarded at each contig.
	 * No assignment or bonus produced here is written back into the borrowed Orf.
	 */
	public static final class HeadProbe{
		public HeadProbe(final HeadStartCascadeSupport support_){
			if(support_==null || support_.queryLength()!=100){
				throw new IllegalArgumentException("Bonus capture requires the ordinary100-aa HEADS classifier");
			}
			support=support_;
		}

		/** Bind the same unchanged contig and genetic code as the stop evidence. */
		public void begin(final StopTailCascadeSupport.ContigEvidence stops){
			assert(stops!=null && evidence==null) : "A diagnostic probe owns one contig cache until end";
			evidence=support.evidence(stops.contig, stops.length, stops.code);
			assignment=null;
		}

		/** Called after sampling; unmatched and unavailable are deliberately separate states. */
		public void measure(final TailBonusCaptureView candidate){
			assert(evidence!=null && candidate!=null && candidate.evidence.contig.equals(evidence.contig)) :
				"HEADS diagnostics must borrow the candidate's own contig and strand";
			assignment=null;
			if(candidate.aminoAcids()<100){state=UNDER_100;return;}
			if(candidate.startTruncated()){state=TRUNCATED_START;return;}
			final int startLeft=candidate.startLeft(), strand=candidate.strand();
			assignment=evidence.cachedAtStart(startLeft, strand);
			if(assignment==null){
				final int orientedStart=strand==0 ? candidate.left() :
					candidate.bases.length-candidate.right()-1;
				final int gc=GeneCaller.headQuery(candidate.bases, orientedStart, evidence.code, query);
				if(gc<0){state=INVALID_QUERY;return;}
				assignment=evidence.atStart(startLeft, strand, query, gc/300.0, false, false);
			}else{cacheHits++;}
			assert(assignment!=null) : "A valid ordinary HEADS query must produce an explicit assignment or rejection";
			state=assignment.assigned() ? ASSIGNED : REJECTED;
		}

		/** Finish physical-query accounting before discarding the contig-private cache. */
		public void end(){
			assert(evidence!=null) : "Every diagnostic contig cache must be closed once";
			queries=Math.addExact(queries, evidence.size());
			evidence=null;
			assignment=null;
		}

		public String state(){return STATES[state];}
		public int stateOrdinal(){return state;}
		public boolean available(){return assignment!=null;}
		public boolean assigned(){return assignment!=null && assignment.assigned();}
		public String family(){return assigned() ? assignment.familyId : null;}
		public boolean measured(){return assigned() && assignment.alignmentMarginMeasured();}
		public int rawScore(){return assignment.rawScore();}
		public float identity(){return assignment.identity();}
		public int querySpan(){return assignment.querySpan();}
		public int referenceSpan(){return assignment.referenceSpan();}
		public float prospectiveBonus(){return assignment.bonus(400);}
		public long queries(){return queries;}
		public long cacheHits(){return cacheHits;}

		private final HeadStartCascadeSupport support;
		private HeadStartCascadeSupport.ContigEvidence evidence;
		private HeadStartCascadeSupport.Assignment assignment;
		private final byte[] query=new byte[100];
		private int state;
		private long queries, cacheHits;
		private static final int UNDER_100=0, TRUNCATED_START=1, INVALID_QUERY=2, REJECTED=3, ASSIGNED=4;
		private static final String[] STATES={
			"UNDER_100", "TRUNCATED_START", "INVALID_QUERY", "REJECTED", "ASSIGNED"};
	}
}
