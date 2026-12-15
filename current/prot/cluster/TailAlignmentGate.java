package prot.cluster;

import prot.Blosum62;
import prot.FamilyAlignmentCounts;
import prot.FamilyAlignmentScoring;
import prot.FamilyMatchInformation;
import prot.HbmPositionModel;
import prot.OverlappingDimerSequence;
import prot.ProteinSubstitutionMatrix;

/** Traceback gate with explicit immutable substitution/gap units.
 * Existing clustering constructors retain BLOSUM62 without global mutation.
 */
public final class TailAlignmentGate {
	/** Explicit right-pinned recipe labels; legacy pin/trim defaults remain separate. */
	public static Mode parseRightMode(String label){
		if("pin_right_trim_left_aligned_query".equals(label)){return Mode.PIN_RIGHT_TRIM_LEFT;}
		if("pin_right_overhang_only_aligned_query".equals(label)){return Mode.PIN_RIGHT_OVERHANG_ONLY;}
		throw new IllegalArgumentException("Unknown explicit right-pinned alignmentmode: "+label);
	}

	/** Explicit pinned recipe labels; callers still validate that anchor flags agree. */
	public static Mode parsePinnedMode(String label){
		if("pin_left_trim_right_aligned_query".equals(label)){return Mode.PIN_LEFT_TRIM_RIGHT;}
		return parseRightMode(label);
	}

	public static String pinnedModeLabel(final Mode mode){
		if(mode==Mode.PIN_LEFT_TRIM_RIGHT){return "pin_left_trim_right_aligned_query";}
		if(mode==Mode.PIN_RIGHT_TRIM_LEFT){return "pin_right_trim_left_aligned_query";}
		if(mode==Mode.PIN_RIGHT_OVERHANG_ONLY){return "pin_right_overhang_only_aligned_query";}
		throw new IllegalArgumentException("No explicit pinned alignmentmode for "+mode);
	}

	public TailAlignmentGate(int maxLength_,int minSpan_,double minIdentity_,double minScoreRatio_){
		this(Mode.PIN_RIGHT_TRIM_LEFT, Denominator.ALIGNED_QUERY, maxLength_, minSpan_,
			minIdentity_, minScoreRatio_);
	}

	public TailAlignmentGate(Mode mode_,Denominator denominator_,int maxLength_,int minSpan_,
			double minIdentity_,double minScoreRatio_){
		this(mode_,denominator_,maxLength_,minSpan_,minIdentity_,minScoreRatio_,null);
	}

	/** Optional information uses the unchanged default BLOSUM path; it never changes the gate. */
	public TailAlignmentGate(Mode mode_,Denominator denominator_,int maxLength_,int minSpan_,
			double minIdentity_,double minScoreRatio_,FamilyMatchInformation information_){
		this(mode_,denominator_,maxLength_,minSpan_,minIdentity_,minScoreRatio_,information_,ProteinSubstitutionMatrix.BLOSUM62);
	}
	/** Explicit matrix binds emissions, gap costs, traceback and self normalization. */
	public TailAlignmentGate(Mode mode_,Denominator denominator_,int maxLength_,int minSpan_,
			double minIdentity_,double minScoreRatio_,FamilyMatchInformation information_,ProteinSubstitutionMatrix matrix_){
		this(mode_,denominator_,maxLength_,minSpan_,minIdentity_,minScoreRatio_,information_,matrix_,0);
	}

	/** Optional paired-residue floor; zero preserves the historical span-only gate. */
	public TailAlignmentGate(Mode mode_,Denominator denominator_,int maxLength_,int minSpan_,
			double minIdentity_,double minScoreRatio_,FamilyMatchInformation information_,ProteinSubstitutionMatrix matrix_,int minPaired_){
		this(mode_,denominator_,maxLength_,minSpan_,minIdentity_,minScoreRatio_,information_,
			FamilyAlignmentScoring.residue(matrix_),minPaired_,matrix_);
	}

	/** Explicit score policy; PODSUM paired floors count token pairs, while spans bound residues. */
	public static TailAlignmentGate withScoring(Mode mode,Denominator denominator,int maxLength,int minSpan,
			double minIdentity,double minScoreRatio,FamilyMatchInformation information,
			FamilyAlignmentScoring scoring,int minPaired){
		return new TailAlignmentGate(mode,denominator,maxLength,minSpan,minIdentity,minScoreRatio,information,scoring,minPaired,
			scoring==null ? null : scoring.residueMatrix);
	}

	/** Shared validation for explicit policies and historical residue constructors. */
	private TailAlignmentGate(Mode mode_,Denominator denominator_,int maxLength_,int minSpan_,
			double minIdentity_,double minScoreRatio_,FamilyMatchInformation information_,FamilyAlignmentScoring scoring_,int minPaired_,
			ProteinSubstitutionMatrix placementMatrix_){
		if(minPaired_<0 || minPaired_>maxLength_){throw new IllegalArgumentException("Require 0 <= minPaired <= maxLength");}
		minPaired=minPaired_;
		if(scoring_==null){throw new IllegalArgumentException("Tail gate requires an explicit scoring policy");}
		scoring=scoring_;matrix=scoring.residueMatrix;
		placementMatrix=placementMatrix_;
		if(mode_==null || denominator_==null){
			throw new IllegalArgumentException("Tail gate mode and denominator are required");
		}
		if(maxLength_<1 || minSpan_<1 || minSpan_>maxLength_){
			throw new IllegalArgumentException("Require 1 <= minSpan <= maxLength");
		}
		if(!Double.isFinite(minIdentity_) || minIdentity_<0 || minIdentity_>1){
			throw new IllegalArgumentException("minIdentity must be a fraction in [0,1]: "+minIdentity_);
		}
		if(!Double.isFinite(minScoreRatio_)){
			throw new IllegalArgumentException("minScoreRatio must be finite: "+minScoreRatio_);
		}
		mode=mode_; denominator=denominator_; maxLength=maxLength_; minSpan=minSpan_;
		minIdentity=minIdentity_; minScoreRatio=minScoreRatio_;
		information=information_;
		if(mode==Mode.FREE_END_OVERHANG && scoring.kind!=FamilyAlignmentScoring.Kind.PODSUM){
			throw new IllegalArgumentException("Free-end evaluation requires explicit PODSUM scoring");
		}
		if(scoring.kind==FamilyAlignmentScoring.Kind.PODSUM){
			if(mode!=Mode.PIN_RIGHT_TRIM_LEFT && mode!=Mode.PIN_RIGHT_FULL_QUERY &&
					mode!=Mode.PIN_LEFT_TRIM_RIGHT && mode!=Mode.FREE_END_OVERHANG){
				throw new IllegalArgumentException("PODSUM requires pinned scoring or explicit free-end evaluation");
			}
			if(maxLength<2 || minPaired>maxLength-1 || information!=null){
				throw new IllegalArgumentException("PODSUM needs a two-residue window, a token-pair floor within it, and no residue information weights");
			}
		}
	}

	/** Derives a measurement gate without identity/ratio cutoffs or information measurement.
	 * Callers choose both span floors explicitly: proposal placement historically
	 * relaxes them, while nearest-family selection retains the configured floors.
	 * Keep scorer policy copies here so new policies cannot disappear in callers.
	 */
	public TailAlignmentGate measurementGate(final int minimumSpan, final int minimumPaired){
		assert(mode!=null && denominator!=null && scoring!=null) :
			"A derived measurement gate must retain its validated scoring and geometry binding";
		return new TailAlignmentGate(mode,denominator,maxLength,minimumSpan,0,0,null,scoring,minimumPaired,placementMatrix);
	}

	/** Construction explicitly binds its existing monomer matrix independently of PODSUM similarity. */
	public TailAlignmentGate withConsensusPlacement(final ProteinSubstitutionMatrix monomerMatrix){
		if(monomerMatrix==null){throw new IllegalArgumentException("Consensus placement needs an explicit monomer matrix");}
		if(matrix!=null && !matrix.same(monomerMatrix)){
			throw new IllegalArgumentException("Legacy residue construction must retain its own placement matrix");
		}
		return new TailAlignmentGate(mode,denominator,maxLength,minSpan,minIdentity,minScoreRatio,information,
			scoring,minPaired,monomerMatrix);
	}

	/** Proposal placement has no membership threshold; signed traces still require real paired residues. */
	public TailAlignmentGate consensusPlacementGate(){
		if(placementMatrix==null || (mode!=Mode.PIN_RIGHT_TRIM_LEFT && mode!=Mode.PIN_LEFT_TRIM_RIGHT)){
			throw new IllegalArgumentException("PODSUM consensus placement requires its explicit monomer matrix and a pinned trimming mode");
		}
		return new TailAlignmentGate(mode,denominator,maxLength,1,0,0,null,placementMatrix,0);
	}

	/** Compatibility for cached alignment metrics and nested gates, excluding acceptance cutoffs.
	 * Identical endpoint/span rules cannot make scores from another matrix reusable.
	 */
	public boolean sameGeometry(final TailAlignmentGate other){
		return other!=null && mode==other.mode && denominator==other.denominator &&
			maxLength==other.maxLength && minSpan==other.minSpan && minPaired==other.minPaired &&
			scoring.same(other.scoring);
	}

	/** Creates private reusable scoring scratch; never share a worker across threads. */
	public Worker newWorker(){return new Worker(this);}

	/** Applies this gate using its worker abstraction, preserving the existing residue path. */
	public TailAlignmentDecision decide(final byte[] query, final byte[] representative, final Worker worker){
		return decide(query, representative, worker, null);
	}

	/** Optional counts use the same selected path; the worker never owns acceptance thresholds. */
	public TailAlignmentDecision decide(final byte[] query, final byte[] representative, final Worker worker,
			final FamilyAlignmentCounts counts){
		if(worker==null){throw new IllegalArgumentException("Tail gate needs a private scoring worker");}
		if(!worker.matches(this)){throw new IllegalArgumentException("Scoring worker and gate policies differ");}
		if(scoring.kind==FamilyAlignmentScoring.Kind.PODSUM){return decideTokens(query,representative,worker,counts);}
		return decide(query, representative, worker.residue, counts);
	}

	/** Placement is not family acceptance, even when the monomer score happens to be positive. */
	public TailAlignmentDecision place(final byte[] query,final byte[] representative,final Worker worker){
		requireResidueTrace();
		if((mode!=Mode.PIN_RIGHT_TRIM_LEFT && mode!=Mode.PIN_LEFT_TRIM_RIGHT) ||
				worker==null || !worker.matches(this)){
			throw new IllegalArgumentException("Signed monomer placement requires matching pinned residue scratch");
		}
		HbmPositionModel.TailResult alignment;
		if(mode==Mode.PIN_LEFT_TRIM_RIGHT){
			worker.queryReversedResidues=Worker.reverseInto(query,worker.queryReversedResidues);
			worker.referenceReversedResidues=Worker.reverseInto(representative,worker.referenceReversedResidues);
			worker.residue.resetConsensus(worker.referenceReversedResidues);
			alignment=reverse(worker.residue.alignTailPlacement(worker.queryReversedResidues,maxLength,true),
				query.length,representative.length);
		}else{
			if(!worker.residue.matchesConsensus(representative)){
				throw new IllegalArgumentException("Signed monomer placement requires matching right-pinned residue scratch");
			}
			alignment=worker.residue.alignTailPlacement(query,maxLength,true);
		}
		if(alignment==null){throw new IllegalStateException("Signed monomer placement must return a real paired trace");}
		return evaluateTrace(query,representative,alignment,mode,null,true);
	}

	/** Signed dimer placement is separate from similarity acceptance and ignores its cutoffs.
	 * Aligns two encoded residue sequences as overlapping dimer tokens.
	 * Left-pinned mode anchors both starts. Right-pinned mode anchors both ends.
	 * In right-pinned mode, free-left token coordinates remain distinct from residue bounds.
	 * A placement requires at least one paired token and may have a negative score.
	 * The caller owns a private, already-reset token worker. Reset it to the supplied representative.
	 */
	public TailAlignmentDecision placeTokens(final byte[] query,final byte[] representative,final Worker worker){
		if(scoring.kind!=FamilyAlignmentScoring.Kind.PODSUM ||
				(mode!=Mode.PIN_RIGHT_TRIM_LEFT && mode!=Mode.PIN_LEFT_TRIM_RIGHT) ||
				worker==null || !worker.matches(this)){
			throw new IllegalArgumentException("Signed token placement requires a matching pinned PODSUM worker");
		}
		return scoreTokens(query,representative,worker,null,true);
	}

	/** Diagnostic-only PODSUM alignment with the biological left edge freed inside the accepted window. */
	public TailAlignmentDecision diagnoseLeftFreeTokens(final byte[] query,final byte[] representative,
			final Worker worker){
		if(scoring.kind!=FamilyAlignmentScoring.Kind.PODSUM || worker==null || !worker.matches(this)){
			throw new IllegalArgumentException("Unpinned token diagnostics require a matching PODSUM worker");
		}
		return scoreLeftFreeTokens(query,representative,worker);
	}

	/** Diagnostic-only PODSUM local alignment; production assignment must keep using {@link #decide}. */
	public TailAlignmentDecision diagnoseLocalTokens(final byte[] query,final byte[] representative,
			final Worker worker){
		if(scoring.kind!=FamilyAlignmentScoring.Kind.PODSUM || worker==null || !worker.matches(this)){
			throw new IllegalArgumentException("Local token diagnostics require a matching PODSUM worker");
		}
		return scoreUnpinnedTokens(query,representative,worker);
	}

	/** Worker-local model state behind the gate's scorer factory.
	 * Threshold-relaxed gates may share this worker sequentially when their scoring
	 * policy agrees. The existing decide overload checks that binding and reference.
	 */
	public static final class Worker{
		private Worker(final TailAlignmentGate gate){
			assert(gate!=null) : "Only a validated gate creates its private scoring worker";
			scoring=gate.scoring;matrix=gate.matrix;
			residue=scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20 ? new HbmPositionModel.ConsensusScorer(matrix) : null;
			symbol=residue==null ? new HbmPositionModel.SymbolConsensusScorer(scoring.dimerMatrix,scoring.gap) : null;
		}

		/** Replaces the active borrowed model through the existing copied residue profile when using residue scoring.
		 * The residue scorer resets that worker-owned profile in place and copies the representative.
		 * A PODSUM worker copies new representative residues. When the length and contents match
		 * the stored copy, reset returns without re-encoding the residues or rebuilding the profile. */
		public Worker resetConsensus(final byte[] representative){
			if(residue!=null){residue.resetConsensus(representative);return this;}
			if(referenceLength>0 && matchesReference(representative)){return this;}
			referenceLength=0;
			if(representative==null || representative.length<1){throw new IllegalArgumentException("PODSUM model needs nonempty residue input");}
			referenceTokens=grow(referenceTokens,Math.max(0,representative.length-1));
			final int count=OverlappingDimerSequence.encodeInto(representative,0,representative.length,referenceTokens);
			if(referenceResidues.length<representative.length){referenceResidues=new byte[representative.length];}
			System.arraycopy(representative,0,referenceResidues,0,representative.length);
			referenceLength=representative.length;
			if(count>0){
				referenceProfileReversed=true;
				referenceProfileLength=0;
				ensureSymbolProfile(false);
			}
			return this;
		}

		/** Scorer reuse depends on emissions/gaps, independently of relaxed acceptance floors. */
		public boolean matches(final TailAlignmentGate gate){
			return gate!=null && scoring.same(gate.scoring);
		}

		/** Borrowed model bytes must still match the profile copied at reset. */
		private boolean matchesReference(final byte[] reference){
			if(reference==null || referenceLength!=reference.length){return false;}
			for(int i=0;i<referenceLength;i++){if(referenceResidues[i]!=reference[i]){return false;}}
			return true;
		}

		private void ensureSymbolProfile(final boolean reversed){
			ensureSymbolProfile(reversed,referenceLength-1);
		}

		private void ensureSymbolProfile(final boolean reversed,final int count){
			if(symbol==null || referenceLength<2 || (referenceProfileReversed==reversed &&
					referenceProfileLength==count)){return;}
			if(count<1 || count>referenceLength-1){
				throw new IllegalArgumentException("Invalid active PODSUM reference token count: "+count);
			}
			final char[] source;
			if(reversed){
				referenceReversedTokens=grow(referenceReversedTokens,referenceLength-1);
				reverseInto(referenceTokens,referenceLength-1,referenceReversedTokens);
				source=referenceReversedTokens;
			}else{source=referenceTokens;}
			if(scoring.dimerMatrix.reduced()){
				referencePacked=grow(referencePacked,count);
				OverlappingDimerSequence.reduceInto(source,count,scoring.dimerMatrix,referencePacked);
				symbol.resetConsensus(referencePacked,count);
			}else{symbol.resetConsensus(source,count);}
			referenceProfileReversed=reversed;
			referenceProfileLength=count;
		}

		private static void reverseInto(final char[] input,final int count,final char[] out){
			for(int i=0,j=count-1;i<count;i++,j--){out[i]=input[j];}
		}

		private static byte[] reverseInto(final byte[] input,byte[] out){
			if(out==null || out.length!=input.length){out=new byte[input.length];}
			for(int i=0,j=input.length-1;i<input.length;i++,j--){out[i]=input[j];}
			return out;
		}

		private static char[] grow(final char[] buffer,final int count){return buffer.length>=count ? buffer : new char[count];}
		private static byte[] grow(final byte[] buffer,final int count){return buffer.length>=count ? buffer : new byte[count];}
		public final FamilyAlignmentScoring scoring;
		/** Legacy residue table only; PODSUM has no implicit residue fallback. */
		public final ProteinSubstitutionMatrix matrix;
		private final HbmPositionModel.ConsensusScorer residue;
		private final HbmPositionModel.SymbolConsensusScorer symbol;
		private char[] queryTokens=new char[0],referenceTokens=new char[0];
		private char[] queryReversedTokens=new char[0],referenceReversedTokens=new char[0];
		private byte[] queryPacked=new byte[0],referencePacked=new byte[0],referenceResidues=new byte[0];
		private byte[] queryReversedResidues,referenceReversedResidues;
		private int referenceLength,referenceProfileLength;
		private boolean referenceProfileReversed=false;
	}

	/** Scores original residues as overlapping tokens using the explicitly selected policy.
	 * Bounds remain residue intervals; the recorded operations and pair counts remain tokens.
	 */
	private TailAlignmentDecision decideTokens(final byte[] query,final byte[] representative,
			final Worker worker,final FamilyAlignmentCounts counts){
		if(mode==Mode.FREE_END_OVERHANG){
			if(counts!=null){throw new IllegalArgumentException("Residue counts are undefined for a PODSUM token trace");}
			return scoreUnpinnedTokens(query, representative, worker, true);
		}
		return scoreTokens(query,representative,worker,counts,false);
	}

	/** Frees biological-left in the accepted HEADS prefix window or the accepted right-pinned suffix window. */
	private TailAlignmentDecision scoreLeftFreeTokens(final byte[] query,final byte[] representative,
			final Worker worker){
		if(query==null || representative==null){
			throw new IllegalArgumentException("Left-free PODSUM diagnostics need non-null inputs");
		}
		if(!worker.matchesReference(representative)){
			throw new IllegalArgumentException("PODSUM worker differs from its supplied representative");
		}
		final boolean leftMode=mode==Mode.PIN_LEFT_TRIM_RIGHT;
		worker.queryTokens=Worker.grow(worker.queryTokens,Math.max(0,query.length-1));
		final int queryCount=OverlappingDimerSequence.encodeInto(query,0,query.length,worker.queryTokens);
		final int referenceCount=worker.referenceLength-1;
		if(queryCount==0 || referenceCount==0){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		if(leftMode){
			final int activeQueryCount=Math.min(queryCount,maxLength-1);
			final int activeReferenceCount=Math.min(referenceCount,maxLength-1);
			worker.ensureSymbolProfile(false,activeReferenceCount);
			final HbmPositionModel.TailResult alignment;
			if(scoring.dimerMatrix.reduced()){
				worker.queryPacked=Worker.grow(worker.queryPacked,activeQueryCount);
				OverlappingDimerSequence.reduceInto(worker.queryTokens,activeQueryCount,
					scoring.dimerMatrix,worker.queryPacked);
				alignment=worker.symbol.alignLocal(worker.queryPacked,activeQueryCount,true);
			}else{
				alignment=worker.symbol.alignLocal(worker.queryTokens,activeQueryCount,true);
			}
			if(alignment==null){
				return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
					-1,-1,-1,-1,0,0,0,0,0,0,0,null);
			}
			return evaluateTokens(worker,queryCount,referenceCount,alignment,false,false);
		}
		worker.ensureSymbolProfile(false);
		char[] querySymbols=worker.queryTokens;
		final HbmPositionModel.TailResult alignment;
		if(scoring.dimerMatrix.reduced()){
			worker.queryPacked=Worker.grow(worker.queryPacked,queryCount);
			OverlappingDimerSequence.reduceInto(querySymbols,queryCount,scoring.dimerMatrix,worker.queryPacked);
			alignment=worker.symbol.alignTail(worker.queryPacked,queryCount,maxLength-1,true,true);
		}else{
			alignment=worker.symbol.alignTail(querySymbols,queryCount,maxLength-1,true,true);
		}
		if(alignment==null){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		return evaluateTokens(worker,queryCount,referenceCount,
			alignment,false);
	}

	/** Encodes the same PODSUM tokens, then lets both endpoints float for diagnostic comparison only. */
	private TailAlignmentDecision scoreUnpinnedTokens(final byte[] query,final byte[] representative,
			final Worker worker){
		return scoreUnpinnedTokens(query, representative, worker, false);
	}

	/** Free-end evaluation reuses encoding and normalization, but never the local-reset recurrence. */
	private TailAlignmentDecision scoreUnpinnedTokens(final byte[] query, final byte[] representative,
			final Worker worker, final boolean boundaryOnly){
		if(query==null || representative==null){
			throw new IllegalArgumentException("Unpinned PODSUM diagnostics need non-null inputs");
		}
		if(boundaryOnly && (query.length>maxLength || representative.length>maxLength)){
			throw new IllegalArgumentException("Free-end evaluation must cover both complete inputs, without window cropping");
		}
		if(!worker.matchesReference(representative)){
			throw new IllegalArgumentException("PODSUM worker differs from its supplied representative");
		}
		worker.queryTokens=Worker.grow(worker.queryTokens,Math.max(0,query.length-1));
		final int queryCount=OverlappingDimerSequence.encodeInto(query,0,query.length,worker.queryTokens);
		final int referenceCount=worker.referenceLength-1;
		if(queryCount==0 || referenceCount==0){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		worker.ensureSymbolProfile(false);
		final HbmPositionModel.TailResult alignment;
		if(scoring.dimerMatrix.reduced()){
			worker.queryPacked=Worker.grow(worker.queryPacked,queryCount);
			OverlappingDimerSequence.reduceInto(worker.queryTokens,queryCount,scoring.dimerMatrix,worker.queryPacked);
			alignment=boundaryOnly ? worker.symbol.alignFreeEnds(worker.queryPacked, queryCount, true) :
				worker.symbol.alignLocal(worker.queryPacked,queryCount,true);
		}else{
			alignment=boundaryOnly ? worker.symbol.alignFreeEnds(worker.queryTokens, queryCount, true) :
				worker.symbol.alignLocal(worker.queryTokens,queryCount,true);
		}
		if(alignment==null){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		return evaluateTokens(worker,queryCount,referenceCount,alignment,false,false);
	}

	/** Encoding and reconstruction are shared; only the explicitly selected placement path is signed. */
	private TailAlignmentDecision scoreTokens(final byte[] query,final byte[] representative,
			final Worker worker,final FamilyAlignmentCounts counts,final boolean placement){
		if(counts!=null){
			counts.clear();
			throw new IllegalArgumentException("Residue alignment counts are undefined for a PODSUM token trace");
		}
		if(query==null || query.length<(placement ? 2 : 1) || representative==null ||
			representative.length<(placement ? 2 : minSpan)){
			throw new IllegalArgumentException(placement ? "Signed PODSUM placement needs at least one token on each side" :
				"PODSUM gate needs a nonempty query and a span-eligible representative");
		}
		if(!worker.matchesReference(representative)){
			throw new IllegalArgumentException("PODSUM worker differs from its supplied representative");
		}
		final boolean reversed=mode==Mode.PIN_LEFT_TRIM_RIGHT;
		worker.queryTokens=Worker.grow(worker.queryTokens,Math.max(0,query.length-1));
		final int queryCount=OverlappingDimerSequence.encodeInto(query,0,query.length,worker.queryTokens);
		final int referenceCount=worker.referenceLength-1;
		if(queryCount==0 || referenceCount==0){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		worker.ensureSymbolProfile(reversed);
		char[] querySymbols=worker.queryTokens;
		if(reversed){
			worker.queryReversedTokens=Worker.grow(worker.queryReversedTokens,queryCount);
			Worker.reverseInto(worker.queryTokens,queryCount,worker.queryReversedTokens);
			querySymbols=worker.queryReversedTokens;
		}
		final HbmPositionModel.TailResult alignment;
		if(scoring.dimerMatrix.reduced()){
			worker.queryPacked=Worker.grow(worker.queryPacked,queryCount);
			OverlappingDimerSequence.reduceInto(querySymbols,queryCount,scoring.dimerMatrix,worker.queryPacked);
			alignment=placement ? worker.symbol.alignTailPlacement(worker.queryPacked,queryCount,maxLength-1,true) :
				worker.symbol.alignTail(worker.queryPacked,queryCount,maxLength-1,true,
					mode!=Mode.PIN_RIGHT_FULL_QUERY);
		}else{
			alignment=placement ? worker.symbol.alignTailPlacement(querySymbols,queryCount,maxLength-1,true) :
				worker.symbol.alignTail(querySymbols,queryCount,maxLength-1,true,
					mode!=Mode.PIN_RIGHT_FULL_QUERY);
		}
		if(alignment==null){
			return TailAlignmentDecision.ofTokens(TailAlignmentDecision.Reason.NO_ALIGNMENT,0,
				-1,-1,-1,-1,0,0,0,0,0,0,0,null);
		}
		return evaluateTokens(worker,queryCount,referenceCount,
			reversed ? reverse(alignment,queryCount,referenceCount) : alignment,placement);
	}

	/** Reconstructs the selected token path before applying bounds, identity and ratio thresholds. */
	private TailAlignmentDecision evaluateTokens(final Worker worker,final int queryCount,
			final int referenceCount,final HbmPositionModel.TailResult alignment,final boolean placement){
		return evaluateTokens(worker,queryCount,referenceCount,alignment,placement,true);
	}

	/** Reconstructs the selected token path before applying bounds, identity and ratio thresholds. */
	private TailAlignmentDecision evaluateTokens(final Worker worker,final int queryCount,
			final int referenceCount,final HbmPositionModel.TailResult alignment,final boolean placement,
			final boolean requirePinned){
		final boolean leftPinned=mode==Mode.PIN_LEFT_TRIM_RIGHT;
		if(mode==Mode.FREE_END_OVERHANG &&
				((alignment.queryStart!=0 && alignment.start!=0) ||
				(alignment.queryEnd!=queryCount-1 && alignment.end!=referenceCount-1))){
			throw new IllegalArgumentException("Free-end token trace must connect sequence boundaries, never an interior local hit");
		}
		if(alignment.path==null || alignment.path.length==0 || (!placement && alignment.score<=0) ||
				alignment.queryStart<0 || alignment.queryEnd<alignment.queryStart ||
				alignment.queryEnd>=queryCount || alignment.start<0 || alignment.end<alignment.start ||
				alignment.end>=referenceCount ||
				(requirePinned && (leftPinned ? alignment.queryStart!=0 || alignment.start!=0 :
					alignment.queryEnd!=queryCount-1 || alignment.end!=referenceCount-1))){
			throw new IllegalArgumentException(placement ? "Signed PODSUM placement requires a recorded pinned path" :
				"PODSUM tail requires a positive recorded path consuming both active pinned endpoints");
		}
		if(placement && (leftPinned ?
				(alignment.queryEnd>=Math.min(queryCount,maxLength-1) ||
					alignment.end>=Math.min(referenceCount,maxLength-1)) :
				(alignment.queryStart<Math.max(0,queryCount-(maxLength-1)) ||
					alignment.start<Math.max(0,referenceCount-(maxLength-1))))){
			throw new IllegalArgumentException("Signed token placement must remain inside the configured suffix windows");
		}
		int q=alignment.queryStart,r=alignment.start,paired=0,identities=0;
		long score=0,alignedSelf=0;
		final long gap=(long)scoring.gap*HbmPositionModel.SCALE;
		for(byte op:alignment.path){
			if(op=='m'){
				if(q>=queryCount || r>=referenceCount){throw new IllegalArgumentException("PODSUM paired trace overrun");}
				final int originalQ=worker.queryTokens[q],originalR=worker.referenceTokens[r];
				final int a=scoring.dimerMatrix.mappedSymbol(originalQ),b=scoring.dimerMatrix.mappedSymbol(originalR);
				score+=(long)HbmPositionModel.SCALE*scoring.dimerMatrix.score(a,b);
				alignedSelf+=(long)HbmPositionModel.SCALE*scoring.dimerMatrix.score(a,a);
				final boolean equal=scoring.identityUnit==FamilyAlignmentScoring.IdentityUnit.ORIGINAL_DIMER_EXACT ?
					originalQ==originalR : a==b;
				if(equal){identities++;}
				paired++;q++;r++;
			}else if(op=='I'){
				if(q>=queryCount){throw new IllegalArgumentException("PODSUM query insertion overrun");}
				final int a=scoring.dimerMatrix.mappedSymbol(worker.queryTokens[q++]);
				alignedSelf+=(long)HbmPositionModel.SCALE*scoring.dimerMatrix.score(a,a);
				score-=gap;
			}else if(op=='D'){
				if(r>=referenceCount){throw new IllegalArgumentException("PODSUM reference deletion overrun");}
				r++;score-=gap;
			}else{throw new IllegalArgumentException("Unknown PODSUM path operation: "+(char)op);}
		}
		if(q!=alignment.queryEnd+1 || r!=alignment.end+1 || score!=alignment.score || paired==0){
			throw new IllegalArgumentException("PODSUM trace must reconstruct its score, paired support and endpoint consumption");
		}
		long denominatorSelf=alignedSelf;
		if(denominator==Denominator.FULL_QUERY){
			denominatorSelf=0;
			for(int i=0;i<queryCount;i++){
				final int a=scoring.dimerMatrix.mappedSymbol(worker.queryTokens[i]);
				denominatorSelf+=(long)HbmPositionModel.SCALE*scoring.dimerMatrix.score(a,a);
			}
		}
		final boolean ratioAvailable=alignedSelf>0 && denominatorSelf>0;
		if((!placement && !ratioAvailable) || alignedSelf<Integer.MIN_VALUE || denominatorSelf<Integer.MIN_VALUE ||
			alignedSelf>Integer.MAX_VALUE || denominatorSelf>Integer.MAX_VALUE){
			throw new IllegalArgumentException(placement ? "Signed PODSUM self-score diagnostics exceed the recorded integer range" :
				"PODSUM normalization requires positive self scores within the recorded integer range");
		}
		// The decision exposes availability; zero below is inactive storage, not a fabricated normalization.
		final double identity=identities/(double)alignment.path.length;
		final double ratio=ratioAvailable ? score/(double)denominatorSelf : 0;
		final int querySpan=alignment.queryEnd-alignment.queryStart+2;
		final int referenceSpan=alignment.end-alignment.start+2;
		final TailAlignmentDecision.Reason reason=placement ? TailAlignmentDecision.Reason.PLACEMENT :
			querySpan<minSpan ? TailAlignmentDecision.Reason.QUERY_SPAN_SHORT :
			referenceSpan<minSpan ? TailAlignmentDecision.Reason.REFERENCE_SPAN_SHORT :
			paired<minPaired ? TailAlignmentDecision.Reason.PAIRED_SPAN_SHORT :
			identity<minIdentity ? TailAlignmentDecision.Reason.IDENTITY_LOW :
			ratio<minScoreRatio ? TailAlignmentDecision.Reason.SCORE_RATIO_LOW : TailAlignmentDecision.Reason.ACCEPT;
		return TailAlignmentDecision.ofTokens(reason,alignment.score,alignment.queryStart,alignment.queryEnd,
			alignment.start,alignment.end,alignment.path.length,paired,identities,(int)alignedSelf,
			(int)denominatorSelf,identity,ratio,alignment.path);
	}

	private static HbmPositionModel.TailResult reverse(final HbmPositionModel.TailResult alignment,
			final int queryCount,final int referenceCount){
		if(alignment==null){return null;}
		final byte[] path=alignment.path==null ? null : new byte[alignment.path.length];
		if(path!=null){
			for(int i=0,j=path.length-1;i<path.length;i++,j--){path[i]=alignment.path[j];}
		}
		return new HbmPositionModel.TailResult(alignment.score,
			queryCount-1-alignment.queryEnd,queryCount-1-alignment.queryStart,
			referenceCount-1-alignment.end,referenceCount-1-alignment.start,path);
	}

	/** Builds the selected-matrix consensus scorer and applies this gate. */
	public TailAlignmentDecision decide(byte[] query,byte[] representative){
		if(scoring.kind==FamilyAlignmentScoring.Kind.PODSUM){
			return decide(query,representative,newWorker().resetConsensus(representative));
		}
		if(query==null || query.length<1){throw new IllegalArgumentException("Tail gate needs a nonempty query");}
		if(representative==null || representative.length<minSpan){
			throw new IllegalArgumentException("Representative is shorter than minSpan");
		}
		final HbmPositionModel model=HbmPositionModel.fromConsensus(representative,matrix);
		if(mode==Mode.PIN_RIGHT_OVERHANG_ONLY){
			return evaluate(query,representative,model.alignTailOverhang(query,maxLength,true));
		}else if(mode==Mode.PIN_RIGHT_TRIM_LEFT || mode==Mode.PIN_RIGHT_FULL_QUERY){
			return evaluate(query,representative,model.alignTail(query,maxLength,true,
				mode==Mode.PIN_RIGHT_TRIM_LEFT));
		}else if(mode==Mode.PIN_LEFT_TRIM_RIGHT){
			return evaluate(query,representative,model.alignHead(query,maxLength,true,true));
		}
		assert(mode==Mode.FULL_QUERY_UNPINNED) : "Unhandled tail alignment mode: "+mode;
		final HbmPositionModel.Result alignment=model.align(query,true);
		if(alignment.score<=0){return TailAlignmentDecision.reject(TailAlignmentDecision.Reason.NO_ALIGNMENT);}
		return evaluateTrace(query,representative,new HbmPositionModel.TailResult(alignment.score,
			0,query.length-1,alignment.start,alignment.end,alignment.path),mode);
	}

	/** Applies this gate with a worker-local scorer already reset to the representative bytes. */
	public TailAlignmentDecision decide(byte[] query,byte[] representative,HbmPositionModel.ConsensusScorer model){
		return decide(query,representative,model,null);
	}

	/** Optional caller-owned development counts; never changes the chosen path. */
	public TailAlignmentDecision decide(byte[] query,byte[] representative,HbmPositionModel.ConsensusScorer model,
			FamilyAlignmentCounts counts){
		requireResidueTrace();
		if(counts!=null){counts.clear();}
		if(model==null){throw new IllegalArgumentException("Tail gate needs a reusable consensus scorer");}
		if(!matrix.same(model.matrix)){throw new IllegalArgumentException("Consensus scorer and gate use different substitution matrices");}
		if(query==null || query.length<1){throw new IllegalArgumentException("Tail gate needs a nonempty query");}
		if(representative==null || representative.length<minSpan){
			throw new IllegalArgumentException("Representative is shorter than minSpan");
		}
		if(!model.matchesConsensus(representative)){
			throw new IllegalArgumentException("Reusable consensus scorer differs from representative");
		}
		if(mode==Mode.PIN_RIGHT_OVERHANG_ONLY){
			return evaluate(query,representative,model.alignTailOverhang(query,maxLength,true),counts);
		}else if(mode==Mode.PIN_RIGHT_TRIM_LEFT || mode==Mode.PIN_RIGHT_FULL_QUERY){
			return evaluate(query,representative,model.alignTail(query,maxLength,true,
				mode==Mode.PIN_RIGHT_TRIM_LEFT),counts);
		}else if(mode==Mode.PIN_LEFT_TRIM_RIGHT){
			return evaluate(query,representative,model.alignHead(query,maxLength,true,true),counts);
		}
		assert(mode==Mode.FULL_QUERY_UNPINNED) : "Unhandled tail alignment mode: "+mode;
		final HbmPositionModel.Result alignment=model.align(query,true);
		if(alignment.score<=0){return TailAlignmentDecision.reject(TailAlignmentDecision.Reason.NO_ALIGNMENT);}
		return evaluateTrace(query,representative,new HbmPositionModel.TailResult(alignment.score,
			0,query.length-1,alignment.start,alignment.end,alignment.path),mode,counts);
	}

	/** Evaluates a recorded {@link HbmPositionModel#alignTail} trace. */
	public TailAlignmentDecision evaluate(byte[] query,byte[] representative,HbmPositionModel.TailResult alignment){
		return evaluateTrace(query,representative,alignment,mode);
	}
	public TailAlignmentDecision evaluate(byte[] query,byte[] representative,HbmPositionModel.TailResult alignment,
			FamilyAlignmentCounts counts){
		return evaluateTrace(query,representative,alignment,mode,counts);
	}

	private TailAlignmentDecision evaluateTrace(byte[] query,byte[] representative,
			HbmPositionModel.TailResult alignment,Mode mode){
		return evaluateTrace(query,representative,alignment,mode,null);
	}
	private TailAlignmentDecision evaluateTrace(byte[] query,byte[] representative,
			HbmPositionModel.TailResult alignment,Mode mode,FamilyAlignmentCounts counts){
		return evaluateTrace(query,representative,alignment,mode,counts,false);
	}

	/** Signed proposal placements share every residue/path validity check but no similarity cutoff. */
	private TailAlignmentDecision evaluateTrace(byte[] query,byte[] representative,
			HbmPositionModel.TailResult alignment,Mode mode,FamilyAlignmentCounts counts,boolean placement){
		requireResidueTrace();
		if(counts!=null){counts.clear();}
		if(query==null || representative==null){
			throw new IllegalArgumentException("Tail gate needs non-null query and representative");
		}
		final boolean overhangOnly=mode==Mode.PIN_RIGHT_OVERHANG_ONLY;
		final boolean requireRightPinned=overhangOnly || mode==Mode.PIN_RIGHT_TRIM_LEFT || mode==Mode.PIN_RIGHT_FULL_QUERY;
		final boolean requireLeftPinned=mode==Mode.PIN_LEFT_TRIM_RIGHT;
		final boolean requireQueryEnd=mode!=Mode.PIN_LEFT_TRIM_RIGHT;
		if(alignment==null){return TailAlignmentDecision.reject(TailAlignmentDecision.Reason.NO_ALIGNMENT);}
		if(alignment.path==null || alignment.path.length<1 || (!overhangOnly && !placement && alignment.score<=0) ||
				alignment.queryStart<0 || alignment.queryStart>query.length ||
				alignment.queryEnd<alignment.queryStart-(overhangOnly ? 1 : 0) ||
				alignment.queryEnd>=query.length || alignment.start<0 ||
				alignment.start>representative.length || alignment.end<alignment.start-(overhangOnly ? 1 : 0) ||
				alignment.end>=representative.length ||
				(requireQueryEnd && alignment.queryEnd!=query.length-1) ||
				(requireRightPinned && alignment.end!=representative.length-1) ||
				(overhangOnly && alignment.queryStart!=Math.max(0,query.length-maxLength) &&
					alignment.start!=Math.max(0,representative.length-maxLength)) ||
				(requireLeftPinned && (alignment.queryStart!=0 || alignment.start!=0))){
			throw new IllegalArgumentException("Gate requires a "+(overhangOnly ? "signed" : "positive")+" recorded trace consuming the configured query edge"+
				(requireRightPinned ? " and ending at the reference endpoint" :
					requireLeftPinned ? " and starting at the reference endpoint" : " within the reference"));
		}
		final int querySpan=alignment.queryEnd-alignment.queryStart+1;
		if(querySpan<minSpan){return reject(TailAlignmentDecision.Reason.QUERY_SPAN_SHORT,alignment);}
		final int referenceSpan=alignment.end-alignment.start+1;
		if(referenceSpan<minSpan){return reject(TailAlignmentDecision.Reason.REFERENCE_SPAN_SHORT,alignment);}
		int q=alignment.queryStart, r=alignment.start, identities=0, paired=0, score=0, alignedSelf=0;
		double matchedInformation=0;
		for(byte op : alignment.path){
			if(op=='m'){
				if(q>=query.length || r>=representative.length){
					throw new IllegalArgumentException("Tail trace overran a paired column");
				}
				final byte qa=query[q], ra=representative[r];
				validateResidue(qa, "query", q);
				validateResidue(ra, "representative", r);
				if(counts!=null){counts.paired(qa,ra);}
				if(qa==ra && Blosum62.isStandard(qa)){
					identities++;
					if(information!=null){matchedInformation+=information.weight(qa);}
				}
				paired++;
				score+=HbmPositionModel.SCALE*matrix.score(qa,ra);
				alignedSelf+=HbmPositionModel.SCALE*matrix.score(qa,qa);
				q++; r++;
			}else if(op=='I'){
				if(q>=query.length){throw new IllegalArgumentException("Tail trace overran query insertion");}
				validateResidue(query[q], "query", q);
				alignedSelf+=HbmPositionModel.SCALE*matrix.score(query[q],query[q]);
				score-=HbmPositionModel.SCALE*matrix.linearGap;
				q++;
			}else if(op=='D'){
				if(r>=representative.length){throw new IllegalArgumentException("Tail trace overran representative deletion");}
				validateResidue(representative[r], "representative", r);
				if(counts!=null){counts.deleted(representative[r]);}
				score-=HbmPositionModel.SCALE*matrix.linearGap;
				r++;
			}else{
				throw new IllegalArgumentException("Unknown tail trace operation: "+(char)op);
			}
		}
		if(q!=alignment.queryEnd+1 || r!=alignment.end+1 || score!=alignment.score){
			throw new IllegalArgumentException("Recorded trace does not match its declared alignment");
		}
		final int self=denominator==Denominator.ALIGNED_QUERY ? alignedSelf : selfScore(query);
		if(alignedSelf<=0 || self<=0){throw new IllegalArgumentException("Query self-score must be positive");}
		if(counts!=null){counts.finish();}
		final double identity=identities/(double)alignment.path.length;
		final double scoreRatio=score/(double)self;
		if(placement){
			if(paired<1){throw new IllegalArgumentException("Monomer placement must contain a real residue pair");}
			return decision(TailAlignmentDecision.Reason.PLACEMENT,alignment,
				identities,paired,alignedSelf,self,identity,scoreRatio,0,false);
		}
		if(paired<minPaired){
			return decision(TailAlignmentDecision.Reason.PAIRED_SPAN_SHORT,alignment,
				identities,paired,alignedSelf,self,identity,scoreRatio,matchedInformation,information!=null);
		}
		if(overhangOnly && score<=0){
			return decision(TailAlignmentDecision.Reason.NONPOSITIVE_SCORE,alignment,
				identities,paired,alignedSelf,self,identity,scoreRatio,matchedInformation,information!=null);
		}
		if(identity<minIdentity){
			return decision(TailAlignmentDecision.Reason.IDENTITY_LOW,alignment,
				identities,paired,alignedSelf,self,identity,scoreRatio,matchedInformation,information!=null);
		}
		if(scoreRatio<minScoreRatio){
			return decision(TailAlignmentDecision.Reason.SCORE_RATIO_LOW,alignment,
				identities,paired,alignedSelf,self,identity,scoreRatio,matchedInformation,information!=null);
		}
		return decision(TailAlignmentDecision.Reason.ACCEPT,alignment,
			identities,paired,alignedSelf,self,identity,scoreRatio,matchedInformation,information!=null);
	}

	private static TailAlignmentDecision reject(TailAlignmentDecision.Reason reason,
			HbmPositionModel.TailResult alignment){
		return TailAlignmentDecision.of(reason,alignment.score,alignment.queryStart,
			alignment.queryEnd,alignment.start,alignment.end,0,0,0,0,0,0,0,null);
	}

	private static TailAlignmentDecision decision(TailAlignmentDecision.Reason reason,
			HbmPositionModel.TailResult alignment,int identities,int paired,
			int alignedSelf,int denominatorSelf,double identity,double ratio,
			double matchedInformation,boolean informationMeasured){
		return TailAlignmentDecision.of(reason,alignment.score,alignment.queryStart,
			alignment.queryEnd,alignment.start,alignment.end,alignment.path.length,
			paired,identities,alignedSelf,denominatorSelf,identity,ratio,alignment.path,
			matchedInformation,informationMeasured);
	}

	private int selfScore(byte[] query){
		int self=0;
		for(int i=0; i<query.length; i++){
			validateResidue(query[i], "query", i);
			self+=HbmPositionModel.SCALE*matrix.score(query[i],query[i]);
		}
		return self;
	}

	private static void validateResidue(byte residue,String side,int index){
		if(residue<0 || residue>Blosum62.X_CODE || residue==20){
			throw new IllegalArgumentException("Invalid "+side+" residue "+residue+" at "+index);
		}
	}

	public enum Mode {PIN_RIGHT_TRIM_LEFT, PIN_RIGHT_FULL_QUERY, PIN_LEFT_TRIM_RIGHT, FULL_QUERY_UNPINNED,
		PIN_RIGHT_OVERHANG_ONLY, FREE_END_OVERHANG}
	public enum Denominator {ALIGNED_QUERY, FULL_QUERY}

	public final Mode mode;
	public final Denominator denominator;
	public final int maxLength, minSpan, minPaired;
	public final double minIdentity, minScoreRatio;
	private final FamilyMatchInformation information;
	public final ProteinSubstitutionMatrix matrix;
	public final FamilyAlignmentScoring scoring;
	public final ProteinSubstitutionMatrix placementMatrix;

	/** Residue-only APIs cannot silently reinterpret token coordinates or fall back to residue scores. */
	private void requireResidueTrace(){
		if(scoring.kind!=FamilyAlignmentScoring.Kind.RESIDUE20){
			throw new IllegalArgumentException("A PODSUM gate requires its explicit token scoring worker");
		}
	}
}
