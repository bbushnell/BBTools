package prot;

import java.util.Arrays;

import dna.AminoAcid;
import map.IntHashSet;

/** Common ranked assignment for mutable construction and immutable runtime families.
 * Candidate sources supply evidence, descriptors supply captured model data, and this
 * class alone applies admission, ordering, filters and biological acceptance.
 * All mutable buffers belong to one query worker; model tokens are borrowed.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyAssignment{

	private FamilyAssignment(){}

	/*--------------------------------------------------------------*/
	/*----------------          Assignment          ----------------*/
	/*--------------------------------------------------------------*/

	/** Assigns one query without publishing membership or changing any family model.
	 * Results and ordered buffers remain valid until the next call using this workspace.
	 */
	public static void assign(ProteinSequence query,boolean gcAvailable,double queryGc,
			CandidateSource source,FamilyDescriptors descriptors,FamilyAssignmentOptions options,
			Workspace work,Result out){
		assign(query,gcAvailable,queryGc,source,descriptors,options,work,out,null);
	}

	/** An optional decision callback may veto an ordinary pass before winner capture/early stop.
	 * The existing result/selection policy is preserved. With firstPassingWinner, exhaustive
	 * observation cannot replace that winner or invoke later decision callbacks solely for measurement.
	 */
	public static void assign(ProteinSequence query,boolean gcAvailable,double queryGc,
			CandidateSource source,FamilyDescriptors descriptors,FamilyAssignmentOptions options,
			Workspace work,Result out,Acceptance refinement){
		require(query!=null && source!=null && descriptors!=null && options!=null && work!=null && out!=null,
			"Assignment requires a query, both adapters, bound options and worker-owned outputs");
		require(!work.busy,"Assignment workspace cannot serve overlapping or recursive queries");
		require(query.length()>=options.minQueryLength && query.length()<=options.maxQueryLength,
			"Query length lies outside the bound assignment interval");
		require(!gcAvailable || Double.isFinite(queryGc) && queryGc>=0 && queryGc<=1,
			"Available query GC must be a measured fraction in [0,1]");
		work.busy=true;
		try{
			out.clear(); work.candidates.clear(); work.uniqueIds.clear();work.pseudoPrepared=false;
			work.candidates.allowPreAddRejection=work.preAddReject && !work.verifyAdmission && out.measurements==null;
			work.generation++;
			prepareQuery(query,options,work);
			source.collect(query,work.candidates);
			final Candidates candidates=work.candidates;
			final ScoredAcceptance scoredRefinement=refinement instanceof ScoredAcceptance ?
				(ScoredAcceptance)refinement : null;
			final double hitRatio=scoredRefinement==null ? NO_HIT_RATIO : scoredRefinement.minHitRatio();
			final LengthAdmission lengthAdmission=scoredRefinement==null ? null : scoredRefinement.lengthAdmission();
			final RankAdmission rankAdmission=scoredRefinement==null ? null : scoredRefinement.rankAdmission();
			final int patience=scoredRefinement==null ? 0 : scoredRefinement.patience();
			final boolean hbmOnly=scoredRefinement!=null && scoredRefinement.hbmOnly();
			final PatienceExtension extension=scoredRefinement==null ? PatienceExtension.OFF : scoredRefinement.patienceExtension();
			require(hitRatio>=0 && hitRatio<=1,"Minimum hit ratio must be in [0,1]");
			require(patience>=0,"HBM patience must be nonnegative");
			require(patience==0 || out.measurements==null && !options.bestAlignedCompatibility,
				"Positive HBM patience is a first-passing selection policy, not an exhaustive or best-aligned diagnostic");
			require(!hbmOnly || patience>0 && out.diagnostics==null && out.measurements==null &&
				extension==PatienceExtension.OFF && options.queryCoverage==0,
				"HBM-only comparison requires fixed-rank HBM patience with ordinary diagnostics and coverage gates disabled");
			require(extension!=null && (extension==PatienceExtension.OFF || patience>0 && !out.retainPreXy
				&& out.diagnostics==null && (!extension.ratio || hitRatio>0)),
				"Patience extension requires positive patience, no diagnostic view, and a relative floor to bypass in ratio mode");
			require(rankAdmission==null || extension==PatienceExtension.OFF,
				"Pre-alignment candidate filtering requires a rank order that is complete before alignment");
			double relativeFloor=0;
			if(hitRatio>0){
				double best=0;
				for(int i=0;i<candidates.size;i++){
					best=Math.max(best,weightedHits(candidates,i,options));
				}
				relativeFloor=hitRatio*best;
			}
			if(candidates.preAddHitRejected>0){
				require(candidates.allowPreAddRejection && candidates.preAddHitFloor==options.hitFloor,
					"Pre-add rejections require this query's certified global floor and non-oracle mode");
				out.hitRejected=candidates.preAddHitRejected;
				if(out.diagnostics!=null){out.diagnostics.admission(options.hitFloor,candidates.preAddHitRejected);}
			}
			work.ensureCandidates(candidates.size);
			if(extension!=PatienceExtension.OFF){work.ensureExtension(candidates.size);}
			int deferred=0;
			for(int i=0;i<candidates.size;i++){
				require(work.uniqueIds.add(candidates.familyIds[i]),
					"Candidate source must merge member and consensus hits into one row per family");
				final double hits=weightedHits(candidates,i,options);
				require(Double.isFinite(hits) && hits>=0,"Weighted evidence must be finite and nonnegative");
				work.weightedHits[i]=hits;
				if(hits<options.hitFloor && !work.verifyAdmission &&
						descriptors.validateGlobalFloorRejection(candidates.familyIds[i],candidates.modelVersions[i])){
					if(out.diagnostics!=null){out.diagnostics.admission(options.hitFloor);}
					out.hitRejected++;continue;
				}
				final boolean complete=loadAdmission(descriptors,candidates,i,work.view);
				final FamilyView family=work.view;
				final double floor=family.hasHitFloor ? family.hitFloor : options.hitFloor;
				require(Double.isFinite(floor) && floor>=0,"Admission floors must be finite and nonnegative");
				assert(complete || !work.verifyAdmission || verifyAdmission(descriptors,candidates,i,floor,options,work)) :
					"FamilyDescriptors.loadAdmission must preserve load's captured-model admission contract";
				final double requiredHits=Math.max(floor,relativeFloor);
				if(out.diagnostics!=null){out.diagnostics.admission(requiredHits);}
				if(hits<requiredHits){
					out.hitRejected++;
					if(extension.ratio && hits>=floor){work.extensionOrder[deferred++]=i;}
					continue;
				}
				if(lengthAdmission!=null && !lengthAdmission.admit(candidates.familyIds[i],query.length())){continue;}
				source.afterHitAdmission(query,candidates,i);
				if(out.retainPreXy){
					rankCandidate(query,descriptors,candidates,i,complete,floor,lengthAdmission,options,work,gcAvailable,queryGc,hits);
					work.preXyOrder[out.preXyAdmitted++]=i;
				}
				if(options.appliesDiagonalFilter(hits) && candidates.diagonalFilterHits[i]<options.diagonalFilterHits){
					out.diagonalRejected++; continue;
				}
				if(!out.retainPreXy){
					rankCandidate(query,descriptors,candidates,i,complete,floor,lengthAdmission,options,work,gcAvailable,queryGc,hits);
				}
				work.order[out.admitted++]=i;
			}
			if(out.retainPreXy){sort(work,work.preXyOrder,out.preXyAdmitted);}
			sort(work,work.order,out.admitted);
			out.preXyWorkspace=out.retainPreXy ? work : null;out.preXyGeneration=work.generation;
			out.rankedWorkspace=work;out.rankedGeneration=work.generation;
			out.shortlist=Math.min(options.shortlist,out.admitted);
			final int[] shortlistOrder;
			if(rankAdmission==null || out.admitted==0){shortlistOrder=work.order;}
			else{
				screenRankedCandidates(rankAdmission,query.length(),work,out);
				shortlistOrder=work.screenedOrder;
			}
			work.ensureShortlist(out.shortlist);
			if(out.measurements!=null){out.measurements.reset(out.shortlist);}
			Arrays.fill(work.outcomes,0,out.shortlist,Outcome.UNVISITED);
			Arrays.fill(work.scalarFailures,0,out.shortlist,0);
			Arrays.fill(work.alignmentStates,0,out.shortlist,FamilyAlignmentMetric.State.NO_ALIGNMENT);
			// Filter the complete strict top set before early acceptance; never backfill.
			for(int rank=0;rank<out.shortlist;rank++){
				filterRank(descriptors,candidates,shortlistOrder[rank],options,work,out,rank,gcAvailable,queryGc);
			}
			if(out.eligible==0){return;}
			if(!hbmOnly){work.bindAlignment(options.alignmentMetric);}
			final int self=hbmOnly || options.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM ?
				0 : ProteinSearcher.selfScore(query);
			final boolean queryCoverageEnabled=options.queryCoverage>0;
			final boolean firstPassing=out.firstPassingWinner;
			int remainingPatience=-1,patienceScore=0;
			int limit=out.shortlist;
			for(int rank=0; ;rank++){
				if(rank==limit){
					if(extension==PatienceExtension.OFF || rank!=out.shortlist || out.familyId<0 || remainingPatience<=0){break;}
					final int room=extension.cap ? candidates.size-out.shortlist : options.shortlist-out.shortlist;
					if(room==0){break;}
					final int next=extensionOrder(query,source,descriptors,options,work,out,extension,deferred,
						lengthAdmission,gcAvailable,queryGc);
					limit=out.shortlist+Math.min(room,next);
					if(rank==limit){break;}
					out.strictFamilyIdAtExtension=out.familyId;
					work.ensureShortlist(limit);
					Arrays.fill(work.outcomes,rank,limit,Outcome.UNVISITED);
					Arrays.fill(work.alignmentStates,rank,limit,FamilyAlignmentMetric.State.NO_ALIGNMENT);
				}
				if(patience>0 && out.familyId>=0){
					if(remainingPatience==0){
						out.unvisitedAfterAccept=out.eligible-out.attempted;
						break;
					}
					remainingPatience--;
				}
				final boolean extended=rank>=out.shortlist;
				final int candidate=extended ? work.extensionOrder[rank-out.shortlist] : shortlistOrder[rank];
				if(extended){
					out.extendedVisited++;
					if(rank>=options.shortlist){out.visitedPastCap=true;}
					if(work.weightedHits[candidate]<relativeFloor){out.visitedBelowHitRatio=true;}
					filterRank(descriptors,candidates,candidate,options,work,out,rank,gcAvailable,queryGc);
				}
				if(work.outcomes[rank]!=Outcome.UNVISITED){continue;}
				load(descriptors,candidates,candidate,work.view);
				final FamilyView family=work.view;
				out.attempted++;
				if(!family.alignmentEnabled){
					work.outcomes[rank]=out.terminalOutcome=Outcome.ALIGNMENT_UNAVAILABLE;
					work.alignmentStates[rank]=out.terminalAlignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
					out.alignmentUnavailable++;continue;
				}
				final FamilyAlignmentMetric.Observation measured;
				final double identity,ratio;
				final Outcome outcome;
				if(hbmOnly){
					measured=null;identity=ratio=0;outcome=Outcome.REFINEMENT_ACCEPT;
				}else{
					validateThresholds(family);
					work.alignment.measure(query.enc,family.consensusEncoded,self,work.observation);
					measured=work.observation;
					if(measured.state==FamilyAlignmentMetric.State.INPUT_TOO_SHORT){out.inputSkips++;}
					else{out.alignmentCalls++;}
					if(!measured.measured()){
						if(out.measurements!=null){out.measurements.capture(rank,candidates.familyIds[candidate],
							out.alignmentCalls,measured,0,0);}
						work.outcomes[rank]=out.terminalOutcome=Outcome.ALIGNMENT_FAILED;
						work.alignmentStates[rank]=out.terminalAlignmentState=measured.state;
						out.alignmentFailed++;continue;
					}
					identity=identity(measured,family);
					ratio=family.floatMeasurements ? (float)measured.blosum() : measured.blosum();
					if(out.measurements!=null){out.measurements.capture(rank,candidates.familyIds[candidate],
						out.alignmentCalls,measured,identity,ratio);}
					if(out.diagnostics!=null){
						out.diagnostics.measure(identity>=family.identityLower,
							family.strictScoreCutoff ? ratio>family.scoreCutoff : ratio>=family.scoreCutoff,
							!family.requirePositiveScore || measured.rawScore>0);
					}
					outcome=queryCoverageEnabled ?
						acceptance(family,measured.rawScore,identity,ratio,
							queryCoverage(measured,query.length()),options.queryCoverage,options.queryCoverageRoutes) :
						acceptance(family,measured.rawScore,identity,ratio);
				}
				work.outcomes[rank]=out.terminalOutcome=outcome;
				work.alignmentStates[rank]=out.terminalAlignmentState=measured==null ? FamilyAlignmentMetric.State.NO_ALIGNMENT : measured.state;
				if(outcome==Outcome.IDENTITY_REJECT){out.identityRejected++;continue;}
				if(outcome==Outcome.QUERY_COVERAGE_REJECT){out.queryCoverageRejected++;continue;}
				if(outcome==Outcome.SCORE_REJECT){out.scoreRejected++;continue;}
				if(refinement!=null){
					if(patience==0 && firstPassing && out.familyId>=0){
						// A diagnostic tail observes ordinary alignment only, never re-enters the decision maker.
						work.outcomes[rank]=out.terminalOutcome=Outcome.REFINEMENT_SKIPPED;
						out.refinementSkipped++;continue;
					}
					out.refinementCalls++;
					if(!refinement.accept(query,candidates.familyIds[candidate],candidates.modelVersions[candidate],measured)){
						work.outcomes[rank]=out.terminalOutcome=Outcome.REFINEMENT_REJECT;
						out.refinementRejected++;continue;
					}
				}
				out.accepted++;
				if(patience>0){
					final int score=scoredRefinement.score();
					if(out.familyId<0 || score>patienceScore){
						patienceScore=score;remainingPatience=patience;
						out.capture(candidates,candidate,rank,out.attempted,identity,ratio,outcome,measured);
						scoredRefinement.selected();
					}
				}else if(out.familyId<0 || (!firstPassing && better(measured,candidates.familyIds[candidate],out))){
					out.capture(candidates,candidate,rank,out.attempted,identity,ratio,outcome,measured);
					if(scoredRefinement!=null){scoredRefinement.selected();}
				}
				if(patience==0 && !options.bestAlignedCompatibility && out.measurements==null){
					out.unvisitedAfterAccept=out.eligible-out.attempted;
					break;
				}
			}
			assert(out.attempted+out.unvisitedAfterAccept==out.eligible) :
				"Every post-filter candidate must be attempted or explicitly unvisited after acceptance";
		}finally{
			work.view.clear(); work.busy=false;
		}
	}

	/**
	 * Score the original order once, then fill the cap from survivors without spending patience.
	 *
	 * Screens even the ranks after the cap fills, recording vetoes across the admitted set.
	 */
	private static void screenRankedCandidates(final RankAdmission admission,final int queryLength,
			final Workspace work,final Result out){
		assert(out.admitted>0 && out.shortlist<=out.admitted) :
			"Pre-alignment screening requires a nonempty complete rank order before applying the cap";
		final int cap=out.shortlist;
		work.ensureScreened(out.admitted,cap);
		final double topHits=work.weightedHits[work.order[0]];
		int kept=0;
		for(int rank=0;rank<out.admitted;rank++){
			final int candidate=work.order[rank];
			if(admission.reject(work.candidates.familyIds[candidate],queryLength,rank,
					work.weightedHits[candidate],topHits,work.cosines[candidate],work.pivotScores[candidate])){
				work.screenedRanks[rank]=Result.REJECTED_BEFORE_SHORTLIST;
				out.rankRejected++;
			}else if(kept<cap){
				work.screenedRanks[rank]=kept;
				work.screenedOrder[kept++]=candidate;
			}else{work.screenedRanks[rank]=-1;}
		}
		out.rankFiltered=true;
		out.shortlist=kept;
	}
	/** Second-phase rows keep normal admission and ranking except the explicitly relaxed bounds. */
	private static int extensionOrder(final ProteinSequence query,final CandidateSource source,final FamilyDescriptors descriptors,
			final FamilyAssignmentOptions options,final Workspace work,final Result out,final PatienceExtension extension,
			final int deferred,final LengthAdmission lengthAdmission,final boolean gcAvailable,final double queryGc){
		final Candidates candidates=work.candidates;
		final int[] order=work.extensionOrder;
		int count=0;
		for(int i=0;i<deferred;i++){
			final int candidate=order[i];
			if(lengthAdmission!=null && !lengthAdmission.admit(candidates.familyIds[candidate],query.length())){continue;}
			final double hits=work.weightedHits[candidate];
			source.afterHitAdmission(query,candidates,candidate);
			if(options.appliesDiagonalFilter(hits) && candidates.diagonalFilterHits[candidate]<options.diagonalFilterHits){continue;}
			final boolean complete=loadAdmission(descriptors,candidates,candidate,work.view);
			final double floor=work.view.hasHitFloor ? work.view.hitFloor : options.hitFloor;
			assert hits>=floor : "Deferred relative-floor rows must preserve the absolute floor from FamilyAssignment.assign";
			rankCandidate(query,descriptors,candidates,candidate,complete,floor,lengthAdmission,options,work,gcAvailable,queryGc,hits);
			order[count++]=candidate;
		}
		if(extension.cap){
			final int tail=out.admitted-out.shortlist;
			System.arraycopy(work.order,out.shortlist,order,count,tail);
			count+=tail;
		}
		if(deferred>0){sort(work,order,count);}
		return count;
	}

	/** Scalar and GC gates apply equally to original and extended ranks. */
	private static void filterRank(final FamilyDescriptors descriptors,final Candidates candidates,final int candidate,
			final FamilyAssignmentOptions options,final Workspace work,final Result out,final int rank,
			final boolean gcAvailable,final double queryGc){
		load(descriptors,candidates,candidate,work.view);
		final FamilyView family=work.view;
		final int scalar=options.scalarGates ? scalarFailures(family,work) : 0;
		work.scalarFailures[rank]=scalar;
		if(scalar!=0){work.outcomes[rank]=Outcome.SCALAR_REJECT;out.scalarRejected++;}
		else if(!passesGc(family,options,gcAvailable,queryGc)){work.outcomes[rank]=Outcome.GC_REJECT;out.gcRejected++;}
		else{out.eligible++;}
	}

	/** Canonical query features are computed once, identically for both callers. */
	private static void prepareQuery(ProteinSequence query,FamilyAssignmentOptions options,Workspace work){
		require(options.scalarBounds!=null,"Combined25 assignment requires bound population normalization");
		if(work.raw.length<query.length()){work.raw=new byte[grow(query.length())];}
		for(int i=0;i<query.length();i++){
			final byte residue=query.enc[i];
			assert(Blosum62.isStandard(residue) || residue==Blosum62.X_CODE) :
				"ProteinSequence encoding permits only canonical residues or X";
			work.raw[i]=residue==Blosum62.X_CODE ? (byte)'X' : AminoAcid.numberToAcid[residue];
		}
		work.queryScalarMask=ConsensusScalars.computeScalarMask(work.raw,query.length(),work.queryScalars,0);
		work.spectrum.clear(); work.spectrum.add(work.raw,query.length());
		if(work.spectrum.total==0){Arrays.fill(work.queryDimers,0);}
		else{
			for(int i=0;i<400;i++){
				work.queryDimers[i]=(float)(work.spectrum.counts[i]/(double)work.spectrum.total);
			}
		}
		FamilyTailCascade.dimerRowSums(work.queryDimers,work.queryMonomers);
		options.scalarBounds.combineComputed(work.queryMonomers,true,work.queryScalars,
			work.queryScalarMask,work.queryCombined);
		work.queryCombinedNorm=FamilyTailCascade.combinedNorm(work.queryCombined);
	}

	/** Uses the production arithmetic verbatim at its ordinary coefficients. */
	private static double rankScore(double hits,double cosine,int length,double median,double hydro,double hydroWeight){
		if(hits>0 && hydroWeight==0.2){return FamilyHeuristicRanking.score(16,hits,cosine,length,median,hydro);}
		final double lengthTerm=hits==0 ? 0 : FamilyHeuristicRanking.score(6,hits,0,length,median);
		return lengthTerm+1.5*cosine+hydroWeight*hydro;
	}

	/** Undefined hydrophobicity is not a measured zero in an enabled rank term. */
	private static double hydrophobicity(Workspace work,FamilyView family){
		require((work.queryScalarMask&1)!=0,"Hydrophobicity ranking requires a defined query mean");
		return FamilyHeuristicRanking.hydrophobicitySimilarity(work.queryScalars[0],family.meanHydrophobicity);
	}

	/** Clears borrowed fields before every adapter call so absent values cannot leak. */
	private static void load(FamilyDescriptors descriptors,Candidates candidates,int index,FamilyView out){
		out.clear();
		descriptors.load(candidates.familyIds[index],candidates.modelVersions[index],out);
		require(out.consensusEncoded!=null && out.consensusEncoded.length>0,
			"A captured descriptor must expose its actual nonempty encoded consensus");
	}

	/** Loads admission fields while preserving validation for candidates rejected before ranking. */
	private static boolean loadAdmission(FamilyDescriptors descriptors,Candidates candidates,int index,FamilyView out){
		out.clear();
		final boolean complete=descriptors.loadAdmission(candidates.familyIds[index],candidates.modelVersions[index],out);
		require(out.consensusEncoded!=null && out.consensusEncoded.length>0,
			"A captured descriptor must expose its actual nonempty encoded consensus");
		return complete;
	}

	/** Testing oracle borrows the same token into separate scratch, including hit-rejected rows. */
	private static boolean verifyAdmission(FamilyDescriptors descriptors,Candidates candidates,int index,
			double floor,FamilyAssignmentOptions options,Workspace work){
		if(work.admissionCheck==null){work.admissionCheck=new FamilyView();}
		load(descriptors,candidates,index,work.admissionCheck);
		final double fullFloor=work.admissionCheck.hasHitFloor ? work.admissionCheck.hitFloor : options.hitFloor;
		assert(floor==fullFloor) :
			"Admission hook must equal the full descriptor's effective floor for the same captured token "+
			"(FamilyDescriptors.loadAdmission; FamilyAssignment.assign chooses family override before global floor); "+
			"family="+candidates.familyIds[index]+" hook="+floor+" full="+fullFloor;
		work.admissionCheck.clear();
		return true;
	}

	private static void validateRanking(FamilyView family){
		require(family.tieOrdinal>=0 && family.combined25!=null && family.combined25.length==25 &&
			Double.isFinite(family.combinedNorm) && family.combinedNorm>=0 &&
			Double.isFinite(family.medianLength) && family.medianLength>0,
			"Admitted model needs a stable ordinal, combined25 vector/norm and positive member median");
	}

	private static void rankCandidate(ProteinSequence query,FamilyDescriptors descriptors,Candidates candidates,
			int index,boolean complete,double floor,LengthAdmission lengthAdmission,FamilyAssignmentOptions options,Workspace work,
			boolean gcAvailable,double queryGc,double hits){
		final FamilyView family=work.view;
		if(!complete){
			load(descriptors,candidates,index,family);
			assert(floor==(family.hasHitFloor ? family.hitFloor : options.hitFloor)) :
				"FamilyDescriptors.loadAdmission and load must give the same captured-model floor "+
				"(FamilyAssignment.assign admission); family="+candidates.familyIds[index];
		}
		validateRanking(family);
		final double cosine=lengthAdmission==null ? FamilyTailCascade.combinedCosine(work.queryCombined,family.combined25,
			work.queryCombinedNorm,family.combinedNorm) : lengthAdmission.rankCosine(candidates.familyIds[index],query.length(),
			work.queryCombined,family.combined25,work.queryCombinedNorm,family.combinedNorm);
		final double hydro=options.hydroWeight==0 ? 0 : hydrophobicity(work,family);
		final double originalPivot=rankScore(hits,cosine,query.length(),family.medianLength,hydro,options.hydroWeight)+
			options.diagonalWeightC*candidates.diagonalScores[index]-gcPenalty(family,options,gcAvailable,queryGc)-
			(lengthAdmission==null ? 0 : lengthAdmission.rankPenalty(candidates.familyIds[index],query.length()));
		final double pivot=lengthAdmission==null ? originalPivot : lengthAdmission.rankPivot(
			candidates.familyIds[index],query.length(),hits,family.medianLength,cosine,originalPivot);
		int pseudo=0;
		if(options.pseudoRank!=FamilyAssignmentOptions.PseudoRank.OFF){
			require(family.pseudoK4Row!=null && candidates.pseudoQueryRow!=null,
				"Enabled pseudo ranking requires model-owned and query-owned K4 position rows");
			if(!work.pseudoPrepared){
				work.pseudo.prepareQuery(query.enc,candidates.pseudoQueryRow,candidates.pseudoQueryRowSize,
					options.alignmentMetric.scoring.dimerMatrix,options.alignmentMetric.scoring.gap);
				work.pseudoPrepared=true;
			}
			pseudo=FamilyPseudoAlignment.trimmedRaw(family.consensusEncoded,family.pseudoK4Row,work.pseudo);
		}
		final double rank=options.pseudoRank==FamilyAssignmentOptions.PseudoRank.SOLE ? pseudo :
			options.pseudoRank==FamilyAssignmentOptions.PseudoRank.ADDITIVE ? pivot+options.pseudoWeight*pseudo : pivot;
		require(Double.isFinite(rank),"Assignment ranking must not publish a nonfinite score");
		work.pseudoScores[index]=pseudo;work.pivotScores[index]=pivot;
		work.rankScores[index]=rank; work.cosines[index]=cosine; work.tieOrdinals[index]=family.tieOrdinal;
	}

	private static void validateThresholds(FamilyView family){
		require(family.identityUnits!=null && Double.isFinite(family.identityLower) &&
			Double.isFinite(family.scoreCutoff) && (!family.hasIdentityUpper || Double.isFinite(family.identityUpper)),
			"Enabled alignment requires explicit finite threshold data and identity units");
		final double maximum=family.identityUnits==IdentityUnits.FRACTION ? 1 : 100;
		require(!family.independentIdentityUpper || family.hasIdentityUpper && family.identityUnits==IdentityUnits.PERCENT &&
			family.identityUpper>=0 && family.identityUpper<=maximum,
			"Independent identity acceptance requires an explicit finite percent upper within0..100");
		require(family.identityLower>=0 && family.identityLower<=maximum &&
			(!family.hasIdentityUpper || family.independentIdentityUpper || family.identityUpper>=family.identityLower),
			"Identity thresholds must use the declared units; ordinary upper cannot precede lower");
	}

	/** Boundaries are data, never caller-specific predicates. */
	private static Outcome acceptance(FamilyView family,int rawScore,double identity,double ratio){
		return acceptance(family,rawScore,identity,ratio,1,0);
	}

	/** Boundaries are data, never caller-specific predicates. */
	private static Outcome acceptance(FamilyView family,int rawScore,double identity,double ratio,
			double queryCoverage,double minQueryCoverage){
		return acceptance(family,rawScore,identity,ratio,queryCoverage,minQueryCoverage,
			FamilyAssignmentOptions.QueryCoverageRoutes.IDENTITY);
	}

	/** Boundaries are data, never caller-specific predicates. */
	private static Outcome acceptance(FamilyView family,int rawScore,double identity,double ratio,
			double queryCoverage,double minQueryCoverage,FamilyAssignmentOptions.QueryCoverageRoutes routes){
		return acceptance(family.requirePositiveScore,family.hasIdentityUpper,family.strictScoreCutoff,
			family.identityLower,family.identityUpper,family.scoreCutoff,rawScore,identity,ratio,
			queryCoverage,minQueryCoverage,routes);
	}

	/** Shared gate predicate; grid callers change threshold data, never acceptance semantics. */
	private static Outcome acceptance(boolean positive,boolean upper,boolean strict,double lowerIdentity,
			double upperIdentity,double scoreCutoff,int rawScore,double identity,double ratio){
		return acceptance(positive,upper,strict,lowerIdentity,upperIdentity,scoreCutoff,rawScore,identity,ratio,1,0,
			FamilyAssignmentOptions.QueryCoverageRoutes.IDENTITY);
	}

	/** Shared gate predicate with a route-local query-span floor. */
	private static Outcome acceptance(boolean positive,boolean upper,boolean strict,double lowerIdentity,
			double upperIdentity,double scoreCutoff,int rawScore,double identity,double ratio,
			double queryCoverage,double minQueryCoverage,FamilyAssignmentOptions.QueryCoverageRoutes routes){
		if(positive && rawScore<=0){return Outcome.SCORE_REJECT;}
		final boolean identityEligible=upper && identity>upperIdentity;
		final boolean queryCoverageReject=queryCoverage<minQueryCoverage;
		if(identityEligible && !queryCoverageReject){return Outcome.IDENTITY_ACCEPT;}
		if(identity<lowerIdentity){return Outcome.IDENTITY_REJECT;}
		if(queryCoverageReject && routes==FamilyAssignmentOptions.QueryCoverageRoutes.BOTH){
			return Outcome.QUERY_COVERAGE_REJECT;
		}
		if(strict ? ratio>scoreCutoff : ratio>=scoreCutoff){return Outcome.SCORE_ACCEPT;}
		return identityEligible && queryCoverageReject ? Outcome.QUERY_COVERAGE_REJECT : Outcome.SCORE_REJECT;
	}

	/** Construction uses inclusive fraction/ratio lower gates and requires a positive raw score. */
	public static boolean acceptsConstructionMeasurement(final PairMeasurements measured,final int rank,
			final double identityLower,final double scoreCutoff){
		require(measured!=null && rank>=0 && rank<measured.size,
			"Construction grid must consume a retained rank from this completed query");
		return measured.states[rank]==FamilyAlignmentMetric.State.MEASURED &&
			acceptance(true,false,false,identityLower,0,scoreCutoff,measured.rawScores[rank],
				measured.identities[rank],measured.ratios[rank])==Outcome.SCORE_ACCEPT;
	}

	/** Construction fractions avoid a percent roundtrip; runtime keeps its float cast. */
	private static double identity(FamilyAlignmentMetric.Observation observed,FamilyView family){
		final double value=family.identityUnits==IdentityUnits.FRACTION ?
			observed.identities/(double)observed.columns : observed.identityPct();
		return family.floatMeasurements ? (float)value : value;
	}

	private static double queryCoverage(FamilyAlignmentMetric.Observation observed,int queryLength){
		return (observed.queryEnd-observed.queryStart+1)/(double)queryLength;
	}

	/** Compatibility selection preserves the original ratio/identity/raw-score/ID order. */
	private static boolean better(FamilyAlignmentMetric.Observation observed,int id,Result best){
		int comparison=Double.compare(observed.blosum(),best.measuredRatio);
		if(comparison!=0){return comparison>0;}
		comparison=Double.compare(observed.identities/(double)observed.columns,best.measuredIdentityFraction);
		if(comparison!=0){return comparison>0;}
		if(observed.rawScore!=best.rawScore){return observed.rawScore>best.rawScore;}
		return id<best.familyId;
	}

	/** Missing intervals stay absent; consensus validity is a different mask. */
	private static int scalarFailures(FamilyView family,Workspace work){
		require((family.scalarGateMask&~ConsensusScalars.ALL_DEFINED)==0,"Scalar gate mask must contain five bits");
		final int enabled=family.scalarGateMask&work.queryScalarMask;
		if(enabled==0){return 0;}
		require(family.scalarBounds!=null && family.scalarBounds.length==10,
			"Enabled scalar gates require five actual inclusive interval pairs");
		int failures=0;
		for(int i=0;i<5;i++){
			if((enabled&(1<<i))==0){continue;}
			final double low=family.scalarBounds[2*i],high=family.scalarBounds[2*i+1];
			require(Double.isFinite(low) && Double.isFinite(high) && low<=high,
				"Enabled scalar interval must have finite ordered endpoints");
			if(work.queryScalars[i]<low || work.queryScalars[i]>high){failures|=1<<i;}
		}
		return failures;
	}

	private static double gcPenalty(FamilyView family,FamilyAssignmentOptions options,boolean available,double gc){
		final FamilyGcPolicy policy=options.gcPolicy;
		policy.requireDescriptor(family.gcPolicy,family.gcAvailable,family.gcFilterEnabled);
		if(!policy.enabled() || !available || !family.gcAvailable){return 0;}
		require(Double.isFinite(family.gcMean) && family.gcMean>=0 && family.gcMean<=1,
			"Available family GC must be a measured fraction");
		return FamilyGcPolicy.rankingPenalty(policy.lambda,policy.exponent,gc,family.gcMean);
	}

	private static boolean passesGc(FamilyView family,FamilyAssignmentOptions options,boolean available,double gc){
		final FamilyGcPolicy policy=options.gcPolicy;
		policy.requireDescriptor(family.gcPolicy,family.gcAvailable,family.gcFilterEnabled);
		if(!policy.enabled() || !available || !family.gcFilterEnabled){return true;}
		require(Double.isFinite(family.gcLower) && Double.isFinite(family.gcUpper) && family.gcLower<=family.gcUpper,
			"Enabled GC filter requires actual finite inclusive bounds");
		return gc>=family.gcLower && gc<=family.gcUpper;
	}

	/** Primitive stable merge sort over candidate indexes; scratch grows only as needed. */
	private static void sort(Workspace work,int[] order,int count){
		for(int width=1;width<count;width=width>count/2 ? count : width*2){
			for(int start=0;start<count;){
				final int middle=start+Math.min(width,count-start);
				final int end=middle+Math.min(width,count-middle);
				int left=start,right=middle,dest=start;
				while(left<middle && right<end){
					work.sortScratch[dest++]=compare(work,order[left],order[right])<=0 ?
						order[left++] : order[right++];
				}
				while(left<middle){work.sortScratch[dest++]=order[left++];}
				while(right<end){work.sortScratch[dest++]=order[right++];}
				start=end;
			}
			System.arraycopy(work.sortScratch,0,order,0,count);
		}
		assert(count==0 || order[0]>=0) : "Sorted indexes refer to collected candidates";
	}

	private static int compare(Workspace work,int a,int b){
		int comparison=Double.compare(work.rankScores[b],work.rankScores[a]);
		if(comparison!=0){return comparison;}
		comparison=Integer.compare(work.tieOrdinals[a],work.tieOrdinals[b]);
		return comparison!=0 ? comparison : Integer.compare(work.candidates.familyIds[a],work.candidates.familyIds[b]);
	}

	private static int grow(int needed){
		require(needed>=0 && needed<=Integer.MAX_VALUE-8,"Assignment buffer exceeds supported Java array size");
		return (int)Math.min(Integer.MAX_VALUE-8,Math.max(16L,needed+(needed>>>1)));
	}

	private static void require(boolean condition,String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Adapter Contracts      ----------------*/
	/*--------------------------------------------------------------*/

	/** Identity of an existing immutable captured model, not an integer posting generation. */
	public interface ModelVersion{}

	/** Deliberate acceptance policy, NOT a measurement observer. False continues ranked traversal.
	 * Called for ordinary passing pairs, or directly in explicit HBM-only mode with measured=null.
	 * In both cases a winner is still being selected. The query,
	 * captured model token and ordinary observation are borrowed read-only for this call; do not
	 * retain/mutate them or recursively use the assignment worker. Runtime IDs are live ordinals;
	 * the captured FamilyReference carries permanent identity. Exceptions propagate to the caller.
	 * A true return preserves ordinary scores; it does not install a new best-score ordering.
	 */
	public interface Acceptance{
		boolean accept(ProteinSequence query,int familyId,ModelVersion modelVersion,FamilyAlignmentMetric.Observation measured);
	}

	/** HBM-scored acceptance supplies a bounded-patience selection score. Positive
	 * patience visits that many ranked rows after the current strictly highest
	 * accepted score; ties do not reset the bound. score() is valid only after
	 * accept(...) returns true, and selected() is called when the result captures
	 * that accepted candidate as the shared winner.
	 */
	public interface ScoredAcceptance extends Acceptance{
		default int patience(){return 0;}
		/** Skips ordinary pair alignment and passes null to accept; requires positive patience.
		 * Winner alignment fields stay at their reset values, not measured zero scores. */
		default boolean hbmOnly(){return false;}
		default double minHitRatio(){return NO_HIT_RATIO;}
		default PatienceExtension patienceExtension(){return PatienceExtension.OFF;}
		default LengthAdmission lengthAdmission(){return null;}
		default RankAdmission rankAdmission(){return null;}
		int score();
		default void selected(){}
	}

	public enum PatienceExtension{
		OFF(false,false), CAP(true,false), RATIO(false,true), BOTH(true,true);

		PatienceExtension(final boolean cap_,final boolean ratio_){cap=cap_;ratio=ratio_;}
		final boolean cap,ratio;
	}

	/**
	 * Optional veto over the original ranked candidates, before the shortlist cap and ordinary alignment.
	 *
	 * The admitted rank is zero-based. The reference topHits remains the weighted hit
	 * count of the original first-ranked candidate even if that candidate is rejected.
	 * True rejects the current row. Survivors retain their order.
	 */
	public interface RankAdmission{
		boolean reject(int familyOrdinal,int queryLength,int admittedRank,double hits,double topHits,double cosine,double pivot);
	}

	/** Optional veto immediately after the hit floors, before ranking and the shortlist cap. */
	public interface LengthAdmission{
		boolean admit(int familyOrdinal,int queryLength);
		/** Subtracted from the ordinary pivot after its GC term, before rankPivot can replace it. */
		default double rankPenalty(int familyOrdinal,int queryLength){return 0;}
		/**
		 * Optional component reweighting; the default returns the exact existing pivot without arithmetic.
		 *
		 * Runs after the other pivot terms and rankPenalty.
		 */
		default double rankPivot(int familyOrdinal,int queryLength,double hits,double median,double cosine,double pivot){return pivot;}
		/**
		 * Optional replacement of cosine only; callers retain the existing pivot coefficients and admission.
		 *
		 * The query and reference arrays are borrowed read-only.
		 */
		default double rankCosine(int familyOrdinal,int queryLength,double[] query,double[] reference,double qNorm,double rNorm){
			return FamilyTailCascade.combinedCosine(query,reference,qNorm,rNorm);
		}
	}
	public static final double NO_HIT_RATIO=0;
	private static double weightedHits(final Candidates rows,final int i,final FamilyAssignmentOptions options){
		return options.memberWeightA*rows.memberHits[i]+options.consensusWeightB*rows.consensusHits[i];
	}

	/** Emits unique raw evidence rows before ranking or top-cap selection. A certified runtime
	 * source may account for globally hit-rejected rows without materializing their full storage. */
	public interface CandidateSource{
		void collect(ProteinSequence query,Candidates out);

		/** Optional side evidence for rows that passed the exact common H gate. */
		default void afterHitAdmission(ProteinSequence query,Candidates candidates,int index){}
	}

	/** Borrows fields from the supplied token; never looks up a newer model by ID. */
	public interface FamilyDescriptors{
		void load(int familyId,ModelVersion modelVersion,FamilyView out);

		/** Called only for finite hits below the global floor. True certifies no family override
		 * can admit such a row, and validates the captured token/nonempty consensus without filling a view.
		 * A bound raise-only family floor retains this shortcut; a lowering override does not.
		 * False preserves loadAdmission, including all construction and family-dependent adapters.
		 */
		default boolean validateGlobalFloorRejection(int familyId,ModelVersion modelVersion){return false;}

		/** Fills consensus and the same optional hit floor as load, validating the same captured token.
		 * Return true only when the complete descriptor is already loaded. The default preserves
		 * existing adapters with one full load; false defers remaining fields until after admission.
		 * The supplied view is cleared by the caller before either method is invoked.
		 */
		default boolean loadAdmission(int familyId,ModelVersion modelVersion,FamilyView out){
			load(familyId,modelVersion,out);
			return true;
		}
	}

	/** Explicit units prevent construction fractions from masquerading as runtime percents. */
	public enum IdentityUnits{FRACTION,PERCENT}

	/** Per-shortlist disposition; UNVISITED is distinct from rejected and measured. */
	public enum Outcome{
		UNVISITED,SCALAR_REJECT,GC_REJECT,ALIGNMENT_UNAVAILABLE,ALIGNMENT_FAILED,
		IDENTITY_REJECT,QUERY_COVERAGE_REJECT,SCORE_REJECT,IDENTITY_ACCEPT,SCORE_ACCEPT,
		REFINEMENT_REJECT,REFINEMENT_SKIPPED,REFINEMENT_ACCEPT
	}

	/** Reusable primitive candidate buffer with borrowed typed model tokens. */
	public static final class Candidates{
		/** Adds one captured row. The common function checks cross-row uniqueness. */
		public void add(int id,int member,int consensus,double diagonal,ModelVersion version){
			require(id>=0 && member>=0 && consensus>=0 && Double.isFinite(diagonal) && diagonal>=0 && version!=null,
				"Raw candidates require nonnegative evidence and a captured model token");
			if(size==familyIds.length){ensureCapacity(size+1);}
			familyIds[size]=id;memberHits[size]=member;consensusHits[size]=consensus;
			diagonalScores[size]=diagonal;diagonalMatches[size]=diagonalCountY1[size]=0;
			diagonalCountY3[size]=diagonalCountY6[size]=diagonalFilterHits[size]=0;
			diagonalRelativeY0[size]=diagonalRelativeY1[size]=diagonalRelativeY3[size]=-1;
			diagonalAbsoluteY0[size]=diagonalAbsoluteY1[size]=diagonalAbsoluteY3[size]=-1;
			diagonalGraduated3_20[size]=diagonalGraduated2_25[size]=-1;
			diagonalExplicitCounts[size]=false;
			modelVersions[size]=version;size++;
		}
		public void setDiagonal(int index,ddl.DDLFamilySearch.DiagonalResult result){
			require(index>=0 && index<size && result!=null,"Diagonal evidence must target a collected candidate row");
			diagonalScores[index]=result.score;
			diagonalMatches[index]=result.matches;diagonalCountY1[index]=result.countY1;
			diagonalCountY3[index]=result.countY3;diagonalCountY6[index]=result.countY6;
			diagonalFilterHits[index]=result.filterHits;
			diagonalRelativeY0[index]=result.relativeY0;
			diagonalRelativeY1[index]=result.relativeY1;
			diagonalRelativeY3[index]=result.relativeY3;
			diagonalAbsoluteY0[index]=result.absoluteY0;
			diagonalAbsoluteY1[index]=result.absoluteY1;
			diagonalAbsoluteY3[index]=result.absoluteY3;
			diagonalGraduated3_20[index]=result.graduated3_20;
			diagonalGraduated2_25[index]=result.graduated2_25;
			diagonalExplicitCounts[index]=result.explicitCounts;
		}
		/** Clears retained tokens so old model versions can be reclaimed after a query. */
		public void clear(){
			Arrays.fill(modelVersions,0,size,null);size=0;pseudoQueryRow=null;pseudoQueryRowSize=0;
			preAddHitRejected=0;preAddHitFloor=0;allowPreAddRejection=false;
		}
		/** Physical unique-family pool includes certified rejections omitted from row storage. */
		public int collectedCount(){return Math.addExact(size,preAddHitRejected);}

		/** Runtime adapters call this only after complete union, uniqueness and capture validation. */
		void rejectBeforeAdd(final double floor){
			require(allowPreAddRejection && Double.isFinite(floor) && floor>=0 &&
				(preAddHitRejected==0 || preAddHitFloor==floor),
				"Pre-add accounting must retain one certified global floor for this query");
			preAddHitRejected=Math.addExact(preAddHitRejected,1);preAddHitFloor=floor;
		}
		/** Account once for unique touched rows excluded by a certified constant-floor collector. */
		void rejectBeforeAdd(final double floor,final int count){
			require(allowPreAddRejection && count>=0 && Double.isFinite(floor) && floor>=0 &&
				(preAddHitRejected==0 || preAddHitFloor==floor),
				"Bulk pre-add accounting requires a nonnegative unique-row count and one certified global floor");
			if(count==0){return;}
			preAddHitRejected=Math.addExact(preAddHitRejected,count);preAddHitFloor=floor;
		}
		public void ensureCapacity(int needed){
			if(needed<=familyIds.length){return;}
			final int capacity=grow(needed);
			familyIds=Arrays.copyOf(familyIds,capacity);memberHits=Arrays.copyOf(memberHits,capacity);
			consensusHits=Arrays.copyOf(consensusHits,capacity);diagonalScores=Arrays.copyOf(diagonalScores,capacity);
			diagonalMatches=Arrays.copyOf(diagonalMatches,capacity);
			diagonalCountY1=Arrays.copyOf(diagonalCountY1,capacity);
			diagonalCountY3=Arrays.copyOf(diagonalCountY3,capacity);
			diagonalCountY6=Arrays.copyOf(diagonalCountY6,capacity);
			diagonalFilterHits=Arrays.copyOf(diagonalFilterHits,capacity);
			diagonalRelativeY0=Arrays.copyOf(diagonalRelativeY0,capacity);
			diagonalRelativeY1=Arrays.copyOf(diagonalRelativeY1,capacity);
			diagonalRelativeY3=Arrays.copyOf(diagonalRelativeY3,capacity);
			diagonalAbsoluteY0=Arrays.copyOf(diagonalAbsoluteY0,capacity);
			diagonalAbsoluteY1=Arrays.copyOf(diagonalAbsoluteY1,capacity);
			diagonalAbsoluteY3=Arrays.copyOf(diagonalAbsoluteY3,capacity);
			diagonalGraduated3_20=Arrays.copyOf(diagonalGraduated3_20,capacity);
			diagonalGraduated2_25=Arrays.copyOf(diagonalGraduated2_25,capacity);
			diagonalExplicitCounts=Arrays.copyOf(diagonalExplicitCounts,capacity);
			modelVersions=Arrays.copyOf(modelVersions,capacity);
		}
		public int size;
		/** Package-local capability/accounting; generic sources retain ordinary row validation. */
		boolean allowPreAddRejection;
		private int preAddHitRejected;
		private double preAddHitFloor;
		/** Borrowed sorted K4 query row; an adapter supplies it before the first admitted ranking. */
		public int[] pseudoQueryRow;
		public int pseudoQueryRowSize;
		public int[] familyIds=new int[16],memberHits=new int[16],consensusHits=new int[16];
		public int[] diagonalMatches=new int[16],diagonalCountY1=new int[16];
		public int[] diagonalCountY3=new int[16],diagonalCountY6=new int[16],diagonalFilterHits=new int[16];
		public int[] diagonalRelativeY0=new int[16],diagonalRelativeY1=new int[16],diagonalRelativeY3=new int[16];
		public int[] diagonalAbsoluteY0=new int[16],diagonalAbsoluteY1=new int[16],diagonalAbsoluteY3=new int[16];
		public int[] diagonalGraduated3_20=new int[16],diagonalGraduated2_25=new int[16];
		public double[] diagonalScores=new double[16];
		public boolean[] diagonalExplicitCounts=new boolean[16];
		public ModelVersion[] modelVersions=new ModelVersion[16];
	}

	/** Borrowed view of one captured model. Global construction thresholds may be filled
	 * by its descriptor adapter after loading the model-owned fields. Acceptance policy is separate. */
	public static final class FamilyView{
		public void clear(){
			consensusEncoded=null;combined25=null;scalarBounds=null;pseudoK4Row=null;
			combinedNorm=medianLength=meanHydrophobicity=0;tieOrdinal=-1;
			consensusScalarValidityMask=scalarGateMask=0;
			hasHitFloor=alignmentEnabled=hasIdentityUpper=floatMeasurements=strictScoreCutoff=requirePositiveScore=false;
			independentIdentityUpper=false;
			hitFloor=identityLower=identityUpper=scoreCutoff=0;identityUnits=null;
			gcAvailable=gcFilterEnabled=false;gcMean=gcLower=gcUpper=0;gcPolicy=null;
		}
		public byte[] consensusEncoded;
		/** Optional model-owned K4 row, required only by enabled pseudo ranking. */
		public int[] pseudoK4Row;
		public double[] combined25,scalarBounds;
		public double combinedNorm,medianLength,meanHydrophobicity;
		public int tieOrdinal=-1,consensusScalarValidityMask,scalarGateMask;
		public boolean hasHitFloor,alignmentEnabled,hasIdentityUpper,floatMeasurements,strictScoreCutoff,requirePositiveScore;
		/** Explicit evaluation baseline only: upper may precede lower; acceptance order stays unchanged. */
		public boolean independentIdentityUpper;
		public double hitFloor,identityLower,identityUpper,scoreCutoff;
		public IdentityUnits identityUnits;
		/** Exact captured policy, never looked up by a later family ordinal. */
		public FamilyGcPolicy gcPolicy;
		public boolean gcAvailable,gcFilterEnabled;
		public double gcMean,gcLower,gcUpper;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Worker State         ----------------*/
	/*--------------------------------------------------------------*/

	/** One worker's reusable buffers, rank order and strict-shortlist dispositions. */
	public static final class Workspace{
		/** Optional assertion oracle is enabled only in explicit diagnostic JVMs. */
		public Workspace(){this(Boolean.getBoolean("bbgap.assignment.verifyAdmission"));}

		/** Allows finite fixtures to compare the fast hook with the full captured descriptor. */
		public Workspace(final boolean verifyAdmission_){
			verifyAdmission=verifyAdmission_;
			preAddReject=Boolean.parseBoolean(System.getProperty("bbgap.assignment.preAddReject","true"));
		}

		private void ensureCandidates(int needed){
			if(needed<=order.length){return;}
			final int capacity=grow(needed);
			order=new int[capacity];preXyOrder=new int[capacity];sortScratch=new int[capacity];tieOrdinals=new int[capacity];
			weightedHits=new double[capacity];rankScores=new double[capacity];cosines=new double[capacity];
			pseudoScores=new int[capacity];pivotScores=new double[capacity];
		}
		private void ensureShortlist(int needed){
			if(needed<=outcomes.length){return;}
			final int capacity=grow(needed);
			outcomes=Arrays.copyOf(outcomes,capacity);scalarFailures=Arrays.copyOf(scalarFailures,capacity);
			alignmentStates=Arrays.copyOf(alignmentStates,capacity);
		}
		private void ensureExtension(int needed){
			if(needed>extensionOrder.length){extensionOrder=new int[grow(needed)];}
		}
		private void ensureScreened(final int admitted,final int cap){
			if(admitted>screenedRanks.length){screenedRanks=new int[grow(admitted)];}
			if(cap>screenedOrder.length){screenedOrder=new int[grow(cap)];}
		}
		private void bindAlignment(FamilyAlignmentMetric metric){
			require(metric!=null,"Assignment options must name the alignment geometry and score policy");
			if(alignmentMetric!=metric){alignmentMetric=metric;alignment=metric.newWorker();}
		}
		public final Candidates candidates=new Candidates();
		public int[] order=new int[16],preXyOrder=new int[16],tieOrdinals=new int[16];
		public double[] weightedHits=new double[16],rankScores=new double[16],cosines=new double[16];
		public int[] pseudoScores=new int[16];
		public double[] pivotScores=new double[16];
		public Outcome[] outcomes=new Outcome[16];
		public FamilyAlignmentMetric.State[] alignmentStates=new FamilyAlignmentMetric.State[16];
		public int[] scalarFailures=new int[16];
		public final double[] queryCombined=new double[25],queryScalars=new double[5];
		public double queryCombinedNorm;
		public int queryScalarMask;
		private final FamilyView view=new FamilyView();
		private final boolean verifyAdmission;
		/** Adopted pre-add rejection; explicit false retains the prior path for comparisons. */
		private final boolean preAddReject;
		private FamilyView admissionCheck;
		private final ProteinSpectrum.Spectrum spectrum=new ProteinSpectrum.Spectrum(2);
		private final IntHashSet uniqueIds=new IntHashSet();
		private final float[] queryDimers=new float[400],queryMonomers=new float[20];
		private byte[] raw=new byte[0];
		private int[] sortScratch=new int[16];
		private int[] extensionOrder=new int[0];
		private int[] screenedRanks=new int[0],screenedOrder=new int[0];
		private FamilyAlignmentMetric alignmentMetric;
		private FamilyAlignmentMetric.Worker alignment;
		private final FamilyAlignmentMetric.Observation observation=new FamilyAlignmentMetric.Observation();
		private boolean busy;
		private boolean pseudoPrepared;
		private final FamilyPseudoAlignment.Workspace pseudo=new FamilyPseudoAlignment.Workspace();
		private long generation;
	}

	/** Query outcome and actual work; an absent winner is explicitly familyId=-1. */
	public static final class Result{
		public Result(){this(false);}

		/** Optional observations use the actual measured pairs; they never extend the shortlist. */
		public Result(final boolean observe){this(observe,false);}

		/** Explicit grid measurement exhausts the original strict cap, retaining only per-query metrics.
		 * Ordinary constructors preserve first-passing traversal. This mode must not publish membership.
		 */
		public Result(final boolean observe,final boolean exhaustive){this(observe,exhaustive,false);}

		/** Optional diagnostic view retains every H-admitted row before X/Y filtering. */
		public Result(final boolean observe,final boolean exhaustive,final boolean retainPreXy_){
			this(observe, exhaustive, retainPreXy_, false);
		}

		/** Exhaustive diagnostics may still publish the ordinary first-passing winner. */
		public Result(final boolean observe,final boolean exhaustive,
				final boolean retainPreXy_,final boolean firstPassingWinner_){
			retainPreXy=retainPreXy_;
			firstPassingWinner=firstPassingWinner_;
			diagnostics=observe ? new GateDiagnostics() : null;
			measurements=exhaustive ? new PairMeasurements() : null;
		}

		/** Reads the actual full admitted order, with zero-based ranks before the strict cap.
		 * Borrowed order expires when its workspace starts another query; no array is copied. */
		public int rankedFamilyIdAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.familyIds[candidate];
		}

		/** Weighted admission evidence from the same borrowed, full admitted order. */
		public double rankedHitsAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.weightedHits[candidate];
		}

		/** Exact score used to order the candidate; no scoring is repeated for diagnostics. */
		public double rankedScoreAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.rankScores[candidate];
		}

		/** Disposition only if this family was visited after the strict phase. */
		public Outcome extendedOutcomeForFamilyId(final int id){
			if(extendedVisited==0){return null;}
			final Workspace work=rankedWorkspace;
			require(work!=null && !work.busy && work.generation==rankedGeneration,
				"Extended outcomes expire when the assignment workspace starts its next query");
			for(int i=0;i<extendedVisited;i++){
				if(work.candidates.familyIds[work.extensionOrder[i]]==id){return work.outcomes[shortlist+i];}
			}
			return null;
		}

		/** Trimmed raw pseudo term from the original scoring call; zero when disabled. */
		public int rankedPseudoRawAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.pseudoScores[candidate];
		}

		/** Original pivot before pseudo replacement/addition, for admitted-candidate term spread. */
		public double rankedPivotScoreAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.pivotScores[candidate];
		}

		/** Combined25 cosine used by the ranked assignment; no scoring is repeated for diagnostics. */
		public double rankedCosineAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.cosines[candidate];
		}

		public double rankedDiagonalScoreAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalScores[candidate];
		}

		public int rankedDiagonalMatchesAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalMatches[candidate];
		}

		public int rankedDiagonalCountY1At(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalCountY1[candidate];
		}

		public int rankedDiagonalCountY3At(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalCountY3[candidate];
		}

		public int rankedDiagonalCountY6At(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalCountY6[candidate];
		}

		public int rankedDiagonalFilterHitsAt(final int rank){
			final int candidate=rankedCandidateAt(rank);
			return rankedWorkspace.candidates.diagonalFilterHits[candidate];
		}

		public int preXyFamilyIdAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.familyIds[candidate];
		}

		public double preXyHitsAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.weightedHits[candidate];
		}

		public double preXyScoreAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.rankScores[candidate];
		}

		public double preXyCosineAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.cosines[candidate];
		}

		public double preXyDiagonalScoreAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalScores[candidate];
		}

		public int preXyDiagonalMatchesAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalMatches[candidate];
		}

		public int preXyDiagonalCountY1At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalCountY1[candidate];
		}

		public int preXyDiagonalCountY3At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalCountY3[candidate];
		}

		public int preXyDiagonalCountY6At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalCountY6[candidate];
		}

		public int preXyDiagonalFilterHitsAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalFilterHits[candidate];
		}

		public boolean preXyDiagonalExplicitCountsAt(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalExplicitCounts[candidate];
		}

		public int preXyDiagonalRelativeY0At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalRelativeY0[candidate];
		}

		public int preXyDiagonalRelativeY1At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalRelativeY1[candidate];
		}

		public int preXyDiagonalRelativeY3At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalRelativeY3[candidate];
		}

		public int preXyDiagonalAbsoluteY0At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalAbsoluteY0[candidate];
		}

		public int preXyDiagonalAbsoluteY1At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalAbsoluteY1[candidate];
		}

		public int preXyDiagonalAbsoluteY3At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalAbsoluteY3[candidate];
		}

		public int preXyDiagonalGraduated3_20At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalGraduated3_20[candidate];
		}

		public int preXyDiagonalGraduated2_25At(final int rank){
			final int candidate=preXyCandidateAt(rank);
			return preXyWorkspace.candidates.diagonalGraduated2_25[candidate];
		}

		/** Scalar gate failures for the zero-based strict-shortlist rank. */
		public int rankedScalarFailuresAt(final int rank){
			rankedShortlistAt(rank);
			return rankedWorkspace.scalarFailures[rank];
		}

		/** Terminal disposition for the zero-based strict-shortlist rank. */
		public Outcome rankedOutcomeAt(final int rank){
			rankedShortlistAt(rank);
			return rankedWorkspace.outcomes[rank];
		}

		/** Alignment state for the zero-based strict-shortlist rank. */
		public FamilyAlignmentMetric.State rankedAlignmentStateAt(final int rank){
			rankedShortlistAt(rank);
			return rankedWorkspace.alignmentStates[rank];
		}

		/**
		 * Maps an original admitted rank to the filtered shortlist, or reports exclusion.
		 *
		 * Returns REJECTED_BEFORE_SHORTLIST (-2) for a veto and -1 for a survivor outside
		 * the cap. A nonnegative rank is zero-based and does not imply scalar or alignment
		 * acceptance. The workspace mapping expires when the next query starts.
		 */
		public int shortlistRankOfAdmittedRank(final int rank){
			rankedCandidateAt(rank);
			return rankFiltered ? rankedWorkspace.screenedRanks[rank] : rank<shortlist ? rank : -1;
		}
		/** Validates borrowed lifetime before touching candidate arrays. */
		private int rankedCandidateAt(final int rank){
			require(rankedWorkspace!=null && !rankedWorkspace.busy &&
				rankedGeneration==rankedWorkspace.generation,
				"Rank order requires a completed assignment whose workspace has not been reused");
			require(rank>=0 && rank<admitted,"Rank must lie within the complete admitted candidate set");
			return rankedWorkspace.order[rank];
		}

		private int preXyCandidateAt(final int rank){
			require(preXyWorkspace!=null && !preXyWorkspace.busy &&
				preXyGeneration==preXyWorkspace.generation,
				"Pre-X/Y order requires a completed assignment whose workspace has not been reused");
			require(rank>=0 && rank<preXyAdmitted,"Rank must lie within the pre-X/Y candidate set");
			return preXyWorkspace.preXyOrder[rank];
		}

		/** Validates borrowed lifetime for strict-shortlist-only outcome arrays. */
		private void rankedShortlistAt(final int rank){
			require(rankedWorkspace!=null && !rankedWorkspace.busy &&
				rankedGeneration==rankedWorkspace.generation,
				"Rank order requires a completed assignment whose workspace has not been reused");
			require(rank>=0 && rank<shortlist,"Rank must lie within the strict shortlist");
		}

		public void clear(){
			if(diagnostics!=null){diagnostics.clear();}
			if(measurements!=null){measurements.size=0;}
			rankedWorkspace=preXyWorkspace=null;rankedGeneration=preXyGeneration=0;
			familyId=candidateIndex=winnerRank=winnerAttempt=-1;modelVersion=null;
			winnerOutcome=terminalOutcome=null;terminalAlignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
			preXyAdmitted=admitted=shortlist=eligible=attempted=alignmentCalls=inputSkips=alignmentUnavailable=alignmentFailed=0;
			hitRejected=diagonalRejected=scalarRejected=gcRejected=identityRejected=queryCoverageRejected=scoreRejected=accepted=unvisitedAfterAccept=0;
			rankRejected=0;rankFiltered=false;
			refinementCalls=refinementRejected=refinementSkipped=0;
			visitedPastCap=visitedBelowHitRatio=false;
			strictFamilyIdAtExtension=-1;extendedVisited=0;
			identity=ratio=measuredRatio=measuredIdentityFraction=0;rawScore=denominatorSelf=0;
			queryStart=queryEnd=referenceStart=referenceEnd=-1;
		}
		private void capture(Candidates candidates,int index,int rank,int attempt,double identity_,double ratio_,
				Outcome outcome,FamilyAlignmentMetric.Observation observed){
			familyId=candidates.familyIds[index];candidateIndex=index;modelVersion=candidates.modelVersions[index];
			winnerRank=rank+1;winnerAttempt=attempt;winnerOutcome=outcome;identity=identity_;ratio=ratio_;
			if(observed==null){return;}
			measuredRatio=observed.blosum();measuredIdentityFraction=observed.identities/(double)observed.columns;
			rawScore=observed.rawScore;denominatorSelf=observed.denominatorSelf;
			queryStart=observed.queryStart;queryEnd=observed.queryEnd;
			referenceStart=observed.referenceStart;referenceEnd=observed.referenceEnd;
		}
		public int familyId=-1,candidateIndex=-1,winnerRank=-1,winnerAttempt=-1;
		public final GateDiagnostics diagnostics;
		public final PairMeasurements measurements;
		public ModelVersion modelVersion;
		public Outcome winnerOutcome,terminalOutcome;
		public FamilyAlignmentMetric.State terminalAlignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
		public final boolean retainPreXy;
		final boolean firstPassingWinner;
		public int preXyAdmitted,admitted,shortlist,eligible,attempted,alignmentCalls,inputSkips,alignmentUnavailable,alignmentFailed;
		public int hitRejected,diagonalRejected,scalarRejected,gcRejected,identityRejected,queryCoverageRejected,scoreRejected;
		public int rankRejected;
		public static final int REJECTED_BEFORE_SHORTLIST=-2;
		private boolean rankFiltered;
		public int accepted,unvisitedAfterAccept;
		/** Skipped refinement denotes an ordinary diagnostic pass after a first winner, not an alignment skip. */
		public int refinementCalls,refinementRejected,refinementSkipped;
		public boolean visitedPastCap,visitedBelowHitRatio;
		public int strictFamilyIdAtExtension=-1;
		private int extendedVisited;
		public double identity,ratio,measuredRatio,measuredIdentityFraction;
		public int rawScore,denominatorSelf,queryStart=-1,queryEnd=-1,referenceStart=-1,referenceEnd=-1;
		private Workspace rankedWorkspace,preXyWorkspace;
		private long rankedGeneration,preXyGeneration;
	}

	/** Exhaustive strict-shortlist measurements, overwritten for the next query.
	 * Raw identity is a construction fraction; assignment identity and ratio use
	 * the descriptor units and float rounding from the assignment path that produced them.
	 * Filtered and disabled ranks remain unmeasured. No model or sequence payload is retained.
	 */
	public static final class PairMeasurements{
		private void reset(final int length){
			if(states.length<length){
				states=new FamilyAlignmentMetric.State[length];
				identities=new double[length];assignmentIdentities=new double[length];ratios=new double[length];
				rawScores=new int[length];calls=new int[length];families=new int[length];
			}
			size=length;
			Arrays.fill(states,0,size,FamilyAlignmentMetric.State.NO_ALIGNMENT);
			Arrays.fill(families,0,size,-1);
		}
		private void capture(final int rank,final int family,final int alignmentCalls,
				final FamilyAlignmentMetric.Observation observation,final double assignmentIdentity,final double ratio){
			assert(rank>=0 && rank<size) : "Measurement capture follows the original strict shortlist rank";
			states[rank]=observation.state;families[rank]=family;calls[rank]=alignmentCalls;
			rawScores[rank]=observation.rawScore;
			if(observation.measured()){
				identities[rank]=observation.identities/(double)observation.columns;
				assignmentIdentities[rank]=assignmentIdentity;
				ratios[rank]=ratio;
			}
		}
		public int size(){return size;}
		public FamilyAlignmentMetric.State state(final int rank){check(rank);return states[rank];}
		public double identity(final int rank){measured(rank);return identities[rank];}
		public double assignmentIdentity(final int rank){measured(rank);return assignmentIdentities[rank];}
		public double ratio(final int rank){measured(rank);return ratios[rank];}
		public int rawScore(final int rank){measured(rank);return rawScores[rank];}
		public int alignmentCallsThrough(final int rank){check(rank);return calls[rank];}
		public int familyId(final int rank){check(rank);return families[rank];}
		private void check(final int rank){require(rank>=0 && rank<size,"Measurement rank is outside this query's strict shortlist");}
		private void measured(final int rank){
			check(rank);
			require(states[rank]==FamilyAlignmentMetric.State.MEASURED,"Unmeasured ranks do not have identity/ratio values");
		}
		private int size;
		private FamilyAlignmentMetric.State[] states=new FamilyAlignmentMetric.State[0];
		private double[] identities=new double[0],assignmentIdentities=new double[0],ratios=new double[0];
		private int[] rawScores=new int[0],calls=new int[0],families=new int[0];
	}

	/** One reusable query observation. Bits identify independent lower-identity (1),
	 * ratio (2), and required-positive-score (4) passes on the SAME measured pair.
	 * Only span-qualified measurements enter these bins; absent measurements are not zeros.
	 */
	public static final class GateDiagnostics{
		private void clear(){
			Arrays.fill(pairs,0);collected=0;minimumFloor=maximumFloor=0;
		}
		private void admission(final double floor){
			admission(floor,1);
		}
		/** Equal-floor bulk accounting preserves the original min/max and physical row count. */
		private void admission(final double floor,final int count){
			require(count>0,"Admission diagnostics count actual collected families, never empty batches");
			if(collected==0){minimumFloor=maximumFloor=floor;}
			else{minimumFloor=Math.min(minimumFloor,floor);maximumFloor=Math.max(maximumFloor,floor);}
			collected=Math.addExact(collected,count);
		}
		private void measure(final boolean identity,final boolean score,final boolean positive){
			pairs[(identity ? 1 : 0)|(score ? 2 : 0)|(positive ? 4 : 0)]++;
		}
		/** Exact attempted-pair count for one independent gate combination. */
		public int pairs(final int mask){
			require(mask>=0 && mask<pairs.length,"Gate mask must select three independent Boolean predicates");
			return pairs[mask];
		}
		public int collected(){return collected;}
		public double minimumFloor(){require(collected>0,"No admission floor was observed without candidates");return minimumFloor;}
		public double maximumFloor(){require(collected>0,"No admission floor was observed without candidates");return maximumFloor;}
		private final int[] pairs=new int[8];
		private int collected;
		private double minimumFloor,maximumFloor;
	}
}
