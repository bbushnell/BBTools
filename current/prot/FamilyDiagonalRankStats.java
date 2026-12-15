package prot;

import java.util.Arrays;

import structures.ByteBuilder;

/** Aggregates pre-X/Y diagonal evidence without retaining per-query rows.
 * Accumulates query outcomes and candidate counts before the X/Y diagonal filter.
 * Each worker can collect into its own instance and merge the finished counts
 * with {@link #add(FamilyDiagonalRankStats)}.
 * @author Brian Bushnell, Yelan
 */
public final class FamilyDiagonalRankStats{

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	/** Consume one strict result before its worker reuses or mutates the backing workspace. */
	public void addQuery(final FamilyAssignment.Result experiment){
		addQuery(null, experiment, false);
	}

	/** Records one experiment result and optional same-query baseline result for winner-change counters.
	 * Uses the experiment's retained pre-X/Y candidate rows. With
	 * a control present, {@code validateControl} also counts mismatches in the ordinary
	 * assignment results. */
	public void addQuery(final FamilyAssignment.Result control,final FamilyAssignment.Result experiment,
			final boolean validateControl){
		addPredicateAvailability(experiment);
		queries++;
		if(control!=null){
			if(validateControl && !sameOrdinary(control, experiment)){controlMismatches++;}
			final int baselineFamily=acceptedFamily(control), experimentFamily=acceptedFamily(experiment);
			if(control.accepted>0){baselineAcceptedQueries++;}else{baselineRejectedQueries++;}
			if(baselineFamily!=experimentFamily){changedWinnerQueries++;}
			if(control.accepted>0 && experiment.accepted>0 && control.familyId!=experiment.familyId){
				acceptedFamilyChangedQueries++;
			}else if(control.accepted>0 && experiment.accepted<1){baselineOnlyAcceptedQueries++;}
			else if(control.accepted<1 && experiment.accepted>0){experimentOnlyAcceptedQueries++;}
			else if(control.accepted<1){bothRejectedQueries++;}
		}
		hAdmitted+=experiment.preXyAdmitted;
		postXy+=experiment.admitted;
		accepted+=experiment.accepted;
		if(experiment.accepted>0){acceptedQueries++;}else{rejectedQueries++;}
		if(addAcceptedEvidence(experiment)){acceptedLt2Queries++;}
		hitRejected+=experiment.hitRejected;
		diagonalRejected+=experiment.diagonalRejected;
		scalarRejected+=experiment.scalarRejected;
		gcRejected+=experiment.gcRejected;
		alignmentCalls+=experiment.alignmentCalls;
		hAdmittedDist.add(experiment.preXyAdmitted);
		hAdmittedByOutcome[experiment.accepted>0 ? 0 : 1].add(experiment.preXyAdmitted);
		postXyDist.add(experiment.admitted);
		shortlistDist.add(experiment.shortlist);
		alignmentCallDist.add(experiment.alignmentCalls);
		if(experiment.winnerRank>0){winnerRankDist.add(experiment.winnerRank);}
		int maximumY3=0;
		if(experiment.preXyAdmitted>0){
			rank1Y3.add(experiment.preXyDiagonalCountY3At(0));
			rank1ByAdmissionBand[admissionBand(experiment.preXyHitsAt(0))].add(experiment,0);
		}
		for(int rank=0;rank<experiment.preXyAdmitted;rank++){
			final CandidateStats group=experiment.accepted<1 ? noAccept :
				experiment.preXyFamilyIdAt(rank)==experiment.familyId ? acceptedWinner : acceptedOther;
			group.add(experiment, rank);
			candidatesByAdmissionBand[admissionBand(experiment.preXyHitsAt(rank))].add(experiment,rank);
			maximumY3=Math.max(maximumY3,experiment.preXyDiagonalCountY3At(rank));
			diagonalMatchesDist.add(experiment.preXyDiagonalMatchesAt(rank));
			diagonalY1Dist.add(experiment.preXyDiagonalCountY1At(rank));
			diagonalY3Dist.add(experiment.preXyDiagonalCountY3At(rank));
			diagonalY6Dist.add(experiment.preXyDiagonalCountY6At(rank));
			if(experiment.preXyDiagonalExplicitCountsAt(rank)){addExplicit(experiment,rank);}
			diagonalScoreDist.add(experiment.preXyDiagonalScoreAt(rank));
		}
		if(experiment.preXyAdmitted>0){maximumQueryY3.add(maximumY3);}
	}

	/** Count queries with any H-admitted family (A) and any one of those same rows passing X/Y (B).
	 * The split is this run's final acceptance, so the inert run supplies baseline
	 * accepted/rejected groups. Predicate availability is never an actual rescue.
	 */
	private void addPredicateAvailability(final FamilyAssignment.Result result){
		require(result!=null && result.retainPreXy,"Candidate availability requires retained pre-X/Y evidence");
		final int group=result.accepted>0 ? 0 : 1;
		predicateQueries[group]++;
		if(result.preXyAdmitted==0){return;}
		predicateHQueries[group]++;
		predicateHCandidates[group]+=result.preXyAdmitted;
		for(int cell=0; cell<4; cell++){
			final int hits=cell<2 ? 2 : 3;
			long passing=0;
			for(int rank=0; rank<result.preXyAdmitted; rank++){
				final int count=(cell&1)==0 ? result.preXyDiagonalCountY3At(rank) : result.preXyDiagonalCountY6At(rank);
				if(count>=hits){passing++;}
			}
			predicatePassingCandidates[group][cell]+=passing;
			if(passing>0){predicatePassingQueries[group][cell]++;}
			assert(predicatePassingQueries[group][cell]<=predicateHQueries[group]) :
				"An H-plus-diagonal pass is a subset of queries with an H-admitted family";
		}
	}

	/** Merge a completed local accumulator into this owner accumulator. */
	public void add(final FamilyDiagonalRankStats other){
		for(int group=0; group<2; group++){
			predicateQueries[group]+=other.predicateQueries[group];
			predicateHQueries[group]+=other.predicateHQueries[group];
			predicateHCandidates[group]+=other.predicateHCandidates[group];
			for(int cell=0; cell<4; cell++){
				predicatePassingQueries[group][cell]+=other.predicatePassingQueries[group][cell];
				predicatePassingCandidates[group][cell]+=other.predicatePassingCandidates[group][cell];
			}
		}
		queries+=other.queries; hAdmitted+=other.hAdmitted; postXy+=other.postXy;
		accepted+=other.accepted; acceptedQueries+=other.acceptedQueries;
		rejectedQueries+=other.rejectedQueries; acceptedLt2Queries+=other.acceptedLt2Queries;
		baselineAcceptedQueries+=other.baselineAcceptedQueries;
		baselineRejectedQueries+=other.baselineRejectedQueries;
		changedWinnerQueries+=other.changedWinnerQueries;
		acceptedFamilyChangedQueries+=other.acceptedFamilyChangedQueries;
		baselineOnlyAcceptedQueries+=other.baselineOnlyAcceptedQueries;
		experimentOnlyAcceptedQueries+=other.experimentOnlyAcceptedQueries;
		bothRejectedQueries+=other.bothRejectedQueries;
		hitRejected+=other.hitRejected; diagonalRejected+=other.diagonalRejected;
		scalarRejected+=other.scalarRejected; gcRejected+=other.gcRejected;
		alignmentCalls+=other.alignmentCalls; controlMismatches+=other.controlMismatches;
		hAdmittedDist.add(other.hAdmittedDist); postXyDist.add(other.postXyDist);
		shortlistDist.add(other.shortlistDist); alignmentCallDist.add(other.alignmentCallDist);
		winnerRankDist.add(other.winnerRankDist);
		for(int group=0; group<2; group++){hAdmittedByOutcome[group].add(other.hAdmittedByOutcome[group]);}
		acceptedAdmissionHitsFloor.add(other.acceptedAdmissionHitsFloor);
		for(int cell=0; cell<acceptedJointHY3.length; cell++){
			acceptedJointHY3[cell]+=other.acceptedJointHY3[cell];
		}
		acceptedHitRank.add(other.acceptedHitRank);
		rank1Y3.add(other.rank1Y3);maximumQueryY3.add(other.maximumQueryY3);
		diagonalMatchesDist.add(other.diagonalMatchesDist);
		diagonalY1Dist.add(other.diagonalY1Dist);
		diagonalY3Dist.add(other.diagonalY3Dist);
		diagonalY6Dist.add(other.diagonalY6Dist);
		diagonalRelativeY0Dist.add(other.diagonalRelativeY0Dist);
		diagonalRelativeY1Dist.add(other.diagonalRelativeY1Dist);
		diagonalRelativeY3Dist.add(other.diagonalRelativeY3Dist);
		diagonalAbsoluteY0Dist.add(other.diagonalAbsoluteY0Dist);
		diagonalAbsoluteY1Dist.add(other.diagonalAbsoluteY1Dist);
		diagonalAbsoluteY3Dist.add(other.diagonalAbsoluteY3Dist);
		diagonalGraduated3_20Dist.add(other.diagonalGraduated3_20Dist);
		diagonalGraduated2_25Dist.add(other.diagonalGraduated2_25Dist);
		diagonalScoreDist.add(other.diagonalScoreDist);
		for(int band=0; band<2; band++){
			rank1ByAdmissionBand[band].add(other.rank1ByAdmissionBand[band]);
			candidatesByAdmissionBand[band].add(other.candidatesByAdmissionBand[band]);
		}
		acceptedWinner.add(other.acceptedWinner);
		acceptedOther.add(other.acceptedOther);
		noAccept.add(other.noAccept);
	}

	/** Appends all summary counters, including baseline counters. These remain zero
	 * when no control results were supplied. Use {@link #appendSummary(ByteBuilder, boolean)}
	 * with {@code false} to omit those counters from experiment-only output. */
	public void appendSummary(final ByteBuilder bb){
		appendSummary(bb, true);
	}

	/** Append summary counters, optionally omitting unavailable baseline rows for experiment-only use. */
	public void appendSummary(final ByteBuilder bb,final boolean includeBaseline){
		bb.append("queries\t").append(queries).nl()
			.append("accepted_queries\t").append(acceptedQueries).nl()
			.append("rejected_queries\t").append(rejectedQueries).nl()
			.append("accepted_lt2_queries\t").append(acceptedLt2Queries).nl()
			.append("accepted_lt2_fraction\t").appendSlow(acceptedQueries==0 ? 0 : acceptedLt2Queries/(double)acceptedQueries).nl();
		if(includeBaseline){
			bb.append("baseline_accepted_queries\t").append(baselineAcceptedQueries).nl()
				.append("baseline_rejected_queries\t").append(baselineRejectedQueries).nl()
				.append("changed_winner_queries\t").append(changedWinnerQueries).nl()
				.append("accepted_family_changed_queries\t").append(acceptedFamilyChangedQueries).nl()
				.append("baseline_only_accepted_queries\t").append(baselineOnlyAcceptedQueries).nl()
				.append("experiment_only_accepted_queries\t").append(experimentOnlyAcceptedQueries).nl()
				.append("both_rejected_queries\t").append(bothRejectedQueries).nl();
		}
		bb.append("h_admitted_candidates\t").append(hAdmitted).nl()
			.append("post_xy_candidates\t").append(postXy).nl()
			.append("h_rejected_candidates\t").append(hitRejected).nl()
			.append("xy_rejected_candidates\t").append(diagonalRejected).nl()
			.append("scalar_rejected_candidates\t").append(scalarRejected).nl()
			.append("gc_rejected_candidates\t").append(gcRejected).nl()
			.append("alignment_calls\t").append(alignmentCalls).nl();
		if(includeBaseline){bb.append("control_mismatched_queries\t").append(controlMismatches).nl();}
		appendPredicateAvailability(bb);
		appendShortlistEvidence(bb);
		appendY3Evidence(bb);
		appendJointAcceptedEvidence(bb);
	}

	/** One final winner per accepted query; H intervals retain fractional evidence and runtime5.
	 * Y3 is an integer Difference2 count, capped only for reporting at16+.
	 * Existing panel accumulators keep known/novel and each false-accept panel separate.
	 * Check both marginals against their independently accumulated winner histograms.
	 */
	private void appendJointAcceptedEvidence(final ByteBuilder bb){
		final String prefix="accepted_family_joint_weighted_H_";
		bb.append(prefix).append("Y3_schema_version\t1\n");
		long total=0;
		for(int h=0; h<JOINT_H_BINS.length; h++){
			long row=0;
			for(int y=0; y<JOINT_Y3_BINS; y++){
				final long count=acceptedJointHY3[h*JOINT_Y3_BINS+y];
				bb.append(prefix).append(JOINT_H_BINS[h]).append("_Y3_").append(y);
				if(y==JOINT_Y3_BINS-1){bb.append("_plus");}
				bb.append("_queries\t").append(count).nl();
				row+=count;
			}
			final int firstH=h==0 ? 0 : h+4;
			final int endH=h==0 ? 5 : h==JOINT_H_BINS.length-1 ?
				acceptedAdmissionHitsFloor.bins.length : firstH+1;
			long expected=0;
			for(int bin=firstH; bin<endH; bin++){expected+=acceptedAdmissionHitsFloor.bins[bin];}
			assert(row==expected) : "Joint H/Y3 row "+JOINT_H_BINS[h]+" has "+row+
				" winners; admission-H histogram has "+expected+
				". addAcceptedEvidence records the same accepted winner in both histograms";
			bb.append(prefix).append(JOINT_H_BINS[h]).append("_queries\t").append(row).nl();
			total+=row;
		}
		assert(total==acceptedQueries) : "Each accepted query contributes exactly one actual winner to joint H/Y3 evidence";
		final Histogram winnerY3=acceptedWinner.diagonalY3Dist;
		for(int y=0; y<JOINT_Y3_BINS; y++){
			long column=0, expected=0;
			for(int h=0; h<JOINT_H_BINS.length; h++){column+=acceptedJointHY3[h*JOINT_Y3_BINS+y];}
			final int endY=y==JOINT_Y3_BINS-1 ? winnerY3.bins.length : y+1;
			for(int bin=y; bin<endY; bin++){expected+=winnerY3.bins[bin];}
			assert(column==expected) : "Joint H/Y3 column "+y+(y==JOINT_Y3_BINS-1 ? "+" : "")+
				" has "+column+" winners; accepted-winner Y3 histogram has "+expected+
				". addQuery records the same accepted winner as addAcceptedEvidence";
		}
		bb.append(prefix).append("Y3_queries\t").append(total).nl()
			.append(prefix).append("Y3_denominator_is_zero\t").append(total==0 ? 1 : 0).nl();
	}

	/** Report denominators explicitly, including an empty-A flag alongside its zero ratio. */
	private void appendPredicateAvailability(final ByteBuilder bb){
		for(int group=-1; group<2; group++){
			final String label=group<0 ? "all" : group==0 ? "accepted" : "not_accepted";
			final long total=group<0 ? predicateQueries[0]+predicateQueries[1] : predicateQueries[group];
			final long a=group<0 ? predicateHQueries[0]+predicateHQueries[1] : predicateHQueries[group];
			final long candidates=group<0 ? predicateHCandidates[0]+predicateHCandidates[1] : predicateHCandidates[group];
			for(int cell=0; cell<4; cell++){
				final long b=group<0 ? predicatePassingQueries[0][cell]+predicatePassingQueries[1][cell] : predicatePassingQueries[group][cell];
				final long passing=group<0 ? predicatePassingCandidates[0][cell]+predicatePassingCandidates[1][cell] : predicatePassingCandidates[group][cell];
				final String prefix="predicate_"+label+"_x"+(cell<2 ? 2 : 3)+"_y"+((cell&1)==0 ? 3 : 6);
				bb.append(prefix).append("_queries\t").append(total).nl();
				bb.append(prefix).append("_A\t").append(a).nl();
				bb.append(prefix).append("_B\t").append(b).nl();
				bb.append(prefix).append("_B_over_A\t").appendSlow(a==0 ? 0 : b/(double)a).nl();
				bb.append(prefix).append("_A_is_zero\t").append(a==0 ? 1 : 0).nl();
				bb.append(prefix).append("_h_candidates\t").append(candidates).nl();
				bb.append(prefix).append("_passing_candidates\t").append(passing).nl();
			}
		}
	}

	/** Query-weighted counts include zero candidates and precede the strict top cap.
	 * H is the weighted admission quantity A*memberHits+B*consensusHits, not D or
	 * a distinct raw-key count. Its unit-width bins are [h,h+1), without rounding.
	 */
	private void appendShortlistEvidence(final ByteBuilder bb){
		for(int group=-1; group<2; group++){
			final Histogram histogram=group<0 ? hAdmittedDist : hAdmittedByOutcome[group];
			final String label=group<0 ? "all" : group==0 ? "accepted" : "not_accepted";
			final String prefix="pre_top_cap_h_admitted_"+label;
			bb.append(prefix).append("_queries\t").append(histogram.count).nl();
			bb.append(prefix).append("_denominator_is_zero\t").append(histogram.count==0 ? 1 : 0).nl();
			final long[] counts=new long[6];
			for(int n=0; n<=histogram.max; n++){
				final int bin=n==0 ? 0 : n==1 ? 1 : n<=5 ? 2 : n<=20 ? 3 : n<=50 ? 4 : 5;
				counts[bin]+=histogram.bins[n];
			}
			long total=0;
			for(int bin=0; bin<counts.length; bin++){
				appendBin(bb,prefix+"_"+SHORTLIST_BINS[bin],counts[bin],histogram.count);
				total+=counts[bin];
			}
			assert(total==histogram.count) : "Every query must enter exactly one pre-top-cap shortlist bin";
		}
		final String prefix="accepted_family_admission_weighted_H";
		bb.append(prefix).append("_queries\t").append(acceptedAdmissionHitsFloor.count).nl();
		bb.append(prefix).append("_denominator_is_zero\t").append(acceptedAdmissionHitsFloor.count==0 ? 1 : 0).nl();
		for(int h=0; h<=acceptedAdmissionHitsFloor.max; h++){
			appendBin(bb,prefix+"_bin_"+h+"_to_lt_"+(h+1),
				acceptedAdmissionHitsFloor.bins[h],acceptedAdmissionHitsFloor.count);
		}
	}

	/** Separate one winner per accepted query from rank1 and maximum among all H-admitted rows.
	 * On negative panels the accepted-family group is false accepts. Rank1 is
	 * the normal baseline sort only in an inert C=0/filter-OFF run; it is never
	 * chosen by largest Y3. Queries with no H-admitted family have no Y3 row.
	 */
	private void appendY3Evidence(final ByteBuilder bb){
		assert(rank1Y3.count==maximumQueryY3.count && rank1Y3.count<=queries) :
			"Rank1 and maximum Y3 each represent exactly one query having an H-admitted family";
		assert(acceptedWinner.diagonalY3Dist.count==acceptedQueries) :
			"Winner Y3 represents one accepted family per accepted query, including negative-panel false accepts";
		bb.append("y3_queries_without_h_admitted_family\t").append(queries-rank1Y3.count).nl();
		bb.append("y3_queries_with_h_admitted_family\t").append(rank1Y3.count).nl();
		appendY3Bins(bb,"y3_accepted_family",acceptedWinner.diagonalY3Dist);
		appendY3Bins(bb,"y3_rank1_pre_xy_sort",rank1Y3);
		appendY3Bins(bb,"y3_per_query_maximum",maximumQueryY3);
	}

	/** Emit integer bins0..63 and a64+ overflow bin with query denominators and shares. */
	private static void appendY3Bins(final ByteBuilder bb,final String prefix,final Histogram histogram){
		bb.append(prefix).append("_queries\t").append(histogram.count).nl();
		bb.append(prefix).append("_denominator_is_zero\t").append(histogram.count==0 ? 1 : 0).nl();
		long below64=0;
		for(int y=0; y<64; y++){
			final long count=y<histogram.bins.length ? histogram.bins[y] : 0;
			appendBin(bb,prefix+"_bin_"+y,count,histogram.count);
			below64+=count;
		}
		appendBin(bb,prefix+"_bin_64_plus",histogram.count-below64,histogram.count);
	}

	/** Report count and within-group share; the caller reports an explicit empty denominator. */
	private static void appendBin(final ByteBuilder bb,final String prefix,final long count,final long total){
		assert(count>=0 && count<=total) : "A histogram bin is a subset of its explicitly reported query group";
		bb.append(prefix).append("_queries\t").append(count).nl();
		bb.append(prefix).append("_fraction\t").appendSlow(total==0 ? 0 : count/(double)total).nl();
	}

	/** Append bounded aggregate histograms; no per-query or per-genome rows are retained. */
	public void appendDistributions(final ByteBuilder bb){
		bb.append("metric\tcount\tmin\tp1\tp5\tp10\tp25\tp50\tp90\tp95\tp99\tmax\tmean\n");
		hAdmittedDist.write("h_admitted_per_query", bb);
		hAdmittedByOutcome[0].write("h_admitted_accepted_per_query",bb);
		hAdmittedByOutcome[1].write("h_admitted_not_accepted_per_query",bb);
		acceptedAdmissionHitsFloor.write("accepted_family_admission_weighted_H_floor",bb);
		acceptedHitRank.write("accepted_family_admission_H_rank_1_plus_strictly_greater",bb);
		postXyDist.write("post_xy_per_query", bb);
		shortlistDist.write("shortlist_per_query", bb);
		alignmentCallDist.write("alignment_calls_per_query", bb);
		winnerRankDist.write("winner_rank", bb);
		diagonalMatchesDist.write("diagonal_matches", bb);
		diagonalY1Dist.write("diagonal_y1", bb);
		diagonalY3Dist.write("diagonal_y3", bb);
		diagonalY6Dist.write("diagonal_y6", bb);
		writeExplicit(bb);
		diagonalScoreDist.writeScaled("diagonal_score", bb);
		rank1ByAdmissionBand[0].write("rank1_pre_xy_sort_admission_h5",bb);
		rank1ByAdmissionBand[1].write("rank1_pre_xy_sort_admission_h6_plus",bb);
		candidatesByAdmissionBand[0].write("admission_h5",bb);
		candidatesByAdmissionBand[1].write("admission_h6_plus",bb);
		acceptedWinner.write("accepted_winner", bb);
		acceptedOther.write("accepted_other", bb);
		noAccept.write("no_accept", bb);
		writeBins(bb);
		rank1ByAdmissionBand[0].writeBins("rank1_pre_xy_sort_admission_h5",bb);
		rank1ByAdmissionBand[1].writeBins("rank1_pre_xy_sort_admission_h6_plus",bb);
		candidatesByAdmissionBand[0].writeBins("admission_h5",bb);
		candidatesByAdmissionBand[1].writeBins("admission_h6_plus",bb);
		acceptedWinner.writeBins("accepted_winner", bb);
		acceptedOther.writeBins("accepted_other", bb);
		noAccept.writeBins("no_accept", bb);
	}

	public long queries(){return queries;}
	public long hAdmitted(){return hAdmitted;}
	public long accepted(){return accepted;}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	public static boolean sameOrdinary(final FamilyAssignment.Result control,
			final FamilyAssignment.Result experiment){
		if(control.admitted!=experiment.admitted || control.shortlist!=experiment.shortlist ||
				control.eligible!=experiment.eligible || control.attempted!=experiment.attempted ||
				control.alignmentCalls!=experiment.alignmentCalls ||
				control.inputSkips!=experiment.inputSkips ||
				control.alignmentUnavailable!=experiment.alignmentUnavailable ||
				control.alignmentFailed!=experiment.alignmentFailed ||
				control.hitRejected!=experiment.hitRejected ||
				control.diagonalRejected!=experiment.diagonalRejected ||
				control.scalarRejected!=experiment.scalarRejected ||
				control.gcRejected!=experiment.gcRejected ||
				control.identityRejected!=experiment.identityRejected ||
				control.queryCoverageRejected!=experiment.queryCoverageRejected ||
				control.scoreRejected!=experiment.scoreRejected ||
				control.unvisitedAfterAccept!=experiment.unvisitedAfterAccept ||
				control.familyId!=experiment.familyId || control.winnerRank!=experiment.winnerRank ||
				control.winnerAttempt!=experiment.winnerAttempt ||
				control.winnerOutcome!=experiment.winnerOutcome ||
				control.terminalOutcome!=experiment.terminalOutcome ||
				control.terminalAlignmentState!=experiment.terminalAlignmentState ||
				control.accepted!=experiment.accepted ||
				control.identity!=experiment.identity || control.ratio!=experiment.ratio ||
				control.measuredRatio!=experiment.measuredRatio ||
				control.measuredIdentityFraction!=experiment.measuredIdentityFraction ||
				control.rawScore!=experiment.rawScore ||
				control.denominatorSelf!=experiment.denominatorSelf ||
				control.queryStart!=experiment.queryStart || control.queryEnd!=experiment.queryEnd ||
				control.referenceStart!=experiment.referenceStart ||
				control.referenceEnd!=experiment.referenceEnd){
			return false;
		}
		for(int rank=0;rank<control.admitted;rank++){
			if(control.rankedFamilyIdAt(rank)!=experiment.rankedFamilyIdAt(rank) ||
					Double.doubleToLongBits(control.rankedHitsAt(rank))!=
						Double.doubleToLongBits(experiment.rankedHitsAt(rank)) ||
					Double.doubleToLongBits(control.rankedScoreAt(rank))!=
						Double.doubleToLongBits(experiment.rankedScoreAt(rank)) ||
					Double.doubleToLongBits(control.rankedCosineAt(rank))!=
						Double.doubleToLongBits(experiment.rankedCosineAt(rank))){
				return false;
			}
		}
		for(int rank=0;rank<control.shortlist;rank++){
			if(control.rankedScalarFailuresAt(rank)!=experiment.rankedScalarFailuresAt(rank) ||
					control.rankedOutcomeAt(rank)!=experiment.rankedOutcomeAt(rank) ||
					control.rankedAlignmentStateAt(rank)!=experiment.rankedAlignmentStateAt(rank)){
				return false;
			}
		}
		return true;
	}

	/** Record the final winner's admission H and competition rank among every H-admitted family.
	 * Equal H values share rank; the composite-score order is deliberately not used.
	 */
	private boolean addAcceptedEvidence(final FamilyAssignment.Result experiment){
		if(experiment.accepted<1){return false;}
		int winner=-1;
		for(int rank=0; rank<experiment.preXyAdmitted; rank++){
			if(experiment.preXyFamilyIdAt(rank)==experiment.familyId){winner=rank;break;}
		}
		require(winner>=0,"Accepted family absent from the H-admitted candidate set: "+experiment.familyId);
		final double h=experiment.preXyHitsAt(winner);
		require(Double.isFinite(h) && h>=0 && h<Integer.MAX_VALUE,
			"Admission-H histogram requires finite nonnegative representable evidence: "+h);
		acceptedAdmissionHitsFloor.add((int)Math.floor(h));
		final int y3=experiment.preXyDiagonalCountY3At(winner);
		require(y3>=0,"Accepted winner must have a nonnegative measured Y3 count");
		final int hBin=h<5 ? 0 : h>=11 ? 7 : (int)Math.floor(h)-4;
		acceptedJointHY3[hBin*JOINT_Y3_BINS+Math.min(y3,JOINT_Y3_BINS-1)]++;
		int hitRank=1;
		for(int rank=0; rank<experiment.preXyAdmitted; rank++){
			if(experiment.preXyHitsAt(rank)>h){hitRank++;}
		}
		acceptedHitRank.add(hitRank);
		return experiment.preXyDiagonalMatchesAt(winner)<2;
	}

	private static int acceptedFamily(final FamilyAssignment.Result result){
		return result.accepted>0 ? result.familyId : -1;
	}

	private static int admissionBand(final double h){
		require(Double.isFinite(h) && h>=0,
			"Admission-H split requires finite nonnegative candidate evidence: "+h);
		return h<6 ? 0 : 1;
	}

	private static void require(final boolean value,final String message){
		if(!value){throw new IllegalArgumentException(message);}
	}

	private void addExplicit(final FamilyAssignment.Result experiment,final int rank){
		diagonalRelativeY0Dist.add(experiment.preXyDiagonalRelativeY0At(rank));
		diagonalRelativeY1Dist.add(experiment.preXyDiagonalRelativeY1At(rank));
		diagonalRelativeY3Dist.add(experiment.preXyDiagonalRelativeY3At(rank));
		diagonalAbsoluteY0Dist.add(experiment.preXyDiagonalAbsoluteY0At(rank));
		diagonalAbsoluteY1Dist.add(experiment.preXyDiagonalAbsoluteY1At(rank));
		diagonalAbsoluteY3Dist.add(experiment.preXyDiagonalAbsoluteY3At(rank));
		diagonalGraduated3_20Dist.add(experiment.preXyDiagonalGraduated3_20At(rank));
		diagonalGraduated2_25Dist.add(experiment.preXyDiagonalGraduated2_25At(rank));
	}

	private void writeExplicit(final ByteBuilder bb){
		diagonalRelativeY0Dist.writeIfPresent("diagonal_relative_y0", bb);
		diagonalRelativeY1Dist.writeIfPresent("diagonal_relative_y1", bb);
		diagonalRelativeY3Dist.writeIfPresent("diagonal_relative_y3", bb);
		diagonalAbsoluteY0Dist.writeIfPresent("diagonal_absolute_y0", bb);
		diagonalAbsoluteY1Dist.writeIfPresent("diagonal_absolute_y1", bb);
		diagonalAbsoluteY3Dist.writeIfPresent("diagonal_absolute_y3", bb);
		diagonalGraduated3_20Dist.writeIfPresent("diagonal_graduated_first", bb);
		diagonalGraduated2_25Dist.writeIfPresent("diagonal_graduated_second", bb);
	}

	private void writeBins(final ByteBuilder bb){
		diagonalMatchesDist.writeBins("diagonal_matches", bb);
		diagonalY1Dist.writeBins("diagonal_y1", bb);
		diagonalY3Dist.writeBins("diagonal_y3", bb);
		diagonalY6Dist.writeBins("diagonal_y6", bb);
		diagonalRelativeY0Dist.writeBins("diagonal_relative_y0", bb);
		diagonalRelativeY1Dist.writeBins("diagonal_relative_y1", bb);
		diagonalRelativeY3Dist.writeBins("diagonal_relative_y3", bb);
		diagonalAbsoluteY0Dist.writeBins("diagonal_absolute_y0", bb);
		diagonalAbsoluteY1Dist.writeBins("diagonal_absolute_y1", bb);
		diagonalAbsoluteY3Dist.writeBins("diagonal_absolute_y3", bb);
		diagonalGraduated3_20Dist.writeBins("diagonal_graduated_first", bb);
		diagonalGraduated2_25Dist.writeBins("diagonal_graduated_second", bb);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	private static final class CandidateStats{
		CandidateStats(){this(true);}

		CandidateStats(final boolean splitByAdmissionBand){
			admissionBands=splitByAdmissionBand ?
				new CandidateStats[] {new CandidateStats(false), new CandidateStats(false)} : null;
		}

		void add(final FamilyAssignment.Result result,final int rank){
			if(admissionBands!=null){
				admissionBands[admissionBand(result.preXyHitsAt(rank))].add(result,rank);
			}
			diagonalMatchesDist.add(result.preXyDiagonalMatchesAt(rank));
			diagonalY1Dist.add(result.preXyDiagonalCountY1At(rank));
			diagonalY3Dist.add(result.preXyDiagonalCountY3At(rank));
			diagonalY6Dist.add(result.preXyDiagonalCountY6At(rank));
			if(result.preXyDiagonalExplicitCountsAt(rank)){addExplicit(result,rank);}
			diagonalScoreDist.add(result.preXyDiagonalScoreAt(rank));
		}

		void add(final CandidateStats other){
			diagonalMatchesDist.add(other.diagonalMatchesDist);
			diagonalY1Dist.add(other.diagonalY1Dist);
			diagonalY3Dist.add(other.diagonalY3Dist);
			diagonalY6Dist.add(other.diagonalY6Dist);
			diagonalRelativeY0Dist.add(other.diagonalRelativeY0Dist);
			diagonalRelativeY1Dist.add(other.diagonalRelativeY1Dist);
			diagonalRelativeY3Dist.add(other.diagonalRelativeY3Dist);
			diagonalAbsoluteY0Dist.add(other.diagonalAbsoluteY0Dist);
			diagonalAbsoluteY1Dist.add(other.diagonalAbsoluteY1Dist);
			diagonalAbsoluteY3Dist.add(other.diagonalAbsoluteY3Dist);
			diagonalGraduated3_20Dist.add(other.diagonalGraduated3_20Dist);
			diagonalGraduated2_25Dist.add(other.diagonalGraduated2_25Dist);
			diagonalScoreDist.add(other.diagonalScoreDist);
			if(admissionBands!=null){
				admissionBands[0].add(other.admissionBands[0]);
				admissionBands[1].add(other.admissionBands[1]);
			}
		}

		void write(final String prefix,final ByteBuilder bb){
			diagonalMatchesDist.write(prefix+"_diagonal_matches", bb);
			diagonalY1Dist.write(prefix+"_diagonal_y1", bb);
			diagonalY3Dist.write(prefix+"_diagonal_y3", bb);
			diagonalY6Dist.write(prefix+"_diagonal_y6", bb);
			writeExplicit(prefix, bb);
			diagonalScoreDist.writeScaled(prefix+"_diagonal_score", bb);
			if(admissionBands!=null){
				admissionBands[0].write(prefix+"_admission_h5",bb);
				admissionBands[1].write(prefix+"_admission_h6_plus",bb);
			}
		}

		private void addExplicit(final FamilyAssignment.Result result,final int rank){
			diagonalRelativeY0Dist.add(result.preXyDiagonalRelativeY0At(rank));
			diagonalRelativeY1Dist.add(result.preXyDiagonalRelativeY1At(rank));
			diagonalRelativeY3Dist.add(result.preXyDiagonalRelativeY3At(rank));
			diagonalAbsoluteY0Dist.add(result.preXyDiagonalAbsoluteY0At(rank));
			diagonalAbsoluteY1Dist.add(result.preXyDiagonalAbsoluteY1At(rank));
			diagonalAbsoluteY3Dist.add(result.preXyDiagonalAbsoluteY3At(rank));
			diagonalGraduated3_20Dist.add(result.preXyDiagonalGraduated3_20At(rank));
			diagonalGraduated2_25Dist.add(result.preXyDiagonalGraduated2_25At(rank));
		}

		private void writeExplicit(final String prefix,final ByteBuilder bb){
			diagonalRelativeY0Dist.writeIfPresent(prefix+"_diagonal_relative_y0", bb);
			diagonalRelativeY1Dist.writeIfPresent(prefix+"_diagonal_relative_y1", bb);
			diagonalRelativeY3Dist.writeIfPresent(prefix+"_diagonal_relative_y3", bb);
			diagonalAbsoluteY0Dist.writeIfPresent(prefix+"_diagonal_absolute_y0", bb);
			diagonalAbsoluteY1Dist.writeIfPresent(prefix+"_diagonal_absolute_y1", bb);
			diagonalAbsoluteY3Dist.writeIfPresent(prefix+"_diagonal_absolute_y3", bb);
			diagonalGraduated3_20Dist.writeIfPresent(prefix+"_diagonal_graduated_first", bb);
			diagonalGraduated2_25Dist.writeIfPresent(prefix+"_diagonal_graduated_second", bb);
		}

		void writeBins(final String prefix,final ByteBuilder bb){
			diagonalMatchesDist.writeBins(prefix+"_diagonal_matches", bb);
			diagonalY1Dist.writeBins(prefix+"_diagonal_y1", bb);
			diagonalY3Dist.writeBins(prefix+"_diagonal_y3", bb);
			diagonalY6Dist.writeBins(prefix+"_diagonal_y6", bb);
			diagonalRelativeY0Dist.writeBins(prefix+"_diagonal_relative_y0", bb);
			diagonalRelativeY1Dist.writeBins(prefix+"_diagonal_relative_y1", bb);
			diagonalRelativeY3Dist.writeBins(prefix+"_diagonal_relative_y3", bb);
			diagonalAbsoluteY0Dist.writeBins(prefix+"_diagonal_absolute_y0", bb);
			diagonalAbsoluteY1Dist.writeBins(prefix+"_diagonal_absolute_y1", bb);
			diagonalAbsoluteY3Dist.writeBins(prefix+"_diagonal_absolute_y3", bb);
			diagonalGraduated3_20Dist.writeBins(prefix+"_diagonal_graduated_first", bb);
			diagonalGraduated2_25Dist.writeBins(prefix+"_diagonal_graduated_second", bb);
			if(admissionBands!=null){
				admissionBands[0].writeBins(prefix+"_admission_h5",bb);
				admissionBands[1].writeBins(prefix+"_admission_h6_plus",bb);
			}
		}

		final Histogram diagonalMatchesDist=new Histogram(1);
		final Histogram diagonalY1Dist=new Histogram(1);
		final Histogram diagonalY3Dist=new Histogram(1);
		final Histogram diagonalY6Dist=new Histogram(1);
		final Histogram diagonalRelativeY0Dist=new Histogram(1),diagonalRelativeY1Dist=new Histogram(1);
		final Histogram diagonalRelativeY3Dist=new Histogram(1),diagonalAbsoluteY0Dist=new Histogram(1);
		final Histogram diagonalAbsoluteY1Dist=new Histogram(1),diagonalAbsoluteY3Dist=new Histogram(1);
		final Histogram diagonalGraduated3_20Dist=new Histogram(1),diagonalGraduated2_25Dist=new Histogram(1);
		final Histogram diagonalScoreDist=new Histogram(1000);
		final CandidateStats[] admissionBands;
	}

	private static final class Histogram{
		Histogram(final int scale_){scale=scale_;}

		void add(final double value){
			add((int)Math.round(value*scale));
		}

		void add(final int value){
			require(value>=0, "Histogram values must be nonnegative");
			if(value>=bins.length){bins=Arrays.copyOf(bins, Math.max(value+1, bins.length*2));}
			bins[value]++;
			count++;
			sum+=value;
			if(value>max){max=value;}
		}

		void add(final Histogram other){
			if(other.bins.length>bins.length){bins=Arrays.copyOf(bins, other.bins.length);}
			for(int i=0;i<other.bins.length;i++){bins[i]+=other.bins[i];}
			count+=other.count;
			sum+=other.sum;
			if(other.max>max){max=other.max;}
		}

		void write(final String name,final ByteBuilder bb){
			write(name,bb,1);
		}

		void writeIfPresent(final String name,final ByteBuilder bb){
			if(count>0){write(name,bb,1);}
		}

		void writeScaled(final String name,final ByteBuilder bb){
			write(name,bb,scale);
		}

		private void write(final String name,final ByteBuilder bb,final int divisor){
			bb.append(name).tab().append(count).tab();
			append(bb, percentile(0), divisor); bb.tab();
			append(bb, percentile(1), divisor); bb.tab();
			append(bb, percentile(5), divisor); bb.tab();
			append(bb, percentile(10), divisor); bb.tab();
			append(bb, percentile(25), divisor); bb.tab();
			append(bb, percentile(50), divisor); bb.tab();
			append(bb, percentile(90), divisor); bb.tab();
			append(bb, percentile(95), divisor); bb.tab();
			append(bb, percentile(99), divisor); bb.tab();
			append(bb, max, divisor); bb.tab();
			append(bb, count==0 ? 0 : sum/(double)count, divisor);
			bb.nl();
		}

		private void writeBins(final String name,final ByteBuilder bb){
			if(count==0){return;}
			for(int i=0;i<=max;i++){
				final long bin=i<bins.length ? bins[i] : 0;
				writeBin(name,i,bin,bb);
			}
		}

		private void writeBin(final String name,final int binValue,final long binCount,
				final ByteBuilder bb){
			bb.append(name).append("_bin_").append(binValue).tab().append(binCount).tab();
			for(int i=0;i<10;i++){append(bb, binValue, 1); bb.tab();}
			append(bb, binValue, 1);
			bb.nl();
		}

		private int percentile(final int pct){
			if(count==0){return 0;}
			final long target=Math.max(1, (long)Math.ceil(count*pct/100.0));
			long cumulative=0;
			for(int i=0;i<bins.length;i++){
				cumulative+=bins[i];
				if(cumulative>=target){return i;}
			}
			return max;
		}

		private void append(final ByteBuilder bb,final int value,final int divisor){
			if(divisor==1){bb.append(value);}
			else{bb.appendSlow(value/(double)divisor);}
		}

		private void append(final ByteBuilder bb,final double value,final int divisor){
			if(divisor==1){bb.appendSlow(value);}
			else{bb.appendSlow(value/divisor);}
		}

		long[] bins=new long[16];
		final int scale;
		long count,sum;
		int max;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	long queries,hAdmitted,postXy,accepted,acceptedQueries,rejectedQueries,acceptedLt2Queries;
	long baselineAcceptedQueries,baselineRejectedQueries,changedWinnerQueries;
	long acceptedFamilyChangedQueries,baselineOnlyAcceptedQueries,experimentOnlyAcceptedQueries,bothRejectedQueries;
	long hitRejected,diagonalRejected,scalarRejected,gcRejected,alignmentCalls,controlMismatches;
	/** Group0 is finally accepted and group1 is not accepted in this observed run. */
	final long[] predicateQueries=new long[2],predicateHQueries=new long[2],predicateHCandidates=new long[2];
	final long[][] predicatePassingQueries=new long[2][4],predicatePassingCandidates=new long[2][4];
	final Histogram hAdmittedDist=new Histogram(1);
	final Histogram[] hAdmittedByOutcome={new Histogram(1),new Histogram(1)};
	final Histogram acceptedAdmissionHitsFloor=new Histogram(1);
	/** Fixed primitive joint grid: no additional candidate pass or query payload. */
	final long[] acceptedJointHY3=new long[JOINT_H_BINS.length*JOINT_Y3_BINS];
	final Histogram acceptedHitRank=new Histogram(1);
	final Histogram rank1Y3=new Histogram(1),maximumQueryY3=new Histogram(1);
	private static final String[] SHORTLIST_BINS={"0","1","2_5","6_20","21_50","gt50"};
	private static final String[] JOINT_H_BINS={"0_to_lt_5","5_to_lt_6","6_to_lt_7","7_to_lt_8",
		"8_to_lt_9","9_to_lt_10","10_to_lt_11","11_plus"};
	private static final int JOINT_Y3_BINS=17;
	final Histogram postXyDist=new Histogram(1);
	final Histogram shortlistDist=new Histogram(1);
	final Histogram alignmentCallDist=new Histogram(1);
	final Histogram winnerRankDist=new Histogram(1);
	final Histogram diagonalMatchesDist=new Histogram(1);
	final Histogram diagonalY1Dist=new Histogram(1);
	final Histogram diagonalY3Dist=new Histogram(1);
	final Histogram diagonalY6Dist=new Histogram(1);
	final Histogram diagonalRelativeY0Dist=new Histogram(1),diagonalRelativeY1Dist=new Histogram(1);
	final Histogram diagonalRelativeY3Dist=new Histogram(1),diagonalAbsoluteY0Dist=new Histogram(1);
	final Histogram diagonalAbsoluteY1Dist=new Histogram(1),diagonalAbsoluteY3Dist=new Histogram(1);
	final Histogram diagonalGraduated3_20Dist=new Histogram(1),diagonalGraduated2_25Dist=new Histogram(1);
	final Histogram diagonalScoreDist=new Histogram(1000);
	final CandidateStats acceptedWinner=new CandidateStats();
	final CandidateStats acceptedOther=new CandidateStats();
	final CandidateStats noAccept=new CandidateStats();
	final CandidateStats[] rank1ByAdmissionBand={new CandidateStats(false),new CandidateStats(false)};
	final CandidateStats[] candidatesByAdmissionBand={new CandidateStats(false),new CandidateStats(false)};
}
