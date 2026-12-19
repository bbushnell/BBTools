package prok;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.IdentityHashMap;

import consensus.BaseGraph;
import dna.AminoAcid;
import idaligner.AlignmentStats;
import idaligner.EndClippedAligner;
import map.LongHashSet;
import ml.CellNet;
import shared.Tools;
import structures.IntList;

/**
 * Generic conserved-ncRNA scavenger: the family-agnostic core of TrnaCaller's
 * scavenger pass (conserved-kmer seed -> candidate window -> kmer-index
 * shortlist -> ScrabbleAligner/QuantumAligner verification -> HBM fallback),
 * factored out per Noire's read of TrnaCaller (2026-08-23) so any conserved
 * ncRNA family with a consensus library, HBM model set, and conserved
 * long-kmer set can be called the same way -- without tRNA's PGM-based
 * candidate generation (callTrnas/scanInner/findRegions/extractTrnas),
 * anticodon logic, acceptor-stem trimming, or intron handling, all of which
 * stay tRNA-only in TrnaCaller.
 *
 * <p>Boundary trimming here is deliberately simplified from TrnaCaller's:
 * an extended window is aligned to the winning model with traceback and the
 * ORF is snapped to the alignment's own extent (rStart/rStop) -- no
 * acceptor-stem search, no anticodon extraction. That structural refinement
 * is tRNA-specific and stays in TrnaCaller.
 *
 * <p>Per-family tunables (window pad, min length, kmer set/k) are
 * constructor parameters since they genuinely differ per family (tRNA
 * windowPad=83; RNase P/SRP need their own). The remaining knobs (index k,
 * identity thresholds, etc.) are mutable instance fields defaulted to
 * TrnaCaller's measured-best tRNA values, per Noire's "start with tRNA's
 * defaults, tune per family later" -- not yet wired to per-family values.
 * @author Neptune, Noire, Brian
 */
public class NcrnaScavenger {

	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				7, 60, true, 11f, 0.48f, 0.072f, 12);
	}

	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				0f, 20f, 0.75f, 0.65f);
	}

	/** Forward-ported from Noire's ncRNA-family-loading tree (2026-08-28, C3 merge) -- see
	 * NcrnaFamily's matching constructor javadoc for the scoreA/scoreB/idPass/idBorderline
	 * rationale (Noire's #1 recall lever, +11.5pp rnasep). idPass/idBorderline are now
	 * FINAL, set here -- previously mutable instance fields defaulted to 0.75f/0.65f
	 * (unchanged as the fallback defaults for this overload's own delegation below). */
	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_,
				null, null, null, null, -1, -1, -1, -1, 0f);
	}

	/** Full constructor, adding C3's boundary-precision-NN resources (Noire's spec,
	 * plans/c3_ncrnaboundaryscorer_spec.md; G11, 2026-08-28). boundary5NetTemplate==null
	 * means OFF -- structural, matches NcrnaFamily's own default. Per-instance CLONES its
	 * own net copies from the shared read-only templates (mirrors TrnaCaller's
	 * boundary5Net/boundary3Net constructor-clone pattern exactly, same reason: CellNet.
	 * feedForward mutates per-Cell state, so concurrent use of ONE net object across
	 * per-thread NcrnaScavenger instances would corrupt it). meanLen is asserted >0
	 * whenever a template is given -- there is no safe shared default across families of
	 * very different length (rnasep ~380bp vs srp_small ~95bp), so a caller passing a real
	 * net without a real meanLen is a construction-time bug, not a runtime one -- fail
	 * loud immediately rather than silently score every candidate with lengthRatio=0. */
	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			CellNet boundary5NetTemplate, CellNet boundary3NetTemplate,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_, boundary5NetTemplate, boundary3NetTemplate,
				boundaryStartTable_, boundaryStopTable_, boundaryStartInside_, boundaryStartOutside_,
				boundaryStopInside_, boundaryStopOutside_, boundaryMeanLen_,
				NcrnaFamily.LEGACY_START_OFFSETS, NcrnaFamily.LEGACY_STOP_OFFSETS);
	}

	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			CellNet boundary5NetTemplate, CellNet boundary3NetTemplate,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_, int[] boundaryStartOffsets_, int[] boundaryStopOffsets_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_, boundary5NetTemplate, boundary3NetTemplate,
				boundaryStartTable_, boundaryStopTable_, boundaryStartInside_, boundaryStartOutside_,
				boundaryStopInside_, boundaryStopOutside_, boundaryMeanLen_,
				boundaryStartOffsets_, boundaryStopOffsets_, 0f, 0f);
	}

	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			CellNet boundary5NetTemplate, CellNet boundary3NetTemplate,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_, int[] boundaryStartOffsets_, int[] boundaryStopOffsets_,
			float boundaryMarginStart_, float boundaryMarginStop_){
		this(library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
			indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
			scoreA_, scoreB_, idPass_, idBorderline_, boundary5NetTemplate, boundary3NetTemplate,
			boundaryStartTable_, boundaryStopTable_, boundaryStartInside_, boundaryStartOutside_,
			boundaryStopInside_, boundaryStopOutside_, boundaryMeanLen_, boundaryStartOffsets_, boundaryStopOffsets_,
			boundaryMarginStart_, boundaryMarginStop_, true);
	}

	/** Only the explicitly bound sketch-only experiment omits native-index construction. */
	public NcrnaScavenger(byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			CellNet boundary5NetTemplate, CellNet boundary3NetTemplate,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_, int[] boundaryStartOffsets_, int[] boundaryStopOffsets_,
			float boundaryMarginStart_, float boundaryMarginStop_, final boolean nativeRanking){
		TrnaKmerIndex.validateConfiguration(indexK_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_);
		TrnaKmerIndex.validateTopN(indexTopN_);
		if(!Float.isFinite(boundaryMarginStart_) || boundaryMarginStart_<0f ||
				!Float.isFinite(boundaryMarginStop_) || boundaryMarginStop_<0f){
			throw new IllegalArgumentException("ncRNA boundary margins must be finite and >=0: "
				+boundaryMarginStart_+", "+boundaryMarginStop_);
		}
		library=library_;
		models=models_;
		modelNames=modelNames_;
		annotate=(modelNames!=null);
		kmerSet=kmerSet_;
		kLong=kLong_;
		minLen=minLen_;
		windowPad=windowPad_;
		indexK=indexK_;
		indexTopN=indexTopN_;
		adaptiveMinHits=adaptive_;
		adaptFloor=adaptFloor_;
		adaptTopFrac=adaptTopFrac_;
		adaptQFrac=adaptQFrac_;
		indexMinHitsDefault=fixedMinHits_;
		scoreA=scoreA_;
		scoreB=scoreB_;
		idPass=idPass_;
		idBorderline=idBorderline_;
		kmerIndex=(library!=null && nativeRanking ? new TrnaKmerIndex(library, indexK, adaptiveMinHits,
			adaptFloor, adaptTopFrac, adaptQFrac, indexMinHitsDefault) : null);
		boundary5Net=(boundary5NetTemplate!=null ? boundary5NetTemplate.copy(false) : null);
		boundary3Net=(boundary3NetTemplate!=null ? boundary3NetTemplate.copy(false) : null);
		boundaryStartTable=boundaryStartTable_;
		boundaryStopTable=boundaryStopTable_;
		boundaryStartInside=boundaryStartInside_;
		boundaryStartOutside=boundaryStartOutside_;
		boundaryStopInside=boundaryStopInside_;
		boundaryStopOutside=boundaryStopOutside_;
		boundaryMeanLen=boundaryMeanLen_;
		boundaryStartOffsets=boundaryStartOffsets_.clone();
		boundaryStopOffsets=boundaryStopOffsets_.clone();
		boundaryMarginStart=boundaryMarginStart_;
		boundaryMarginStop=boundaryMarginStop_;
		if(boundary5Net!=null && !(boundaryMeanLen>0)){
			throw new IllegalArgumentException("NcrnaScavenger built with a boundary-precision net but boundaryMeanLen="
				+boundaryMeanLen_+" (must be >0).");
		}
	}

	public long alignmentCount(){return alignmentCount;}
	/** Installs the default-off RF00174 experiment after ordinary family controls.
	 * The bound resource was loaded once against this family's names/consensuses.
	 * Selected resources also support an explicit all-model, unlimited-patience
	 * baseline. Other index policies and verifier routes remain unsupported. */
	public void useDdlProfiles(final NcrnaDdlProfileResource profiles, final int cap){
		if(profiles!=null && profiles.orderOnly()){
			if(deferBoundaryReport || ddlShortlist!=null || library==null || profiles.models()!=library.length
				|| !"cobalamin_rf00174".equals(family) || !annotate || kmerIndex==null || indexK!=9
				|| cap!=indexTopN || indexTopN<1 || modelPatience!=8 || !adaptiveMinHits
				|| adaptFloor!=2 || adaptTopFrac!=0 || adaptQFrac!=0 || indexScoreMargin>=0 || strictIndexCutoff
				|| mappingOracleExhaustive || mitoOriginalFirst || cmVerifier!=null){
				throw new IllegalArgumentException("Ordering-only RF00174 profiles require the native positive cap and floor2/patience8 caller policy");
			}
			ddlShortlist=new NcrnaDdlShortlist(profiles, cap);
			return;
		}
		final boolean selected=profiles!=null && profiles.selected();
		final boolean unlimited=selected && cap==Integer.MAX_VALUE;
		if(deferBoundaryReport || ddlShortlist!=null || profiles==null || library==null || profiles.models()!=library.length
			|| !"cobalamin_rf00174".equals(family) || !annotate
			|| (profiles.dual() ? kmerIndex!=null : kmerIndex==null) || indexK!=9
			|| !adaptiveMinHits || adaptFloor!=2 || adaptTopFrac!=0 || adaptQFrac!=0
			|| indexTopN!=(unlimited ? Integer.MAX_VALUE : 384)
			|| modelPatience!=(unlimited ? Integer.MAX_VALUE : 8) || indexScoreMargin>=0 || strictIndexCutoff
			|| mappingOracleExhaustive || reuseConsensusAlignment || pacBioConsensusAlignment
			|| profiles.dual() && !selected && modelAttemptSink!=null
			|| mitoOriginalFirst || hasJoinedRoute() || cmVerifier!=null
			|| physicalEdgeMinLen!=0 && (physicalEdgeMinLen!=minLen || modelEndClipping)){
			throw new IllegalArgumentException("RF00174 profiles require matched cap/patience controls, the matching native-index mode and ordinary verifier; family="+family
				+", indexK="+indexK+", cap="+indexTopN+", adaptive="+adaptiveMinHits+", floor="+adaptFloor
				+", topFraction="+adaptTopFrac+", queryFraction="+adaptQFrac+", patience="+modelPatience
				+", physicalEdgeMinLen="+physicalEdgeMinLen+", minLen="+minLen);
		}
		ddlShortlist=new NcrnaDdlShortlist(profiles, cap);
		ddlShortlist.setModelAttemptSink(modelAttemptSink);
	}

	/** Explicit ordinary minor/clan reordering; historical main/bonus guards stay
	 * in useDdlProfiles. Eligibility and the verifier remain native. */
	public void useMemberDdlProfiles(final NcrnaDdlProfileResource profiles){
		useMemberDdlProfiles(profiles, false);
	}
	/** Only an explicitly index-free clan may bind profiles before DDL-only admission. */
	protected final void useMemberDdlProfiles(final NcrnaDdlProfileResource profiles, final boolean ddlOnly){
		final boolean minor="cobalamin_rf01482".equals(family) || "cobalamin_rf01689".equals(family);
		final boolean clan="cobalamin_clan".equals(family) && this instanceof NcrnaClanScavenger;
		final boolean policy=minor ? indexTopN==100 && !adaptiveMinHits && indexMinHitsDefault==1 && modelPatience==-1
			: clan && indexTopN==384 && adaptiveMinHits && adaptFloor==2
			&& adaptTopFrac==0 && adaptQFrac==0 && modelPatience==8;
		if(profiles==null || !profiles.orderOnly() || profiles.consensus() && !(clan && profiles.suppressed())
			|| profiles.buckets()!=1024 && !(clan && profiles.buckets()==512 && !profiles.suppressed())
			|| library==null || profiles.models()!=library.length || !annotate
			|| (ddlOnly ? !clan || kmerIndex!=null : kmerIndex==null) || indexK!=9
			|| !policy || ddlShortlist!=null || deferBoundaryReport || indexScoreMargin>=0 || strictIndexCutoff
			|| mappingOracleExhaustive || reuseConsensusAlignment || pacBioConsensusAlignment || hasJoinedRoute()
			|| cmVerifier!=null || modelEndClipping || modelClipRescue){
			throw new IllegalArgumentException("DDL member ranking requires the ordinary minor/shared-clan native policy; 512 bins require an unsuppressed shared clan, and complementary consensuses require suppressed 1024-bin clan profiles");
		}
		ddlShortlist=new NcrnaDdlShortlist(profiles, indexTopN);
		ddlShortlist.setModelAttemptSink(modelAttemptSink);
	}

	/** Replaces only ranking/admission; ordinary verification and winner rules remain.
	 * The constructor omitted the native index, rather than allocating an unused one. */
	public void useFamilyDdlPolicy(final NcrnaDdlFamilyPolicy policy){
		if(policy==null || !policy.family.name.equals(family) || policy.family.library!=library
			|| policy.family.modelNames!=modelNames || kmerIndex!=null || ddlShortlist!=null
			|| !annotate || windowCount!=0 || scorePatience!=null || consensusPolicy || pairedWalk!=null
			|| mappingOracleExhaustive || indexScoreMargin>=0 || modelAttemptSink!=null){
			throw new IllegalArgumentException("Generic DDL ranking requires its exact loaded family, no native index and a fresh ordinary worker");
		}
		final NcrnaDdlShortlist shortlist=new NcrnaDdlShortlist(policy.resource, policy.topN);
		if(policy.pair!=null){shortlist.configureConsensusPair(policy.pair, true);}
		shortlist.configureFamilyDdlOnly(policy.minimumHits, policy.topFraction);
		if(policy.queryReferenceKeys!=null){shortlist.useConsensusReferenceKeys(policy.queryReferenceKeys);}
		ddlShortlist=shortlist;
		indexTopN=policy.topN;
		setModelPatience(policy.patience);
	}

	/** Calibration-only DDL controls; native mapping minhits retains its own meaning.
	 * Called between complete contig policies, never during a window walk. */
	public void setDdlShortlistPolicy(final int minimumHits, final int topN, final int patience){
		setDdlShortlistPolicy(minimumHits, topN, patience, 0);
	}
	public void setDdlShortlistPolicy(final int minimumHits, final int topN, final int patience, final float topFraction){
		setDdlShortlistPolicy(minimumHits, topN, patience, topFraction, -1);
	}
	public void setDdlShortlistPolicy(final int minimumHits, final int topN, final int patience,
			final float topFraction, final int queryFilter){
		NcrnaPatience.validate(patience);
		if(queryFilter<-1 || queryFilter>1){throw new IllegalArgumentException("Query filter is inherited,-1, or explicit0/1");}
		if(ddlShortlist==null || !ddlShortlist.ddlOnly() || kmerIndex!=null || consensusPolicy
			|| pairedWalk!=null || nativeRescue!=null || rescueDdl!=null || mappingOracleExhaustive){
			throw new IllegalStateException("DDL calibration requires the loaded ordinary generic sketch-only caller without a clan or diagnostic rescue");
		}
		if(queryFilter>=0 && !ddlShortlist.profiles().consensusOnly()){
			throw new IllegalArgumentException("Query-filter calibration cannot modify a stored or clan ranking route");
		}
		ddlShortlist.setFamilyDdlPolicy(minimumHits, topN, topFraction);
		if(queryFilter>=0){ddlShortlist.setConsensusQueryFilter(queryFilter==1);}
		indexTopN=topN;
		modelPatience=patience;
	}

	/** Selected all-model walks retain every eligible primary and rescue identity. */
	private boolean unlimitedDdl(){return ddlShortlist!=null && ddlShortlist.unlimited();}
	private boolean selectedDdl(){return ddlShortlist!=null && ddlShortlist.selected();}

	/** A sketch-only caller deliberately has no native support measurement. */
	private int modelSharedCount(final int model){
		assert(kmerIndex!=null || ddlShortlist!=null)
			: "Attempt observations require the actual ranking source; absent native counts are unavailable, never zero";
		return kmerIndex==null ? -1 : kmerIndex.lastSharedCount(model);
	}

	/** Diagnostic binding check; sketch-only workers must own no unused native index. */
	public boolean hasNativeRankingIndex(){return kmerIndex!=null;}
	public boolean hasSelectedDdlProfiles(){return selectedDdl();}
	/** Configure before the first window, on the explicit shared DDL worker. */
	public void configureMemberNativePrefix(final int[] sizes){
		if(!"cobalamin_clan".equals(family) || ddlShortlist==null || kmerIndex==null){
			throw new IllegalStateException("Member-native prefix is restricted to the shared cobalamin DDL experiment");
		}
		ddlShortlist.configureMemberPrefix(sizes);
	}

	/** A hybrid array is reused capacity; every other model list remains exact-sized. */
	private int shortlistLength(final int[] proposed){
		assert(proposed!=null) : shared.KillSwitch.assertDie("Every verifier needs an actual model list, including the empty-list case");
		return ddlShortlist!=null && ddlShortlist.owns(proposed) ? ddlShortlist.size() : proposed.length;
	}

	private Orf newCandidate(final String name, final int start, final int stop, final int strand, final byte[] bases){
		assert(ddlShortlist==null || ddlShortlist.orderOnly() || "cobalamin_rf00174".equals(family))
			: shared.KillSwitch.assertDie("Only historical RF00174 formats own experimental proposal metadata; ordinary member reordering uses plain Orfs");
		if(deferBoundaryReport){
			if(ddlShortlist!=null || family==null || !family.startsWith("cobalamin_") || outputType!=ProkObject.RNA
				|| !annotate || voteEnds || !refineCustomBoundary || boundaryRefiner==null || !boundaryRefiner.afterAlignmentTrim()){
				throw new IllegalStateException("Deferred cobalamin reporting requires annotated post-trim refinement without DDL metadata or endpoint voting");
			}
			return new NcrnaReportedOrf(name, start, stop, strand, bases);
		}
		return ddlShortlist==null || ddlShortlist.orderOnly() ? new Orf(name, start, stop, strand, 0, bases, false, outputType)
			: new NcrnaDdlOrf(name, start, stop, strand, bases, outputType);
	}

	/** Called after primary or rescue picks the final accepted model, before the
	 * next window replaces scratch; provenance then survives final path selection. */
	private Orf acceptedProposal(final Orf orf, final byte[] bases, final int model, final float identity){
		assert(orf!=null && model>=0 && model<library.length)
			: shared.KillSwitch.assertDie("An accepted proposal must bind the actual winning original model");
		if(candidateAcceptance!=null){
			final int start=orf.start, stop=orf.stop;
			final float score=orf.orfScore;
			final boolean accepted;
			try{accepted=candidateAcceptance.accept(orf, bases, model, identity);}
			catch(RuntimeException | AssertionError failure){
				shared.KillSwitch.assertDie("Candidate acceptance failed on the owning caller worker: "+failure);
				throw failure;
			}
			assert(orf.start==start && orf.stop==stop && Float.floatToIntBits(orf.orfScore)==Float.floatToIntBits(score))
				: shared.KillSwitch.assertDie("Acceptance may reject a candidate, but cannot change its native endpoints or path score");
			if(!accepted){return null;}
		}
		observeAcceptedModel(model);
		if(modelAttemptSink!=null){
			modelAttemptSink.acceptedModel(model);
			modelAttemptSink.proposalAccepted(model, identity, orf.start, orf.stop);
		}
		if(ddlShortlist!=null && !ddlShortlist.orderOnly()){
			final NcrnaDdlOrf proposal=(NcrnaDdlOrf)orf;
			proposal.setProposal(ddlShortlist.nativeCount(model), ddlShortlist.sketchFirst(model));
			if(ddlShortlist.selected()){
				if(ddlShortlist.gcAdjusted()){
					proposal.setGcSelectedProposal(ddlShortlist.rank(model), ddlShortlist.score(model), identity);
				}else{
					proposal.setSelectedProposal(ddlShortlist.rank(model), ddlShortlist.score(model), identity);
				}
			}
		}
		if(cdsOverlapPolicy.enabled()){
			orf.cdsOverlapGrant=new NcrnaExemptRnaSelection.Grant(cdsOverlapPolicy, modelNames[model]);
		}
		return orf;
	}

	/** Borrowed current-window score for an observer inside its model-attempt callback. */
	public float ddlScore(final int model){
		if(ddlShortlist==null){throw new IllegalStateException("DDL scores require the bound current-window ranking source");}
		return (activeDdl==null ? ddlShortlist : activeDdl).score(model);
	}
	public void configureDdlTies(final NcrnaWindowGcProfile profile, final double gc, final double posting){
		if(!"cobalamin_clan".equals(family) || ddlShortlist==null){
			throw new IllegalArgumentException("The tie experiment requires the actual shared DDL worker");
		}
		ddlShortlist.configureTies(profile, library, gc, posting);
	}
	public NcrnaDdlTieBreak ddlTies(){return ddlShortlist==null ? null : ddlShortlist.ties();}
	public void appendDdlPostingRuns(final structures.ByteBuilder out){ddlShortlist.appendPostingRuns(out);}
	/** This telemetry release covers only the ordinary baseline/order-only walk.
	 * Other verifier routes need their own alignment observations before use. */
	public boolean windowTelemetryDdl(){
		if(!ordinaryCobalaminMember() || reuseConsensusAlignment || mappingOracleExhaustive
			|| hasJoinedRoute() || cmVerifier!=null || kmerIndex==null || modelAttemptSink!=null
			|| ddlShortlist!=null && !ddlShortlist.orderOnly() || indexTopN<1){
			throw new IllegalArgumentException("Window telemetry requires an unobserved ordinary RF00174 walk with a positive shortlist cap, or its ordering-only DDL counterpart");
		}
		return ddlShortlist!=null;
	}
	private boolean ordinaryCobalaminMember(){
		return "cobalamin_rf00174".equals(family) || "cobalamin_rf01482".equals(family)
			|| "cobalamin_rf01689".equals(family) || "cobalamin_clan".equals(family) && this instanceof NcrnaClanScavenger;
	}
	/** Actual model axis, including all members for an explicitly combined worker. */
	public int modelCount(){return library==null ? 0 : library.length;}

	/** Diagnostic native eligibility before the cap, using the current query's
	 * existing counts. No query or alignment is repeated. Ascending IDs describe
	 * membership, not rank. Qualified clan members have multi-model libraries. */
	public int copyNativeEligibility(final int[] destination){
		final int count=copySharedNativeEligibility(destination);
		return ddlShortlist==null ? count : ddlShortlist.extendNativeEligibility(destination, count, kmerIndex);
	}
	/** Raw shared/member cutoff before any explicit native-prefix admission. */
	public int copySharedNativeEligibility(final int[] destination){
		if(destination==null || library==null || destination.length<library.length || library.length<2
			|| kmerIndex==null || indexScoreMargin>=0 || mappingOracleExhaustive || !ordinaryCobalaminMember()){
			throw new IllegalStateException("Native eligibility observation requires the ordinary multi-model cobalamin cutoff and sufficient scratch");
		}
		final int max=kmerIndex.lastMaxShared();
		final int cutoff=adaptiveMinHits ? (int)Math.ceil(Math.max(adaptFloor,
			Math.max(adaptTopFrac*max, adaptQFrac*Math.max(1, kmerIndex.lastUniqueQueryKmers())))) : indexMinHitsDefault;
		int count=0, best=-1;
		for(int model=0; model<library.length; model++){
			final int hits=kmerIndex.lastSharedCount(model);
			if(hits>0 && hits>=cutoff){destination[count++]=model;}
			if(hits>0 && best<0 && hits==max){best=model;}
		}
		if(count==0 && best>=0){destination[count++]=best;}
		return count;
	}
	public int copyMemberNativePrefix(final int[] destination){
		if(ddlShortlist==null){throw new IllegalStateException("No DDL member-prefix experiment is configured");}
		return ddlShortlist.copyMemberPrefix(destination);
	}
	/** Changes the two shortlist sweep knobs on this worker only. The actual
	 * index owns its cutoff, so updating the public metadata alone is insufficient.
	 */
	public void setShortlistPolicy(final int topN, final float floor){
		validateShortlistMode(topN, true);
		kmerIndex.setAdaptiveFloor(floor);
		adaptFloor=floor;
		indexTopN=topN;
	}

	/** Fixed thresholds remain integers throughout the caller and its index. */
	public void setFixedShortlistPolicy(final int topN, final int minHits){
		validateShortlistMode(topN, false);
		kmerIndex.setFixedMinHits(minHits);
		indexMinHitsDefault=minHits;
		indexTopN=topN;
	}

	/** Applies every mapping control to the real worker-owned index and its reported
	 * metadata. Discovery, model verification, boundary and path policies are unchanged.
	 * The ordinary caller never invokes this between its windows; calibration applies
	 * it between complete policy executions on one contig.
	 */
	public void setShortlistPolicy(final int topN, final boolean adaptive, final float floor,
		final float topFrac, final float qFrac, final int minHits){
		validateShortlistIndex(topN);
		kmerIndex.setPolicy(adaptive, floor, topFrac, qFrac, minHits);
		indexTopN=topN;
		adaptiveMinHits=adaptive;
		adaptFloor=floor;
		adaptTopFrac=topFrac;
		adaptQFrac=qFrac;
		indexMinHitsDefault=minHits;
	}

	/** Full calibration policy; validates primary-alignment patience before mutating the index.
	 * Ordinary/unselected callers retain -1. Rescue keeps its legacy first-pass exit
	 * at every patience value; exhaustive diagnostics still bypass early exits.
	 */
	public void setShortlistPolicy(final int topN, final boolean adaptive, final float floor,
			final float topFrac, final float qFrac, final int minHits, final int patience){
		NcrnaPatience.validate(patience);
		setShortlistPolicy(topN, adaptive, floor, topFrac, qFrac, minHits);
		modelPatience=patience;
	}

	public int modelPatience(){return modelPatience;}
	/** Changes only the verifier stopping policy, including sketch-only callers. */
	public void setModelPatience(final int patience){
		NcrnaPatience.validate(patience);
		modelPatience=patience;
	}

	/** Called only after an actual primary model alignment passed its span checks. */
	private boolean stopAfterModel(final float identity, final boolean currentPass, final boolean legacyEarly,
			final int model, final int stage){
		if(scorePatience!=null){
			final double score=NcrnaMatchedBaseWinner.modelScore(identity, library[model].length, matchedWinnerOffset);
			if(nativeRescue!=null && stage==NcrnaModelAttemptInstrumentSink.PRIMARY){nativeRescue.primaryScore(score);}
			scorePatience.observe(score, currentPass);
			return false;
		}
		if(mappingOracleExhaustive){return false;}
		return modelPatience<0 ? legacyEarly && currentPass : patienceState.observe(identity, currentPass, true);
	}
	/** Explicit experimental shared scope only; ordinary workers never allocate it. */
	protected final void enableScorePatience(final int shortlist){
		if(!(this instanceof NcrnaClanScavenger) || !"cobalamin_clan".equals(family)
			|| !matchedBaseWinner || matchedWinnerRule!=NcrnaMatchedBaseWinner.MODEL_SCORE
			|| matchedWinnerOffset!=0.58 || indexTopN!=NcrnaScorePatience.CEILING
			|| mappingOracleExhaustive || indexScoreMargin>=0 || alignmentCache!=null
			|| ddlShortlist!=null && !ddlShortlist.orderOnly()){
			throw new IllegalArgumentException("Score patience requires the explicit shared model-length/.58 walk with its unchanged384-model ranked ceiling");
		}
		scorePatience=new NcrnaScorePatience(shortlist, modelPatience);
	}
	private void resetPatience(){
		patienceState.reset(modelPatience);
		if(scorePatience!=null){scorePatience.reset();}
	}
	private boolean stopBeforeScoreModel(final int rank, final int stage){
		if(scorePatience==null || !scorePatience.stopBefore(rank)){return false;}
		observePatienceStop(scorePatience.visited(), stage);
		return true;
	}
	private void finishScoreWalk(final int stage, final int listSize){
		if(nativeRescue!=null){nativeRescue.completedStage(scorePatience.visited(), scorePatience.shortlist);}
		if(scorePatience!=null && modelAttemptSink!=null){
			modelAttemptSink.scoreWalkCompleted(stage, scorePatience.visited(), scorePatience.eligible(),
				scorePatience.reason(listSize), scorePatience.ceilingReached());
		}
	}

	/** Explicit shared experiment only; no production/default worker owns this state. */
	protected final void enableNativeRescue(final int count, final double minimumScore){
		if(!(this instanceof NcrnaClanScavenger) || !"cobalamin_clan".equals(family)
			|| ddlShortlist==null || !ddlShortlist.orderOnly() || selectedDdl() || kmerIndex==null
			|| scorePatience==null || scorePatience.shortlist<=0 || !matchedBaseWinner
			|| matchedWinnerRule!=NcrnaMatchedBaseWinner.MODEL_SCORE || matchedWinnerOffset!=.58
			|| reuseConsensusAlignment || mappingOracleExhaustive || alignmentCache!=null
			|| cmVerifier!=null || diagSink!=null || nativeRescue!=null || consensusPolicy){
			throw new IllegalArgumentException("Native rescue requires the explicit ordinary shared DDL/score-patience route before its first window");
		}
		nativeRescue=new NcrnaNativeRescue(library.length, count, minimumScore);
	}
	public NcrnaNativeRescue nativeRescue(){return nativeRescue;}
	public long pairedAlignmentFills(){return pairedAlignmentFills;}
	public long pairedAlignmentReuses(){return pairedAlignmentReuses;}
	/** Install before scanning; the primary ranker and its telemetry stay untouched. */
	protected final void enableBonusRescue(final NcrnaDdlProfileResource profiles){
		if(nativeRescue==null || rescueDdl!=null || ddlShortlist==null){
			throw new IllegalStateException("Configure one bonus rescue order only after the explicit shared native rescue");
		}
		NcrnaDdlShortlist.validateBonusRescue(ddlShortlist.profiles(), profiles);
		rescueDdl=new NcrnaDdlShortlist(profiles, library.length);
	}

	/** Changes only the profile used by the existing gated rejected-window rescue. */
	protected final void enableReplacementRescue(final NcrnaDdlProfileResource.ConsensusPair pair){
		if(pair==null || ddlShortlist==null || pair.memberOnly!=ddlShortlist.profiles()
			|| nativeRescue==null || rescueDdl!=null || consensusPolicy || windowCount!=0){
			throw new IllegalStateException("Replacement rescue needs its validated member primary and already configured native rescue before scanning");
		}
		rescueDdl=new NcrnaDdlShortlist(pair.replacement, library.length);
		consensusPolicy=true;
	}

	/** Explicit shared experiment; ordinary and previously measured routes stay off. */
	protected final void enableConsensusPolicy(final NcrnaDdlProfileResource.ConsensusPair pair, final boolean twoWalks){
		if(!(this instanceof NcrnaClanScavenger) || !"cobalamin_clan".equals(family)
			|| pair==null || ddlShortlist==null || pair.memberOnly!=ddlShortlist.profiles()
			|| scorePatience==null || !matchedBaseWinner || matchedWinnerRule!=NcrnaMatchedBaseWinner.MODEL_SCORE
			|| matchedWinnerOffset!=.58 || nativeRescue!=null || rescueDdl!=null || consensusPolicy
			|| alignmentCache!=null || reuseConsensusAlignment || mappingOracleExhaustive || cmVerifier!=null
			|| modelEndClipping || modelClipRescue || pacBioConsensusAlignment || hasJoinedRoute()
			|| boundaryFeatureVersion!=NcrnaBoundaryScorer.FEATURES_V1 || windowCount!=0){
			throw new IllegalStateException("Paired ranking requires the configured ordinary shared model-score walk before its first query");
		}
		ddlShortlist.configureConsensusPair(pair, !twoWalks);
		pairedWalk=twoWalks ? new NcrnaPairedWalk(library.length) : null;
		consensusPolicy=true;
	}
	/** Configure only before any query; member rules borrow the same native counts. */
	protected final void enableMemberNativeEligibility(final NcrnaFamily[] members){
		if(!consensusPolicy || pairedWalk!=null || ddlShortlist==null || kmerIndex==null || windowCount!=0){
			throw new IllegalStateException("Member-native eligibility belongs to the configured merged walk before scanning");
		}
		ddlShortlist.configureMemberEligibility(members);
	}
	/** The original native membership remains separately observable after widening admission. */
	protected final void enableDdlAdmission(final int minimumHits){
		if(!consensusPolicy || pairedWalk!=null || ddlShortlist==null || kmerIndex==null
			|| scorePatience==null || windowCount!=0 || !"cobalamin_clan".equals(family)){
			throw new IllegalStateException("DDL admission belongs to the configured shared merged walk before its first query");
		}
		ddlShortlist.configureDdlAdmission(minimumHits);
	}
	/** Omit native membership entirely; a missing index is a construction invariant. */
	protected final void enableDdlOnlyAdmission(final int minimumHits){
		if(!consensusPolicy || pairedWalk!=null || ddlShortlist==null || kmerIndex!=null
			|| scorePatience==null || windowCount!=0 || !"cobalamin_clan".equals(family)){
			throw new IllegalStateException("DDL-only admission needs the index-free merged clan before its first query");
		}
		ddlShortlist.configureDdlOnly(minimumHits);
	}
	/** One frozen composition factor reorders existing raw-hit admissions. */
	protected final void enableWindowDimers(final NcrnaRankingFeatures.Profiles windows){
		if(!consensusPolicy || pairedWalk!=null || ddlShortlist==null || !ddlShortlist.ddlOnly()
			|| kmerIndex!=null || scorePatience==null || windowCount!=0 || !"cobalamin_clan".equals(family)){
			throw new IllegalStateException("Window-dimer ranking belongs to the configured index-free merged clan before its first query");
		}
		ddlShortlist.configureWindowDimers(windows);
	}

	private void validateShortlistMode(final int topN, final boolean adaptive){
		validateShortlistIndex(topN);
		if(adaptiveMinHits!=adaptive){
			throw new IllegalStateException("Legacy shortlist iteration must retain its fixed/adaptive mode");
		}
	}
	private void validateShortlistIndex(final int topN){
		TrnaKmerIndex.validateTopN(topN);
		if(kmerIndex==null || indexScoreMargin>=0 || mappingOracleExhaustive || ddlShortlist!=null
			|| MitoSsuModelPolicy.coverage(family, modelNames)){
			throw new IllegalStateException("Shortlist iteration requires the matching fixed/adaptive "+
				"cardinality index, not an exhaustive, score-margin or mitochondrial-tier policy");
		}
	}

	/** Counts only real verifications; a length rejection is not an alignment. */
	public long mitoLengthSkips(){return mitoLengthSkips;}
	public long mitoAlignmentCount(){return mitoAlignmentCount;}
	public long original16sAlignmentCount(){return original16sAlignmentCount;}
	public long modelLengthChecks(){return modelLengthChecks;}
	public long modelLengthSkips(){return modelLengthSkips;}
	public long modelSpanRejects(){return modelSpanRejects;}
	public long alignmentCpuNanos(){return alignmentCpuNanos;}
	public long shortlistCpuNanos(){return shortlistCpuNanos;}
	public long hbmCpuNanos(){return hbmCpuNanos;}
	private void alignmentTimed(long start){if(start>=0){alignmentCpuNanos+=NcrnaCpuProfile.cpuNow()-start;}}
	/** Optional exact reuse shared only by policies on the same worker/library.
	 * The ordinary caller leaves this null. Tracebacks, clipping, HBM and endpoints
	 * still execute normally; this changes only repeated primary/rescue kernels.
	 */
	public void setAlignmentCache(final NcrnaAlignmentCache cache){
		if(cache!=null && matchedBaseWinner){
			throw new IllegalArgumentException("Shared match-numerator experiment requires uncached primary statistics; the old Scrabble cache retains endpoints only");
		}
		if(cache!=null && !cache.usesLibrary(library)){
			throw new IllegalArgumentException("Alignment cache must bind this scavenger's exact immutable model library");
		}
		alignmentCache=cache;
	}
	/** Only the explicitly experimental shared worker may change this comparison. */
	protected final void enableMatchedBaseWinner(final boolean enabled){
		if(enabled && (!"cobalamin_clan".equals(family) || modelThresholds==null || alignmentCache!=null)){
			throw new IllegalArgumentException("Match-numerator selection requires the bound shared clan and uncached alignment statistics");
		}
		matchedBaseWinner=enabled;
		matchedWinnerRule=NcrnaMatchedBaseWinner.MATCHES;
		matchedWinnerOffset=0.54;
		if(enabled && matchedPositions==null){matchedPositions=new int[7];}
	}
	protected final void enableAdjustedWinner(final boolean modelLength){
		enableMatchedBaseWinner(true);
		matchedWinnerRule=modelLength ? NcrnaMatchedBaseWinner.MODEL_SCORE : NcrnaMatchedBaseWinner.CIGAR_SCORE;
	}
	protected final void setAdjustedWinnerOffset(final double offset){
		if(!matchedBaseWinner || matchedWinnerRule==NcrnaMatchedBaseWinner.MATCHES
			|| !Double.isFinite(offset) || offset<0 || offset>=1){
			throw new IllegalArgumentException("An explicit shared adjusted-score rule needs a finite unrelated-identity offset in [0,1)");
		}
		matchedWinnerOffset=offset;
	}

	/** Records actual kernel CPU rather than counting cache lookup time as alignment. */
	private float alignIdentity(final int model, final byte[] sequence, final int[] positions, final boolean quantum){
		return alignIdentity(model, sequence, positions, quantum, NcrnaModelAttemptInstrumentSink.PRIMARY);
	}
	private float alignIdentity(final int model, final byte[] sequence, final int[] positions, final boolean quantum, final int stage){
		assert(model>=0 && model<library.length && sequence!=null)
			: "Shortlisted model IDs and candidate bytes must bind the actual verification request";
		observeAlignedModel(model, stage);
		final int pairedRoute=quantum ? NcrnaPairedWalk.QUANTUM : NcrnaPairedWalk.SCRABBLE;
		final boolean paired=pairedWalk!=null && pairedWalk.active() && stage==NcrnaModelAttemptInstrumentSink.PRIMARY;
		if(paired && pairedWalk.contains(model, sequence, pairedRoute)){
			pairedAlignmentReuses++;
			pairedWalk.restorePositions(model, quantum ? positions : matchedPositions);
			if(!quantum){
				matchedQueryLength=positions!=null || sequence.length>library[model].length ? library[model].length : sequence.length;
				if(positions!=null){System.arraycopy(matchedPositions, 0, positions, 0, 2);}
			}
			final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
			if(work!=null){work.reused(library[model].length, sequence.length);}
			return pairedWalk.identity(model);
		}
		if(alignmentCache!=null && quantum && selectedDdl()){
			assert(positions!=null) : "Selected Quantum verification keeps the model as query and the genomic window as reference";
			Arrays.fill(positions, 0);
		}
		if(alignmentCache!=null){
			final long before=alignmentCache.kernelCpuNanos();
			final float identity=quantum ? alignmentCache.quantum(model, sequence, positions)
				: alignmentCache.scrabble(model, sequence, positions);
			alignmentCpuNanos+=alignmentCache.kernelCpuNanos()-before;
			return identity;
		}
		final boolean observeState=modelAttemptSink!=null && matchedBaseWinner && stage==NcrnaModelAttemptInstrumentSink.PRIMARY;
		final int[] observedPositions=quantum ? positions : matchedPositions;
		final boolean resetHint=quantum && selectedDdl();
		final boolean incomingKnown=observeState && observedPositions!=null
			&& (resetHint || observedPositions[0]!=Integer.MIN_VALUE);
		final int incomingOffset=incomingKnown && !resetHint ? observedPositions[0] : 0;
		final boolean modelQuery=quantum || positions!=null || sequence.length>library[model].length;
		final long start=NcrnaCpuProfile.cpuNow();
		final float identity;
		if(quantum){identity=selectedDdl() ? NcrnaAlignmentWork.selectedQuantum(library[model], sequence, positions)
			: NcrnaAlignmentWork.quantum(library[model], sequence, positions, library[model].length);}
		else if(matchedBaseWinner && stage==NcrnaModelAttemptInstrumentSink.PRIMARY){
			// Observe the same Scrabble call. A nonnull capture vector prevents its
			// automatic swap, so explicitly preserve the old null-vector direction.
			final byte[] query=modelQuery ? library[model] : sequence;
			final byte[] reference=modelQuery ? sequence : library[model];
			identity=NcrnaAlignmentWork.scrabble(query, reference, matchedPositions, library[model].length);
			matchedQueryLength=query.length;
			if(positions!=null){
				positions[0]=matchedPositions[0];
				positions[1]=matchedPositions[1];
			}
		}
		else if(positions!=null){identity=NcrnaAlignmentWork.scrabble(library[model], sequence, positions, library[model].length);}
		else{identity=NcrnaAlignmentWork.scrabble(sequence, library[model], null, library[model].length);}
		alignmentTimed(start);
		if(observeState){
			try{modelAttemptSink.primaryAlignmentState(model,
				quantum ? NcrnaModelAttemptInstrumentSink.KERNEL_QUANTUM : NcrnaModelAttemptInstrumentSink.KERNEL_SCRABBLE,
				modelQuery, incomingKnown, incomingOffset, identity, observedPositions);}
			catch(RuntimeException | AssertionError failure){
				shared.KillSwitch.assertDie("Primary alignment-state observation failed on caller worker: "+failure);
				throw failure;
			}
		}
		if(paired){
			pairedWalk.savePositions(model, sequence, pairedRoute, identity, quantum ? positions : matchedPositions);
			pairedAlignmentFills++;
		}
		return identity;
	}
	/** Before each actual model attempt; a clan can attribute the preceding
	 * kernel deltas without changing the shared alignment scope or its observer. */
	protected void observeAlignedModel(final int model, final int stage){
		if(nativeRescue!=null){nativeRescue.aligned(model);}
		if(modelAttemptSink!=null){modelAttemptSink.alignedModel(model, stage);}
	}
	/** A clan flushes its last model's deltas on rejection as well as acceptance. */
	protected void completedWindow(){}
	/** Final verifier acceptance, before resolution and path selection. */
	protected void observeAcceptedModel(final int model){}
	private void observePatienceStop(final int rank, final int stage){
		if(modelPatience>=0 && modelAttemptSink!=null){modelAttemptSink.patienceStopped(rank, stage);}
	}
	/** Called before an immutable scheduled proposal enters verification. */
	protected void scheduledWindow(final int[] window){}
	/** Sum of candidate input spans at actual alignment calls, including endpoint trimming. */
	public long alignedBases(){return alignedBases;}
	/** HBM evaluations count separately; reusing a traceback is not another alignment. */
	public long hbmScoreCalls(){return hbmScoreCalls;}
	public long hbmBasesScored(){return hbmBasesScored;}
	/** Seed occurrences admitted to this family's scavenger after its input/minimum-length guards. */
	public long kmerHitCount(){return kmerHitCount;}
	/** Windows scheduled across both passes, before the seed-count and model filters. */
	public long windowCount(){return windowCount;}
	public long windowBases(){return windowBases;}
	private void recordWindow(final int start, final int stop){
		assert(start>=0 && stop>=start) : "Scheduled-window statistics count the physical post-claim interval exactly once";
		windowCount++;
		windowBases+=(long)stop-start+1;
	}
	public long boundaryNanos(){return boundaryNanos;}
	public boolean hasPerModelBoundaryResources(){return boundaryNetsByModel!=null;}
	boolean endpointUsesPerSiteScrabble(){return NcrnaBoundaryScorer.usesPerSiteScrabble(boundaryFeatureVersion);}

	/** Development-harness support for model-dispatched V3 endpoint resources.
	 * The ordinary family-wide resources remain the fallback and all production
	 * construction paths remain unchanged. Each net is cloned because feedForward
	 * mutates Cell state. Consensus tables are read-only after loading; the existing
	 * family-wide tables supply the second half of the V3 profile blend. */
	void setPerModelBoundaryResources(CellNet[] nets,
			TrnaBoundaryFeatures.NinemerTable[] startTables,
			TrnaBoundaryFeatures.NinemerTable[] stopTables){
		if(nets==null || startTables==null || stopTables==null || nets.length!=library.length
				|| startTables.length!=library.length || stopTables.length!=library.length){
			throw new IllegalArgumentException("Per-model boundary resources must exactly match consensus count "+
				library.length);
		}
		boundaryNetsByModel=new CellNet[library.length];
		boundaryStartTablesByModel=startTables.clone();
		boundaryStopTablesByModel=stopTables.clone();
		for(int i=0; i<library.length; i++){
			if(nets[i]==null || startTables[i]==null || stopTables[i]==null){
				throw new IllegalArgumentException("Missing per-model boundary resources for consensus index "+i);
			}
			boundaryNetsByModel[i]=nets[i].copy(false);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Scavenger Pass       ----------------*/
	/*--------------------------------------------------------------*/

	public ArrayList<Orf> scavenge(String name, byte[] bases, int strand, ArrayList<int[]> called){
		validate16sPartialRescue();
		if(bases==null || bases.length<inputMinLength() || library==null || kmerSet==null){return new ArrayList<Orf>();}
		final int[] hits=findKmerHitPositions(bases);
		return scavenge(name, bases, strand, called, hits,
			votingEnabled() || joinedPositions!=null || requiresWindowSeedKeys() && hits.length>0 ? findKmerHitKeys(bases, hits) : null);
	}
	/** Only explicitly configured key-aware nonvoting window builders opt in.
	 * The ordinary shared scanner and mutable family resources remain unchanged. */
	protected boolean requiresWindowSeedKeys(){return keyBounds!=null;}

	/** Configure immutable resources once before any query; the ordinary no-file route stays unchanged. */
	public void setKeyBounds(final NcrnaOverlapWindowBuilder.Caps caps){
		if(caps==null || caps.chainCeiling<=0 || keyBounds!=null || windowCount!=0 || kLong!=17){
			throw new IllegalArgumentException("Per-key windows require one positive-ceiling K17 table before queries: "+family);
		}
		keyBounds=caps;
		keyWindowBuilder=new NcrnaOverlapWindowBuilder();
	}

	/** Runs the unchanged family-local scavenger using a hit stream produced by
	 * the shared 17-mer front end. */
	public ArrayList<Orf> scavenge(String name, byte[] bases, int strand, ArrayList<int[]> called,
			int[] hitPositions){
		return scavenge(name, bases, strand, called, hitPositions, null);
	}

	/** Returns discovery candidates. Glycine retains raw bounds through selection;
	 * a direct output consumer must call NcrnaReportedOrf.applyTo after selecting calls.
	 */
	public ArrayList<Orf> scavenge(String name, byte[] bases, int strand, ArrayList<int[]> called,
			int[] hitPositions, long[] hitKeys){
		ArrayList<Orf> results=new ArrayList<>();
		validate16sPartialRescue();
		if(bases==null || bases.length<inputMinLength() || library==null || kmerSet==null){return results;}
		if(hitPositions==null){throw new IllegalArgumentException("Null ncRNA seed-hit stream for "+family);}
		if(requiresWindowSeedKeys() && hitPositions.length>0){
			// The ordinary unified scanner deliberately omits nonvoting key arrays.
			// Reconstruct only its supplied hits, never perform another genome scan.
			if(hitKeys==null || hitKeys.length==0){hitKeys=findKmerHitKeys(bases, hitPositions);}
			if(hitKeys.length!=hitPositions.length){
				throw new IllegalArgumentException("Key-aware windows require one actual forward seed identity per supplied hit for "+family);
			}
		}
		if((votingEnabled() || joinedPositions!=null) && (hitKeys==null || hitKeys.length!=hitPositions.length)){
			throw new IllegalArgumentException("Seed voting requires one key per hit for "+family);
		}
		kmerHitCount+=hitPositions.length;
		if(workloadSink!=null){workloadSink.seedHits(name, strand, Arrays.copyOf(hitPositions, hitPositions.length));}
		if(diagSink!=null){
			diagSink.seed(diagFamily,name,strand,bases.length,
				Arrays.copyOf(hitPositions,hitPositions.length));
		}
		if(DEBUG){System.err.println("DEBUG scavenge name="+name+" strand="+strand+" bases.length="+bases.length
			+" hitPositions="+Arrays.toString(hitPositions));}
		if(hitPositions.length==0){return results;}
		final ArrayList<int[]> joinedPrior=hasJoinedRoute()?new ArrayList<int[]>(called):null;
		ArrayList<int[]> windows=prepareCandidateWindows(name, bases, strand, 1, hitPositions, hitKeys);
		if(DEBUG){System.err.println("DEBUG windows after collapse: "+dumpWindows(windows));}
		windows=subtractClaimed(windows, called, bases.length);
		if(DEBUG){System.err.println("DEBUG windows after subtractClaimed: "+dumpWindows(windows));}
		if(refreshClaimedWindows){
			alignPassAgainstSnapshot(name,bases,strand,1,windows,new ArrayList<int[]>(called),
				hitPositions,hitKeys,called,results);
		}else{
			for(int[] original : windows){
				recordWindow(original[0], original[1]);
				scheduledWindow(original);
				if(workloadSink!=null){workloadSink.scheduledWindow(name, strand, 1, original[0], original[1]);}
				Orf orf=alignWindow(name, bases, strand, 1, original[0], original[1],
					windowSource(original), hitPositions, hitKeys);
				if(DEBUG){System.err.println("DEBUG alignWindow("+original[0]+","+original[1]+") -> "+
					(orf==null ? "null" : (orf.start+"-"+orf.stop+" score="+orf.orfScore)));}
				if(orf!=null){called.add(new int[]{orf.start, orf.stop});results.add(orf);emitInstrumentation(orf);}
			}
			if(hasJoinedRoute()){
				final ArrayList<Orf> joined=new ArrayList<Orf>();
				appendJoinedCandidates(name,bases,strand,joinedPrior,hitPositions,hitKeys,joined);
				for(Orf orf:joined){called.add(new int[]{orf.start,orf.stop});results.add(orf);emitInstrumentation(orf);}
			}
		}
		if(scavengePass2){
			int[] nearHits=findNearbyUnclaimed(hitPositions, called, bases.length);
			if(nearHits.length>0){
				long[] nearKeys=(votingEnabled() || requiresWindowSeedKeys() ? subsetKeys(hitPositions, hitKeys, nearHits) : null);
				ArrayList<int[]> pass2Windows=prepareCandidateWindows(name, bases, strand, 2, nearHits, nearKeys);
				pass2Windows=subtractClaimed(pass2Windows, called, bases.length);
				if(refreshClaimedWindows){
					alignPassAgainstSnapshot(name,bases,strand,2,pass2Windows,
						new ArrayList<int[]>(called),nearHits,nearKeys,called,results);
				}else{
					for(int[] original : pass2Windows){
						recordWindow(original[0], original[1]);
						scheduledWindow(original);
						if(workloadSink!=null){workloadSink.scheduledWindow(name, strand, 2, original[0], original[1]);}
						Orf orf=alignWindow(name, bases, strand, 2, original[0], original[1], windowSource(original), nearHits, nearKeys);
						if(orf!=null){called.add(new int[]{orf.start, orf.stop});results.add(orf);emitInstrumentation(orf);}
					}
				}
			}
		}
		return results;
	}

	/** Evaluates one pass against a stable snapshot of claims that existed before the
	 * pass.  New candidates cannot starve later, higher-scoring candidates merely by
	 * appearing first; mutually overlapping same-family candidates are resolved after
	 * all windows have been evaluated, then the winners become claims for the next pass. */
	private void alignPassAgainstSnapshot(String name,byte[] bases,int strand,int pass,
			ArrayList<int[]> windows,ArrayList<int[]> claimSnapshot,int[] hitPositions,long[] hitKeys,
			ArrayList<int[]> called,ArrayList<Orf> results){
		final ArrayList<Orf> candidates=new ArrayList<Orf>();
		for(int[] original:windows){
			final ArrayList<int[]> pending=new ArrayList<int[]>(1);pending.add(original);
			for(int[] w:subtractClaimed(pending,claimSnapshot,bases.length)){
				recordWindow(w[0], w[1]);
				if(workloadSink!=null){workloadSink.scheduledWindow(name,strand,pass,w[0],w[1]);}
				final Orf orf=alignWindow(name,bases,strand,pass,w[0],w[1],windowSource(w),hitPositions,hitKeys);
				if(DEBUG){System.err.println("DEBUG alignWindow("+w[0]+","+w[1]+") -> "+
					(orf==null ? "null" : (orf.start+"-"+orf.stop+" score="+orf.orfScore)));}
				if(orf!=null){candidates.add(orf);}
			}
		}
		if(pass==1 && hasJoinedRoute()){
			appendJoinedCandidates(name,bases,strand,claimSnapshot,hitPositions,hitKeys,candidates);
		}
		commitSnapshotCandidates(candidates,called,results);
	}
	private void appendJoinedCandidates(String name,byte[] bases,int strand,ArrayList<int[]> claimSnapshot,
			int[] hitPositions,long[] hitKeys,ArrayList<Orf> candidates){
		assert(hasJoinedRoute() && claimSnapshot!=null) :
			"Joined windows must see claims from before ordinary candidates are committed";
		if(cmVerifier!=null || !pacBioConsensusAlignment || !pacBioRolling){
			throw new IllegalStateException("Joined fast replay must use rolling MSA and no CM");
		}
		final Euk18sJoinedProposals.Group group=joinedPositions==null ? joinedProposals.get(name,strand) :
			liveJoinedGroup(bases.length,strand,hitPositions,hitKeys);
		if(group!=null){for(Euk18sJoinedProposals.Proposal proposal:group.rows){
				if(proposal.stop>bases.length){
					throw new IllegalArgumentException("Joined proposal exceeds its original shred: "+name);
				}
				final int lo=strand==0 ? proposal.start-1 : bases.length-proposal.stop,
					hi=strand==0 ? proposal.stop-1 : bases.length-proposal.start;
				final ArrayList<int[]> pending=new ArrayList<int[]>(1);
				pending.add(new int[]{lo,hi,WINDOW_JOINED});
				for(int[] w:subtractClaimed(pending,claimSnapshot,bases.length)){
					recordWindow(w[0], w[1]);
					if(workloadSink!=null){workloadSink.scheduledWindow(name,strand,1,w[0],w[1]);}
					final Orf orf=alignJoinedWindow(name,bases,strand,w[0],w[1],proposal.model,hitPositions,hitKeys);
					if(orf!=null){candidates.add(orf);}
				}
			}}
	}
	private boolean hasJoinedRoute(){return joinedProposals!=null || joinedPositions!=null;}
	private Euk18sJoinedProposals.Group liveJoinedGroup(int length,int strand,int[] centers,long[] keys){
		assert(joinedPositions!=null && centers!=null && keys!=null) :
			"Live proposals consume the existing family hit stream and its bound positions";
		if(joinedBuilder==null){joinedBuilder=new SeedInsertionWindowBuilder();}
		final SeedInsertionWindowBuilder.Result built=joinedBuilder.build(centers,keys,length,
			joinedPositions,joinedSideSupport,60,60,256,4096);
		final Euk18sJoinedProposals.Group group=new Euk18sJoinedProposals.Group();
		final map.LongHashSet[] seen=new map.LongHashSet[joinedPositions.modelCount()];
		for(SeedInsertionWindowBuilder.Proposal p:built.proposals){
			if(!p.eligible()){continue;}if(seen[p.model]==null){seen[p.model]=new map.LongHashSet();}
			if(!seen[p.model].add(((long)p.start<<32)|(p.stop&0xffffffffL))){continue;}
			final int start=strand==0?p.start+1:length-p.stop,stop=strand==0?p.stop+1:length-p.start;
			group.rows.add(new Euk18sJoinedProposals.Proposal(start,stop,p.model));
		}
		return group;
	}
	/** Same acceptance and score as the fast caller, with tagged span/core handling. */
	public Orf alignJoinedWindow(String name,byte[] bases,int strand,int start,int stop,int model,
			int[] hitPositions,long[] hitKeys){
		if(cmVerifier!=null || !pacBioConsensusAlignment || !pacBioRolling ||
			start<0 || stop>=bases.length || start>stop){
			throw new IllegalArgumentException("Joined fast window must be physical, rolling and CM-free");
		}
		final byte[] seq=copyRegionUpper(bases,start,stop+1);
		if(modelAttemptSink!=null || attemptLog!=null){
			final long startCpu=NcrnaCpuProfile.cpuNow();kmerIndex.shortlist(seq,indexTopN,indexScoreMargin);
			if(startCpu>=0){shortlistCpuNanos+=NcrnaCpuProfile.cpuNow()-startCpu;}
		}// Diagnostic counts must not reuse the preceding ordinary window's counts.
		return alignWindowOnce(name,bases,strand,1,start,stop,WINDOW_JOINED,hitPositions,hitKeys,seq,
			new int[]{model},countHits(hitPositions,start+8,stop-8),false,true);
	}

	/** Commits only snapshot-resolver winners and emits capture for those returned calls. */
	public void commitSnapshotCandidates(ArrayList<Orf> candidates,ArrayList<int[]> called,ArrayList<Orf> results){
		final ArrayList<Orf> selected=selectBestNonOverlapping(candidates);
		for(Orf orf:selected){
			called.add(new int[]{orf.start,orf.stop});results.add(orf);emitInstrumentation(orf);
		}
		emitResolvedInstrumentation(candidates,selected);
	}

	/** Keeps the maximum-score call in each reciprocal-half-overlap conflict component.
	 * Low-overlap adjacent same-family genes remain distinct; this is required for the
	 * Pneumocystis LSU repeat pair that shares only 277 bp of roughly 3.4 kb. */
	public static ArrayList<Orf> selectBestNonOverlapping(ArrayList<Orf> candidates){
		final ArrayList<Orf> sorted=new ArrayList<Orf>(candidates);
		sorted.sort((a,b)->compareSnapshotCandidates(a,b));
		final int n=sorted.size();if(n<2){return sorted;}
		final int[] parent=new int[n],winner=new int[n];for(int i=0;i<n;i++){parent[i]=i;winner[i]=-1;}
		for(int i=0;i<n;i++){
			for(int j=i+1;j<n;j++){
				if(snapshotConflict(sorted.get(i),sorted.get(j))){unionSnapshot(parent,i,j);}
			}
		}
		for(int i=0;i<n;i++){
			final int root=findSnapshot(parent,i),old=winner[root];
			if(old<0 || sorted.get(i).orfScore>sorted.get(old).orfScore ||
				(sorted.get(i).orfScore==sorted.get(old).orfScore &&
				compareSnapshotCandidates(sorted.get(i),sorted.get(old))<0)){
				winner[root]=i;
			}
		}
		final ArrayList<Orf> selected=new ArrayList<Orf>();
		for(int i=0;i<n;i++){if(winner[findSnapshot(parent,i)]==i){selected.add(sorted.get(i));}}
		Collections.sort(selected);
		for(int i=0;i<selected.size();i++){
			for(int j=i+1;j<selected.size();j++){
				assert(!snapshotConflict(selected.get(i),selected.get(j))) :
					"Snapshot resolver retained a reciprocal-half-overlap same-family conflict";
			}
		}
		return selected;
	}

	public static boolean snapshotConflict(Orf a,Orf b){
		if(a.strand!=b.strand||!a.scafName.equals(b.scafName)||compareNullable(a.ncrnaFamily,b.ncrnaFamily)!=0){return false;}
		final int overlap=Tools.min(a.stop,b.stop)-Tools.max(a.start,b.start)+1;
		return overlap>0&&2L*overlap>=a.stop-a.start+1L&&2L*overlap>=b.stop-b.start+1L;
	}

	private static int findSnapshot(int[] parent,int x){
		int root=x;
		while(parent[root]!=root){root=parent[root];}
		while(parent[x]!=x){
			final int next=parent[x];
			parent[x]=root;
			x=next;
		}
		return root;
	}
	private static void unionSnapshot(int[] parent,int a,int b){
		final int x=findSnapshot(parent,a),y=findSnapshot(parent,b);
		if(x!=y){parent[Tools.max(x,y)]=Tools.min(x,y);}
	}

	/** Total biological/provenance order used before DP.  Exact weight ties prefer
	 * the earlier item in this order because the recurrence keeps the existing path. */
	static int compareSnapshotCandidates(Orf a,Orf b){
		int x=Integer.compare(a.stop,b.stop);if(x!=0){return x;}
		x=Integer.compare(a.start,b.start);if(x!=0){return x;}
		x=-Float.compare(a.orfScore,b.orfScore);if(x!=0){return x;}
		x=compareNullable(a.trnaModel,b.trnaModel);if(x!=0){return x;}
		x=compareNullable(a.ncrnaFamily,b.ncrnaFamily);if(x!=0){return x;}
		x=Integer.compare(a.type,b.type);if(x!=0){return x;}
		x=Integer.compare(a.strand,b.strand);if(x!=0){return x;}
		return Integer.compare(a.frame,b.frame);
	}

	private static int compareNullable(String a,String b){
		if(a==b){return 0;}if(a==null){return -1;}if(b==null){return 1;}return a.compareTo(b);
	}

	/** Temporary diagnostic flag (Neptune, 2026-08-23): traces kmer hits, candidate window
	 * construction, and per-model alignment scores for FN root-cause diagnosis. Default false,
	 * zero cost when off. Not wired to a command-line flag -- toggle+recompile for one-off use. */
	static boolean DEBUG=Boolean.getBoolean("ncrna.debug");

	private static String dumpWindows(ArrayList<int[]> windows){
		StringBuilder sb=new StringBuilder("[");
		for(int[] w : windows){sb.append("(").append(w[0]).append(",").append(w[1]).append(") ");}
		sb.append("]");
		return sb.toString();
	}

	int[] findKmerHitPositions(byte[] bases){
		if(kmerSet==null || kLong<=0 || kLong>31 || bases.length<kLong){return EMPTY;}
		final long kmask=~((-1L)<<(2*kLong));
		final byte[] bton=AminoAcid.baseToNumber;
		IntList hits=new IntList();
		long kmer=0; int len=0;
		for(int i=0; i<bases.length; i++){
			final int x=bton[bases[i]];
			if(x>=0){
				kmer=((kmer<<2)|x)&kmask; len++;
				if(len>=kLong && kmerSet.contains(kmer)){hits.add(i-kLong/2);}
			}else{len=0; kmer=0;}
		}
		return hits.toArray();
	}

	private long[] findKmerHitKeys(byte[] bases, int[] hits){
		return NcrnaOverlapWindowBuilder.hitKeys(bases, hits, kLong);
	}

	/** Restricts vote observation to generated proposals, before claims or endpoint voting.
	 * Diagnostic-only keys never replace the science stream used by computeVotes. */
	private ArrayList<int[]> prepareCandidateWindows(String name, byte[] bases, int strand, int pass,
			int[] positions, long[] keys){
		if(voteDiagSink==null || !voteWindows){return prepareCandidateWindows(positions, keys, bases.length);}
		assert(voteTrace==null) :
			shared.KillSwitch.assertDie("Window trace context must not leak between scavenger passes or endpoint voting");
		try{
			final long[] observedKeys=keys!=null ? keys : diagnosticKeys(bases, positions);
			voteTrace=new NcrnaVoteDiagnostics(voteDiagSink, voteDiagFamily, name, strand, bases.length, pass,
				voteSlack, windowPad, positions, observedKeys, voteTable);
			return prepareCandidateWindows(positions, keys, bases.length);
		}catch(RuntimeException | AssertionError e){
			shared.KillSwitch.assertDie("Generated-vote diagnostics failed on caller worker: "+e);throw e;
		}finally{voteTrace=null;}
	}

	/** Unknown or invalid diagnostic-only reconstruction remains unavailable. */
	private long[] diagnosticKeys(byte[] bases, int[] positions){
		final long[] keys=new long[positions.length];Arrays.fill(keys, NcrnaVoteDiagnostics.UNKNOWN);
		if(kLong<1 || kLong>31){return keys;}
		for(int i=0; i<positions.length; i++){
			final long start=(long)positions[i]-kLong/2;
			if(start<0 || start+kLong>bases.length){continue;}
			long key=0;boolean valid=true;
			for(int j=0; j<kLong; j++){
				final int base=bases[(int)start+j];
				final int x=base<0 || base>=AminoAcid.baseToNumber.length ? -1 : AminoAcid.baseToNumber[base];
				if(x<0){valid=false;break;}key=(key<<2)|x;
			}
			if(valid){keys[i]=key;}
		}
		return keys;
	}

	/** One window preparation seam for both passes; opt-in changes no legacy family. */
	public ArrayList<int[]> prepareCandidateWindows(int[] positions, long[] keys, int seqLen){
		initializeMitoMinimums();
		if(keyBounds!=null){
			int edge=physicalEdgeMinLen;
			if(prok16sPartialMinLen>0){edge=edge==0 ? prok16sPartialMinLen : Math.min(edge, prok16sPartialMinLen);}
			// The existing mitochondrial exception tests inclusive width, while the ordinary floor tests stop-start.
			final int minimum=mitoMinimum>0 ? Math.max(1, Math.min(minLen, mitoMinimum-1)) : minLen;
			return keyWindowBuilder.build(positions, keys, seqLen, windowPad, keyBounds.union,
				minimum, edge, keyBounds, keyBounds.chainCeiling, true);
		}
		if(collapsedWindowPad<0 || collapsedWindowPad>0 && (voteWindows || voteBeforePadding
				|| 2L*collapsedWindowPad+kLong<minLen)){
			throw new IllegalArgumentException("Collapsed-window padding requires nonvoting windows and the "+
				"unchanged gene-length floor: "+family);
		}
		if(voteBeforePadding){
			if(!voteWindows || voteTable==null){
				throw new IllegalStateException("Vote-before-padding requires enabled window votes and a "+
					"bound table: "+family);
			}
			if(voteWindowBuilder==null){
				voteWindowBuilder=new SeedVoteWindowBuilder();
				final int[] lengths=new int[library.length];
				for(int i=0; i<lengths.length; i++){lengths[i]=library[i].length;}
				Arrays.sort(lengths);
				fallbackCoreLength=lengths[lengths.length/2];
			}
			final ArrayList<int[]> windows;
			try{
				windows=voteWindowBuilder.build(positions, keys, seqLen, voteTable, kLong, minLen,
					windowPad, voteSlack, collapseFrac, fallbackCoreLength, voteTrace);
			}catch(RuntimeException | AssertionError e){
				shared.KillSwitch.assertDie("Seed-voted window construction failed on caller worker: "+e);
				throw e;
			}
			votedWindows+=voteWindowBuilder.voted;
			voteWindowFallbacks+=voteWindowBuilder.fallbackWindows;
			return windows;
		}
		final ArrayList<int[]> windows=collapseByIntersection(buildCandidateWindows(positions, seqLen, windowPad), seqLen);
		if(voteWindows){applyVoteWindows(windows, positions, keys, seqLen);}return windows;
	}

	/** Explicit ordinary-window experiment. Reuses the existing intersection and
	 * length/physical-edge floors without changing immutable family resources.
	 * Seed positions are centers, exactly as in the ordinary control above. */
	final ArrayList<int[]> preparePaddedCandidateWindows(final int[] positions, final int seqLen, final int padding){
		if(padding<0 || padding>windowPad || voteWindows || voteBeforePadding || voteEnds
				|| preserveContainingWindows || collapsedWindowPad!=0 || hasJoinedRoute()){
			throw new IllegalArgumentException("Explicit proposal padding only narrows ordinary nonvoting windows: "+family);
		}
		assert(positions!=null && seqLen>0)
			: "Member proposals borrow the caller's actual seed centers and nonempty contig length";
		initializeMitoMinimums();
		return collapseByIntersection(buildCandidateWindows(positions, seqLen, padding), seqLen);
	}

	private ArrayList<int[]> buildCandidateWindows(int[] hitPositions, int seqLen, final int padding){
		ArrayList<int[]> windows=new ArrayList<>();
		for(int center : hitPositions){
			int start=(int)Math.max(0L, (long)center-padding);
			int stop=(int)Math.min(seqLen-1L, (long)center+padding+kLong);
			if(windowGeometry!=null){windowGeometry.raw(stop-start+1);}
			windows.add(collapsedWindowPad==0 ? new int[]{start, stop, WINDOW_COLLAPSE}
				: new int[]{start, stop, WINDOW_COLLAPSE, center});
		}
		return windows;
	}

	/** No explicit upper bound on the merged window size -- matches TrnaCaller's own
	 * collapseByIntersection, which has never capped this either (SCAV_QUANTUM_THRESH
	 * only switches the aligner for large windows, it doesn't reject them). */
	private ArrayList<int[]> collapseByIntersection(ArrayList<int[]> windows, int seqLen){
		if(windows.size()<2){
			if(windowGeometry!=null && windows.size()==1){windowGeometry.group(windows.get(0), 1, true);}
			return windows;
		}
		windows.sort((a, b)->a[0]-b[0]);
		ArrayList<int[]> result=new ArrayList<>();
		int[] current=windows.get(0);
		int first=0;
		for(int i=1; i<windows.size(); i++){
			int[] next=windows.get(i);
			// Borreliella prok16s_0: a neighboring fragment's edge-clipped [0,1856]
			// proposal used to truncate a containing [0,2491] proposal. Keep the
			// containing proposal, not an unbounded union of partially overlapping ones.
			if(preserveContainingWindows){
				if(current[0]<=next[0] && current[1]>=next[1]){continue;}
				if(next[0]<=current[0] && next[1]>=current[1]){current=next;continue;}
			}
			int overlap=Tools.min(current[1], next[1])-Tools.max(current[0], next[0]);
			int shorter=Tools.min(current[1]-current[0], next[1]-next[0]);
			if(overlap>0 && overlap>=shorter*collapseFrac){
				current=new int[]{Tools.max(current[0], next[0]), Tools.min(current[1], next[1]), WINDOW_COLLAPSE};
			}else{
				if(windowGeometry!=null){windowGeometry.group(current, i-first, retainWindow(current, seqLen));}
				if(retainWindow(current, seqLen)){result.add(current);}
				else{retainPaddedCollapse(current,windows,first,i-1,seqLen,result);}
				current=next;
				first=i;
			}
		}
		if(windowGeometry!=null){windowGeometry.group(current, windows.size()-first, retainWindow(current, seqLen));}
		if(retainWindow(current, seqLen)){result.add(current);}
		else{retainPaddedCollapse(current,windows,first,windows.size()-1,seqLen,result);}
		return result;
	}

	/** Ordinary geometry only; retained rows are before claims and seed admission.
	 * In particular, preserve the legacy single-window fast path's lack of a
	 * preparation-time length check; subtractClaimed applies the ordinary floor. */
	final WindowGeometry enableWindowGeometry(){
		if(windowGeometry!=null || voteWindows || voteBeforePadding || voteEnds
				|| preserveContainingWindows || collapsedWindowPad!=0 || hasJoinedRoute()){
			throw new IllegalArgumentException("Window geometry requires one ordinary nonvoting observer: "+family);
		}
		windowGeometry=new WindowGeometry();
		return windowGeometry;
	}

	public static final class WindowGeometry{
		private void raw(final int length){
			assert(length>0) : shared.KillSwitch.assertDie("Raw geometry counts actual inclusive seed-window widths");
			rawWindows++;
			rawBases+=length;
		}
		private void group(final int[] window, final int contributors, final boolean retained){
			assert(contributors>0 && window[1]>=window[0])
				: shared.KillSwitch.assertDie("Prepared geometry must conserve each actual nonempty seed-hit cluster");
			final long length=(long)window[1]-window[0]+1;
			if(!retained){
				droppedWindows++;
				droppedContributors+=contributors;
			}else if(contributors==1){
				separateWindows++;
				separateBases+=length;
			}else{
				intersectedWindows++;
				intersectedBases+=length;
				intersectedContributors+=contributors;
			}
		}
		public void add(final WindowGeometry other){
			assert(other!=null && other!=this && other.conserves())
				: shared.KillSwitch.assertDie("Joined window geometry must conserve raw seed-hit contributors before merging");
			rawWindows+=other.rawWindows;
			rawBases+=other.rawBases;
			separateWindows+=other.separateWindows;
			separateBases+=other.separateBases;
			intersectedWindows+=other.intersectedWindows;
			intersectedBases+=other.intersectedBases;
			intersectedContributors+=other.intersectedContributors;
			droppedWindows+=other.droppedWindows;
			droppedContributors+=other.droppedContributors;
		}
		public boolean conserves(){return rawWindows==separateWindows+intersectedContributors+droppedContributors;}
		public long rawWindows, rawBases, separateWindows, separateBases;
		public long intersectedWindows, intersectedBases, intersectedContributors, droppedWindows, droppedContributors;
	}
	private WindowGeometry windowGeometry;

	/** Only an otherwise discarded intersection may use its original cluster's median seed.
	 * No claim subtraction is repeated or undone; the existing gene floor still applies. */
	private void retainPaddedCollapse(int[] discarded,ArrayList<int[]> originals,int first,int last,
			int seqLen,ArrayList<int[]> result){
		assert(first>=0 && first<=last && last<originals.size()) :
			"Median must belong to the exact seed cluster that collapsed";
		if(collapsedWindowPad>0){
			final int[] median=originals.get(first+(last-first)/2);
			assert(median.length==4) :
				"Opt-in seed windows retain their actual centers; intersections are never used to infer one";
			final int center=median[3];
			final int start=(int)Math.max(0L,(long)center-collapsedWindowPad);
			final int stop=(int)Math.min(seqLen-1L,(long)center+collapsedWindowPad+kLong);
			final int[] padded={start,stop,WINDOW_COLLAPSE};
			if(retainWindow(padded,seqLen)){result.add(padded);return;}
		}
		diagnoseCollapsedDrop(discarded);
	}

	private void diagnoseCollapsedDrop(int[] window){
		if(voteTrace==null){return;}
		voteTrace.resetVote();
		voteTrace.legacy(window[0], window[1], window[0], window[1], "dropped", "SHORT_COLLAPSED_WINDOW");
	}

	/** Subtracts every claimed interval from every window, keeping BOTH surviving remainders when a
	 * claim lands strictly inside a window (2026-08-27 fix, mirrors the identical fix in
	 * TrnaCaller.subtractClaimed -- see that javadoc for the root-cause trace; found via the tRNA path
	 * first, applied here because this class shares the same buggy pattern). Carries a list of
	 * surviving segments through every claim so a claim strictly inside a window correctly produces
	 * TWO output windows (left + right), not zero or one. */
	protected ArrayList<int[]> subtractClaimed(ArrayList<int[]> windows, ArrayList<int[]> claimed, int seqLen){
		ArrayList<int[]> result=new ArrayList<>();
		for(int[] w : windows){
			ArrayList<int[]> segments=new ArrayList<>();
			segments.add(claimPart(w, w[0], w[1]));
			for(int[] c : claimed){
				ArrayList<int[]> next=new ArrayList<>();
				for(int[] seg : segments){
					final int lo=seg[0], hi=seg[1];
					if(hi<c[0] || lo>c[1]){
						next.add(seg);//no overlap with this claim -- unchanged
						continue;
					}
					if(lo<c[0]){next.add(claimPart(seg, lo, c[0]-1));}//left remainder survives
					if(hi>c[1]){next.add(claimPart(seg, c[1]+1, hi));}//right remainder survives
					//neither branch fires -> claim fully covers this segment, it's consumed
				}
				segments=next;
			}
			//TODO: Probable bug (pre-existing, not fixed here -- see the matching TODO in
			//TrnaCaller.subtractClaimed) -- hi-lo>=minLen treats an inclusive [lo,hi] range as if it
			//had hi-lo bases, when it actually has hi-lo+1. Not changed here; flagging only.
			for(int[] seg : segments){
				if(retainWindow(seg, seqLen)){result.add(seg);}
			}
		}
		return result;
	}
	private int[] claimPart(final int[] window, final int start, final int stop){
		return keyBounds==null ? new int[]{start, stop, windowSource(window)}
			: NcrnaOverlapWindowBuilder.part(window, start, stop);
	}

	/** A claimed interval or an N gap is not an original-contig boundary. */
	private boolean physical16sEdge(int start, int stop, int seqLen){
		return prok16sPartialMinLen>0 && (start==0 || stop==seqLen-1);
	}
	private int inputMinLength(){
		return schedulingMinimum(prok16sPartialMinLen>0 ? Tools.min(minLen, prok16sPartialMinLen) : minLen);
	}
	private int schedulingMinimum(final int ordinary){return mitoMinimum>0 ? Tools.min(ordinary, mitoMinimum) : ordinary;}
	private boolean retainWindow(int[] window, int seqLen){
		assert(window[0]>=0 && window[1]<seqLen) :
			"Physical-edge rescue requires original-contig coordinates after claim subtraction";
		// Preserve the historical internal-window filter, including its documented inclusive-length TODO.
		return window[1]-window[0]>=minLen || (mitoMinimum>0 && window[1]-window[0]+1>=mitoMinimum)
			|| (physicalEdgeMinLen>0 && (window[0]==0 || window[1]==seqLen-1)
			&& window[1]-window[0]+1>=physicalEdgeMinLen) || (physical16sEdge(window[0], window[1], seqLen)
			&& window[1]-window[0]+1>=prok16sPartialMinLen);
	}
	private void validate16sPartialRescue(){
		if(library!=null && kmerIndex==null && ddlShortlist==null){
			throw new IllegalStateException("A caller without its native index must bind explicit sketch-only profiles before use");
		}
		initializeMitoMinimums();
		if(physicalEdgeMinLen>0 && !annotate){
			throw new IllegalStateException("Physical-edge policy requires named models so partials "+
				"cannot enter the unannotated endpoint-voting path: "+family);
		}
		if(prok16sPartialMinLen==0){return;}
		final boolean supportedPair=("16S".equals(family) && outputType==ProkObject.r16S)
			|| ("23S".equals(family) && outputType==ProkObject.r23S);
		if(prok16sPartialMinLen<1 || prok16sPartialMinLen>minLen || !supportedPair
				|| !reuseConsensusAlignment || trimAlignmentExtent
				|| models!=null || modelEndClipping || modelClipRescue || pacBioConsensusAlignment
				|| voteWindows || voteEnds || voteBeforePadding || hasJoinedRoute() || cmVerifier!=null
				|| boundaryNetsByModel!=null || boundary5Net!=null || boundary3Net!=null){
			throw new IllegalStateException("16S/23S partial rescue needs a matching family/type, explicit "+
				"floor <= ordinary minLen, reused Quantum, no HBM/votes/legacy NN/other rescue: "+family);
		}
	}
	/** Only proven model clipping qualifies for the shorter span; touching an edge alone does not. */
	private int alignmentMinLength(AlignmentStats stats, boolean clipModel, int model){
		if(mitoMinLengths!=null && mitoMinLengths[model]>0){return mitoMinLengths[model];}
		if(modelThresholds!=null && modelThresholds.minimum(model)>0){
			return Math.max(minLen, modelThresholds.minimum(model));
		}
		if((prok16sPartialMinLen>0 || physicalEdgeMinLen>0) && clipModel && stats instanceof EndClippedAligner.Result){
			final EndClippedAligner.Result clipped=(EndClippedAligner.Result)stats;
			if(clipped.qStart>0 || clipped.qStop<clipped.qLen-1){
				return prok16sPartialMinLen>0 ? prok16sPartialMinLen : physicalEdgeMinLen;
			}
		}
		return minLen;
	}
	private int alignmentMaxLength(final int model){
		return modelThresholds==null ? maxLen : Math.min(maxLen,modelThresholds.maximum(model));
	}
	/** A padded window can contain a shorter gene. Only its insufficient capacity
	 * rejects before alignment; the upper bound applies to the observed gene span. */
	public boolean modelLengthFeasible(final int model, final int windowLength){
		assert(windowLength>0 && model>=0 && model<library.length) :
			"Length feasibility needs an actual model and positive candidate window";
		if(modelThresholds==null || !modelThresholds.hasLengths()){return true;}
		modelLengthChecks++;
		final boolean ok=modelLengthAllowed(model, windowLength);
		if(!ok){modelLengthSkips++;}return ok;
	}
	/** The same pre-alignment length gate without ordinary-caller accounting.
	 * An isolated verifier may inspect this on a bound worker without spending
	 * or changing that worker's measured length checks/skips or alignment work.
	 */
	public boolean modelLengthAllowed(final int model, final int windowLength){
		assert(library!=null && windowLength>0 && model>=0 && model<library.length)
			: shared.KillSwitch.assertDie("Pure length checks belong to this bound worker's model axis and positive window: model="
				+model+", windowLength="+windowLength);
		return modelThresholds==null || !modelThresholds.hasLengths()
			|| alignmentMinLength(null, false, model)<=Math.min(windowLength, alignmentMaxLength(model));
	}
	public boolean modelAlignedSpanAllowed(final int model, final int length){
		assert(model>=0 && model<library.length) : "Observed length must bind the aligned consensus model";
		return modelThresholds==null || !modelThresholds.hasLengths()
			|| length>=alignmentMinLength(null, false, model) && length<=alignmentMaxLength(model);
	}
	/** Ordinary Quantum primary gate, including the selected-profile floor.
	 * Scrabble retains modelAlignedSpanAllowed and its own operand/span rule.
	 * Neither method changes caller counters or chooses a winning model.
	 */
	public boolean quantumPrimarySpanAllowed(final int model, final int span){
		assert(library!=null && model>=0 && model<library.length)
			: shared.KillSwitch.assertDie("Pure Quantum span checks must use this bound worker's model ordinal: model="+model);
		return (!selectedDdl() || span>=minLen) && modelAlignedSpanAllowed(model, span);
	}
	/** Only the new physical-edge policy requires missing model sequence.
	 * Legacy partial/local routes retain their original clipping semantics.
	 */
	public boolean genuineModelClip(final AlignmentStats stats, final boolean clipModel){
		if(clipModel && physicalEdgeMinLen>0 && prok16sPartialMinLen==0 && stats!=null){
			final EndClippedAligner.Result clipped=(EndClippedAligner.Result)stats;
			return clipped.qStart>0 || clipped.qStop<clipped.qLen-1;
		}
		return true;
	}
	/** Pure reused-trace span gate; alignedLength is the already validated
	 * inclusive reference span. Identity/pass cutoffs remain separate checks.
	 * The caller and isolated verifier must use the same original edge flags
	 * when producing stats; detached window ends are not physical contig ends.
	 */
	public boolean modelTraceSpanAllowed(final int model, final AlignmentStats stats,
			final int alignedLength, final int windowLength, final boolean clipModel, final boolean joined){
		assert(library!=null && model>=0 && model<library.length && windowLength>0)
			: shared.KillSwitch.assertDie("Pure trace checks belong to this bound worker's model axis and positive window: model="
				+model+", windowLength="+windowLength);
		return genuineModelClip(stats, clipModel) && (joined ? joinedLengthAllowed(stats, windowLength) :
			stats!=null && alignedLength<=alignmentMaxLength(model) &&
			(!(clipModel || mitoMinLengths!=null || modelThresholds!=null && modelThresholds.hasLengths()) ||
			alignedLength>=alignmentMinLength(stats, clipModel, model)));
	}
	/** Physical-edge margin is independent of the member's own pass cutoff. */
	public boolean modelEdgeIdentityAllowed(final float identity, final boolean clipModel){
		return !(clipModel && physicalEdgeMinLen>0) || identity>=EDGE_IDENTITY_FLOOR;
	}
	private boolean acceptedLengthValid(Orf orf, int model){
		if(mitoMinLengths!=null || modelAlignedSpanAllowed(model, orf.stop-orf.start+1)){return true;}
		modelSpanRejects++;
		if(pendingInstrumentation!=null){pendingInstrumentation.remove(orf);}return false;
	}
	/** Window bounds include flanks. Only absence of any feasible gene span can
	 * reject before alignment; the observed reference span supplies the upper gate. */
	private boolean mitoLengthFeasible(final int model, final int windowLength){
		assert(windowLength>0):"Alignment windows must retain at least one reference base";
		return mitoMinLengths==null || mitoMinLengths[model]==0 ||
			modelThresholds==null || modelThresholds.minimum(model)==0
			|| mitoMinLengths[model]<=Math.min(windowLength,alignmentMaxLength(model));
	}
	private void initializeMitoMinimums(){
		if(mitoMinimumsInitialized){return;}
		if(!MitoSsuModelPolicy.extended(family, modelNames)){return;}
		if(outputType!=ProkObject.r16S || !reuseConsensusAlignment || trimAlignmentExtent || models!=null
			|| modelEndClipping || modelClipRescue || pacBioConsensusAlignment || voteWindows || voteEnds
			|| voteBeforePadding || hasJoinedRoute() || cmVerifier!=null || boundaryNetsByModel!=null
			|| boundary5Net!=null || boundary3Net!=null){
			throw new IllegalStateException("Extended mitochondrial16S models require reused Quantum, "+
				"raw model-specific endpoints and no HBM/voting/alternative verifier");
		}
		mitoMinLengths=new int[library.length];mitoMinimum=Integer.MAX_VALUE;
		for(int i=NcrnaFamilyRegistry.get("16S").models.length; i<library.length; i++){
			mitoMinLengths[i]=MitoSsuModelPolicy.minimumLength(library[i].length,
				modelThresholds==null ? idPass : modelThresholds.pass(i));
			if(modelThresholds!=null){mitoMinLengths[i]=Math.max(mitoMinLengths[i],modelThresholds.minimum(i));}
			mitoMinimum=Tools.min(mitoMinimum, mitoMinLengths[i]);
		}
		mitoMinimumsInitialized=true;
		mitoOriginalFirst=MitoSsuModelPolicy.coverage(family,modelNames);
		if(mitoOriginalFirst &&
			(indexK!=9 || indexTopN!=1 || adaptiveMinHits || indexMinHitsDefault!=1 ||
			indexScoreMargin!=-1)){
			throw new IllegalStateException("Original-first mitochondrial tiers preserve the existing "+
				"K9/top1/fixed1 original-model ranking; unsupported policy: "+family);
		}
		if(mitoOriginalFirst){try{mitoTierPolicy=MitoSsuTierPolicy.configured();mitoTierLog=MitoSsuTierLog.configured();}
			catch(RuntimeException | AssertionError e){
				shared.KillSwitch.assertDie("Mito tier initialization failed on caller worker: "+e);
				throw e;
			}}
	}

	private int[] findNearbyUnclaimed(int[] allHits, ArrayList<int[]> claimed, int seqLen){
		IntList result=new IntList();
		for(int pos : allHits){
			boolean inside=false, nearby=false;
			for(int[] c : claimed){
				if(pos>=c[0] && pos<=c[1]){inside=true; break;}
				if(pos>=c[0]-nearbyPad && pos<=c[1]+nearbyPad){nearby=true;}
			}
			if(!inside && nearby){result.add(pos);}
		}
		return result.toArray();
	}

	/** Binds an exhaustive analysis to the complete original library order before
	 * any window can reject without an accepted-model identity check. This reads
	 * immutable library metadata only; ordinary caller paths do not invoke it.
	 */
	public void validateOracleModels(final String[] names){
		if(library==null || library.length<1 || modelNames==null || modelNames.length!=library.length){
			throw new IllegalStateException("Exhaustive verification requires one name per actual library model");
		}
		if(names==null || names.length!=library.length){
			throw new IllegalArgumentException("Exhaustive verification must include all "+library.length+" original models");
		}
		for(int model=0; model<library.length; model++){
			if(names[model]==null || names[model].isEmpty() || !names[model].equals(modelNames[model])){
				throw new IllegalArgumentException("Exhaustive verification model order differs at original index "+model);
			}
		}
	}

	/** Verifies one RF00174 model on an already captured native window.
	 * Bypasses model ranking/index filters, retaining the ordinary seed, length,
	 * identity, boundary and physical-edge retry path. No path selection is run.
	 * Bases and inclusive coordinates are in the caller's strand orientation;
	 * the returned Orf retains that convention. All inputs are borrowed for this
	 * call. singleModel is caller-owned, thread-confined scratch of length one;
	 * its original library index is preserved through all verifier stages.
	 * This worker must have no capture/diagnostic observers: their query-count
	 * scratch belongs to ordinary ranking, which this operation bypasses.
	 */
	public Orf verifyOracleModel(final String name, final byte[] bases, final int strand,
			final int pass, final int wStart, final int wStop, final int windowSource,
			final int[] hitPositions, final long[] hitKeys, final int[] singleModel){
		if(!"cobalamin_rf00174".equals(family) || library==null || kmerSet==null || reuseConsensusAlignment || pacBioConsensusAlignment || ddlShortlist!=null
			|| hasJoinedRoute() || cmVerifier!=null || votingEnabled() || mappingOracleExhaustive
			|| !annotate || modelNames==null || modelNames.length!=library.length
			|| windowCaptureSink!=null || modelAttemptSink!=null || instrumentSink!=null
			|| diagSink!=null || workloadSink!=null || cdsStopConstraint!=null || alignmentCache!=null){
			throw new IllegalStateException("Single-model oracle requires the ordinary RF00174 verifier on a separate observer-free worker");
		}
		if(name==null || bases==null || (strand!=0 && strand!=1) || (pass!=1 && pass!=2)
			|| wStart<0 || wStop<wStart || wStop>=bases.length || hitPositions==null
			|| singleModel==null || singleModel.length!=1 || singleModel[0]<0 || singleModel[0]>=library.length){
			throw new IllegalArgumentException("Oracle needs original oriented contig bounds, native seed positions and one valid library model");
		}
		validate16sPartialRescue();
		Arrays.fill(lengthPositions, 0);
		final int model=singleModel[0];
		final Orf result=alignWindow(name, bases, strand, pass, wStart, wStop, windowSource, hitPositions, hitKeys, singleModel);
		assert(result==null || result.strand==strand && result.start>=0 && result.stop>=result.start && result.stop<bases.length
			&& family.equals(result.ncrnaFamily) && modelNames[model].equals(result.trnaModel))
			: "Every primary/rescue/edge branch must retain the requested original library model and contig: model="+model;
		return result;
	}

	/** Maximum outside-candidate context read by the supported RF00174 verifier.
	 * Endpoint nets, voting and external refiners need their own context contract;
	 * rejecting them prevents a future resource change silently shortening replay.
	 */
	public int savedWindowFlank(){
		if(!"cobalamin_rf00174".equals(family) || boundary5Net!=null || boundary3Net!=null
			|| boundaryNetsByModel!=null || boundaryRefiner!=null || rrnaEndpointFeatures!=null
			|| votingEnabled() || cmVerifier!=null || cdsStopConstraint!=null || hasJoinedRoute()
			|| reuseConsensusAlignment || pacBioConsensusAlignment || modelClipRescue || modelEndClipping){
			throw new IllegalStateException("Saved RF00174 context supports alignment refinement without endpoint nets, voting, external verification or alternate primary routes");
		}
		assert(trimExt>=0) : "trimToAlignmentExtent and physical-edge refinement require a nonnegative context extension";
		return trimAlignmentExtent ? trimExt : 0;
	}

	/** Runs the actual selected all-model window walk on real stored context.
	 * Window/original coordinates are caller-strand oriented; context[0] belongs
	 * to contextStart in that original contig. The returned proposal remains in
	 * CONTEXT coordinates, with scaflen=context.length; its owner adds the origin
	 * when writing original coordinates. No path selection or window scheduling.
	 * Context must include the complete candidate plus every possible refinement
	 * read. Outside-context bases are never synthesized or treated as contig ends.
	 */
	public NcrnaDdlOrf verifySavedWindow(final String name, final byte[] context,
			final int contextStart, final int contigLength, final int strand, final int pass,
			final int wStart, final int wStop, final int windowSource){
		return verifySavedWindow(name, context, contextStart, contigLength, strand, pass,
			wStart, wStop, windowSource, null);
	}

	/** Explicit verifier-null experiment: bypass discovery seeds, observe actual
	 * model attempts and optionally reuse exact primary kernels across settings.
	 * Refined proposals remain ordinary verifier results and are never cached.
	 */
	public NcrnaDdlOrf verifyShuffledWindow(final String name, final byte[] context,
			final int origin, final int contigLength, final int strand, final int pass,
			final int start, final int stop, final int source, final SavedContextSource flank,
			final NcrnaModelAttemptInstrumentSink observer, final NcrnaAlignmentCache cache){
		if(savedDiagnostic || modelAttemptSink!=null || alignmentCache!=null || observer==null || minKmerHits!=0){
			throw new IllegalStateException("Shuffled verification needs its own seed-bypassing observer-free worker");
		}
		savedDiagnostic=true;
		modelAttemptSink=observer;
		try{
			setAlignmentCache(cache);
			return verifySavedWindow(name, context, origin, contigLength, strand, pass, start, stop, source, flank);
		}finally{
			modelAttemptSink=null;
			alignmentCache=null;
			savedDiagnostic=false;
		}
	}

	/** A zero byte outside the candidate explicitly means missing stored context,
	 * never an N or a biological base. The worker-owned source is invoked only if
	 * real refinement would read one. It must fill from an exact original source,
	 * preserving every already-known byte; the verifier then checks the read range.
	 * This keeps one verifier walk and counts every actual alignment exactly once.
	 */
	public NcrnaDdlOrf verifySavedWindow(final String name, final byte[] context,
			final int contextStart, final int contigLength, final int strand, final int pass,
			final int wStart, final int wStop, final int windowSource, final SavedContextSource source){
		final int flank=savedWindowFlank();
		if(!unlimitedDdl() || !selectedDdl() || modelPatience!=Integer.MAX_VALUE
			|| mappingOracleExhaustive || (alignmentCache!=null && !savedDiagnostic) || modelThresholds!=null
			|| windowCaptureSink!=null || (modelAttemptSink!=null && !savedDiagnostic) || instrumentSink!=null
			|| diagSink!=null || workloadSink!=null || savedContextOrigin>=0){
			throw new IllegalStateException("Saved acceptance replay requires a separate observer-free selected unlimited worker with unchanged scalar model gates");
		}
		if(name==null || context==null || contextStart<0 || contigLength<1
			|| (long)contextStart+context.length>contigLength || (strand!=0 && strand!=1)
			|| (pass!=1 && pass!=2) || wStart<0 || wStop<wStart || wStop>=contigLength
			|| contextStart>Math.max(0, wStart-flank)
			|| (long)contextStart+context.length<Math.min((long)contigLength, (long)wStop+flank+1)){
			throw new IllegalArgumentException("Saved replay needs real bases for the entire original candidate and refinement flank: contextStart="
				+contextStart+", contextLength="+(context==null ? -1 : context.length)+", contigLength="+contigLength
				+", window="+wStart+".."+wStop+", flank="+flank);
		}
		for(int i=wStart-contextStart; i<=wStop-contextStart; i++){
			if(context[i]==0){throw new IllegalArgumentException("Every saved candidate base must exist before ranking or verification");}
		}
		savedContextOrigin=contextStart;
		savedContigLength=contigLength;
		savedContextBases=context;
		savedContextSource=source;
		try{
			final Orf accepted=alignWindow(name, context, strand, pass, wStart-contextStart,
				wStop-contextStart, windowSource, EMPTY_SAVED_HITS, null);
			assert(accepted==null || accepted instanceof NcrnaDdlOrf && accepted.start>=0
				&& accepted.stop<context.length && accepted.scaflen==context.length)
				: "Saved proposals retain context coordinates until their owner explicitly converts to the original frame";
			return (NcrnaDdlOrf)accepted;
		}finally{
			savedContextOrigin=-1;
			savedContigLength=0;
			savedContextBases=null;
			savedContextSource=null;
		}
	}

	/** Ensures the exact native read before a trim or clipped-interior alignment.
	 * Bounds are context coordinates, already including the full native extension.
	 */
	private void requireSavedRefinement(final byte[] bases, final int from, final int to){
		if(savedContextOrigin<0){return;}
		assert(bases==savedContextBases && from>=0 && to>=from && to<bases.length)
			: "Every saved refinement read must remain within its explicit bounded context owner";
		boolean missing=false;
		for(int i=from; i<=to; i++){if(bases[i]==0){missing=true;break;}}
		if(missing && savedContextSource!=null){
			savedContextSource.fill(bases, savedContextOrigin, from+savedContextOrigin, to+savedContextOrigin);
		}
		if(missing){
			for(int i=from; i<=to; i++){
				if(bases[i]==0){throw new IllegalStateException("A real refinement base is missing at original oriented position "+(savedContextOrigin+i));}
			}
		}
	}

	/** One input-file worker supplies only actual missing refinement bases. */
	public interface SavedContextSource{
		void fill(byte[] context, int contextStart, int requiredStart, int requiredStop);
	}

	private boolean originalLeftEdge(final int start){return start==0 && savedContextOrigin<=0;}
	private boolean originalRightEdge(final int stop, final int storedLength){
		return savedContextOrigin<0 ? stop==storedLength-1 : (long)savedContextOrigin+stop==savedContigLength-1;
	}
	private int savedContextOrigin=-1, savedContigLength=0;
	private boolean savedDiagnostic;
	private byte[] savedContextBases;
	private SavedContextSource savedContextSource;
	private static final int[] EMPTY_SAVED_HITS=new int[0];

	private Orf alignWindow(String name, byte[] bases, int strand, int pass, int wStart, int wStop, int windowSource,
			int[] hitPositions, long[] hitKeys){
		assert(candidateAlignments==null || !candidateAlignments.active())
			: shared.KillSwitch.assertDie("Each scheduled window must release its acceptance query before another window begins");
		try{
			return alignWindowObserved(name, bases, strand, pass, wStart, wStop, windowSource, hitPositions, hitKeys);
		}catch(RuntimeException | AssertionError failure){
			if(candidateAlignments!=null){shared.KillSwitch.assertDie("Acceptance continuation failed on its owning caller worker: "+failure);}
			throw failure;
		}finally{
			if(candidateAlignments!=null){candidateAlignments.clear();}
		}
	}

	/** The outer owner clears acceptance scratch even on the uninstrumented
	 * fast path; member accounting keeps its existing virtual completion hook. */
	private Orf alignWindowObserved(String name, byte[] bases, int strand, int pass, int wStart, int wStop, int windowSource,
			int[] hitPositions, long[] hitKeys){
		final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
		if(nativeRescue!=null){
			if(work==null){throw new IllegalStateException("Native rescue requires actual nested alignment-request accounting");}
			nativeRescue.begin();
		}
		if(work==null && windowCaptureSink==null && modelAttemptSink==null){return alignWindow(name, bases, strand, pass, wStart, wStop, windowSource, hitPositions, hitKeys, null);}
		final long logicalBefore=work==null ? 0 : work.logical, physicalBefore=work==null ? 0 : work.physical;
		final long modelBasesBefore=work==null ? 0 : work.modelBases;
		final long before=alignmentCount;
		if(modelAttemptSink!=null){modelAttemptSink.windowStarted(name, strand, pass, wStart, wStop);}
		final Orf accepted;
		try{
			final Orf normal=alignWindow(name, bases, strand, pass, wStart, wStop, windowSource, hitPositions, hitKeys, null);
			long rescueRequests=0;
			if(nativeRescue!=null && normal==null && nativeRescue.eligible()){
				final long rescueBefore=work.logical;
				accepted=alignRejectedNative(name, bases, strand, pass, wStart, wStop, windowSource, hitPositions, hitKeys);
				rescueRequests=work.logical-rescueBefore;
			}else{accepted=normal;}
			if(nativeRescue!=null){nativeRescue.finish(work.logical-logicalBefore, rescueRequests, normal==null && accepted!=null);}
		}
		finally{
			completedWindow();
			if(work!=null){work.window(logicalBefore, physicalBefore);}
		}
		if(modelAttemptSink!=null){
			modelAttemptSink.windowCompleted(accepted!=null,
				work==null ? 0 : work.logical-logicalBefore, work==null ? 0 : work.physical-physicalBefore,
				work==null ? 0 : work.modelBases-modelBasesBefore);
			modelAttemptSink.proposalCompleted(accepted);
		}
		if(windowCaptureSink!=null){
			try{windowCaptureSink.completed(name, strand, pass, wStart, wStop, accepted, alignmentCount-before);}
			catch(RuntimeException | AssertionError failure){
				shared.KillSwitch.assertDie("RF00174 completed-window observation failed on caller worker: "+failure);
				throw failure;
			}
		}
		return accepted;
	}

	/** One bounded native-order retry after every ordinary route has rejected.
	 * Candidate budget counts offered models; the enclosing work scope counts
	 * actual kernels, including the winner's unchanged member refinement.
	 * This retry is identity-pass-only. The bound clan constructor requires equal
	 * pass/borderline cutoffs and disabled HBM rescue; this is not a general HBM
	 * fallback implementation for other families. */
	private Orf alignRejectedNative(final String name, final byte[] bases, final int strand, final int pass,
			final int wStart, final int wStop, final int windowSource, final int[] hitPositions, final long[] hitKeys){
		assert(nativeRescue!=null && scorePatience!=null && !selectedDdl() && kmerIndex!=null)
			: "Rejected native verification is confined to the configured ordinary shared route";
		final byte[] seq=copyRegionUpper(bases, wStart, wStop+1);
		final long rankingStart=NcrnaCpuProfile.cpuNow();
		final int size;
		final int[] order;
		try{
			final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
			if(work!=null){work.rankingQuery(seq);}
			if(rescueDdl==null){
				order=nativeRescue.nativeOrder;
				size=kmerIndex.shortlistInto(seq, library.length, -1, order);
			}else{
				order=rescueDdl.build(seq, kmerIndex);
				size=rescueDdl.size();
			}
		}finally{if(rankingStart>=0){shortlistCpuNanos+=NcrnaCpuProfile.cpuNow()-rankingStart;}}
		final int count=nativeRescue.select(order, size);
		int bestModel=-1;
		int bestStart=-1;
		int bestStop=-1;
		float bestIdentity=0;
		float bestMatches=0;
		float bestColumns=0;
		long bestReported=0;
		final int[] pos=nativeRescue.positions;
		for(int offered=0; offered<count; offered++){
			final int model=nativeRescue.selected(offered);
			if(!modelLengthFeasible(model, seq.length)){continue;}
			Arrays.fill(pos, 0);
			final float identity=alignIdentity(model, seq, pos, true, NcrnaModelAttemptInstrumentSink.RESCUE);
			alignmentCount++;
			alignedBases+=seq.length;
			final int span=pos[1]-pos[0]+1;
			final boolean allowed=span>=minLen && modelAlignedSpanAllowed(model, span);
			final boolean passing=allowed && identity>=modelPass(model);
			if(!allowed){modelSpanRejects++;}
			if(modelAttemptSink!=null){
				modelAttemptSink.alignmentSpan(name, strand, pass, wStart, wStop, model, identity,
					wStart+pos[0], wStart+pos[1], NcrnaModelAttemptInstrumentSink.RESCUE, false, true);
				modelAttemptSink.rescueAttempt(name, strand, pass, wStart, wStop, wStart, wStop,
					offered+1, model, identity, span, 0, false, passing);
			}
			if(!passing){continue;}
			final float matches=NcrnaMatchedBaseWinner.numerator(pos[2], library[model].length, pos[3]);
			final float columns=NcrnaMatchedBaseWinner.columns(pos, library[model].length);
			final long reported=NcrnaMatchedBaseWinner.reportedColumns(pos);
			final boolean preferred=bestModel<0 || NcrnaMatchedBaseWinner.prefer(matchedWinnerRule,
				matches, identity, columns, library[model].length, bestMatches, bestIdentity,
				bestColumns, library[bestModel].length, matchedWinnerOffset);
			if(modelAttemptSink!=null){
				modelAttemptSink.winnerEvidence(NcrnaModelAttemptInstrumentSink.RESCUE, model, identity,
					matches, columns, library[model].length, reported, bestModel, bestIdentity,
					bestMatches, bestColumns, bestModel<0 ? 0 : library[bestModel].length, bestReported,
					2, bestModel<0 ? -1 : 2, matchedWinnerRule, matchedWinnerOffset, preferred);
			}
			if(preferred){
				bestModel=model;
				bestIdentity=identity;
				bestMatches=matches;
				bestColumns=columns;
				bestReported=reported;
				bestStart=wStart+pos[0];
				bestStop=wStart+pos[1];
			}
		}
		if(bestModel<0){return null;}
		final Orf orf=newCandidate(name, bestStart, bestStop, strand, bases);
		orf.ncrnaFamily=family;
		final int length=bestStop-bestStart+1;
		assignPathScore(orf, bestModel, length, bestIdentity);
		if(annotate){orf.trnaModel=modelNames[bestModel];}
		finishAcceptedBoundary(orf, bases, bestModel, wStart, wStop, windowSource,
			bestIdentity, length, bestIdentity, true, hitPositions, hitKeys);
		return acceptedLengthValid(orf, bestModel) ? acceptedProposal(orf, bases, bestModel, bestIdentity) : null;
	}

	/** A nonnull explicit model list belongs only to verifyOracleModel. */
	private Orf alignWindow(String name, byte[] bases, int strand, int pass, int wStart, int wStop, int windowSource,
			int[] hitPositions, long[] hitKeys, final int[] oracleModels){
		diagMeasured=0;
		assert(oracleModels==null || oracleModels.length==1)
			: "The oracle supplies one original-library model, never a second ranking pipeline";
		if(physicalEdgeMinLen==0 || prok16sPartialMinLen>0){
			return alignWindowPrimary(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,true,oracleModels);
		}
		if(physicalEdgeMinLen!=minLen || modelEndClipping){throw new IllegalStateException("New edge retry preserves the existing family length floor and forbids primary model clipping: "+family);}
		final boolean edge=originalLeftEdge(wStart) || originalRightEdge(wStop, bases.length);
		assert(!suppressRejectedWindow):"Physical-edge retry must not inherit a preceding window's diagnostic suppression";
		final Orf primary;
		suppressRejectedWindow=edge;
		try{primary=alignWindowPrimary(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,false,oracleModels);}
		finally{suppressRejectedWindow=false;}
		if(primary!=null || !edge){return primary;}
		final byte[] seq=copyRegionUpper(bases,wStart,wStop+1);
		final int gate=kmerHits(seq), khits=lastSeedOccurrences;
		final int[] shortlist=oracleModels==null ? shortlistByKmer(seq,indexTopN,
			NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE) : oracleModels;
		if(modelAttemptSink!=null){modelAttemptSink.shortlistedModels(shortlist, shortlistLength(shortlist));}
		if(seq.length<physicalEdgeMinLen || gate<minKmerHits
				|| (oracleModels==null && !mappingOracleExhaustive && strictIndexCutoff && kmerIndex!=null && kmerIndex.lastMaxShared()<indexMinHitsDefault)){
			diagMeasured=0;//The retry gate has no retained verifier measurement.
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_EDGE_GATES",khits,shortlistLength(shortlist),-1,0f,0f,0f,-1,-1,false);return null;
		}
		return alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,
			seq,shortlist,khits,true);
	}

	/** Legacy primary verification; only explicit edge policy suppresses local rescue. */
	private Orf alignWindowPrimary(String name, byte[] bases, int strand, int pass, int wStart, int wStop, int windowSource,
			int[] hitPositions, long[] hitKeys, boolean allowLocalRescue, final int[] oracleModels){
		final boolean explicitClipRescueId=modelClipRescueIdSet();
		if(explicitClipRescueId && (!modelClipRescue && physicalEdgeMinLen==0 || modelEndClipping)){
			throw new IllegalStateException("Clipped-rescue identity override requires local or physical-edge rescue and a finite cutoff in [0,1]: "+family);
		}
		// Length caps currently belong to the one-alignment rRNA path, where every
		// model has its own measured span before ranking or early acceptance.
		if(maxLen<Integer.MAX_VALUE && !reuseConsensusAlignment){
			throw new IllegalStateException("A finite ncRNA maxLen requires reuseConsensusAlignment: "+family);
		}
		if(pacBioConsensusAlignment && (!Euk18sRuntimeConfig.FAMILY.equals(family) || !reuseConsensusAlignment
				|| modelEndClipping || models!=null || voteEnds || rrnaEndpointFeatures!=null
				|| boundaryNetsByModel!=null || boundary5Net!=null || boundary3Net!=null || cmVerifier!=null)){
			throw new IllegalStateException("Experimental PacBio primary requires euk18S reused alignment, "+
				"no HBM/NN/CM, and alignment ends: "+family);
		}
		if((modelEndClipping || modelClipRescue) && (!reuseConsensusAlignment || models!=null || voteEnds
				|| rrnaEndpointFeatures!=null || boundaryNetsByModel!=null || boundary5Net!=null || boundary3Net!=null)){
			throw new IllegalStateException("Experimental model clipping requires reused alignment, "+
				"no HBM/endpoint nets, and alignment ends: "+family);
		}
		final int wLen=wStop-wStart+1;
		final boolean rescue16s=physical16sEdge(wStart, wStop, bases.length);
		if(wLen<schedulingMinimum(rescue16s ? prok16sPartialMinLen : minLen)){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_WLEN",-1,-1,-1,0f,0f,0f,-1,-1,false);
			return null;
		}
		byte[] seq=copyRegionUpper(bases, wStart, wStop+1);
		final int gateHits=kmerHits(seq), khits=lastSeedOccurrences;
		// Diagnostic khits/postSeedWindow retain occurrence units. In distinct mode a
		// REJECT_KHITS row may therefore show raw khits>=minKmerHits; controls report the mode.
		if(DEBUG){System.err.println("DEBUG alignWindow wLen="+wLen+" khits="+khits+" minKmerHits="+minKmerHits
			+" quantumThresh="+quantumThresh+" usingQuantum="+(wLen>quantumThresh));}
		if(gateHits<minKmerHits){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_KHITS",khits,-1,-1,0f,0f,0f,-1,-1,false);
			return null;
		}
		if(workloadSink!=null){workloadSink.postSeedWindow(name, strand, pass, wStart, wStop, khits);}
		if(windowCaptureSink!=null){
			try{
				windowCaptureSink.capture(name, strand, pass, wStart, wStop, windowSource, bases, seq);
			}catch(RuntimeException | AssertionError failure){
				shared.KillSwitch.assertDie("RF00174 candidate-window capture failed on caller worker: "+failure);
				throw failure;
			}
		}
		if(mitoOriginalFirst && !mappingOracleExhaustive){
			return alignMitoTiers(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,seq,khits,rescue16s);
		}
		int[] shortlist=oracleModels==null ? shortlistByKmer(seq, indexTopN,
			NcrnaModelAttemptInstrumentSink.PRIMARY) : oracleModels;
		final int shortlistSize=shortlistLength(shortlist);
		if(modelAttemptSink!=null){modelAttemptSink.shortlistedModels(shortlist, shortlistSize);}
		if(DEBUG){System.err.println("DEBUG shortlist.length="+shortlist.length+" shortlist="+Arrays.toString(shortlist));}
		if(oracleModels==null && !mappingOracleExhaustive && strictIndexCutoff && kmerIndex!=null && kmerIndex.lastMaxShared()<indexMinHitsDefault){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_INDEX",khits,shortlistSize,-1,0f,0f,0f,-1,-1,false);
			return null;
		}
		if(reuseConsensusAlignment){
			if(rescue16s){
				assert(!suppressRejectedWindow) : "16S edge rescue must not inherit diagnostic suppression from another window";
				Orf accepted=null;
				if(wLen>=schedulingMinimum(minLen)){
					suppressRejectedWindow=true;
					try{
						accepted=alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,
							hitPositions,hitKeys,seq,shortlist,khits,false);
					}
					finally{suppressRejectedWindow=false;}
				}
				if(accepted!=null){return accepted;}
				return alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,
					hitKeys,seq,shortlist,khits,true);
			}
			if(modelClipRescue && allowLocalRescue){
				assert(!modelEndClipping && !suppressRejectedWindow) :
					"Rescue must begin with unchanged Quantum and no leaked diagnostic suppression";
				final Orf accepted;
				// A scheduled window has one terminal diagnostic outcome, although
				// MODEL rows count every real alignment in both verifier phases.
				suppressRejectedWindow=true;
				try{
					accepted=alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,
						hitPositions,hitKeys,seq,shortlist,khits,false);
				}
				finally{suppressRejectedWindow=false;}
				if(accepted!=null){return accepted;}
				return alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,
					hitKeys,seq,shortlist,khits,true);
			}
			return alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,
				seq,shortlist,khits,modelEndClipping);
		}
		float bestId=0; int bestModel=-1;
		float bestMatches=0;
		float bestColumns=0;
		long bestReportedColumns=0;
		int bestStart=0, bestStop=wLen-1;
		boolean lengthRejected=false;
		final boolean quantumUsed=selectedDdl() || wLen>quantumThresh;
		if(candidateAlignments!=null){
			// Retain only this ordinary PRIMARY evidence. A later edge candidate
			// in the same scheduled window may use these witnesses, but clipped
			// measurements and edge reranking must never overwrite this context.
			candidateAlignments.begin(seq, wStart, quantumUsed, shortlist, shortlistSize,
				quantumUsed ? EMPTY_ACCEPTANCE_HINT : matchedPositions);
		}
		final boolean quantumFeatures=(boundaryFeatureVersion==NcrnaBoundaryScorer.FEATURES_V2
			|| boundaryFeatureVersion==NcrnaBoundaryScorer.FEATURES_V3);
		final float[] shortlistIdentity=(quantumFeatures ? new float[shortlistSize] : null);
		final NcrnaDdlShortlist secondWalk=pairedWalk==null ? null : ddlShortlist.replacementWalk();
		if(pairedWalk!=null){pairedWalk.begin(seq, quantumUsed ? NcrnaPairedWalk.QUANTUM : NcrnaPairedWalk.SCRABBLE);}
		try{
			for(int walk=0; walk<(secondWalk==null ? 1 : 2); walk++){
				final int walkSize=walk==0 ? shortlistSize : secondWalk.size();
				if(secondWalk!=null){activeDdl=walk==0 ? ddlShortlist : secondWalk;}
				resetPatience();
				if(quantumUsed){
					int[] pos=new int[matchedBaseWinner ? 7 : 4];
					for(int j=0; j<walkSize; j++){
						if(stopBeforeScoreModel(j+1, NcrnaModelAttemptInstrumentSink.PRIMARY)){break;}
						int m=walk==0 ? shortlist[j] : secondWalk.modelAt(j);
						if(!modelLengthFeasible(m, seq.length)){
							lengthRejected=true;
							if(candidateAlignments!=null){candidateAlignments.recordLengthRejected(m);}
							continue;
						}
						float id=alignIdentity(m, seq, pos, true);
						diagnoseModel(name,bases.length,strand,pass,wStart,wStop,m,id);
						alignedBases+=seq.length;
						if(shortlistIdentity!=null){shortlistIdentity[j]=id;}
						alignmentCount++;
						final int span=pos[1]-pos[0]+1;
						if(modelAttemptSink!=null){modelAttemptSink.alignmentSpan(name, strand, pass, wStart, wStop,
							m, id, wStart+pos[0], wStart+pos[1], NcrnaModelAttemptInstrumentSink.PRIMARY, false, true);}
						// A high-identity fragment below the emitted-gene floor must not
						// hide a later valid model in the selected-format comparison.
						//TODO: Probable legacy bug - unselected primary ranking still applies
						//minLen only after choosing its winner, so such a fragment can reject
						//a window that contains a lower-identity, length-eligible model.
						final boolean spanAllowed=quantumPrimarySpanAllowed(m, span);
						if(candidateAlignments!=null){rememberAcceptanceAlignment(m, seq, id, pos[0], pos[1], spanAllowed, pos);}
						if(modelAttemptSink!=null){
							final int alignedLength=quantumTraceAlignedLength(modelAttemptSink,pos,wLen);
							modelAttemptSink.modelAttempt(name, strand, pass, wStart, wStop,
								j+1, m, modelSharedCount(m), id, alignedLength, id>=modelPass(m) && spanAllowed);
						}
						if(!spanAllowed){modelSpanRejects++;lengthRejected=true;continue;}
						measuredDiagnostic(NcrnaStageDiagSink.PRIMARY_ID, id);
						if(DEBUG){System.err.println("DEBUG   quantum model="+m+" modelLen="+library[m].length+" id="+id+" pos="+Arrays.toString(pos));}
						final float matches=matchedBaseWinner ? NcrnaMatchedBaseWinner.numerator(pos[2], library[m].length, pos[3]) : 0;
						final float columns=matchedBaseWinner ? NcrnaMatchedBaseWinner.columns(pos, library[m].length) : 0;
						final long reportedColumns=matchedBaseWinner ? NcrnaMatchedBaseWinner.reportedColumns(pos) : 0;
						if(betterPrimary(id, m, bestId, bestModel, matches, bestMatches, columns, bestColumns, reportedColumns, bestReportedColumns)){
							bestId=id;
							bestModel=m;
							bestMatches=matches;
							bestColumns=columns;
							bestReportedColumns=reportedColumns;
							bestStart=pos[0];
							bestStop=pos[1];
						}
						if(stopAfterModel(id, id>=modelPass(m), rankedModelFallback, m, NcrnaModelAttemptInstrumentSink.PRIMARY)){
							observePatienceStop(j+1, NcrnaModelAttemptInstrumentSink.PRIMARY);
							break;
						}
					}
				}else{
					for(int j=0; j<walkSize; j++){
						if(stopBeforeScoreModel(j+1, NcrnaModelAttemptInstrumentSink.PRIMARY)){break;}
						int m=walk==0 ? shortlist[j] : secondWalk.modelAt(j);
						if(!modelLengthFeasible(m, seq.length)){
							lengthRejected=true;
							if(candidateAlignments!=null){candidateAlignments.recordLengthRejected(m);}
							continue;
						}
						// Preserve Scrabble's legacy shorter-query direction while observing
						// genomic reference endpoints only when the model is shorter.
						final boolean observe=modelThresholds!=null && modelThresholds.hasLengths() && seq.length>library[m].length;
						final int[] pos=observe ? lengthPositions : null;
						float id=alignIdentity(m, seq, pos, false);
						diagnoseModel(name,bases.length,strand,pass,wStart,wStop,m,id);
						alignedBases+=seq.length;
						if(shortlistIdentity!=null){shortlistIdentity[j]=id;}
						alignmentCount++;
						final boolean spanAllowed=modelAlignedSpanAllowed(m, observe ? pos[1]-pos[0]+1 : seq.length);
						if(candidateAlignments!=null){
							rememberAcceptanceAlignment(m, seq, id, observe ? pos[0] : 0,
								observe ? pos[1] : seq.length-1, spanAllowed, matchedPositions);
						}
						if(modelAttemptSink!=null){modelAttemptSink.modelAttempt(name, strand, pass, wStart, wStop,
							j+1, m, modelSharedCount(m), id, -1, id>=modelPass(m) && spanAllowed);}
						if(!spanAllowed){modelSpanRejects++;lengthRejected=true;continue;}
						measuredDiagnostic(NcrnaStageDiagSink.PRIMARY_ID, id);
						if(DEBUG){System.err.println("DEBUG   scrabble model="+m+" modelLen="+library[m].length+" id="+id);}
						final float matches=matchedBaseWinner ? NcrnaMatchedBaseWinner.numerator(matchedPositions[2], matchedQueryLength, matchedPositions[3]) : 0;
						final float columns=matchedBaseWinner ? NcrnaMatchedBaseWinner.columns(matchedPositions, matchedQueryLength) : 0;
						final long reportedColumns=matchedBaseWinner ? NcrnaMatchedBaseWinner.reportedColumns(matchedPositions) : 0;
						if(betterPrimary(id, m, bestId, bestModel, matches, bestMatches, columns, bestColumns, reportedColumns, bestReportedColumns)){
							bestId=id;
							bestModel=m;
							bestMatches=matches;
							bestColumns=columns;
							bestReportedColumns=reportedColumns;
							if(observe){
								bestStart=pos[0];
								bestStop=pos[1];
							}else{
								bestStart=0;
								bestStop=wLen-1;
							}
						}
						if(stopAfterModel(id, id>=modelPass(m), rankedModelFallback, m, NcrnaModelAttemptInstrumentSink.PRIMARY)){
							observePatienceStop(j+1, NcrnaModelAttemptInstrumentSink.PRIMARY);
							break;
						}
					}
				}
				finishScoreWalk(NcrnaModelAttemptInstrumentSink.PRIMARY, walkSize);
			}
		}finally{
			activeDdl=null;
			if(pairedWalk!=null){pairedWalk.end();}
		}
		if(DEBUG){System.err.println("DEBUG best: bestId="+bestId+" bestModel="+bestModel+
			" idBorderline="+idBorderline+" idPass="+idPass);}
		if(bestModel<0 || bestId<acceptanceFloor(bestModel)){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,lengthRejected && bestModel<0 ? "REJECT_MODEL_LENGTH" : "REJECT_ID",khits,shortlistSize,bestModel,bestId,0f,0f,-1,-1,false);
			return null;
		}
		final int orfStart=wStart+bestStart;
		final int orfStop=wStart+bestStop;
		//Forward-ported from Noire's tree (2026-08-28, C3 merge): inclusive-length check (+1)
		//alongside the scoreA/scoreB formula below -- the OLD `orfStop-orfStart<minLen` undercounted
		//an inclusive [orfStart,orfStop] span by one base, the same off-by-one class flagged (but
		//deliberately NOT fixed) in subtractClaimed's TODO comment; this one Noire did fix, as part
		//of the same scoreA/scoreB commit that introduced orfLen.
		if(orfStop-orfStart+1<minLen){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_LEN",khits,shortlistSize,bestModel,bestId,0f,0f,orfStart,orfStop,false);
			return null;
		}
		Orf orf=newCandidate(name, orfStart, orfStop, strand, bases);
		orf.ncrnaFamily=family;//set once, covers the IDPASS/RESCUE/HBM accept branches below -- all reuse this same Orf instance
		final int orfLen=orfStop-orfStart+1;
		//Forward-ported from Noire's tree (2026-08-28, C3 merge): scoreA/scoreB per-family score
		//formula replaces the flat bestId*100 -- Noire's #1 recall lever (+11.5pp rnasep).
		//NcrnaScavenger-only; TrnaCaller's tRNA orfScore (bestId*100) is untouched.
		assignPathScore(orf, bestModel, orfLen, bestId);

		if(cmVerifier!=null){
			boolean trimmed=false;
			if(annotate && modelNames!=null && bestModel<modelNames.length || tracedBoundary()){
				if(annotate){orf.trnaModel=modelNames[bestModel];}
				trimmed=finishAcceptedBoundary(orf, bases, bestModel, wStart, wStop, windowSource, bestId, orfLen,
					bestId, quantumUsed, hitPositions, hitKeys);
			}else{applyVotedEnds(orf, hitPositions, hitKeys, wStart, wStop, bases.length);}
			final boolean accepted=acceptedLengthValid(orf, bestModel) &&
				cmVerifier.verify(orf, bases, wStart, wStop, "ncrna_seed");
			if(!accepted && pendingInstrumentation!=null){pendingInstrumentation.remove(orf);}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,accepted ? "ACCEPT_CM" : "REJECT_CM",
				khits,shortlistSize,bestModel,bestId,0f,0f,orf.start,orf.stop,trimmed);
			return accepted ? acceptedProposal(orf, bases, bestModel, bestId) : null;
		}
		if(bestId>=modelPass(bestModel) || candidateAcceptance!=null && candidateAcceptance.floor()>0
			&& bestId>=acceptanceFloor(bestModel)){
			boolean trimmed=false;
			if(annotate && modelNames!=null && bestModel<modelNames.length || tracedBoundary()){
				if(annotate){orf.trnaModel=modelNames[bestModel];}
				trimmed=finishAcceptedBoundary(orf, bases, bestModel, wStart, wStop, windowSource, bestId, orfLen,
					bestId, quantumUsed, hitPositions, hitKeys);
			}else{applyVotedEnds(orf, hitPositions, hitKeys, wStart, wStop, bases.length);}
			final boolean accepted=acceptedLengthValid(orf, bestModel);
			if(candidateAcceptance!=null){
				final Orf result=accepted ? acceptedProposal(orf, bases, bestModel, bestId) : null;
				diagnoseWindow(name,bases,strand,pass,wStart,wStop,result!=null ? "ACCEPT_COVARIANCE_CANDIDATE"
					: accepted ? "REJECT_COVARIANCE_ACCEPTANCE" : "REJECT_MODEL_LENGTH",khits,shortlistSize,
					bestModel,bestId,0f,0f,orf.start,orf.stop,trimmed);
				return result;
			}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,accepted ? "ACCEPT_IDPASS" : "REJECT_MODEL_LENGTH",khits,shortlistSize,bestModel,bestId,0f,0f,orf.start,orf.stop,trimmed);
			return accepted ? acceptedProposal(orf, bases, bestModel, bestId) : null;
		}else{
			// Calibrated tmRNA margins apply only after the unchanged primary
			// identity gate failed. Zero margins preserve the original rescue policy.
			final boolean marginTarget="tmrna".equals(family);
			final float rescueMargin=marginTarget ? tmrnaRescueIdMargin : 0f;
			final float rescueHbmPass=hbmPass+(marginTarget ? tmrnaRescueHbmMargin : 0f);
			byte[] orfSeq=copyRegionUpper(bases, orfStart, orfStop+1);
			if(DEBUG){System.err.println("DEBUG rescue orfStart="+orfStart+" orfStop="+orfStop
				+" orfSeq.length="+orfSeq.length+" (from Quantum pos bestStart="+bestStart+" bestStop="+bestStop+")");}
			float bestReId=0; int bestReModel=-1, bestReRank=-1;
			float bestHbm=-999, bestHbmIdentity=-1f; int bestHbmModel=-1, bestHbmRank=-1;
			final boolean selected=selectedDdl();
			if(selected && selectedRescueStats==null){selectedRescueStats=new AlignmentStats(true);}
			for(int j=0; j<shortlistSize; j++){
				final int m=shortlist[j];
				final float rescueIdPass=modelPass(m)+rescueMargin;
				if(!modelLengthFeasible(m, orfSeq.length)){continue;}
				final boolean observe=modelThresholds!=null && modelThresholds.hasLengths() && orfSeq.length>library[m].length;
				final int[] pos=observe ? lengthPositions : null;
				final float id;
				if(selected){
					selectedRescueStats.clear();
					final long start=NcrnaCpuProfile.cpuNow();
					id=NcrnaAlignmentWork.quantumTrace(library[m], orfSeq, selectedRescueStats, library[m].length, 1);
					alignmentTimed(start);
				}else{id=alignIdentity(m, orfSeq, pos, false, NcrnaModelAttemptInstrumentSink.RESCUE);}
				if(diagSink!=null && !Float.isFinite(id)){throw new IllegalStateException("A measured rescue identity must be finite");}
				alignedBases+=orfSeq.length;
				alignmentCount++;
				final int span=selected ? quantumAlignedLength(selectedRescueStats, orfSeq.length)
					: observe ? pos[1]-pos[0]+1 : orfSeq.length;
				if(selected && modelAttemptSink!=null){modelAttemptSink.alignmentSpan(name, strand, pass, wStart, wStop,
					m, id, orfStart+selectedRescueStats.rStart, orfStart+selectedRescueStats.rStop,
					NcrnaModelAttemptInstrumentSink.RESCUE, false, true);}
				// Rescue retains the original candidate interval; a shorter local
				// model hit must not certify an overlong interval that will be emitted.
				if(selected && span<minLen || !modelAlignedSpanAllowed(m, orfSeq.length) || !modelAlignedSpanAllowed(m, span)){
					modelSpanRejects++;
					if(selected && modelAttemptSink!=null){modelAttemptSink.rescueAttempt(name, strand, pass, wStart, wStop,
						orfStart, orfStop, j+1, m, id, span, 0f, false, false);}
					continue;
				}
				if(DEBUG){System.err.println("DEBUG   rescue-"+(selected ? "quantum" : "scrabble")+" model="+m+" modelLen="+library[m].length+" id="+id);}
				measuredDiagnostic(NcrnaStageDiagSink.RESCUE_ID, id);
				if(betterRescue(id, m, bestReId, bestReModel, rescueMargin)){bestReId=id; bestReModel=m; bestReRank=j;}
				if(!mappingOracleExhaustive && !unlimitedDdl() && id>=rescueIdPass){
					if(selected && modelAttemptSink!=null){modelAttemptSink.rescueAttempt(name, strand, pass, wStart, wStop,
						orfStart, orfStop, j+1, m, id, span, 0f, false, true);}
					break;
				}
				float observedHbm=0f;
				boolean hbmMeasured=false;
				if(models!=null && m<models.length && id>=modelBorderline(m) && rescueHbmPass<=1f){
					final long hbmStart=NcrnaCpuProfile.cpuNow();
					final float hbm=selected ? TrnaConsensusBuilder.scoreAlignedAgainstModel(orfSeq, selectedRescueStats, models[m])
						: TrnaConsensusBuilder.scoreAgainstModel(orfSeq, models[m]);
					if(!Float.isFinite(hbm)){throw new IllegalStateException("A computed rescue HBM score must be finite: "+family+" model="+m);}
					// The shared scorer's documented failure is absence, as in measuredDiagnostic.
					hbmMeasured=hbm!=-999;
					observedHbm=hbmMeasured ? hbm : 0f;
					validateDiagnostic(hbm);
					if(hbmStart>=0){hbmCpuNanos+=NcrnaCpuProfile.cpuNow()-hbmStart;}
					hbmScoreCalls++; hbmBasesScored+=orfSeq.length;
					if(DEBUG){System.err.println("DEBUG   rescue-hbm model="+m+" hbm="+hbm);}
					final boolean better=unlimitedDdl() ? hbm>=rescueHbmPass
						&& (bestHbm<rescueHbmPass || id>bestHbmIdentity) : hbm>bestHbm;
					if(better){
						bestHbm=hbm;
						bestHbmModel=m;
						bestHbmIdentity=id;
						bestHbmRank=j;
						measuredDiagnostic(NcrnaStageDiagSink.HBM, hbm);
					}
				}
				if(selected && modelAttemptSink!=null){modelAttemptSink.rescueAttempt(name, strand, pass, wStart, wStop,
					orfStart, orfStop, j+1, m, id, span, observedHbm, hbmMeasured,
					id>=rescueIdPass || hbmMeasured && observedHbm>=rescueHbmPass);}
			}
			if(DEBUG){System.err.println("DEBUG rescue result: bestReId="+bestReId+" bestReModel="+bestReModel
				+" bestHbm="+bestHbm+" bestHbmModel="+bestHbmModel+" rescueHbmPass="+rescueHbmPass);}
			if(bestReModel>=0 && bestReId>=modelPass(bestReModel)+rescueMargin){
				// Preserve the original primary span/identity score basis; only the
				// accepted model's family coefficients may differ in a shared walk.
				assignPathScore(orf, bestReModel, orfLen, bestId);
				boolean trimmed=false;
				if(annotate && modelNames!=null && bestReModel<modelNames.length || tracedBoundary()){
					if(annotate){orf.trnaModel=modelNames[bestReModel];}
					trimmed=finishAcceptedBoundary(orf, bases, bestReModel, wStart, wStop, windowSource, bestReId, orfLen,
						(shortlistIdentity==null ? bestReId : shortlistIdentity[bestReRank]), quantumUsed, hitPositions, hitKeys);
				}else{applyVotedEnds(orf, hitPositions, hitKeys, wStart, wStop, bases.length);}
				final boolean accepted=acceptedLengthValid(orf, bestReModel);
				diagnoseWindow(name,bases,strand,pass,wStart,wStop,accepted ? "ACCEPT_RESCUE" : "REJECT_MODEL_LENGTH",khits,shortlistSize,bestReModel,bestId,bestReId,bestHbm,orf.start,orf.stop,trimmed);
				return accepted ? acceptedProposal(orf, bases, bestReModel, bestReId) : null;
			}else if(bestHbm>=rescueHbmPass && bestHbmModel>=0){
				assignPathScore(orf, bestHbmModel, orfLen, bestId);
				boolean trimmed=false;
				if(annotate && modelNames!=null && bestHbmModel<modelNames.length || tracedBoundary()){
					if(annotate){orf.trnaModel=modelNames[bestHbmModel];}
					trimmed=finishAcceptedBoundary(orf, bases, bestHbmModel, wStart, wStop, windowSource, bestHbmIdentity, orfLen,
						(shortlistIdentity==null ? bestHbmIdentity : shortlistIdentity[bestHbmRank]), quantumUsed, hitPositions, hitKeys);
				}else{applyVotedEnds(orf, hitPositions, hitKeys, wStart, wStop, bases.length);}
				final boolean accepted=acceptedLengthValid(orf, bestHbmModel);
				diagnoseWindow(name,bases,strand,pass,wStart,wStop,accepted ? "ACCEPT_HBM" : "REJECT_MODEL_LENGTH",khits,shortlistSize,bestHbmModel,bestId,bestReId,bestHbm,orf.start,orf.stop,trimmed);
				return accepted ? acceptedProposal(orf, bases, bestHbmModel, bestHbmIdentity) : null;
			}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_RESCUE",khits,shortlistSize,bestReModel,bestId,bestReId,bestHbm,orfStart,orfStop,false);
		}
		return null;
	}

	/** Assigns through the virtual formula before publishing its exact inputs.
	 * Rescue may replace the model owner while retaining primary length/identity.
	 */
	protected final void assignPathScore(final Orf orf, final int model, final int length, final float identity){
		assert(orf!=null) : "The score-basis observer binds the actual candidate that receives the native score";
		orf.orfScore=pathScore(model, length, identity);
		if(pathScoreObserver!=null){pathScoreObserver.assigned(orf, model, length, identity);}
	}

	/** Optional, synchronous diagnostic hook, installed only between contigs.
	 * The candidate is an identity key, not permission to mutate or reenter calling.
	 * Later assignments to that same object supersede the preceding basis.
	 * Observers retain no DNA windows; ordinary callers have no observer or record.
	 */
	public interface PathScoreObserver{
		void assigned(Orf candidate, int model, int length, float identity);
	}
	public final void setPathScoreObserver(final PathScoreObserver observer){pathScoreObserver=observer;}
	private PathScoreObserver pathScoreObserver;
	/** Diagnostic accessors bind the actual coefficient owner without rescoring. */
	protected String pathScoreFamily(final int model){return family;}
	protected String pathScoreModel(final int model){return modelNames==null ? null : modelNames[model];}
	protected float pathScoreA(final int model){return scoreA;}
	protected float pathScoreB(final int model){return scoreB;}

	/** Pre-refinement aligned span/identity, with the historical float operation order.
	 * Shared walks override only the owning model's coefficients, never ranking. */
	protected float pathScore(final int model, final int length, final float identity){
		assert(model>=0 && model<library.length && length>0 && Float.isFinite(identity))
			: "Path scores require the scored model and its actual aligned span/identity";
		return scoreA+scoreB*length*identity*identity;
	}

	private float modelPass(final int model){return modelThresholds==null ? idPass : modelThresholds.pass(model);}
	/** Fallback consumers use the effective profile, including an explicit later
	 * model-threshold override, rather than a constructor-time copy. */
	protected final float candidateNativePass(final int model){return modelPass(model);}
	private float acceptanceFloor(final int model){
		return candidateAcceptance==null || candidateAcceptance.floor()==0 ? modelBorderline(model) : candidateAcceptance.floor();
	}
	private float modelBorderline(final int model){
		return modelThresholds==null ? idBorderline : modelThresholds.borderline(model);
	}
	/** With unequal cutoffs, an ineligible high identity cannot conceal a passing
	 * model or a model eligible for rescue. Equal cutoffs retain the old ordering. */
	private boolean betterPrimary(final float id, final int model, final float bestId, final int bestModel,
			final float matches, final float bestMatches, final float columns, final float bestColumns,
			final long reportedColumns, final long bestReportedColumns){
		assert(model>=0 && model<library.length) : "Primary selection must use the aligned model's bound cutoff";
		final boolean replace;
		int tier=-1, bestTier=-1;
		if(modelThresholds==null){replace=id>bestId;}
		else if(bestModel<0){replace=id>0;}
		else{
			tier=identityTier(id, model);
			bestTier=identityTier(bestId, bestModel);
			replace=tier>bestTier || tier==bestTier && (matchedBaseWinner && tier==2
				? NcrnaMatchedBaseWinner.prefer(matchedWinnerRule, matches, id, columns, library[model].length,
					bestMatches, bestId, bestColumns, library[bestModel].length, matchedWinnerOffset) : id>bestId);
		}
		if(modelAttemptSink!=null){
			if(modelThresholds!=null && tier<0){tier=identityTier(id, model);}
			modelAttemptSink.primaryCompared(model, id, bestModel, bestId, tier, bestTier, replace);
			if(matchedBaseWinner){modelAttemptSink.winnerEvidence(NcrnaModelAttemptInstrumentSink.PRIMARY,
				model, id, matches, columns, library[model].length, reportedColumns,
				bestModel, bestId, bestMatches, bestColumns, bestModel<0 ? 0 : library[bestModel].length,
				bestReportedColumns, tier, bestTier, matchedWinnerRule, matchedWinnerOffset, replace);}
		}
		return replace;
	}
	private int identityTier(final float id, final int model){
		assert(model>=0 && model<library.length) : "Identity eligibility must bind the corresponding consensus";
		return cmVerifier==null && id>=modelPass(model) ? 2 : id>=modelBorderline(model) ? 1 : 0;
	}
	/** Rescue remains first-passing unless exhaustive observation was requested. */
	private boolean betterRescue(final float id, final int model, final float bestId, final int bestModel,
			final float margin){
		assert(model>=0 && model<library.length && margin>=0) :
			"Rescue thresholds inherit the aligned model and a nonnegative family margin";
		if(modelThresholds==null){return id>bestId;}
		if(bestModel<0){return id>0;}
		final boolean pass=id>=modelPass(model)+margin, bestPass=bestId>=modelPass(bestModel)+margin;
		return pass!=bestPass ? pass : id>bestId;
	}

	/** Preserve the original top1 candidate, including its physical-edge retry,
	 * before any added model. One counting pass gives per-model counts independent
	 * of other postings; fixed1 and count-desc/id-asc ordering make restriction to
	 * the original prefix identical to its standalone TrnaKmerIndex shortlist.
	 * Each mito model gets full verification before proceeding to the next rank. */
	private Orf alignMitoTiers(String name,byte[] bases,int strand,int pass,int start,int stop,int source,
			int[] hits,long[] keys,byte[] seq,int khits,boolean edge){
		assert(mitoOriginalFirst && reuseConsensusAlignment && !mappingOracleExhaustive):
			"Original-first policy is only for the explicit coverage library; exhaustive diagnostics remain exhaustive";
		final int originalCount=NcrnaFamilyRegistry.get("16S").models.length;
		final long rankStart=NcrnaCpuProfile.cpuNow();
		final int[] ranked=kmerIndex.shortlist(seq,library.length);
		if(rankStart>=0){shortlistCpuNanos+=NcrnaCpuProfile.cpuNow()-rankStart;}
		final int[] one=new int[1];
		int top=0,second=0,third=0,rankedMito=0;
		for(int model:ranked){if(model>=originalCount){final int count=kmerIndex.lastSharedCount(model);
			if(rankedMito==0){top=count;}else if(rankedMito==1){second=count;}else if(rankedMito==2){third=count;}rankedMito++;}}
		final int queryUnique=kmerIndex.lastUniqueQueryKmers();
		final long alignmentsBefore=mitoAlignmentCount,skipsBefore=mitoLengthSkips;
		int attempts=0,acceptedModel=-1,acceptedRank=-1,acceptedShared=0;
		long firstTwoCalls=0;
		boolean entered=false;String outcome="REJECT_VERIFY";
		final boolean previous=suppressRejectedWindow;
		assert(modelAttemptRankOffset==0):"A previous tier must not leak diagnostic rank into the next window";
		suppressRejectedWindow=true;
		try{
			for(int model : ranked){
				if(model<originalCount){
					one[0]=model;
					Orf accepted=seq.length>=minLen ?
						alignWindowOnce(name,bases,strand,pass,start,stop,source,hits,keys,seq,one,khits,false) : null;
					if(accepted==null && edge && seq.length>=prok16sPartialMinLen){
						accepted=alignWindowOnce(name,bases,strand,pass,start,stop,source,hits,keys,seq,one,
							khits,true);
					}
					if(accepted!=null){return accepted;}
					break;//The original tier remains top1, not a newly widened original shortlist.
				}
			}
			entered=true;
			final boolean entryAllowed=top>=mitoTierPolicy.entryFloor(queryUnique);
			if(!entryAllowed){outcome="REJECT_ENTRY";}
			int mitoRank=0;
			for(int model:ranked){if(model>=originalCount){
				if(!entryAllowed){break;}
				modelAttemptRankOffset=mitoRank++;//Rank is local to the independently ordered mito tier.
				if(attempts>=mitoTierPolicy.maxModels){outcome="REJECT_CAP";break;}
				final int required=attempts==0 ? mitoTierPolicy.entryFloor(queryUnique) :
					mitoTierPolicy.subsequentFloor(top,queryUnique);
				if(kmerIndex.lastSharedCount(model)<required){
					outcome=attempts==0 ? "REJECT_ENTRY" : "REJECT_RELATIVE";break;
				}
				// An impossible model spends no alignment and no model-attempt budget.
				if(!mitoLengthFeasible(model,seq.length)){mitoLengthSkips+=edge ? 2 : 1;continue;}
				attempts++;
				one[0]=model;
				Orf accepted=alignWindowOnce(name,bases,strand,pass,start,stop,source,hits,keys,seq,one,
					khits,false);
				if(accepted==null && edge){
					accepted=alignWindowOnce(name,bases,strand,pass,start,stop,source,hits,keys,seq,
						one,khits,true);
				}
				if(attempts<=2){firstTwoCalls=mitoAlignmentCount-alignmentsBefore;}
				if(accepted!=null){
					acceptedModel=model;
					acceptedRank=mitoRank;
					acceptedShared=kmerIndex.lastSharedCount(model);
					outcome="ACCEPT";
					return accepted;
				}
			}}
		}finally{
			suppressRejectedWindow=previous;modelAttemptRankOffset=0;
			if(entered && mitoTierLog!=null){try{mitoTierLog.record(name,strand,pass,start,stop,queryUnique,top,second,third,
				attempts,mitoAlignmentCount-alignmentsBefore,mitoLengthSkips-skipsBefore,acceptedModel,acceptedRank,
				acceptedModel<0 ? 0 : attempts,acceptedShared,outcome,firstTwoCalls);}
					catch(RuntimeException | AssertionError e){
						shared.KillSwitch.assertDie("Mito tier observation failed: "+e);
						throw e;
					}}
		}
		// The aggregate tier rejection retains no terminal best-model measurements;
		// actual alignments were already reported as their separate MODEL events.
		diagMeasured=0;
		diagnoseWindow(name,bases,strand,pass,start,stop,"REJECT_MITO_TIERS",khits,ranked.length,-1,0f,0f,0f,-1,-1,false);
		return null;
	}

	/** Reused-alignment path: retain each model's verifier trace for detection,
	 * coordinates, endpoint features and optional HBM rescue. Physical partials
	 * may additionally use the family's normal interior-end refinement. */
	private Orf alignWindowOnce(String name, byte[] bases, int strand, int pass, int wStart, int wStop,
			int windowSource, int[] hitPositions, long[] hitKeys, byte[] seq, int[] shortlist, int khits, boolean clipModel){
		return alignWindowOnce(name,bases,strand,pass,wStart,wStop,windowSource,hitPositions,hitKeys,
			seq,shortlist,khits,clipModel,false);
	}
	private Orf alignWindowOnce(String name, byte[] bases, int strand, int pass, int wStart, int wStop,
			int windowSource, int[] hitPositions, long[] hitKeys, byte[] seq, int[] shortlist, int khits, boolean clipModel,boolean joined){
		diagMeasured=0;
		final boolean explicitClipRescueId=modelClipRescueIdSet();
		if(trimAlignmentExtent && !(clipModel && physicalEdgeMinLen>0 && prok16sPartialMinLen==0)){
			throw new IllegalStateException("Alignment-reuse path cannot perform a second endpoint alignment: "+family);
		}
		final boolean[] aligned=new boolean[library.length];
		final int shortlistSize=shortlistLength(shortlist);
		float bestId=0, bestHbm=-999, bestHbmIdentity=-1f;
		float bestPassId=0;
		float bestPassMatches=0;
		float bestPassColumns=0;
		int bestPassModel=-1;
		float bestEdgeRejectedId=0;int bestEdgeRejectedModel=-1;
		AlignmentStats bestPassStats=null;
		int bestModel=-1, bestHbmModel=-1;
		AlignmentStats bestHbmStats=null;
		final NcrnaDdlShortlist secondWalk=pairedWalk==null ? null : ddlShortlist.replacementWalk();
		if(pairedWalk!=null){pairedWalk.begin(seq, NcrnaPairedWalk.TRACE);}
		try{
			for(int walk=0; walk<(secondWalk==null ? 1 : 2); walk++){
				final int walkSize=walk==0 ? shortlistSize : secondWalk.size();
				if(secondWalk!=null){activeDdl=walk==0 ? ddlShortlist : secondWalk;}
				if(walk>0){Arrays.fill(aligned, false);}
				resetPatience();
				for(int j=0; j<walkSize; j++){
					if(stopBeforeScoreModel(j+1, clipModel && physicalEdgeMinLen>0
						? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY)){break;}
					final int m=walk==0 ? shortlist[j] : secondWalk.modelAt(j);
					if(m<0 || m>=library.length){
						throw new IllegalStateException("Invalid shortlisted model "+m+" for "+family);
					}
					final float modelPass=clipModel && (modelClipRescue || physicalEdgeMinLen>0) && explicitClipRescueId
						? modelClipRescueId : modelThresholds==null ? idPass : modelThresholds.pass(m);
					final float modelBorderline=modelThresholds==null?idBorderline:modelThresholds.borderline(m);
					if(aligned[m]){
						throw new IllegalStateException("Consensus aligned more than once at one locus: family="+family+
							", model="+m);
					}
					aligned[m]=true;
					if(mitoMinLengths==null && !modelLengthFeasible(m, seq.length)){continue;}
					if(!mitoLengthFeasible(m,seq.length)){mitoLengthSkips++;continue;}
					final AlignmentStats stats;
					final AlignmentStats observedStats;
					//TODO: Probable endpoint bug - Quantum can lose a better 3-prime path even when the
					//window contains the full locus: euk18S NW_026953564.1 and NC_009907.1 were 155/199bp
					//short; same-model full GlocalAligner on the same containing windows restores both
					//CM ends. Reproducer: dev/euk18s_saved_window_exact_20261001.sh, source-window trace
					//seal e324e60215c630244495. No fallback here until its accuracy/cost is measured;
					//window truncation is a separate loss and must not be attributed to the aligner.
					final float id;
					final long cpuStart=NcrnaCpuProfile.cpuNow();
					observeAlignedModel(m, clipModel && physicalEdgeMinLen>0
						? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY);
					final boolean reused=pairedWalk!=null && pairedWalk.contains(m, seq, NcrnaPairedWalk.TRACE);
					if(reused){
						pairedAlignmentReuses++;
						stats=pairedWalk.trace(m);
						observedStats=stats;
						id=pairedWalk.identity(m);
						final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
						if(work!=null){work.reused(library[m].length, seq.length);}
					}else if(clipModel){
						if(endClippedAligner==null){endClippedAligner=new EndClippedAligner();}
						// Explicit16S/23S floors restrict clipping to physical edges; preserve existing18S local rescue.
						final long kernelStart=NcrnaCpuProfile.cpuNow();
						final boolean physical=prok16sPartialMinLen>0 || physicalEdgeMinLen>0;
						final EndClippedAligner.Result clipped=physical
							? NcrnaAlignmentWork.contigEdges(endClippedAligner, library[m], seq, originalLeftEdge(wStart), originalRightEdge(wStop, bases.length),
								physicalEdgeMinLen>0 ? EDGE_MATCH_REWARD : 1, physicalEdgeMinLen>0 ? EDGE_NONMATCH_PENALTY : 1)
							: endClippedAligner.align(library[m], seq);
						final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
						if(!physical && work!=null){work.executed(library[m].length, seq.length, kernelStart);}
						stats=clipped;
						observedStats=clipped;
						if(diagSink!=null){
							diagSink.modelClip(family,name,strand,pass,wStart,wStop,m,clipped,
								alignmentMinLength(clipped,true,m));
						}
						id=stats==null ? 0f : stats.identity;
					}else if(pacBioConsensusAlignment){
						if(pacBioAligner==null){pacBioAligner=new Euk18sPacBioAligner(pacBioCosts, pacBioRolling);}
						if(!pacBioAligner.costs.sameValues(pacBioCosts) || pacBioAligner.rolling!=pacBioRolling){
							throw new IllegalStateException("PacBio costs or engine changed after worker initialization: "+family);
						}
						final Euk18sPacBioAligner.Result r=pacBioAligner.align(library[m], seq, diagSink!=null);
						id=r.identity;stats=r.validBounds ? r : null;
						observedStats=r;
						if(r.comparedQuantum){alignmentCount++;alignedBases+=seq.length;}
						if(diagSink!=null){
							diagSink.modelPacBio(family,name,strand,pass,wStart,wStop,m,r,modelPass,
								joined?seq.length:maxLen);
						}
					}else{
						stats=new AlignmentStats(true);
						observedStats=stats;
						id=NcrnaAlignmentWork.quantumTrace(library[m], seq, stats, library[m].length, quantumCapMultiplier);
					}
					if(!reused){
						alignmentTimed(cpuStart);
						if(pairedWalk!=null){
							pairedWalk.saveTrace(m, seq, id, stats);
							pairedAlignmentFills++;
						}
					}
					diagnoseModel(name,bases.length,strand,pass,wStart,wStop,m,id);
					alignedBases+=seq.length;
					alignmentCount++;
					if(mitoMinLengths!=null){if(mitoMinLengths[m]>0){mitoAlignmentCount++;}else{original16sAlignmentCount++;}}
					// New retries require actual missing model sequence, not a second
					// full-model verifier. Historical16S/23S behavior remains unchanged.
					final boolean genuineClip=genuineModelClip(stats, clipModel);
					final int alignedLength=stats==null ? 0 : quantumAlignedLength(stats,seq.length);
					final boolean edgeMargin=modelEdgeIdentityAllowed(id, clipModel);
					final boolean spanAllowed=modelTraceSpanAllowed(m, stats, alignedLength, seq.length, clipModel, joined);
					final boolean lengthAllowed=edgeMargin && spanAllowed;
					if(modelAttemptSink!=null && clipModel && physicalEdgeMinLen>0){
						modelAttemptSink.alignmentSpan(name, strand, pass, wStart, wStop, m, id,
							stats==null ? -1 : wStart+stats.rStart, stats==null ? -1 : wStart+stats.rStop,
							NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE, genuineClip, edgeMargin);
					}
					if(stats!=null && !modelAlignedSpanAllowed(m, alignedLength)){modelSpanRejects++;}
					if(spanAllowed && !edgeMargin && id>bestEdgeRejectedId){bestEdgeRejectedId=id;bestEdgeRejectedModel=m;}
					if(modelAttemptSink!=null){
						modelAttemptSink.modelAttempt(name,strand,pass,wStart,wStop,j+1+modelAttemptRankOffset,m,
							modelSharedCount(m),id,alignedLength,id>=modelPass && lengthAllowed);
					}
					if(attemptLog!=null){
						try{
							attemptLog.attempt(family,name,strand,pass,wStart,wStop,bases.length,joined,clipModel,j+1,m,
								modelNames[m],kmerIndex,library.length,id,observedStats,stats!=null,modelPass,
								lengthAllowed && alignedLength>=alignmentMinLength(stats,clipModel,m));
						}catch(RuntimeException | AssertionError e){
							shared.KillSwitch.assertDie("18S attempted-model logging failed on worker: "+e);throw e;
						}
					}
					// An overlong high-identity model must not suppress a later valid model.
					if(!lengthAllowed){
						if(scorePatience!=null && spanAllowed){
							scorePatience.observe(NcrnaMatchedBaseWinner.modelScore(id, library[m].length, matchedWinnerOffset), false);
						}
						continue;
					}
					measuredDiagnostic(NcrnaStageDiagSink.PRIMARY_ID, id);
					if(DEBUG){System.err.println("DEBUG   single-quantum model="+m+" modelLen="+library[m].length
						+" id="+id+" rStart="+stats.rStart+" rStop="+stats.rStop);}
					if(id>bestId){bestId=id;bestModel=m;}
					final float candidateFloor=cmVerifier==null ? modelPass : modelBorderline;
					if(id>=candidateFloor){
						final float matches=matchedBaseWinner ? NcrnaMatchedBaseWinner.numerator(stats) : 0;
						final float columns=matchedBaseWinner ? NcrnaMatchedBaseWinner.columns(stats) : 0;
						final boolean prefer=matchedBaseWinner && bestPassModel>=0
							? NcrnaMatchedBaseWinner.prefer(matchedWinnerRule, matches, id, columns, library[m].length,
								bestPassMatches, bestPassId, bestPassColumns, library[bestPassModel].length, matchedWinnerOffset) : id>bestPassId;
						if(matchedBaseWinner && modelAttemptSink!=null){
							modelAttemptSink.winnerEvidence(clipModel && physicalEdgeMinLen>0 ? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY,
								m, id, matches, columns, library[m].length, (long)columns, bestPassModel, bestPassId,
								bestPassMatches, bestPassColumns, bestPassModel<0 ? 0 : library[bestPassModel].length,
								(long)bestPassColumns, 2, bestPassModel<0 ? -1 : 2, matchedWinnerRule, matchedWinnerOffset, prefer);
						}
						if(prefer){
							bestPassId=id;
							bestPassModel=m;
							bestPassStats=stats;
							bestPassMatches=matches;
							bestPassColumns=columns;
						}
					}
					if(cmVerifier==null && models!=null && m<models.length && id>=modelBorderline && hbmPass<=1f){
						final long hbmStart=NcrnaCpuProfile.cpuNow();
						final float hbm=clipModel ? TrnaConsensusBuilder.scoreAlignedAgainstModel(seq,stats,
								models[m],((EndClippedAligner.Result)stats).qStart)
							: TrnaConsensusBuilder.scoreAlignedAgainstModel(seq,stats,models[m]);
						if(hbmStart>=0){hbmCpuNanos+=NcrnaCpuProfile.cpuNow()-hbmStart;}
						hbmScoreCalls++; hbmBasesScored+=alignedLength;
						if(DEBUG){System.err.println("DEBUG   reused-quantum-hbm model="+m+" hbm="+hbm);}
						measuredDiagnostic(NcrnaStageDiagSink.HBM, hbm);
						if(hbm>bestHbm){bestHbm=hbm;bestHbmModel=m;bestHbmIdentity=id;bestHbmStats=stats;}
					}
					if(stopAfterModel(id, id>=modelPass, rankedModelFallback, m,
							clipModel && physicalEdgeMinLen>0 ? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY)){
						observePatienceStop(j+1, clipModel && physicalEdgeMinLen>0
							? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY);
						break;
					}
				}
				finishScoreWalk(clipModel && physicalEdgeMinLen>0
					? NcrnaModelAttemptInstrumentSink.PHYSICAL_EDGE : NcrnaModelAttemptInstrumentSink.PRIMARY, walkSize);
			}
		}finally{
			activeDdl=null;
			if(pairedWalk!=null){pairedWalk.end();}
		}
		final int model;
		final float identity;
		final AlignmentStats stats;
		if(bestPassModel>=0){model=bestPassModel;identity=bestPassId;stats=bestPassStats;}
		else if(bestHbm>=hbmPass && bestHbmModel>=0){model=bestHbmModel;identity=bestHbmIdentity;stats=bestHbmStats;}
		else{
			final boolean marginOnly=bestModel<0 && bestEdgeRejectedModel>=0;
			if(marginOnly){measuredDiagnostic(NcrnaStageDiagSink.PRIMARY_ID, bestEdgeRejectedId);}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,marginOnly?"REJECT_EDGE_ID_MARGIN":"REJECT_VERIFY",khits,shortlistSize,
				marginOnly?bestEdgeRejectedModel:bestModel,marginOnly?bestEdgeRejectedId:bestId,0f,bestHbm,-1,-1,false);
			return null;
		}
		final int orfStart=wStart+stats.rStart, orfStop=wStart+stats.rStop;
		if(orfStop-orfStart+1<alignmentMinLength(stats,clipModel,model)){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_LEN",khits,shortlistSize,model,bestId,0f,bestHbm,orfStart,orfStop,false);
			return null;
		}
		final boolean reportOnly="glycine".equals(family);
		final Orf orf=reportOnly ? new NcrnaReportedOrf(name, orfStart, orfStop, strand, bases)
			: newCandidate(name, orfStart, orfStop, strand, bases);
		orf.ncrnaFamily=family;
		if("16S".equals(family) || "23S".equals(family) || "prok5S".equals(family)){
			assert(Float.isFinite(identity) && identity>=0f && identity<=1f) : shared.KillSwitch.assertDie(
				"Accepted rRNA diagnostics must retain the selected verifier's finite identity fraction: "+identity);
			orf.acceptedRrnaIdentity=identity;
		}
		if(clipModel && (modelClipRescue || physicalEdgeMinLen>0) && Euk18sRuntimeConfig.FAMILY.equals(family)
				&& modelNames!=null && "euk18S_mitochondria".equals(modelNames[model])){
			orf.ssuFullModel=library[model];
			orf.ssuFullModelName=modelNames[model];
			orf.ssuClippedMitoRescue=true;
		}
		final int orfLen=orfStop-orfStart+1;
		if((prok16sPartialMinLen>0 || physicalEdgeMinLen>0) && stats instanceof EndClippedAligner.Result){
			final EndClippedAligner.Result clipped=(EndClippedAligner.Result)stats;
			orf.ncrnaPartial=(clipped.qStart>0 ? 1 : 0)|(clipped.qStop<clipped.qLen-1 ? 2 : 0);
		}
		assignPathScore(orf, model, orfLen, identity);
		boolean trimmed=false;
		if(annotate && modelNames!=null && model<modelNames.length || tracedBoundary()){
			if(annotate){orf.trnaModel=modelNames[model];}
			// V3 training uses full-model Quantum identity, not clipped/PacBio scores.
			final boolean quantumIdentity=!clipModel && !pacBioConsensusAlignment;
			if((prok16sPartialMinLen>0 || physicalEdgeMinLen>0) && clipModel && orf.ncrnaPartial!=0){
				assert(((orf.ncrnaPartial&1)==0 || orf.start==0) && ((orf.ncrnaPartial&2)==0 || orf.stop==bases.length-1))
					: "alignContigEdges partial provenance must reach the original contig boundary before GFF formatting";
				if(physicalEdgeMinLen>0){
					trimmed=finishAcceptedBoundary(orf,bases,model,wStart,wStop,windowSource,identity,orfLen,
						identity,quantumIdentity,hitPositions,hitKeys,orf.ncrnaPartial,(EndClippedAligner.Result)stats,stats,wStart);
				}else if(instrumentSink!=null){
					captureInstrumentation(orf,bases,model,wStart,wStop,false,false,windowSource,identity,orfLen);
				}
			}else{
				trimmed=finishAcceptedBoundary(orf,bases,model,wStart,wStop,windowSource,identity,orfLen,
					identity,quantumIdentity,hitPositions,hitKeys,0,null,stats,wStart);
			}
		}else{applyVotedEnds(orf,hitPositions,hitKeys,wStart,wStop,bases.length);}
		if(reportOnly){
			// All acceptance, claims, snapshot resolution and final DP must see the
			// original accepted alignment. NN movement belongs only to the report.
			((NcrnaReportedOrf)orf).captureRefinement(orfStart, orfStop,
				alignmentMinLength(stats, clipModel, model), alignmentMaxLength(model));
		}
		assert(physicalEdgeMinLen==0 || ((orf.ncrnaPartial&1)==0 || orf.start==0) &&
			((orf.ncrnaPartial&2)==0 || orf.stop==bases.length-1))
			:"Interior endpoint refinement must preserve every original physical truncation coordinate before path selection";
		if(physicalEdgeMinLen>0 && orf.ncrnaPartial!=0 && orf.stop-orf.start+1<alignmentMinLength(stats,true,model)){
			if(pendingInstrumentation!=null){pendingInstrumentation.remove(orf);}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_REFINED_PARTIAL_LEN",khits,shortlistSize,model,bestId,0f,bestHbm,orf.start,orf.stop,trimmed);
			return null;
		}
		if(!joined && orf.stop-orf.start+1>alignmentMaxLength(model)){
			if(pendingInstrumentation!=null){pendingInstrumentation.remove(orf);}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_MAXLEN",khits,shortlistSize,
				model,bestId,0f,bestHbm,orf.start,orf.stop,trimmed);
			return null;
		}
		if(!acceptedLengthValid(orf, model)){
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,"REJECT_MODEL_LENGTH",khits,shortlistSize,model,bestId,0f,bestHbm,orf.start,orf.stop,trimmed);
			return null;
		}
		if(cmVerifier!=null){
			final boolean accepted=cmVerifier.verify(orf, bases, wStart, wStop, "ncrna_reused",
				modelNames==null ? null : modelNames[model], stats);
			if(!accepted && pendingInstrumentation!=null){pendingInstrumentation.remove(orf);}
			diagnoseWindow(name,bases,strand,pass,wStart,wStop,accepted ? "ACCEPT_CM" : "REJECT_CM",
				khits,shortlistSize,model,bestId,0f,bestHbm,orf.start,orf.stop,trimmed);
			return accepted ? orf : null;
		}
		diagnoseWindow(name,bases,strand,pass,wStart,wStop,bestPassModel>=0 ? "ACCEPT_IDPASS" : "ACCEPT_HBM",
			khits,shortlistSize,model,bestId,0f,bestHbm,orf.start,orf.stop,trimmed);
		return acceptedProposal(orf, bases, model, identity);
	}
	public static boolean joinedLengthAllowed(AlignmentStats stats,int windowLength){
		if(!(stats instanceof Euk18sPacBioAligner.Result)){return false;}
		return JoinedRnaTrace.valid((Euk18sPacBioAligner.Result)stats,windowLength);
	}

	/** Initial model observations do not retain sequences or request extra alignments. */
	private void diagnoseModel(String name,int length,int strand,int pass,int start,int stop,int model,float identity){
		if(diagSink==null){return;}
		final String modelName=modelNames==null ? null : modelNames[model];
		diagSink.model(diagFamily,name,strand,length,pass,start,stop,model,modelName,identity);
	}

	/** Read-only reporting helper: no model-name lookup or output work when the sink is off. */
	private void diagnoseWindow(String name,byte[] bases,int strand,int pass,int start,int stop,
			String outcome,int hits,int shortlistSize,int model,float id,float reId,float hbm,
			int orfStart,int orfStop,boolean trimmed){
		if(diagSink==null || (suppressRejectedWindow && outcome.startsWith("REJECT"))){return;}
		final String modelName=(modelNames!=null && model>=0 && model<modelNames.length ? modelNames[model] : null);
		diagSink.window(diagFamily,name,strand,bases.length,pass,start,stop,outcome,hits,shortlistSize,
			model,modelName,id,reId,hbm,orfStart,orfStop,diagMeasured,trimmed);
	}
	/** Presence belongs to an actual current-phase operation, never to zero or a
	 * winning-model index. The old HBM helper's explicit failure code is not a score. */
	private void measuredDiagnostic(final int field, final float value){
		if(diagSink==null){return;}
		if(field==NcrnaStageDiagSink.HBM && value==-999){return;}
		validateDiagnostic(value);
		diagMeasured|=field;
	}
	/** Known helper failure is absence; every computed score must be usable. */
	private void validateDiagnostic(final float value){
		if(diagSink!=null && value!=-999 && (!Float.isFinite(value) || value<0)){
			throw new IllegalStateException("A measured diagnostic value must be finite and nonnegative");
		}
	}

	/** Sink gate kept explicit so trace-only coordinate validation cannot alter the
	 * default caller path.  The null-sink return is a fixture-visible proof that
	 * malformed diagnostic coordinates remain irrelevant while tracing is off. */
	static int quantumTraceAlignedLength(NcrnaModelAttemptInstrumentSink sink,int[] pos,int windowLength){
		return sink==null ? -1 : quantumAlignedLength(pos,windowLength);
	}

	/** Converts QuantumAligner's inclusive reference coordinates into the diagnostic
	 * model-attempt span. Invalid coordinates would corrupt the trace used to compare
	 * accepted and rejected attempts, so fail loudly rather than emit a plausible value. */
	static int quantumAlignedLength(int[] pos,int windowLength){
		if(pos==null || pos.length<2 || pos[0]<0 || pos[1]<pos[0] || pos[1]>=windowLength){
			throw new IllegalStateException("Invalid Quantum alignment coordinates for model-attempt trace: "
				+Arrays.toString(pos)+", windowLength="+windowLength);
		}
		return pos[1]-pos[0]+1;
	}

	static int quantumAlignedLength(AlignmentStats stats,int windowLength){
		if(stats==null || stats.rStart<0 || stats.rStop<stats.rStart || stats.rStop>=windowLength){
			throw new IllegalStateException("Invalid Quantum traceback coordinates for model attempt: "
				+(stats==null ? "null" : stats.rStart+"-"+stats.rStop)+", windowLength="+windowLength);
		}
		return stats.rStop-stats.rStart+1;
	}

	/** Preserves the selected anchor order explicitly: alignment trim, optional
	 * hybrid5 voting, then NN refinement around the resulting per-endpoint anchor. */
	public boolean finishAcceptedBoundary(Orf orf, byte[] bases, int model, int wStart, int wStop,
			int windowSource, float acceptedIdentity, int alignedLength, float locusAni, boolean locusAniFromQuantum,
			int[] hitPositions, long[] hitKeys){
		return finishAcceptedBoundary(orf,bases,model,wStart,wStop,windowSource,acceptedIdentity,alignedLength,
			locusAni,locusAniFromQuantum,hitPositions,hitKeys,0,null);
	}
	/** Caller-established physical ends and optional clipped alignment share the same refinement seam. */
	public boolean finishAcceptedBoundary(Orf orf, byte[] bases, int model, int wStart, int wStop,
			int windowSource, float acceptedIdentity, int alignedLength, float locusAni, boolean locusAniFromQuantum,
			int[] hitPositions, long[] hitKeys, int fixedMask, EndClippedAligner.Result partial){
		return finishAcceptedBoundary(orf, bases, model, wStart, wStop, windowSource, acceptedIdentity, alignedLength,
			locusAni, locusAniFromQuantum, hitPositions, hitKeys, fixedMask, partial, partial, wStart);
	}
	/** The selected verifier trace is borrowed only for this synchronous endpoint call. */
	public boolean finishAcceptedBoundary(Orf orf, byte[] bases, int model, int wStart, int wStop,
			int windowSource, float acceptedIdentity, int alignedLength, float locusAni, boolean locusAniFromQuantum,
			int[] hitPositions, long[] hitKeys, int fixedMask, EndClippedAligner.Result partial,
			AlignmentStats acceptingTrace, int traceOrigin){
		diagMeasured&=~NcrnaStageDiagSink.TRIM;
		if(tracedBoundary()){boundaryRefiner.alignment(acceptingTrace, traceOrigin, true);}
		assert((fixedMask&~3)==0 && ((fixedMask&1)==0 || orf.start==0) && ((fixedMask&2)==0 || orf.stop==bases.length-1))
			:"Only an originally missing model end at an actual contig boundary is exempt from endpoint refinement";
		if(fixedMask==3){
			if(boundaryTrace!=null){
				boundaryTrace.begin(orf, model, false, false, fixedMask, contigGC(bases), acceptedIdentity,
					locusAni, locusAniFromQuantum, alignmentMinLength(partial, partial!=null, model), alignmentMaxLength(model),
					wStart, wStop, alignedLength);
			}
			if(tracedBoundary()){
				try{
					boundaryRefiner.refine(orf, bases, model, Float.NaN, locusAni, locusAniFromQuantum, fixedMask,
						alignmentMinLength(partial, partial!=null, model), alignmentMaxLength(model));
				}catch(RuntimeException | AssertionError e){
					shared.KillSwitch.assertDie("Fixed-end ncRNA boundary accounting failed on caller worker: "+e);
					throw e;
				}
			}
			if(boundaryTrace!=null){
				boundaryTrace.complete(orf);
			}
			if(instrumentSink!=null){captureInstrumentation(orf,bases,model,wStart,wStop,false,false,windowSource,acceptedIdentity,alignedLength);}
			return false;
		}
		// One coarse check after alignment/model selection, never inside either
		// alignment loop. The ordinary null path does not compute GC or call out.
		final boolean custom=refineCustomBoundary && boundaryRefiner!=null && boundaryRefiner.applies(model);
		final boolean postTrim=custom && boundaryRefiner.afterAlignmentTrim();
		if(deferBoundaryReport && (!postTrim || !(orf instanceof NcrnaReportedOrf))){
			throw new IllegalStateException("Deferred reporting must use its reported-ORF allocation and post-trim refiner");
		}
		if(custom && !postTrim){
			final long begin=System.nanoTime();
			try{
				boundaryRefiner.refine(orf, bases, model, boundaryRefiner.usesContigGc() ? contigGC(bases) : Float.NaN, locusAni,
					locusAniFromQuantum, fixedMask, alignmentMinLength(partial, partial!=null, model),
					alignmentMaxLength(model));
			}catch(RuntimeException | AssertionError e){
				shared.KillSwitch.assertDie("ncRNA boundary refinement failed on caller worker: "+e);
				throw e;
			}finally{boundaryNanos+=System.nanoTime()-begin;}
			if(instrumentSink!=null){
				captureInstrumentation(orf, bases, model, wStart, wStop, false,
					fixedMask==0 && orf.ncrnaPartial==0 && locusAniFromQuantum,
					windowSource, acceptedIdentity, alignedLength);
			}
			return false;// This return describes alignment trimming, not NN movement.
		}
		if(rrnaEndpointFeatures!=null){
			// Resource-sized endpoint nets observe the selected raw anchor. Voting
			// must happen before features/NN, never overwrite an NN-refined result.
			applyVotedEnds(orf,hitPositions,hitKeys,wStart,wStop,bases.length,fixedMask);
			captureRrnaEndpointFeatures(orf,bases,model,acceptedIdentity,fixedMask,
				alignmentMinLength(partial,partial!=null,model));
			if(instrumentSink!=null){
				captureInstrumentation(orf,bases,model,wStart,wStop,false,false,windowSource,
					acceptedIdentity,alignedLength);
			}
			return false;
		}
		final boolean trimSucceeded;
		if(trimAlignmentExtent && partial!=null){
			if(diagSink!=null){diagMeasured|=NcrnaStageDiagSink.TRIM;}
			requireSavedRefinement(bases, Math.max(0, orf.start-trimExt), Math.min(bases.length-1, orf.stop+trimExt));
			alignmentCount++;alignedBases+=Tools.min(bases.length-1,orf.stop+trimExt)-Tools.max(0,orf.start-trimExt)+1;
			final long cpuStart=NcrnaCpuProfile.cpuNow();
			final idaligner.ContigEdgeAlignment.Bounds ends=idaligner.ContigEdgeAlignment.refineInterior(library[model], bases, partial, trimExt, wStart,
				selectedDdl() ? SELECTED_REFINEMENT : NcrnaAlignmentWork.refinementObserver());
			alignmentTimed(cpuStart);
			orf.start=ends.start;orf.stop=ends.stop;trimSucceeded=ends.changed;
		}else if(trimAlignmentExtent){
			if(diagSink!=null){diagMeasured|=NcrnaStageDiagSink.TRIM;}
			trimSucceeded=trimToAlignmentExtent(orf, bases, model, wStart, wStop, acceptedIdentity);
		}
		else{trimSucceeded=false;}
		final int pathStart=orf.start, pathStop=orf.stop;
		final boolean hasBoundaryNets=(boundaryNetsByModel!=null || (boundary5Net!=null && boundary3Net!=null));
		final boolean nnInvoked=(trimSucceeded || boundaryOnRawEndpoints || fixedMask!=0) && (hasBoundaryNets || postTrim);
		if(boundaryTrace!=null){
			boundaryTrace.begin(orf, model, trimSucceeded, nnInvoked, fixedMask, contigGC(bases), acceptedIdentity,
				locusAni, locusAniFromQuantum, alignmentMinLength(partial, partial!=null, model), alignmentMaxLength(model),
				wStart, wStop, alignedLength);
		}
		if(instrumentSink!=null){captureInstrumentation(orf,bases,model,wStart,wStop,trimSucceeded,nnInvoked,windowSource,acceptedIdentity,alignedLength);}
		if(postTrim){
			if(hasBoundaryNets || voteEnds || nnCentre5Vote || nnCentre3Vote || cdsStopConstraint!=null){
				throw new IllegalStateException("Post-trim custom refinement requires one alignment-centred refiner without legacy nets, votes or a CDS-stop constraint");
			}
			if(nnInvoked){
				final long begin=System.nanoTime();
				try{
					if(boundaryTrace!=null && boundaryTrace.invocationsOnly()){boundaryTrace.invoked(orf);}
					boundaryRefiner.refine(orf, bases, model, boundaryRefiner.usesContigGc() ? contigGC(bases) : Float.NaN, locusAni,
						locusAniFromQuantum, fixedMask, alignmentMinLength(partial, partial!=null, model),
						alignmentMaxLength(model));
				}catch(RuntimeException | AssertionError e){
					shared.KillSwitch.assertDie("Post-trim ncRNA boundary refinement failed on caller worker: "+e);
					throw e;
				}finally{boundaryNanos+=System.nanoTime()-begin;}
			}
			if(deferBoundaryReport){
				final NcrnaReportedOrf reported=(NcrnaReportedOrf)orf;
				reported.captureRefinement(pathStart, pathStop,
					alignmentMinLength(partial, partial!=null, model), alignmentMaxLength(model));
				if(boundaryTrace!=null){boundaryTrace.complete(orf, reported.reportedSenseStart(), reported.reportedSenseStop());}
			}else if(boundaryTrace!=null){boundaryTrace.complete(orf);}
			return trimSucceeded;
		}
		final int alignedStart=orf.start, alignedStop=orf.stop;
		if(nnInvoked && !nnCentre5Vote && !nnCentre3Vote){
			refineBoundaryNN(orf, bases, model, locusAni, locusAniFromQuantum, 0,fixedMask);
		}
		final int votedMask=applyVotedEnds(orf, hitPositions, hitKeys, wStart, wStop, bases.length,fixedMask);
		if(nnInvoked && nnCentre5Vote && nnCentre3Vote){
			refineBoundaryNN(orf, bases, model, locusAni, locusAniFromQuantum, votedMask,fixedMask);
		}
		else if(nnInvoked && nnCentre5Vote!=nnCentre3Vote){
			final int centreMask=selectMixedNnAnchors(orf,alignedStart,alignedStop,nnCentre5Vote,nnCentre3Vote,votedMask);
			refineBoundaryNN(orf, bases, model, locusAni, locusAniFromQuantum, centreMask,fixedMask);
		}
		if(boundaryTrace!=null){boundaryTrace.complete(orf);}
		return trimSucceeded;
	}

	/** Restores the alignment-centred endpoint of a mixed-centre experiment after
	 * voting has supplied the other endpoint. Returns the per-end vote provenance
	 * mask consumed by boundary tracing. */
	static int selectMixedNnAnchors(Orf orf,int alignedStart,int alignedStop,
			boolean centre5Vote,boolean centre3Vote,int votedMask){
		assert(centre5Vote!=centre3Vote) : "Mixed-anchor helper requires exactly one vote-centred endpoint";
		if(!centre5Vote){orf.start=alignedStart;}if(!centre3Vote){orf.stop=alignedStop;}
		return (centre5Vote ? votedMask&1 : 0)|(centre3Vote ? votedMask&2 : 0);
	}

	/**
	 * Generic boundary trim: aligns an extended window around the candidate to
	 * the winning model with traceback, and snaps the ORF boundaries to the
	 * alignment's own extent (rStart/rStop) directly -- no acceptor-stem
	 * search, no anticodon extraction (both tRNA-specific; stay in
	 * TrnaCaller). Mirrors TrnaCaller.trimOrf's "window within consensus
	 * span" guard.
	 */
	/** Package-visible (was private) so NcrnaBoundaryInstrumentSinkTest can directly construct
	 * the trim-no-op case (extended window shorter than the model) without needing to coax it
	 * out of the full scavenge() pipeline's alignment dynamics -- deterministic and fast versus
	 * fragile fixture engineering for the same real code path. */
	public boolean trimToAlignmentExtent(Orf orf, byte[] bases, int model, int wStart, int wStop, float acceptedIdentity){
		if(!Float.isFinite(acceptedIdentity) || acceptedIdentity<0f || acceptedIdentity>1f){
			throw new IllegalArgumentException("Endpoint trimming requires the actual pre-trim verifier identity");
		}
		final int xFrom=Tools.max(0, orf.start-trimExt);
		final int xTo=Tools.min(bases.length-1, orf.stop+trimExt);
		requireSavedRefinement(bases, xFrom, xTo);
		byte[] seqX=copyRegionUpper(bases, xFrom, xTo+1);
		final byte[] cons=library[model];
		AlignmentStats stats=new AlignmentStats(true);
		stats.doTrace=true;
		final long cpuStart=NcrnaCpuProfile.cpuNow();
		if(selectedDdl()){NcrnaAlignmentWork.quantumTrace(cons, seqX, stats, cons.length, 1);}
		else if(seqX.length>=cons.length){NcrnaAlignmentWork.scrabbleTrace(cons, seqX, stats, cons.length);}
		else{NcrnaAlignmentWork.scrabbleTrace(seqX, cons, stats, cons.length);}
		alignmentTimed(cpuStart);
		alignedBases+=seqX.length;
		alignmentCount++;
		if(tracedBoundary()){boundaryRefiner.alignment(stats, xFrom, false);}
		//Citan, 2026-08-28: the original code `return`ed here on either guard, which ALSO
		//skipped instrumentation capture for these loci -- silently undercounting the accepted
		//denominator for exactly the accepted-but-unrefined cases. Restructured to a boolean so
		//capture always fires once per accepted locus (see below). trimSucceeded is the
		//STRUCTURAL eligibility signal for downstream bootstrap work: true means orf.start/
		//orf.stop below are a real post-trim position (usable, pending the driver's own
		//sweep-reachability check against truth) -- false means they are the untouched raw
		//alignWindow span and must not be used as if they were a trim result.
		boolean trimSucceeded=false;
		if(stats.matchString!=null && seqX.length>=cons.length){
			final int rStart=stats.rStart, rStop=stats.rStop;
			if(rStart>=0 && rStop>rStart && rStop<seqX.length){
				// A second alignment must not destroy the verified span. The 5.8S
				// LOCUS48706/48637 replay shortened161bp to121/105bp with lower
				// identity; minLen was checked only before this call (alignWindowPrimary).
				// Keep the original coordinates unless the new span clears the same
				// family identity/length gates and does not lower accepted identity.
				if(rStop-rStart+1<minLen || !modelAlignedSpanAllowed(model, rStop-rStart+1) || !Float.isFinite(stats.identity)
						|| stats.identity<modelPass(model) || stats.identity<acceptedIdentity){return false;}
				orf.start=xFrom+rStart;
				orf.stop=xFrom+rStop;
				trimSucceeded=true;
			}
		}
		return trimSucceeded;
	}

	/** Builds the private window copy (never a live bases[] reference -- see
	 * NcrnaBoundaryInstrumentSink's thread-safety javadoc) and invokes the sink. Split out of
	 * trimToAlignmentExtent so the hot (instrumentation-off) path is a single null-check with
	 * no other cost. */
	public void captureInstrumentation(Orf orf, byte[] bases, int model, int wStart, int wStop,
			boolean trimSucceeded, boolean nnInvoked, int windowSource, float acceptedIdentity, int alignedLength){
		final int copyFrom=Tools.max(0, orf.start-INSTRUMENT_CAPTURE_PAD);
		final int copyTo=Tools.min(bases.length-1, orf.stop+INSTRUMENT_CAPTURE_PAD);
		final byte[] windowCopy=Arrays.copyOfRange(bases, copyFrom, copyTo+1);
		final InstrumentationCapture capture=new InstrumentationCapture(orf.scafName,orf.strand,model,wStart,wStop,
			orf.start,orf.stop,windowCopy,copyFrom,trimSucceeded,nnInvoked,windowSource,acceptedIdentity,alignedLength);
		final InstrumentationCapture old=pendingInstrumentation.put(orf,capture);
		assert(old==null) :
			"Each accepted candidate may queue exactly one boundary capture; guards duplicate provenance for "+
			orf.scafName;
	}

	/** Emits capture only after the candidate becomes a returned call. Snapshot refresh may
	 * align several mutually overlapping accepted candidates, so firing inside alignWindow
	 * overcounts the final call denominator and breaks trace/call conservation. */
	private void emitInstrumentation(Orf orf){
		traceReturned(orf);
		if(instrumentSink==null){return;}
		final InstrumentationCapture c=pendingInstrumentation.remove(orf);
		assert(c!=null) :
			"Every returned accepted call must retain its queued boundary capture; guards trace/call conservation for "+
			orf.scafName;
		instrumentSink.capture(c.contig,c.strand,c.model,c.wStart,c.wStop,c.postStart,c.postStop,
			c.window,c.windowOffset,c.trimSucceeded,c.nnInvoked,c.windowSource,c.identity,c.alignedLength);
	}

	/** Shared schedulers delegate the actual returned object to its member trace. */
	protected void traceReturned(final Orf orf){
		if(boundaryTrace!=null){boundaryTrace.returned(orf);}
	}
	protected boolean hasBoundaryTrace(){return boundaryTrace!=null;}

	/** Emits evidence for accepted candidates rejected by the snapshot resolver, then drops
	 * their queued state. The committed overlapping winner is chosen by maximum overlap,
	 * then candidate score/order, solely to make the resolution link deterministic. */
	private void emitResolvedInstrumentation(ArrayList<Orf> candidates,ArrayList<Orf> selected){
		if(pendingInstrumentation==null){return;}
		final IdentityHashMap<Orf,Boolean> kept=new IdentityHashMap<Orf,Boolean>();
		for(Orf orf:selected){kept.put(orf,Boolean.TRUE);}
		for(Orf loser:candidates){
			if(kept.containsKey(loser)){continue;}
			final InstrumentationCapture c=pendingInstrumentation.remove(loser);
			assert(c!=null) : "Every resolved-out candidate must retain queued capture evidence for "+
				loser.scafName;
			final Orf winner=resolvedComponentWinner(loser,candidates,kept);
			if(winner==null){
				throw new IllegalStateException("Resolved-out candidate lacks a committed winner in its "+
					"reciprocal-overlap component: "+loser.scafName+":"+loser.start+"-"+loser.stop);
			}
			instrumentSink.resolvedOut(loser,winner,c.model,c.wStart,c.wStop,c.postStart,c.postStop,
				c.window,c.windowOffset,c.trimSucceeded,c.nnInvoked,c.windowSource,c.identity,c.alignedLength);
		}
	}

	/** Finds the one committed winner in loser's reciprocal-overlap component.
	 * Component traversal preserves evidence linkage even for an A-B-C conflict
	 * chain whose maximum-score winner does not directly overlap every loser. */
	private static Orf resolvedComponentWinner(Orf loser,ArrayList<Orf> candidates,IdentityHashMap<Orf,Boolean> kept){
		final IdentityHashMap<Orf,Boolean> seen=new IdentityHashMap<Orf,Boolean>();
		final ArrayList<Orf> queue=new ArrayList<Orf>();
		queue.add(loser);
		seen.put(loser,Boolean.TRUE);
		for(int q=0;q<queue.size();q++){
			final Orf current=queue.get(q);
			if(kept.containsKey(current)){return current;}
			for(Orf candidate:candidates){
				if(!seen.containsKey(candidate) && snapshotConflict(current,candidate)){
					seen.put(candidate,Boolean.TRUE);
					queue.add(candidate);
				}
			}
		}
		return null;
	}

	/** Applies the boundary-precision NN's refinement to an already-trimmed, already-verified
	 * Orf. Builds a window large enough for the configured sweep and tip-feature profile,
	 * then defers to NcrnaBoundaryScorer.refineBoundariesWithCounts.
	 * No-op (leaves orf untouched) if the padded window can't hold a valid base candidate. */
	private void refineBoundaryNN(Orf orf, byte[] bases, int model, float locusAni,
			boolean locusAniFromQuantum, int votedMask){
		refineBoundaryNN(orf,bases,model,locusAni,locusAniFromQuantum,votedMask,0);
	}
	private void refineBoundaryNN(Orf orf, byte[] bases, int model, float locusAni,
			boolean locusAniFromQuantum, int votedMask,int fixedMask){
		final boolean dispatched=(boundaryNetsByModel!=null);
		final CellNet startNet=(dispatched ? boundaryNetsByModel[model] : boundary5Net);
		final CellNet stopNet=(dispatched ? boundaryNetsByModel[model] : boundary3Net);
		final TrnaBoundaryFeatures.NinemerTable startTable=(dispatched ? boundaryStartTablesByModel[model] :
			boundaryStartTable);
		final TrnaBoundaryFeatures.NinemerTable stopTable=(dispatched ? boundaryStopTablesByModel[model] : boundaryStopTable);
		final int PAD=boundaryRefinementPad(boundaryStartOffsets, boundaryStopOffsets,
			boundaryStartInside, boundaryStartOutside, boundaryStopInside, boundaryStopOutside);
		final int winStart=Tools.max(0, orf.start-PAD);
		final int winStop=Tools.min(bases.length-1, orf.stop+PAD);
		final byte[] window=copyRegionUpper(bases, winStart, winStop+1);
		final int s=orf.start-winStart, e=orf.stop-winStart;
		if(s<0 || e>=window.length || e-s<15){return;}
		final float contigGC=contigGC(bases);
		final BaseGraph modelGraph=(models!=null && model<models.length ? models[model] : null);
		final float[] startFuzz,stopFuzz;
		if(boundaryFeatureVersion==NcrnaBoundaryScorer.FEATURES_V2 ||
			boundaryFeatureVersion==NcrnaBoundaryScorer.FEATURES_V3){
			if(!locusAniFromQuantum){throw new IllegalStateException("boundaryfeatures=v"+boundaryFeatureVersion
				+" requires a QuantumAligner locus identity; family="+family);}
		}
		if(boundaryFeatureVersion==NcrnaBoundaryScorer.FEATURES_V2){
			if(boundaryFuzzConstants==null){
				throw new IllegalStateException("boundaryfeatures=v2 requires loaded model/end fuzz constants; "+
					"family="+family);
			}
			startFuzz=boundaryFuzzConstants.values(model,true);
			stopFuzz=boundaryFuzzConstants.values(model,false);
		}else{startFuzz=null;stopFuzz=null;}
		final NcrnaBoundaryScorer.RefinementResult result;
		final int anchorStart=orf.start, anchorStop=orf.stop;
		final int stopCeiling=cdsStopConstraint==null ? Integer.MAX_VALUE
			: cdsStopConstraint.ceiling(orf.strand, anchorStart, anchorStop, bases.length);
		final int windowCeiling=stopCeiling==Integer.MAX_VALUE ? Integer.MAX_VALUE : stopCeiling-winStart;
		final long boundaryStartNanos=System.nanoTime();
		if(boundaryTrace!=null){boundaryTrace.windowOffset(winStart);}
		try{
			result=NcrnaBoundaryScorer.refineBoundariesWithCounts(
				startNet, stopNet, window, s, e,
				library[model], modelGraph, startTable, stopTable,
				boundaryStartInside, boundaryStartOutside, boundaryStopInside, boundaryStopOutside,
				contigGC, boundaryMeanLen, boundaryStartOffsets, boundaryStopOffsets,
				boundaryMarginStart, boundaryMarginStop, winStart==0, winStop==bases.length-1,
				boundaryFeatureVersion,locusAni,startFuzz,stopFuzz,
				(dispatched ? boundaryStartTable : null), (dispatched ? boundaryStopTable : null),fixedMask,windowCeiling,boundarySharedConfidence,boundaryTrace);
		}finally{boundaryNanos+=System.nanoTime()-boundaryStartNanos;}
		final int startOffset=applyBoundaryScoreCutoff(result.startOffset, result.startChosenScore, nnCutoff,
			nnCutoffEnabled);
		final int stopOffset=applyBoundaryScoreCutoff(result.stopOffset, result.stopChosenScore, nnCutoff, nnCutoffEnabled);
		if(cdsStopConstraint!=null){
			cdsStopConstraint.record(orf, model, anchorStart, anchorStop, stopCeiling, result, startOffset, stopOffset);
		}
		orf.start+=startOffset;
		orf.stop+=stopOffset;
		if(boundaryScoreSink!=null){boundaryScoreSink.scored(orf.scafName, orf.strand, model,
			anchorStart, anchorStop, startOffset, stopOffset,
			result.startSitesScored, result.stopSitesScored,
			result.startChosenScore, result.stopChosenScore,
			NcrnaBoundaryScorer.centeredRadius(boundaryStartOffsets),
			NcrnaBoundaryScorer.centeredRadius(boundaryStopOffsets),
			(votedMask&1)!=0, (votedMask&2)!=0);}
	}

	public static int applyBoundaryScoreCutoff(int offset, float score, float cutoff, boolean enabled){
		assert(Float.isFinite(cutoff)) : shared.KillSwitch.assertDie(
			"Boundary cutoff state uses an explicit enable flag, never a nonfinite floor: "+cutoff);
		return !enabled || score>=cutoff ? offset : 0;
	}

	/** Enough genomic context for every configured candidate and every five-position
	 * enrichment profile.  The prior fixed PAD=10 clipped the measured G16 radii
	 * 12--25 and could silently replace real tip features with out-of-bounds zeros. */
	static int boundaryRefinementPad(int[] startOffsets, int[] stopOffsets,
			int startInside, int startOutside, int stopInside, int stopOutside){
		if(startOffsets==null || startOffsets.length<1 || stopOffsets==null || stopOffsets.length<1){
			throw new IllegalArgumentException("Boundary refinement requires nonempty start and stop offset arrays");
		}
		if(startInside<0 || startOutside<0 || stopInside<0 || stopOutside<0){
			throw new IllegalArgumentException("Boundary refinement requires nonnegative table geometry");
		}
		int maxOffset=0;
		for(int x : startOffsets){maxOffset=Tools.max(maxOffset, Math.abs(x));}
		for(int x : stopOffsets){maxOffset=Tools.max(maxOffset, Math.abs(x));}
		final int maxK=Tools.max(startInside+startOutside, stopInside+stopOutside);
		return Tools.max(10, maxOffset+2+maxK);
	}

	/** Returns an uppercase private copy for ncRNA matching and refinement without
	 * modifying the shared, potentially soft-masked genome sequence. */
	private static byte[] copyRegionUpper(byte[] bases, int from, int to){
		final byte[] copy=Arrays.copyOfRange(bases, from, to);
		Tools.toUpperCase(copy);
		return copy;
	}

	/** Per-contig GC cache (identity-keyed on the bases[] reference), mirrors TrnaCaller's own
	 * contigGC cache exactly -- a NcrnaScavenger instance processes one contig/strand's bases[]
	 * across many calls within one scavenge() invocation, so recomputing GC from scratch per
	 * call would rescan the whole contig once per locus. */
	private float contigGC(byte[] bases){
		if(bases!=gcCacheBases){gcCacheValue=shared.Tools.calcGC(bases); gcCacheBases=bases;}
		return gcCacheValue;
	}
	private byte[] gcCacheBases=null;
	private float gcCacheValue=0;

	/** One scan records raw occurrences for diagnostics and optionally distinct matching keys for the gate. */
	private int kmerHits(byte[] seq){
		lastSeedOccurrences=0;
		if(seedDistinct && distinctSeedKeys!=null){distinctSeedKeys.clear();}
		if(kmerSet==null){lastSeedOccurrences=Integer.MAX_VALUE;return Integer.MAX_VALUE;}
		if(kLong<=0 || kLong>31 || seq.length<kLong){return 0;}
		if(seedDistinct && distinctSeedKeys==null){distinctSeedKeys=new LongHashSet(16);}
		final long kmask=~((-1L)<<(2*kLong));
		final byte[] bton=AminoAcid.baseToNumber;
		long kmer=0; int len=0, hits=0, distinct=0;
		for(int i=0; i<seq.length; i++){
			final int x=bton[seq[i]];
			if(x>=0){
				kmer=((kmer<<2)|x)&kmask; len++;
				if(len>=kLong && kmerSet.contains(kmer)){
					hits++;
					if(seedDistinct && distinctSeedKeys.add(kmer)){distinct++;}
				}
			}else{len=0; kmer=0;}
		}
		lastSeedOccurrences=hits;
		assert(distinct<=hits) :
			shared.KillSwitch.assertDie("Distinct matching seed keys cannot outnumber raw occurrences from "+
				"the same window scan");
		return seedDistinct ? distinct : hits;
	}

	private int[] shortlistByKmer(byte[] seq, int topN, final int stage){
		if(modelAttemptSink!=null){
			try{modelAttemptSink.rankingStarted(stage);}
			catch(RuntimeException | AssertionError failure){
				shared.KillSwitch.assertDie("Ranking-stage observation failed on caller worker: "+failure);
				throw failure;
			}
		}
		final NcrnaAlignmentWork work=NcrnaAlignmentWork.current();
		if(work!=null){work.rankingQuery(seq);}
		final long cpuStart=NcrnaCpuProfile.cpuNow();
		try{
			if(ddlShortlist!=null){return ddlShortlist.build(seq, kmerIndex);}
			if(mappingOracleExhaustive || kmerIndex==null || library==null){
				//Refresh diagnostic shared-count scratch for this query, but discard its filtering.
				if(mappingOracleExhaustive && kmerIndex!=null){kmerIndex.shortlist(seq,library.length);}
				int[] all=new int[library.length];
				for(int i=0; i<all.length; i++){all[i]=i;}
				return all;
			}
			return kmerIndex.shortlist(seq, topN, indexScoreMargin);
		}finally{if(cpuStart>=0){shortlistCpuNanos+=NcrnaCpuProfile.cpuNow()-cpuStart;}}
	}

	private boolean votingEnabled(){return voteTable!=null && (voteWindows || voteEnds);}

	private void applyVoteWindows(ArrayList<int[]> windows, int[] positions, long[] keys, int seqLen){
		for(int[] window : windows){
			final int from=window[0], to=window[1];
			if(voteTrace!=null){voteTrace.resetVote();}
			final boolean tooFew=countHits(positions, from, to)<minKmerHits;
			if(tooFew || !computeVotes(positions, keys, from, to)){
				if(voteTrace!=null){voteTrace.legacy(from, to, from, to, "retained_fallback",
					tooFew ? "TOO_FEW_SEEDS" : voteTable==null ? "NO_VOTE_TABLE"
					: voteTrace.hasWeightedVote() ? "INVALID_VOTE_SPAN" : "NO_TRAINED_SEEDS");}
				window[2]=WINDOW_FALLBACK; voteWindowFallbacks++; continue;
			}
			final int start=Tools.max(0, (int)Math.round(voteScratch[0])-voteSlack);
			final int stop=Tools.min(seqLen-1, (int)Math.round(voteScratch[1])+voteSlack);
			if(stop-start+1<minLen){
				if(voteTrace!=null){voteTrace.legacy(from, to, from, to, "retained_fallback", "SHORT_VOTE");}
				window[2]=WINDOW_FALLBACK; voteWindowFallbacks++; continue;
			}
			if(voteTrace!=null){voteTrace.legacy(from, to, start, stop, "retained_vote", "VOTE_RETAINED");}
			window[0]=start; window[1]=stop; window[2]=WINDOW_VOTED; votedWindows++;
		}
	}

	static String windowSourceName(int source){
		return source==WINDOW_VOTED ? "voted" :
			source==WINDOW_FALLBACK ? "fallback" :
			source==WINDOW_JOINED ? "joined" : "collapse";
	}
	private static int windowSource(int[] window){return window.length>2 ? window[2] : WINDOW_COLLAPSE;}

	private int applyVotedEnds(Orf orf, int[] positions, long[] keys, int from, int to, int seqLen){
		return applyVotedEnds(orf,positions,keys,from,to,seqLen,0);
	}
	private int applyVotedEnds(Orf orf, int[] positions, long[] keys, int from, int to, int seqLen,int fixedMask){
		if(!voteEnds){return 0;}
		if(!computeVotes(positions, keys, from, to)){
			if((fixedMask&1)==0){voteEndFallbackStart++;}
			if((fixedMask&2)==0){voteEndFallbackStop++;}
			return 0;
		}
		int start=orf.start, stop=orf.stop;
		final boolean useStart=(fixedMask&1)==0 && voteScratch[2]<=voteEndsMaxSd,
			useStop=(fixedMask&2)==0 && voteScratch[3]<=voteEndsMaxSd;
		if(useStart){start=(int)Math.round(voteScratch[0]);}else if((fixedMask&1)==0){voteEndFallbackStart++;}
		if(useStop){stop=(int)Math.round(voteScratch[1]);}else if((fixedMask&2)==0){voteEndFallbackStop++;}
		if(start>=0 && stop>=start && stop<seqLen){
			orf.start=start; orf.stop=stop; if(useStart){votedStarts++;} if(useStop){votedStops++;}
			return (useStart ? 1 : 0)|(useStop ? 2 : 0);
		}else{
			voteEndInvalidSpans++;
			if(useStart){voteEndFallbackStart++;}
			if(useStop){voteEndFallbackStop++;}
			return 0;
		}
	}

	/** Task 16-selected W2-D25 policy, isolated so the combiner remains swappable. */
	static double voteWeight(double sd, double distance){
		return 1.0/(Math.max(1.0, sd*sd)*(1.0+distance/25.0));
	}

	private boolean computeVotes(int[] positions, long[] keys, int from, int to){
		if(voteTable==null || positions==null || keys==null || positions.length!=keys.length){return false;}
		double leftSum=0, leftWeight=0, rightSum=0, rightWeight=0; int topLeft=0, topRight=0;
		Arrays.fill(topLeftWeights, -1); Arrays.fill(topRightWeights, -1);
		for(int i=0; i<positions.length; i++){
			final int center=positions[i]; if(center<from || center>to){continue;}
			final SeedOffsetTable.KmerInfo info=voteTable.get(keys[i]); if(info==null || !info.trained()){continue;}
			final double predLeft=center-kLong/2-info.leftOffset;
			final double predRight=center+kLong/2+info.rightOffset;
			final double wl=voteWeight(info.leftSD, info.leftOffset), wr=voteWeight(info.rightSD, info.rightOffset);
			leftSum+=predLeft*wl; leftWeight+=wl; rightSum+=predRight*wr; rightWeight+=wr;
			if(voteTrace!=null){voteTrace.contribution(predLeft, predRight);}
			topLeft=insertTop(predLeft, wl, topLeftValues, topLeftWeights, topLeft);
			topRight=insertTop(predRight, wr, topRightValues, topRightWeights, topRight);
		}
		if(!(leftWeight>0) || !(rightWeight>0)){return false;}
		voteScratch[0]=leftSum/leftWeight; voteScratch[1]=rightSum/rightWeight;
		assert(topLeft>0 && topRight>0) : shared.KillSwitch.assertDie(
			"Positive vote weights must retain at least one seed prediction per end");
		voteScratch[2]=populationSd(topLeftValues, topLeft); voteScratch[3]=populationSd(topRightValues, topRight);
		if(voteTrace!=null){
			voteTrace.weighted(voteScratch[0], voteScratch[1], leftWeight, rightWeight,
				voteScratch[2], voteScratch[3]);
		}
		return voteScratch[1]>=voteScratch[0];
	}

	private static int insertTop(double value, double weight, double[] values, double[] weights, int size){
		int pos=Math.min(size, 10); while(pos>0 && weight>weights[pos-1]){pos--;}
		if(pos<10){
			for(int j=Math.min(size,9); j>pos; j--){
				weights[j]=weights[j-1];
				values[j]=values[j-1];
			}
			weights[pos]=weight;
			values[pos]=value;
			if(size<10){size++;}
		}
		return size;
	}

	private static double populationSd(double[] values, int size){
		assert(size>0) : shared.KillSwitch.assertDie("Population SD is defined only for a nonempty retained top set");
		double mean=0,m2=0;
		for(int i=0;i<size;i++){double d=values[i]-mean;mean+=d/(i+1);m2+=d*(values[i]-mean);}
		return Math.sqrt(Math.max(0,m2/size));
	}

	private static int countHits(int[] positions, int from, int to){
		int n=0;
		for(int p:positions){if(p>=from&&p<=to){n++;}}
		return n;
	}

	static long[] subsetKeys(int[] allPositions, long[] allKeys, int[] subset){
		final long[] out=new long[subset.length]; int j=0;
		for(int i=0;i<allPositions.length&&j<subset.length;i++){
			if(allPositions[i]==subset[j]){out[j++]=allKeys[i];}
		}
		if(j!=subset.length){throw new IllegalStateException("Could not match pass-2 seed keys");}
		return out;
	}

	/*--------------------------------------------------------------*/

	private final byte[][] library;
	private final BaseGraph[] models;
	private final String[] modelNames;
	private final boolean annotate;
	private final LongHashSet kmerSet;
	private final int kLong;
	private final int minLen;
	private final int windowPad;
	private final TrnaKmerIndex kmerIndex;
	private NcrnaDdlShortlist ddlShortlist;
	private NcrnaDdlShortlist activeDdl;
	private NcrnaPairedWalk pairedWalk;
	private long pairedAlignmentFills, pairedAlignmentReuses;
	private boolean consensusPolicy;

	private static final int[] EMPTY=new int[0];
	public static final int WINDOW_COLLAPSE=0, WINDOW_VOTED=1, WINDOW_FALLBACK=2, WINDOW_JOINED=3;
	Euk18sJoinedProposals joinedProposals=null;
	SeedModelPositionTable joinedPositions=null;
	int joinedSideSupport=1;
	private SeedInsertionWindowBuilder joinedBuilder;

	//Per-family tunables not yet wired to per-family values (Noire, 2026-08-23: "start
	//with tRNA's defaults, tune per family later") -- default to TrnaCaller's measured-best
	//tRNA config. Mutable instance fields (not static): unlike windowPad/minLen/kLong, these
	//don't yet have measured per-family values, but must stay per-instance since coexisting
	//scavengers for different families will eventually need different ones.
	public int indexK=7;
	public int indexTopN=60;
	public int indexMinHitsDefault=12;
	public boolean adaptiveMinHits=true;
	public float adaptFloor=11;
	public float adaptTopFrac=0.48f;
	public float adaptQFrac=0.072f;
	public int minKmerHits=1;
	/** Opt-in gate policy; raw occurrence diagnostics and window construction are unchanged. */
	public boolean seedDistinct=false;
	/** Private scratch reused across candidate windows; absent while distinct mode is unused. */
	private LongHashSet distinctSeedKeys=null;
	private int lastSeedOccurrences=0;
	public int maxLen=Integer.MAX_VALUE;
	/** Production controls; claimed-window refresh prevents duplicate calls from stale window geometry. */
	public boolean refreshClaimedWindows=true;
	public boolean rankedModelFallback=false;
	/** -1 preserves legacy primary exits; nonnegative values affect only primary walks. */
	private int modelPatience=-1;
	private final NcrnaPatience patienceState=new NcrnaPatience();
	private NcrnaScorePatience scorePatience;
	private NcrnaNativeRescue nativeRescue;
	private NcrnaDdlShortlist rescueDdl;
	public boolean strictIndexCutoff=false;
	/** -1 preserves topN; otherwise retain every positive score within this gap. */
	public int indexScoreMargin=-1;
	public boolean trimAlignmentExtent=true;
	public int outputType=ProkObject.RNA;
	/** Explicit experiment-only permission to refine QuantumAligner endpoints when
	 * traceback trimming is disabled. Default false preserves every existing caller. */
	boolean boundaryOnRawEndpoints=false;
	/** Explicit cobalamin experiment; ordinary construction preserves existing geometry. */
	public boolean deferBoundaryReport=false;
	boolean nnCentre5Vote=false, nnCentre3Vote=false;
	float nnCutoff=0f;
	boolean nnCutoffEnabled=false;
	public SeedOffsetTable voteTable=null;
	public boolean voteWindows=false, voteEnds=false;
	public boolean voteBeforePadding=false;
	boolean preserveContainingWindows=false;
	private SeedVoteWindowBuilder voteWindowBuilder=null;
	private int fallbackCoreLength;
	public int voteSlack=60;
	float voteEndsMaxSd=5f;
	public long votedWindows=0, voteWindowFallbacks=0, votedStarts=0, votedStops=0;
	long voteEndFallbackStart=0, voteEndFallbackStop=0, voteEndInvalidSpans=0;
	private final double[] voteScratch=new double[4], topLeftValues=new double[10], topLeftWeights=new double[10];
	private final double[] topRightValues=new double[10], topRightWeights=new double[10];
	//Forward-ported from Noire's tree (2026-08-28, C3 merge): idPass/idBorderline are now
	//FINAL, set unconditionally by every constructor (0.75f/0.65f remain the fallback values
	//for the 8-arg and 15-arg delegating overloads) -- previously mutable with the same
	//defaults but never actually reassigned outside a constructor, so this is a safety
	//tightening, not a behavior change for any existing caller.
	public final float idPass;
	final float idBorderline;
	private NcrnaModelThresholds modelThresholds=null;
	private int[] mitoMinLengths=null;
	private int mitoMinimum=0;
	private boolean mitoMinimumsInitialized=false;
	private boolean mitoOriginalFirst=false;
	private MitoSsuTierPolicy mitoTierPolicy;
	private MitoSsuTierLog mitoTierLog;
	private int modelAttemptRankOffset=0;
	public void setModelThresholds(NcrnaModelThresholds thresholds){
		if(thresholds==null || !reuseConsensusAlignment && !thresholds.hasLengths()){
			throw new IllegalArgumentException("Generic verification requires a complete model profile with length metadata");
		}
		thresholds.validate(modelNames);modelThresholds=thresholds;mitoMinimumsInitialized=false;
	}
	//Forward-ported from Noire's tree (2026-08-28, C3 merge): per-family orfScore formula
	//constants -- see the 15-arg constructor's javadoc for the full rationale.
	final float scoreA;
	final float scoreB;
	public float hbmPass=0.75f;
	/** Configured before scanning; margins affect only failed-primary tmRNA rescue. */
	private float tmrnaRescueIdMargin=0f,tmrnaRescueHbmMargin=0f;
	public void setTmrnaRescueMargins(float identityMargin,float hbmMargin){
		if(!"tmrna".equals(family)){throw new IllegalArgumentException("tmRNA rescue margins require the tmRNA family");}
		validateTmrnaRescueMargins(idPass,hbmPass,identityMargin,hbmMargin);
		tmrnaRescueIdMargin=identityMargin;tmrnaRescueHbmMargin=hbmMargin;
	}
	/** Validate effective thresholds during CLI setup, not only if rescue is reached. */
	public static void validateTmrnaRescueMargins(float identity,float hbm,float identityMargin,float hbmMargin){
		//TODO: Probable bug - this effective-range guard rejects the explicit1.01
		//disabled-HBM sentinel accepted by CallGenes.parseHbmThreshold, even with
		//zero margin. The SAM-I pilot is unaffected; tmRNA policy is a separate change.
		if(!Float.isFinite(identity) || !Float.isFinite(hbm) || !Float.isFinite(identityMargin) ||
			!Float.isFinite(hbmMargin) || identity<0f || hbm<0f || identityMargin<0f || hbmMargin<0f ||
			identity+identityMargin>1f || hbm+hbmMargin>1f){
			throw new IllegalArgumentException("tmRNA effective rescue identity/HBM cutoffs must be "+
				"finite in [0,1]: "+identity+"+"+identityMargin+", "+hbm+"+"+hbmMargin);
		}
	}
	public int quantumThresh=120;
	int nearbyPad=200;
	public float collapseFrac=0.9f;
	int trimExt=10;
	public boolean scavengePass2=true;
	public boolean reuseConsensusAlignment=false;
	int quantumCapMultiplier=1;
	public boolean pacBioConsensusAlignment=false;
	public boolean pacBioRolling=false;
	align2.PacBioScoreParameters pacBioCosts=align2.PacBioScoreParameters.DEFAULT;
	private Euk18sPacBioAligner pacBioAligner;
	boolean modelEndClipping=false;
	public boolean modelClipRescue=false;
	/** Explicit physical-edge-only retry; zero leaves legacy behavior intact. */
	public int physicalEdgeMinLen=0;
	/** Zero is the exact historical path; positive values pad only rejected collapsed clusters. */
	public int collapsedWindowPad=0;
	/** Historical field name: explicit16S/23S failed physical-edge floor; zero disables it. */
	public int prok16sPartialMinLen=0;
	/** -1 preserves the per-model pass cutoff; Quantum never consumes this override. */
	public float modelClipRescueId=-1f;
	private boolean suppressRejectedWindow=false;
	private EndClippedAligner endClippedAligner;
	/** Zero evidence at non-N identity .54; N stays neutral. Prevent chance extensions winning on length.
	 * The physical-edge policy applies this same objective to every family and end;
	 * disabling it preserves the historical 1/-1 partial and local alignments. */
	public static final int EDGE_MATCH_REWARD=46, EDGE_NONMATCH_PENALTY=54;
	/** Bounded physical-rescue candidate: observed identity must clear random by .06.
	 * Existing family pass/HBM gates still apply above this floor; legacy policy is unchanged. */
	public static final float EDGE_IDENTITY_FLOOR=.60f;
	private static final idaligner.ContigEdgeAlignment.TraceAlignment SELECTED_REFINEMENT=(model, candidate, stats)->
		NcrnaAlignmentWork.quantumTrace(model, candidate, stats, model.length, 1);
	/** Explicit family identity (e.g. "s18", "r58", "lsu"), set post-construction by
	 * GeneCaller.makeRnas() from NcrnaFamily.name -- mirrors the existing hbmPass/
	 * collapseFrac post-construction assignment pattern above. Propagated onto every
	 * generic ncRNA Orf this scavenger creates (Ganyu/Qiqi design, 2026-09-17). */
	public String family;
	NcrnaCdsOverlapPolicy cdsOverlapPolicy=NcrnaCdsOverlapPolicy.NONE;
	public CmRnaVerifier cmVerifier;

	private long alignmentCount=0;
	private NcrnaAlignmentCache alignmentCache;
	private AlignmentStats selectedRescueStats;
	private long mitoLengthSkips=0,mitoAlignmentCount=0,original16sAlignmentCount=0;
	private long modelLengthChecks=0, modelLengthSkips=0, modelSpanRejects=0;
	private final int[] lengthPositions=new int[2];
	/** Default-off shared experiment scratch; ordinary workers allocate none. */
	private boolean matchedBaseWinner=false;
	private int matchedWinnerRule=NcrnaMatchedBaseWinner.MATCHES;
	private double matchedWinnerOffset=0.54;
	private int[] matchedPositions;
	private int matchedQueryLength;
	private long alignmentCpuNanos=0, shortlistCpuNanos=0, hbmCpuNanos=0;
	private long alignedBases=0, hbmScoreCalls=0, hbmBasesScored=0;
	private long kmerHitCount=0, windowCount=0, windowBases=0;
	private NcrnaOverlapWindowBuilder.Caps keyBounds;
	private NcrnaOverlapWindowBuilder keyWindowBuilder;
	private long boundaryNanos=0;

	//C3 boundary-precision-NN resources (G11, 2026-08-28) -- boundary5Net==null (this
	//instance's default unless the full constructor is used with real templates) means OFF,
	//structurally: refineBoundaryNN is never called (see trimToAlignmentExtent's pre-call
	//guard) and these fields are never read. Per-instance CLONES of the family's shared
	//read-only templates (thread safety -- see the full constructor's javadoc).
	private final CellNet boundary5Net, boundary3Net;
	private final TrnaBoundaryFeatures.NinemerTable boundaryStartTable, boundaryStopTable;
	private CellNet[] boundaryNetsByModel=null;
	private TrnaBoundaryFeatures.NinemerTable[] boundaryStartTablesByModel=null, boundaryStopTablesByModel=null;
	private final int boundaryStartInside, boundaryStartOutside, boundaryStopInside, boundaryStopOutside;
	private final float boundaryMeanLen;
	private final int[] boundaryStartOffsets, boundaryStopOffsets;
	private final float boundaryMarginStart, boundaryMarginStop;
	/** Set with family controls before calling; omitted selection retains legacy confidence. */
	boolean boundarySharedConfidence=false;
	int boundaryFeatureVersion=NcrnaBoundaryScorer.FEATURES_V1;
	NcrnaBoundaryFuzzConstants boundaryFuzzConstants=null;

	//Boundary-NN instrumentation (Citan/Brian, 2026-08-28) -- opt-in, off by default. A setter
	//rather than another constructor param: NcrnaScavenger already has 3 overloaded
	//constructors with 8-16 params each; threading one more opt-in field through all of them
	//would touch every call site (CallGenes/NcrnaFamily/GeneCaller) for a feature that's off in
	//every production run. Null-checked once per ACCEPTED locus only (see
	//trimToAlignmentExtent) -- not the per-candidate-window hot path, so this costs nothing on
	//the scan loop either way.
	private NcrnaBoundaryInstrumentSink instrumentSink=null;
	private IdentityHashMap<Orf,InstrumentationCapture> pendingInstrumentation=null;
	private BoundaryScoreSink boundaryScoreSink=null;
	private NcrnaBoundaryTrace.Family boundaryTrace=null;
	private RrnaEndpointCallerFeatures rrnaEndpointFeatures=null;
	/** Worker-confined; the family's factory supplies a separate instance. */
	private NcrnaBoundaryRefiner boundaryRefiner=null;
	private boolean refineCustomBoundary=true;
	private NcrnaCandidateAcceptance candidateAcceptance;
	private NcrnaAcceptanceAlignments candidateAlignments;
	private int[] candidateAlignmentHint;
	private static final int[] EMPTY_ACCEPTANCE_HINT=new int[7];

	/** Explicit merged ordinary-clan experiment only. Other verifier, rescue and
	 * cache policies retain their existing independent lifetimes. */
	final NcrnaAcceptanceAlignments enableAcceptanceAlignments(){
		if(candidateAlignments!=null || alignmentCount!=0 || windowCount!=0 || !(this instanceof NcrnaClanScavenger)
			|| !"cobalamin_clan".equals(family) || !consensusPolicy || pairedWalk!=null || nativeRescue!=null
			|| ddlShortlist==null || !ddlShortlist.orderOnly() || !ddlShortlist.ddlOnly()
			|| alignmentCache!=null || reuseConsensusAlignment || mappingOracleExhaustive || cmVerifier!=null
			|| modelEndClipping || modelClipRescue || pacBioConsensusAlignment || hasJoinedRoute()
			|| scorePatience==null || !matchedBaseWinner || matchedWinnerRule!=NcrnaMatchedBaseWinner.MODEL_SCORE
			|| matchedWinnerOffset!=.58 || matchedPositions==null){
			throw new IllegalStateException("Acceptance alignment reuse needs a fresh ordinary merged clan with its existing model-score walk and no competing cache/rescue route");
		}
		candidateAlignments=new NcrnaAcceptanceAlignments(library.length);
		candidateAlignmentHint=new int[7];
		return candidateAlignments;
	}

	/** Retain actual primary evidence, including invalid measurements. Missing
	 * genomic coordinates stay explicitly absent rather than becoming an anchor. */
	private void rememberAcceptanceAlignment(final int model, final byte[] query, final float identity,
			final int start, final int stop, final boolean spanValid, final int[] outgoingHint){
		assert(candidateAlignments!=null && candidateAlignments.query()==query)
			: shared.KillSwitch.assertDie("Primary reuse must belong to the exact still-active query, not the refined candidate span");
		final boolean bounded=start>=0 && stop>=start && stop<query.length;
		assert(!spanValid || bounded)
			: shared.KillSwitch.assertDie("A span-valid primary result must have real genomic-query coordinates before another member can use it");
		candidateAlignments.recordAligned(model, identity, bounded ? start : -1, bounded ? stop : -1, spanValid, outgoingHint);
	}

	/** Only missing ordinary pairs are measured. Native winner, patience and
	 * rescue observers are untouched; actual kernel work still enters its scope. */
	final void measureAcceptanceModel(final int model){
		assert(candidateAlignments!=null && candidateAlignments.active()
			&& candidateAlignments.state(model)==NcrnaAcceptanceAlignments.UNVISITED)
			: shared.KillSwitch.assertDie("Continuation may request only an unvisited model in the active primary-query cache");
		final byte[] query=candidateAlignments.query();
		if(!modelLengthFeasible(model, query.length)){
			candidateAlignments.recordLengthRejected(model);
			return;
		}
		candidateAlignments.restoreHint(candidateAlignmentHint);
		final long begin=NcrnaCpuProfile.cpuNow();
		final boolean quantum=candidateAlignments.quantum();
		final boolean modelQuery=quantum || query.length>library[model].length;
		final float identity=quantum ? NcrnaAlignmentWork.quantum(library[model], query, candidateAlignmentHint, library[model].length)
			: NcrnaAlignmentWork.scrabble(modelQuery ? library[model] : query,
				modelQuery ? query : library[model], candidateAlignmentHint, library[model].length);
		alignmentTimed(begin);
		alignmentCount++;
		alignedBases+=query.length;
		final int start=modelQuery ? candidateAlignmentHint[0] : 0;
		final int stop=modelQuery ? candidateAlignmentHint[1] : query.length-1;
		final boolean spanValid=quantum ? quantumPrimarySpanAllowed(model, stop-start+1)
			: modelAlignedSpanAllowed(model, stop-start+1);
		rememberAcceptanceAlignment(model, query, identity, start, stop, spanValid, candidateAlignmentHint);
	}

	/** Explicit clan experiment only; native pass gates still govern ranking and
	 * patience. Install once, before any alignment or candidate has been produced. */
	public void setCandidateAcceptance(final NcrnaCandidateAcceptance acceptance){
		if(candidateAcceptance!=null || acceptance==null || alignmentCount!=0 || windowCount!=0
			|| !(this instanceof NcrnaClanScavenger) || reuseConsensusAlignment || cmVerifier!=null
			|| !Float.isFinite(acceptance.floor()) || acceptance.floor()<0 || acceptance.floor()>1){
			throw new IllegalArgumentException("Candidate acceptance requires a fresh ordinary clan worker and a finite nonnegative identity floor; zero retains native admission");
		}
		for(int model=0; model<library.length; model++){
			if(acceptance.floor()>modelBorderline(model)){
				throw new IllegalArgumentException("A lower-floor acceptance experiment cannot silently raise an existing model's admission gate: "+model);
			}
		}
		candidateAcceptance=acceptance;
	}
	/** Borrowed only by the same worker's acceptance stage after its native ends. */
	CobalaminCmEndpointRefiner cmEndpointRefiner(){
		return boundaryRefiner instanceof CobalaminCmEndpointRefiner ? (CobalaminCmEndpointRefiner)boundaryRefiner : null;
	}
	public NcrnaBoundaryTrace.Family candidateTrace(final int model){return boundaryTrace;}
	/** Independent primitive index per scavenger, replaced at every contig. */
	private NcrnaCdsStopConstraint cdsStopConstraint=null;

	public void setCdsStopConstraint(final NcrnaCdsStopConstraint constraint){
		if(constraint==null){throw new IllegalArgumentException("Enabled CDS constraint requires worker-owned state");}
		cdsStopConstraint=constraint;
	}

	/** Called before strand flipping and before any RNA candidate is generated. */
	public void prepareCdsStopConstraint(final ArrayList<Orf>[] candidates, final int length){
		if(cdsStopConstraint!=null){cdsStopConstraint.prepare(candidates, length);}
	}

	/** A selected trace-aware endpoint method also runs without annotation text. */
	protected boolean tracedBoundary(){
		return refineCustomBoundary && boundaryRefiner!=null && boundaryRefiner.needsAlignmentTrace();
	}
	/** Keep the worker's covariance scorer available for candidate acceptance. */
	void disableCustomBoundaryRefinement(){refineCustomBoundary=false;}
	/** Read scalar endpoint counters only after the caller worker has joined. */
	long[] cmEndpointCounters(){
		return boundaryRefiner instanceof CobalaminCmEndpointRefiner ? ((CobalaminCmEndpointRefiner)boundaryRefiner).counters : null;
	}
	/** Installs an explicitly configured refiner before this worker starts calling. */
	public void setBoundaryRefiner(final NcrnaBoundaryRefiner refiner){
		if(refiner==null){throw new IllegalArgumentException("An enabled boundary factory must return a worker-owned refiner");}
		if(refiner.afterAlignmentTrim() && (rrnaEndpointFeatures!=null || boundaryNetsByModel!=null
				|| boundary5Net!=null || boundary3Net!=null || voteEnds || nnCentre5Vote || nnCentre3Vote
				|| cdsStopConstraint!=null)){
			throw new IllegalArgumentException("Post-trim custom refinement cannot also install legacy endpoint nets, votes or a CDS-stop constraint");
		}
		boundaryRefiner=refiner;
	}
	public void setRrnaEndpointFeatures(RrnaEndpointCallerFeatures.Resources resources,RrnaEndpointCallerFeatures.Sink sink){
		if(boundaryRefiner!=null && boundaryRefiner.afterAlignmentTrim()){
			throw new IllegalArgumentException("Post-trim custom refinement cannot also install resource-sized rRNA endpoint processing");
		}
		if(resources==null || !Arrays.equals(modelNames,resources.names) || library.length!=resources.refs.length){throw new IllegalArgumentException("Endpoint feature library must match the caller model order");}
		for(int i=0;i<library.length;i++){if(!Arrays.equals(library[i],resources.refs[i])){throw new IllegalArgumentException("Endpoint consensus bases differ from caller model "+i);}}
		if(!family.equals(resources.family) || !reuseConsensusAlignment || trimAlignmentExtent || ((voteEnds || voteWindows) && voteTable==null)
				|| boundaryNetsByModel!=null || boundary5Net!=null || boundary3Net!=null){
			throw new IllegalArgumentException("Family-matched endpoint processing requires reused Quantum "+
				"alignment, optional bound votes, and no legacy endpoint net");
		}
		rrnaEndpointFeatures=new RrnaEndpointCallerFeatures(resources,sink);
	}
	/** Test-visible caller seam; no work or validation occurs while observation is off. */
	public void captureRrnaEndpointFeatures(Orf orf,byte[] bases,int model){
		captureRrnaEndpointFeatures(orf,bases,model,-1f);
	}
	public void captureRrnaEndpointFeatures(Orf orf,byte[] bases,int model,float acceptedIdentity){
		if(rrnaEndpointFeatures==null){return;}
		initializeMitoMinimums();
		captureRrnaEndpointFeatures(orf,bases,model,acceptedIdentity,0,alignmentMinLength(null,false,model));
	}
	private void captureRrnaEndpointFeatures(Orf orf,byte[] bases,int model,float acceptedIdentity,
			int fixedMask,int minimumLength){
		if(rrnaEndpointFeatures==null){return;}
		final long start=System.nanoTime(),rawLength=orf.stop-orf.start+1L;
		try{
			rrnaEndpointFeatures.capture(orf,bases,model,contigGC(bases),minimumLength,maxLen,
				acceptedIdentity,fixedMask);
			if(!rrnaEndpointFeatures.resources.acceptedVerifierIdentity){
				alignmentCount++;
				alignedBases+=rawLength;
			}
		}catch(RuntimeException | AssertionError e){
			shared.KillSwitch.assertDie("Endpoint inference/observation failed on caller worker: "+e);
			throw e;
		}
		finally{boundaryNanos+=System.nanoTime()-start;}
	}

	private boolean modelClipRescueIdSet(){
		if(modelClipRescueId==-1f){return false;}
		if(!Float.isFinite(modelClipRescueId) || modelClipRescueId<0 || modelClipRescueId>1){
			throw new IllegalStateException("Clipped-rescue identity override must be -1 or finite in [0,1]: "
				+family+"="+modelClipRescueId);
		}
		return true;
	}

	//B4 seed-trigger/workload instrumentation (Citan/G11, 2026-08-29) -- opt-in, off by default,
	//same cost model as instrumentSink above (single null-check per call site, zero cost when
	//off). Separate field from instrumentSink: different question (workload/gate-metric capture
	//on EVERY scanned strand and EVERY scheduled window, vs accepted-locus-only boundary state),
	//different consumer (a B4/B5 family evaluator driver, not boundary-NN training).
	private NcrnaWorkloadInstrumentSink workloadSink=null;
	private NcrnaWindowCaptureSink windowCaptureSink=null;
	/** Observes the ordinary post-seed/pre-shortlist path. Joined and alternate
	 * verifiers have different candidate/span contracts and remain excluded. */
	public void setWindowCaptureSink(final NcrnaWindowCaptureSink sink){
		if(sink!=null){
			final boolean legacy="cobalamin_rf00174".equals(family) || "cobalamin_clan".equals(family);
			final NcrnaFamilyRegistry.Entry registered=legacy ? null : NcrnaFamilyRegistry.get(family);
			final boolean generic=registered!=null && registered.boundary!=null && !registered.boundary.trna
				&& !NcrnaFamilyRegistry.isCobalamin(family);
			if(!(legacy || generic) || hasJoinedRoute() || cmVerifier!=null || pacBioConsensusAlignment || mitoOriginalFirst){
				throw new IllegalArgumentException("Window capture requires an ordinary registered family without joined, alternate or external CM verification");
			}
		}
		windowCaptureSink=sink;
	}
	private NcrnaModelAttemptInstrumentSink modelAttemptSink=null;
	private Euk18sAttemptLog attemptLog=null;
	public void setAttemptLog(Euk18sAttemptLog sink){
		if(sink!=null && (!Euk18sRuntimeConfig.FAMILY.equals(family) || indexK!=9 || kmerIndex==null
			|| !reuseConsensusAlignment || !pacBioConsensusAlignment || models!=null || cmVerifier!=null
			|| modelNames==null || modelNames.length!=library.length || library.length<2)){
			throw new IllegalArgumentException("Attempt logger requires the multi-model K9, reused PacBio 18S "+
				"path without HBM/CM");
		}
		attemptLog=sink;
	}
	private NcrnaStageDiagSink diagSink=null;
	/** Current verifier phase's available WINDOW results; never inferred from zero. */
	private int diagMeasured=0;
	private String diagFamily=null;
	private boolean mappingOracleExhaustive=false;

	public void setStageDiagSink(NcrnaStageDiagSink sink,String familyName){diagSink=sink;diagFamily=familyName;}
	/** Independent generated-window observer; null leaves the scientific path unchanged. */
	public void setVoteDiagSink(NcrnaVoteDiagSink sink, String familyName){voteDiagSink=sink;voteDiagFamily=familyName;}
	private NcrnaVoteDiagSink voteDiagSink;
	private String voteDiagFamily;
	private NcrnaVoteDiagnostics voteTrace;
	/** Calibration-only exhaustive verifier arm: bypass mapping filters and early exits,
	 * retaining seed/window/identity/HBM gates. Model traversal is library order, not rank. */
	public void setMappingOracleExhaustive(boolean value){mappingOracleExhaustive=value;}

	/** Arms (or disarms, via null) B4 workload instrumentation capture. Package-visible: only an
	 * evaluation driver in this package should call this, mirroring setInstrumentSink's scoping
	 * rationale (never wired to a production CallGenes flag without an explicit opt-in gate). No
	 * arm-time validation needed here (unlike setInstrumentSink's modelNames-length assert) --
	 * seedHits/scheduledWindow never index into modelNames, so there is no equivalent silent-skip
	 * hazard to guard against at arm time. */
	public void setWorkloadSink(NcrnaWorkloadInstrumentSink sink){workloadSink=sink;}
	public void setModelAttemptSink(NcrnaModelAttemptInstrumentSink sink){
		if(sink!=null && kmerIndex==null && (ddlShortlist==null || !ddlShortlist.selected())){
			throw new IllegalArgumentException("Install the ranking source before observing model attempts; sketch-only native support is NA");
		}
		modelAttemptSink=sink;
		if(ddlShortlist!=null){ddlShortlist.setModelAttemptSink(sink);}
	}
	void setBoundaryScoreSink(BoundaryScoreSink sink){boundaryScoreSink=sink;}

	/** Development-only endpoint-sweep evidence, two rows per refined locus. */
	interface BoundaryScoreSink{
		void scored(String contig, int strand, int model, int anchorStart, int anchorStop,
			int startOffset, int stopOffset, int startSitesScored, int stopSitesScored,
			float startChosenScore, float stopChosenScore,
			int startRadius, int stopRadius, boolean startVotedAnchor, boolean stopVotedAnchor);
	}

	/** Arms (or disarms, via null) boundary-NN instrumentation capture. Package-visible: only
	 * an instrumentation driver in this package should call this, never production CallGenes
	 * flag plumbing without an explicit opt-in flag gating it. */
	/** Fail-loud arming, per Citan (2026-08-28): all 3 accepted branches in alignWindow call
	 * trimToAlignmentExtent only inside {@code if(annotate && modelNames!=null && bestModel<
	 * modelNames.length)} -- if modelNames were null or shorter than library, an accepted locus
	 * would silently skip trim AND capture entirely, undercounting the accepted denominator
	 * again, exactly the class of bug just fixed for the trim-guard case. Validating at ARM time
	 * (not silently at run time) guarantees that once instrumentation is successfully armed,
	 * every accepted bestModel is GUARANTEED to be a valid modelNames index, so this specific
	 * gate can never again be the reason a capture is skipped. A plain assert (not
	 * KillSwitch.assertDie): this runs on the single calling thread that builds and arms an
	 * instrumentation driver, never a producer/consumer worker thread, so an AssertionError here
	 * cannot leave anything else silently hung -- the textbook case for a plain assert per the
	 * assertions skill. Sink-off (sink==null) never runs this check -- zero change to production
	 * arming behavior (there is none) or cost. */
	public void setInstrumentSink(NcrnaBoundaryInstrumentSink sink){
		if(sink!=null){
			assert(modelNames!=null && modelNames.length==library.length) : "Cannot arm boundary-NN "
				+"instrumentation: modelNames is "+(modelNames==null ? "null" : "length "+modelNames.length)
				+" but library has "+(library==null ? "null" : ""+library.length)+" models -- they must be "
				+"non-null and equal length, or alignWindow's annotate/modelNames guard would silently skip "
				+"trim+capture for some accepted loci (NcrnaScavenger.java, the 3 trimToAlignmentExtent call "
				+"sites), undercounting the accepted denominator just like the trim-guard bug this replaces.";
		}
		instrumentSink=sink;
		pendingInstrumentation=(sink==null ? null : new IdentityHashMap<Orf,InstrumentationCapture>());
	}

	/** Installs a worker-owned trace after ordinary family controls/refiner construction. */
	public void setBoundaryTrace(final NcrnaBoundaryTrace.Family trace){
		if(boundaryRefiner!=null){boundaryRefiner.setBoundaryTrace(trace!=null && trace.invocationsOnly() ? null : trace);}
		if(boundaryRefiner!=null){boundaryRefiner.setProposalTrace(trace);}
		boundaryTrace=trace;
	}

	private static final class InstrumentationCapture{
		InstrumentationCapture(String c,int s,int m,int ws,int we,int ps,int pe,byte[] w,int wo,
				boolean t,boolean n,int source,float id,int al){
			contig=c;strand=s;model=m;wStart=ws;wStop=we;postStart=ps;postStop=pe;window=w;
			windowOffset=wo;trimSucceeded=t;nnInvoked=n;windowSource=source;identity=id;alignedLength=al;
		}
		final String contig;
		final int strand,model,wStart,wStop,postStart,postStop,windowOffset,windowSource,alignedLength;
		final byte[] window;
		final boolean trimSucceeded,nnInvoked;
		final float identity;
	}

	/** Padding beyond the post-trim [start,stop] captured into the instrumentation window copy
	 * -- must cover both the family-configured boundary candidate arrays and the enrichment profile's own local
	 * +-2 radius plus the widest currently-staged k-mer window (k=11, srp_small) -- 4(sweep)+
	 * 2(local radius)+11(k)=17 is the true minimum reach past the boundary; 30 leaves real
	 * margin without meaningfully growing the copy. */
	static final int INSTRUMENT_CAPTURE_PAD=30;
}
