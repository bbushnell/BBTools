package prok;

import consensus.BaseGraph;
import map.LongHashSet;
import ml.CellNet;

/**
 * One conserved-ncRNA family's loaded resources + per-family scavenger config,
 * as a shared (read-only after loading), family-agnostic bundle. Populated by
 * CallGenes.loadNcrnaResources(); consumed by GeneCaller, which builds one
 * NcrnaScavenger per bundle per instance (mirroring TrnaCaller's per-instance
 * construction -- NcrnaScavenger's TrnaKmerIndex is per-thread-mutable, so the
 * bundle itself is shared but each GeneCaller instance gets its own scavenger).
 *
 * <p>Two bundles may share the same kmerSet/kLong (e.g. srp_small and
 * srp_large both seed from one combined srp_17mers.fa, per Noire, 2026-08-23:
 * "mixing 120bp and 300bp sequences in one consensus doesn't hold together"
 * -- so the CONSENSUS libraries are separate, but the conserved-kmer SEED set
 * is shared across both size classes).
 * @author Neptune
 */
public class NcrnaFamily {

	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				7, 60, true, 11f, 0.48f, 0.072f, 12);
	}

	/** Forward-ported from Noire's ncRNA-family-loading tree (2026-08-28, C3 merge): scoreA/
	 * scoreB/idPass/idBorderline replace the flat bestId*100 orfScore with a per-family-tuned
	 * scoreA+scoreB*orfLen*bestId*bestId formula in NcrnaScavenger.alignWindow -- Noire's #1
	 * recall lever (+11.5pp rnasep, per her findings). Defaults here (0f,20f,0.75f,0.65f)
	 * reproduce the OLD flat bestId*100-equivalent shape only in the trivial sense that no
	 * caller in this tree constructs a family via this delegation path with real ncRNA data
	 * yet -- callers that DO load real families must pass real per-family values (see
	 * CallGenes.loadNcrnaResources). Does NOT touch TrnaCaller's tRNA orfScore (bestId*100,
	 * unrelated, untouched) -- this formula is NcrnaScavenger-only. */
	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				0f, 20f, 0.75f, 0.65f);
	}

	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_,
				null, null, null, null, -1, -1, -1, -1, 0f);
	}

	/** Full constructor, adding C3's boundary-precision-NN resources (Noire's spec,
	 * plans/c3_ncrnaboundaryscorer_spec.md; G11, 2026-08-28). OFF-by-default is
	 * STRUCTURAL, not a separate boolean on this class: boundary5NetTemplate==null means
	 * off -- every shorter constructor above delegates here with all-null/sentinel
	 * boundary args, so a family built any other way than this exact overload has boundary
	 * refinement permanently off. NcrnaScavenger checks boundary5NetTemplate!=null (not a
	 * flag on this class) before ever cloning a net or calling refineBoundaries -- see its
	 * constructor and trimToAlignmentExtent. meanLen is REQUIRED whenever a net is given
	 * (asserted in NcrnaScavenger's constructor) -- families differ hugely in length
	 * (rnasep ~380bp vs srp_small ~95bp), so there is no safe shared default. */
	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			CellNet boundary5NetTemplate_, CellNet boundary3NetTemplate_,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_, 0.75f, 0.9f,
				boundary5NetTemplate_, boundary3NetTemplate_, boundaryStartTable_, boundaryStopTable_,
				boundaryStartInside_, boundaryStartOutside_, boundaryStopInside_, boundaryStopOutside_, boundaryMeanLen_);
	}

	/** Full family configuration, including the exact boundary candidates used by both
	 * vector generation and inference. Arrays are validated and cloned so family bundles
	 * remain read-only after loading. */
	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			float hbmPass_, float collapseFrac_,
			CellNet boundary5NetTemplate_, CellNet boundary3NetTemplate_,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_, int[] boundaryStartOffsets_, int[] boundaryStopOffsets_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_, hbmPass_, collapseFrac_,
				boundary5NetTemplate_, boundary3NetTemplate_, boundaryStartTable_, boundaryStopTable_,
				boundaryStartInside_, boundaryStartOutside_, boundaryStopInside_, boundaryStopOutside_,
				boundaryMeanLen_, boundaryStartOffsets_, boundaryStopOffsets_, 0f, 0f);
	}

	/** Full family configuration with family-scoped boundary confidence margins. */
	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			float hbmPass_, float collapseFrac_,
			CellNet boundary5NetTemplate_, CellNet boundary3NetTemplate_,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_, int[] boundaryStartOffsets_, int[] boundaryStopOffsets_,
			float boundaryMarginStart_, float boundaryMarginStop_){
		if(!Float.isFinite(boundaryMarginStart_) || boundaryMarginStart_<0f ||
				!Float.isFinite(boundaryMarginStop_) || boundaryMarginStop_<0f){
			throw new IllegalArgumentException("ncRNA boundary margins must be finite and >=0: "
				+boundaryMarginStart_+", "+boundaryMarginStop_);
		}
		name=name_;
		library=library_;
		models=models_;
		modelNames=modelNames_;
		kmerSet=kmerSet_;
		kLong=kLong_;
		minLen=minLen_;
		windowPad=windowPad_;
		indexK=indexK_;
		indexTopN=indexTopN_;
		adaptive=adaptive_;
		adaptFloor=adaptFloor_;
		adaptTopFrac=adaptTopFrac_;
		adaptQFrac=adaptQFrac_;
		fixedMinHits=fixedMinHits_;
		scoreA=scoreA_;
		scoreB=scoreB_;
		idPass=idPass_;
		idBorderline=idBorderline_;
		hbmPass=hbmPass_;
		collapseFrac=collapseFrac_;
		boundary5NetTemplate=boundary5NetTemplate_;
		boundary3NetTemplate=boundary3NetTemplate_;
		boundaryStartTable=boundaryStartTable_;
		boundaryStopTable=boundaryStopTable_;
		boundaryStartInside=boundaryStartInside_;
		boundaryStartOutside=boundaryStartOutside_;
		boundaryStopInside=boundaryStopInside_;
		boundaryStopOutside=boundaryStopOutside_;
		boundaryMeanLen=boundaryMeanLen_;
		boundaryStartOffsets=validatedOffsets(boundaryStartOffsets_, "start");
		boundaryStopOffsets=validatedOffsets(boundaryStopOffsets_, "stop");
		boundaryMarginStart=boundaryMarginStart_;
		boundaryMarginStop=boundaryMarginStop_;
	}

	/** Full family configuration including the two remaining alignment/candidate tunables. */
	public NcrnaFamily(String name_, byte[][] library_, BaseGraph[] models_, String[] modelNames_,
			LongHashSet kmerSet_, int kLong_, int minLen_, int windowPad_,
			int indexK_, int indexTopN_, boolean adaptive_,
			float adaptFloor_, float adaptTopFrac_, float adaptQFrac_, int fixedMinHits_,
			float scoreA_, float scoreB_, float idPass_, float idBorderline_,
			float hbmPass_, float collapseFrac_,
			CellNet boundary5NetTemplate_, CellNet boundary3NetTemplate_,
			TrnaBoundaryFeatures.NinemerTable boundaryStartTable_, TrnaBoundaryFeatures.NinemerTable boundaryStopTable_,
			int boundaryStartInside_, int boundaryStartOutside_, int boundaryStopInside_, int boundaryStopOutside_,
			float boundaryMeanLen_){
		this(name_, library_, models_, modelNames_, kmerSet_, kLong_, minLen_, windowPad_,
				indexK_, indexTopN_, adaptive_, adaptFloor_, adaptTopFrac_, adaptQFrac_, fixedMinHits_,
				scoreA_, scoreB_, idPass_, idBorderline_, hbmPass_, collapseFrac_,
				boundary5NetTemplate_, boundary3NetTemplate_, boundaryStartTable_, boundaryStopTable_,
				boundaryStartInside_, boundaryStartOutside_, boundaryStopInside_, boundaryStopOutside_, boundaryMeanLen_,
				LEGACY_START_OFFSETS, LEGACY_STOP_OFFSETS);
	}

	private static int[] validatedOffsets(int[] offsets, String label){
		if(offsets==null || offsets.length<1){throw new IllegalArgumentException("Empty ncRNA boundary "+label+" offsets");}
		final int[] copy=offsets.clone();
		boolean hasZero=false;
		for(int i=0; i<copy.length; i++){
			if(copy[i]==0){hasZero=true;}
			if(i>0 && copy[i]<=copy[i-1]){throw new IllegalArgumentException(
				"ncRNA boundary "+label+" offsets must be strictly increasing: "+java.util.Arrays.toString(copy));}
		}
		if(!hasZero){throw new IllegalArgumentException("ncRNA boundary "+label+" offsets must include 0: "
			+java.util.Arrays.toString(copy));}
		return copy;
	}

	public static final int[] LEGACY_START_OFFSETS={-3,-2,-1,0,1,2};
	/** Explicit experimental feature observation. Null resources in every ordinary
	 * constructor keep this path off; real endpoint refinement is a separate step. */
	public void setRrnaEndpointFeatures(RrnaPositionalKmerTable.Table[] five,
			RrnaPositionalKmerTable.Table[] three,RrnaEndpointCallerFeatures.Sink sink){
		if(sink==null){throw new IllegalArgumentException("Explicit family feature consumer required");}
		rrnaEndpointFeatures=new RrnaEndpointCallerFeatures.Resources(name,modelNames,library,five,three);
		rrnaEndpointFeatureSink=sink;
	}
	public RrnaEndpointCallerFeatures.Resources rrnaEndpointFeatures=null;
	/** Explicit default-off inference bundle; ordinary construction never loads it. */
	public void setRrnaEndpointInference(RrnaEndpointCallerFeatures.Resources resources,
			RrnaEndpointCallerFeatures.Sink sink){
		if(resources==null || !name.equals(resources.family) || resources.fiveNets==null){
			throw new IllegalArgumentException("Explicit family-matched endpoint networks required");
		}
		rrnaEndpointFeatures=resources;rrnaEndpointFeatureSink=sink;
	}
	public RrnaEndpointCallerFeatures.Sink rrnaEndpointFeatureSink=null;
	/** Optional read-only factory; install before workers start. Null keeps the
	 * ordinary boundary path and creates no refiner or inference state. */
	public NcrnaBoundaryRefiner.Factory boundaryRefinerFactory=null;
	/** Immutable per-key resources, resolved once before any worker is created. Null keeps legacy windows. */
	public NcrnaOverlapWindowBuilder.Caps keyBounds=null;
	/** Shared immutable optional ranking data; null retains the native mapper. */
	public NcrnaDdlFamilyPolicy ddlPolicy=null;
	/** Optional pre-path CDS context for constrained stop searches; install before
	 * workers start. Null leaves every ordinary family unchanged. */
	public NcrnaCdsStopConstraint.Factory cdsStopConstraintFactory=null;
	/** Per-family permission installed at load time, before callers share this bundle. */
	NcrnaCdsOverlapPolicy cdsOverlapPolicy=NcrnaCdsOverlapPolicy.NONE;
	public static final int[] LEGACY_STOP_OFFSETS={-4,-3,-2,-1,0,1};

	public final String name;
	public final byte[][] library;
	public final BaseGraph[] models;
	public final String[] modelNames;
	public final LongHashSet kmerSet;
	public final int kLong;
	public final int minLen;
	public final int windowPad;

	public final int indexK;
	public final int indexTopN;
	public final boolean adaptive;
	public final float adaptFloor;
	public final float adaptTopFrac;
	public final float adaptQFrac;
	public final int fixedMinHits;
	/** Primary-model stagnation count, installed before workers. -1 keeps legacy
	 * exits, MAX visits every shortlisted model; rescue stopping stays unchanged. */
	public int modelPatience=-1;

	/** Forward-ported from Noire's tree (2026-08-28) -- see the 15-arg constructor's javadoc. */
	public final float scoreA;
	public final float scoreB;
	public final float idPass;
	public final float idBorderline;
	/** Optional immutable model-name-bound overrides; null retains family scalars. */
	public NcrnaModelThresholds modelThresholds=null;
	public final float hbmPass;
	public final float collapseFrac;

	/** C3 boundary-precision-NN resources (G11, 2026-08-28) -- null/-1/0f (this class' default
	 * for every constructor except the full one) means OFF. Read-only shared templates; each
	 * NcrnaScavenger instance clones its own net copies (thread safety), mirroring
	 * TrnaCaller's BOUNDARY_5_NET_TEMPLATE/BOUNDARY_3_NET_TEMPLATE pattern. */
	public final CellNet boundary5NetTemplate;
	public final CellNet boundary3NetTemplate;
	public final TrnaBoundaryFeatures.NinemerTable boundaryStartTable;
	public final TrnaBoundaryFeatures.NinemerTable boundaryStopTable;
	public final int boundaryStartInside;
	public final int boundaryStartOutside;
	public final int boundaryStopInside;
	public final int boundaryStopOutside;
	public final float boundaryMeanLen;
	public final int[] boundaryStartOffsets;
	public final int[] boundaryStopOffsets;
	public final float boundaryMarginStart;
	public final float boundaryMarginStop;
	/** Opt-in runner-up gate; false preserves the historical scalar margin rule. */
	public boolean boundarySharedConfidence=false;
	public SeedOffsetTable voteTable=null;
	public boolean voteWindows=false, voteEnds=false;
	/** Experimental window grouping on unpadded seed predictions; false preserves legacy geometry. */
	public boolean voteBeforePadding=false;
	/** Opt-in containment correction; a clipped subset cannot shrink its containing proposal. */
	public boolean preserveContainingWindows=false;
	/** Zero preserves dropped short intersections; positive values pad their median seed. */
	public int collapsedWindowPad=0;
	public int voteSlack=60;
	public float voteEndsMaxSd=5f;
	/** Optional production model-dispatched endpoint resources. Null preserves the
	 * family-wide endpoint path. Arrays are index-aligned with library/modelNames. */
	public CellNet[] boundaryNetsByModel=null;
	TrnaBoundaryFeatures.NinemerTable[] boundaryStartTablesByModel=null;
	TrnaBoundaryFeatures.NinemerTable[] boundaryStopTablesByModel=null;
	int boundaryFeatureVersion=NcrnaBoundaryScorer.FEATURES_V1;
	public boolean boundaryOnRawEndpoints=false;
	/** Experimental cobalamin reporting only; acceptance and selection retain post-trim bounds. */
	public boolean deferBoundaryReport=false;
	boolean nnCentre5Vote=false, nnCentre3Vote=false;
	/** Finite boundary score floor; zero is an active floor only when enabled. */
	public float nnCutoff=0f;
	public boolean nnCutoffEnabled=false;

	/** Production controls that historically lived only in RrnaScavengerHarness.
	 * Defaults preserve every existing generic-ncRNA family. */
	public int outputType=ProkObject.RNA;
	public int seedMinHits=1;
	/** Count distinct matching keys only for the post-window seed gate; diagnostics remain occurrences. */
	public boolean seedDistinct=false;
	/** Inclusive alignment-span cap; unlimited unless explicitly selected. */
	public int maxLen=Integer.MAX_VALUE;
	int quantumThresh=120;
	public boolean scavengePass2=true;
	public boolean rankedModelFallback=false;
	public boolean strictIndexCutoff=false;
	/** Inclusive shared-kmer score distance below the best model; -1 keeps topN. */
	public int indexScoreMargin=-1;
	public boolean trimAlignmentExtent=true;
	/** When true, every shortlisted consensus is Quantum-aligned once with
	 * traceback, and that result supplies detection, coordinates, and HBM input. */
	public boolean reuseConsensusAlignment=false;
	/** Per-call Quantum cap; the production23S family alone selects a wider search. */
	public int quantumCapMultiplier=1;
	/** Default-off unchanged PacBio MSA primary; only the experimental euk18S profile sets this. */
	public boolean pacBioConsensusAlignment=false;
	public boolean pacBioRolling=false;
	/** Experimental frozen joined-window geometry; null leaves every ordinary path unchanged. */
	Euk18sJoinedProposals joinedProposals=null;
	public SeedModelPositionTable joinedPositions=null;
	public int joinedSideSupport=1;
	/** Immutable experimental costs; all omitted controls retain native defaults. */
	public align2.PacBioScoreParameters pacBioCosts=align2.PacBioScoreParameters.DEFAULT;
	/** Experimental local alignment with free model ends; never enabled implicitly. */
	public boolean modelEndClipping=false;
	/** Try local model clipping only after the unchanged Quantum window rejects. */
	public boolean modelClipRescue=false;
	/** Physical-edge-only retry, distinct from experimental unrestricted model clipping. */
	public int physicalEdgeMinLen=0;
	/** Historical field name: explicit16S/23S physical-edge floor; zero disables it. */
	public int prok16sPartialMinLen=0;
	/** -1 retains each model's cutoff; an explicit value applies only to clipped rescue. */
	public float modelClipRescueId=-1f;
}
