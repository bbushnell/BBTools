package prok;

/** Stable resource identities and calibrated policies for migrated families.
 * Other families retain their existing factories until individually migrated.
 * @author Brian, Raiden */
public final class NcrnaFamilyRegistry {

	/** Scientific GFF labels selected for the default prokaryotic families.
	 * Internal keys, subtype/model identities and out-of-scope families are unchanged. */
	public static String displayName(String id){
		assert(id!=null) : "Orf.appendGff checks for an assigned family before formatting its display name";
		switch(id){
			case "prok5S": return "5S";
			case "rnasep": return "RNase P";
			case "tmrna": return "tmRNA";
			case "fmn": return "FMN";
			case "sixs_rf00013": return "6S";
			case "sixs_rf01685": return "6S-Flavo";
			case "srp_small": return "SRP RNA (small)";
			case "srp_large": return "SRP RNA (large)";
			case "sam1": return "SAM-I";
			case "tpp": return "TPP";
			case "glycine": return "Glycine";
			default:
				final OptIn selected=optIn(id);
				return selected==null ? id : selected.displayName;
		}
	}

	/** Preserve existing family floors; introducing edge rescue does not tune length. */
	public static void enablePhysicalEdges(NcrnaFamily family){
		final Entry entry=get(family.name);
		if("tRNA".equals(entry.id) || family.modelEndClipping){
			throw new IllegalArgumentException("Physical-edge policy requires a generic registered caller without primary model clipping: "+family.name);
		}
		family.physicalEdgeMinLen=family.prok16sPartialMinLen>0 ? family.prok16sPartialMinLen : family.minLen;
		// Physical18S rescue retains its measured cutoff when unrestricted interior
		// rescue is disabled. Primary model thresholds remain unchanged.
		if("euk18S".equals(entry.id) && family.modelClipRescueId==-1f){
			family.modelClipRescueId=.66f;
		}
		assert(family.physicalEdgeMinLen>0 && family.physicalEdgeMinLen<=family.minLen)
			: "Existing partial floors or unchanged family minLen bound physical-edge rescue";
		System.err.println("Physical-edge policy: family="+family.name+" minLen="+family.physicalEdgeMinLen+" interiorModelRescue=false");
	}

	public static Entry get(String id){
		if("5S".equalsIgnoreCase(id) || "prok5S".equalsIgnoreCase(id)){return PROK5S;}
		if("23S".equalsIgnoreCase(id)){return PROK23S;}
		if("16S".equalsIgnoreCase(id)){return PROK16S;}
		if("euk5S".equalsIgnoreCase(id)){return EUK5S;}
		if("tRNA".equalsIgnoreCase(id)){return TRNA;}
		if("euk18S".equalsIgnoreCase(id)){return EUK18S;}
		if("rnasep".equalsIgnoreCase(id)){return RNASEP;}
		if("tmrna".equalsIgnoreCase(id)){return TMRNA;}
		if("fmn".equalsIgnoreCase(id)){return FMN;}
		if("sam1".equalsIgnoreCase(id)){return SAM1;}
		if("tpp".equalsIgnoreCase(id)){return TPP;}
		if("glycine".equalsIgnoreCase(id)){return GLYCINE;}
		if("cobalamin".equalsIgnoreCase(id) || "cobalamin_rf00174".equalsIgnoreCase(id)){return COBALAMIN_RF00174;}
		if("cobalamin_rf01482".equalsIgnoreCase(id)){return COBALAMIN_RF01482;}
		if("cobalamin_rf01689".equalsIgnoreCase(id)){return COBALAMIN_RF01689;}
		if("r58".equalsIgnoreCase(id) || "5.8S".equalsIgnoreCase(id)){return R58;}
		if("lsu".equalsIgnoreCase(id) || "eukLSU".equalsIgnoreCase(id)){return EUKLSU;}
		if("sixs_rf00013".equalsIgnoreCase(id)){return SIXS_RF00013;}
		if("sixs_rf01685".equalsIgnoreCase(id)){return SIXS_RF01685;}
		if("srp_small".equalsIgnoreCase(id)){return SRP_SMALL;}
		if("srp_large".equalsIgnoreCase(id)){return SRP_LARGE;}
		final OptIn selected=optIn(id);
		if(selected!=null){return selected.policy;}
		throw new IllegalArgumentException("No unified ncRNA resource registration for family: "+id);
	}

	/** Opt-in policies share one activation path; the ordinary registry remains separate. */
	static OptIn optIn(final String id){
		for(final OptIn entry:OPT_IN_PAIRED){
			if(entry.policy.id.equalsIgnoreCase(id)){return entry;}
		}
		return null;
	}

	static final class OptIn{
		OptIn(final Entry policy_, final String displayName_, final String referenceFamily_, final String modelPrefix_,
				final int seedSupport_, final int quantumThreshold_, final boolean endpointsReady_,
				final boolean defaultEnabled_, final OrdinaryDdl ordinaryDdl_){
			policy=policy_;
			displayName=displayName_;
			referenceFamily=referenceFamily_;
			modelPrefix=modelPrefix_;
			seedSupport=seedSupport_;
			quantumThreshold=quantumThreshold_;
			endpointsReady=endpointsReady_;
			defaultEnabled=defaultEnabled_;
			ordinaryDdl=ordinaryDdl_;
			assert(policy.hasHbm && policy.boundary!=null && policy.group==null && policy.outputType==ProkObject.RNA
				&& !modelPrefix.isEmpty() && !referenceFamily.isEmpty() && seedSupport>0 && quantumThreshold>=0
				&& ordinaryDdl!=null)
				: "Optional paired dispatch requires a standalone generic RNA library on the shared seed path";
		}
		final Entry policy;
		final String displayName, referenceFamily, modelPrefix;
		final int seedSupport, quantumThreshold;
		final boolean endpointsReady, defaultEnabled;
		final OrdinaryDdl ordinaryDdl;
	}
	/** The group selector controls all three independently attributed caller slots. */
	public static boolean isCobalamin(String id){
		return "cobalamin".equalsIgnoreCase(id) || "cobalamin_rf00174".equalsIgnoreCase(id)
			|| "cobalamin_rf01482".equalsIgnoreCase(id) || "cobalamin_rf01689".equalsIgnoreCase(id);
	}

	/** Resolves one caller that accepts a replacement paired consensus/HBM library.
	 * Reduction and its caller validation share this capability. Unlike boundary
	 * training, paired model replacement also supports 5.8S and eukaryotic LSU.
	 * Aggregate cobalamin selects several callers and cannot bind one model pair.
	 * @param id Registered family ID or alias identifying one caller member
	 * @return The registration, or an exception when model replacement is unsupported
	 */
	public static Entry modelOverrideMember(final String id){
		if("cobalamin".equalsIgnoreCase(id)){
			throw new IllegalArgumentException("Paired model overrides require one cobalamin_rf member, not the aggregate cobalamin selector");
		}
		final Entry entry=get(id);
		if(!entry.dynamicModels || entry.boundary==null || entry.boundary.trna){
			throw new IllegalArgumentException("Family does not support paired consensus/HBM overrides: "+id);
		}
		return entry;
	}

	/** Resolves one family supported by the shared v1 boundary-model tools.
	 * Builder, evaluation, packaged defaults and export use this same contract.
	 * Explicit cobalamin members are supported; the aggregate selector controls
	 * several callers and cannot identify one learned model. Specialized rRNA/tRNA
	 * adapters remain outside this contract. Generic model reduction has its own
	 * broader override capability and does not use this boundary-training check.
	 * @param id Registered family ID or alias, identifying one caller member
	 * @return The resolved registration, or an exception for an unsupported family
	 */
	public static Entry sharedBoundaryMember(final String id){
		if("cobalamin".equalsIgnoreCase(id)){
			throw new IllegalArgumentException("Boundary models require one cobalamin_rf member, not the aggregate cobalamin selector");
		}
		final Entry entry=get(id);
		if(entry.boundary==null || entry.boundary.trna || entry.id.equals("r58") || entry.id.equals("lsu")){
			throw new IllegalArgumentException("Family does not use the shared v1 boundary-model adapter: "+id);
		}
		return entry;
	}

	/** Ordinary CallGenes defaults. The native registry policies remain available. */
	static OrdinaryDdl ordinaryDdl(final String id){
		assert(id!=null) : "Ordinary ranking is selected only for a named caller member";
		final NcrnaDdlScheme words=NcrnaDdlScheme.FORWARD7_MASKED9;
		final NcrnaDdlSplit split=NcrnaDdlSplit.QUARTER_SHORT;
		switch(id){
			case "fmn": return new OrdinaryDdl(4, .21875f, 38, 3, NcrnaDdlScheme.FORWARD8_MASKED10, split);
			case "rnasep": return new OrdinaryDdl(22, .6f, 26, 3, words, split);
			case "tmrna": return new OrdinaryDdl(16, .15f, 56, 8, words, split);
			// Dec. 3, 2026, 10,000-genome selection panel (means across five masks), patience 8 vs 16:
			// 10,451.2 vs 10,451.8 references found, 9,614.8 vs 9,651.8 exact at both ends,
			// and 284,131.6 vs 430,747.8 alignment requests.
			case "sam1": return new OrdinaryDdl(3, .2f, 101, 8, words, split);
			case "tpp": return new OrdinaryDdl(3, .1f, 192, 14, words, split);
			case "glycine": return new OrdinaryDdl(8, .15f, 104, 3, words, split);
			case "sixs_rf00013": return new OrdinaryDdl(8, .475f, 42, 1, words, NcrnaDdlSplit.HALF_SHORT);
			case "sixs_rf01685": return new OrdinaryDdl(12, .5f, 5, Integer.MAX_VALUE, words, split);
			case "srp_large": return new OrdinaryDdl(24, .875f, 8, 2, words, split);
			case "srp_small": return new OrdinaryDdl(12, .675f, 8, 4, words, split);
			default:
				final OptIn selected=optIn(id);
				return selected==null ? null : selected.ordinaryDdl;
		}
	}

	static final class OrdinaryDdl{
		OrdinaryDdl(final int minHits_, final float topFraction_, final int topN_, final int patience_,
				final NcrnaDdlScheme scheme_, final NcrnaDdlSplit split_){
			assert(minHits_>0 && minHits_<=BINS && topFraction_>0 && topFraction_<=1 && topN_>0 && patience_>=0)
				: "The ordinary consensus ranker needs an attainable admission cutoff, finite cap and explicit walk budget";
			minHits=minHits_;
			topFraction=topFraction_;
			topN=topN_;
			patience=patience_;
			scheme=scheme_;
			split=split_;
		}

		static final int BINS=512;
		final int minHits, topN, patience;
		final float topFraction;
		final NcrnaDdlScheme scheme;
		final NcrnaDdlSplit split;
	}

	public static final class Entry {
		private Entry(String id_, String directory_, String gate_, String[] models_,
				int minLen_, int windowPad_, int indexK_, int topN_, int minHits_,
				float weight_, float idPass_, float idBorderline_, float hbmPass_, boolean hasHbm_,
				int outputType_, boolean pass2_, boolean ranked_, boolean strict_,
				int partialMinLen_, int cap_, int voteSlack_, int boundaryRadius_,
				boolean preserveContaining_, String[] rawEndpointModels_,
				float collapse_, boolean modelCutoffs_, boolean dynamicModels_, int minSeedKeys_, String privateLegacyConsensus_, BoundaryPolicy boundary_, Group group_, String member_, String legacyRole_){
			this(id_, directory_, gate_, models_, minLen_, windowPad_, indexK_, topN_, minHits_,
				weight_, idPass_, idBorderline_, hbmPass_, hasHbm_, outputType_, pass2_, ranked_, strict_,
				partialMinLen_, cap_, voteSlack_, boundaryRadius_, preserveContaining_, rawEndpointModels_,
				collapse_, modelCutoffs_, dynamicModels_, minSeedKeys_, privateLegacyConsensus_, boundary_, group_, member_, legacyRole_, null);
		}
		private Entry(String id_, String directory_, String gate_, String[] models_,
				int minLen_, int windowPad_, int indexK_, int topN_, int minHits_,
				float weight_, float idPass_, float idBorderline_, float hbmPass_, boolean hasHbm_,
				int outputType_, boolean pass2_, boolean ranked_, boolean strict_,
				int partialMinLen_, int cap_, int voteSlack_, int boundaryRadius_,
				boolean preserveContaining_, String[] rawEndpointModels_,
				float collapse_, boolean modelCutoffs_, boolean dynamicModels_, int minSeedKeys_, String privateLegacyConsensus_, BoundaryPolicy boundary_, Group group_, String member_, String legacyRole_, ResourcePolicy resources_){
			this(id_, directory_, gate_, models_, minLen_, windowPad_, indexK_, topN_, minHits_,
				weight_, idPass_, idBorderline_, hbmPass_, hasHbm_, outputType_, pass2_, ranked_, strict_,
				partialMinLen_, cap_, voteSlack_, boundaryRadius_, preserveContaining_, rawEndpointModels_,
				collapse_, modelCutoffs_, dynamicModels_, minSeedKeys_, privateLegacyConsensus_, boundary_, group_, member_,
				legacyRole_, resources_, NcrnaCdsOverlapPolicy.NONE);
		}
		private Entry(String id_, String directory_, String gate_, String[] models_,
				int minLen_, int windowPad_, int indexK_, int topN_, int minHits_,
				float weight_, float idPass_, float idBorderline_, float hbmPass_, boolean hasHbm_,
				int outputType_, boolean pass2_, boolean ranked_, boolean strict_,
				int partialMinLen_, int cap_, int voteSlack_, int boundaryRadius_,
				boolean preserveContaining_, String[] rawEndpointModels_,
				float collapse_, boolean modelCutoffs_, boolean dynamicModels_, int minSeedKeys_, String privateLegacyConsensus_, BoundaryPolicy boundary_, Group group_, String member_, String legacyRole_, ResourcePolicy resources_, NcrnaCdsOverlapPolicy cdsOverlapPolicy_){
			assert(id_!=null && directory_!=null && models_!=null && (models_.length>0 || boundary_!=null))
				: "Fixed rosters bind rRNA resources; shared-boundary families derive their aligned roster from the library";
			id=id_;directory=directory_;gate=gate_;models=models_;
			assert(member_!=null && (group_==null ? member_.isEmpty() : group_.hasMember(member_) && directory_.equals(group_.directory)))
				: "Grouped entries must name a declared member and the group's one resource root";
			group=group_;member=member_;
			minLen=minLen_;windowPad=windowPad_;indexK=indexK_;topN=topN_;minHits=minHits_;
			collapsedWindowPad="srp_small".equals(id_) ? 75 : 0;
			weight=weight_;idPass=idPass_;idBorderline=idBorderline_;hbmPass=hbmPass_;hasHbm=hasHbm_;
			outputType=outputType_;pass2=pass2_;rankedFallback=ranked_;strictIndexCutoff=strict_;
			partialMinLen=partialMinLen_;quantumCap=cap_;voteSlack=voteSlack_;boundaryRadius=boundaryRadius_;
			preserveContaining=preserveContaining_;rawEndpointModels=rawEndpointModels_;
			collapse=collapse_;modelCutoffs=modelCutoffs_;dynamicModels=dynamicModels_;
			minSeedKeys=minSeedKeys_;
			privateLegacyConsensus=privateLegacyConsensus_;
			assert(legacyRole_!=null) : "Legacy consumers must explicitly select their original reference role";
			legacyConsensusRole=legacyRole_;
			resources=resources_;packagedEndpoints=resources_==null ? boundary_==null : resources_.packagedEndpoints;
			boundary=boundary_;
			modelPatience=boundary==null ? -1 : boundary.modelPatience;
			seedMinHits=boundary==null || isCobalamin(id_) || "fmn".equals(id_) || "sam1".equals(id_)
				|| "tpp".equals(id_) || "glycine".equals(id_) ? 2 : 1;
			scoreA=boundary==null ? 0f : boundary.scoreA;
			assert(cdsOverlapPolicy_!=null) : "Registry entries carry explicit post-path permission or NONE";
			cdsOverlapPolicy=cdsOverlapPolicy_;
		}
		public final String id, directory, gate;
		/** Explicit default for this family's optional quarter-short DDL mapper. */
		public final NcrnaDdlScheme ddlScheme=NcrnaDdlScheme.FORWARD8_MASKED10;
		final String privateLegacyConsensus;
		final String legacyConsensusRole;
		final ResourcePolicy resources;
		final NcrnaCdsOverlapPolicy cdsOverlapPolicy;
		final boolean packagedEndpoints;
		public final String member;
		public final Group group;
		final String[] models;
		final String[] rawEndpointModels;
		final String[] coreRoles={"consensus", "seeds"};
		final String[] endpointRoles={"tables", "endpoints"};
		final int seedK=17, seedMinHits;
		final int minSeedKeys;
		final int minLen, windowPad, indexK, topN, minHits, outputType;
		/** Packaged primary-model stopping; -1 preserves the legacy verifier walk. */
		final int modelPatience;
		/** Measured SRP-small fallback; all other families retain discarded intersections. */
		public final int collapsedWindowPad;
		final int partialMinLen, quantumCap, voteSlack, boundaryRadius;
		final float scoreA;
		final BoundaryPolicy boundary;
		final float collapse;
		final float weight, idPass, idBorderline, hbmPass;
		final boolean hasHbm, pass2, rankedFallback, strictIndexCutoff;
		final boolean preserveContaining;
		/** An explicit custom consensus may change the roster and default shortlist size. */
		final boolean modelCutoffs, dynamicModels;
		int[] boundaryOffsets(boolean start){
			if(id.equals("r58")){return R58BoundaryConfig.defaultOffsets(start);}
			if(id.equals("sam1")){return R58BoundaryConfig.range(start ? "-8,8" : "-12,12");}
			if(boundary!=null && boundary.trna){return start ? TrnaBoundaryVectorGen.START_OFFSETS : TrnaBoundaryVectorGen.STOP_OFFSETS;}
			// A measured centered radius overrides the shared adapter's historical geometry.
			if(boundaryRadius<0){
				if(boundary!=null){return start ? NcrnaFamily.LEGACY_START_OFFSETS : boundary.stopOffsets;}
				return start ? NcrnaFamily.LEGACY_START_OFFSETS : NcrnaFamily.LEGACY_STOP_OFFSETS;
			}
			assert(boundaryRadius>0) : "Centered boundary offsets must bracket the accepted alignment";
			final int[] offsets=new int[2*boundaryRadius+1];
			for(int i=0; i<offsets.length; i++){offsets[i]=i-boundaryRadius;}return offsets;
		}
	}
	private static final Entry PROK5S=new Entry("prok5S", "callgenes_5S", "prok5S seeded selection",
		new String[]{"universal", "bacteria", "archaea", "plastid"},
		90, 150, 7, 3, 2, 3f, .80f, .60f, .60f, true, ProkObject.r5S,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, false, 1, null, null, null, "", "consensus");
	private static final Entry PROK23S=new Entry("23S", "callgenes_23S", "23S seeded selection",
		new String[]{"universal", "bacteria", "archaea", "plastid"},
		2600, 3500, 9, 3, 128, 1f, .60f, .60f, 1.01f, false, ProkObject.r23S,
		false, true, true, 1800, 2, 150, 16, false, new String[0], .85f, false, false, 1, null, null, null, "", "consensus");
	private static final Entry PROK16S=new Entry("16S", "callgenes_16S", "16S seeded selection",
		new String[]{"universal", "bacteria", "archaea", "plastid", "mitochondria"},
		1400, 1800, 9, 1, 1, 1f, .66f, .66f, 1.01f, false, ProkObject.r16S,
		true, false, false, 1200, 1, 60, -1, true, new String[]{"mitochondria"}, .85f, false, false, 1, null, null, null, "", "consensus");
	private static final Entry EUK5S=new Entry("euk5S", "callgenes_euk5S", "euk5S selected calling",
		new String[]{"euk5S_universal", "euk5S_fungi", "euk5S_plant", "euk5S_animal", "euk5S_protist",
			"euk5S_residual_protozoa", "euk5S_residual_invertebrate"},
		90, 150, 7, 7, 2, 3f, .68f, .68f, 1.01f, false, ProkObject.r5S,
		false, false, false, 0, 1, 60, -1, false, new String[0], .75f, true, true, 2, "euk5S_consensus_sequence.fa", null, null, "", "consensus");
	private static final Entry TRNA=new Entry("tRNA", "callgenes_tRNA", "independent tRNA caller",
		new String[0], 40, 83, 7, 30, 12, 1f, .75f, .65f, .75f, true, ProkObject.tRNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .9f, false, true, 1, null,
		new BoundaryPolicy(null, null, 0f, true, 8f, .48f, .060f, TrnaBoundaryVectorGen.STOP_OFFSETS, true),
		null, "", "legacy_consensus");
	private static final Entry EUK18S=new Entry("euk18S", "callgenes_18S", "euk18s=t",
		new String[]{"euk18S_universal", "euk18S_fungi", "euk18S_plant", "euk18S_invertebrate",
			"euk18S_vertebrate_other", "euk18S_vertebrate_mammalian",
			"euk18S_protist", "euk18S_protozoa_component_001", "euk18S_protozoa_component_003"},
		916, 3109, 9, 9, 96, 1f, 1f, 1f, 1.01f, false, ProkObject.r18S,
		false, true, true, 0, 1, 60, -1, false, new String[0], .9f, true, true, 2, null, null, null, "", "legacy_consensus",
		new ResourcePolicy(false,
			new String[]{"consensus", "seeds", "cutoffs", "vote_offsets", "joined_model_positions"},
			new String[]{"euk18S_consensus_sequence.fa", "euk18S_17mers.fa.gz", "euk18S_model_cutoffs.tsv",
				"euk18S_seed_offsets.tsv", "euk18S_seed_positions.tsv"}));
	private static final Entry RNASEP=new Entry("rnasep", "callgenes_RNaseP", "ncrna=t",
		new String[0], 200, 320, 7, 60, 12, 1.6f, .65f, .58f, .62f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("rnasep_consensus.fa", "rnasep_models.hbm", 0f, true, 100f, .74f, .072f, new int[]{-1,0,1,2,3,4}), null, "", "consensus");
	private static final Entry TMRNA=new Entry("tmrna", "callgenes_tmRNA", "ncrna=t tmrna=t",
		new String[0], 180, 370, 7, 60, 12, 3f, .62f, .60f, .62f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("tmrna_consensus.fa", "tmrna_models.hbm", 5f, true, 11f, .48f, .072f, new int[]{-3,-2,-1,0,1,2}), null, "", "consensus");
	/** Measured FMN policy: 84 models, two distinct 17-mer seeds and 68% identity.
	 * Adaptive 7-mer mapping preserves all 3,522 baseline detections on 3,000 genomes
	 * with 235,455 alignments. Endpoint refinement remains a follow-up. */
	private static final Entry FMN=new Entry("fmn", "callgenes_FMN", "fmn=t",
		new String[0], 100, 376, 7, 64, 1, 2f, .68f, .68f, 1.01f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 2, null,
		new BoundaryPolicy("fmn_consensus.fa", "fmn_models.hbmc", 0f, true, 10f, .25f, .014f, new int[]{0}), null, "", "consensus");
	/** Selected SAM-I policy: public fixed 7-mer shortlist, capped at 238 models,
	 * with 16 non-improving primary alignments after acceptance. Seed support,
	 * identity, the 215-model library and endpoint nets retain their controls. */
	private static final Entry SAM1=new Entry("sam1", "callgenes_SAM1", "sam1=t",
		new String[0], 50, 378, 7, 238, 1, 1f, .70f, .70f, 1.01f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 2, null,
		new BoundaryPolicy("sam1_consensus.fa", "sam1_models.hbmc", 0f, false, 0f, 0f, 0f, new int[]{0}, 16), null, "", "consensus");

	/** Paired resource families registered through the shared loader. */
	private static final OptIn[] OPT_IN_PAIRED={
		new OptIn(new Entry("samiv", "callgenes_SAM_IV", "samiv=t",
			new String[0], 50, 144, 7, -1, 1, 12f, .70f, .70f, 1.01f, true, ProkObject.RNA,
			true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
			new BoundaryPolicy("samiv_consensus.fa", "samiv_models.hbmc.gz", 0f, false, 0f, 0f, 0f,
				new int[]{0}, Integer.MAX_VALUE), null, "", "consensus"),
			"SAM-IV", "RF00634", "SAMIV_", 1, 0, true,
			true, new OrdinaryDdl(6, .25f, 32, 4, NcrnaDdlScheme.FORWARD8_MASKED10, NcrnaDdlSplit.QUARTER_SHORT)),
		// The 32-base floor and padding come from the msiK training lengths.
		new OptIn(new Entry("msik", "callgenes_msiK", "msik=t",
			new String[0], 32, 45, 7, -1, 1, 4f, .70f, .70f, 1.01f, true, ProkObject.RNA,
			true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 2, null,
			new BoundaryPolicy("msik_consensus.fa", "msik_models.hbmc.gz", 0f, false, 0f, 0f, 0f,
				new int[]{0}, Integer.MAX_VALUE), null, "", "consensus"),
			"msiK", "RF01747", "MSIK_", 2, 0, true,
			true, new OrdinaryDdl(1, .10f, 8, 6, NcrnaDdlScheme.FORWARD8_MASKED10, NcrnaDdlSplit.QUARTER_SHORT)),
		// The ZMP-ZTP length floor and padding come from the frozen training lengths.
		new OptIn(new Entry("zmpztp", "callgenes_ZMP_ZTP", "zmpztp=t",
			new String[0], 63, 161, 7, -1, 1, 8f, .70f, .70f, 1.01f, true, ProkObject.RNA,
			true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 2, null,
			new BoundaryPolicy("zmpztp_consensus.fa", "zmpztp_models.hbmc.gz", 0f, false, 0f, 0f, 0f,
				new int[]{0}, Integer.MAX_VALUE), null, "", "consensus"),
			"ZMP-ZTP", "RF01750", "ZMPZTP_", 2, 0, true,
			true, new OrdinaryDdl(5, .125f, 128, 2, NcrnaDdlScheme.FORWARD8_MASKED10, NcrnaDdlSplit.QUARTER_SHORT))
	};
	/** Selected TPP policy: 425 models, two distinct 17-mers and 70% identity.
	 * Keep the evaluated 232-base padding when replacing the model library;
	 * adaptive 7-mer mapping retains all 5,763 baseline detections on 3,210 genomes
	 * with 1,725,570 alignments. The model cap also applies to replacement libraries. */
	private static final Entry TPP=new Entry("tpp", "callgenes_TPP", "tpp=t",
		new String[0], 50, 232, 7, 361, 1, 1f, .70f, .70f, 1.01f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("tpp_consensus.fa", "tpp_models.hbmc", 0f, true, 5f, .1875f, 0f, new int[]{0}), null, "", "consensus");
	/** Native glycine policy for the 329-model library.
	 * Two distinct 17-mer seeds enter the shared scan. Adaptive 7-mer mapping keeps
	 * the measured 223 reference detections with 13,436 alignments on 198 genomes.
	 * Keep the evaluated 222-base padding when replacing the model library.
	 * The seed-length floor is not a completeness filter. HBM rescue is off. */
	private static final Entry GLYCINE=new Entry("glycine", "callgenes_Glycine", "glycine=t",
		new String[0], 17, 222, 7, 58, 1, 1f, .70f, .70f, 1.01f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 2, null,
		new BoundaryPolicy("glycine_consensus.fa", "glycine_models.hbmc", 0f, true, 9f, .390625f, .030f, new int[]{0}), null, "", "consensus");
	private static final Group COBALAMIN_GROUP=new Group("cobalamin", "callgenes_cobalamin", new String[]{"RF00174", "RF01482", "RF01689"},
		new String[]{"consensus", "models"}, new String[]{"seeds"}, new String[]{"boundary", "boundary_start", "boundary_stop", "cutoffs", "cm", "cm_map", "cm_corridors", "cm_unmapped_models", "cm_input_padding",
			"caller_policy", "ddl_profiles", "key_bounds", "path_policy", "acceptance_policy"});
	/** Measured opt-in B12 policies; each member retains its independent length floor. */
	private static final Entry COBALAMIN_RF00174=cobalamin("RF00174", 109, 384, true, 2f, 0f, 0f, 8);
	private static final Entry COBALAMIN_RF01482=cobalamin("RF01482", 109, 100, false, 0f, 0f, 0f, -1);
	private static final Entry COBALAMIN_RF01689=cobalamin("RF01689", 66, 100, false, 0f, 0f, 0f, -1);
	private static Entry cobalamin(String member, int minLen, int topN, boolean adaptive, float floor, float topFrac, float qFrac, int patience){
		assert(COBALAMIN_GROUP.hasMember(member) && minLen>=17) : "Each B12 caller must bind a declared member and a seed-length-compatible floor";
		final float identity="RF00174".equals(member) ? .64f : .66f;
		return new Entry("cobalamin_"+member.toLowerCase(java.util.Locale.ROOT), "callgenes_cobalamin", "ncrna=t cobalamin=t",
		new String[0], minLen, 450, 9, topN, 1, 1f, identity, identity, 1.01f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("cobalamin_"+member+"_consensus.fa", "cobalamin_"+member+"_models.hbmc", 0f, adaptive, floor, topFrac, qFrac, new int[]{0}, patience),
		COBALAMIN_GROUP, member, "consensus");
	}
	private static final Entry R58=new Entry("r58", "callgenes_5.8S", "ncrna=t r58lsu=t",
		new String[0], 140, 135, 7, 1, 2, 1f, .60f, .60f, .60f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("r58_consensus.fa", "r58_models.hbm", 0f, false, 0f, 0f, 0f, new int[]{-3,-2,-1,0,1,2}), null, "", "consensus");
	private static final Entry EUKLSU=new Entry("lsu", "callgenes_eukLSU", "ncrna=t r58lsu=t",
		new String[0], 60, 3500, 9, 4, 448, 1f, .60f, .54f, .54f, true, ProkObject.RNA,
		true, false, false, 0, 1, 150, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("lsu_consensus.fa", "lsu_models.hbm", 0f, false, 0f, 0f, 0f, new int[]{-4,-3,-2,-1,0,1,2,3,4}), null, "", "consensus");
	private static final Group SIXS_GROUP=new Group("6S", "callgenes_6S", new String[]{"RF00013", "RF01685"},
		new String[]{"consensus", "models", "seeds"}, new String[0], new String[]{"boundary", "boundary_start", "boundary_stop"});
	private static final Entry SIXS_RF00013=new Entry("sixs_rf00013", "callgenes_6S", "ncrna=t sixs=t",
		new String[0], 60, 250, 7, 56, 1, 20f, .70f, .60f, .64f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, 8, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("sixs_rf00013_consensus.fa", "sixs_rf00013_models.hbm", 0f, true, 1f, 0f, 0f, new int[]{-3,-2,-1,0,1,2}, 0), SIXS_GROUP, "RF00013", "consensus");
	private static final Entry SIXS_RF01685=new Entry("sixs_rf01685", "callgenes_6S", "ncrna=t sixs=t",
		new String[0], 60, 125, 7, 5, 1, 20f, .70f, .70f, .75f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, 1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("sixs_rf01685_consensus.fa", "sixs_rf01685_models.hbm", 0f, true, 16f, 0f, 0f, new int[]{-3,-2,-1,0,1,2}, Integer.MAX_VALUE), SIXS_GROUP, "RF01685", "consensus");
	private static final Group SRP_GROUP=new Group("SRP", "callgenes_SRP", new String[]{"small", "large"},
		new String[]{"consensus", "models"}, new String[]{"seeds"}, new String[]{"boundary", "boundary_start", "boundary_stop"});
	private static final Entry SRP_SMALL=new Entry("srp_small", "callgenes_SRP", "ncrna=t",
		new String[0], 80, 75, 7, 60, 12, 1.8f, .70f, .64f, .70f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("srp_small_consensus.fa", "srp_small_models.hbm", 0f, true, 23f, .68f, .072f, new int[]{-2,-1,0,1,2,3}), SRP_GROUP, "small", "consensus");
	private static final Entry SRP_LARGE=new Entry("srp_large", "callgenes_SRP", "ncrna=t",
		new String[0], 150, 250, 7, 60, 12, 1f, .70f, .64f, .66f, true, ProkObject.RNA,
		true, false, false, 0, 1, 60, -1, false, new String[0], .85f, false, true, 1, null,
		new BoundaryPolicy("srp_large_consensus.fa", "srp_large_models.hbm", 0f, true, 45f, .75f, .072f, new int[]{-2,-1,0,1,2,3}), SRP_GROUP, "large", "consensus");
	/** Optional lookup names and endpoint availability; legacy role belongs only to Entry. */
	static final class ResourcePolicy {
		ResourcePolicy(boolean endpoints_, String[] roles_, String[] names_){
			assert(roles_!=null && names_!=null && roles_.length==names_.length)
				: "Resolver compatibility lookup requires a name for every declared role";
			packagedEndpoints=endpoints_;roles=roles_.clone();names=names_.clone();
		}
		String cwdName(String role){
			assert(role!=null) : "Compatibility lookup must select one explicit resource role";
			for(int i=0; i<roles.length; i++){if(roles[i].equals(role)){return names[i];}}return null;
		}
		final boolean packagedEndpoints;
		private final String[] roles, names;
	}
	/** One manifest binds every required member and any explicitly shared root payload. */
	static final class Group {
		Group(String id_, String directory_, String[] members_){
			this(id_, directory_, members_, new String[]{"consensus", "models", "seeds"}, new String[0], new String[0]);
		}
		Group(String id_, String directory_, String[] members_, String[] required_, String[] shared_, String[] optional_){
			assert(id_!=null && directory_!=null && members_!=null && members_.length>1)
				: "A group is a declared resource root containing multiple distinct caller members";
			assert(required_!=null && required_.length>0 && shared_!=null && optional_!=null)
				: "Manifest validation needs explicit required, shared and optional role lists";
			id=id_;directory=directory_;members=members_.clone();
			requiredRoles=required_.clone();sharedRoles=shared_.clone();optionalRoles=optional_.clone();
			for(String role:sharedRoles){
				assert(!contains(requiredRoles, role) && !contains(optionalRoles, role))
					: "A shared role has exactly one root binding, never independent member defaults: "+role;
			}
			for(int i=0; i<members.length; i++){
				FamilyResourceManifest.validateRelative(members[i]);
				assert(members[i].indexOf('/')<0) : "Resolver member paths must be one directory component";
				for(int j=0; j<i; j++){assert(!members[j].equals(members[i])) : "Group members must identify distinct subdirectories";}
			}
		}
		boolean hasMember(String member){
			assert(member!=null) : "Manifest member matching needs an explicit label";
			for(String value:members){if(value.equals(member)){return true;}}return false;
		}
		boolean shared(String role){return contains(sharedRoles, role);}
		boolean optional(String role){return role.equals("key_bounds") || role.equals("length_bounds") || role.equals("boundary_config")
			|| role.equals("positional_config") || role.equals("ddl_profiles") || role.equals("ddl_policy") || contains(optionalRoles, role);}
		boolean permits(String member, String role){
			assert(role!=null) : "Grouped roles are constrained by the package's declared contract";
			if(id.equals("cobalamin") && (role.equals("caller_policy") || role.equals("path_policy") || role.equals("acceptance_policy"))){
				return member.equals("RF00174");
			}
			return member.equals(".") ? shared(role) : hasMember(member) && (contains(requiredRoles, role) || optional(role));
		}
		private static boolean contains(String[] values, String role){
			assert(values!=null && role!=null) : "Role matching requires a complete registration contract";
			for(String value:values){if(value.equals(role)){return true;}}return false;
		}
		final String id, directory;
		final String[] members;
		final String[] requiredRoles, sharedRoles, optionalRoles;
	}
	/** Shared-end families retain their measured shortlist policy and legacy CWD overrides. */
	static final class BoundaryPolicy {
		BoundaryPolicy(String consensus_, String models_, float scoreA_, boolean adaptive_, float floor_, float topFrac_, float qFrac_, int[] stopOffsets_){
			this(consensus_, models_, scoreA_, adaptive_, floor_, topFrac_, qFrac_, stopOffsets_, false, -1);
		}
		BoundaryPolicy(String consensus_, String models_, float scoreA_, boolean adaptive_, float floor_, float topFrac_, float qFrac_, int[] stopOffsets_, int modelPatience_){
			this(consensus_, models_, scoreA_, adaptive_, floor_, topFrac_, qFrac_, stopOffsets_, false, modelPatience_);
		}
		BoundaryPolicy(String consensus_, String models_, float scoreA_, boolean adaptive_, float floor_, float topFrac_, float qFrac_, int[] stopOffsets_, boolean trna_){
			this(consensus_, models_, scoreA_, adaptive_, floor_, topFrac_, qFrac_, stopOffsets_, trna_, -1);
		}
		private BoundaryPolicy(String consensus_, String models_, float scoreA_, boolean adaptive_, float floor_, float topFrac_, float qFrac_, int[] stopOffsets_, boolean trna_, int modelPatience_){
			assert((trna_ || consensus_!=null && models_!=null) && stopOffsets_!=null)
				: "Generic factories honor CWD names; tRNA uses resource roots only and retains its own boundary adapter";
			NcrnaPatience.validate(modelPatience_);
			assert(!trna_ || modelPatience_==-1) : "The independent tRNA caller does not use generic ncRNA verifier patience";
			consensus=consensus_;models=models_;scoreA=scoreA_;floor=floor_;topFrac=topFrac_;stopOffsets=stopOffsets_;
			adaptive=adaptive_;qFrac=qFrac_;trna=trna_;
			modelPatience=modelPatience_;
		}
		final String consensus, models;
		final boolean adaptive, trna;
		final float scoreA, floor, topFrac, qFrac;
		final int[] stopOffsets;
		final int modelPatience;
	}
	private NcrnaFamilyRegistry(){}
}
