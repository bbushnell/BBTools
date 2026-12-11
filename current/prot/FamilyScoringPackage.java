package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.Locale;
import java.util.TreeSet;

import ddl.DDLPentamerBlacklist;
import ddl.DDLFamilySearch.StructuralInputs;
import ddl.DDLDimerDiagonal;
import ddl.ProteinKmerGeometry;
import fileIO.ByteFile;
import parse.LineParser1;
import parse.Parse;
import shared.Resources;
import structures.ByteBuilder;

/** Resolves one classifier recipe without changing its scoring policy.
 * @author Brian, Keqing
 */
public final class FamilyScoringPackage{

	/** Bind a recipe file or a directory containing classifier.config; validate component pins. */
	public FamilyScoringPackage(Path source) throws Exception{
		this(source,FamilyCalibration.VerificationMode.SHA80);
	}

	/** Explicit structural loading trusts declared byte identities while retaining schema,
	 * roster and observable file-stability checks, including explicit filtered packages.
	 * Construction, loading and verification share single-threaded tracking state;
	 * loaded classifiers still provide their ordinary independent workers. */
	public FamilyScoringPackage(Path source,FamilyCalibration.VerificationMode verificationMode_) throws Exception{
		require(source!=null && verificationMode_!=null,"Package binding needs a path and explicit verification policy");
		verificationMode=verificationMode_;
		structuralInputs=verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL ?
			new StructuralInputs() : null;
		final CompactSource compact=compactFamily(source,structuralInputs);
		compactFamily=compact==null ? null : compact.family;
		compactReference=compact==null ? null : compact.reference;
		if(compact!=null){
			require(structuralInputs!=null,
				"Compact package resources carry structural identity; use explicit structural loading");
			compactRoot=compact.family.getParent().getParent().toAbsolutePath().normalize();
			path=compact.family.toAbsolutePath().normalize();
			if(Files.notExists(path,LinkOption.NOFOLLOW_LINKS)){throw missingCompactFamily(path);}
			structuralInputs.track(path);
			fingerprint="unmeasured";
			compactHeader=readCompactHeader(path);
			bindCompactPackage();
			gcInputs=null; memberRange=MemberLengthRange.from(options);
			scoring=FamilyAlignmentScoring.residue(resolveMatrix(options)); matrix=scoring.residueMatrix;
			structuralInputs.verify();
			return;
		}
		compactRoot=null; compactHeader=null;
		path=(Files.isDirectory(source) ? source.resolve("classifier.config") : source).toAbsolutePath().normalize();
		if(Files.notExists(path,LinkOption.NOFOLLOW_LINKS)){throw missingLegacyComponent(path,"recipe");}
		require(Files.isRegularFile(path),"Missing classifier package recipe: "+path);
		if(structuralInputs!=null){structuralInputs.track(path);fingerprint="unmeasured";}
		else{fingerprint=DigestSuffix.file(path.toString());}
		final ByteFile input=ByteFile.makeByteFile(path.toString(),false);
		try{
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				final String text=new String(line,StandardCharsets.UTF_8).trim();
				require(!text.startsWith(FamilyEval.EXPERIMENTAL_PRELUDE) || FamilyEval.isTestMode(),
					"EXPERIMENTAL evaluation artifacts are not release-eligible; ordinary package loading refuses them");
				if(text.isEmpty() || text.startsWith("#")){continue;}
				final String[] pair=Parse.splitOnFirst(text,'=');
				require(pair.length==2,"Package recipe requires key=value: "+text);
				final String key=pair[0].trim().toLowerCase(Locale.ROOT),value=pair[1].trim();
				require(!key.isEmpty() && !value.isEmpty() && options.put(key,value)==null,
					"Empty or duplicate package option: "+key);
			}
		}finally{require(!input.close(),"Failed reading classifier package: "+path);}
		final String declaredVerification=options.remove("verification");
		require(declaredVerification==null || structuralInputs!=null && declaredVerification.equals("structural"),
			"An inherited-identity package requires explicit structural loading; default loading cannot certify it");
		FamilyNegativePercentile.validateBlendOptions(options);
		normalizeStructuralLabels(options);
		FamilyBlacklistBinding.requireOfficialOptions(options);
		FamilyBlacklistBinding.validateOptions(options,verificationMode);
		require(structuralInputs==null || !options.containsKey("blacklist") ||
			FamilyBlacklistBinding.structuralFileGeometry(options),
			"Structural file-backed filtering requires a supported explicit full-word geometry");
		if(options.containsKey("mode")){
			require("search".equals(options.remove("mode")),"Evaluation requires an ordinary search package");
		}
		for(String key:REQUIRED){require(options.containsKey(key),"Package must explicitly specify "+key);}
		validateRankingOptions(options,verificationMode);
		gcInputs=options.containsKey("familygc") ?
			(structuralInputs==null ? new StructuralInputs() : structuralInputs) : null;
		memberRange=MemberLengthRange.from(options);
		for(String key:PATHS){
			if(!options.containsKey(key)){
				require(!options.containsKey(key+"sha80"),"Package fingerprint has no path: "+key);
				continue;
			}
			final Path value=path.getParent().resolve(options.get(key)).normalize();
			if(Files.notExists(value,LinkOption.NOFOLLOW_LINKS)){throw missingLegacyComponent(value,key);}
			require(Files.isRegularFile(value),"Missing package component "+key+": "+value);
			options.put(key,value.toString());
			if(gcInputs!=null && (key.equals("familygc") || key.equals("familygcmap") || key.equals("familygcpolicy"))){
				gcInputs.track(value);
			}
			final String expected=options.get(key+"sha80");
			if(structuralInputs!=null){
				if(expected!=null && !"unmeasured".equals(expected)){
					DigestSuffix.requireSuffix(expected,"Inherited package component "+key);
				}
				structuralInputs.track(value);
			}else{
				final String actual=DigestSuffix.file(value.toString());
				require(expected==null || expected.equals(actual),"Package component fingerprint differs: "+key);
				options.put(key+"sha80",actual);
			}
		}
		scoring=resolveScoring(options); matrix=scoring.residueMatrix;
		if(structuralInputs!=null){structuralInputs.verify();}
		if(gcInputs!=null && gcInputs!=structuralInputs){gcInputs.verify();}
	}

	/** Structural mode never establishes or recomputes payload byte identity. */
	public FamilyCalibration.VerificationMode verificationMode(){return verificationMode;}

	/** Detached resolved metadata for resource discovery/output protection. Loading
	 * must still use this package; editing this copy never changes its policy. */
	public HashMap<String,String> resolvedOptions(){return new HashMap<String,String>(options);}

	/** Immutable compact metadata, or null for a legacy recipe. Reading it does not load families. */
	public FamilyCompactCodec.Header compactHeader(){return compactHeader;}
	/** Detached roster of the compact family file and its three resolved shared resources.
	 * Callers must protect these files from output aliases and retain verify() checks. */
	public Path[] compactInputs(){
		require(compactFamily!=null && compactInputs!=null,"Compact input discovery requires a compact package");
		return compactInputs.clone();
	}
	/** Reloadable reference pointer used to reach a compact family, or null for direct/legacy sources. */
	public Path compactReference(){return compactReference;}

	/** Compact evaluation outputs must not alias or nest under the immutable package. */
	public void protectCompactOutput(Path output) throws Exception{
		if(compactFamily==null){return;}
		require(output!=null,"Compact output protection requires a destination");
		require(!Files.exists(output,LinkOption.NOFOLLOW_LINKS),
			"Compact evaluation output directory already exists: "+output);
		final Path rootReal=compactRoot.toRealPath();
		Path existing=output.toAbsolutePath().normalize().getParent();
		while(existing!=null && !Files.exists(existing,LinkOption.NOFOLLOW_LINKS)){
			existing=existing.getParent();
		}
		require(existing!=null,"Compact evaluation output needs an existing parent");
		final Path parentReal=existing.toRealPath();
		require(!parentReal.startsWith(rootReal),
			"Compact evaluation output cannot write inside the compact package root: "+output);
	}

	/** Versioned pointer to the original compact family file; effective run policy is recorded separately. */
	ByteBuilder compactReferenceRecipe(){
		require(compactFamily!=null,"Only compact packages emit compact references");
		return new ByteBuilder(COMPACT_REFERENCE_MAGIC).tab().append(COMPACT_REFERENCE_VERSION).nl()
			.append("view=").append(required(compactHeader,"view")).nl()
			.append("family=").append(path.toString()).nl();
	}

	/** Load the same immutable classifier used by FamilyEval, without applying a margin override. */
	public FamilyTailCascade.LoadedClassifier load(int threads) throws Exception{
		assert(threads>0) : "Each classifier worker needs a positive configured thread budget";
		return loadSelected(options,threads);
	}

	/** Explicit shortlist comparison; clone the recipe before loading so the source policy stays immutable. */
	public FamilyTailCascade.LoadedClassifier loadWithTop(int threads,int top) throws Exception{
		require(top>0 && threads>0,"An explicit shortlist cap and worker count must be positive");
		return loadWithOverrides(threads,top,-1);
	}
	/** Runtime admission overrides preserve the fitted parent and its terminal cutoffs. */
	public FamilyTailCascade.LoadedClassifier loadWithOverrides(int threads,int top,int ddlReject) throws Exception{
		require(threads>0 && top>=0 && ddlReject>=-1,
			"Overrides need positive workers, optional positive cap and optional nonnegative raw-hit floor");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		if(top>0){selected.put("top",Integer.toString(top));}
		if(ddlReject>=0){selected.put("ddlreject",Integer.toString(ddlReject));}
		return loadSelected(selected,threads);
	}

	/** Fractional floors retain their exact value through this double overload. */
	public FamilyTailCascade.LoadedClassifier loadWithOverrides(int threads,int top,double ddlReject) throws Exception{
		require(threads>0 && top>=0 && ddlReject>=-1,
			"Overrides need positive workers, optional positive cap and optional nonnegative raw-hit floor");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		if(top>0){selected.put("top",Integer.toString(top));}
		if(ddlReject>=0){selected.put("ddlreject",FamilyTailCascade.formatDdlFloor(ddlReject));}
		return ddlReject>=0 ? loadRuntimeFloorSelected(selected,threads) : loadSelected(selected,threads);
	}

	/** Consensus-lookup probes alter only the supplementary runtime index and fixed cap/floor controls. */
	public FamilyTailCascade.LoadedClassifier loadWithConsensusLookup(int threads,int top,double ddlReject,
			String consensusLookup,int consensusDiagonalTolerance) throws Exception{
		require(threads>0 && top>0 && ddlReject>=0 && consensusLookup!=null &&
				consensusDiagonalTolerance>=0 && consensusDiagonalTolerance<=100,
			"Consensus lookup overrides need positive workers/top, a nonnegative floor and tolerance0..100");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		selected.put("top",Integer.toString(top));
		selected.put("ddlreject",FamilyTailCascade.formatDdlFloor(ddlReject));
		selected.put("consensuslookup",consensusLookup);
		selected.put("consensusdiagtolerance",Integer.toString(consensusDiagonalTolerance));
		return loadSelected(selected,threads);
	}

	/** Unindexed consensus-row probes keep the saved H stream and attach only diagnostic diagonal scoring. */
	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScan(int threads,int top,double ddlReject,
			double diagonalWeight,int diagonalFilterHits,int diagonalFilterSpan) throws Exception{
		return loadWithConsensusRowScan(threads,top,ddlReject,diagonalWeight,diagonalFilterHits,diagonalFilterSpan,0);
	}

	/** Selects only the auxiliary diagonal key geometry, leaving the saved H index untouched. */
	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScan(int threads,int top,double ddlReject,
			double diagonalWeight,int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK) throws Exception{
		return loadWithConsensusRowScan(threads,top,ddlReject,diagonalWeight,diagonalFilterHits,
			diagonalFilterSpan,diagonalRowK,false,0);
	}

	/** Runtime floor and optional H tier change admission only, never the saved terminal parent. */
	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScan(int threads,int top,double ddlReject,
			double diagonalWeight,int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK,
			boolean diagonalFilterTiered,double diagonalFilterBelowHits) throws Exception{
		return loadWithConsensusRowScan(threads,top,ddlReject,diagonalWeight,diagonalFilterHits,
			diagonalFilterSpan,diagonalRowK,"graded",diagonalFilterTiered,diagonalFilterBelowHits);
	}

	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScan(int threads,int top,double ddlReject,
			double diagonalWeight,int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK,
			String diagonalStreak,boolean diagonalFilterTiered,double diagonalFilterBelowHits) throws Exception{
		return loadWithConsensusRowScan(threads,top,ddlReject,diagonalWeight,diagonalFilterHits,
			diagonalFilterSpan,diagonalRowK,diagonalStreak,DDLDimerDiagonal.DEFAULT_GRADUATED.toString(),
			diagonalFilterTiered,diagonalFilterBelowHits);
	}

	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScan(int threads,int top,double ddlReject,
			double diagonalWeight,int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK,
			String diagonalStreak,String diagonalGraduated,
			boolean diagonalFilterTiered,double diagonalFilterBelowHits) throws Exception{
		require(threads>0 && top>0 && ddlReject>=0 && Double.isFinite(diagonalWeight) && diagonalWeight>=0 &&
				diagonalFilterHits>=0 && diagonalFilterSpan>=0,
			"Consensus row-scan probes need positive workers/top, nonnegative floor, weight and X/Y filter");
		final HashMap<String,String> selected=consensusRowScanOptions(top,ddlReject,diagonalWeight,
			diagonalFilterHits,diagonalFilterSpan,diagonalRowK,diagonalStreak,diagonalGraduated);
		if(diagonalFilterTiered){
			require(Double.isFinite(diagonalFilterBelowHits) && diagonalFilterBelowHits>0,
				"diagonalfilterbelow must be finite and positive");
			selected.put("diagonalfilterbelow",Double.toString(diagonalFilterBelowHits));
		}
		return loadRuntimeFloorSelected(selected,threads);
	}

	/** Transient pseudo ranking over the saved admitted candidates; fitted gates stay unchanged. */
	public FamilyTailCascade.LoadedClassifier loadWithPseudoRanking(final int threads,final int top,
			final double ddlReject,final String mode,final double weight)throws Exception{
		final FamilyAssignmentOptions.PseudoRank selectedMode=FamilyAssignmentOptions.PseudoRank.parse(mode);
		require(threads>0 && top>0 && Double.isFinite(ddlReject) && ddlReject>=0 &&
			Double.isFinite(weight) && weight>=0,"Pseudo loading needs valid workers, shortlist, floor and weight");
		require(selectedMode==FamilyAssignmentOptions.PseudoRank.ADDITIVE || weight==0,
			"Only additive pseudo ranking accepts a nonzero weight");
		final HashMap<String,String> selected=selectedMode==FamilyAssignmentOptions.PseudoRank.OFF ?
			sharedAssignmentControlOptions(top,ddlReject) : consensusRowScanOptions(top,ddlReject,0,0,0,4);
		selected.put("pseudorank",selectedMode.name().toLowerCase(Locale.ROOT));
		selected.put("pseudoweight",Double.toString(weight));
		return loadRuntimeFloorSelected(selected,threads);
	}

	/** Ordinary shared-assignment replay with no extra consensus-row diagnostics attached. */
	public FamilyTailCascade.LoadedClassifier loadSharedAssignmentControl(int threads,int top,double ddlReject)
			throws Exception{
		require(threads>0 && top>0 && ddlReject>=0,
			"Shared-assignment controls need positive workers/top and a nonnegative floor");
		return loadSelected(sharedAssignmentControlOptions(top,ddlReject),threads);
	}

	public FamilyTailCascade.LoadedClassifier loadSharedAssignmentControlWithDerivedFamilyGcPenalty(
			int threads,int top,double ddlReject,FamilyGcPenalty penalty)throws Exception{
		require(threads>0 && top>0 && ddlReject>=0,
			"Shared-assignment controls need positive workers/top and a nonnegative floor");
		require(penalty!=null,"Derived GC loading requires an explicit complete family binding");
		require(compactFamily==null,"Compact family packages embed GC and cannot bind a derived GC sidecar");
		require(!options.containsKey("familygc"),"Derived GC must not combine with a package-local GC sidecar");
		final HashMap<String,String> selected=sharedAssignmentControlOptions(top,ddlReject);
		return bindNegativeThresholds(loadPreTerminalSelected(selected,threads).withFamilyGcPenalty(penalty),
			negativeThresholdParentOptions(selected));
	}

	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScanWithDerivedFamilyGcPenalty(
			int threads,int top,double ddlReject,double diagonalWeight,int diagonalFilterHits,
			int diagonalFilterSpan,FamilyGcPenalty penalty)throws Exception{
		return loadWithConsensusRowScanWithDerivedFamilyGcPenalty(threads,top,ddlReject,diagonalWeight,
			diagonalFilterHits,diagonalFilterSpan,0,penalty);
	}

	/** Derived GC still attaches before terminal gates; diagonal geometry remains a transient probe. */
	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScanWithDerivedFamilyGcPenalty(
			int threads,int top,double ddlReject,double diagonalWeight,int diagonalFilterHits,
			int diagonalFilterSpan,int diagonalRowK,FamilyGcPenalty penalty)throws Exception{
		return loadWithConsensusRowScanWithDerivedFamilyGcPenalty(threads,top,ddlReject,diagonalWeight,
			diagonalFilterHits,diagonalFilterSpan,diagonalRowK,"graded",penalty);
	}

	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScanWithDerivedFamilyGcPenalty(
			int threads,int top,double ddlReject,double diagonalWeight,int diagonalFilterHits,
			int diagonalFilterSpan,int diagonalRowK,String diagonalStreak,FamilyGcPenalty penalty)throws Exception{
		return loadWithConsensusRowScanWithDerivedFamilyGcPenalty(threads,top,ddlReject,diagonalWeight,
			diagonalFilterHits,diagonalFilterSpan,diagonalRowK,diagonalStreak,
			DDLDimerDiagonal.DEFAULT_GRADUATED.toString(),penalty);
	}

	public FamilyTailCascade.LoadedClassifier loadWithConsensusRowScanWithDerivedFamilyGcPenalty(
			int threads,int top,double ddlReject,double diagonalWeight,int diagonalFilterHits,
			int diagonalFilterSpan,int diagonalRowK,String diagonalStreak,String diagonalGraduated,
			FamilyGcPenalty penalty)throws Exception{
		require(threads>0 && top>0 && ddlReject>=0 && Double.isFinite(diagonalWeight) && diagonalWeight>=0 &&
				diagonalFilterHits>=0 && diagonalFilterSpan>=0,
			"Consensus row-scan probes need positive workers/top, nonnegative floor, weight and X/Y filter");
		require(penalty!=null,"Derived GC loading requires an explicit complete family binding");
		require(compactFamily==null,"Compact family packages embed GC and cannot bind a derived GC sidecar");
		require(!options.containsKey("familygc"),"Derived GC must not combine with a package-local GC sidecar");
		final HashMap<String,String> selected=consensusRowScanOptions(top,ddlReject,diagonalWeight,
			diagonalFilterHits,diagonalFilterSpan,diagonalRowK,diagonalStreak,diagonalGraduated);
		return bindNegativeThresholds(loadPreTerminalSelected(selected,threads).withFamilyGcPenalty(penalty),
			negativeThresholdParentOptions(selected));
	}

	private HashMap<String,String> consensusRowScanOptions(int top,double ddlReject,double diagonalWeight,
			int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK){
		return consensusRowScanOptions(top,ddlReject,diagonalWeight,diagonalFilterHits,diagonalFilterSpan,
			diagonalRowK,"graded");
	}

	private HashMap<String,String> consensusRowScanOptions(int top,double ddlReject,double diagonalWeight,
			int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK,String diagonalStreak){
		return consensusRowScanOptions(top,ddlReject,diagonalWeight,diagonalFilterHits,diagonalFilterSpan,
			diagonalRowK,diagonalStreak,DDLDimerDiagonal.DEFAULT_GRADUATED.toString());
	}

	private HashMap<String,String> consensusRowScanOptions(int top,double ddlReject,double diagonalWeight,
			int diagonalFilterHits,int diagonalFilterSpan,int diagonalRowK,String diagonalStreak,
			String diagonalGraduated){
		require(diagonalRowK==0 || diagonalRowK==4 || diagonalRowK==5,
			"Auxiliary diagonal rows use stored geometry(0), direct K4, or direct K5");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		selected.put("top",Integer.toString(top));
		selected.put("ddlreject",FamilyTailCascade.formatDdlFloor(ddlReject));
		selected.put("sharedassignment","t");
		selected.put("consensusrowscan","t");
		selected.put("diagonalweight",Double.toString(diagonalWeight));
		selected.put("diagonalfilterhits",Integer.toString(diagonalFilterHits));
		selected.put("diagonalfilterspan",Integer.toString(diagonalFilterSpan));
		if(diagonalStreak==null || diagonalStreak.equals("graded")){selected.remove("diagonalstreak");}
		else{selected.put("diagonalstreak",diagonalStreak);}
		final String canonicalGraduated=
			DDLDimerDiagonal.GraduatedParameters.parse(diagonalGraduated).toString();
		if(canonicalGraduated.equals(DDLDimerDiagonal.DEFAULT_GRADUATED.toString())){
			selected.remove("diagonalgraduated");
		}else{
			selected.put("diagonalgraduated",canonicalGraduated);
		}
		selected.remove("diagonalfilterbelow");
		if(diagonalRowK==0){selected.remove("diagonalrowk");}
		else{selected.put("diagonalrowk",Integer.toString(diagonalRowK));}
		return selected;
	}

	private HashMap<String,String> sharedAssignmentControlOptions(int top,double ddlReject){
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		selected.put("top",Integer.toString(top));
		selected.put("ddlreject",FamilyTailCascade.formatDdlFloor(ddlReject));
		selected.put("sharedassignment","t");
		selected.put("consensusrowscan","f");
		selected.remove("pseudorank");selected.remove("pseudoweight");
		selected.put("diagonalweight","0");
		selected.put("diagonalfilterhits","0");
		selected.put("diagonalfilterspan","0");
		selected.remove("diagonalrowk");
		selected.remove("diagonalfilterbelow");
		return selected;
	}

	/** Actual member rows bound into the loaded search index, including replacement-profile packages. */
	char[][] loadMemberRows(FamilyTailCascade.SearchConfig config) throws Exception{
		require(config!=null && config.families!=null,"Loaded member rows require a validated classifier");
		if(!options.containsKey("ddlprofiles")){
			final char[][] rows=new char[config.families.length][];
			for(int i=0;i<rows.length;i++){
				require(config.families[i].ddl!=null && config.families[i].ddl.length==config.width,
					"Embedded DDL row differs from the loaded index width");
				rows[i]=config.families[i].ddl.clone();
			}
			return rows;
		}
		return FamilyTailCascade.loadReplacementRows(config.families,
			Paths.get(options.get("ddlprofiles")).toAbsolutePath().normalize(),config.geometry,
			config.positionMode,config.partitions,config.overlap,config.blacklist,config.width,structuralInputs);
	}

	/** Explicit evaluator-only policy; preserve the package and every non-GC scoring option.
	 * FamilyEval records this override separately from its original-package reference.
	 */
	FamilyTailCascade.LoadedClassifier loadForEvaluationWithoutGc(int threads,int top,double ddlReject)throws Exception{
		require(threads>0 && top>=0 && ddlReject>=-1,
			"Evaluation overrides need positive workers, optional positive cap and optional nonnegative raw-hit floor");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		if(top>0){selected.put("top",Integer.toString(top));}
		if(ddlReject>=0){selected.put("ddlreject",FamilyTailCascade.formatDdlFloor(ddlReject));}
		for(String key:GC_RANKING){selected.remove(key);}
		selected.remove("gcfilter");selected.remove("gc_z");selected.remove("familygcp");
		selected.remove("familygcpolicy");selected.remove("familygcpolicysha80");
		FamilyGcPolicyCodec.removeFields(selected);
		final FamilyTailCascade.LoadedClassifier result=ddlReject>=0 ?
			loadRuntimeFloorSelected(selected,threads) : loadSelected(selected,threads);
		require(!result.usesFamilyGcPenalty(),"An explicit GC-off evaluation must not retain GC ranking or filtering");
		return result;
	}

	/** Preserve default loading exactly; propagate the explicit structural context through every file reader. */
	private FamilyTailCascade.LoadedClassifier loadSelected(HashMap<String,String> selected,int threads)throws Exception{
		return bindNegativeThresholds(loadPreTerminalSelected(selected,threads),negativeThresholdParentOptions(selected));
	}

	/** Only explicit runtime-floor entry points may restore these fitted-policy fields.
	 * Every other terminal-parent option and dependency remains strictly checked.
	 */
	private FamilyTailCascade.LoadedClassifier loadRuntimeFloorSelected(HashMap<String,String> selected,int threads)throws Exception{
		require(FamilySumAdmission.Policy.parse(selected.get("sumadmission"))==FamilySumAdmission.Policy.OFF,
			"A fixed runtime admission-floor override cannot combine with summed occupancy admission");
		require(compactFamily==null || selected.get("ddlreject").equals(options.get("ddlreject")),
			"Runtime admission-floor overrides require a direct classifier recipe; compact floors remain embedded");
		final HashMap<String,String> parent=negativeThresholdParentOptions(selected);
		parent.put("ddlreject",options.get("ddlreject"));
		parent.put("top",options.get("top"));
		final FamilyTailCascade.LoadedClassifier loaded=loadPreTerminalSelected(selected,threads);
		final FamilyTailCascade.SearchConfig config=loaded.config();
		require(config.sumAdmission==null && config.hitFloors==null && config.familyAdmission==null &&
			!config.lengthScaledShortAdmission,
			"A fixed runtime admission-floor override cannot replace family-specific admission policies");
		return bindNegativeThresholds(loaded,parent);
	}
	/** Load ranking and family-side filters, leaving terminal negative gates to the final caller-owned step. */
	private FamilyTailCascade.LoadedClassifier loadPreTerminalSelected(HashMap<String,String> selected,int threads)throws Exception{
		if(compactFamily!=null){
			structuralInputs.verify();
			final FamilyCompactLoader.Loaded loaded=FamilyCompactLoader.load(compactFamily.toString(),threads,1000000);
			final ProteinKmerGeometry geometry=ProteinKmerGeometry.make(Integer.parseInt(selected.get("k")),
				selected.get("aabits"));
			final DDLPentamerBlacklist blacklist=DDLPentamerBlacklist.loadReducedStructural(
				Paths.get(selected.get("blacklist")),"unmeasured",
				Integer.parseInt(selected.get("blacklistwords")),geometry,selected.get("blacklistprovenance"));
			final FamilyTailCascade.LoadedClassifier result=
				FamilyTailCascade.loadCompactCallable(selected,threads,loaded,blacklist);
			structuralInputs.verify(); return result;
		}
		if(gcInputs!=null){gcInputs.verify();}
		if(structuralInputs==null){
			return bindRanking(FamilyTailCascade.loadCallable(baseOptions(selected),threads),
				selected,verificationMode,gcInputs);
		}
		structuralInputs.verify();
		final FamilyTailCascade.LoadedClassifier base=FamilyTailCascade.loadCallableStructural(
			baseOptions(selected,verificationMode),threads,structuralInputs);
		final FamilyTailCascade.LoadedClassifier result=bindRanking(base,selected,verificationMode,gcInputs);
		structuralInputs.verify();return result;
	}
	/** Attach a caller-side derived GC sidecar before terminal negative gates.
	 * The original package recipe remains GC-off, so frozen negative thresholds are
	 * still validated against their unchanged calibration-time resource record.
	 */
	public FamilyTailCascade.LoadedClassifier loadWithDerivedFamilyGcPenalty(int threads,
			FamilyGcPenalty penalty)throws Exception{
		require(penalty!=null,"Derived GC loading requires an explicit complete family binding");
		require(compactFamily==null,"Compact family packages embed GC and cannot bind a derived GC sidecar");
		require(!options.containsKey("familygc"),"Derived GC must not combine with a package-local GC sidecar");
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		return bindNegativeThresholds(
			loadPreTerminalSelected(selected,threads).withFamilyGcPenalty(penalty),selected);
	}
	/** The absent option returns the original object; explicit replacement is applied last. */
	private static FamilyTailCascade.LoadedClassifier bindNegativeThresholds(FamilyTailCascade.LoadedClassifier parent,
			HashMap<String,String> selected)throws Exception{
		final String path=selected.get(FamilyNegativePercentile.KEY);
		return path==null ? parent : FamilyNegativePercentile.load(Paths.get(path),parent,selected);
	}

	/** Runtime probe overrides are not part of the frozen terminal-gate parent policy. */
	private HashMap<String,String> negativeThresholdParentOptions(final HashMap<String,String> selected){
		final HashMap<String,String> result=new HashMap<String,String>(selected);
		for(String key:RUNTIME_PROBE){
			if(options.containsKey(key)){result.put(key,options.get(key));}
			else{result.remove(key);}
		}
		return result;
	}

	/** Structural package recipes may omit component byte pins; make the
	 * unmeasured identity explicit before downstream loaders require a label for
	 * every supplied file. */
	private void normalizeStructuralLabels(HashMap<String,String> source){
		if(structuralInputs==null){return;}
		for(String key:PATHS){
			if(source.containsKey(key) && !source.containsKey(key+"sha80")){
				source.put(key+"sha80","unmeasured");
			}
		}
	}

	/** Removes only the wrapper binding; alignment mode/span remain loader-validated options. */
	static HashMap<String,String> baseOptions(HashMap<String,String> source){
		return baseOptions(source,FamilyCalibration.VerificationMode.SHA80);
	}
	/** Resolve immutable score units from exactly one resource or portable binding.
	 * An absent selector preserves historical BLOSUM62; a named custom matrix cannot fall back.
	 */
	public static ProteinSubstitutionMatrix resolveMatrix(HashMap<String,String> source){
		require(source!=null,"Matrix selection requires explicit options");
		final String name=source.get("matrix"),file=source.get("matrixfile"),binding=source.get("matrixbinding");
		require(file==null || binding==null,"Choose matrixfile or matrixbinding, not both");
		require(file!=null || !source.containsKey("matrixfilesha80"),"Matrix fingerprint requires a resource path");
		if(name==null){
			require(file==null && binding==null,"Matrix resource/binding requires an explicit matrix selector");
			return ProteinSubstitutionMatrix.BLOSUM62;
		}
		require(ProteinSubstitutionMatrix.supportedSelector(name),"Unknown matrix selector: "+name);
		if(binding!=null){
			final ProteinSubstitutionMatrix result=ProteinSubstitutionMatrix.parseBinding(binding);
			require(result.name.equals(name),"Matrix selector and embedded scores disagree");return result;
		}
		return ProteinSubstitutionMatrix.load(name,file);
	}
	/** Resolve the complete alignment scoring descriptor. Legacy recipes bind residue matrices
	 * through matrix/matrixbinding; PODSUM recipes bind one portable scoring descriptor.
	 */
	public static FamilyAlignmentScoring resolveScoring(HashMap<String,String> source){
		require(source!=null,"Scoring selection requires explicit options");
		final String binding=source.get("scoringbinding");
		if(binding==null){return FamilyAlignmentScoring.residue(resolveMatrix(source));}
		require(!source.containsKey("matrix") && !source.containsKey("matrixfile") &&
				!source.containsKey("matrixfilesha80") && !source.containsKey("matrixbinding"),
			"Choose scoringbinding or residue matrix options, not both");
		final FamilyAlignmentScoring scoring=FamilyAlignmentScoring.parseBinding(binding);
		scoring.requireAlignmentIdentity();
		return scoring;
	}
	/** New preparation selects the current default and records portable scores explicitly.
	 * Call after preparation has pinned external matrix inputs. Historical deserialization
	 * deliberately continues to call resolveMatrix, whose absent selector means BLOSUM62.
	 */
	static ProteinSubstitutionMatrix resolveNewWorkMatrix(HashMap<String,String> source){
		require(source!=null,"New matrix selection requires explicit options");
		if(!source.containsKey("matrix")){
			require(!source.containsKey("matrixfile") && !source.containsKey("matrixfilesha80") &&
				!source.containsKey("matrixbinding"),"Matrix resource/binding requires an explicit matrix selector");
			source.put("matrix",ProteinSubstitutionMatrix.DEFAULT_NAME);
		}
		final ProteinSubstitutionMatrix matrix=resolveMatrix(source);
		source.remove("matrixfile");source.remove("matrixfilesha80");
		source.put("matrixbinding",matrix.binding());
		return matrix;
	}
	/** Explicit structural loading validates labels before removing the wrapper-only ranking fields. */
	static HashMap<String,String> baseOptions(HashMap<String,String> source,FamilyCalibration.VerificationMode mode){
		validateRankingOptions(source,mode);
		FamilyNegativePercentile.validateBlendOptions(source);
		final HashMap<String,String> result=new HashMap<String,String>(source);
		for(String key:RANKING){result.remove(key);}
		for(String key:GC_RANKING){result.remove(key);}
		result.remove("familygcp");
		result.remove("familygcpolicy");result.remove("familygcpolicysha80");
		result.remove(FamilyNegativePercentile.KEY);result.remove(FamilyNegativePercentile.KEY+"sha80");
		result.remove(FamilyNegativePercentile.BLEND_A);result.remove(FamilyNegativePercentile.BLEND_B);
		return result;
	}

	/** Compact Q76 packages use one families.tsv per view plus shared package-root resources. */
	private void bindCompactPackage() throws Exception{
		require(compactHeader.get("familygcpolicy")==null && compactHeader.get("familygcpolicysha80")==null,
			"Compact GC policies must be embedded completely, not supplied through an ignored policy-file locator");
		require(Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS),
			"Missing compact classifier family file: "+path);
		final String view=path.getParent().getFileName().toString();
		require(("short".equals(view) || "tails".equals(view)) && view.equals(compactHeader.get("view")),
			"Compact family view must match its short/ or tails/ directory");
		final Path rootReal=compactRoot.toRealPath();
		final Path alphabet=resolveCompactResource(rootReal,"alphabet");
		final Path blacklist=resolveCompactResource(rootReal,"blacklist");
		final Path matrixResource=resolveCompactResource(rootReal,"matrixresource");
		structuralInputs.track(alphabet);
		structuralInputs.track(blacklist);
		structuralInputs.track(matrixResource);
		compactInputs=new Path[]{path,alphabet,blacklist,matrixResource};
		options.put("aabits",readCompactAlphabet(alphabet));
		copyCompactKeys("top","k","seed","width","ddlreject","ddlaccept","cosine","rankingfeatures",
			"scalarscale","scalargates","scalarz","identityacceptfloor","blosumacceptfloor",
			"partitions","overlap","blacklistk","blacklistmode","blacklistwords","blacklistprovenance",
			"indexearlyreject","alignmentmode","alignmentminspan","alignmentminpaired",
			"heuristic","minqueryaa","maxqueryaa","familygclambda","familygcp","gcfilter","gc_z",
			"minmemberaa","maxmemberaa","consensuslookup","consensusdiagtolerance",
			"memberweight","consensusweight","diagonalweight","consensusrowscan",
			"diagonalfilterhits","diagonalfilterspan","diagonalfilterbelow","diagonalrowk",
			"diagonalstreak","diagonalgraduated","sharedassignment");
		if(FamilyGcPolicyCodec.hasFields(compactHeader.fields)){
			FamilyGcPolicyCodec.rejectLegacyFields(compactHeader.fields);
			final FamilyGcPolicy policy=FamilyGcPolicyCodec.readFields(compactHeader.fields);
			FamilyGcPolicyCodec.requireInterval(policy,Integer.parseInt(required(compactHeader,"minqueryaa")),
				Integer.parseInt(required(compactHeader,"maxqueryaa")));
			options.putAll(FamilyGcPolicyCodec.policyFields(compactHeader.fields));
		}
		options.put("positionmode","fixed");
		options.put("blacklist",blacklist.toString());
		options.put("matrix",required(compactHeader,"matrix"));
		final ProteinSubstitutionMatrix loaded=ProteinSubstitutionMatrix.load(options.get("matrix"),
			matrixResource.toString());
		require(loaded.binding().equals(required(compactHeader,"matrixbinding")),
			"Compact package matrix resource differs from the embedded binding");
		options.put("matrixbinding",loaded.binding());
	}

	/** Shared locators are package-root relative and may not escape by syntax or symlink. */
	private Path resolveCompactResource(Path rootReal,String key) throws Exception{
		final String value=required(compactHeader,key);
		final Path relative=Paths.get(value);
		require(!relative.isAbsolute() && value.charAt(0)!='?',
			"Compact "+key+" must be relative to the package root");
		final Path resolved=compactRoot.resolve(relative).normalize();
		require(resolved.startsWith(compactRoot),"Compact "+key+" escapes the package root: "+value);
		if(Files.notExists(resolved,LinkOption.NOFOLLOW_LINKS)){
			// A missing child must not hide an existing parent symlink escaping the package.
			Path parent=resolved.getParent();
			while(parent!=null && Files.notExists(parent,LinkOption.NOFOLLOW_LINKS)){parent=parent.getParent();}
			require(parent!=null && Files.isDirectory(parent) && parent.toRealPath().startsWith(rootReal),
				"Compact "+key+" does not resolve within the package root: "+value);
			throw new Resources.MissingResourceException("\nERROR: Required compact BBGAP "+key+
				" resource not found: "+resolved+"\nRestore the small resources supplied with BBTools under "+
				compactRoot+", preserving the filenames declared by the family header.\n"+
				"Obtain the matching BBTools release from https://github.com/bbushnell/BBTools/releases/\n");
		}
		final Path real=resolved.toRealPath();
		require(real.startsWith(rootReal) && Files.isRegularFile(real),
			"Compact "+key+" does not resolve to an in-package regular file: "+value);
		return real;
	}

	private static FamilyCompactCodec.Header readCompactHeader(Path file) throws Exception{
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		final byte[][] lines=new byte[FamilyCompactCodec.LINES_PER_RECORD][];
		try{
			for(int i=0;i<lines.length;i++){
				lines[i]=input.nextLine();
				require(lines[i]!=null,"Incomplete compact header: "+file);
			}
			return FamilyCompactCodec.parseHeader(lines,0,new LineParser1('\t'));
		}finally{require(!input.close(),"Failed reading compact header: "+file);}
	}

	private static String readCompactAlphabet(Path file) throws Exception{
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		try{
			final byte[] first=input.nextLine(),second=input.nextLine();
			require(first!=null && new String(first,StandardCharsets.US_ASCII).equals("#bbgap_alphabet_config\t1") &&
				second!=null,"Compact alphabet resource is missing its schema or mapping");
			final String[] pair=Parse.splitOnFirst(new String(second,StandardCharsets.US_ASCII),'=');
			require(pair.length==2 && pair[0].equals("aabits") && input.nextLine()==null,
				"Compact alphabet resource must contain one aabits mapping");
			return pair[1];
		}finally{require(!input.close(),"Failed reading compact alphabet: "+file);}
	}

	private void copyCompactKeys(String... keys){
		for(String key:keys){
			final String value=compactHeader.get(key);
			if(value!=null){options.put(key.toLowerCase(Locale.ROOT),value);}
		}
	}

	private static CompactSource compactFamily(Path source,StructuralInputs tracker)throws Exception{
		final Path path=source.toAbsolutePath().normalize();
		if(isCompactFamily(path) && Files.exists(path,LinkOption.NOFOLLOW_LINKS)){
			require(Files.isRegularFile(path),"Compact family file must be regular: "+path);
		}
		if(!Files.isDirectory(source)){
			if(isCompactFamily(path)){return new CompactSource(path,null);}
			if(compactView(path) && Files.notExists(path,LinkOption.NOFOLLOW_LINKS)){
				throw missingCompactFamily(path.resolve("families.tsv.gz"));
			}
			final CompactSource reference=compactReference(path,tracker);
			if(reference!=null){return reference;}
			final String name=path.getFileName().toString();
			require(!(name.equals("families.tsv") || name.equals("families.tsv.gz")),
				"Compact family files must be under short/ or tails/: "+path);
			return null;
		}
		final Path compressed=path.resolve("families.tsv.gz");
		if(compactView(path) && Files.isRegularFile(compressed)){return new CompactSource(compressed,null);}
		final Path plain=path.resolve("families.tsv");
		if(compactView(path) && Files.isRegularFile(plain)){return new CompactSource(plain,null);}
		if(compactView(path)){
			require(!Files.exists(compressed,LinkOption.NOFOLLOW_LINKS) && !Files.exists(plain,LinkOption.NOFOLLOW_LINKS),
				"Compact family view contains a nonregular family entry: "+path);
		}
		if(compactView(path) && Files.notExists(compressed,LinkOption.NOFOLLOW_LINKS) &&
			Files.notExists(plain,LinkOption.NOFOLLOW_LINKS) &&
			Files.notExists(path.resolve("classifier.config"),LinkOption.NOFOLLOW_LINKS)){
			throw missingCompactFamily(compressed);
		}
		final boolean hasShort=Files.exists(path.resolve("short").resolve("families.tsv.gz")) ||
			Files.exists(path.resolve("short").resolve("families.tsv"));
		final boolean hasTails=Files.exists(path.resolve("tails").resolve("families.tsv.gz")) ||
			Files.exists(path.resolve("tails").resolve("families.tsv"));
		require(!hasShort && !hasTails,
			"Compact package roots are ambiguous; select short/families.tsv.gz or tails/families.tsv.gz");
		return null;
	}

	/** Names the archive for an absent compact view; existing malformed files still reach their parser. */
	private static Resources.MissingResourceException missingCompactFamily(Path file){
		assert(isCompactFamily(file)) : "Archive guidance requires a recognized short/tails family-file path";
		final String view=file.getParent().getFileName().toString();
		final String archive=view.equals("short") ? "bbgap_short_v1.tar" : "bbgap_tails_v1.tar";
		return new Resources.MissingResourceException("\nERROR: Required BBGAP "+view+
			" family resource not found: "+file+"\n"+Resources.bbgapDownloadInstructions(archive));
	}

	/** Legacy recipes are user-produced artifacts, not files supplied by the compact-view archives. */
	private static Resources.MissingResourceException missingLegacyComponent(Path file,String role){
		return new Resources.MissingResourceException("\nERROR: Required classifier package "+role+
			" not found: "+file+"\nRestore or regenerate the complete legacy classifier package with its original producer,\n"+
			"including classifier.config and every component named by that recipe.\n"+
			"For distributed BBGAP families, obtain the compact SHORT or TAILS archive from\n"+
			"https://github.com/bbushnell/BBTools/releases/ and select its short/families.tsv.gz\n"+
			"or tails/families.tsv.gz with in=. Compact archives do not recreate a custom legacy package.\n");
	}

	private static CompactSource compactReference(Path source,StructuralInputs tracker)throws Exception{
		if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS)){return null;}
		if(tracker!=null){tracker.track(source);}
		final ByteFile input=ByteFile.makeByteFile1(source.toString(),false);
		try{
			final byte[] first=input.nextLine();
			if(first==null){return null;}
			final String magic=new String(first,StandardCharsets.US_ASCII);
			if(magic.startsWith(COMPACT_REFERENCE_MAGIC+"\t")){
				require(magic.equals(COMPACT_REFERENCE_MAGIC+"\t"+COMPACT_REFERENCE_VERSION),
					"Unsupported compact reference version: "+magic);
			}else{return null;}
			require(tracker!=null,"Compact reference pointers require explicit structural loading");
			tracker.track(source);
			final HashMap<String,String> fields=new HashMap<String,String>();
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				final String text=new String(line,StandardCharsets.US_ASCII);
				final String[] pair=Parse.splitOnFirst(text,'=');
				require(pair.length==2 && pair[0].length()>0 && pair[1].length()>0 &&
					fields.put(pair[0],pair[1])==null,"Compact reference requires unique key=value rows");
			}
			require(fields.size()==2 && fields.containsKey("view") && fields.containsKey("family"),
				"Compact reference requires exactly view and family rows");
			final String view=fields.get("view");
			require(view.equals("short") || view.equals("tails"),"Compact reference has an unsupported view: "+view);
			final Path target=Paths.get(fields.get("family"));
			require(target.isAbsolute() && target.normalize().equals(target),
				"Compact reference family must be a normalized absolute path");
			require(isCompactFamily(target) && target.getParent().getFileName().toString().equals(view),
				"Compact reference must target its exact compact view family file");
			return new CompactSource(target,source);
		}finally{require(!input.close(),"Failed reading compact reference: "+source);}
	}

	/** Recognizes view filenames without treating a filesystem root as a named file. */
	private static boolean isCompactFamily(Path path){
		if(path==null || path.getFileName()==null){return false;}
		final String name=path.getFileName().toString();
		return (name.equals("families.tsv") || name.equals("families.tsv.gz")) &&
			compactView(path.getParent());
	}

	private static boolean compactView(Path dir){
		if(dir==null || dir.getFileName()==null){return false;}
		final String name=dir.getFileName().toString();
		return name.equals("short") || name.equals("tails");
	}

	private static String required(FamilyCompactCodec.Header header,String key){
		final String value=header.get(key);
		require(value!=null && value.length()>0,"Compact package header missing "+key);
		return value;
	}

	/** Adds the recipe's pinned common pivot to the already loaded index; never loads a second classifier. */
	static FamilyTailCascade.LoadedClassifier bindRanking(FamilyTailCascade.LoadedClassifier base,
			HashMap<String,String> source)throws Exception{
		return bindRanking(base,source,FamilyCalibration.VerificationMode.SHA80);
	}
	/** Resident preparation explicitly propagates input verification without changing ranking policy. */
	static FamilyTailCascade.LoadedClassifier bindRanking(FamilyTailCascade.LoadedClassifier base,
			HashMap<String,String> source,FamilyCalibration.VerificationMode verificationMode)throws Exception{
		return bindRanking(base,source,verificationMode,null);
	}
	/** GC callers retain this tracker through final verification; no implicit untracked resident load. */
	static FamilyTailCascade.LoadedClassifier bindRanking(FamilyTailCascade.LoadedClassifier base,
			HashMap<String,String> source,FamilyCalibration.VerificationMode verificationMode,
			StructuralInputs gcTracker)throws Exception{
		require(verificationMode!=null,"Ranking needs an explicit verification policy");
		validateRankingOptions(source,verificationMode);
		if(!source.containsKey("heuristic")){return base;}
		//Legacy sidecars permit short-family medians even when no construction-member interval was recorded.
		final MemberLengthRange metadataRange=source.containsKey(MemberLengthRange.MIN_KEY) ||
			source.containsKey(MemberLengthRange.MAX_KEY) ? MemberLengthRange.from(source) : MemberLengthRange.LEGACY_CAPACITY;
		final FamilyTailCascade.LoadedClassifier ranked=base.withHeuristicRanking(new FamilyHeuristicScore(base,
			java.nio.file.Paths.get(source.get("lengthmedians")),
			source.get("lengthmedianssha80"),java.nio.file.Paths.get(source.get("familyhydro")),source.get("familyhydrosha80"),
			Integer.parseInt(source.get("minqueryaa")),Integer.parseInt(source.get("maxqueryaa")),
			source.get("heuristic"),verificationMode,metadataRange));
		if(!source.containsKey("familygc")){return ranked;}
		require(gcTracker!=null,"GC package loading requires an explicitly retained input-stability tracker");
		if(verificationMode==FamilyCalibration.VerificationMode.SHA80){verifyGcIdentities(source);}
		final FamilyGcPenalty penalty;
		if(source.containsKey("familygcpolicy")){
			final FamilyGcPolicy policy=FamilyGcPolicyCodec.read(Paths.get(source.get("familygcpolicy")),gcTracker);
			final int minimum=Integer.parseInt(source.get("minqueryaa")), maximum=Integer.parseInt(source.get("maxqueryaa"));
			FamilyGcPolicyCodec.requireInterval(policy,minimum,maximum);
			penalty=FamilyGcInputs.loadTailStats(Paths.get(source.get("familygc")),Paths.get(source.get("familygcmap")),
				Integer.parseInt(source.get("familygcfamilies")),Long.parseLong(source.get("familygcmembers")),
				minimum,maximum,policy,gcTracker);
		}else{
			penalty=FamilyGcInputs.load(Paths.get(source.get("familygc")),Paths.get(source.get("familygcmap")),
				Integer.parseInt(source.get("familygcfamilies")),Long.parseLong(source.get("familygcmembers")),
				Double.parseDouble(source.get("familygclambda")),gcTracker)
				.withExponent(FamilyGcPenalty.parseExponent(source.get("familygcp")));
		}
		if(verificationMode==FamilyCalibration.VerificationMode.SHA80){verifyGcIdentities(source);}
		return ranked.withPackagedFamilyGcPenalty(penalty);
	}

	/** Explicit caller ranking policy for a resident preparation, without metadata paths or GC. */
	public static final class RankingBinding{
		public static RankingBinding disabled(){return new RankingBinding(false,null,0,0);}
		public static RankingBinding heuristic(final String arm,final int minimumQueryAa,final int maximumQueryAa){
			validateHeuristicPolicy(arm,minimumQueryAa,maximumQueryAa);
			return new RankingBinding(true,arm,minimumQueryAa,maximumQueryAa);
		}
		private RankingBinding(final boolean enabled_,final String arm_,final int min_,final int max_){
			enabled=enabled_;arm=arm_;minQueryAa=min_;maxQueryAa=max_;
		}
		public boolean enabled(){return enabled;}
		final boolean enabled;
		final String arm;
		final int minQueryAa,maxQueryAa;
	}

	/** Binds measured live-order values without re-reading median/KD sidecars.
	 * Temporary numeric vectors are detached again by the existing scorer's metadata constructor.
	 */
	static FamilyTailCascade.LoadedClassifier bindRanking(final FamilyTailCascade.LoadedClassifier base,
			final RankingBinding policy,final FamilyHeuristicMetadata metadata)throws Exception{
		require(base!=null && policy!=null,"Resident ranking requires a loaded classifier and explicit policy");
		if(!policy.enabled){
			require(metadata==null,"Disabled resident ranking cannot silently discard supplied metadata");
			return base;
		}
		validateHeuristicPolicy(policy.arm,policy.minQueryAa,policy.maxQueryAa);
		final FamilyReference[] families=base.config().families;
		require(metadata!=null && metadata.families()==families.length && metadata.hasHydrophobicity(),
			"Resident common-pivot ranking needs complete live median and KD metadata");
		final double[] medians=new double[families.length],hydro=new double[families.length];
		for(int ordinal=0;ordinal<families.length;ordinal++){
			final FamilyReference family=families[ordinal];
			require(family.rank==metadata.rank(ordinal) && family.members==metadata.members(ordinal) &&
				family.id.equals(metadata.id(ordinal)),"Resident ranking metadata must retain exact live ID, physical rank and member count");
			medians[ordinal]=metadata.median(ordinal);hydro[ordinal]=metadata.hydrophobicity(ordinal);
		}
		return base.withHeuristicRanking(new FamilyHeuristicScore(base,medians,hydro,
			policy.minQueryAa,policy.maxQueryAa,policy.arm,metadata.memberRange));
	}

	/** Shared policy checks; file-specific bundle and identity validation remains on the file path. */
	private static void validateHeuristicPolicy(final String arm,final int min,final int max){
		require("hitfourth_h020_c150".equals(arm),"A packaged heuristic must use the released common pivot");
		require(min>=1 && max>=min && max<=Integer.MAX_VALUE-8,
			"Packaged ranking requires an explicit positive query interval fitting Java arrays");
	}
	/** Strict loading verifies the recipe's content identities on both sides of the GC read. */
	private static void verifyGcIdentities(HashMap<String,String> source){
		for(String key:new String[]{"familygc","familygcmap","familygcpolicy"}){
			if(!source.containsKey(key)){continue;}
			require(source.get(key+"sha80").equals(DigestSuffix.file(source.get(key))),"GC resource fingerprint differs: "+key);
		}
	}

	/** Complete bindings are explicit; partially specified or silently ignored ranking inputs are errors. */
	static void validateRankingOptions(HashMap<String,String> source){
		validateRankingOptions(source,FamilyCalibration.VerificationMode.SHA80);
	}
	/** Structural callers may declare new metadata unmeasured; omitted policy remains strict SHA80. */
	static void validateRankingOptions(HashMap<String,String> source,FamilyCalibration.VerificationMode mode){
		require(source!=null && mode!=null,"Ranking binding requires a recipe and explicit verification policy");
		final boolean enabled=source.containsKey("heuristic");
		for(String key:RANKING){
			require(source.containsKey(key)==enabled,"Heuristic recipe requires all ranking fields together: "+key);
		}
		final boolean gc=source.containsKey("familygc");
		final boolean complete=source.containsKey("familygcpolicy");
		require(!FamilyGcPolicyCodec.hasFields(source), "Direct recipes bind a policy file; embedded GC fields belong to compact headers");
		require(!complete || gc, "Complete GC policy requires its measured family observations and map");
		require(complete || !source.containsKey("familygcpolicysha80"), "GC policy identity requires its policy file");
		if(complete){FamilyGcPolicyCodec.rejectLegacyFields(source);}
		require(!source.containsKey("familygcp") || gc,"GC exponent requires its complete optional GC resource bundle");
		FamilyGcPenalty.parseExponent(source.get("familygcp"));
		for(String key:GC_RANKING){
			if(complete && key.equals("familygclambda")){continue;}
			require(source.containsKey(key)==gc,"GC recipe requires its complete optional resource bundle: "+key);
		}
		require(!gc || enabled,"GC ranking requires the released heuristic resource bundle");
		if(gc){
			final int families=Integer.parseInt(source.get("familygcfamilies"));
			final long members=Long.parseLong(source.get("familygcmembers"));
			require(families>0 && members>=families,"GC recipe must declare a complete nonempty family/member population");
			if(!complete){
				final double coefficient=Double.parseDouble(source.get("familygclambda"));
				require(Double.isFinite(coefficient) && coefficient>=0,"GC recipe coefficient must be finite and nonnegative");
			}
			for(String key:new String[]{"familygcsha80","familygcmapsha80"}){
				final String identity=source.get(key);
				require(identity!=null && (identity.matches("[0-9a-f]{20}") ||
					mode==FamilyCalibration.VerificationMode.STRUCTURAL && identity.equals("unmeasured")),
					"GC resource requires a valid identity under "+mode+": "+key);
			}
			if(complete){
				final String identity=source.get("familygcpolicysha80");
				require(identity!=null && (identity.matches("[0-9a-f]{20}") ||
					mode==FamilyCalibration.VerificationMode.STRUCTURAL && identity.equals("unmeasured")),
					"Complete GC policy requires a declared identity under the selected verification mode");
			}
		}
		if(!enabled){return;}
		final int min=Integer.parseInt(source.get("minqueryaa")),max=Integer.parseInt(source.get("maxqueryaa"));
		validateHeuristicPolicy(source.get("heuristic"),min,max);
		for(String key:new String[]{"lengthmedianssha80","familyhydrosha80"}){
			final String identity=source.get(key);
			require(identity!=null && (identity.matches("[0-9a-f]{20}") ||
				mode==FamilyCalibration.VerificationMode.STRUCTURAL && identity.equals("unmeasured")),
				"Packaged member metadata requires a valid declared identity under "+mode+": "+key);
		}
	}

	/** Small copied policy map supports truthful evaluator reporting of inherited package settings. */
	HashMap<String,String> rankingOptions(){
		final HashMap<String,String> result=new HashMap<String,String>();
		if(compactFamily!=null){
			result.putAll(FamilyGcPolicyCodec.policyFields(options));
			for(String key:new String[]{"heuristic","minqueryaa","maxqueryaa",
					"familygclambda","familygcp","gcfilter","gc_z"}){
				if(options.containsKey(key)){result.put(key,options.get(key));}
			}
			return result;
		}
		for(String key:RANKING){if(options.containsKey(key)){result.put(key,options.get(key));}}
		for(String key:GC_RANKING){if(options.containsKey(key)){result.put(key,options.get(key));}}
		if(options.containsKey("familygcp")){result.put("familygcp",options.get("familygcp"));}
		for(String key:new String[]{"familygcpolicy","familygcpolicysha80"}){
			if(options.containsKey(key)){result.put(key,options.get(key));}
		}
		return result;
	}

	/** Binds one frozen rank model to a classifier loaded from this package.
	 * This does not enable it: callers select an explicit ranking mode afterward.
	 */
	public FamilyLengthScore bindLengthRanking(FamilyTailCascade.LoadedClassifier classifier,Path model,
			String modelPin,Path medians,String medianPin) throws Exception{
		return bindLengthRanking(classifier,model,modelPin,medians,medianPin,
			FamilyCalibration.VerificationMode.SHA80,null);
	}

	/** Paired structural evaluation retains one explicit tracker through every ranking input. */
	FamilyLengthScore bindLengthRanking(FamilyTailCascade.LoadedClassifier classifier,Path model,
			String modelPin,Path medians,String medianPin,FamilyCalibration.VerificationMode mode,
			StructuralInputs lengthInputs) throws Exception{
		require(mode==verificationMode && (mode==FamilyCalibration.VerificationMode.STRUCTURAL)==(lengthInputs!=null),
			"Length-model binding mode must match its package and structural tracker");
		require(classifier!=null && options.containsKey("ddlprofiles") && options.containsKey("ddlprofilessha80"),
			"Length ranking requires this package's loaded classifier and pinned replacement profiles");
		verify();
		return new FamilyLengthScore(classifier.config(),java.nio.file.Paths.get(options.get("ddlprofiles")),
			options.get("ddlprofilessha80"),model,modelPin,medians,medianPin,mode,lengthInputs);
	}

	/** Stable resolved recipe for a reproducible run; resource controls stay outside it. */
	ByteBuilder recipe(){
		return recipe(null,null);
	}

	/** Replaces only the final gate-record component; ranking dependencies stay pinned. */
	ByteBuilder recipe(Path references,String referencePin){
		return recipe(references,referencePin,-1);
	}
	/** Records the effective shortlist without rewriting the frozen source recipe. */
	ByteBuilder recipeWithTop(int top){
		require(top>0,"Recorded shortlist cap must be positive");
		return recipe(null,null,top);
	}
	private ByteBuilder recipe(Path references,String referencePin,int top){
		return recipe(references,referencePin,top,-1);
	}
	/** Resolved recipe records the same independent fixed overrides actually supplied to the loader. */
	ByteBuilder recipeWithOverrides(int top,double ddlReject){
		require(top>=0 && ddlReject>=-1,"Recorded overrides must use the loader's cap and raw-hit floor domains");
		return recipe(null,null,top,ddlReject);
	}
	private ByteBuilder recipe(Path references,String referencePin,int top,double ddlReject){
		require(compactFamily==null,"Compact packages do not emit legacy classifier.config");
		require(references==null ? referencePin==null : Files.isRegularFile(references) && referencePin!=null &&
			(referencePin.matches("[0-9a-f]{20}") || structuralInputs!=null && referencePin.equals("unmeasured")),
			"A new reference component needs its file and sha80, or explicit unmeasured identity in structural mode");
		final ByteBuilder out=new ByteBuilder("# package=").append(path.toString()).nl();
		out.append("# package_sha80=").append(fingerprint).nl();
		if(structuralInputs!=null){out.append("verification=structural").nl();}
		for(String key:new TreeSet<String>(options.keySet())){
			if(key.equals("matrixfile") || key.equals("matrixfilesha80")){continue;}
			final String value=references!=null && key.equals("familyreferences") ?
				references.toAbsolutePath().normalize().toString() :
				references!=null && key.equals("familyreferencessha80") ? referencePin :
				top>0 && key.equals("top") ? Integer.toString(top) :
				ddlReject>=0 && key.equals("ddlreject") ? FamilyTailCascade.formatDdlFloor(ddlReject) : options.get(key);
			out.append(key).append('=').append(value).nl();
		}
		if(options.containsKey("matrix") && !options.containsKey("matrixbinding")){
			out.append("matrixbinding=").append(matrix.binding()).nl();
		}
		return out;
	}

	/** Default mode rechecks content identities. Structural mode checks observed
	 * metadata for recipe, direct components and loaded nested profiles; it cannot
	 * establish byte identity or detect changes hidden by identical metadata. */
	public void verify() throws Exception{
		if(compactFamily!=null){
			structuralInputs.verify();
			return;
		}
		if(gcInputs!=null){gcInputs.verify();}
		if(structuralInputs!=null){structuralInputs.verify();return;}
		require(fingerprint.equals(DigestSuffix.file(path.toString())),"Classifier recipe changed during evaluation");
		for(String key:PATHS){
			if(options.containsKey(key)){
				require(options.get(key+"sha80").equals(DigestSuffix.file(options.get(key))),
					"Classifier component changed during evaluation: "+key);
			}
		}
	}

	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}
	final Path path;
	final String fingerprint;
	private final Path compactFamily,compactRoot,compactReference;
	private final FamilyCompactCodec.Header compactHeader;
	/** Assigned once during compact construction; never exposed without copying the array. */
	private Path[] compactInputs;
	private final FamilyAlignmentScoring scoring;
	private final ProteinSubstitutionMatrix matrix;
	private final FamilyCalibration.VerificationMode verificationMode;
	private final StructuralInputs structuralInputs;
	private final StructuralInputs gcInputs;
	/** Provenance of the fitted members; does not restrict evaluation-query lengths. */
	public final MemberLengthRange memberRange;
	private final HashMap<String,String> options=new HashMap<String,String>();
	private static final String[] PATHS={"familyreferences","ddlprofiles","scalarbounds","blacklist",
		"lengthmedians","familyhydro","matrixfile","familygc","familygcmap","familygcpolicy","negativethresholds"};
	private static final String[] RANKING={"heuristic","lengthmedians","lengthmedianssha80","familyhydro",
		"familyhydrosha80","minqueryaa","maxqueryaa"};
	private static final String[] GC_RANKING={"familygc","familygcsha80","familygcmap","familygcmapsha80",
		"familygcfamilies","familygcmembers","familygclambda"};
	private static final String[] RUNTIME_PROBE={"sharedassignment","consensusrowscan","diagonalweight",
		"diagonalfilterhits","diagonalfilterspan","diagonalfilterbelow","diagonalrowk",
		"diagonalstreak","diagonalgraduated","pseudorank","pseudoweight"};
	private static final String[] REQUIRED={"familyreferences","top","k","seed","width","ddlreject","ddlaccept",
		"cosine","rankingfeatures","scalargates","identityacceptfloor","blosumacceptfloor","indexearlyreject"};
	private static final String COMPACT_REFERENCE_MAGIC="#bbgap_compact_classifier_reference",
		COMPACT_REFERENCE_VERSION="1";

	private static final class CompactSource{
		CompactSource(Path family_,Path reference_){
			family=family_; reference=reference_;
		}

		final Path family,reference;
	}
}
