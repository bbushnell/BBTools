package prot;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.Locale;

import ddl.DDLFamilySearch.StructuralInputs;
import ddl.DDLDimerDiagonal;
import fileIO.ByteStreamWriter;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prot.FamilyPanelRunner.Panel;
import prot.FamilyPanelRunner.PanelCounts;
import shared.Resources;
import shared.Shared;
import structures.ByteBuilder;

/** Evaluates labeled protein panels through the existing deployed classifier.
 * One loaded index and worker pool serve every panel; counts do not need replay TSVs.
 * Optional benchmarkrepeats reuses the classifier and reports repeated work separately from scientific counts.
 * @author Brian, Keqing, Fischl
 */
public final class FamilyEval{
	private String requestedMatrix;

	/** Explicit ordinary evaluation policy; already-bound ranking is never replaced. */
	public static final class EvaluationOptions{
		public EvaluationOptions(final double margin_,final int threads_,final int inputThreads_,
				final int minimum_,final int maximum_,final boolean admission_,final boolean ranks_,
				final boolean sharedWork_){
			require(Double.isFinite(margin_) && margin_>=0 && threads_>0 && inputThreads_>0 &&
				minimum_>=0 && maximum_>=minimum_,"Evaluation requires finite absolute margin, workers and ordered bounds");
			margin=margin_;threads=threads_;inputThreads=inputThreads_;minimum=minimum_;maximum=maximum_;
			admission=admission_;ranks=ranks_;sharedWork=sharedWork_;
		}
		public final double margin;
		public final int threads,inputThreads,minimum,maximum;
		public final boolean admission,ranks,sharedWork;
	}

	/** Real requested report directory, separate from the report-free scoring call. */
	public static final class Outputs{
		public Outputs(final Path directory_){
			require(directory_!=null && directory_.isAbsolute(),"Resident evaluation reports require an absolute directory");
			directory=directory_.normalize();
		}
		public final Path directory;
	}

	/** Completed counters retain their one classifier but no input peptide arrays. */
	public static final class EvaluationResult{
		private EvaluationResult(final FamilyEval owner_,final FamilyTailCascade.LoadedClassifier classifier_,
				final Scored scored_){owner=owner_;classifier=classifier_;scored=scored_;}
		public long queries(final int panel){return scored.runner.completedQueries(panel);}
		public long accepted(final int panel){return scored.runner.acceptedQueries(panel);}
		public long familyAccepts(final int panel,final int family){return scored.runner.familyAccepts(panel,family);}
		public long terminalQueries(final int panel,final String stage){return scored.runner.terminalQueries(panel,stage);}
		public long sharedAlignmentCalls(final int panel){return scored.runner.sharedAlignmentCalls(panel);}
		public double marginScale(){return owner.effectiveMarginScale;}
		private final FamilyEval owner;
		private final FamilyTailCascade.LoadedClassifier classifier;
		private final Scored scored;
		private boolean publicationAttempted;
	}

	/** Scores a loaded raw parent through the ordinary worker path without globals, loaders or files. */
	public static EvaluationResult evaluateResident(final FamilyTailCascade.LoadedClassifier rawParent,
			final Panel[] panels,final EvaluationOptions options,final StructuralInputs inputs,
			final PrintStream log)throws Exception{
		requireResidentParent(rawParent);
		final FamilyEval tool=new FamilyEval(rawParent,panels,options,inputs,log);
		tool.verifyPanels();rawParent.verifyHeuristicRanking();
		final FamilyTailCascade.LoadedClassifier view=rawParent.withEvaluationMarginScale(options.margin);
		final Scored scored=tool.score(view);
		tool.verifyPanels();view.verifyHeuristicRanking();
		return new EvaluationResult(tool,view,scored);
	}

	/** Publication is one-use; failure leaves no successful completion and never changes gates. */
	public static void publish(final EvaluationResult result,final Outputs outputs)throws Exception{
		require(result!=null && outputs!=null && !result.publicationAttempted && !Files.exists(outputs.directory),
			"Resident evaluation publication needs an unused result and fresh destination");
		result.owner.verifyPanels();result.classifier.verifyHeuristicRanking();
		result.publicationAttempted=true;
		result.owner.output=outputs.directory;
		Files.createDirectory(outputs.directory);
		final Scored s=result.scored;
		result.owner.writeReports(null,result.classifier,s.runner,s.total,s.start,s.cpu,s.wall,s.benchmarkCpu,s.benchmarkWall);
	}

	/** Deliberately narrow ordinary parent contract; no loader or hidden view conversion is permitted. */
	static void requireResidentParent(final FamilyTailCascade.LoadedClassifier parent){
		require(parent!=null && parent.familyCount()>0,"Resident scoring needs a live loaded parent");
		final FamilyTailCascade.SearchConfig c=parent.config();
		require(c.margins==null && c.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20 &&
			c.familyGcPenalty==null && c.lengthPolicy==null && c.lengthRanking==null && c.hitFloors==null &&
			c.familyAdmission==null && !c.lengthScaledShortAdmission && c.inverseRarityRanking==null &&
			!c.union && c.truth==null && !c.candidateOnly && !c.floorAudit && c.identityLowerReduction==0,
			"Resident scoring requires raw monomer gates without evaluation, GC, learned-admission or diagnostic views");
	}

	/** Preloaded state bypasses PreParser and every process-global setting in the CLI constructor. */
	private FamilyEval(final FamilyTailCascade.LoadedClassifier parent,final Panel[] supplied,
			final EvaluationOptions options,final StructuralInputs inputs,final PrintStream log)throws Exception{
		require(options!=null && inputs!=null && log!=null && supplied!=null && supplied.length>0,
			"Resident evaluation needs explicit policy, original tracker, logger and panels");
		verificationMode=FamilyCalibration.VerificationMode.STRUCTURAL;evaluationGcOff=false;
		packagePath=null;output=null;outstream=log;threads=options.threads;inputThreads=options.inputThreads;
		memberMultiplier=0;
		panels=supplied.clone();panelInputs=inputs;panelInputs.verify();residentEvaluation=true;
		minQueryAa=options.minimum;maxQueryAa=options.maximum;queryBounds=true;
		marginScale=effectiveMarginScale=options.margin;admissionStats=options.admission;
		acceptingRankStats=options.ranks;sharedAlignmentStats=options.sharedWork;
		require(!sharedAlignmentStats || parent.config().sharedAssignment,
			"Shared work reporting requires a shared-assignment classifier");
		final FamilyHeuristicScore ranking=parent.config().heuristicRanking;
		if(ranking!=null){
			heuristic=ranking.armName();
			require(heuristic.equals("hitfourth_h020_c150") && minQueryAa==ranking.minQueryLength() &&
				maxQueryAa==ranking.maxQueryLength(),"Resident evaluation must retain the parent's pivot and query bounds");
		}
		final HashSet<String> names=new HashSet<String>();final HashSet<Path> paths=new HashSet<Path>();
		boolean positive=false;
		for(Panel panel:panels){
			require(panel!=null && panel.verificationMode==verificationMode && panel.expectedQueries>0 &&
				names.add(panel.name) && paths.add(panel.path),"Resident panels need unique names/paths and complete structural populations");
			require(!panel.positive || !positive,"At most one positive panel is supported");
			require(panel.positive==panel.name.equals("positive") && (!panel.positive || panel==panels[0]),
				"The reserved positive panel name and first position must agree with its role");
			positive|=panel.positive;panel.verify();panelInputs.track(panel.path);
		}
	}

	public static void main(String[] args) throws Exception{
		try{
			final FamilyEval tool=new FamilyEval(args);
			try{tool.process();}finally{Shared.closeStream(tool.outstream);}
		}catch(Resources.MissingResourceException e){
			System.err.print(e.getMessage());
			System.exit(1);
		}
	}

	public FamilyEval(String[] args){
		final PreParser pp=new PreParser(args,getClass(),false);
		outstream=pp.outstream;
		ReadWrite.ZIPLEVEL=9; ReadWrite.FORCE_BGZIP=true; ReadWrite.USE_BGZIP=true;
		final Parser parser=new Parser();
		String positive=null,negatives=null,names=null,positivePin=null,negativePins=null;
		String verification=null,positiveCount=null,negativeCounts=null,evaluationGc=null;boolean metadataSpecified=false;
		for(String arg:pp.args){
			final String[] pair=Parse.splitOnFirst(arg,'=');
			final String key=pair[0].toLowerCase(Locale.ROOT),value=pair.length>1 ? pair[1] : null;
			if(Arrays.asList("lengthmodel","lengthmodelsha80","lengthmedians","lengthmedianssha80",
				"familyhydro","familyhydrosha80","pairedscales").contains(key)){
				metadataSpecified=true;
			}
			if(key.equals("testmode")){
				require(value!=null,"testmode requires an explicit boolean value");
				requestedTestMode=Parse.parseBoolean(value);
			}else if(key.equals("verification")){
				require(verification==null && ("sha80".equals(value) || "structural".equals(value)),
					"verification requires one explicit sha80 or structural value");
				verification=value;
			}else if(key.equals("evaluationgc")){
				require(evaluationGc==null && ("package".equals(value) || "off".equals(value)),
					"evaluationgc requires one explicit package or off value");
				evaluationGc=value;
			}else if(key.equals("querygc")){
				require(queryGcManifest==null && value!=null && !value.isEmpty(),"querygc requires one explicit manifest path");
				queryGcManifest=Paths.get(value);
				require(queryGcManifest.isAbsolute() && queryGcManifest.normalize().equals(queryGcManifest),
					"querygc requires a normalized absolute path");
			}else if(key.equals("matrix")){
				require(requestedMatrix==null && ProteinSubstitutionMatrix.supportedSelector(value),
					"matrix requires one supported explicit selector: "+value);requestedMatrix=value;
			}else if(key.equals("evaluationdimer")){
				require(evaluationDimer==null && value!=null && !value.isEmpty(),"evaluationdimer requires one explicit Full400 or reduced200 matrix path");
				evaluationDimer=Paths.get(value);
				require(evaluationDimer.isAbsolute() && evaluationDimer.normalize().equals(evaluationDimer),
					"evaluationdimer requires a normalized absolute matrix path");
			}else if(key.equals("identityscale")){
				require(!identityScaleSpecified,"identityscale may be supplied only once");
				identityScale=Double.parseDouble(value);identityScaleSpecified=true;
			}else if(key.equals("identitymaxima") || key.equals("identitymaximareferences") || key.equals("identitymaximabinding")){
				final Path path=Paths.get(floorArgument(value,key));
				require(path.isAbsolute() && path.normalize().equals(path),key+" requires a normalized absolute path");
				if(key.equals("identitymaxima")){
					require(identityMaximaPath==null,"identitymaxima may be supplied only once");identityMaximaPath=path;
				}else if(key.equals("identitymaximareferences")){
					require(identityMaximaReferences==null,"identitymaximareferences may be supplied only once");identityMaximaReferences=path;
				}else{
					require(identityMaximaBinding==null,"identitymaximabinding may be supplied only once");identityMaximaBinding=path;
				}
			}else if(key.equals("identitymaxbuffer")){
				require(!identityMaxBufferSpecified,"identitymaxbuffer may be supplied only once");
				identityMaxBuffer=Double.parseDouble(value);identityMaxBufferSpecified=true;
			}else if(key.equals("identityglobalminimum")){
				require(!identityGlobalMinimumSpecified,"identityglobalminimum may be supplied only once");
				identityGlobalMinimum=Double.parseDouble(value);identityGlobalMinimumSpecified=true;
			}else if(key.equals("identityglobalonly")){
				require(!identityGlobalOnlySpecified,"identityglobalonly may be supplied only once");
				identityGlobalOnly=Parse.parseBoolean(floorArgument(value,key));identityGlobalOnlySpecified=true;
			}else if(key.equals("scorescale")){
				require(!scoreScaleSpecified,"scorescale may be supplied only once");
				scoreScale=Double.parseDouble(value);scoreScaleSpecified=true;
			}else if(key.equals("poscount")){
				require(positiveCount==null && value!=null && !value.isEmpty(),
					"poscount requires one explicit population");
				positiveCount=value;
			}else if(key.equals("negcounts")){
				require(negativeCounts==null && value!=null && !value.isEmpty(),
					"negcounts requires one explicit population list");
				negativeCounts=value;
			}else if(key.equals("pos")){positive=value;}
			else if(key.equals("neg")){negatives=value;}
			else if(key.equals("negnames")){names=value;}
			else if(key.equals("possha80")){positivePin=value;}
			else if(key.equals("negsha80")){negativePins=value;}
			else if(key.equals("insha80")){floorParentPin=floorArgument(value,key);}
			else if(key.equals("floors")){floorPath=floorArgument(value,key);}
			else if(key.equals("floorssha80")){floorPin=floorArgument(value,key);}
			else if(key.equals("fitting")){fittingPath=floorArgument(value,key);}
			else if(key.equals("fittingsha80")){fittingPin=floorArgument(value,key);}
			else if(key.equals("marginscale")){marginScale=Double.parseDouble(value);marginSpecified=true;}
			else if(key.equals("marginsearch")){marginSearch=Parse.parseBoolean(value);}
			else if(key.equals("startband")){
				final String[] bounds=split(value,"startband");
				require(bounds.length==2,"startband requires minimum,maximum rates per million");
				startBand=new double[]{Double.parseDouble(bounds[0]),Double.parseDouble(bounds[1])};
				searchOptions=true;
			}else if(key.equals("marginmaxtrials")){
				marginMaxTrials=Parse.parseIntKMG(value);searchOptions=true;
				require(marginMaxTrials>0,"An explicit marginmaxtrials must be positive");
			}
			// Default-off November 2026 probe: M scales stored member lowers instead
			// of using negative uppers. The accepted 42-row grid in
			// results/member_multiplier_report_20261116 still had 2527.8..12807.75
			// negative ppm at M1.75 and was not adopted.
			else if(key.equals("membermultiplier")){memberMultiplier=Double.parseDouble(value);memberMultiplierSpecified=true;}
			else if(key.equals("paired")){paired=Parse.parseBoolean(value);}
			else if(key.equals("lengthmodel")){model=value;}
			else if(key.equals("lengthmodelsha80")){modelPin=value;}
			else if(key.equals("lengthmedians")){medians=value;}
			else if(key.equals("lengthmedianssha80")){medianPin=value;}
			else if(key.equals("top")){topOverride=Parse.parseIntKMG(value);require(topOverride>0,"top must be positive");}
			else if(key.equals("ddlreject")){
				rejectOverride=FamilyTailCascade.parseDdlFloor(value);
				require(rejectOverride>=0,"ddlreject must be nonnegative");
			}
			else if(key.equals("heuristic")){heuristic=value;heuristicSpecified=true;}
			else if(key.equals("admission")){admission=value;}
			else if(key.equals("admissionstats")){admissionStats=Parse.parseBoolean(value);}
			else if(key.equals("sharedalignmentstats")){sharedAlignmentStats=Parse.parseBoolean(value);}
			else if(key.equals("diagonalrowscan")){diagonalRowScan=Parse.parseBoolean(value);}
			else if(key.equals("diagonalstats")){diagonalStats=Parse.parseBoolean(value);}
			else if(key.equals("diagonalrowk")){diagonalRowK=Parse.parseIntKMG(value);}
			else if(key.equals("diagonalstreak")){diagonalStreak=value;}
			else if(key.equals("diagonalgraduated")){diagonalGraduated=value;}
			else if(key.equals("diagonalweight")){diagonalWeight=Double.parseDouble(value);}
			else if(key.equals("diagonalfilterhits")){diagonalFilterHits=Parse.parseIntKMG(value);}
			else if(key.equals("diagonalfilterspan")){diagonalFilterSpan=Parse.parseIntKMG(value);}
			else if(key.equals("diagonalfilterbelow")){
				require(!diagonalFilterTiered,"diagonalfilterbelow may be supplied only once");
				diagonalFilterBelowHits=Double.parseDouble(value);diagonalFilterTiered=true;
				require(Double.isFinite(diagonalFilterBelowHits) && diagonalFilterBelowHits>0,
					"diagonalfilterbelow must be finite and positive");
			}
			else if(key.equals("acceptingrankstats")){acceptingRankStats=Parse.parseBoolean(value);}
			else if(key.equals("acceptednegativescores")){acceptedNegativeScores=Parse.parseBoolean(value);}
			else if(key.equals("acceptedpositivescores")){acceptedPositiveScores=Parse.parseBoolean(value);}
			else if(key.equals("overhangdiagnostics")){overhangDiagnostics=Parse.parseBoolean(value);}
			else if(key.equals("stagecpu")){stageCpu=Parse.parseBoolean(value);}
			else if(key.equals("benchmarkrepeats")){
				require(value!=null && !value.isEmpty(),"benchmarkrepeats requires an explicit positive count");
				final long repeats;
				try{repeats=Parse.parseKMG(value);}
				catch(RuntimeException invalid){throw new IllegalArgumentException("Invalid benchmarkrepeats: "+value,invalid);}
				require(repeats>=1 && repeats<=Integer.MAX_VALUE,
					"benchmarkrepeats must be within1..2147483647 and include the ordinary first pass");
				benchmarkRepeats=(int)repeats;
			}
			else if(key.equals("familyhydro")){familyHydro=value;}
			else if(key.equals("familyhydrosha80")){hydroPin=value;}
			else if(key.equals("minqueryaa")){
				minQueryAa=Parse.parseIntKMG(value);
				require(minQueryAa>=1,"minqueryaa must be positive");
			}
			else if(key.equals("maxqueryaa")){
				maxQueryAa=Parse.parseIntKMG(value);
				require(maxQueryAa>=1,"maxqueryaa must be positive");
			}
			else if(key.equals("pairedscales")){scaleText=value;}
			else if(key.equals("lengthbins")){lengthEdges=parseLengthBins(value);}
			else if(!parser.parse(arg,key,value)){throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		verificationMode="sha80".equals(verification) ? FamilyCalibration.VerificationMode.SHA80 : FamilyCalibration.VerificationMode.STRUCTURAL;
		require(queryGcManifest==null || structural() && !paired,"Query GC currently requires ordinary structural evaluation with exact panel counts");
		require(parser.in1!=null && parser.out1!=null && (positive!=null || negatives!=null),
			"Require in=classifier_package out=result_directory and at least one of pos= or neg=");
		require(Double.isFinite(marginScale) && marginScale>=0,"marginscale must be finite and nonnegative");
		require(!memberMultiplierSpecified || Double.isFinite(memberMultiplier) && memberMultiplier>=0,
			"membermultiplier must be finite and nonnegative");
		require(!memberMultiplierSpecified || !marginSpecified,
			"membermultiplier and explicit marginscale are mutually exclusive replay modes");
		require("off".equals(heuristic) || "hitfourth_h020_c150".equals(heuristic),
			"heuristic must be off or the released hitfourth_h020_c150 pivot");
		require("fixed".equals(admission) || "short_scaled".equals(admission) || "family_mean".equals(admission),
			"admission must be fixed, short_scaled or family_mean");
		fitted=floorPath!=null || floorPin!=null || floorParentPin!=null || fittingPath!=null || fittingPin!=null;
		evaluationGcOff="off".equals(evaluationGc);
		require(Double.isFinite(diagonalWeight) && diagonalWeight>=0 && diagonalFilterHits>=0 &&
			diagonalFilterSpan>=0 && (diagonalRowK==0 || diagonalRowK==4 || diagonalRowK==5),
			"Diagonal settings require nonnegative C/X/Y and stored geometry(0), direct K4, or direct K5");
		require(diagonalStreak.equals("graded") || diagonalRowK>0,
			"Non-graded diagonal streak modes require direct K4/K5 rows");
		diagonalGraduated=DDLDimerDiagonal.GraduatedParameters.parse(diagonalGraduated).toString();
		require(diagonalRowScan || !diagonalStats && diagonalRowK==0 && diagonalWeight==0 &&
			diagonalFilterHits==0 && diagonalFilterSpan==0 && diagonalStreak.equals("graded") &&
			diagonalGraduated.equals(DDLDimerDiagonal.DEFAULT_GRADUATED.toString()) && !diagonalFilterTiered,
			"Diagonal options require diagonalrowscan=t");
		require(!diagonalRowScan || !paired && !fitted && !marginSearch && !searchOptions &&
			!memberMultiplierSpecified && evaluationDimer==null && !identityScaleSpecified && !scoreScaleSpecified &&
			!identityGlobalOnly && identityMaximaPath==null && !identityMaxBufferSpecified && !identityGlobalMinimumSpecified &&
			!evaluationGcOff && queryGcManifest==null && admission.equals("fixed") && topOverride==0 &&
			!heuristicSpecified && !metadataSpecified && !stageCpu && !overhangDiagnostics && benchmarkRepeats==1 && marginScale==1,
			"Diagonal evaluation preserves the saved SHORT policy and margin1 without fitting, competing overrides or repeats");
		if(identityGlobalOnly || identityMaximaPath!=null || identityMaximaReferences!=null || identityMaximaBinding!=null || identityMaxBufferSpecified || identityGlobalMinimumSpecified){
			require(identityGlobalMinimumSpecified && marginSpecified,
				"Identity evaluation requires an explicit global minimum and original marginscale");
			require(identityGlobalOnly ? identityMaximaPath==null && identityMaximaReferences==null && identityMaximaBinding==null && !identityMaxBufferSpecified :
				identityMaximaPath!=null && identityMaximaReferences!=null && identityMaximaBinding!=null && identityMaxBufferSpecified,
				"Choose either global-only identity evaluation or complete raw/reference/population-binding evidence plus buffer; never both");
			require(Double.isFinite(identityMaxBuffer) && identityMaxBuffer>=0 &&
				Double.isFinite(identityGlobalMinimum) && identityGlobalMinimum>=0 && identityGlobalMinimum<=100,
				"Identity maximum buffer must be finite/nonnegative; global minimum must be within0..100 percent");
			require(structural() && !paired && !memberMultiplierSpecified && !marginSearch && !searchOptions &&
				!fitted && evaluationDimer==null && !identityScaleSpecified && !scoreScaleSpecified &&
				!evaluationGcOff && queryGcManifest==null && admission.equals("fixed") &&
				topOverride==0 && rejectOverride<0 && !heuristicSpecified && !metadataSpecified && requestedMatrix==null,
				"Identity maxima evaluation preserves the original scorer, ranking, admission and margin policy without competing views");
		}
		if(evaluationDimer!=null || identityScaleSpecified || scoreScaleSpecified){
			require(evaluationDimer!=null && identityScaleSpecified && scoreScaleSpecified && marginSpecified,
				"Scaled dimer evaluation requires evaluationdimer, identityscale, scorescale and the explicit parent marginscale");
			require(Double.isFinite(identityScale) && identityScale>0 && identityScale<=1 &&
				Double.isFinite(scoreScale) && scoreScale>0 && scoreScale<=1,
				"Dimer conversion factors must be finite in (0,1]");
			require(structural() && !paired && !memberMultiplierSpecified && !marginSearch && !searchOptions &&
				!fitted && benchmarkRepeats==1 && !evaluationGcOff && queryGcManifest==null &&
				admission.equals("fixed") && topOverride==0 && rejectOverride<0 && !heuristicSpecified &&
				!metadataSpecified && requestedMatrix==null && !stageCpu && !overhangDiagnostics,
				"Scaled dimer evaluation preserves the original parent policy; competing scoring, admission and fitting overrides are unsupported");
		}
		require(!evaluationGcOff || queryGcManifest==null && !paired && !fitted,
			"evaluationgc=off requires ordinary evaluation without querygc, paired ranking or saved floors");
		if(!structural()){require(positiveCount==null && negativeCounts==null,"poscount/negcounts require verification=structural");}
		if(fitted){
			require(floorPath!=null && floorPin!=null && floorParentPin!=null && fittingPath!=null && fittingPin!=null && marginSpecified,
				"Saved floors require floors/floorssha80, fitting/fittingsha80, insha80 and explicit absolute marginscale together");
			require(!paired && benchmarkRepeats==1 && topOverride==0 && rejectOverride<0 && admission.equals("fixed") &&
				!heuristicSpecified && model==null && modelPin==null && medians==null && medianPin==null &&
				familyHydro==null && hydroPin==null && scaleText==null,
				"A saved floor vector permits one frozen-policy evaluation, without scoring overrides or benchmark repeats");
			require(minQueryAa<0 && maxQueryAa<0 || minQueryAa==40 && maxQueryAa==99,
				"Saved short-family floors require the unchanged40..99 query bounds");
			minQueryAa=40;maxQueryAa=99;admissionStats=true;admission="family_fitted";
			verifyFloorFile(floorPath,floorPin);verifyFloorFile(fittingPath,fittingPin);
			require(floorParentPin.matches("[0-9a-f]{20}") || structural() && floorParentPin.equals("unmeasured"),
				"The fitted parent requires a lowercase sha80 or structural unmeasured label");
		}
		if(admission.equals("family_mean")){
			require(!paired && (!heuristicSpecified || heuristic.equals("hitfourth_h020_c150")) && (topOverride==0 || topOverride==50) &&
				(rejectOverride<0 || rejectOverride==6),
				"Family-mean admission requires the released new pivot, top50 and fixed6 parent anchor");
			admissionStats=true;
		}
		if(admission.equals("short_scaled")){
			require(!paired && (!heuristicSpecified || heuristic.equals("hitfourth_h020_c150")) && (topOverride==0 || topOverride==50),
				"Length-scaled short evaluation requires the released new pivot and top50, not learned paired ranking");
			require(minQueryAa<0 && maxQueryAa<0 || minQueryAa==40 && maxQueryAa==99,
				"short_scaled validates every normalized query in40..99; other query ranges are unsupported");
			minQueryAa=40;maxQueryAa=99;admissionStats=true;
			require(rejectOverride<0 || rejectOverride==6,"The scaled floor is anchored at six hits; a different fixed override is a separate comparison");
		}
		require((minQueryAa<0)==(maxQueryAa<0),"minqueryaa and maxqueryaa must be supplied together");
		queryBounds=minQueryAa>0;
		require(marginSearch || !searchOptions,"startband and marginmaxtrials require marginsearch=t");
		require(!marginSearch || structural() && positive==null && negativeCounts!=null && !paired &&
			!marginSpecified && !memberMultiplierSpecified && !fitted && !evaluationGcOff && queryGcManifest==null &&
			benchmarkRepeats==1 && lengthEdges==null && !stageCpu && !overhangDiagnostics && admission.equals("fixed"),
			"Resident margin search requires complete counted negative panels and fixed ordinary admission without competing replay or diagnostic modes");
		require(!queryBounds || maxQueryAa>=minQueryAa && maxQueryAa<=200,"Query bounds must be ordered within1..200; no input filtering is performed");
		require(!paired || benchmarkRepeats==1,"Repeated-work timing supports ordinary evaluation, not paired ranking");
		require(!(acceptedNegativeScores || acceptedPositiveScores) || !paired && !marginSearch && benchmarkRepeats==1,
			"Accepted score reports require one ordinary evaluation, not paired ranking, margin search or benchmark repeats");
		require(!acceptedPositiveScores || positive!=null,"acceptedpositivescores requires an explicitly labeled positive panel");
		if(paired){
			require(!sharedAlignmentStats,"Shared alignment work requires ordinary single-policy evaluation");
			require(!acceptingRankStats,"Accepting-rank telemetry supports ordinary single-policy evaluation only");
			require(!overhangDiagnostics,"Overhang diagnostics require ordinary single-policy frozen evaluation");
			require(!admissionStats,"Admission telemetry is supported by ordinary single-policy evaluation only");
			require(topOverride==0 && rejectOverride<0 && heuristic.equals("off") && familyHydro==null && hydroPin==null && !queryBounds,
				"Paired learned-ranking mode cannot receive ordinary cap, heuristic, KD or query-bound overrides");
			require(lengthEdges==null, "lengthbins currently reports ordinary single-policy evaluation, not paired ranking arms");
			require(!marginSpecified && !memberMultiplierSpecified && (positive==null)!=(negatives==null),
				"Paired evaluation requires positive-only or negative-only panels and pairedscales instead of marginscale or membermultiplier");
			require(model!=null && medians!=null && modelPin!=null && medianPin!=null && scaleText!=null,
				"Paired evaluation requires pinned lengthmodel/lengthmedians and three explicit pairedscales");
			final String[] fields=split(scaleText,"pairedscales");require(fields.length==3,"pairedscales must name OFF,multiply,add1 in that order");
			pairedScales=new double[3];
			for(int a=0;a<3;a++){
				pairedScales[a]=Double.parseDouble(fields[a]);
				require(Double.isFinite(pairedScales[a]) && pairedScales[a]>=0,"Paired margins must be finite and nonnegative");
			}
			verifyLengthInputs();
		}else{
			require(model==null && modelPin==null && scaleText==null,"Learned length-model inputs require explicit paired=t");
			if(heuristic.equals("off")){
				require(medians==null && medianPin==null && familyHydro==null && hydroPin==null,
					"Member medians/KD require an explicit heuristic or the separate paired model");
			}else{
				final boolean supplied=medians!=null || medianPin!=null || familyHydro!=null || hydroPin!=null;
				if(supplied){requireHeuristicInputs();}
				// An otherwise complete package may supply all metadata and query bounds.
			}
		}
		require(positive!=null || positivePin==null,"possha80 requires a positive panel");
		require(negatives!=null || names==null && negativePins==null,"Negative labels and pins require negative panels");
		require(parser.in2==null && parser.out2==null && !parser.append && parser.maxReads<0,
			"Evaluation consumes complete unpaired panels; paired input, append and read limits are unsupported");
		packagePath=Paths.get(parser.in1).toAbsolutePath().normalize();
		output=Paths.get(parser.out1).toAbsolutePath().normalize();
		threads=parser.workers()>0 ? parser.workers() : Shared.threads();
		inputThreads=parser.threadsIn>0 ? parser.threadsIn : 1;
		require(threads>0,"Evaluation needs at least one scoring worker");
		final String[] negativePaths=negatives==null ? new String[0] : split(negatives,"neg"),labels=names==null ? null : split(names,"negnames");
		final String[] pins=negativePins==null ? null : split(negativePins,"negsha80");
		require(labels==null || labels.length==negativePaths.length,"negnames must match the negative panel count");
		require(pins==null || pins.length==negativePaths.length,"negsha80 must match the negative panel count");
		require(positive!=null || positiveCount==null,"poscount requires a positive panel");
		require(negatives!=null || negativeCounts==null,"negcounts requires negative panels");
		final String[] populations=negativeCounts==null ? null : split(negativeCounts,"negcounts");
		require(populations==null || populations.length==negativePaths.length,"negcounts must match the negative panel count");
		final int offset=positive==null ? 0 : 1;
		panels=new Panel[negativePaths.length+offset];
		if(positive!=null){
			panels[0]=new Panel("positive",positive,positivePin,true,verificationMode,structural()?optionalPopulation(positiveCount):-1);
		}
		final HashSet<String> uniqueNames=new HashSet<String>(); uniqueNames.add("positive");
		final HashSet<Path> uniquePaths=new HashSet<Path>();
		if(positive!=null){uniquePaths.add(panels[0].path);}
		for(int i=0;i<negativePaths.length;i++){
			final String label=labels==null ? "negative_"+(i+1) : labels[i];
			require(uniqueNames.add(label),"Duplicate panel label: "+label);
			panels[i+offset]=new Panel(label,negativePaths[i],pins==null ? null : pins[i],false,verificationMode,
				structural() && populations!=null ? population(populations[i]) : -1);
			require(uniquePaths.add(panels[i+offset].path),"A sequence file cannot be used as two evaluation panels");
		}
		if(fitted){for(Panel panel:panels){require(panel.pin!=null,"Saved-floor evaluation requires an explicit pin for every panel");}}
		if(structural()){
			try{
				for(Panel panel:panels){panelInputs.track(panel.path);}
				if(queryGcManifest!=null){panelInputs.track(queryGcManifest);}
				if(evaluationDimer!=null){panelInputs.track(evaluationDimer);}
				if(identityMaximaPath!=null){panelInputs.track(identityMaximaPath);panelInputs.track(identityMaximaReferences);panelInputs.track(identityMaximaBinding);}
			}
			catch(java.io.IOException e){throw new java.io.UncheckedIOException("Cannot track structural panels",e);}
		}
		// A failed run never overwrites an accepted result directory, regardless of writer defaults.
		require(!Files.exists(output),"Evaluation output directory already exists: "+output);
	}

	public void process() throws Exception{
		// CLI invocations share this tiny warning state; always clear it, including failed loads.
		synchronized(FamilyEval.class){
			require(!requestedTestMode || structural() && !paired && !fitted && !marginSearch &&
				!evaluationGcOff && queryGcManifest==null && evaluationDimer==null &&
				identityMaximaPath==null && !identityGlobalOnly && !memberMultiplierSpecified,
				"testmode supports ordinary structural file-backed evaluation without fitted-floor, paired or special scoring views");
			final TestingMode testing=TestingMode.enter(requestedTestMode);
			try{processFiles();}
			finally{
				try{if(testing.enabled()){outstream.print(testing.summary("end"));}}
				finally{testing.close();}
			}
		}
	}

	/** Loads and scores the ordinary CLI inputs inside the invocation's warning scope. */
	private void processFiles() throws Exception{
		final long start=System.nanoTime();
		Shared.AMINO_IN=true;
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=false;
		ReadWrite.setZipThreads(threads);
		final FamilyScoringPackage source=new FamilyScoringPackage(packagePath,verificationMode);
		require(!isTestMode() || source.compactHeader()==null && !source.resolvedOptions().containsKey("familygc"),
			"testmode does not support compact or GC-special packages");
		require(evaluationDimer==null || source.compactHeader()==null,
			"Scaled dimer evaluation requires an explicit monomer classifier recipe, not a compact deployment package");
		source.protectCompactOutput(output);
		require(!fitted || structural() || source.fingerprint.equals(floorParentPin),
			"Saved floors require the exact original parent recipe");
		verifyPanels();
		final FamilyHitFloorBinding floorBinding=fitted ? new FamilyHitFloorBinding(packagePath,floorParentPin,marginScale,
			Paths.get(fittingPath),fittingPin,threads,verificationMode) : null;
		final FamilyTailCascade.LoadedClassifier base=diagonalRowScan ? loadDiagonal(source) : evaluationGcOff ?
			source.loadForEvaluationWithoutGc(threads,topOverride,rejectOverride) : fitted ? floorBinding.parent() : topOverride>0 || rejectOverride>=0 ?
			source.loadWithOverrides(threads,topOverride,rejectOverride) : source.load(threads);
		require(!base.usesFamilyGcPenalty() || queryGcManifest!=null,
			"GC-ranked evaluation requires querygc for every panel; use explicit evaluationgc=off only for an evaluation without GC ranking or filtering");
		require(requestedMatrix==null || base.config().alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20 &&
				requestedMatrix.equals(base.config().alignmentMetric.matrix.name),
			"Requested evaluation matrix differs from calibrated package; matrix selection cannot reuse another matrix's gates");
		final boolean inheritedRanking=inheritRanking(source);
		final boolean compact=source.compactHeader()!=null;
		require(!compact || medians==null && medianPin==null && familyHydro==null && hydroPin==null,
			"Compact packages embed member medians/KD; external evaluator member metadata cannot match the packaged ranking");
		if(paired){processPaired(source,base,start);return;}
		require(admission.equals("fixed") || heuristic.equals("hitfourth_h020_c150"),
			"Length-based admission requires an explicit or inherited common pivot");
		if(!heuristic.equals("off")){requireHeuristicInputs();}
		final String compactMargin=compact ? source.compactHeader().get("marginscale") : null;
		effectiveMarginScale=compact && !marginSpecified && compactMargin!=null ?
			Double.parseDouble(compactMargin) : marginScale;
		FamilyTailCascade.LoadedClassifier classifier=fitted ? floorBinding.load(Paths.get(floorPath),floorPin) :
			memberMultiplierSpecified ? base.withMemberCutoffMultiplier(memberMultiplier) :
			base.withEvaluationMarginScale(effectiveMarginScale);
		if(admission.equals("short_scaled")){classifier=classifier.withLengthScaledShortAdmission();}
		if(admission.equals("family_mean")){classifier=classifier.withFamilyMeanAdmission();}
		if(!heuristic.equals("off") && !inheritedRanking){
			classifier=classifier.withHeuristicRanking(new FamilyHeuristicScore(classifier,Paths.get(medians),medianPin,
				Paths.get(familyHydro),hydroPin,minQueryAa,maxQueryAa,heuristic,verificationMode));
		}
		if(marginSearch){
			require(!compact,"Resident margin search currently requires an explicit unscaled classifier recipe, not a compact deployment view");
			processMarginSearch(source,classifier,start);return;
		}
		if(evaluationDimer!=null){
			final FamilyAlignmentScoring scoring=FamilyAlignmentScoring.podsum(
				DimerSubstitutionMatrix.read(evaluationDimer.toString()),32,
				FamilyAlignmentScoring.SpanUnit.RESIDUE_BOUNDING_INTERVAL,
				FamilyAlignmentScoring.AmbiguityPolicy.FAIL_INVALID_SYMBOL);
			classifier=classifier.withScaledPodsumEvaluation(scoring,identityScale,scoreScale);
		}
		if(identityMaximaPath!=null){
			identityMaxima=FamilyTailCascade.IdentityMaxima.load(classifier,identityMaximaPath,identityMaximaReferences,identityMaximaBinding,threads);
			classifier=classifier.withIdentityEffectiveFloors(identityMaxima,identityMaxBuffer,identityGlobalMinimum);
			verifyPanels();
		}
		if(identityGlobalOnly){classifier=classifier.withIdentityGlobalMinimumOnly(identityGlobalMinimum);}
		final int families=classifier.familyCount();
		require(!sharedAlignmentStats || classifier.config().sharedAssignment,
			"sharedalignmentstats requires a sharedassignment=t classifier");
		require(families>0,"The classifier package contains no live families");
		queryGc=queryGcManifest==null ? null : FamilyQueryGc.loadPanels(queryGcManifest, panels,
			new FamilyQueryGc.InputContext(panelInputs));
		if(isTestMode()){
			recordTestModeOverrides(source,base,classifier);
			outstream.print(TestingMode.current().summary("startup"));
		}
		final Scored scored=score(classifier);
		final FamilyPanelRunner runner=scored.runner;
		final long total=scored.total,scoringCpu=scored.cpu,scoringWall=scored.wall;
		final long benchmarkCpu=scored.benchmarkCpu,benchmarkWall=scored.benchmarkWall;
		source.verify();
		if(fitted){
			floorBinding.verify();verifyFloorFile(floorPath,floorPin);verifyFloorFile(fittingPath,fittingPin);
		}
		classifier.verifyHeuristicRanking();
		verifyPanels();
		if(identityMaxima!=null){identityMaxima.verify();}
		if(queryGc!=null){FamilyQueryGc.verifyAll(queryGc);}
		Files.createDirectories(output);
		// A parent-only recipe must never masquerade as the complete evaluation policy.
		if(source.compactHeader()!=null){
			write(output.resolve("classifier_reference.tsv"),source.compactReferenceRecipe());
		}else{
			write(output.resolve(fitted || evaluationGcOff || evaluationDimer!=null || identityMaxima!=null || identityGlobalOnly || diagonalRowScan || rejectOverride>=0 ? "parent_classifier.config" : "classifier.config"),
				rejectOverride>=0 ? source.recipe() : topOverride>0 ? source.recipeWithTop(topOverride) : source.recipe());
		}
		writeReports(source,classifier,runner,total,start,scoringCpu,scoringWall,benchmarkCpu,benchmarkWall);
	}

	/** Transient row geometry retains the saved index and uses the ordinary runtime-floor override. */
	private FamilyTailCascade.LoadedClassifier loadDiagonal(final FamilyScoringPackage source)throws Exception{
		final java.util.HashMap<String,String> options=source.resolvedOptions();
		require("40".equals(options.get("minqueryaa")) && "99".equals(options.get("maxqueryaa")) &&
			"50".equals(options.get("top")) &&
			"hitfourth_h020_c150".equals(options.get("heuristic")),
			"Diagonal evaluation requires the saved SHORT40..99 top50 ranking policy");
		final double floor=rejectOverride>=0 ? rejectOverride : FamilyTailCascade.parseDdlFloor(options.get("ddlreject"));
		final FamilyTailCascade.LoadedClassifier loaded=source.loadWithConsensusRowScan(threads,50,floor,
			diagonalWeight,diagonalFilterHits,diagonalFilterSpan,diagonalRowK,
			diagonalStreak,diagonalGraduated,diagonalFilterTiered,diagonalFilterBelowHits);
		require(!loaded.usesFamilyGcPenalty(),"This diagonal comparison requires the saved GC-off SHORT model");
		return loaded;
	}

	/** One worker/count implementation serves file and resident evaluation, including CLI repeats. */
	private Scored score(final FamilyTailCascade.LoadedClassifier classifier){
		assert(classifier!=null && classifier.familyCount()>0) : "Scoring uses the validated live classifier for every pass";
		final long start=System.nanoTime();
		final FamilyPanelRunner runner=newRunner(classifier,"Family evaluation");
		runner.enableAcceptedNegativeReport(acceptedNegativeScores,acceptedPositiveScores);
		final long scoringStart=System.nanoTime(),cpuStart=processCpuNanos();
		runner.process();
		final long scoringCpu=processCpuNanos()-cpuStart,scoringWall=System.nanoTime()-scoringStart;
		require(scoringCpu>=0 && scoringWall>=0,"Evaluation scoring clocks must not move backward");
		counts=runner.counts;
		long total=0;
		for(PanelCounts panel:counts){total=Math.addExact(total,panel.queries);}
		final long queryEvaluations=Math.multiplyExact(total,(long)benchmarkRepeats);
		for(int repeat=1;repeat<benchmarkRepeats;repeat++){
			final int pass=repeat+1;
			final FamilyPanelRunner repeated=newRunner(classifier,"Family benchmark pass "+pass);
			repeated.process();
			verifyRepeatedCounts(counts,repeated.counts,pass);
		}
		final long benchmarkCpu=benchmarkRepeats==1 ? scoringCpu : processCpuNanos()-cpuStart;
		final long benchmarkWall=benchmarkRepeats==1 ? scoringWall : System.nanoTime()-scoringStart;
		require(benchmarkCpu>=scoringCpu && benchmarkWall>=scoringWall,
			"Repeated-work clocks must include the complete first scoring pass");
		return new Scored(runner,total,start,scoringCpu,scoringWall,benchmarkCpu,benchmarkWall);
	}

	/** Small completed-pass handle; it does not copy the loaded index or retain peptide input. */
	private static final class Scored{
		Scored(FamilyPanelRunner runner_,long total_,long start_,long cpu_,long wall_,long benchmarkCpu_,long benchmarkWall_){
			runner=runner_;total=total_;start=start_;cpu=cpu_;wall=wall_;benchmarkCpu=benchmarkCpu_;benchmarkWall=benchmarkWall_;
		}
		final FamilyPanelRunner runner;
		final long total,start,cpu,wall,benchmarkCpu,benchmarkWall;
	}

	/** Common policy/count writers; source-file provenance is supplied only by the CLI adapter. */
	private void writeReports(FamilyScoringPackage source,FamilyTailCascade.LoadedClassifier classifier,FamilyPanelRunner runner,
			long total,long start,long scoringCpu,long scoringWall,long benchmarkCpu,long benchmarkWall)throws Exception{
		assert(classifier!=null && runner!=null && total>0) : "Reports describe a completed nonempty ordinary evaluation";
		final int families=classifier.familyCount();
		final long queryEvaluations=Math.multiplyExact(total,(long)benchmarkRepeats);
		// Persist the altered gate formula so M-mode results cannot be mistaken
		// for legacy marginscale replays.
		final ByteBuilder policy=identityMaxima!=null || identityGlobalOnly ?
			new ByteBuilder("#family_identity_effective_evaluation\t1\nsetting\tvalue\nparent_marginscale\t")
				.append(Double.toString(effectiveMarginScale)).append("\nidentity_upper_mode\t")
				.append(identityGlobalOnly ? "global_minimum_only" : "maximum_plus_buffer_and_global_minimum")
				.append("\ncomparison\tstrict_greater;float32_measurement_double_threshold\n")
				.append("unchanged\tscore_gate,identity_lower,ranking,shortlists,scalar_gates,reference_bytes\n") :
			evaluationDimer!=null ? scaledDimerPolicy(classifier) : memberMultiplierSpecified ?
			new ByteBuilder("setting\tvalue\nmember_multiplier_mode\ton\nmembermultiplier\t").append(Double.toString(memberMultiplier))
				.append("\nformula\tmax(runtime_floor,membermultiplier*stored_member_lower)\n")
				.append("identity_runtime_floor\t").append(Float.toString(classifier.config().identityFloor))
				.append("\nblosum_runtime_floor\t").append(Float.toString(classifier.config().blosumFloor)).nl()
				.append("identity_lower_rejection\tunchanged_stored_member_lower\n")
				.append("negative_derived_upper_contribution\tnone\n")
				.append("tie_definition\tfloor_binding_when_runtime_floor_ge_scaled_member_lower\n")
				.append("identity_floor_binding_families\t").append(classifier.memberMultiplierIdentityFloorBindings())
				.append("\nblosum_floor_binding_families\t").append(classifier.memberMultiplierBlosumFloorBindings())
				.append("\nzero_member_families\t").append(classifier.memberMultiplierZeroMemberFamilies())
				.append("\nalignment_unavailable_families\t").append(classifier.memberMultiplierAlignmentUnavailableFamilies())
				.append("\ncomparison\tstrict_greater;double_threshold\n")
				.append(topOverride==0 && rejectOverride<0 && heuristic.equals("off") && admission.equals("fixed") ?
					"unchanged\tranking,shortlists,scalar_gates,DDL_and_cosine_shortcuts,reference_bytes\n" :
					"unchanged\tscalar_gates,DDL_and_cosine_shortcuts,reference_bytes\n") :
			new ByteBuilder("setting\tvalue\nmarginscale\t").append(Double.toString(effectiveMarginScale))
				.append("\nformula\tbase+scale*(current-base)\nbase\tmax(member_lower,global_floor)\ncurrent\tmax(frozen_upper,global_floor)\n")
				.append("scale_one\texact_original_threshold\ncomparison\tstrict_greater;double_threshold\n")
				.append(topOverride==0 && rejectOverride<0 && heuristic.equals("off") && admission.equals("fixed") ?
					"unchanged\tmember_rejection,ranking,shortlists,scalar_gates,DDL_and_cosine_shortcuts,reference_bytes\n" :
					"unchanged\tmember_rejection,scalar_gates,DDL_and_cosine_shortcuts,reference_bytes\n");
		final FamilySumAdmission sumAdmission=classifier.config().sumAdmission;
		if(topOverride>0 || rejectOverride>=0 || !heuristic.equals("off") || queryBounds || admissionStats || sumAdmission!=null){
			final FamilyHeuristicScore boundRanking=classifier.config().heuristicRanking;
			final boolean residentMedians=residentEvaluation && boundRanking!=null;
			final boolean residentHydro=residentMedians && boundRanking.usesHydrophobicity();
			policy.append("top\t").append(classifier.config().top).append("\nheuristic\t").append(heuristic)
				.append("\ncosine_weight\t").append(heuristic.equals("off") ? "NA" : "1.5")
				.append("\nhydrophobicity_weight\t").append(heuristic.equals("off") ? "NA" : "0.2")
				.append("\nlengthmedians\t").append(residentMedians ? "resident" : compactRanking ? "embedded" : medians==null ? "NA" : medians)
				.append("\nlengthmedians_sha80\t").append(residentMedians ? "unmeasured" : compactRanking ? "embedded" : medianPin==null ? "NA" : medianPin)
				.append("\nfamilyhydro\t").append(residentHydro ? "resident" : compactRanking ? "embedded" : familyHydro==null ? "NA" : familyHydro)
				.append("\nfamilyhydro_sha80\t").append(residentHydro ? "unmeasured" : compactRanking ? "embedded" : hydroPin==null ? "NA" : hydroPin)
				.append("\nmin_query_aa\t").append(queryBounds ? Integer.toString(minQueryAa) : "NA")
				.append("\nmax_query_aa\t").append(queryBounds ? Integer.toString(maxQueryAa) : "NA")
				.append("\nquery_length_policy\tvalidate_only_no_filter_no_truncate\nraw_hit_admission\t")
				.append(sumAdmission!=null ? "member_plus_consensus_ge_occupancy_floor" : fitted ? "ddl_ge_pinned_family_floor" : admission.equals("fixed") ? "ddl_ge_reject" : admission.equals("family_mean") ?
					"ddl_ge_family_mean_band_4_5_6" : "ddl_ge_ceil_6_times_length_minus_4_over_95")
					.append("\nddl_reject\t")
					.append(FamilyTailCascade.formatDdlFloor(classifier.config().ddlReject))
					.append("\nscalar_filter_order\tafter_ranked_cap\nno_backfill\ttrue\n");
		}
		if(admissionStats){
			policy.append("admission\t").append(sumAdmission==null ? admission : "summed_occupancy").append("\nadmission_length\t")
				.append(sumAdmission!=null ? "not_length_based" : fitted ? "frozen_live_roster_not_length_bands" : admission.equals("family_mean") ? "retained_family_residues_per_member_exact_integer_comparison" : "normalized_residues_not_distinct_or_unmasked_kmers").nl()
				.append("pool_scope\tall_raw_hit_admitted_families_before_ranking_cap_and_scalar_gates\n");
			if(admission.equals("family_mean")){
				policy.append("family_mean_bands\tmean<65:4;65<=mean<100:5;mean>=100:6\n")
					.append("family_mean_source\tpinned_reference_members_and_residues\n")
					.append("floor_range_scope\tconfigured_live_family_roster;not_one_query_floor\n");
			}
		}
		if(sumAdmission!=null){
			policy.append("sumadmission\t").append(sumAdmission.policy.label)
				.append("\nsumadmission_domain\tinteger_width512;0<=m,c<=512;0<=shared<=min(m,c)\n")
				.append("sumadmission_rule\tm<312:3;otherwise u<T:4;otherwise:5;u=c-shared;T=")
				.append(sumAdmission.policy.consensusOnlyThreshold).nl()
				.append("sumadmission_hits\tunweighted_member_plus_consensus;shared_matches_count_twice\n")
				.append("sumadmission_source\tactual_index_rows;formula_derived_not_fitted\n")
				.append("floor_range_scope\tconfigured_live_family_roster;not_one_query_floor\n")
				.append("sumadmission_minimum\t").append(sumAdmission.minimum)
				.append("\nsumadmission_maximum\t").append(sumAdmission.maximum).nl();
		}
		if(fitted){
			policy.append("floor_parent\t").append(packagePath.toString()).append("\nfloor_parent_sha80\t").append(floorParentPin)
				.append("\nfloors\t").append(floorPath).append("\nfloors_sha80\t").append(floorPin)
				.append("\nfitting_manifest\t").append(fittingPath).append("\nfitting_manifest_sha80\t").append(fittingPin)
				.append("\nclassifier_recipe_role\tparent_only;floors_and_margin_are_required\n")
				.append("initial_support\tfrozen_from_fitting;never_reestimated_from_evaluation\n");
		}
		if(structural()){policy.append("verification\tstructural\ninput_identities\tinherited_or_unmeasured_not_recomputed\n");}
		if(identityMaxima!=null){
			policy.append("identity_maximum_overlay\ton\nidentitymaxima\t").append(identityMaximaPath.toString())
				.append("\nidentitymaximareferences\t").append(identityMaximaReferences.toString())
				.append("\nidentitymaximabinding\t").append(identityMaximaBinding.toString())
				.append("\nidentitymaxbuffer\t").append(Double.toString(identityMaxBuffer))
				.append("\nidentityglobalminimum\t").append(Double.toString(identityGlobalMinimum))
				.append("\nidentity_effective_formula\tmax(original_after_margin,round_up_float32(observed_maximum+buffer),global_minimum)\n")
				.append("identity_unobserved_formula\tmax(original_after_margin,global_minimum)\n")
				.append("identity_maximum_observed_families\t").append(identityMaxima.observedFamilies())
				.append("\nidentity_maximum_unobserved_families\t").append(families-identityMaxima.observedFamilies())
				.append("\nidentity_maximum_bound_violations\t").append(identityMaxima.boundViolations(classifier))
				.append("\nidentity_bound_scope\tretained_measured_pairs;not_a_new_negative_panel_grade\n")
				.append("classifier_recipe_role\tparent_only;requires_identity_maxima_and_recorded_overlay_parameters\n");
		}
		if(identityGlobalOnly){
			policy.append("identityglobalonly\ttrue\nidentityglobalminimum\t").append(Double.toString(identityGlobalMinimum))
				.append("\nidentity_effective_formula\tglobal_minimum_only\nidentity_maximum_evidence_consumed\tfalse\n")
				.append("classifier_recipe_role\tparent_only;requires_explicit_identity_upper_bypass\n");
		}
		if(evaluationGcOff){policy.append("evaluation_gc\toff\n")
			.append("family_gc_policy\texplicitly_disabled_for_this_evaluation;package_unchanged\n")
			.append("classifier_recipe_role\tparent_only;evaluationgc=off_is_required\n");}
		if(queryGc!=null){policy.append("query_gc_manifest\t").append(queryGcManifest.toString())
			.append("\nquery_gc_loads\t1\nquery_gc_identity\texact_declared_panel;count;original_ordinal_and_first_token\nmissing_gc\texplicit_neutral_no_inference\n");}
		if(rejectOverride>=0 || diagonalFilterTiered){appendRuntimeAdmissionPolicy(policy,source,classifier);}
		if(diagonalRowScan){
			policy.append("diagonalrowscan\ttrue\ndiagonalrowk\t").append(diagonalRowK)
				.append("\ndiagonalstreak\t").append(diagonalStreak)
				.append("\ndiagonalgraduated\t").append(diagonalGraduated)
				.append("\ndiagonalweight\t").appendSlow(diagonalWeight)
				.append("\ndiagonalfilterhits\t").append(diagonalFilterHits)
				.append("\ndiagonalfilterspan\t").append(diagonalFilterSpan)
				.append("\ndiagonalstats\t").append(diagonalStats ? "true" : "false")
				.append("\ndiagonal_rows\t").append(diagonalRowK==4 ?
					diagonalStreak.equals("graded") ? "direct_d120_all_positions_allpairs_no_blacklist" :
					"direct_d120_k4_stopsorted_"+diagonalStreak+"_no_blacklist" :
					diagonalRowK==5 ? diagonalStreak.equals("graded") ?
						"direct_d120_k5_starts134_all_positions_allpairs_no_blacklist" :
						"direct_d120_k5_starts134_stopsorted_"+diagonalStreak+"_no_blacklist" :
					"stored_consensus_geometry")
				.append("\ndiagonal_primary_H\t").append(rejectOverride>=0 ? "same_index_runtime_floor_override" : "unchanged")
				.append("\ndiagonal_predicates\tany_same_H_admitted_family;not_actual_rescue")
				.append("\ndiagonal_groups\tthis_run_final_acceptance;baseline_groups_only_when_inert")
				.append(rejectOverride>=0 ?
					"\nclassifier_recipe_role\tparent_only;requires_recorded_runtime_admission_and_diagonal_options\n" :
					"\nclassifier_recipe_role\tparent_only;requires_recorded_diagonal_options\n");
		}
		write(output.resolve("evaluation_policy.tsv"),policy);
		if(acceptingRankStats){
			write(output.resolve("accepting_rank_policy.tsv"),new ByteBuilder("#family_accepting_rank_policy\t1\nsetting\tvalue\n"+
				"rank\tone_based_final_sorted_shortlist_before_scalar_and_GC_filtering\n"+
				"denominator\tranked_accepts_only;unranked_shortcut_accepts_reported_separately\n"+
				"rejected_queries\tno_accepting_rank\nempty_ranked_population\tNA\n"+
				"median\taverage_of_middle_two_order_statistics\np90\tnearest_rank_ceil_0.9N\n"+
				"scoring\tordinary_single_pass_no_extra_alignments\n"));
		}
		if(overhangDiagnostics){
			write(output.resolve("overhang_diagnostic_policy.tsv"),new ByteBuilder(
				"metric\tdefinition\ncompared_dp_pairs\tactual candidate DPs, including failed spans; excludes unavailable calibration and short-input skips\n"+
				"trim_positive_overhang_nonpositive\tsame query/reference/matrix, maximal-trim raw>0 and overhang raw<=0; denominator compared_dp_pairs (also report maximal_trim_positive)\n"+
				"identity_path_removed\tspan-qualified candidate passing the identity route but raw<=0; denominator identity_path_eligible (also report span_qualified_pairs)\n"+
				"scope\tone frozen evaluation pass per view/panel, not unique queries or calibration-round totals\n"+
				"timing\tdiagnostic scoring includes one extra maximal-trim DP per compared pair\n"));
			runner.writeOverhangDiagnostics(output.resolve("overhang_diagnostics.tsv"));
		}
		runner.writeSummary(output.resolve("summary.tsv"));
		if(diagonalStats){runner.writeDiagonalStats(output.resolve("diagonal_summary.tsv"),output.resolve("diagonal_distributions.tsv"));}
		if(sharedAlignmentStats){runner.writeSharedAlignmentWork(output.resolve("shared_alignment_work.tsv"));}
		if(queryGc!=null){runner.writeGcCoverage(output.resolve("gc_coverage.tsv"));}
		if(lengthEdges!=null){runner.writeLengths(output.resolve("length_summary.tsv"));}
		if(admissionStats){runner.writeAdmission(output.resolve("admission_summary.tsv"));runner.writeAlignments(output.resolve("alignment_counts.tsv"));}
		if(acceptingRankStats){runner.writeAcceptingRanks(output.resolve("accepting_rank_summary.tsv"));}
		if(stageCpu){runner.writeStageCpu(output.resolve("stage_cpu.tsv"));}
		runner.writeFamilies(output.resolve("family_false_accepts.tsv.gz"));
		runner.writeAcceptedNegatives(output.resolve("accepted_negative_queries.tsv.gz"));
		if(acceptedNegativeScores){runner.writeAcceptedNegativeScores(output.resolve("accepted_negative_scores.tsv.gz"));}
		if(acceptedPositiveScores){runner.writeAcceptedPositiveScores(output.resolve("accepted_positive_scores.tsv.gz"));}
		writeInputs(source);
		final double seconds=(System.nanoTime()-start)*1e-9;
		write(output.resolve("timing.tsv"),new ByteBuilder("metric\tvalue\nwall_seconds\t").appendSlow(seconds)
			.nl().append("threads\t").append(threads).nl());
		write(output.resolve("scoring_time.tsv"),new ByteBuilder("metric\tvalue\nwall_seconds\t").appendSlow(scoringWall*1e-9)
			.append("\nprocess_cpu_seconds\t").appendSlow(scoringCpu*1e-9).append("\nqueries\t").append(total)
			.append("\nworker_threads\t").append(threads).nl());
		if(benchmarkRepeats>1){
			write(output.resolve("benchmark_time.tsv"),new ByteBuilder("metric\tvalue\nwall_seconds\t").appendSlow(benchmarkWall*1e-9)
				.append("\nprocess_cpu_seconds\t").appendSlow(benchmarkCpu*1e-9)
				.append("\npasses\t").append(benchmarkRepeats).append("\nunique_queries\t").append(total)
				.append("\nquery_evaluations\t").append(queryEvaluations).append("\nworker_threads\t").append(threads)
				.append("\nclassifier_loads\t1\nscientific_counts\tfirst_pass_only\nper_pass_count_parity\texact\n")
				.append("timing_scope\tordinary_scoring_passes_including_repeat_setup_and_parity\n")
				.append("repeated_queries_are_independent_samples\tfalse\n"));
		}
		if(queryGc!=null){FamilyQueryGc.verifyAll(queryGc);}
		if(residentEvaluation){verifyPanels();classifier.verifyHeuristicRanking();}
		if(identityMaxima!=null){identityMaxima.verify();}
		write(output.resolve("PASS"),new ByteBuilder(isTestMode() ? "FAMILY_EVAL_EXPERIMENTAL panels=" : "FAMILY_EVAL_PASS panels=").append(panels.length)
			.append(" queries=").append(total).append(" live_families=").append(families).nl());
		outstream.println("Family evaluation completed: "+total+" queries, "+panels.length+" panels, "+families+" live families.");
	}

	private boolean structural(){return verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL;}

	/** Reports the immutable fitted parent separately from admission used by this evaluation. */
	private void appendRuntimeAdmissionPolicy(final ByteBuilder out,final FamilyScoringPackage source,
			final FamilyTailCascade.LoadedClassifier classifier){
		require(source!=null,"Runtime admission provenance requires the original file-backed classifier");
		final java.util.HashMap<String,String> parent=source.resolvedOptions();
		final boolean fixed=admission.equals("fixed");
		final boolean changedGates=memberMultiplierSpecified || marginSearch || effectiveMarginScale!=1;
		out.append("runtime_admission_mode\t").append(!fixed ? "family-specific admission;configured floor is an anchor;no refit" :
			changedGates || evaluationGcOff || heuristicSpecified || topOverride>0 ?
				"runtime admission with separately recorded evaluation overrides;no refit" : "runtime admission only, no refit")
			.append(fixed ? "\nruntime_hit_floor\t" : "\nconfigured_hit_floor_anchor\t")
			.append(FamilyTailCascade.formatDdlFloor(classifier.config().ddlReject))
			.append("\nfitted_parent_hit_floor\t").append(parent.get("ddlreject"))
			.append("\nfitted_parent\t").append(source.path.toString())
			.append("\nfitted_cutoffs\t").append(changedGates ?
				"original_parent_retained;effective_gates_changed_for_evaluation\n" : "unchanged;loaded_from_original_parent\n");
		if(!diagonalRowScan && !evaluationGcOff){
			out.append("classifier_recipe_role\tparent_only;requires_recorded_runtime_admission_options\n");
		}
		if(classifier.config().sharedAssignment){
			out.append("runtime_hit_quantity\tA*member_hits+B*consensus_hits\n")
				.append("runtime_member_weight_A\t").append(Double.toString(classifier.config().assignmentMemberWeight))
				.append("\nruntime_consensus_weight_B\t").append(Double.toString(classifier.config().assignmentConsensusWeight)).nl();
		}
		if(parent.containsKey("negativethresholds")){
			out.append("fitted_negative_thresholds\t").append(parent.get("negativethresholds")).nl();
		}
		if(diagonalFilterTiered){
			out.append("diagonalfilterbelow\t").append(Double.toString(diagonalFilterBelowHits))
				.append("\ndiagonal_filter_scope\tweighted_admission_H_strictly_below_tier\n")
				.append("diagonal_filter_exemption\tH_greater_than_or_equal_to_tier\n");
		}
	}

	/** A converted evaluation records its parent and effective policy, never a fake calibrated package. */
	private ByteBuilder scaledDimerPolicy(final FamilyTailCascade.LoadedClassifier classifier){
		assert(evaluationDimer!=null && classifier.usesScaledPodsumEvaluation()) :
			"Scaled policy output must describe the classifier actually passed to the panel workers";
		return new ByteBuilder("#family_scaled_dimer_evaluation\tversion=1\nsetting\tvalue\n")
			.append("parent\t").append(packagePath.toString())
			.append("\nclassifier_recipe_role\tparent_only;requires_recorded_evaluation_conversion\n")
			.append("evaluationdimer\t").append(evaluationDimer.toString())
			.append("\nidentityscale\t").append(Double.toString(identityScale))
			.append("\nscorescale\t").append(Double.toString(scoreScale))
			.append("\nmarginscale\t").append(Double.toString(effectiveMarginScale))
			.append("\nformula\tconvert_once_after_parent_margin_and_floors\n")
			.append("parent_acceptance\tbase+margin*(current-base);scale_one_returns_current\n")
			.append("parent_base\tmax(stored_member_lower,parent_global_floor)\n")
			.append("parent_current\tmax(stored_upper,parent_global_floor)\n")
			.append("identity_acceptance\tidentityscale*parent_effective_identity_acceptance\n")
			.append("score_acceptance\tscorescale*parent_effective_normalized_score_acceptance\n")
			.append("identity_lower_rejection\tround_down_float32(identityscale*parent_effective_identity_lower)\n")
			.append("comparison\tstrict_upper;inclusive_lower;unchanged_float32_measurements\n")
			.append("deferred_identity_telemetry\tdisabled_cross_alphabet_old_coordinate\n")
			.append("parent_identity_floor\t").append(Float.toString(classifier.config().identityFloor))
			.append("\nparent_score_floor\t").append(Float.toString(classifier.config().blosumFloor))
			.append("\nalignment_mode\t").append(classifier.alignmentModeName())
			.append("\nminimum_residue_span\t").append(classifier.alignmentMinimumSpan())
			.append("\nminimum_token_pairs\t").append(classifier.alignmentMinimumPaired())
			.append("\nparent_scoringbinding\t").append(classifier.calibrationScoring().binding())
			.append("\neffective_scoringbinding\t").append(classifier.alignmentScoring().binding())
			.append("\nunchanged\tfamily_membership,consensus,ranking,shortlists,scalar_gates,reference_bytes\n")
			.append("calibration\tnone;direct_scaled_estimate\nfamily_rebuilding\tnone\n");
	}

	/** One loaded parent and a resident lower-bracket set replace repeated whole-panel invocations. */
	private void processMarginSearch(final FamilyScoringPackage source,
			final FamilyTailCascade.LoadedClassifier classifier,final long start) throws Exception{
		assert(marginSearch && !paired && !marginSpecified) : "Search selection must not inherit a fixed replay scale";
		final FamilyMarginSearch search=new FamilyMarginSearch(classifier,panels,threads,inputThreads,
			queryBounds ? minQueryAa : 0,queryBounds ? maxQueryAa : Integer.MAX_VALUE,outstream,acceptingRankStats);
		final FamilyMarginSearch.Selection selected=search.search(output,startBand[0],startBand[1],marginMaxTrials);
		source.verify();verifyPanels();classifier.verifyHeuristicRanking();
		write(output.resolve("parent_classifier.config"),rejectOverride>=0 ? source.recipe() :
			topOverride>0 ? source.recipeWithTop(topOverride) : source.recipe());
		writeInputs(source);
		final ByteBuilder policy=new ByteBuilder("#family_resident_margin_policy\t1\nsetting\tvalue\n")
			.append("parent\t").append(packagePath.toString()).append("\nmarginsearch\ttrue\ninitial_scale\t1\n")
			.append("marginscale\t").appendSlow(selected.scale).append("\ntop\t").append(classifier.config().top)
			.append("\nddl_reject\t").append(FamilyTailCascade.formatDdlFloor(classifier.config().ddlReject))
			.append("\nformula\tbase+scale*(current-base);native_scale_one_special_case\n")
			.append("retention\tcertified_lower_bracket_accepted_queries;all_families_reclassified\n")
			.append("population\toriginal_complete_panel;duplicates_preserved_by_ordinal\n")
			.append("work\twork.tsv_actual_columns_only;equivalent_tables_are_cached_full_replay_accounting\n");
		if(rejectOverride>=0){appendRuntimeAdmissionPolicy(policy,source,classifier);}
		write(output.resolve("evaluation_policy.tsv"),policy);
		write(output.resolve("timing.tsv"),new ByteBuilder("metric\tvalue\nwall_seconds\t")
			.appendSlow((System.nanoTime()-start)*1e-9).append("\nthreads\t").append(threads).nl());
		write(output.resolve("PASS"),new ByteBuilder("FAMILY_MARGIN_SEARCH_PASS trials=").append(selected.trials)
			.append(" marginscale=").appendSlow(selected.scale).nl());
		outstream.println("Resident margin search selected "+selected.scale+" after "+selected.trials+" measured trials.");
	}
	private static long population(String value){
		require(value!=null && value.matches("[0-9]+"),"Panel population must be a positive decimal integer");
		final long count=Long.parseLong(value);require(count>0,"Panel population must be positive");return count;
	}
	private static long optionalPopulation(String value){return value==null ? -1 : population(value);}
	/** Structural panel identities and counts are explicit; metadata stability is checked
	 * from declaration through the final scoring pass, without changing denominators. */
	private void verifyPanels()throws Exception{
		for(Panel panel:panels){panel.verify();}
		if(structural()){panelInputs.verify();}
	}

	/** Reuse the immutable loaded classifier; each pass retains ordinary input and worker lifecycle. */
	private FamilyPanelRunner newRunner(FamilyTailCascade.LoadedClassifier classifier,String label){
		assert(classifier!=null && classifier.familyCount()>0) : "Benchmark passes require the validated live classifier used by the first pass";
		final FamilyPanelRunner runner=new FamilyPanelRunner(classifier,panels,threads,inputThreads,null,outstream,label,lengthEdges,
			queryBounds ? minQueryAa : 0,queryBounds ? maxQueryAa : Integer.MAX_VALUE,admissionStats,stageCpu,false,1,queryGc);
		if(overhangDiagnostics){runner.enableOverhangDiagnostics();}
		if(acceptingRankStats){runner.enableAcceptingRankStats();}
		if(diagonalStats){runner.enableDiagonalStats();}
		return runner;
	}

	/** Repeated work must reproduce each panel, terminal stage and winning-family count exactly. */
	private void verifyRepeatedCounts(PanelCounts[] expected,PanelCounts[] observed,int pass){
		assert(expected!=null && observed!=null && pass>1) : "Parity compares a completed extra pass against the retained first pass";
		require(expected.length==observed.length,"Benchmark pass "+pass+" changed the panel roster");
		for(int panel=0;panel<expected.length;panel++){
			final PanelCounts a=expected[panel],b=observed[panel];
			require(a.queries==b.queries && a.residues==b.residues && a.accepted==b.accepted &&
				a.measuredGcQueries==b.measuredGcQueries && a.neutralGcQueries==b.neutralGcQueries &&
				a.measuredGcAccepts==b.measuredGcAccepts && a.neutralGcAccepts==b.neutralGcAccepts &&
				Arrays.equals(a.stages,b.stages) && Arrays.equals(a.winners,b.winners),
				"Benchmark pass "+pass+" changed panel "+panels[panel].name+" counts: queries "+a.queries+"/"+b.queries+
				", accepted "+a.accepted+"/"+b.accepted+"; terminal stages and family winners must also agree");
		}
	}

	/** A calibrated package's ranking is part of its recipe, not the evaluator's default CLI flag.
	 * Explicit duplicate bindings must agree; silently replacing fitted ranking is unsupported.
	 */
	private boolean inheritRanking(FamilyScoringPackage source){
		final java.util.HashMap<String,String> binding=source.rankingOptions();
		if(binding.isEmpty()){return false;}
		require(!paired,"A packaged heuristic cannot be replaced by the unrelated learned paired-ranking study");
		require(!heuristicSpecified || heuristic.equals(binding.get("heuristic")),
			"Explicit evaluator heuristic must agree with the calibrated package");
		final int min=Integer.parseInt(binding.get("minqueryaa")),max=Integer.parseInt(binding.get("maxqueryaa"));
		require(!queryBounds || minQueryAa==min && maxQueryAa==max,"Evaluator query bounds must agree with the packaged ranking contract");
		if(source.compactHeader()!=null){
			require(medians==null && medianPin==null && familyHydro==null && hydroPin==null,
				"Compact packages embed member medians/KD; external evaluator member metadata cannot match the packaged ranking");
			heuristic=binding.get("heuristic");
			minQueryAa=min; maxQueryAa=max; queryBounds=true; compactRanking=true;
			return true;
		}
		if(medians!=null){
			require(Paths.get(medians).toAbsolutePath().normalize().toString().equals(binding.get("lengthmedians")) &&
				medianPin.equals(binding.get("lengthmedianssha80")) &&
				Paths.get(familyHydro).toAbsolutePath().normalize().toString().equals(binding.get("familyhydro")) &&
				hydroPin.equals(binding.get("familyhydrosha80")),"Evaluator member metadata must match the calibrated package binding");
		}
		heuristic=binding.get("heuristic"); medians=binding.get("lengthmedians"); medianPin=binding.get("lengthmedianssha80");
		familyHydro=binding.get("familyhydro"); hydroPin=binding.get("familyhydrosha80");
		minQueryAa=min; maxQueryAa=max; queryBounds=true;
		return true;
	}
	private void requireHeuristicInputs(){
		if(compactRanking){return;}
		require(queryBounds && medians!=null && medianPin!=null && familyHydro!=null && hydroPin!=null,
			"Heuristic evaluation needs complete CLI or packaged member medians/KD and query bounds");
		require(Paths.get(medians).isAbsolute() && Paths.get(familyHydro).isAbsolute(),
			"Heuristic member tables must use absolute paths for reproducible policy records");
	}

	/** Explicitly frozen policies; this invocation never selects a scale from a panel. */
	private void processPaired(FamilyScoringPackage source,FamilyTailCascade.LoadedClassifier base,long start) throws Exception{
		verifyLengthInputs();
		final FamilyLengthScore binding=source.bindLengthRanking(base,Paths.get(model),modelPin,Paths.get(medians),medianPin,
			verificationMode,structural() ? lengthInputs : null);
		final FamilyTailCascade.LengthPairedClassifier factory=base.lengthPaired(binding,pairedScales);
		final FamilyPairedPanelRunner runner=new FamilyPairedPanelRunner(base,panels,threads,inputThreads,
			()->new PairedScorer(factory.newWorker()),outstream,"Paired family evaluation");
		runner.process();
		long total=0;for(FamilyPairedCounts panel:runner.counts){total=Math.addExact(total,panel.queries());}
		source.verify();binding.verify();verifyLengthInputs();verifyPanels();
		Files.createDirectories(output);
		write(output.resolve("classifier.config"),source.recipe());
		final ByteBuilder policy=new ByteBuilder("setting\tvalue\npaired\ttrue\nmodel\t").append(model)
			.append("\nmodel_sha80\t").append(modelPin).append("\nmedians\t").append(medians).append("\nmedians_sha80\t").append(medianPin)
			.append("\nverification\t").append(structural() ? "structural\nidentity_semantics\tinherited_unverified" :
				"sha80\nidentity_semantics\tmeasured_sha80")
			.append("\narms\toff,multiply,add1\nscore_forms\tcurrent;raw_hits*f;raw_hits+f\nscale_selection\texternal_negative_only_frozen_before_positives\n")
			.append("oracle_scope\tunion_of_three_strict_top50_lists_before_scalar_gates;not_exhaustive_truth\n")
			.append("oracle_tie\tlower_physical_family_rank\noracle_metric\tglocal_BLOSUM_raw_score/full_query_self_score\n")
			.append("shortcut_policy\tstudy_requires_ddlaccept_1025;no_DDL_shortcut\n");
		for(int a=0;a<3;a++){policy.append("margin_").append(FamilyPairedCounts.ARM_NAMES[a]).tab().append(Double.toString(pairedScales[a])).nl();}
		policy.append(binding.recipe());
		write(output.resolve("evaluation_policy.tsv"),policy);
		runner.writeSummary(output.resolve("summary.tsv"),pairedScales);
		runner.writeFamilies(output.resolve("family_false_accepts.tsv.gz"));
		runner.writePairs(output.resolve("paired_transitions.tsv"),output.resolve("oracle_membership.tsv"));
		writeInputs(source);
		write(output.resolve("timing.tsv"),new ByteBuilder("metric\tvalue\nwall_seconds\t").appendSlow((System.nanoTime()-start)*1e-9)
			.nl().append("threads\t").append(threads).nl());
		write(output.resolve("PASS"),new ByteBuilder("FAMILY_PAIRED_EVAL_PASS panels=").append(panels.length)
			.append(" queries=").append(total).append(" arms=3 live_families=").append(base.familyCount()).nl());
		outstream.println("Paired family evaluation completed: "+total+" queries across three frozen ranking arms.");
	}

	/** One reusable synchronous observer per scoring worker; no callback allocation per query. */
	private static final class PairedScorer implements FamilyPairedPanelRunner.Scorer,FamilyTailCascade.LengthPairedObserver{
		PairedScorer(FamilyTailCascade.LengthPairedWorker worker_){worker=worker_;}
		@Override public void score(String id,byte[] raw,FamilyPairedCounts target){
			require(current==null && target!=null,"Paired scorer must not be re-entered or lack its panel counts");
			current=target;try{worker.assignObserve(id,raw,this);}finally{current=null;}
		}
		@Override public void accept(int length,String[] terminals,int[] winners,int[] ddl,float[] identities,float[] blosum,
				int oracle,int mask,int size){current.observe(length,terminals,winners,oracle,mask,size);}
		private final FamilyTailCascade.LengthPairedWorker worker;
		private FamilyPairedCounts current;
	}

	private void verifyLengthInputs(){
		for(String[] input:new String[][]{{model,modelPin},{medians,medianPin}}){
			require(input[0]!=null && input[1]!=null &&
				(input[1].matches("[0-9a-f]{20}") || structural() && input[1].equals("unmeasured")),
				"Ranking inputs need paths and sha80 fingerprints or structural unmeasured labels");
			final Path path=Paths.get(input[0]);
			require(path.isAbsolute() && Files.isRegularFile(path) && !Files.isSymbolicLink(path),
				"Frozen ranking input must be an absolute regular file: "+path);
			if(structural()){
				try{lengthInputs.track(path);}
				catch(java.io.IOException e){throw new IllegalArgumentException("Frozen ranking input changed: "+path,e);}
			}
			else{require(input[1].equals(DigestSuffix.file(path.toString())),"Frozen ranking input changed: "+path);}
		}
	}

	private void writeInputs(FamilyScoringPackage source){
		final ByteBuilder out=new ByteBuilder("panel\tpath\texpected_sha80\n");
		if(source!=null){out.append("package\t").append(source.path.toString()).tab().append(source.fingerprint).nl();}
		else{
			write(output.resolve("classifier_source.tsv"),new ByteBuilder("setting\tvalue\nsource\tresident_loaded_classifier\n")
				.append("classifier_recipe_written\tfalse\nserialized_reload_validated\tfalse\n"));
		}
		if(evaluationDimer!=null){out.append("evaluationdimer\t").append(evaluationDimer.toString()).append("\tunmeasured\n");}
		if(identityMaximaPath!=null){
			out.append("identitymaxima\t").append(identityMaximaPath.toString()).append("\tunmeasured\n")
				.append("identitymaximareferences\t").append(identityMaximaReferences.toString()).append("\tunmeasured\n")
				.append("identitymaximabinding\t").append(identityMaximaBinding.toString()).append("\tunmeasured\n");
		}
		if(source!=null && source.compactHeader()!=null){
			if(source.compactReference()!=null){
				out.append("compact_reference\t").append(source.compactReference().toString()).append("\tunmeasured\n");
			}
			final Path[] inputs=source.compactInputs();
			final String[] names={"compact_family","compact_alphabet","compact_blacklist","compact_matrix"};
			for(int i=0;i<inputs.length;i++){
				out.append(names[i]).tab().append(inputs[i].toString()).append("\tunmeasured\n");
			}
		}
		if(fitted){out.append("floors\t").append(floorPath).tab().append(floorPin).nl()
			.append("fitting_manifest\t").append(fittingPath).tab().append(fittingPin).nl();}
		for(Panel panel:panels){out.append(panel.name).tab().append(panel.path.toString()).tab().append(panel.pin==null ? "NA" : panel.pin).nl();}
		if(queryGc!=null){out.append("query_gc_manifest\t").append(queryGcManifest.toString()).append("\tunmeasured\n");}
		write(output.resolve("inputs.tsv"),out);
		if(structural()){
			final ByteBuilder populations=new ByteBuilder("panel\texpected_queries\n");
			for(Panel panel:panels){
				populations.append(panel.name).tab();
				if(panel.expectedQueries<0){populations.append("NA");}
				else{populations.append(panel.expectedQueries);}
				populations.nl();
			}
			write(output.resolve("input_populations.tsv"),populations);
		}
		write(output.resolve("interpretation.txt"),new ByteBuilder("Positive TPR measures acceptance by any family; no family-truth labels are inferred.\n")
			.append("Each negative panel has its own observed denominator. A reused calibration panel is not independent cold validation.\n")
			.append("Per-family false accepts count terminal winners, including zero-count live families; empty reference models are excluded.\n"));
	}

	/** A named binding option cannot silently disappear through a missing value. */
	private static String floorArgument(final String value,final String key){
		require(value!=null && !value.isEmpty(),"Missing saved-floor argument: "+key);return value;
	}
	/** Verify the immutable final table/provenance without rereading fitting sequences. */
	private void verifyFloorFile(final String name,final String pin){
		require(name!=null && pin!=null && (pin.matches("[0-9a-f]{20}") || structural() && pin.equals("unmeasured")),
			"Saved-floor inputs require paths and lowercase sha80 fingerprints or structural unmeasured labels");
		final Path path=Paths.get(name);
		require(path.isAbsolute() && Files.isRegularFile(path) && !Files.isSymbolicLink(path),
			"Saved-floor input must be an absolute regular non-symlink file: "+path);
		if(structural()){
			try{floorInputs.track(path);}
			catch(java.io.IOException e){throw new IllegalArgumentException("Saved-floor input changed: "+path,e);}
		}
		else{require(pin.equals(DigestSuffix.file(name)),"Saved-floor input changed: "+path);}
	}

	private static String[] split(String text,String name){
		require(text!=null && !text.isEmpty(),"Missing "+name);
		final String[] values=text.split(",",-1);
		for(String value:values){require(!value.isEmpty(),"Empty entry in "+name);}
		return values;
	}

	/** Boundaries affect reporting only; positive increasing edges include explicit outside bins. */
	private static int[] parseLengthBins(String text){
		final String[] values=split(text, "lengthbins");
		require(values.length<=1000, "Length reports support at most1000 boundaries to bound per-worker counters");
		final int[] edges=new int[values.length];
		for(int i=0; i<edges.length; i++){
			final long value;
			try{value=Parse.parseKMG(values[i]);}
			catch(RuntimeException invalid){
				throw new IllegalArgumentException("Invalid lengthbins boundary: "+values[i], invalid);
			}
			require(value>0 && value<=Integer.MAX_VALUE && (i==0 || value>edges[i-1]),
				"lengthbins requires strictly increasing positive integer boundaries");
			edges[i]=(int)value;
		}
		return edges;
	}
	private static void write(Path path,ByteBuilder content){
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();
		writeTestModeHeader(writer);
		writer.print(content); require(!writer.poisonAndWait(),"Output failed: "+path);
	}

	/** Report effective evaluation changes separately from saved-sidecar identity mismatches. */
	private void recordTestModeOverrides(final FamilyScoringPackage source,
			final FamilyTailCascade.LoadedClassifier base,final FamilyTailCascade.LoadedClassifier classifier){
		require(isTestMode(),"Runtime override reporting belongs to the serialized experimental CLI invocation");
		final java.util.HashMap<String,String> parent=source.resolvedOptions();
		final FamilyTailCascade.SearchConfig before=base.config(),actual=classifier.config();
		runtimeOverride("hit_floor",FamilyTailCascade.formatDdlFloor(FamilyTailCascade.parseDdlFloor(parent.get("ddlreject"))),
			FamilyTailCascade.formatDdlFloor(actual.ddlReject));
		runtimeOverride("top",Integer.valueOf(parent.get("top")),actual.top);
		runtimeOverride("marginscale",1.0,effectiveMarginScale);
		runtimeOverride("admission",admissionMode(before),admissionMode(actual));
		runtimeOverride("heuristic",before.heuristicRanking==null ? "off" : before.heuristicRanking.armName(),heuristic);
		if(queryBounds){
			final FamilyHeuristicScore ranking=before.heuristicRanking;
			runtimeOverride("query_validation_range",ranking==null ? "not specified by fitted parent" :
				ranking.minQueryLength()+".."+ranking.maxQueryLength(),minQueryAa+".."+maxQueryAa);
		}
		if(diagonalRowScan){
			runtimeOverride("sharedassignment",Parse.parseBoolean(parent.getOrDefault("sharedassignment","false")),actual.sharedAssignment);
			runtimeOverride("consensusrowscan",Parse.parseBoolean(parent.getOrDefault("consensusrowscan","false")),true);
			runtimeOverride("diagonalrowk",Integer.valueOf(parent.getOrDefault("diagonalrowk","0")),diagonalRowK);
			runtimeOverride("diagonalstreak",DDLDimerDiagonal.Mode.parse(parent.get("diagonalstreak")),actual.diagonalStreakMode);
			runtimeOverride("diagonalgraduated",DDLDimerDiagonal.GraduatedParameters.parse(parent.get("diagonalgraduated")).toString(),
				actual.diagonalGraduated.toString());
			runtimeOverride("diagonalweight",Double.valueOf(parent.getOrDefault("diagonalweight","0")),actual.assignmentDiagonalWeight);
			runtimeOverride("diagonalfilterhits",Integer.valueOf(parent.getOrDefault("diagonalfilterhits","0")),actual.diagonalFilterHits);
			runtimeOverride("diagonalfilterspan",Integer.valueOf(parent.getOrDefault("diagonalfilterspan","0")),actual.diagonalFilterSpan);
			runtimeOverride("diagonalfilterbelow",parent.containsKey("diagonalfilterbelow") ?
				Double.toString(Double.parseDouble(parent.get("diagonalfilterbelow"))) : "disabled",
				actual.diagonalFilterTiered ? Double.toString(actual.diagonalFilterBelowHits) : "disabled");
		}
		TestingMode.current().markRuntimeChecked();
	}

	/** These modes are the actual admission views, including policies inherited from a parent. */
	private static String admissionMode(final FamilyTailCascade.SearchConfig config){
		assert(config!=null) : "Runtime headers must describe the successfully loaded assignment policy";
		return config.hitFloors!=null ? "family_fitted" : config.sumAdmission!=null ? "summed_occupancy" :
			config.familyAdmission!=null ? "family_mean" : config.lengthScaledShortAdmission ? "short_scaled" : "fixed";
	}

	/** Inputs are canonical effective values, so spelling-only differences do not create overrides. */
	private static void runtimeOverride(final String name,final Object expected,final Object actual){
		assert(isTestMode()) : "Runtime override state is scoped to the serialized experimental invocation";
		if(!java.util.Objects.equals(expected,actual)){
			TestingMode.current().runtimeOverrides.add(name+'\t'+String.valueOf(expected)+'\t'+String.valueOf(actual));
		}
	}

	/** Only saved-parent identity checks call this; structural and numerical guards stay hard. */
	static void identityCheck(final String name,final Object expected,final Object actual){
		if(java.util.Objects.equals(expected,actual)){return;}
		require(isTestMode(),"Threshold controls, source provenance or exact parent policy differ: "+name+
			"; expected="+expected+"; actual="+actual);
		final String difference=name+'\t'+String.valueOf(expected)+'\t'+String.valueOf(actual);
		final TestingMode testing=TestingMode.current();
		if(!testing.differences.contains(difference)){testing.differences.add(difference);}
	}

	/** Every emitted artifact is experimental even when there are no parent differences. */
	static void writeTestModeHeader(final ByteStreamWriter writer){
		final TestingMode testing=TestingMode.current();
		if(testing!=null){writer.print(testing.summary("output"));}
	}
	/** Buffered table writers share the same comment-only experimental prelude. */
	public static ByteBuilder withTestModeHeader(final ByteBuilder out){
		final TestingMode testing=TestingMode.current();
		return testing==null ? out : new ByteBuilder(testing.summary("output")).append(out);
	}
	/** Unrelated API callers on other threads cannot inherit a CLI invocation's opt-in. */
	static boolean isTestMode(){return TestingMode.current()!=null;}

	/** Scoped experimental provenance for real loaders and their derived outputs. */
	public static final class TestingMode implements AutoCloseable{
		/** Enter a loader scope; disabled scopes are cheap no-ops. */
		public static TestingMode enter(final boolean enabled){
			if(!enabled){
				require(ACTIVE_TESTING.get()==null,"Explicitly disabled experimental loading cannot be nested inside active testmode");
				return DISABLED;
			}
			require(ACTIVE_TESTING.get()==null,"Nested experimental loading would mix parent differences");
			final TestingMode testing=new TestingMode();
			ACTIVE_TESTING.set(testing);
			return testing;
		}
		/** Reuse for callers that provably do not load an experimental family package. */
		public static TestingMode disabled(){return DISABLED;}
		/**
		 * Use the already-recorded warning state for output publication on the current thread.
		 * Binds these recorded warnings to the current thread while publishing output.
		 */
		public TestingMode enterOutputScope(){
			require(enabled() && ACTIVE_TESTING.get()==null,"Experimental output scopes cannot be nested");
			ACTIVE_TESTING.set(this);
			return this;
		}
		/**
		 * Snapshot retains warnings after the loader ThreadLocal has been cleared.
		 * Copies the recorded differences and overrides for publication after the loader scope closes.
		 */
		public TestingMode snapshot(){
			if(!enabled()){return this;}
			final TestingMode copy=new TestingMode();
			copy.differences.addAll(differences);
			copy.runtimeOverrides.addAll(runtimeOverrides);
			copy.runtimeChecked=runtimeChecked;
			return copy;
		}
		public boolean enabled(){return this!=DISABLED;}
		public int runtimeOverrideCount(){return runtimeOverrides.size();}
		public int identityDifferenceCount(){return differences.size();}
		public String[] runtimeOverrides(){return runtimeOverrides.toArray(new String[runtimeOverrides.size()]);}
		public String[] identityDifferences(){return differences.toArray(new String[differences.size()]);}
		public String[] runtimeOverrideArrows(){return arrows(runtimeOverrides);}
		public String[] identityDifferenceArrows(){return arrows(differences);}
		public json.JsonObject metadata(){
			final json.JsonObject result=new json.JsonObject();
			result.add("experimental", true);
			result.add("not_release_eligible", true);
			result.add("runtime_override_count", runtimeOverrideCount());
			result.add("runtime_overrides", runtimeOverrides());
			result.add("runtime_override_arrows", runtimeOverrideArrows());
			result.add("identity_difference_count", identityDifferenceCount());
			result.add("identity_differences", identityDifferences());
			result.add("identity_difference_arrows", identityDifferenceArrows());
			return result;
		}
		public void runtimeOverride(final String name, final Object expected, final Object actual){
			if(!java.util.Objects.equals(expected, actual)){
				runtimeOverrides.add(name+'\t'+String.valueOf(expected)+'\t'+String.valueOf(actual));
			}
		}
		/** Comment-only prelude is repeated at startup, completion and final writers. */
		public String summary(final String phase){
			final StringBuilder text=new StringBuilder(EXPERIMENTAL_PRELUDE).append("\t1\n")
				.append("# EXPERIMENTAL; not release-eligible; testmode=true; phase=").append(phase).append('\n')
				.append("# ").append(runtimeChecked ? Integer.toString(runtimeOverrides.size()) : "unassessed")
				.append(" runtime overrides, ").append(differences.size())
				.append(" identity differences from frozen parent: name, expected, actual, expected -> actual\n");
			if(!runtimeChecked){text.append("# Runtime overrides were not assessed because loading did not complete.\n");}
			else{text.append("# Runtime overrides apply to this experimental invocation only; no refit or release eligibility is implied.\n");}
			for(String override:runtimeOverrides){text.append("# runtime_override\t")
				.append(override.replace('\n',' ').replace('\r',' ')).append('\t')
				.append(arrow(override)).append('\n');}
			for(String difference:differences){text.append("# identity_difference\t")
				.append(difference.replace('\n',' ').replace('\r',' ')).append('\t')
				.append(arrow(difference)).append('\n');}
			return text.toString();
		}
		private static String arrow(final String triple){
			final String[] fields=triple.split("\t", 3);
			return fields.length<3 ? triple : fields[0]+": "+fields[1]+" -> "+fields[2];
		}
		private static String[] arrows(final ArrayList<String> triples){
			final String[] out=new String[triples.size()];
			for(int i=0; i<out.length; i++){out[i]=arrow(triples.get(i));}
			return out;
		}
		public void markRuntimeChecked(){runtimeChecked=true;}
		@Override public void close(){
			if(enabled() && ACTIVE_TESTING.get()==this){ACTIVE_TESTING.remove();}
		}
		private TestingMode(){}
		private static TestingMode current(){return ACTIVE_TESTING.get();}
		private final ArrayList<String> differences=new ArrayList<String>();
		private final ArrayList<String> runtimeOverrides=new ArrayList<String>();
		private boolean runtimeChecked;
		private static final TestingMode DISABLED=new TestingMode();
	}
	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}
	/** Whole-JVM CPU includes workers, GC and input threads over the same scoring interval as wall time. */
	private static long processCpuNanos(){
		final java.lang.management.OperatingSystemMXBean bean=java.lang.management.ManagementFactory.getOperatingSystemMXBean();
		require(bean instanceof com.sun.management.OperatingSystemMXBean,"A process CPU clock is required for evaluation timing");
		final long value=((com.sun.management.OperatingSystemMXBean)bean).getProcessCpuTime();
		require(value>=0,"Process CPU clock is unavailable");return value;
	}
	private final FamilyCalibration.VerificationMode verificationMode;
	private final boolean evaluationGcOff;
	private StructuralInputs panelInputs=new StructuralInputs();
	private final StructuralInputs floorInputs=new StructuralInputs();
	private final StructuralInputs lengthInputs=new StructuralInputs();
	private final Path packagePath;
	private Path output;
	private boolean residentEvaluation;
	private boolean requestedTestMode;
	private final Panel[] panels;
	private Path queryGcManifest;
	private Path evaluationDimer;
	private Path identityMaximaPath,identityMaximaReferences,identityMaximaBinding;
	private FamilyTailCascade.IdentityMaxima identityMaxima;
	private double identityMaxBuffer,identityGlobalMinimum;
	private boolean identityMaxBufferSpecified,identityGlobalMinimumSpecified;
	private boolean identityGlobalOnly,identityGlobalOnlySpecified;
	private double identityScale=1,scoreScale=1;
	private boolean identityScaleSpecified,scoreScaleSpecified;
	private FamilyQueryGc[] queryGc;
	private final int threads,inputThreads;
	private final PrintStream outstream;
	private PanelCounts[] counts;
	/** Only memberMultiplierSpecified activates this value; NaN poisons accidental inactive arithmetic. */
	private double marginScale=1,memberMultiplier=Double.NaN;
	private double effectiveMarginScale=1;
	private boolean paired,marginSpecified,memberMultiplierSpecified,stageCpu;
	private String model,modelPin,medians,medianPin,scaleText;
	private double[] pairedScales;
	private int[] lengthEdges;
	private String heuristic="off",familyHydro,hydroPin;
	private boolean heuristicSpecified;
	private boolean compactRanking;
	private String admission="fixed";
	private boolean admissionStats;
	private boolean sharedAlignmentStats;
	private boolean diagonalRowScan,diagonalStats;
	private boolean diagonalFilterTiered;
	private double diagonalFilterBelowHits;
	private String diagonalStreak="graded";
	private String diagonalGraduated=DDLDimerDiagonal.DEFAULT_GRADUATED.toString();
	private int diagonalRowK,diagonalFilterHits,diagonalFilterSpan;
	private double diagonalWeight;
	private boolean acceptingRankStats;
	private boolean acceptedNegativeScores,acceptedPositiveScores;
	private boolean overhangDiagnostics;
	private int topOverride,minQueryAa=-1,maxQueryAa=-1;
	private double rejectOverride=-1;
	private int benchmarkRepeats=1;
	private boolean marginSearch,searchOptions;
	private Integer marginMaxTrials;
	private double[] startBand={60,100};
	private boolean queryBounds;
	private boolean fitted;
	private String floorPath,floorPin,floorParentPin,fittingPath,fittingPin;
	static final String EXPERIMENTAL_PRELUDE="#family_eval_experimental";
	private static final ThreadLocal<TestingMode> ACTIVE_TESTING=new ThreadLocal<TestingMode>();
}
