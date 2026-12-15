package prot;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.TimeUnit;

import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/** Converts retained negative tails or original pooled maxima into immutable terminal gate packages.
 * Input is a trusted completed preparation directory: v1 tails do not authenticate
 * the original final reference/configuration bytes. Export freezes the observed
 * resource graph structurally (path, size, modification time), without hashing
 * payloads. Such metadata cannot detect replacement with identical metadata.
 * Runtime reads only the threshold sidecar and ordinary classifier resources.
 * @author Brian Bushnell, Ayaka, Fischl
 */
public final class FamilyNegativePercentile{

	private FamilyNegativePercentile(){}

	/** Standard BBTools arguments; a single invocation scans the retained tails once for all cells. */
	public static void main(String[] args)throws Exception{
		final PreParser pre=new PreParser(args,FamilyNegativePercentile.class,false);
		final Parser parser=new Parser();parser.overwrite=false;
		final HashMap<String,String> controls=new HashMap<String,String>();
		try{
			for(String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg,'=');
				final String key=pair[0].toLowerCase(java.util.Locale.ROOT),value=pair.length==2 ? pair[1] : null;
				if(CONTROL_KEYS.contains(key)){
					require(value!=null && !value.isEmpty() && controls.put(key,value)==null,"Missing or duplicate percentile control: "+key);
				}else{require(parser.parse(arg,key,value),"Unknown percentile-export argument: "+arg);}
			}
			require(parser.in1!=null && parser.out1!=null && !parser.append && !parser.overwrite,
				"Export requires in=completed_preparation out=fresh_directory and never appends or overwrites");
			for(String key:PARAMETER_KEYS){require(controls.containsKey(key),"Explicit percentile export requires "+key);}
			final Mode mode=Mode.parse(controls.containsKey("mode") ? controls.get("mode") : "exact_percentile");
			final String[] values;
			if(mode==Mode.SECOND_WORST){
				require(!controls.containsKey("fractions") && !controls.containsKey("percentiles"),
					"second_worst selects rank min(2,M) directly; do not supply fractions or percentiles");
				values=new String[]{"2"};
			}else{
				final String valueKey=mode==Mode.CAPPED_FRACTION ? "fractions" : "percentiles";
				require(controls.containsKey(valueKey) && !controls.containsKey(mode==Mode.CAPPED_FRACTION ? "percentiles" : "fractions"),
					"Select percentiles= for exact_percentile or fractions= for explicit capped_fraction, never both");
				values=controls.get(valueKey).split(",",-1);
			}
			final Path root=Paths.get(parser.out1).toAbsolutePath().normalize();
			require(!Files.exists(root,LinkOption.NOFOLLOW_LINKS),"Export root must be fresh: "+root);
			final boolean buffered=controls.containsKey("betas");
			require(buffered==controls.containsKey("memberstats"),"Supply memberstats and betas together, or omit both");
			final String[] betaValues=buffered ? controls.get("betas").split(",",-1) : new String[]{"0"};
			final Parameters[] cells=new Parameters[Math.multiplyExact(values.length,betaValues.length)];
			final Path[] destinations=new Path[cells.length];
			final double[] betas=buffered ? new double[cells.length] : null;
			for(int i=0;i<cells.length;i++){
				cells[i]=new Parameters(mode,Double.parseDouble(values[i/betaValues.length]),Double.parseDouble(controls.get("identityfloor")),
					Double.parseDouble(controls.get("scorefloor")),Double.parseDouble(controls.get("identitymultiplier")),
					Double.parseDouble(controls.get("identityadditive")),Double.parseDouble(controls.get("scoremultiplier")),
					Double.parseDouble(controls.get("scoreadditive")));
				destinations[i]=root.resolve("cell_"+i);
				if(buffered){betas[i]=beta(Double.parseDouble(betaValues[i%betaValues.length]));}
			}
			final String evidence=controls.containsKey("evidence") ? controls.get("evidence") : "tails";
			require(evidence.equals("tails") || evidence.equals("pooled_maxima"),"evidence must be tails or pooled_maxima");
			if(evidence.equals("pooled_maxima")){
				require(!buffered,"Buffered member export currently requires retained per-panel negative tails");
				require(controls.containsKey("preparation") && !controls.containsKey("fitminhits") && cells.length==1,
					"Pooled maxima need one maximum cell, preparation=original_recipe, and no fitting-floor override");
				exportPooledMaxima(Paths.get(parser.in1),Paths.get(controls.get("preparation")),destinations[0],cells[0],Shared.threads());
			}else{
				require(!controls.containsKey("preparation"),"preparation= is only used to bind saved pooled maxima");
				final int fittingMinHits=controls.containsKey("fitminhits") ? Integer.parseInt(controls.get("fitminhits")) : 4;
				if(buffered){
					exportBuffered(Paths.get(parser.in1),Paths.get(controls.get("memberstats")),destinations,cells,betas,Shared.threads(),fittingMinHits);
				}else{export(Paths.get(parser.in1),destinations,cells,Shared.threads(),fittingMinHits);}
			}
			final ByteBuilder table=new ByteBuilder("cell\tmode\trequested_fraction_or_percentile\tidentity_floor\tscore_floor\tidentity_multiplier\tidentity_additive\tscore_multiplier\tscore_additive");
			if(buffered){table.append("\tmember_beta");}table.nl();
			for(int i=0;i<cells.length;i++){
				table.append("cell_").append(i).tab().append(cells[i].text());
				if(buffered){table.tab().append(Double.toString(betas[i]));}table.nl();
			}
			write(root.resolve("cells.tsv"),table);write(root.resolve("PASS"),new ByteBuilder("FAMILY_NEGATIVE_PERCENTILE_GRID_EXPORT_PASS\n"));
			pre.outstream.println("Exported "+cells.length+" bound percentile cells to "+root);
		}finally{Shared.closeStream(pre.outstream);}
	}

	/** Exact percentile and second-worst modes fail unsupported ranks; only capped
	 * fraction explicitly permits clipping to retained support.
	 */
	public enum Mode{
		EXACT_PERCENTILE("exact_percentile"),CAPPED_FRACTION("capped_fraction"),SECOND_WORST("second_worst");
		Mode(String label_){label=label_;}
		static Mode parse(String text){
			for(Mode mode:values()){if(mode.label.equals(text)){return mode;}}
			throw new IllegalArgumentException("Mode must be exact_percentile, capped_fraction or second_worst");
		}
		final String label;
	}

	/** Explicit controls. Exact p=1 and capped f=0 both select the measured maximum.
	 * Capped f requests floor(f*M)+1 from the top, clipped only to retained support.
	 * Second-worst records value2 and selects min(2,M), counting tied observations.
	 * Padding is applied before one upward float cast.
	 */
	public static final class Parameters{
		public Parameters(double percentile_,double identityFloor_,double scoreFloor_,
				double identityMultiplier_,double identityAdditive_,double scoreMultiplier_,double scoreAdditive_){
			this(Mode.EXACT_PERCENTILE,percentile_,identityFloor_,scoreFloor_,identityMultiplier_,identityAdditive_,scoreMultiplier_,scoreAdditive_);
		}
		public Parameters(Mode mode_,double value_,double identityFloor_,double scoreFloor_,
				double identityMultiplier_,double identityAdditive_,double scoreMultiplier_,double scoreAdditive_){
			require(mode_!=null && Double.isFinite(value_) && (mode_==Mode.EXACT_PERCENTILE ? value_>0 && value_<=1 :
				mode_==Mode.CAPPED_FRACTION ? value_>=0 && value_<1 : value_==2),
				"Exact percentile needs0<p<=1; capped fraction needs0<=f<1; second_worst requires rank value2");
			require(Double.isFinite(identityFloor_) && identityFloor_>=0 && identityFloor_<=100 &&
				Double.isFinite(scoreFloor_) && scoreFloor_>=0,
				"Global baselines require identity0..100 percent and a finite nonnegative score ratio");
			require(Double.isFinite(identityMultiplier_) && identityMultiplier_>=1 &&
				Double.isFinite(scoreMultiplier_) && scoreMultiplier_>=1 &&
				Double.isFinite(identityAdditive_) && identityAdditive_>=0 &&
				Double.isFinite(scoreAdditive_) && scoreAdditive_>=0,
				"Negative padding requires finite multipliers>=1 and additives>=0");
			mode=mode_;value=value_;identityFloor=FamilyGateCodec.roundUpper(identityFloor_);
			scoreFloor=FamilyGateCodec.roundUpper(scoreFloor_);
			identityMultiplier=identityMultiplier_;identityAdditive=identityAdditive_;
			scoreMultiplier=scoreMultiplier_;scoreAdditive=scoreAdditive_;
		}
		float identity(float value){
			return FamilyGateCodec.roundUpper(Math.max(identityFloor,Math.max(identityMultiplier*value,value+identityAdditive)));
		}
		float score(float value){
			return FamilyGateCodec.roundUpper(Math.max(scoreFloor,Math.max(scoreMultiplier*value,value+scoreAdditive)));
		}
		String text(){
			return mode.label+"\t"+value+"\t"+Double.toString((double)identityFloor)+"\t"+Double.toString((double)scoreFloor)+"\t"+identityMultiplier+"\t"+
				identityAdditive+"\t"+scoreMultiplier+"\t"+scoreAdditive;
		}
		/** One-based descending rank before any explicit cap; empty evidence has no rank. */
		public long requestedRank(long measured){
			require(measured>0,"A retained rank needs actual measured observations");
			if(mode==Mode.SECOND_WORST){return Math.min(2L,measured);}
			return mode==Mode.EXACT_PERCENTILE ? measured-FamilyNegativeScoreTail.ascendingRank(value,measured)+1 :
				Math.addExact(BigDecimal.valueOf(value).multiply(BigDecimal.valueOf(measured)).setScale(0,RoundingMode.FLOOR).longValueExact(),1);
		}
		final Mode mode;
		final double value,identityMultiplier,identityAdditive,scoreMultiplier,scoreAdditive;
		final float identityFloor,scoreFloor;
	}

	/** Export several explicit cells in one tail scan. Each fresh destination gets
	 * classifier.config, negative_thresholds.tsv and a completion marker after reload.
	 * Parent references, sketches, ranking metadata and caller policy are unchanged.
	 */
	public static void export(Path preparation,Path[] destinations,Parameters[] parameters,int threads)throws Exception{
		export(preparation,destinations,parameters,threads,4);
	}

	/** Bind the requested fitting exposure separately from the unchanged caller hit floor.
	 * Existing callers retain the four-hit contract; five through ten-hit evidence needs an explicit match.
	 */
	public static void export(Path preparation,Path[] destinations,Parameters[] parameters,int threads,
			int fittingMinHits)throws Exception{
		require(fittingMinHits>=4 && fittingMinHits<=10,"Supported strict-UNION fitting floors are4 through10");
		exportInternal(preparation,destinations,parameters,threads,fittingMinHits,null,null,null);
	}

	/** Reuses one member-only measurement and one negative scan for all explicit buffer cells.
	 * Omitting this API preserves the existing exporter; beta0 is an enabled member baseline.
	 */
	public static void exportBuffered(Path preparation,Path memberStatistics,Path[] destinations,
			Parameters[] parameters,double[] betas,int threads,int fittingMinHits)throws Exception{
		require(memberStatistics!=null && betas!=null && parameters!=null && betas.length==parameters.length &&
			fittingMinHits>=4 && fittingMinHits<=10,"Buffered export needs matched beta cells, member statistics and fitting hits4..10");
		for(double value:betas){beta(value);}
		exportInternal(preparation,destinations,parameters,threads,fittingMinHits,null,
			memberStatistics.toAbsolutePath().normalize(),betas.clone());
	}

	/** Import only the maximum from the original family-side exposure, without new alignments.
	 * The original recipe must occur in the completed preparation's input inventory.
	 * Pooled maxima cannot reconstruct per-panel maxima or any lower order statistic.
	 */
	public static void exportPooledMaxima(Path preparation,Path originalRecipe,Path destination,
			Parameters parameters,int threads)throws Exception{
		require(originalRecipe!=null && parameters!=null && maximumOnly(parameters),
			"Saved pooled maxima support only exact p=1 or capped fraction=0; a lower rank needs retained scores");
		exportInternal(preparation,new Path[]{destination},new Parameters[]{parameters},threads,0,
			originalRecipe.toAbsolutePath().normalize(),null,null);
	}

	/** Shared publication keeps the runtime resource graph and terminal arithmetic identical. */
	private static void exportInternal(Path preparation,Path[] destinations,Parameters[] parameters,int threads,
			int fittingMinHits,Path originalRecipe,Path memberStatistics,double[] betas)throws Exception{
		require(preparation!=null && destinations!=null && parameters!=null && parameters.length>0 &&
			destinations.length==parameters.length && threads>0,"Export needs a completed preparation, matched cells and positive workers");
		final Path directory=preparation.toAbsolutePath().normalize();
		final boolean pooled=originalRecipe!=null;
		final Path recipe=directory.resolve("classifier.config"),tails=directory.resolve(pooled ?
			"raw_calibration.tsv.gz" : "negative_score_tails.tsv.gz");
		final Path references=directory.resolve("references.tsv.gz"),completion=directory.resolve("preparation_inputs.tsv");
		final StructuralInputs evidence=new StructuralInputs();
		for(Path path:new Path[]{recipe,tails,references,completion}){evidence.track(path);}
		requireCompleted(completion,new Path[]{recipe,tails,references});
		if(pooled){evidence.track(originalRecipe);requireCompleted(completion,new Path[]{originalRecipe});}
		final FamilyScoringPackage pack=new FamilyScoringPackage(recipe,FamilyCalibration.VerificationMode.STRUCTURAL);
		final HashMap<String,String> options=pack.resolvedOptions();
		require(pack.compactHeader()==null && !options.containsKey(KEY) &&
			references.toString().equals(options.get("familyreferences")),
			"Percentile export requires the completed preparation's exact sibling references and original noncompact recipe");
		final TreeMap<String,Stamp> bindings=dependencies(options);
		final HashSet<Path> outputs=new HashSet<Path>();
		for(int c=0;c<destinations.length;c++){
			require(parameters[c]!=null && destinations[c]!=null,"Every exported cell needs explicit controls and a destination");
			final Path out=destinations[c].toAbsolutePath().normalize();
			require(!Files.exists(out,LinkOption.NOFOLLOW_LINKS) && outputs.add(out),"Each cell destination must be distinct and fresh: "+out);
			Path existing=out.getParent();
			while(existing!=null && !Files.exists(existing)){existing=existing.getParent();}
			require(existing!=null && !existing.toRealPath().startsWith(directory.toRealPath()),
				"Cell outputs must stay outside the completed preparation directory");
		}
		final FamilyTailCascade.LoadedClassifier parent=pack.load(threads);
		final FamilyReference[] physical=parent.percentileReferences();
		if(memberStatistics!=null){evidence.track(memberStatistics);}
		final FamilyMemberRetention.Binding members=memberStatistics==null ? null : FamilyMemberRetention.load(memberStatistics,parent);
		final Changes changes=new Changes(parameters.length,parent.familyCount());
		final float[][] identity=new float[parameters.length][parent.familyCount()],score=new float[parameters.length][parent.familyCount()];
		for(int c=0;c<parameters.length;c++){
			Arrays.fill(identity[c],parameters[c].identityFloor);Arrays.fill(score[c],parameters[c].scoreFloor);
		}
		final String provenance=pooled ? readPooledMaxima(tails,originalRecipe,completion,parent,physical,
			options,parameters[0],identity[0],score[0],changes,evidence) :
			readTails(tails,parent,physical,options,parameters,identity,score,changes,fittingMinHits,members);
		pack.verify();evidence.verify();verify(bindings);
		for(int c=0;c<parameters.length;c++){
			final Path out=destinations[c].toAbsolutePath().normalize();Files.createDirectories(out);
			// This table continues to describe negative-quantile movement, before any member baseline.
			changes.write(out.resolve("cutoff_changes.tsv"),c,parameters[c],identity[c],score[c]);
			final BufferedGates buffered=members==null ? null : new BufferedGates(parent,members,parameters[c],betas[c],
				identity[c],score[c],changes.measured,out);
			final Path threshold=out.resolve("negative_thresholds.tsv");
			writeThresholds(threshold,recipe,Stamp.read(tails),provenance,parent,options,bindings,parameters[c],identity[c],score[c],pooled,
				buffered,memberStatistics==null ? null : Stamp.read(memberStatistics));
			final HashMap<String,String> selected=new HashMap<String,String>(options);
			selected.put(KEY,threshold.toString());selected.put(KEY+"sha80","unmeasured");
			final FamilyTailCascade.LoadedClassifier reloaded=load(threshold,parent,selected);
			for(int i=0;i<parent.familyCount();i++){
				require(reloaded.familyIdentityGateAt(i)==identity[c][i] && reloaded.familyBlosumGateAt(i)==score[c][i] &&
					reloaded.familyEffectiveIdentityLowerAt(i)==(buffered==null ? parameters[c].identityFloor : buffered.identityStart[i]),
					"Threshold reload must preserve the exact exported float gates and bound identity precheck");
			}
			final ByteBuilder config=new ByteBuilder("verification=structural\n");
			for(String key:new TreeSet<String>(selected.keySet())){config.append(key).append('=').append(selected.get(key)).nl();}
			write(out.resolve("classifier.config"),config);
			write(out.resolve("measured_counts.tsv"),changes.distribution);
			if(!pooled){
				write(out.resolve("fitting_exposure.tsv"),new ByteBuilder("#family_negative_fitting_exposure\t1\n")
					.append("source_tails\tfitminhits\tselection\n").append(tails.toString()).tab().append(fittingMinHits)
					.append("\tstrict_shortlist_union\n"));
			}else{
				write(out.resolve("fitting_exposure.tsv"),new ByteBuilder("#family_negative_pooled_maximum_exposure\t1\n")
					.append("#source_maxima\t").append(tails.toString()).nl().append(provenance)
					.append("#per_panel_maxima\tunavailable\n#lower_ranks\tunavailable\n")
					.append("#precision\tpooled_original_double_cast_to_assignment_float_before_padding\n"));
			}
			pack.verify();evidence.verify();verify(bindings);
			if(members!=null){members.verify();}
			write(out.resolve("PASS"),new ByteBuilder("FAMILY_NEGATIVE_PERCENTILE_EXPORT_PASS\n"));
		}
	}

	/** Package-local application after ordinary ranking/GC binding; an option override
	 * must not silently reuse thresholds measured under another search policy.
	 */
	static FamilyTailCascade.LoadedClassifier load(Path file,FamilyTailCascade.LoadedClassifier parent,
			HashMap<String,String> selected)throws Exception{
		require(file!=null && parent!=null && selected!=null,"Threshold loading requires its actual classifier and resolved recipe");
		validateBlendOptions(selected);
		final StructuralInputs inputState=new StructuralInputs();inputState.track(file);
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		final HashMap<String,String> recorded=new HashMap<String,String>();
		final TreeMap<String,Stamp> bindings=new TreeMap<String,Stamp>();
		final float[] identity=new float[parent.familyCount()],score=new float[parent.familyCount()];
		final float[] identityStart=new float[parent.familyCount()],scoreStart=new float[parent.familyCount()];
		Parameters parameters=null;Path recipe=null;int rows=0,capacity=0,panels=0;boolean columns=false,source=false;
		boolean sourceRecipe=false,sourceManifest=false,sourceExposure=false;
		boolean buffered=false,memberControl=false,memberSource=false;double memberBeta=0;
		final HashSet<String> panelNames=new HashSet<String>();
		try{
			final byte[] magic=input.nextLine();
			if(FamilyPortableThresholds.recognizes(magic)){return FamilyPortableThresholds.load(file,parent,selected);}
			final boolean pooled=Arrays.equals(magic,MAXIMUM_THRESHOLD_MAGIC.getBytes(StandardCharsets.US_ASCII));
			buffered=Arrays.equals(magic,BUFFERED_THRESHOLD_MAGIC.getBytes(StandardCharsets.US_ASCII));
			require(!buffered || !selected.containsKey(BLEND_A),"Buffered member gates cannot also use the old convex blend");
			require(buffered || pooled || Arrays.equals(magic,THRESHOLD_MAGIC.getBytes(StandardCharsets.US_ASCII)),
				"Unsupported terminal-threshold schema");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(!columns){
					if(lp.termEquals("#member_buffer",0)){
						require(buffered && !memberControl && lp.terms()==4 && lp.termEquals("0.999",2) &&
							lp.termEquals("raw_double_buffer_then_lower_f32_max_encoded_floor",3),"Unsupported or repeated member-buffer policy");
						memberBeta=beta(decimal(lp,1));memberControl=true;
					}else if(lp.termEquals("#source_members",0)){
						require(buffered && !memberSource && lp.terms()==4 && count(lp,2)>0 && count(lp,3)>=0,
							"Buffered gates require one member-statistics provenance record");
						absolute(lp.parseString(1));memberSource=true;
					}else if(lp.termEquals("#parameters",0)){
						require(parameters==null && lp.terms()==9,"Threshold controls must occur once with a mode and seven values");
						parameters=new Parameters(Mode.parse(lp.parseString(1)),decimal(lp,2),decimal(lp,3),decimal(lp,4),decimal(lp,5),decimal(lp,6),decimal(lp,7),decimal(lp,8));
					}else if(lp.termEquals("#parent",0)){
						require(recipe==null && lp.terms()==2,"Threshold parent must occur once");recipe=absolute(lp.parseString(1));
					}else if(lp.termEquals("#source_tails",0) || lp.termEquals("#source_maxima",0)){
						require(pooled==lp.termEquals("#source_maxima",0) && !source && lp.terms()==4 && count(lp,2)>0 && count(lp,3)>=0,
							"Source provenance must match its threshold schema and declare path/bytes/mtime once");
						absolute(lp.parseString(1));source=true;
					}else if(lp.termEquals("#source_preparation",0) || lp.termEquals("#source_panel_manifest",0)){
						final boolean preparation=lp.termEquals("#source_preparation",0);
						require(pooled && !(preparation ? sourceRecipe : sourceManifest) && lp.terms()==4 &&
							count(lp,2)>0 && count(lp,3)>=0,"Pooled maxima require distinct recipe and panel-manifest provenance");
						absolute(lp.parseString(1));
						if(preparation){sourceRecipe=true;}else{sourceManifest=true;}
					}else if(lp.termEquals("#source_exposure",0)){
						require(pooled && !sourceExposure && lp.terms()==4 && lp.termEquals("family_side_ranked_topN",1) &&
							count(lp,2)>0 && count(lp,2)<=1024 && count(lp,3)>0 && count(lp,3)<=1000000,
							"Pooled maximum provenance needs the original family-side hit floor and topN");
						sourceExposure=true;
					}else if(lp.termEquals("#source_capacity",0)){
						require(!pooled && capacity==0 && lp.terms()==2 && count(lp,1)>0 && count(lp,1)<=Integer.MAX_VALUE-8,
							"Source tail capacity must be positive and declared once");capacity=(int)count(lp,1);
					}else if(lp.termEquals("#source_panel",0)){
						require(lp.terms()==5 && count(lp,1)==panels && panelNames.add(lp.parseString(2)) && count(lp,4)>0,
							"Source panels must be distinct, ordered and have positive query counts");absolute(lp.parseString(3));panels++;
					}else if(lp.termEquals("#option",0)){
						require(lp.terms()==3 && recorded.put(lp.parseString(1),lp.parseString(2))==null,"Duplicate or malformed threshold policy option");
					}else if(lp.termEquals("#input",0)){
						require(lp.terms()==4,"Threshold dependency needs path, size and mtime_ns");
						final Path path=absolute(lp.parseString(1));
						require(bindings.put(path.toString(),new Stamp(path,count(lp,2),count(lp,3)))==null,"Duplicate threshold dependency");
					}else{
						require(Arrays.equals(line,(buffered ? BUFFERED_THRESHOLD_COLUMNS : THRESHOLD_COLUMNS).getBytes(StandardCharsets.US_ASCII)),"Unknown threshold header");
						final HashMap<String,String> actual=new HashMap<String,String>(selected);actual.remove(KEY);actual.remove(KEY+"sha80");
						actual.remove(BLEND_A);actual.remove(BLEND_B);
						require(parameters!=null && recipe!=null && source && panels>0 &&
							(buffered==memberControl && buffered==memberSource) &&
							(pooled ? maximumOnly(parameters) && sourceRecipe && sourceManifest && sourceExposure : capacity>0),
							"Threshold controls, source provenance or exact parent policy differ");
						if(FamilyEval.isTestMode()){
							// FamilyTailCascade checks the current reference/recipe, not this saved threshold's units.
							require(FamilyScoringPackage.resolveScoring(recorded).same(parent.alignmentScoring()) &&
								parent.alignmentModeName().equals(recorded.getOrDefault("alignmentmode", "glocal_full_query")) &&
								parent.alignmentMinimumSpan()==Parse.parseKMG(recorded.getOrDefault("alignmentminspan", "0")) &&
								parent.alignmentMinimumPaired()==Parse.parseKMG(recorded.getOrDefault("alignmentminpaired", "0")),
								"Terminal thresholds must retain their scorer, alphabet, units and alignment geometry");
						}
						final java.util.TreeSet<String> keys=new java.util.TreeSet<String>(recorded.keySet());
						keys.addAll(actual.keySet());
						for(String key:keys){FamilyEval.identityCheck("parent_policy."+key,recorded.get(key),actual.get(key));}
						verify(bindings);
						FamilyEval.identityCheck("dependency_paths",bindings.keySet(),dependencies(actual).keySet());
						columns=true;
					}
					continue;
				}
				require(lp.terms()==(buffered ? 6 : 4) && rows<identity.length && lp.parseInt(0)==parent.familyRankAt(rows) &&
					lp.termEquals(parent.familyIdAt(rows),1),"Threshold rows must cover the exact ordered live-family roster");
				identity[rows]=bits(lp,2);score[rows]=bits(lp,3);
				if(buffered){
					identityStart[rows]=bits(lp,4);scoreStart[rows]=bits(lp,5);
					require(identityStart[rows]>=parameters.identityFloor && identityStart[rows]<=100 &&
						scoreStart[rows]>=parameters.scoreFloor && identity[rows]>=identityStart[rows] && score[rows]>=scoreStart[rows],
						"Buffered final gates must retain their per-family start and global floor");
					if(memberBeta==1 || !parent.familyAlignmentEnabledAt(rows)){
						require(identityStart[rows]==parameters.identityFloor && scoreStart[rows]==parameters.scoreFloor,
							"Strictly global and unavailable-member rows must keep exact global starts");
					}
				}
				require(identity[rows]>=parameters.identityFloor && score[rows]>=parameters.scoreFloor,
					"Threshold rows cannot fall below their explicit global baselines");rows++;
			}
		}finally{require(!input.close(),"Threshold sidecar read failed: "+file);}
		require(columns && rows==identity.length,"Incomplete threshold roster");
		verify(bindings);inputState.verify();
		if(selected.containsKey(BLEND_A)){applyBlend(parent,parameters,selected,identity,score);}
		final FamilyTailCascade.AlignmentGateComparison comparison=loadGateMapping(file,parent,identity,score);
		return buffered ? parent.withNegativePercentileGates(parameters.identityFloor,identityStart,identity,score) :
				parent.withNegativePercentileGates(parameters.identityFloor,null,identity,score,comparison);
	}

	/** Optional strict-ramp sidecar maps the active package back to its base and M90 gates. */
	private static FamilyTailCascade.AlignmentGateComparison loadGateMapping(final Path threshold,
			final FamilyTailCascade.LoadedClassifier parent, final float[] activeIdentity,
			final float[] activeScore)throws IOException{
		final Path mapping=threshold.getParent().resolve("gate_mapping.tsv");
		if(!Files.exists(mapping)){return null;}
		final float[] baseIdentity=new float[activeIdentity.length],baseScore=new float[activeIdentity.length];
		final float[] m90Identity=new float[activeIdentity.length],m90Score=new float[activeIdentity.length];
		final ByteFile input=ByteFile.makeByteFile(mapping.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int rows=0;boolean columns=false;
		try{
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(lp.terms()<1 || line[0]=='#'){continue;}
				if(!columns){
					require(lp.terms()==8 && lp.termEquals("family_id",0) && lp.termEquals("roster_rank",1) &&
						lp.termEquals("old_identity",4) && lp.termEquals("new_identity",5) &&
						lp.termEquals("old_score",6) && lp.termEquals("new_score",7),
						"Malformed gate mapping header: "+mapping);
					columns=true;continue;
				}
				require(lp.terms()==8 && rows<activeIdentity.length &&
					lp.termEquals(parent.familyIdAt(rows),0) && lp.parseInt(1)==parent.familyRankAt(rows),
					"Gate mapping rows must cover the exact ordered live-family roster");
				baseIdentity[rows]=mappedFloat(lp,4);m90Identity[rows]=mappedFloat(lp,5);
				baseScore[rows]=mappedFloat(lp,6);m90Score[rows]=mappedFloat(lp,7);
				require(m90Identity[rows]==activeIdentity[rows] && m90Score[rows]==activeScore[rows],
					"M90 gate mapping must agree exactly with the loaded active thresholds");
				rows++;
			}
		}finally{require(!input.close(),"Gate mapping read failed: "+mapping);}
		require(columns && rows==activeIdentity.length,"Incomplete gate mapping roster");
		return new FamilyTailCascade.AlignmentGateComparison(baseIdentity,baseScore,m90Identity,m90Score);
	}

	/** Parse M90 sidecar floats, including Float.MAX_VALUE written with exponent notation. */
	private static float mappedFloat(final LineParser1 lp, final int column){
		return Float.parseFloat(lp.parseString(column));
	}

	/** Optional derived policy belongs to the classifier recipe, never the original sidecar.
	 * Absence is a separate mode: no weight pair reproduces N for every ordering of L and N.
	 * Validates the optional pair of blend weights in the classifier recipe.
	 * Omitting both weights keeps the original gates. Supplying both requires a negative-threshold sidecar.
	 */
	static void validateBlendOptions(HashMap<String, String> options){
		require(options!=null,"Terminal blend validation requires the resolved classifier options");
		final boolean hasA=options.containsKey(BLEND_A), hasB=options.containsKey(BLEND_B);
		require(hasA==hasB,"Specify negativeblenda and negativeblendb together; omit both to preserve the original gates");
		if(!hasA){return;}
		require(options.containsKey(KEY),"Negative blend weights require an explicit negative-threshold sidecar");
		final double a=blendWeight(options, BLEND_A), b=blendWeight(options, BLEND_B);
		require(Math.abs((a+b)-1)<=1e-12,
			"Terminal blend weights must sum to one (absolute tolerance 1e-12); effective b is 1-a");
	}

	/** Validate each supplied weight before the paired sum check; neither may leave [0,1]. */
	private static double blendWeight(HashMap<String, String> options, String key){
		final double value=Double.parseDouble(options.get(key));
		require(Double.isFinite(value) && value>=0 && value<=1,
			"Terminal blend weight must be finite and in [0,1]: "+key+"="+options.get(key));
		return value;
	}

	/** Blend final stored N with the operational downward-rounded member L once per live family.
	 * The original references, sidecar, availability and inclusive global identity lower stay intact.
	 * Supplied b is validated within the sum tolerance, then replaced by 1-a for arithmetic.
	 * Interpolation uses double precision; the final bound rounds upward to float32.
	 */
	private static void applyBlend(FamilyTailCascade.LoadedClassifier parent,Parameters parameters,
			HashMap<String,String> options,float[] identity,float[] score){
		final FamilyReference[] families=parent.config().families;
		assert(families.length==identity.length && score.length==identity.length) :
			"Sidecar rows and SearchConfig.families are live-ordinal arrays; physical empty rows must not shift weights";
		final double a=blendWeight(options,BLEND_A),b=1-a;
		for(int i=0;i<families.length;i++){
			final FamilyReference family=families[i];
			assert(family.members>0 && family.rank==parent.familyRankAt(i)) :
				"The terminal sidecar was validated against this live-family roster before blending";
			if(family.alignmentCalibration!=FamilyReference.AlignmentCalibration.ENABLED){continue;}
			identity[i]=blendGate(family.identityLower,identity[i],parameters.identityFloor,a,b);
			score[i]=blendGate(family.blosumLower,score[i],parameters.scoreFloor,a,b);
		}
	}

	/** Evaluate a*min+b*max from the nearer endpoint, with b=1-a.
	 * A float endpoint span is finite in double; moving at most half that span keeps
	 * rounding inside the endpoints, including equal bounds and weights exactly 0/1.
	 */
	private static float blendGate(float lower,float negative,float floor,double a,double b){
		assert(Float.isFinite(lower) && Float.isFinite(negative) && Float.isFinite(floor) && negative>=floor) :
			"Validated reference/sidecar gates must be finite and N must respect its original global floor";
		assert(a>=0 && a<=1 && b==1-a) :
			"Paired options were validated before loading; arithmetic uses the complement to exclude tolerance-driven extrapolation";
		final double low=Math.min(lower,negative),high=Math.max(lower,negative),span=high-low;
		final double sum=a<=.5 ? high-a*span : low+b*span;
		require(Double.isFinite(sum),"Terminal blend arithmetic overflowed before applying its global floor");
		assert(sum>=low && sum<=high) :
			"Convex interpolation from the nearer endpoint moves at most half a finite span; pre-floor bound="+
			sum+" must remain between "+low+" and "+high+" for a="+a+", b="+b;
		return FamilyGateCodec.roundUpper(Math.max(floor,sum));
	}

	/** Only these controls select the maximum independently of the population size. */
	private static boolean maximumOnly(Parameters parameters){
		return parameters.mode==Mode.EXACT_PERCENTILE && parameters.value==1 ||
			parameters.mode==Mode.CAPPED_FRACTION && parameters.value==0;
	}

	/** Read original raw maxima and real per-panel measured counts, never fabricate score tails.
	 * For identical observations, float(max(double scores)) equals max(float scores).
	 * The same monotone padding for every panel lets the pooled maximum determine the terminal gate.
	 */
	private static String readPooledMaxima(Path raw,Path manifest,Path completion,
			FamilyTailCascade.LoadedClassifier parent,FamilyReference[] families,HashMap<String,String> options,
			Parameters params,float[] identity,float[] score,Changes changes,StructuralInputs evidence)throws IOException{
		assert(maximumOnly(params) && identity.length==parent.familyCount()) :
			"Pooled maxima cannot answer lower order statistics or a substituted live roster";
		final HashMap<String,String> preparation=readPreparationOptions(manifest);
		require("family_preparation_v1".equals(preparation.get("schema")) &&
			!preparation.containsKey("negativeselection") && !preparation.containsKey("fitminhits") &&
			(!preparation.containsKey("negativescoretail") || Parse.parseKMG(preparation.get("negativescoretail"))==0),
			"Pooled maximum import requires the original family-side preparation, without UNION or retained-tail overrides");
		final long top=positiveOption(preparation,"uppertop",1000000),
			floor=positiveOption(preparation,"ddlreject",1024);
		require(positiveOption(preparation,"expectedfamilies",1000000)==families.length,
			"Original preparation family census differs from its completed references");
		FamilyBlacklistBinding.applyDefaults(preparation);
		for(Map.Entry<String,String> entry:options.entrySet()){
			final String key=entry.getKey();
			require(preparation.containsKey(key) || PUBLISHED_KEYS.contains(key),"Missing original preparation policy: "+key);
			if(preparation.containsKey(key)){
				require(entry.getValue().equals(preparation.get(key)),"Original preparation and classifier policy differ: "+key);
			}
		}
		require(FamilyScoringPackage.resolveScoring(preparation).binding().equals(parent.alignmentScoring().binding()) &&
			parent.alignmentModeName().equals(preparation.get("alignmentmode")) &&
			Parse.parseKMG(preparation.get("alignmentminspan"))==parent.alignmentMinimumSpan() &&
			(preparation.containsKey("alignmentminpaired") ? Parse.parseKMG(preparation.get("alignmentminpaired")) : 0)==parent.alignmentMinimumPaired(),
			"Original raw maxima must use this classifier's scorer and complete alignment geometry");
		require(preparation.containsKey("negativepanels"),"Original preparation must name its negative-panel manifest");
		final Path panelFile=absolute(preparation.get("negativepanels"));
		evidence.track(panelFile);requireCompleted(completion,new Path[]{manifest,panelFile});
		final ArrayList<String> names=new ArrayList<String>();final ArrayList<Path> paths=new ArrayList<Path>();
		final ArrayList<Long> sizes=new ArrayList<Long>();
		final ByteBuilder provenance=new ByteBuilder();
		appendSourceStamp(provenance,"#source_preparation",Stamp.read(manifest));
		appendSourceStamp(provenance,"#source_panel_manifest",Stamp.read(panelFile));
		provenance.append("#source_exposure\tfamily_side_ranked_topN\t").append(floor).tab().append(top).nl();
		readMaximumPanels(panelFile,top,names,paths,sizes,provenance);
		requireCompleted(completion,paths.toArray(new Path[paths.size()]));
		final boolean omitted=preparation.containsKey("omitrawcosine") && Parse.parseBoolean(preparation.get("omitrawcosine"));
		final String expected=maximumRawHeader(names,omitted);
		final long[][] measurements=new long[names.size()][parent.familyCount()];
		final ByteFile input=ByteFile.makeByteFile1(raw.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int physical=0,live=0;long members=0;
		final int idColumn=omitted ? 11 : 10,scoreColumn=idColumn+1,modeColumn=idColumn+2,
			spanColumn=modeColumn+1,memberColumn=modeColumn+2,panelColumn=modeColumn+6;
		try{
			header(input,expected);
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				require(physical<families.length && lp.terms()==panelColumn+7*names.size(),"Raw maximum table has extra rows or a wrong field count");
				final FamilyReference family=families[physical++];
				require(count(lp,0)==family.rank && lp.termEquals(family.id,1) && count(lp,2)==family.members,
					"Raw maxima must match every physical reference rank, ID and member count");
				members=Math.addExact(members,family.members);
				if(family.members==0){
					for(int c=3;c<lp.terms();c++){require(lp.termEquals("NA",c),"Empty raw families must have only unavailable fields");}
					continue;
				}
				validateMaximumMember(lp,family,memberColumn);
				require(lp.termEquals(parent.alignmentModeName(),modeColumn) && count(lp,spanColumn)==parent.alignmentMinimumSpan(),
					"Raw row alignment geometry differs from the original classifier");
				if(omitted){require(lp.termEquals("NA",9) && lp.termEquals("cosine_unavailable",10),"Omitted raw cosine must remain unavailable");}
				else{final double cosine=decimal(lp,9);require(Double.isFinite(cosine) && cosine>=0 && cosine<=1,"Raw cosine is outside its measured domain");}
				long measured=0;
				for(int p=0;p<names.size();p++){
					final int c=panelColumn+7*p;
					final long scanned=count(lp,c),admitted=count(lp,c+1),selected=count(lp,c+2),eligible=count(lp,c+3);
					final long failed=Math.addExact(count(lp,c+4),Math.addExact(count(lp,c+5),count(lp,c+6)));
					require(scanned==sizes.get(p) && admitted<=scanned && selected==Math.min(top,admitted) &&
						selected==Math.addExact(eligible,failed),"Family-side raw counts must conserve actual selected query outcomes");
					measurements[p][live]=eligible;measured=Math.addExact(measured,eligible);
					if(eligible>0){changes.familyPanels++;}
				}
				if(measured==0){
					require(lp.termEquals("NA",idColumn) && lp.termEquals("NA",scoreColumn),"Unmeasured maxima must be unavailable, not zero");
				}else{
					final double rawIdentity=decimal(lp,idColumn),rawScore=decimal(lp,scoreColumn);
					final float id=(float)rawIdentity,ratio=(float)rawScore;
					require(Double.isFinite(rawIdentity) && rawIdentity>=0 && rawIdentity<=100 &&
						Double.isFinite(rawScore) && Float.isFinite(id) && Float.isFinite(ratio),"Raw maxima must be finite and representable at assignment precision");
					identity[live]=params.identity(id);score[live]=params.score(ratio);
					changes.identityMax[live]=id;changes.scoreMax[live]=ratio;changes.measured[live]=true;
				}
				live++;
			}
		}finally{require(!input.close(),"Could not finish reading original pooled maxima");}
		require(physical==families.length && live==parent.familyCount() &&
			members==positiveOption(preparation,"expectedmembers",Long.MAX_VALUE),"Raw maximum table is incomplete or has a different member census");
		for(int p=0;p<names.size();p++){
			System.arraycopy(measurements[p],0,changes.measurements,0,live);changes.panel(names.get(p),"NA");
		}
		return provenance.toString();
	}

	/** Match member availability and original lowers without reintroducing them into terminal gates. */
	private static void validateMaximumMember(LineParser1 lp,FamilyReference family,int memberColumn){
		final long measured=count(lp,memberColumn),failed=count(lp,memberColumn+1);
		require(Math.addExact(measured,failed)==family.members &&
			(measured>0)==(family.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED),
			"Raw member alignment counts and reference availability disagree");
		for(int c=4;c<=8;c+=2){require(count(lp,c)<=family.members,"Retained member counts cannot exceed the actual family");}
		for(int c=memberColumn+2;c<=memberColumn+3;c++){
			require(lp.termEquals("true",c) || lp.termEquals("false",c),"Raw quota availability must be an explicit boolean");
		}
		if(measured==0){require(lp.termEquals("NA",5) && lp.termEquals("NA",7),"Unavailable member gates must remain unavailable");}
		else{
			final double id=decimal(lp,5),score=decimal(lp,7);
			require(Double.isFinite(id) && id>=0 && id<=100 && Double.isFinite(score) &&
				FamilyGateCodec.lower(id)==family.identityLower && FamilyGateCodec.lower(score)==family.blosumLower,
				"Original raw member lowers differ from the matching prepared references");
		}
	}

	/** Preparation recipes use the producer's simple key=value grammar, not nested configuration includes. */
	static HashMap<String,String> readPreparationOptions(Path manifest){
		final HashMap<String,String> result=new HashMap<String,String>();
		final ByteFile input=ByteFile.makeByteFile1(manifest.toString(),false);
		try{
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				final String text=new String(line,StandardCharsets.UTF_8).trim();
				if(text.isEmpty() || text.startsWith("#")){continue;}
				final String[] pair=Parse.splitOnFirst(text,'=');
				require(pair.length==2,"Original preparation requires key=value records");
				final String key=pair[0].trim().toLowerCase(java.util.Locale.ROOT),value=pair[1].trim();
				require(!key.isEmpty() && !value.isEmpty() && result.put(key,value)==null,"Empty or duplicate original preparation option");
			}
		}finally{require(!input.close(),"Could not read original preparation options");}
		for(String key:new ArrayList<String>(result.keySet())){
			if(key.endsWith("sha80")){
				final String role=key.substring(0,key.length()-5);
				if(result.containsKey(role)){result.put(role,manifest.getParent().resolve(result.get(role)).normalize().toString());}
			}
		}
		return result;
	}

	/** Read declared panel populations without rescoring them or inventing per-panel maxima. */
	private static void readMaximumPanels(Path file,long top,ArrayList<String> names,ArrayList<Path> paths,
			ArrayList<Long> sizes,ByteBuilder provenance){
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);final LineParser1 lp=new LineParser1('\t');
		try{
			header(input,"panel\tpath\tsha80\tqueries");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);require(lp.terms()==4,"Original negative manifest must retain four columns");
				final String name=lp.parseString(0),rawPath=lp.parseString(1);
				require(!rawPath.isEmpty(),"Original panel path cannot be empty");
				final Path path=file.getParent().resolve(rawPath).normalize();
				final long size=count(lp,3);
				require(!name.isEmpty() && !name.equals("positive") && !names.contains(name) && !paths.contains(path) &&
					size>=top && (lp.termEquals("unmeasured",2) || lp.parseString(2).matches("[0-9a-f]{20}")),
					"Original panel declarations must have unique names/paths and valid counts/identity labels");
				provenance.append("#source_panel\t").append(names.size()).tab().append(name).tab().append(path.toString()).tab().append(size).nl();
				names.add(name);paths.add(path);sizes.add(size);
			}
		}finally{require(!input.close(),"Could not read original negative-panel declarations");}
		require(!names.isEmpty(),"Pooled maxima need their original panel roster");
	}

	/** Exact legacy raw schema excludes UNION-specific columns and future incompatible formats. */
	private static String maximumRawHeader(ArrayList<String> panels,boolean omitted){
		final StringBuilder header=new StringBuilder("roster_rank\tfamily_id\tmembers\tcosine_lower\tcosine_retained\tidentity_lower\tidentity_retained\tblosum_lower\tblosum_retained\tcosine_upper");
		if(omitted){header.append("\tcosine_upper_state");}
		header.append("\tidentity_upper\tblosum_upper\talignment_mode\talignment_min_span\tmember_alignment_measured\tmember_alignment_failed\tidentity_quota_achievable\tblosum_quota_achievable");
		for(String panel:panels){
			for(String field:MAXIMUM_PANEL_FIELDS){header.append('\t').append(panel).append('_').append(field);}
		}
		return header.toString();
	}

	/** Require a real bounded source setting before exposing it as calibration provenance. */
	private static long positiveOption(HashMap<String,String> options,String key,long maximum){
		require(options.containsKey(key),"Missing original preparation option: "+key);
		final long value=Parse.parseKMG(options.get(key));
		require(value>0 && value<=maximum,"Original preparation option outside supported bounds: "+key);return value;
	}

	/** Source stamps describe export-time observations, not cryptographic producer authentication. */
	private static void appendSourceStamp(ByteBuilder out,String role,Stamp stamp){
		out.append(role).tab().append(stamp.path.toString()).tab().append(stamp.size).tab().append(stamp.modified).nl();
	}

	/** Single ordered pass; memory is the small cell/family output arrays plus one input line. */
	private static String readTails(Path file,FamilyTailCascade.LoadedClassifier parent,FamilyReference[] families,
			HashMap<String,String> options,Parameters[] params,float[][] identity,float[][] score,Changes changes,int fittingMinHits,
			FamilyMemberRetention.Binding members){
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		final HashMap<String,String> meta=new HashMap<String,String>(),preparation=new HashMap<String,String>();
		final ArrayList<String> panels=new ArrayList<String>();final ArrayList<Long> sizes=new ArrayList<Long>();
		final HashSet<String> panelPaths=new HashSet<String>();
		final ByteBuilder provenance=new ByteBuilder();
		int capacity=0,panel=0,physical=0,live=0;boolean columns=false;
		final int[] positions=new int[params.length];
		try{
			header(input,TAIL_MAGIC);
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(!columns){
					if(lp.termEquals("#preparation_option",0)){
						require(lp.terms()==3 && preparation.put(lp.parseString(1),lp.parseString(2))==null,"Duplicate or malformed preparation option");
					}else if(lp.termEquals("#panel",0)){
						require(lp.terms()==5 && lp.parseInt(1)==panels.size() && !panels.contains(lp.parseString(2)) &&
							panelPaths.add(absolute(lp.parseString(3)).toString()) && count(lp,4)>0,"Malformed, repeated or unordered panel declaration");
						panels.add(lp.parseString(2));sizes.add(count(lp,4));
						provenance.append("#source_panel\t").append(panels.size()-1).tab().append(lp.parseString(2)).tab()
							.append(lp.parseString(3)).tab().append(count(lp,4)).nl();
					}else if(line.length>0 && line[0]=='#'){
						require(lp.terms()==2 && meta.put(lp.parseString(0),lp.parseString(1))==null,"Duplicate or malformed tail metadata");
					}else{
						require(Arrays.equals(line,TAIL_COLUMNS.getBytes(StandardCharsets.US_ASCII)),"Unexpected score-tail columns");
						validateMetadata(meta,preparation,options,parent,fittingMinHits);
						if(members!=null){members.verifyPreparation(preparation);}
						capacity=Integer.parseInt(meta.get("#capacity"));
						require(capacity>0 && capacity<=Integer.MAX_VALUE-8 && !panels.isEmpty(),"Tail capacity and panel roster must be positive");
						columns=true;
					}
					continue;
				}
				require(panel<panels.size() && physical<families.length && lp.terms()==11 &&
					lp.termEquals(panels.get(panel),0),"Tail rows must cover each declared panel in order");
				final FamilyReference family=families[physical];
				require(lp.parseInt(1)==family.rank && lp.termEquals(family.id,2),"Tail physical roster differs from sibling references");
				final long fm=count(lp,4),qm=count(lp,5),overlap=count(lp,6),measured=count(lp,7),retained=count(lp,8);
				require(overlap<=fm && overlap<=qm && measured==Math.addExact(fm,qm)-overlap &&
					measured<=sizes.get(panel) && retained==Math.min((long)capacity,measured),"Tail counts violate unique measured union/support");
				if(family.members>0){changes.measurements[live]=measured;}
				if(measured==0){
					require(lp.termEquals(family.members==0 ? "EMPTY_FAMILY" : "NO_MEASURED",3) &&
						lp.termEquals("-",9) && lp.termEquals("-",10),"Unobserved families need explicit missing tails, never fabricated zero scores");
				}else{
					require(family.members>0 && lp.termEquals("MEASURED",3),"Only live families may contain measured negative evidence");
					for(int c=0;c<params.length;c++){
						final long fromTop=params[c].requestedRank(measured);
						if(fromTop>retained){
							if(params[c].mode!=Mode.CAPPED_FRACTION){throw new IllegalArgumentException("Requested order statistic is outside retained support: panel="+
								panels.get(panel)+", family="+family.id+", measured="+measured+", requiredTop="+fromTop+", retained="+retained);}
							changes.counts[c][4]++;
						}
						positions[c]=(int)Math.min(fromTop,retained)-1;
					}
					select(lp,9,(int)retained,positions,params,identity,live,true,changes);
					select(lp,10,(int)retained,positions,params,score,live,false,changes);
					changes.measured[live]=true;changes.familyPanels++;
				}
				if(family.members>0){live++;}
				if(++physical==families.length){
					assert(live==parent.familyCount()) : "Physical tail traversal must cover each live classifier family exactly once per panel";
					changes.panel(panels.get(panel),capacity);
					physical=live=0;panel++;
				}
			}
		}finally{require(!input.close(),"Negative score-tail read failed: "+file);}
		require(columns && panel==panels.size() && physical==0,"Incomplete negative score-tail evidence");
		return provenance.append("#source_capacity\t").append(capacity).nl().toString();
	}

	/** Parse every retained signed-bit token, verifying order even beyond requested ranks. */
	private static void select(LineParser1 lp,int term,int retained,int[] positions,Parameters[] params,
			float[][] gates,int live,boolean identity,Changes changes){
		assert(retained>0 && positions.length==params.length && gates.length==params.length) :
			"Each explicit percentile cell needs one supported rank and its own live-family gate array";
		lp.setBounds(term);final byte[] line=lp.line();final int end=lp.b();int start=lp.a(),index=0;float previous=0,maximum=0;
		for(int i=start;i<=end;i++){
			if(i<end && line[i]!=','){continue;}
			final float value=Float.intBitsToFloat(signedInt(line,start,i));
			require(index<retained && Float.isFinite(value) && (!identity || value>=0 && value<=100) &&
				(index==0 || Float.compare(previous,value)>=0),"Tail values must be finite, descending and in their metric domain");
			if(index==0){
				maximum=value;final float[] maxima=identity ? changes.identityMax : changes.scoreMax;
				maxima[live]=changes.measured[live] ? Math.max(maxima[live],value) : value;
			}
			for(int c=0;c<positions.length;c++){
				if(index==positions[c]){
					final float gate=identity ? params[c].identity(value) : params[c].score(value);
					final float old=identity ? params[c].identity(maximum) : params[c].score(maximum);
					if(value<maximum){changes.counts[c][identity ? 0 : 1]++;}
					if(gate<old){changes.counts[c][identity ? 2 : 3]++;}
					gates[c][live]=Math.max(gates[c][live],gate);
				}
			}
			previous=value;index++;start=i+1;
		}
		require(index==retained,"Tail token count differs from retained support");
	}

	/** Validate the versioned statistic and shared effective policy, not equality of differently projected maps. */
	private static void validateMetadata(HashMap<String,String> meta,HashMap<String,String> prep,
			HashMap<String,String> options,FamilyTailCascade.LoadedClassifier parent,int fittingMinHits){
		final String[] expected={"unique_measured_family_panel_query","assignment_f32","percent","normalized_ratio",
			"descending_signed_decimal_float_bits","ascending_ceil_decimal_p_times_measured"};
		for(int i=0;i<META_KEYS.length;i++){require(expected[i].equals(meta.get(META_KEYS[i])),"Unsupported tail statistic: "+META_KEYS[i]);}
		require(meta.size()==11 && meta.containsKey("#capacity") && parent.alignmentScoring().binding().equals(meta.get("#scoringbinding")) &&
			parent.alignmentModeName().equals(meta.get("#alignmentmode")) &&
			Integer.toString(parent.alignmentMinimumSpan()).equals(meta.get("#alignmentminspan")) &&
			Integer.toString(parent.alignmentMinimumPaired()).equals(meta.get("#alignmentminpaired")),"Tail scorer or metric differs from its classifier");
		require("strict_shortlist_union".equals(prep.get("negativeselection")) && prep.containsKey("fitminhits") &&
			prep.containsKey("negativescoretail") && Parse.parseKMG(prep.get("fitminhits"))==fittingMinHits &&
			Long.parseLong(meta.get("#capacity"))==Parse.parseKMG(prep.get("negativescoretail")),
			"Tail fitting floor must match the explicit export request and strict UNION retention capacity");
		for(Map.Entry<String,String> entry:options.entrySet()){
			final String key=entry.getKey();
			require(prep.containsKey(key) || PUBLISHED_KEYS.contains(key),"Missing effective preparation policy: "+key);
			if(prep.containsKey(key)){
				require(entry.getValue().equals(prep.get(key)),"Tail and classifier shared policy differ: "+key);
			}
		}
	}

	private static void writeThresholds(Path file,Path recipe,Stamp tails,String provenance,FamilyTailCascade.LoadedClassifier parent,
			HashMap<String,String> options,TreeMap<String,Stamp> bindings,Parameters params,float[] identity,float[] score,boolean pooled,
			BufferedGates buffered,Stamp members){
		assert(identity.length==parent.familyCount() && score.length==identity.length) :
			"A reloadable threshold sidecar must cover both metrics for the complete live roster";
		final ByteStreamWriter out=new ByteStreamWriter(file.toString(),false,false,false);out.start();
		final ByteBuilder line=new ByteBuilder();
		try{
			out.print(line.append(buffered!=null ? BUFFERED_THRESHOLD_MAGIC : pooled ? MAXIMUM_THRESHOLD_MAGIC : THRESHOLD_MAGIC).nl().append("#parameters\t").append(params.text()).nl()
				.append("#parent\t").append(recipe.toString()).nl().append(pooled ? "#source_maxima\t" : "#source_tails\t").append(tails.path.toString()).tab()
				.append(tails.size).tab().append(tails.modified).nl().append(provenance));
			if(buffered!=null){
				out.print(line.clear().append("#member_buffer\t").append(Double.toString(buffered.beta))
					.append("\t0.999\traw_double_buffer_then_lower_f32_max_encoded_floor\n"));
				line.clear();appendSourceStamp(line,"#source_members",members);out.print(line);
			}
			for(String key:new TreeSet<String>(options.keySet())){out.print(line.clear().append("#option\t").append(key).tab().append(options.get(key)).nl());}
			for(Stamp stamp:bindings.values()){
				out.print(line.clear().append("#input\t").append(stamp.path.toString()).tab().append(stamp.size).tab().append(stamp.modified).nl());
			}
			out.print(line.clear().append(buffered==null ? THRESHOLD_COLUMNS : BUFFERED_THRESHOLD_COLUMNS).nl());
			for(int i=0;i<identity.length;i++){
				line.clear().append(parent.familyRankAt(i)).tab().append(parent.familyIdAt(i)).tab()
					.append(Float.floatToRawIntBits(identity[i])).tab().append(Float.floatToRawIntBits(score[i]));
				if(buffered!=null){line.tab().append(Float.floatToRawIntBits(buffered.identityStart[i])).tab().append(Float.floatToRawIntBits(buffered.scoreStart[i]));}
				out.print(line.nl());
			}
		}finally{require(!out.poisonAndWait(),"Threshold output failed: "+file);}
	}

	/** The enabled recruitment parameter has no sentinel or extrapolation mode. */
	private static double beta(double value){
		require(Double.isFinite(value) && value>=0 && value<=1,"Member beta must be finite and in [0,1]");
		return value;
	}

	/** Preserve the empirical lower codec after buffering, then enforce the encoded global floor.
	 * Missing evidence is handled by the caller, never passed as a fabricated measured zero.
	 */
	public static float bufferedStart(double member,double beta,float floor){
		beta(beta);
		require(Double.isFinite(member) && Float.isFinite(floor) && floor>=0,"Buffered starts require finite member evidence and a nonnegative global floor");
		final float result=beta==1 ? floor : Math.max(floor,FamilyGateCodec.lower(member*(1-beta)));
		assert(result>=floor) : "Recruitment cannot relax the explicit global floor";
		return result;
	}

	/** Applies resident member statistics once per cell and records every competing term.
	 * Binding masks use encoded values: floor=1, member=2, measured floored N=4.
	 * A measured N equal to G does not identify whether padding or a raw negative set it.
	 */
	private static final class BufferedGates{
		BufferedGates(FamilyTailCascade.LoadedClassifier parent,FamilyMemberRetention.Binding members,
				Parameters params,double beta_,float[] identity,float[] score,boolean[] negativeMeasured,Path out){
			beta=beta(beta_);
			identityStart=new float[identity.length];scoreStart=new float[identity.length];
			assert(score.length==identity.length && identity.length==parent.familyCount()) :
				"Buffered gates and negative evidence share the validated live-family ordinal";
			final ByteStreamWriter writer=FamilyMemberRetention.bgzfWriter(out.resolve("member_buffer_terms.tsv.gz"));
			writer.start();
			final ByteBuilder line=new ByteBuilder();
			final long[][][] masks=new long[2][2][8];
			final long[] denominators=new long[2];
			try{
				writer.print(line.append("#family_member_buffer_terms\t1\n#binding_mask\tfloor=1;member=2;measured_floored_N=4;ties_combined\n")
					.append("#negative_floor_ties\tN_includes_floor_and_padding;raw_binding_not_inferred\n")
					.append("roster_rank\tfamily_id\tmetric\tmember_state\tmember_raw\tbuffered_raw\tmember_bits\tfloor_bits\tstart_bits\tnegative_measured\tnegative_bits\tfinal_bits\tbinding_mask\n"));
				for(int i=0;i<identity.length;i++){
					final int rank=parent.familyRankAt(i);
					final boolean available=members.measured[rank]>0;
					final int state=available ? 0 : 1;denominators[state]++;
					for(int metric=0;metric<2;metric++){
						final double member=(metric==0 ? members.identity : members.score)[rank];
						final float floor=metric==0 ? params.identityFloor : params.scoreFloor;
						final float[] gates=metric==0 ? identity : score,starts=metric==0 ? identityStart : scoreStart;
						final float negative=gates[i];
						final float start=available ? bufferedStart(member,beta,floor) : floor;
						// Unavailable storage is inactive; it never enters arithmetic or the binding mask.
						final double raw=available ? member*(1-beta) : 0;
						final float encoded=available ? FamilyGateCodec.lower(raw) : 0;
						final float result=Math.max(start,negative);
						final int mask=(result==floor ? 1 : 0) | (available && result==encoded ? 2 : 0) |
							(negativeMeasured[i] && result==negative ? 4 : 0);
						assert(start>=floor && result>=start && mask!=0) :
							"Final=max(global,buffered member,N) must retain a binding term and never lower its starting gate";
						assert(beta!=1 || result==negative && start==floor) :
							"Beta1 must reproduce the plain negative export gate and its global identity precheck exactly";
						starts[i]=start;gates[i]=result;masks[state][metric][mask]++;
						line.clear().append(rank).tab().append(parent.familyIdAt(i)).tab().append(metric==0 ? "identity" : "score")
							.tab().append(available ? "MEASURED" : "UNAVAILABLE").tab();
						if(available){line.append(Double.toString(member)).tab().append(Double.toString(raw)).tab().append(Float.floatToRawIntBits(encoded));}
						else{line.append("NA\tNA\tNA");}
						writer.print(line.tab().append(Float.floatToRawIntBits(floor)).tab().append(Float.floatToRawIntBits(start)).tab()
							.append(negativeMeasured[i] ? "true" : "false").tab().append(Float.floatToRawIntBits(negative)).tab()
							.append(Float.floatToRawIntBits(result)).tab().append(mask).nl());
					}
				}
			}finally{require(!writer.poisonAndWait(),"Member-buffer term output failed");}
			assert(denominators[0]+denominators[1]==identity.length) : "Enabled and unavailable summaries must conserve the complete live roster";
			line.clear().append("alignment_state\tmetric\tbinding_mask\tfamilies\tdenominator\tpercent\n");
			for(int state=0;state<2;state++){
				for(int metric=0;metric<2;metric++){
					long total=0;
					for(int mask=1;mask<8;mask++){
						final long count=masks[state][metric][mask];total+=count;
						line.append(state==0 ? "ENABLED" : "UNAVAILABLE").tab().append(metric==0 ? "identity" : "score")
							.tab().append(mask).tab().append(count).tab().append(denominators[state]).tab();
						if(denominators[state]==0){line.append("NA");}
						else{line.append(100.0*count/denominators[state],6);}line.nl();
					}
					assert(total==denominators[state]) : "Every family contributes exactly one binding mask per metric and availability state";
				}
			}
			write(out.resolve("member_buffer_counts.tsv"),line);
		}
		final double beta;
		final float[] identityStart,scoreStart;
	}

	/** Bind all declared direct resources and the complete profile-list dependency graph. */
	private static TreeMap<String,Stamp> dependencies(HashMap<String,String> options)throws IOException{
		final TreeMap<String,Stamp> result=new TreeMap<String,Stamp>();
		for(String key:options.keySet()){
			if(!key.endsWith("sha80")){continue;}
			final String role=key.substring(0,key.length()-5);
			if(!role.equals(KEY) && options.containsKey(role)){add(result,absolute(options.get(role)));}
		}
		if(options.containsKey("ddlprofiles")){
			final Path list=absolute(options.get("ddlprofiles"));
			final ByteFile input=ByteFile.makeByteFile1(list.toString(),false);final LineParser1 lp=new LineParser1('\t');int rows=0;
			try{
				for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
					lp.set(line);require(lp.terms()==3,"Bound profile list requires path and two identity labels");
					final Path profile=list.getParent().resolve(lp.parseString(0)).normalize();
					add(result,profile);add(result,profile.getParent().resolve("summary.tsv"));rows++;
				}
			}finally{require(!input.close(),"Could not read threshold profile dependencies");}
			require(rows>0,"Bound profile list cannot be empty");
		}
		return result;
	}

	/** Diagnostics retain only per-family maxima, not K scores. Counts distinguish
	 * numeric quantile movement, padding/global-floor masking and cross-panel masking.
	 */
	private static final class Changes{
		Changes(int cells,int families){
			assert(cells>0 && families>0) : "Cutoff diagnostics share the loaded nonempty classifier and explicit cell roster";
			counts=new long[cells][5];identityMax=new float[families];scoreMax=new float[families];measured=new boolean[families];
			measurements=new long[families];
		}
		/** Includes zero-observation live families; empty reference models are excluded. */
		void panel(String name,int capacity){
			panel(name,Integer.toString(capacity));
		}
		/** Raw pooled maxima have no retained-tail capacity; their actual counts still have a distribution. */
		void panel(String name,String capacity){
			Arrays.sort(measurements);long zero=0,above1279=0,above12799=0,above127999=0;
			for(long value:measurements){
				if(value==0){zero++;}if(value>1279){above1279++;}if(value>12799){above12799++;}if(value>127999){above127999++;}
			}
			final int n=measurements.length;
			distribution.append(name).tab().append(capacity).tab().append(n).tab().append(zero).tab().append(measurements[0]).tab()
				.append(measurements[(int)FamilyNegativeScoreTail.ascendingRank(.5,n)-1]).tab()
				.append(measurements[(int)FamilyNegativeScoreTail.ascendingRank(.9,n)-1]).tab()
				.append(measurements[(int)FamilyNegativeScoreTail.ascendingRank(.99,n)-1]).tab().append(measurements[n-1]).tab()
				.append(above1279).tab();percent(distribution,above1279,n);
			distribution.tab().append(above12799).tab();percent(distribution,above12799,n);
			distribution.tab().append(above127999).tab();percent(distribution,above127999,n);distribution.nl();
		}
		void write(Path path,int cell,Parameters params,float[] identity,float[] score){
			long families=0,identityChanged=0,scoreChanged=0;
			for(int i=0;i<measured.length;i++){
				if(!measured[i]){continue;}families++;
				if(identity[i]<params.identity(identityMax[i])){identityChanged++;}
				if(score[i]<params.score(scoreMax[i])){scoreChanged++;}
			}
			final ByteBuilder out=new ByteBuilder("scope\tmetric\tdenominator\tquantile_changed\tquantile_changed_pct\teffective_gate_changed\teffective_gate_changed_pct\trequested_rank_clipped\trequested_rank_clipped_pct\n");
			row(out,"measured_family_panel","identity",familyPanels,counts[cell][0],counts[cell][2],counts[cell][4]);
			row(out,"measured_family_panel","score",familyPanels,counts[cell][1],counts[cell][3],counts[cell][4]);
			row(out,"measured_family","identity",families,-1,identityChanged,-1);
			row(out,"measured_family","score",families,-1,scoreChanged,-1);
			FamilyNegativePercentile.write(path,out);
		}
		private static void row(ByteBuilder out,String scope,String metric,long total,long quantile,long effective,long clipped){
			assert(total>=0 && effective>=0 && effective<=total && (quantile==-1 || quantile>=effective && quantile<=total) &&
				clipped>=-1 && clipped<=total) :
				"Monotone padding and max-over-panels cannot create more changed gates than observed cutoffs";
			out.append(scope).tab().append(metric).tab().append(total).tab();
			if(quantile<0){out.append("NA\tNA");}
			else{out.append(quantile).tab();percent(out,quantile,total);}
			out.tab().append(effective).tab();percent(out,effective,total);out.tab();
			if(clipped<0){out.append("NA\tNA");}else{out.append(clipped).tab();percent(out,clipped,total);}out.nl();
		}
		private static void percent(ByteBuilder out,long count,long total){
			if(total==0){out.append("NA");}else{out.append(100.0*count/total,6);}
		}
		final long[][] counts;final float[] identityMax,scoreMax;final boolean[] measured;
		final long[] measurements;
		final ByteBuilder distribution=new ByteBuilder("panel\tcapacity\tlive_families\tzero_measured\tmin_M\tp50_M\tp90_M\tp99_M\tmax_M\tM_gt_1279\tM_gt_1279_pct\tM_gt_12799\tM_gt_12799_pct\tM_gt_127999\tM_gt_127999_pct\n");
		long familyPanels;
	}
	private static void add(TreeMap<String,Stamp> bindings,Path path)throws IOException{
		final Stamp current=Stamp.read(path);final Stamp old=bindings.put(current.path.toString(),current);
		require(old==null || old.same(current),"One resource changed while discovering threshold dependencies");
	}
	private static void verify(TreeMap<String,Stamp> bindings)throws IOException{
		require(!bindings.isEmpty(),"Thresholds require a nonempty immutable resource graph");
		for(Stamp expected:bindings.values()){
			final Stamp actual=Stamp.read(expected.path);// Missing/nonregular files and I/O failures remain hard.
			if(!expected.same(actual)){
				FamilyEval.identityCheck("saved_dependency."+expected.path,
					"bytes="+expected.size+",mtime_ns="+expected.modified,
					"bytes="+actual.size+",mtime_ns="+actual.modified);
			}
		}
	}
	private static final class Stamp{
		Stamp(Path path_,long size_,long modified_){path=path_;size=size_;modified=modified_;}
		static Stamp read(Path file)throws IOException{
			final Path path=file.toAbsolutePath().normalize();
			final BasicFileAttributes a=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
			require(a.isRegularFile(),"Threshold dependencies must be regular nonsymlink files: "+path);
			return new Stamp(path,a.size(),a.lastModifiedTime().to(TimeUnit.NANOSECONDS));
		}
		boolean same(Stamp other){return path.equals(other.path) && size==other.size && modified==other.modified;}
		final Path path;final long size,modified;
	}
	static void requireCompleted(Path table,Path[] expected){
		final HashSet<Path> found=new HashSet<Path>();final ByteFile input=ByteFile.makeByteFile1(table.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(input,"path\tsha80");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				if(line.length>0 && line[0]=='#'){continue;}
				lp.set(line);require(lp.terms()==2 && (lp.termEquals("unmeasured",1) || lp.parseString(1).matches("[0-9a-f]{20}")),
					"Completed preparation entries need a path and inherited identity label");
				final Path path=absolute(lp.parseString(0));
				require(found.add(path),"Duplicate completed preparation input path");
			}
		}finally{require(!input.close(),"Could not read preparation completion table");}
		for(Path path:expected){require(found.contains(path),"Preparation has not published required sibling: "+path);}
	}
	/** Parse canonical signed decimal int bits without allocating an object per score. */
	private static int signedInt(byte[] bytes,int start,int end){
		require(start<end,"Missing float-bit token");final boolean negative=bytes[start]=='-';int i=negative ? start+1 : start;
		require(i<end && end-i<=10 && (end-i==1 || bytes[i]!='0'),"Noncanonical float-bit token");long value=0;
		for(;i<end;i++){
			require(bytes[i]>='0' && bytes[i]<='9',"Float bits must be signed decimal integers");value=value*10+bytes[i]-'0';
		}
		require(value<=(negative ? 2147483648L : Integer.MAX_VALUE) && (!negative || value>0),"Float bits exceed canonical signed32 range");
		return (int)(negative ? -value : value);
	}
	private static float bits(LineParser1 lp,int term){
		lp.setBounds(term);final float value=Float.intBitsToFloat(signedInt(lp.line(),lp.a(),lp.b()));
		require(Float.isFinite(value),"Threshold float bits must be finite");return value;
	}
	private static long count(LineParser1 lp,int term){
		lp.setBounds(term);require(lp.a()<lp.b(),"Missing nonnegative count");long value=0;
		for(int i=lp.a();i<lp.b();i++){
			final int digit=lp.line()[i]-'0';require(digit>=0 && digit<=9 && value<=(Long.MAX_VALUE-digit)/10,"Invalid or overflowing nonnegative count");
			value=value*10+digit;
		}
		return value;
	}
	private static double decimal(LineParser1 lp,int term){return Double.parseDouble(lp.parseString(term));}
	private static Path absolute(String value){
		require(value!=null && !value.isEmpty(),"Missing absolute resource path");
		final Path path=Paths.get(value);require(path.isAbsolute() && path.normalize().equals(path),"Expected normalized absolute resource path: "+value);return path;
	}
	private static void header(ByteFile input,String expected){
		require(Arrays.equals(input.nextLine(),expected.getBytes(StandardCharsets.US_ASCII)),"Unexpected header; expected "+expected);
	}
	private static void write(Path path,ByteBuilder text){
		final ByteStreamWriter out=new ByteStreamWriter(path.toString(),false,false,false);out.start();
		try{out.print(text);}finally{require(!out.poisonAndWait(),"Output failed: "+path);}
	}
	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}

	static final String KEY="negativethresholds";
	static final String BLEND_A="negativeblenda",BLEND_B="negativeblendb";
	private static final String THRESHOLD_MAGIC="#family_negative_percentile_thresholds\t1";
	private static final String MAXIMUM_THRESHOLD_MAGIC="#family_negative_percentile_thresholds\t2";
	private static final String BUFFERED_THRESHOLD_MAGIC="#family_negative_percentile_thresholds\t3";
	private static final String TAIL_MAGIC="#family_negative_score_tails\t1";
	private static final String THRESHOLD_COLUMNS="roster_rank\tfamily_id\tidentity_bits\tscore_bits";
	private static final String BUFFERED_THRESHOLD_COLUMNS=THRESHOLD_COLUMNS+"\tidentity_start_bits\tscore_start_bits";
	private static final String TAIL_COLUMNS="panel\troster_rank\tfamily_id\tstate\tfamily_measured\tquery_measured\toverlap\tunique_measured\tretained\tidentity_tail\tscore_tail";
	private static final String[] MAXIMUM_PANEL_FIELDS={"scanned","admitted","selected","eligible","input_too_short","no_alignment","span_too_short"};
	private static final String[] META_KEYS={"#population","#precision","#identity_units","#score_units","#tail_encoding","#quantile_rule"};
	private static final HashSet<String> PUBLISHED_KEYS=new HashSet<String>(Arrays.asList(
		"familyreferences","familyreferencessha80","ddlprofiles","ddlprofilessha80",
		"matrix","matrixbinding","scoringbinding","minmemberaa","maxmemberaa"));
	private static final String[] PARAMETER_KEYS={"identityfloor","scorefloor","identitymultiplier","identityadditive","scoremultiplier","scoreadditive"};
	private static final HashSet<String> CONTROL_KEYS=new HashSet<String>(Arrays.asList(PARAMETER_KEYS));
	static{CONTROL_KEYS.add("percentiles");CONTROL_KEYS.add("fractions");CONTROL_KEYS.add("mode");CONTROL_KEYS.add("fitminhits");
		CONTROL_KEYS.add("evidence");CONTROL_KEYS.add("preparation");CONTROL_KEYS.add("memberstats");CONTROL_KEYS.add("betas");}
}
