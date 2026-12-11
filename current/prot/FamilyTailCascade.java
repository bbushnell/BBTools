package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.atomic.AtomicReference;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import ddl.DDLDimerDiagonal;
import ddl.DDLPentamerBlacklist;
import ddl.ProteinBlacklistPolicy;
import ddl.ProteinKmerGeometry;
import ddl.ProteinPositionMode;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import parse.PreParser;
import shared.KillSwitch;
import shared.Shared;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.ListNum;
import template.Accumulator;
import template.ThreadWaiter;

/** Standalone calibrated DDL/cosine/identity/BLOSUM family cascade.
 * @author Yelan, Sayu
 */
public final class FamilyTailCascade{

	private FamilyTailCascade(){}

	/** Runtime floors only raise frozen gates. Directed rounding preserves strict float acceptance. */
	private static float acceptFloor(HashMap<String,String> options,String name,double fallback,double min,double max){
		final double value=options.containsKey(name) ? Double.parseDouble(required(options,name)) : fallback;
		if(!Double.isFinite(value) || value<min || value>max){
			throw new IllegalArgumentException(name+" must be finite in ["+min+","+max+"]");
		}
		return FamilyGateCodec.roundUpper(value);
	}

	public static double parseDdlFloor(String value){
		if(value==null || value.isEmpty()){throw new NumberFormatException("Empty DDL floor");}
		final int length=value.length();
		if(value.endsWith(".5")){
			final int prefix=length-2;
			if(prefix<1){throw new NumberFormatException("Malformed half DDL floor: "+value);}
			return parseUnsignedDecimal(value,0,prefix)+0.5;
		}
		return parseUnsignedDecimal(value,0,length);
	}

	public static String formatDdlFloor(double value){
		if(!Double.isFinite(value) || value<0){throw new IllegalArgumentException("Invalid DDL floor: "+value);}
		final double doubled=value*2;
		final int floor2=(int)doubled;
		if(floor2!=doubled){throw new IllegalArgumentException("DDL floor is not an exact half: "+value);}
		return (floor2&1)==0 ? Integer.toString(floor2/2) : (floor2/2)+".5";
	}

	private static int parseUnsignedDecimal(String value,int start,int end){
		int parsed=0;
		for(int i=start;i<end;i++){
			final char c=value.charAt(i);
			if(c<'0' || c>'9'){throw new NumberFormatException("Malformed unsigned integer: "+value);}
			parsed=Math.addExact(Math.multiplyExact(parsed,10),c-'0');
		}
		return parsed;
	}

	private static FamilyAlignmentMetric.Mode parseAlignmentMode(String label){
		for(FamilyAlignmentMetric.Mode mode:FamilyAlignmentMetric.Mode.values()){
			if(mode.label.equals(label)){return mode;}
		}
		throw new IllegalArgumentException("Unknown family alignment mode: "+label);
	}

	public static void main(String[] args){
		try{
			final PreParser pp=new PreParser(args,FamilyTailCascade.class,false);
			try{run(pp.args);}finally{Shared.closeStream(pp.outstream);}
		}catch(Throwable failure){failure.printStackTrace(); System.exit(1);}
	}

	public static void run(String[] args) throws Exception{
		final HashMap<String,String> options=new HashMap<String,String>();
		for(String arg : args){
			final String[] pair=Parse.splitOnFirst(arg,'=');
			if(pair.length!=2){throw new IllegalArgumentException("Require flag=value arguments");}
			final String key=pair[0].toLowerCase(Locale.ROOT);
			if(!OPTIONS.contains(key) || options.put(key,pair[1])!=null){
				throw new IllegalArgumentException("Unknown or duplicate option: "+key);
			}
		}
		MemberLengthRange.from(options);// Validate member provenance; it is not a query-length gate.
		FamilyBlacklistBinding.applyDefaults(options);
		final int top=integer(options,"top"), k=integer(options,"k"), width=integer(options,"width");
		final ProteinKmerGeometry geometry=geometry(options,k);
		final double ddlReject=options.containsKey("ddlreject") ? parseDdlFloor(options.get("ddlreject")) : 8;
		final int ddlAccept=options.containsKey("ddlaccept") ? integer(options,"ddlaccept") : 26;
		final int workers=threads(options);
		final long seed=number(options,"seed"), maxReads=number(options,"maxreads");
		final CosineMode cosineMode=cosineMode(options);
		final RankingFeatures features=rankingFeatures(options,cosineMode);
		final ScalarBounds scalarBounds=scalarBounds(options,features);
		final String mode=options.containsKey("mode") ? options.get("mode") : "search";
		if(!mode.equals("search") && !mode.equals("union") && !mode.equals("grid")){
			throw new IllegalArgumentException("mode must be search, union or grid");
		}
		final boolean union=mode.equals("union");
		final boolean grid=mode.equals("grid");
		final FamilyThresholdGrid.GridDefinition gridDefinition=grid ?
			FamilyThresholdGrid.gridDefinition(options.get("gridaxes")) : null;
		final boolean stageCpu=optionalBoolean(options,"stagecpu",false);
		if(stageCpu && (!mode.equals("search") || options.containsKey("rankout"))){
			throw new IllegalArgumentException("stagecpu requires ordinary search without rank diagnostics");
		}
		final boolean candidateOnly=optionalBoolean(options,"candidateonly",false);
		if(candidateOnly && (!union || options.containsKey("supplementalout") || options.containsKey("auditout"))){
			throw new IllegalArgumentException("candidateonly requires union mode and no supplementalout/auditout");
		}
		final float identityAcceptFloor=acceptFloor(options,"identityacceptfloor",30,30,100);
		final float blosumAcceptFloor=acceptFloor(options,"blosumacceptfloor",0,0,Float.MAX_VALUE);
		final boolean floorAudit=optionalBoolean(options,"flooraudit",false);
		if(union && (identityAcceptFloor!=30 || blosumAcceptFloor!=0 || floorAudit) ||
				floorAudit && !options.containsKey("auditout")){
			throw new IllegalArgumentException("Accept floors require search mode; flooraudit requires auditout");
		}
		final boolean scalarGates=optionalBoolean(options,"scalargates",!union && options.containsKey("familyreferences"));
		final double scalarZ=options.containsKey("scalarz") ?
			Double.parseDouble(required(options,"scalarz")) : scalarGates ? 3.8906 : 0;
		if(!Double.isFinite(scalarZ) || (scalarZ!=0 && scalarZ!=3.2905 && scalarZ!=3.8906) ||
				(scalarGates && (scalarZ==0 || !options.containsKey("familyreferences") || union))){
			throw new IllegalArgumentException("Scalar autofail requires familyreferences, search mode, "+
				"and scalarz=3.2905 or3.8906");
		}
		if(union && (cosineMode!=CosineMode.RANKING || features!=RankingFeatures.COMBINED25 ||
				!options.containsKey("familyreferences") || options.containsKey("rankout") ||
				maxReads>(candidateOnly ? 1000000 : 100000))){
			throw new IllegalArgumentException("Union requires familyreferences, combined25 ranking, no rankout; "+
				"maxreads<=100000 (candidateonly<=1000000)");
		}
		if(!union && options.containsKey("supplementalout")){
			throw new IllegalArgumentException("supplementalout requires mode=union");
		}
		if(top<1 || workers<1 || geometry.k()<4 || geometry.k()>6 || (width!=512 && width!=1024) ||
				seed!=0 || maxReads<1 || ddlReject<0 || ddlAccept<=ddlReject){
			throw new IllegalArgumentException("Require top>=1, k=4..6, width=512/1024, seed=0, maxreads>=1, "+
				"and 0<=ddlreject<ddlaccept");
		}
		boolean collection=false;
		for(String key : COLLECTION_OPTIONS){collection|=options.containsKey(key);}
		final boolean familyReferences=options.containsKey("familyreferences");
		final ProteinPositionMode positionMode=positionMode(options,familyReferences && !union);
		final boolean positional=positionMode.positional();
		final int partitions=options.containsKey("partitions") ? integer(options,"partitions") : 4;
		final int overlap=options.containsKey("overlap") ? integer(options,"overlap") : 8;
		final boolean replacement=positional || options.containsKey("ddlprofiles");
		if(!geometry.isExact() && !replacement){
			throw new IllegalArgumentException("Irregular amino-acid geometry requires replacement profiles");
		}
		final boolean indexEarlyReject=indexEarlyReject(options);
		final boolean indexDirect=optionalBoolean(options,"indexdirect",false);
		final boolean indexPruned=indexPruned(indexEarlyReject,indexDirect,options);
		if(grid && indexDirect){throw new IllegalArgumentException("Grid does not support direct-completion indexing");}
		if(indexPruned && (!replacement || options.containsKey("rankout") ||
				!(mode.equals("search") || grid && indexEarlyReject))){
			throw new IllegalArgumentException("Experimental index pruning requires ordinary replacement-profile search "+
				"or explicit early-rejection grid mode without rank diagnostics");
		}
		if(replacement && (!familyReferences || union) ||
				!positional && containsAny(options,new String[]{"partitions","overlap"}) ||
				options.containsKey("ddlprofiles")!=options.containsKey("ddlprofilessha80")){
			throw new IllegalArgumentException("DDL replacement requires packaged search and path+sha80; "+
				"partitions/overlap require positional=t");
		}
		if(positional){DDLFamilyProfiles.validatePositionalLayout(partitions,overlap,geometry);}
		if(options.containsKey("blacklist")!=options.containsKey("blacklistsha80") ||
				(options.containsKey("blacklist") && !replacement)){
			throw new IllegalArgumentException("Experimental pentamer blacklist requires path+sha80 "+
				"and matching profile replacement");
		}
		final Path ddlProfiles=replacement ? input(options,"ddlprofiles") : null;
		if(grid && (!familyReferences || union || top!=50 || cosineMode!=CosineMode.RANKING ||
				features!=RankingFeatures.COMBINED25 || !scalarGates || ddlReject!=gridDefinition.R[0] || ddlAccept!=1025 ||
				containsAny(options,new String[]{"rankout","auditout","supplementalout","flooraudit","candidateonly",
					"identityacceptfloor","blosumacceptfloor"}))){
			throw new IllegalArgumentException("Grid requires packaged combined25/scalar search, top50, ddlreject"+
				gridDefinition.R[0]+"/ddlaccept1025 and no per-query ordinary outputs");
		}
		if(!grid && containsAny(options,new String[]{"gridaxes","gridcohort","gridwitnessout",
				"gridoffset","gridwitnessselected"})){
			throw new IllegalArgumentException("grid options require mode=grid");
		}
		if(options.containsKey("consensuslookup") || options.containsKey("consensusdiagtolerance") ||
				options.containsKey("sumadmission")){
			throw new IllegalArgumentException(
				"Runtime consensus lookup is supported only by callable split-payload family packages");
		}
		if(collection && familyReferences){
			throw new IllegalArgumentException("Family reference files and legacy collections are mutually exclusive");
		}
		final long loadStart=System.nanoTime();
		final Path models=familyReferences ? null : input(options,"models"), in=input(options,"in");
		final Path out=Paths.get(required(options,"out")).toAbsolutePath().normalize();
		if(Files.exists(out)){throw new IllegalArgumentException("Output exists: "+out);}
		final Path rankOut=options.containsKey("rankout") ? path(required(options,"rankout")) : null;
		final Path auditOut=options.containsKey("auditout") ? path(required(options,"auditout")) : null;
		final Path supplementalOut=union && !candidateOnly ? path(required(options,"supplementalout")) : null;
		if(supplementalOut!=null && (Files.exists(supplementalOut) || Files.isSymbolicLink(supplementalOut) ||
				supplementalOut.toFile().getCanonicalFile().equals(out.toFile().getCanonicalFile()) ||
				(auditOut!=null && supplementalOut.toFile().getCanonicalFile().equals(auditOut.toFile().getCanonicalFile())))){
			throw new IllegalArgumentException("Supplemental output exists or aliases another output: "+supplementalOut);
		}
		if(auditOut!=null && (Files.exists(auditOut) || Files.isSymbolicLink(auditOut) ||
				auditOut.toFile().getCanonicalFile().equals(out.toFile().getCanonicalFile()) ||
				(rankOut!=null && auditOut.toFile().getCanonicalFile().equals(rankOut.toFile().getCanonicalFile())))){
			throw new IllegalArgumentException("Audit output exists or aliases another output: "+auditOut);
		}
		if(rankOut!=null && (rankOut.toFile().getCanonicalFile().equals(out.toFile().getCanonicalFile()) ||
				Files.exists(rankOut) || Files.isSymbolicLink(rankOut))){
			throw new IllegalArgumentException("Rank output exists or aliases primary output: "+rankOut);
		}
		if((options.containsKey("truth") || options.containsKey("truthsha80")) && rankOut==null && !grid){
			throw new IllegalArgumentException("Truth input requires rankout");
		}
		if(options.containsKey("truthsha80") && !options.containsKey("truth")){
			throw new IllegalArgumentException("truthsha80 requires truth");
		}
		final Path truthPath=optionalInput(options,"truth");
		Shared.AMINO_IN=true; Shared.setThreads(workers); ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=false;
		final DDLPentamerBlacklist blacklist=FamilyBlacklistBinding.officialGeometry(options) ?
			FamilyBlacklistBinding.load(options,FamilyCalibration.VerificationMode.SHA80) : options.containsKey("blacklist") ?
			DDLPentamerBlacklist.load(input(options,"blacklist"),required(options,"blacklistsha80")) : null;
		final DDLFamilySearch.Index index;
		final FamilyReference[] families;
		final boolean compactFamilyReferences;
		long familyReferenceLoadNanos=0, familyReferenceIndexNanos=0;
		FamilyReferenceLoader.Timing referenceTiming=null;
		FamilyAlignmentMetric alignmentMetric=FamilyAlignmentMetric.LEGACY;
		if(familyReferences){
			if(options.containsKey("alignmentmode") || options.containsKey("alignmentminspan") ||
					options.containsKey("alignmentminpaired")){
				throw new IllegalArgumentException("alignmentmode/alignmentminspan are supported only by callable "+
					"classifier packages");
			}
			if(containsAny(options,SINGLE_SHARD_OPTIONS) || containsAny(options,COLLECTION_OPTIONS) ||
					containsAny(options,LEGACY_MODEL_OPTIONS)){
				throw new IllegalArgumentException("Legacy reference flags cannot be combined with familyreferences");
			}
			final Integer maxFamilies=optionalInteger(options,"maxfamilies");
			final Path familyReferencePath=input(options,"familyreferences");
			final long referenceLoadStart=System.nanoTime();
			final FamilyReferenceLoader.Loaded loaded=FamilyReferenceLoader.loadMetricBound(
				familyReferencePath.toString(),workers,maxFamilies==null ? 1000000 : maxFamilies.intValue());
			final long referenceLoadStop=System.nanoTime();
			referenceTiming=loaded.timing;
			if(loaded.header.k!=k || loaded.header.width!=width || loaded.header.seed!=seed){
				throw new IllegalArgumentException("Family reference header does not match k/width/seed");
			}
			if(scalarGates && Double.compare(loaded.header.scalarZ,scalarZ)!=0){
				throw new IllegalArgumentException("Scalar gate z differs from the pinned reference package");
			}
			alignmentMetric=loaded.header.alignmentMetric;
			if(!alignmentMetric.same(FamilyAlignmentMetric.LEGACY)){
				throw new IllegalArgumentException("Direct familyreferences CLI scoring is released only for legacy "+
					"alignment packages");
			}
			compactFamilyReferences=loaded.header.spectrumWidth==FamilyReferenceCodec.MONOMER_WIDTH;
			if(compactFamilyReferences){validateCompactReferenceUse(cosineMode,features,rankOut);}
			families=loaded.live;
			final long indexStart=System.nanoTime();
			index=replacement ?
				loadReplacementIndex(families,ddlProfiles,geometry,workers,positionMode,
					partitions,overlap,blacklist,options) :
				loadIndex(families,workers);
			final long indexStop=System.nanoTime();
			familyReferenceLoadNanos=referenceLoadStop-referenceLoadStart;
			familyReferenceIndexNanos=indexStop-indexStart;
		}else if(collection){
			final CollectionFiles files=loadCollection(options);
			index=loadIndex(files.references,k,seed,width,out.getParent());
			validateProfileCensus(files.references,files.census,width);
			if(index.families()!=files.census.nonempty){
				throw new IllegalArgumentException("Global DDL roster does not match live census families");
			}
			final Models fixed=loadModels(models,input(options,"consensus"),index,files.census,
				integer(options,"maxreferenceaa"));
			final Gates gates=files.a48 ? loadGatesA48(files.lowers,files.uppers,index.names,files.census) :
				loadGates(files.lowers,files.uppers,index.names,files.census);
			final LinkedSpectra spectra=loadSpectra(files.references,index.names);
			families=legacyFamilies(fixed.values,gates.values,spectra.values,
				metadata(files.census,index.names),width);
			compactFamilyReferences=false;
		}else{
			final Path references=input(options,"references"), lower=input(options,"lower"), upper=input(options,"upper");
			final ReferenceFiles referenceFiles=loadReferenceManifest(references);
			index=loadIndex(new ReferenceFiles[] {referenceFiles},k,seed,width,out.getParent());
			final Models fixed=loadModels(models,index,integer(options,"maxreferenceaa"));
			final Gates gates=loadGates(lower,upper,index.names);
			final LinkedSpectra spectra=loadSpectra(new ReferenceFiles[] {referenceFiles},index.names);
			families=legacyFamilies(fixed.values,gates.values,spectra.values,
				metadata(referenceFiles.members,index.names),width);
			compactFamilyReferences=false;
		}
		final HashMap<String,Truth> truth=rankOut==null ? null : loadTruth(truthPath,families);
		if(union && families.length==0){throw new IllegalArgumentException("Union requires at least one live family");}
		final SearchConfig config=new SearchConfig(index,families,top,ddlReject,ddlAccept,geometry,seed,
			width,cosineMode,features,truth,scalarBounds,union,scalarGates,identityAcceptFloor,
			blosumAcceptFloor,floorAudit,candidateOnly,positionMode,partitions,overlap,blacklist,
			compactFamilyReferences,null,alignmentMetric);
		config.queryCoverage=coverageFraction(options,"querycoverage",0);
		config.queryCoverageRoutes=FamilyAssignmentOptions.QueryCoverageRoutes.parse(options.get("querycoverageroutes"));
		config.sharedAssignment=optionalBoolean(options,"sharedassignment",false);
		if(grid){
			final FamilyThresholdGrid.Summary summary=FamilyThresholdGrid.run(config,in,out,truthPath,options,workers,maxReads);
			pinConfiguredInputs(options,collection,familyReferences,models,in);
			if(ddlProfiles!=null){pin(ddlProfiles,required(options,"ddlprofilessha80"));}
			if(blacklist!=null){pin(path(required(options,"blacklist")),blacklist.sha80());}
			if(truthPath!=null){pin(truthPath,required(options,"truthsha80"));}
			pin(path(required(options,"scalarbounds")),required(options,"scalarboundssha80"));
			System.out.println("FAMILY_THRESHOLD_GRID_PASS reads="+summary.reads+" tuples="+summary.tuples+
				" actual_alignments="+summary.alignments+" first_ordinal="+summary.offset+
				" end_ordinal="+(summary.offset+summary.reads));
			return;
		}
		final ByteStreamWriter writer=writer(out);
		final ByteStreamWriter rankWriter=rankOut==null ? null : writer(rankOut);
		final ByteStreamWriter auditWriter=auditOut==null ? null : writer(auditOut);
		final FileFormat format=FileFormat.testInput(in.toString(),FileFormat.FASTA,null,false,true);
		final Streamer input=StreamerFactory.makeStreamer(format,null,true,maxReads,false,true,1);
		final long loadStop=System.nanoTime(), queryStart=loadStop;
		final CascadeAccumulator accumulator=new CascadeAccumulator(union ? families.length : 0);
		boolean writerStarted=false, rankWriterStarted=false, auditWriterStarted=false, inputStarted=false;
		try{
			writer.forcePrint(candidateOnly ? CANDIDATE_HEADER : union ? UNION_PAIR_HEADER : OUTPUT_HEADER);
			writer.start();
			writerStarted=true;
			if(rankWriter!=null){
				rankWriter.forcePrint(scalarBounds==null ? RANK_HEADER : COMBINED_RANK_HEADER);
				rankWriter.start(); rankWriterStarted=true;
			}
			if(auditWriter!=null){
				auditWriter.forcePrint(floorAudit ? FLOOR_AUDIT_HEADER : AUDIT_HEADER);
				auditWriter.start(); auditWriterStarted=true;
			}
			final ArrayList<ProcessThread> processThreads=new ArrayList<ProcessThread>(workers);
			for(int i=0; i<workers; i++){
				processThreads.add(new ProcessThread(i,input,writer,rankWriter,auditWriter,config,
					accumulator.failure,stageCpu));
			}
			try{
				final boolean success=startInputAndWait(input,processThreads,accumulator);
				inputStarted=true;
				if(!success){
					throw new IllegalStateException("FamilyTailCascade worker failed", accumulator.failure.get());
				}
			}finally{
				if(inputStarted && ReadWrite.closeStream(input)){
					throw new IllegalStateException("Query FASTA read failed");
				}
			}
		}finally{
			boolean failed=false;
			try{if(writerStarted){failed=writer.poisonAndWait();}}
			finally{
				try{if(rankWriterStarted){failed=rankWriter.poisonAndWait() || failed;}}
				finally{if(auditWriterStarted){failed=auditWriter.poisonAndWait() || failed;}}
			}
			if(failed){throw new IllegalStateException("Cascade output writer failed");}
		}
		final long queryStop=System.nanoTime();
		final long repinStart=System.nanoTime();
		pinConfiguredInputs(options,collection,familyReferences,models,in);
		if(ddlProfiles!=null){pin(ddlProfiles,required(options,"ddlprofilessha80"));}
		if(blacklist!=null){pin(path(required(options,"blacklist")),blacklist.sha80());}
		if(truthPath!=null){pin(truthPath,required(options,"truthsha80"));}
		if(scalarBounds!=null){pin(path(required(options,"scalarbounds")),required(options,"scalarboundssha80"));}
		final long repinStop=System.nanoTime();
		accumulator.counters.validate();
		if(candidateOnly){
			final Counters c=accumulator.counters;
			if(c.candidateDp!=0 || c.candidateUnion!=0 || c.candidateRows>c.rankFamilies ||
				c.candidateRows<c.queryCandidates || c.candidateRows>(long)top*c.queryCandidates){
				throw new IllegalStateException("Candidate-only selection performed DP or violated top cap");
			}
			System.out.println("FAMILY_TAIL_CANDIDATES_PASS reads="+c.reads+" candidates="+c.candidateRows+
				" candidate_queries="+c.queryCandidates+" ddl_reject="+c.queryDdlReject+" ddl_accept="+c.queryDdlAccept+
				" ranked_window_pairs="+c.rankFamilies+" dp=0");
			System.out.println("FAMILY_TAIL_CANDIDATES_RECIPE scope=deployed_top_after_full_ddl_top_plus_ties_ranking"+
				" ddlreject="+formatDdlFloor(ddlReject)+" ddlaccept="+ddlAccept+" top="+top+
				" no_alignment=true no_scalar_autofail=true");
			return;
		}
		if(union){
			if(accumulator.counters.candidateUnion!=accumulator.counters.rankFamilies){
				throw new IllegalStateException("Union did not cover every ranked window pair");
			}
			final UnionStats stats=accumulator.counters.unionStats;
			stats.write(supplementalOut,families,accumulator.counters.reads,accumulator.counters.candidateUnion);
			System.out.println("FAMILY_TAIL_UNION_PASS reads="+accumulator.counters.reads+
				" pairs="+accumulator.counters.candidateUnion+" ddl_reject="+accumulator.counters.queryDdlReject+
				" ddl_accept="+accumulator.counters.queryDdlAccept+" reaching_dp="+accumulator.counters.queryReachingDp+
				" ranked_window_pairs="+accumulator.counters.rankFamilies);
			System.out.println("FAMILY_TAIL_UNION_RECIPE scope=full_ddl_top_plus_ties_window "+
				"raw_metrics=double baseline_merge=exporter"+
				" ddlreject="+formatDdlFloor(ddlReject)+" ddlaccept="+ddlAccept+" deployment_top="+top);
			System.out.println("FAMILY_TAIL_UNION_TIMING load_seconds="+seconds(loadStop-loadStart)+
				" query_writer_seconds="+seconds(queryStop-queryStart)+" repin_seconds="+seconds(repinStop-repinStart));
			return;
		}
		System.out.println("FAMILY_TAIL_CASCADE_PASS reads="+accumulator.counters.reads+
			" residues="+accumulator.counters.residues+
			" assigned="+accumulator.counters.assigned+" rejected="+accumulator.counters.rejected);
		if(replacement){
			System.out.println("FAMILY_TAIL_CASCADE_SKETCH_RECIPE sketch="+positionMode.sketch+
				" profiles_sha80="+required(options,"ddlprofilessha80")+" family_gates_and_spectra=unchanged");
		}
		if(positional){
			System.out.println("FAMILY_TAIL_CASCADE_POSITIONAL_LAYOUT partitions="+partitions+" overlap="+overlap+
				" tag_bits="+DDLFamilyProfiles.positionalTagBits(partitions)+(!positionMode.fixedCoordinates() ?
				" position_basis=residue-length" : " segment_words="+DDLFamilyProfiles.positionalSegmentWords(partitions)));
		}
		System.out.println("FAMILY_TAIL_CASCADE_QUERY_COUNTS ddl_reject="+accumulator.counters.queryDdlReject+
			" ddl_accept="+accumulator.counters.queryDdlAccept+" cosine_accept="+accumulator.counters.queryCosineAccept+
			" identity_accept="+accumulator.counters.queryIdentityAccept+
			" blosum_upper_accept="+accumulator.counters.queryBlosumUpperAccept+
			" blosum_lower_accept="+accumulator.counters.queryBlosumLowerAccept+
			" exhausted="+accumulator.counters.queryExhausted);
		System.out.println("FAMILY_TAIL_CASCADE_STAGE_COUNTS cosine_all_pruned="+
			accumulator.counters.queryCosineAllPruned+" reaching_dp="+accumulator.counters.queryReachingDp);
		System.out.println("FAMILY_TAIL_CASCADE_CANDIDATE_COUNTS visits="+accumulator.counters.candidateVisits()+
			" ddl_low="+accumulator.counters.candidateDdlLow+" ddl_high="+accumulator.counters.candidateDdlHigh+
			" cosine_upper="+accumulator.counters.candidateCosineUpper+
			" cosine_low="+accumulator.counters.candidateCosineLow+
			" cosine_survive="+accumulator.counters.candidateCosineSurvive+
			" dp="+accumulator.counters.candidateDp+
			" identity_upper="+accumulator.counters.candidateIdentityUpper+
			" identity_low="+accumulator.counters.candidateIdentityLow+
			" query_coverage="+accumulator.counters.candidateQueryCoverage+
			" blosum_upper="+accumulator.counters.candidateBlosumUpper+
			" blosum_lower="+accumulator.counters.candidateBlosumLower+
			" blosum_reject="+accumulator.counters.candidateBlosumReject);
		if(accumulator.counters.candidateAlignmentUnavailable>0 || accumulator.counters.candidateAlignmentFailed>0){
			System.out.println("FAMILY_TAIL_CASCADE_ALIGNMENT_FAILURES"+
				" alignment_unavailable="+accumulator.counters.candidateAlignmentUnavailable+
				" alignment_failed="+accumulator.counters.candidateAlignmentFailed);
		}
		System.out.println("FAMILY_TAIL_CASCADE_WORK_COUNTS batches="+accumulator.counters.batches+
			" rank_families="+accumulator.counters.rankFamilies+
			" rank_cosines="+accumulator.counters.rankCosines+
			" rank_zero_norm="+accumulator.counters.rankZeroNorm+
			" rank_bound_skips="+accumulator.counters.rankBoundSkips+
			" gate_cosines="+accumulator.counters.gateCosines);
		System.out.println("FAMILY_TAIL_CASCADE_TIMING load_validation_seconds="+seconds(loadStop-loadStart)+
			" family_reference_load_seconds="+seconds(familyReferenceLoadNanos)+
			" family_reference_index_seconds="+seconds(familyReferenceIndexNanos)+
			" query_writer_seconds="+seconds(queryStop-queryStart)+
			" final_repin_seconds="+seconds(repinStop-repinStart)+
			" worker_process_wall_seconds="+seconds(accumulator.counters.processNanos));
		accumulator.counters.printAccounting(ddlReject);
		accumulator.counters.printScalarAccounting(scalarGates,scalarZ);
		if(rankWriter!=null){accumulator.counters.printTruth(scalarBounds!=null);}
		if(referenceTiming!=null){
			final FamilyReferenceLoader.Timing lt=referenceTiming;
			System.out.println("FAMILY_TAIL_CASCADE_LOADER_TIMING total_wall_seconds="+seconds(lt.totalWallNanos)+
				" open_wall_seconds="+seconds(lt.openWallNanos)+
				" worker_phase_wall_seconds="+seconds(lt.workerPhaseWallNanos)+
				" merge_wall_seconds="+seconds(lt.mergeWallNanos)+
				" census_wall_seconds="+seconds(lt.censusWallNanos)+
				" close_wall_seconds="+seconds(lt.closeWallNanos)+
				" read_batch_worker_seconds="+seconds(lt.readBatchWorkerNanos)+
				" parse_worker_seconds="+seconds(lt.parseWorkerNanos)+
				" parsed_records="+lt.parsedRecords+
				" metadata_gates_worker_seconds="+seconds(lt.metadataGatesWorkerNanos)+
				" consensus_ddl_worker_seconds="+seconds(lt.consensusDdlWorkerNanos)+
				" spectrum_worker_seconds="+seconds(lt.spectrumWorkerNanos)+
				" dto_norm_worker_seconds="+seconds(lt.dtoNormWorkerNanos));
		}
		if(stageCpu){accumulator.counters.printStageCpu();}
		final DDLFamilySearch.Index.BuildTiming bt=index.buildTiming;
		if(bt!=null){
			System.out.println("FAMILY_TAIL_CASCADE_INDEX_TIMING threads="+bt.threads+
				" setup_wall_seconds="+seconds(bt.setupWallNanos)+
				" count_prefix_wall_seconds="+seconds(bt.countPrefixWallNanos)+
				" allocation_wall_seconds="+seconds(bt.allocationWallNanos)+
				" fill_wall_seconds="+seconds(bt.fillWallNanos)+
				" count_worker_seconds="+seconds(bt.countWorkerNanos)+
				" prefix_worker_seconds="+seconds(bt.prefixWorkerNanos)+
				" cursor_worker_seconds="+seconds(bt.cursorWorkerNanos)+
				" fill_worker_seconds="+seconds(bt.fillWorkerNanos));
		}
	}

	/** Load the packaged cascade for in-process callers that already own protein extraction. */
	public static LoadedClassifier loadCallable(HashMap<String,String> options,int threads) throws Exception{
		return loadCallable(options, threads, null, null);
	}

	/** Package wrapper owns this explicit file-stability context through post-evaluation verify(). */
	public static LoadedClassifier loadCallableStructural(HashMap<String,String> options,int threads,
			DDLFamilySearch.StructuralInputs inputs)throws Exception{
		require(inputs!=null,"Structural file loading needs a retained input-stability context");
		return loadCallable(options,threads,null,null,FamilyCalibration.VerificationMode.STRUCTURAL,null,false,inputs);
	}

	/** Separate fragment package: reuses only validated reference payloads and the index.
	 * Historical reference gates/metric stay intact and are never fragment acceptance gates. */
	static FragmentFamilySearch loadFragments(final HashMap<String, String> options, final int threads)throws Exception{
		FragmentFamilySearch.validatePolicy(options);
		require(threads>0, "Fragment reference loading requires a positive worker count");
		final Path references=input(options, "familyreferences"), profiles=input(options, "ddlprofiles");
		pin(references, required(options, "familyreferencessha80")); pin(profiles, required(options, "ddlprofilessha80"));
		final FamilyReferenceLoader.Loaded loaded=FamilyReferenceLoader.loadMetricBound(references.toString(),
			threads,1000000);
		require(loaded.header.k==6 && loaded.header.width==512 && loaded.header.seed==0 &&
			loaded.header.spectrumWidth==FamilyReferenceCodec.MONOMER_WIDTH,
			"Fragment policy binds K6/512/seed0 references with stored monomer spectra");
		for(FamilyReference f:loaded.live){
			require(f.consensus.length()>0 && f.consensus.length()<=100,
				"Fragment reference coverage is limited to the declared retained100-aa cap: "+f.id);
		}
		final ProteinKmerGeometry geometry=ProteinKmerGeometry.make(6, required(options, "aabits"));
		final DDLFamilySearch.Index index=DDLFamilySearch.Index.parallel(replacementNames(loaded.live),
			loadReplacementRows(loaded.live, profiles, geometry, ProteinPositionMode.FIXED, 4, 2, null, 512), null, threads);
		final SearchConfig config=new SearchConfig(index, loaded.live, 50, 5, 513, geometry, 0, 512,
			CosineMode.RANKING, RankingFeatures.MONOMER, null, null, false, false, 0, 0, false, false,
			ProteinPositionMode.FIXED, 4, 2, null, true, null, FamilyAlignmentMetric.LEGACY);
		pin(references, required(options, "familyreferencessha80")); pin(profiles, required(options, "ddlprofilessha80"));
		return new FragmentFamilySearch(config, options);
	}

	/** Preparation transfers immutable references and modal rows directly to calibration.
	 * File-backed and resident packages share policy, census and index validation below.
	 */
	static LoadedClassifier loadPrepared(HashMap<String,String> options, int threads,
			FamilyReferenceCodec.Header header, FamilyReference[] references,
			FamilyMemberPreparation.Prepared[] prepared) throws Exception{
		return loadPrepared(options,threads,header,references,prepared,FamilyCalibration.VerificationMode.SHA80);
	}

	/** Structural preparation keeps the validated in-memory roster and never enters a file-backed loader. */
	static LoadedClassifier loadPrepared(HashMap<String,String> options, int threads,
			FamilyReferenceCodec.Header header, FamilyReference[] references, FamilyMemberPreparation.Prepared[] prepared,
			FamilyCalibration.VerificationMode verificationMode) throws Exception{
		require(prepared!=null && references!=null && prepared.length==references.length,
			"Resident preparation requires one prepared payload per physical reference");
		return loadCallable(options, threads, FamilyReferenceLoader.fromMemoryMetricBound(header, references),
			prepared, verificationMode);
	}

	/** Transfer the exact immutable filter used to prepare members; never reload an unmeasured list. */
	static LoadedClassifier loadPrepared(HashMap<String,String> options, int threads,
			FamilyReferenceCodec.Header header, FamilyReference[] references,
			FamilyMemberPreparation.Prepared[] prepared,
			FamilyCalibration.VerificationMode verificationMode,DDLPentamerBlacklist blacklist) throws Exception{
		require(prepared!=null && references!=null && prepared.length==references.length,
			"Resident preparation requires one prepared payload per physical reference");
		return loadCallable(options,threads,FamilyReferenceLoader.fromMemoryMetricBound(header,references),
			prepared,verificationMode,blacklist,true);
	}

	/** Resolved, borrowed resource context. Callers keep every object immutable while in use. */
	public static final class PreparedBinding{
		public PreparedBinding(Map<String,String> controls,ScalarBounds bounds,
				FamilyAlignmentScoring scoring_,DDLPentamerBlacklist filter,
				DDLFamilySearch.StructuralInputs inputs_){
			this(controls,bounds,scoring_,filter,inputs_,FamilyCalibration.VerificationMode.STRUCTURAL);
		}
		PreparedBinding(Map<String,String> controls,ScalarBounds bounds,FamilyAlignmentScoring scoring_,
				DDLPentamerBlacklist filter,DDLFamilySearch.StructuralInputs inputs_,FamilyCalibration.VerificationMode verification_){
			this(controls,bounds,scoring_,filter,inputs_,verification_,0,0);
		}
		public PreparedBinding(Map<String,String> controls,ScalarBounds bounds,FamilyAlignmentScoring scoring_,
				DDLPentamerBlacklist filter,DDLFamilySearch.StructuralInputs inputs_,int borderMinAa,int borderDivisorAa){
			this(controls,bounds,scoring_,filter,inputs_,FamilyCalibration.VerificationMode.STRUCTURAL,borderMinAa,borderDivisorAa);
		}
		private PreparedBinding(Map<String,String> controls,ScalarBounds bounds,FamilyAlignmentScoring scoring_,
				DDLPentamerBlacklist filter,DDLFamilySearch.StructuralInputs inputs_,FamilyCalibration.VerificationMode verification_,int borderMinAa,int borderDivisorAa){
			require(verification_!=null,"Resolved binding needs its inherited verification policy");
			verification=verification_;
			require(controls!=null && scoring_!=null && inputs_!=null,
				"Resident callable binding requires controls, resolved scoring and the original input tracker");
			options=new HashMap<String,String>(controls);
			requireOnly(options,CALLABLE_OPTIONS);
			for(String key:RESIDENT_FILE_OPTIONS){require(!options.containsKey(key),
				"Resident callable controls cannot contain a file, unresolved score or ranking sidecar: "+key);}
			for(String key:new String[]{"top","k","seed","width","cosine","rankingfeatures"}){required(options,key);}
			final ProteinKmerGeometry geometry=geometry(options,integer(options,"k"),borderMinAa,borderDivisorAa);
			require(borderDivisorAa==0 || (options.containsKey("overlap") && borderMinAa<=integer(options,"overlap") &&
				positionMode(options,false).positional()),"Variable border requires a positional layout and ordered clamps");
			sketchGeometry=geometry;
			require(integer(options,"top")>0 && geometry.k()>=4 && geometry.k()<=6 && number(options,"seed")==0 &&
				DDLFamilyProfiles.validProfileWidth(integer(options,"width")),
				"Resident callable controls require top>=1, K4..6, seed0 and a supported power-of-two width");
			FamilyBlacklistBinding.validateGeometry(filter,geometry);
			final RankingFeatures features=rankingFeatures(options,cosineMode(options));
			require((features==RankingFeatures.COMBINED25)==(bounds!=null),
				"Resident combined25 requires its resolved scalar normalization object");
			if(bounds!=null){require(options.containsKey("scalarscale") &&
				Double.compare(Double.parseDouble(required(options,"scalarscale")),bounds.scale)==0,
				"Resident scalar scale differs from its normalization object");}
			else{require(!options.containsKey("scalarscale"),"Scalar scale requires combined25 normalization");}
			FamilyBlacklistBinding.verifyPreloaded(options,filter,verification);
			scalarBounds=bounds;scoring=scoring_;blacklist=filter;inputs=inputs_;
		}
		HashMap<String,String> controls(){return new HashMap<String,String>(options);}
		final FamilyCalibration.VerificationMode verification;
		final ProteinKmerGeometry sketchGeometry;
		final ScalarBounds scalarBounds;
		final FamilyAlignmentScoring scoring;
		final DDLPentamerBlacklist blacklist;
		final DDLFamilySearch.StructuralInputs inputs;
		private final HashMap<String,String> options;
	}

	/** Construct the same callable index without reopening any resolved resource or payload. */
	public static LoadedClassifier loadPrepared(PreparedBinding binding,int threads,
			FamilyReferenceCodec.Header header,FamilyReference[] references,
			FamilyMemberPreparation.Prepared[] prepared)throws Exception{
		return loadPrepared(binding,threads,header,references,prepared,null);
	}

	public static LoadedClassifier loadPrepared(PreparedBinding binding,int threads,
			FamilyReferenceCodec.Header header,FamilyReference[] references,
			FamilyMemberPreparation.Prepared[] prepared,char[][] replacementRows)throws Exception{
		require(binding!=null && references!=null && prepared!=null && references.length==prepared.length,
			"Resident loading requires a resolved binding and the complete physical preparation roster");
		require(header!=null && (binding.options.containsKey("alignmentmode") || header.alignmentMetric.same(FamilyAlignmentMetric.LEGACY)),
			"Resident nonlegacy references require an explicit metric policy in the callable binding");
		binding.inputs.verify();
		final LoadedClassifier result=loadCallable(binding.controls(),threads,
			FamilyReferenceLoader.fromMemoryMetricBound(header,references),prepared,
			binding.verification,binding.blacklist,true,null,binding,replacementRows);
		binding.inputs.verify();return result;
	}

	/** Explicit uncalibrated ordinary gates. These values are policy, not measured
	 * member/negative cutoffs, and never enable an independent identity shortcut. */
	public static final class FixedOrdinaryPolicy{
		public FixedOrdinaryPolicy(FamilyAlignmentMetric metric_,double identityLower_,double scoreCutoff_,
				boolean requirePositiveScore_,boolean strictScoreCutoff_){
			require(metric_!=null && Double.isFinite(identityLower_) && identityLower_>=0 && identityLower_<=100 &&
				Double.isFinite(scoreCutoff_),"Fixed ordinary policy requires a metric and finite explicit percent/ratio gates");
			metric=metric_;identityLower=identityLower_;scoreCutoff=scoreCutoff_;
			requirePositiveScore=requirePositiveScore_;strictScoreCutoff=strictScoreCutoff_;
		}
		public final FamilyAlignmentMetric metric;
		public final double identityLower,scoreCutoff;
		public final boolean requirePositiveScore,strictScoreCutoff;
	}

	/** Resident-only structural classification. The header describes dimensions and
	 * scoring, not a serializable fitted package. Existing loaders cannot infer this
	 * route from unavailable calibration. No legacy Assignment margin is exposed. */
	public static FixedClassifier loadStructural(PreparedBinding binding,int threads,
			FamilyReferenceCodec.Header header,FamilyMemberPreparation.Structural[] profiles,
			FixedOrdinaryPolicy policy,int minimumQueryAa,int maximumQueryAa,String rankingPolicy)throws Exception{
		require(binding!=null && policy!=null && header!=null && profiles!=null && profiles.length==header.totalFamilies,
			"Structural loading requires an explicit fixed policy and the complete physical roster");
		require(policy.metric.same(header.alignmentMetric) && policy.metric.scoring.same(binding.scoring),
			"Fixed policy, structural header and resolved scoring must describe the same alignment");
		require("hitfourth_h020_c150".equals(rankingPolicy),
			"The shared structural route currently supports the existing hitfourth_h020_c150 ranking policy");
		binding.inputs.verify();
		final FamilyReference[] references=new FamilyReference[profiles.length];
		for(int i=0;i<profiles.length;i++){
			final FamilyMemberPreparation.Structural p=profiles[i];
			require(p!=null,"Structural roster has a missing physical family at "+i);
			if(p.members==0){references[i]=FamilyReference.empty(p.id,p.rank);continue;}
			final FamilyReference f=new FamilyReference(p.id,p.rank,p.members,p.residues,p.validWords,
				p.consensus,p.plain,FamilyReferenceExport.frequencies(p.spectrum),0,0,0,0,0,0,p.consensusRaw,0,new double[10],
				FamilyReference.AlignmentCalibration.UNAVAILABLE,FamilyReference.CosineCalibration.UNAVAILABLE);
			references[i]=header.spectrumWidth==FamilyReferenceCodec.MONOMER_WIDTH ? FamilyReferenceExport.projectMonomers(f) : f;
		}
		final FamilyReferenceLoader.Loaded loaded=FamilyReferenceLoader.fromMemoryStructural(header,references);
		final LoadedClassifier base=loadCallable(binding.controls(),threads,loaded,profiles,
			binding.verification,binding.blacklist,true,null,binding,null,policy);
		require(base.config.sharedAssignment && base.hasAlignmentOnlyAcceptance() && !base.config.scalarGates,
			"Fixed structural classification requires shared assignment without sketch/cosine shortcuts or fitted scalar rejection");
		final double[] medians=new double[loaded.live.length],hydro=new double[loaded.live.length];
		int live=0;
		for(FamilyMemberPreparation.Structural p:profiles){if(p.members>0){
			medians[live]=p.memberLengthMedian();hydro[live++]=p.rankingHydrophobicity();
		}}
		require(live==medians.length,"Structural ranking metadata must conserve the validated live roster");
		final LoadedClassifier ranked=base.withHeuristicRanking(new FamilyHeuristicScore(base,medians,hydro,
			minimumQueryAa,maximumQueryAa,rankingPolicy,MemberLengthRange.from(binding.options)));
		binding.inputs.verify();
		return new FixedClassifier(ranked,policy);
	}

	/** Reload member-derived rows while retaining the same explicit fixed policy and ranking. */
	public static FixedClassifier loadStructural(PreparedBinding binding,int threads,
			FamilyReferenceLoader.Loaded loaded,FamilyReferenceLoader.StructuralMetadata metadata,
			FixedOrdinaryPolicy policy,int minimumQueryAa,int maximumQueryAa,String rankingPolicy)throws Exception{
		require(binding!=null && loaded!=null && metadata!=null && policy!=null && loaded.structuralOnly &&
			FamilyReferenceCodec.structuralSchema(loaded.header.schema),
			"Saved member resources require their explicit schema and fixed policy");
		require(binding.sketchGeometry.keyLayout()==metadata.keyLayout,
			"Saved member keys and query keys must use the same explicit exponent, mantissa and occupancy layout");
		require(binding.sketchGeometry.borderDivisorAa()==0 && "off".equals(binding.options.get("consensuslookup")) &&
			"hitfourth_h020_c150".equals(rankingPolicy),
			"Saved N2C9 resource currently uses fixed borders, unsuppressed single rows and the existing ranking rule");
		final char[][] rows=new char[loaded.live.length][];
		for(int i=0;i<rows.length;i++){rows[i]=loaded.live[i].ddl;}
		binding.inputs.verify();
		final LoadedClassifier base=loadCallable(binding.controls(),threads,loaded,null,binding.verification,
			binding.blacklist,true,null,binding,rows,policy);
		require(base.config.sharedAssignment && base.hasAlignmentOnlyAcceptance() && !base.config.scalarGates,
			"Saved structural classification requires shared assignment without fitted acceptance shortcuts");
		final LoadedClassifier ranked=base.withHeuristicRanking(new FamilyHeuristicScore(base,metadata.lengthMedians,metadata.kdMeans,
			minimumQueryAa,maximumQueryAa,rankingPolicy,MemberLengthRange.from(binding.options)));
		binding.inputs.verify();
		return new FixedClassifier(ranked,policy);
	}

	/** Narrow resident facade: fitted-gate evaluation views and strict-OR margins
	 * are intentionally not part of this uncalibrated policy's public contract. */
	public static final class FixedClassifier{
		private FixedClassifier(LoadedClassifier delegate_,FixedOrdinaryPolicy policy_){
			require(delegate_.config.fixedOrdinaryPolicy==policy_,"Structural facade must retain its exact fixed policy");
			delegate=delegate_;policy=policy_;
		}
		public FixedWorker newWorker(){return new FixedWorker(delegate.newWorker());}
		public int shortlistCap(){return delegate.config.top;}
		public int familyCount(){return delegate.familyCount();}
		public int familyRankAt(int ordinal){return delegate.familyRankAt(ordinal);}
		public String familyIdAt(int ordinal){return delegate.familyIdAt(ordinal);}
		public ProteinSequence familyConsensusAt(int ordinal){return delegate.familyConsensusAt(ordinal);}
		public long familyMembersAt(int ordinal){return delegate.familyMembersAt(ordinal);}
		/** Borrowed immutable combined25 row from this classifier, never rebuilt from another population. */
		public double[] familyCombined25At(int ordinal){
			require(ordinal>=0 && ordinal<familyCount() && delegate.config.combinedSpectra!=null,
				"Composition normalization requires this live classifier's actual combined25 vectors");
			return delegate.config.combinedSpectra[ordinal];
		}
		/** Calibration availability remains distinct from the separately configured ordinary policy. */
		public boolean familyCalibrationAvailableAt(int ordinal){return delegate.familyAlignmentEnabledAt(ordinal);}
		public DDLFamilySearch.Index.PostingStatistics postingStatistics(){return delegate.postingStatistics();}
		public final FixedOrdinaryPolicy policy;
		private final LoadedClassifier delegate;
	}

	/** One worker per caller thread. Diagnostics retain first-passing selection and
	 * may observe later ordinary alignments, but cannot reenter refinement afterward. */
	public static final class FixedWorker{
		private FixedWorker(Worker delegate_){delegate=delegate_;}
		public void assign(String id,byte[] raw,FamilyAssignment.Result result,FamilyAssignment.Acceptance refinement){
			require(result!=null && result.firstPassingWinner,
				"Fixed structural assignment requires firstPassingWinner so diagnostics cannot replace the chosen family");
			delegate.assignShared(id,raw,result,refinement);
		}
		public int memberHits(final byte[] raw,final int ordinal){return delegate.searcher.memberHits(raw,ordinal);}
		private final Worker delegate;
	}

	/** A resident roster replaces only file loading; all deployed policy checks remain common. */
	private static LoadedClassifier loadCallable(HashMap<String,String> options, int threads,
			FamilyReferenceLoader.Loaded resident, FamilyMemberPreparation.Structural[] prepared) throws Exception{
		return loadCallable(options,threads,resident,prepared,FamilyCalibration.VerificationMode.SHA80);
	}

	private static LoadedClassifier loadCallable(HashMap<String,String> options, int threads,
			FamilyReferenceLoader.Loaded resident, FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode) throws Exception{
		return loadCallable(options,threads,resident,prepared,verificationMode,null,false);
	}

	private static LoadedClassifier loadCallable(HashMap<String,String> options, int threads,
			FamilyReferenceLoader.Loaded resident, FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode,
			DDLPentamerBlacklist residentBlacklist,boolean directBlacklist) throws Exception{
		return loadCallable(options,threads,resident,prepared,verificationMode,residentBlacklist,directBlacklist,null);
	}

	private static LoadedClassifier loadCallable(HashMap<String,String> options, int threads,
			FamilyReferenceLoader.Loaded resident, FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode,
			DDLPentamerBlacklist residentBlacklist,boolean directBlacklist,
			DDLFamilySearch.StructuralInputs structuralInputs) throws Exception{
		return loadCallable(options,threads,resident,prepared,verificationMode,residentBlacklist,
			directBlacklist,structuralInputs,null);
	}

	/** Shared resource-independent callable validation, reference checking and index construction. */
	private static LoadedClassifier loadCallable(HashMap<String,String> options,int threads,
			FamilyReferenceLoader.Loaded resident,FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode,DDLPentamerBlacklist residentBlacklist,
			boolean directBlacklist,DDLFamilySearch.StructuralInputs structuralInputs,
			PreparedBinding binding)throws Exception{
		return loadCallable(options,threads,resident,prepared,verificationMode,residentBlacklist,
			directBlacklist,structuralInputs,binding,null);
	}

	private static LoadedClassifier loadCallable(HashMap<String,String> options,int threads,
			FamilyReferenceLoader.Loaded resident,FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode,DDLPentamerBlacklist residentBlacklist,
			boolean directBlacklist,DDLFamilySearch.StructuralInputs structuralInputs,
			PreparedBinding binding,char[][] residentRows)throws Exception{
		return loadCallable(options,threads,resident,prepared,verificationMode,residentBlacklist,
			directBlacklist,structuralInputs,binding,residentRows,null);
	}

	private static LoadedClassifier loadCallable(HashMap<String,String> options,int threads,
			FamilyReferenceLoader.Loaded resident,FamilyMemberPreparation.Structural[] prepared,
			FamilyCalibration.VerificationMode verificationMode,DDLPentamerBlacklist residentBlacklist,
			boolean directBlacklist,DDLFamilySearch.StructuralInputs structuralInputs,
			PreparedBinding binding,char[][] residentRows,FixedOrdinaryPolicy fixedPolicy)throws Exception{
		final boolean savedStructure=resident!=null && resident.structuralOnly &&
			FamilyReferenceCodec.structuralSchema(resident.header.schema) && prepared==null;
		require((resident!=null && resident.structuralOnly)==(fixedPolicy!=null),
			"Resident structural data requires explicit fixed policy; ordinary fitted/wire loaders cannot adopt it implicitly");
		require(fixedPolicy==null || binding!=null && (savedStructure ? residentRows!=null : prepared!=null && residentRows==null) &&
			fixedPolicy.metric.same(resident.header.alignmentMetric) && fixedPolicy.metric.scoring.same(binding.scoring),
			"Fixed loading must retain the bound structural profiles, metric and scoring without replacement-row overrides");
		require(binding==null || structuralInputs==null && resident!=null && (prepared!=null || savedStructure) && directBlacklist,
			"Resolved callable binding requires resident references and replacement rows");
		require(structuralInputs==null || verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL &&
			resident==null && prepared==null &&
			(!options.containsKey("blacklist") || FamilyBlacklistBinding.structuralFileGeometry(options)),
			"Structural file loading requires an explicit file-backed input context");
		require(verificationMode!=null && (verificationMode==FamilyCalibration.VerificationMode.SHA80 ||
			structuralInputs!=null || resident!=null && (prepared!=null || savedStructure) &&
			(!options.containsKey("blacklist") || directBlacklist)),
			"Structural loading needs a file-stability context or resident references/modal rows and a transferred filter");
		require(!directBlacklist || resident!=null && (prepared!=null || savedStructure),
			"A directly transferred filter is valid only for resident preparation");
		requireOnly(options,CALLABLE_OPTIONS);
		if(containsAny(options,COMPACT_EMBEDDED_OPTIONS)){
			throw new IllegalArgumentException("Embedded ranking sidecars require compact family references");
		}
		if(binding==null){
			FamilyBlacklistBinding.requireOfficialOptions(options);
			FamilyBlacklistBinding.validateOptions(options,verificationMode);
		}else{FamilyBlacklistBinding.verifyPreloaded(options,binding.blacklist,verificationMode);}
		final MemberLengthRange memberRange=MemberLengthRange.from(options);
		final int top=integer(options,"top"), k=integer(options,"k"), width=integer(options,"width");
		final ProteinKmerGeometry geometry=binding==null ? geometry(options,k) : binding.sketchGeometry;
		require(geometry.borderDivisorAa()==0 || fixedPolicy!=null,
			"Length-scaled borders require a resident structural comparison with matching member rows");
		final double ddlReject=options.containsKey("ddlreject") ? parseDdlFloor(options.get("ddlreject")) : 8;
		final int ddlAccept=options.containsKey("ddlaccept") ? integer(options,"ddlaccept") : 26;
		final long seed=number(options,"seed");
		if(top<1 || threads<1 || geometry.k()<4 || geometry.k()>6 || !DDLFamilyProfiles.validProfileWidth(width) ||
				seed!=0 || ddlReject<0 || ddlAccept<=ddlReject){
			throw new IllegalArgumentException("Callable cascade requires top>=1, threads>=1, k=4..6, "+
				"supported power-of-two width, seed=0, and 0<=ddlreject<ddlaccept");
		}
		// The new range is qualified through FixedClassifier's raw shared result.
		// Existing fitted/legacy carriers and calibration contracts retain their widths.
		require(fixedPolicy!=null || width==512 || width==1024,
			"Wider callable profiles require the explicit fixed whole-gene policy; fitted caller contracts remain512/1024");
		final CosineMode cosineMode=cosineMode(options);
		final RankingFeatures features=rankingFeatures(options,cosineMode);
		final ScalarBounds scalarBounds=binding==null ? scalarBounds(options,features,verificationMode) : binding.scalarBounds;
		final boolean scalarGates=optionalBoolean(options,"scalargates",true);
		final double scalarZ=options.containsKey("scalarz") ?
			Double.parseDouble(required(options,"scalarz")) : scalarGates ? 3.8906 : 0;
		final boolean replacement=binding!=null || options.containsKey("ddlprofiles");
		if(!geometry.isExact() && !replacement){
			throw new IllegalArgumentException("Irregular amino-acid geometry requires replacement profiles");
		}
		if(indexPruned(options) && !replacement){
			throw new IllegalArgumentException("Experimental index pruning requires replacement profiles");
		}
		if(options.containsKey("ddlprofiles")!=options.containsKey("ddlprofilessha80")){
			throw new IllegalArgumentException("Replacement profiles require path and sha80");
		}
		final ProteinPositionMode positionMode=positionMode(options,replacement);
		final boolean positional=positionMode.positional();
		final int partitions=options.containsKey("partitions") ? integer(options,"partitions") : 4;
		final int overlap=options.containsKey("overlap") ? integer(options,"overlap") : 2;
		if(!replacement && positional || !positional && containsAny(options,new String[]{"partitions","overlap"}) &&
				(binding==null || partitions!=1 || overlap!=0)){
			throw new IllegalArgumentException("DDL replacement requires path+sha80; partitions/overlap require positional=t");
		}
		if(positional){DDLFamilyProfiles.validatePositionalLayout(partitions,overlap,geometry);}
		final DDLPentamerBlacklist blacklist=directBlacklist ?
			residentBlacklist : FamilyBlacklistBinding.load(options,verificationMode);
		if(structuralInputs!=null && blacklist!=null){input(options,"blacklist",structuralInputs);}
		if(binding==null){FamilyBlacklistBinding.verifyLoaded(options,blacklist,verificationMode);}
		FamilyBlacklistBinding.validateGeometry(blacklist,geometry);
		if(options.containsKey("alignmentminpaired") && !options.containsKey("alignmentmode")){
			throw new IllegalArgumentException("Paired minimum requires explicit alignmentmode and alignmentminspan");
		}
		if(options.containsKey("alignmentmode")!=options.containsKey("alignmentminspan")){
			throw new IllegalArgumentException("Alignment metric overrides require both alignmentmode and alignmentminspan");
		}
		if(blacklist!=null && !replacement){
			throw new IllegalArgumentException("Pentamer blacklist requires replacement profiles");
		}
		final ConsensusLookup consensusLookup=ConsensusLookup.parse(
			options.containsKey("consensuslookup") ? required(options,"consensuslookup") : "off");
		final int consensusDiagonalTolerance=options.containsKey("consensusdiagtolerance") ?
			integer(options,"consensusdiagtolerance") : 2;
		final double memberWeight=nonnegativeDouble(options,"memberweight",1);
		final double consensusWeight=nonnegativeDouble(options,"consensusweight",1);
		final double diagonalWeight=nonnegativeDouble(options,"diagonalweight",0);
		final boolean consensusRowScan=optionalBoolean(options,"consensusrowscan",false);
		final int diagonalFilterHits=options.containsKey("diagonalfilterhits") ?
			integer(options,"diagonalfilterhits") : 0;
		final int diagonalFilterSpan=options.containsKey("diagonalfilterspan") ?
			integer(options,"diagonalfilterspan") : 0;
		final boolean diagonalFilterTiered=options.containsKey("diagonalfilterbelow");
		final double diagonalFilterBelowHits=diagonalFilterTiered ?
			Double.parseDouble(required(options,"diagonalfilterbelow")) : 0;
		final int diagonalRowK=options.containsKey("diagonalrowk") ? integer(options,"diagonalrowk") : 0;
		final DDLDimerDiagonal.Mode diagonalStreakMode=DDLDimerDiagonal.Mode.parse(options.get("diagonalstreak"));
		final DDLDimerDiagonal.GraduatedParameters diagonalGraduated=
			DDLDimerDiagonal.GraduatedParameters.parse(options.get("diagonalgraduated"));
		final boolean sharedAssignment=optionalBoolean(options,"sharedassignment",false);
		final double queryCoverage=coverageFraction(options,"querycoverage",0);
		final FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes=
			FamilyAssignmentOptions.QueryCoverageRoutes.parse(options.get("querycoverageroutes"));
		final boolean overlayMax=consensusLookup==ConsensusLookup.OVERLAY_MAX;
		final boolean consensusCompanion=consensusCompanionEnabled(options);
		final FamilySumAdmission.Policy sumPolicy=FamilySumAdmission.Policy.parse(options.get("sumadmission"));
		final boolean sumAdmission=sumPolicy!=FamilySumAdmission.Policy.OFF;
		if(sumAdmission){
			require(consensusLookup==ConsensusLookup.SUM && sharedAssignment && replacement &&
				width==FamilySumAdmission.WIDTH && top==50 && ddlAccept>2*width &&
				memberWeight==1 && consensusWeight==1 && diagonalWeight==0,
				"Summed occupancy admission requires width512 replacement rows, consensuslookup=sum, "+
					"sharedassignment=t, weights1/1/0, top50 and disabled DDL acceptance");
		}
		final boolean retainMemberRows=overlayMax || sumAdmission;
		if(consensusDiagonalTolerance<0 || consensusDiagonalTolerance>100){
			throw new IllegalArgumentException("consensusdiagtolerance must be in 0..100");
		}
		require(!consensusRowScan || sharedAssignment && positionMode.positional() &&
			!consensusLookup.needsPositions,
			"consensusrowscan requires shared positional assignment without indexed diagonal consensus");
		require(diagonalFilterHits>=0 && diagonalFilterSpan>=0 &&
				(!diagonalFilterTiered || Double.isFinite(diagonalFilterBelowHits) && diagonalFilterBelowHits>0),
			"Diagonal row filters require nonnegative X/Y thresholds and finite positive tier boundaries");
		require(diagonalRowK==0 || (diagonalRowK==4 || diagonalRowK==5) && consensusRowScan,
			"diagonalrowk selects stored geometry(0), direct K4, or direct K5 with consensusrowscan=t");
		require(diagonalStreakMode==DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS || diagonalRowK>0,
			"Non-graded diagonal streak modes require direct K4/K5 rows");
		require(diagonalStreakMode==DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS || diagonalWeight==0 || diagonalRowK==4,
			"Distinct-key gates with nonzero diagonalweight preserve legacy all-pairs sorting only for K4");
		if(diagonalFilterHits>0){require(consensusRowScan,"diagonalfilterhits requires consensusrowscan=t");}
		if(diagonalWeight!=0 && !consensusLookup.needsPositions && !consensusRowScan){
			throw new IllegalArgumentException("diagonalweight requires consensuslookup=diagonal or graded");
		}
		if(overlayMax){
			require(sharedAssignment,
				"consensuslookup=overlaymax requires sharedassignment=t");
			// Row scoring runs after max(M,O) hit admission; it does not add a consensus hit stream.
			require(memberWeight==1 && consensusWeight==0 && (diagonalWeight==0 || consensusRowScan),
				"consensuslookup=overlaymax emits one max-hit stream and requires "+
				"memberweight=1 consensusweight=0; nonzero diagonalweight requires consensusrowscan=t");
			require(replacement,
				"consensuslookup=overlaymax requires consensus-suppressed replacement profiles");
		}
		if(consensusLookup!=ConsensusLookup.OFF && indexPruned(options)){
			throw new IllegalArgumentException("Runtime consensus lookup requires exhaustive member indexing");
		}
		if(!Double.isFinite(scalarZ) || (scalarZ!=0 && scalarZ!=3.2905 && scalarZ!=3.8906) ||
				scalarGates && scalarZ==0){
			throw new IllegalArgumentException("Scalar autofail requires scalarz=3.2905 or3.8906");
		}
		final FamilyReferenceLoader.Loaded loaded=resident==null ? FamilyReferenceLoader.loadMetricBound(
			input(options,"familyreferences",structuralInputs).toString(),threads,1000000) : resident;
		validateCosineAvailability(loaded.all,cosineMode);
		if(options.containsKey(MemberLengthRange.MIN_KEY)){
			for(FamilyReference family:loaded.all){
				if(!memberRange.containsTotal(family.members,family.residues)){
					throw new IllegalArgumentException("Reference census does not fit declared member range "+
						memberRange+": "+family.id);
				}
			}
		}
		if(loaded.header.k!=k || loaded.header.width!=width || loaded.header.seed!=seed){
			throw new IllegalArgumentException("Family reference header does not match k/width/seed");
		}
		if(scalarGates && Double.compare(loaded.header.scalarZ,scalarZ)!=0){
			throw new IllegalArgumentException("Scalar gate z differs from the pinned reference package");
		}
		if(options.containsKey("matrixfile")){input(options,"matrixfile",structuralInputs);}
		final FamilyAlignmentScoring selectedScoring=binding==null ? FamilyScoringPackage.resolveScoring(options) : binding.scoring;
		if(options.containsKey("alignmentmode")){
			final int alignmentMinSpan=integer(options,"alignmentminspan");
			if(alignmentMinSpan>1000){throw new IllegalArgumentException("alignmentminspan must be at most1000");}
			final FamilyAlignmentMetric optionMetric=new FamilyAlignmentMetric(
				parseAlignmentMode(required(options,"alignmentmode")),alignmentMinSpan,selectedScoring,
				options.containsKey("alignmentminpaired") ? integer(options,"alignmentminpaired") : 0);
			if(!optionMetric.same(loaded.header.alignmentMetric)){
				throw new IllegalArgumentException("Reference alignment metric differs from the requested callable package metric");
			}
		}else if(resident==null && !loaded.header.alignmentMetric.same(FamilyAlignmentMetric.LEGACY)){
			throw new IllegalArgumentException("Explicit new-metric references require alignmentmode and alignmentminspan");
		}
		if(!selectedScoring.same(loaded.header.alignmentMetric.scoring)){
			throw new IllegalArgumentException("Reference scoring differs from the requested callable package scores");
		}
		final boolean compact=loaded.header.spectrumWidth==FamilyReferenceCodec.MONOMER_WIDTH;
		final boolean nativePodsumFloor=FamilyReferenceCodec.PODSUM_FORMULA_VERSION.equals(loaded.header.formulaVersion);
		require(!nativePodsumFloor || options.containsKey("identityacceptfloor"),
			"Native PODSUM packages must retain their explicit identity acceptance floor");
		if(compact){validateCompactReferenceUse(cosineMode,features,null);}
		final Path ddlProfiles=replacement && resident==null ? input(options,"ddlprofiles",structuralInputs) : null;
		require(System.getProperty("bbgap.assignment.compact14")==null &&
			System.getProperty("bbgap.assignment.chunkedIndex")==null,
			"Experimental index switches were retired; select a matching14-bit or16-bit resource explicitly");
		final boolean compactKeys=geometry.keyLayout().compact;
		require(!compactKeys || resident!=null && resident.structuralOnly && fixedPolicy!=null &&
			!indexPruned(options) && !retainMemberRows && consensusLookup==ConsensusLookup.OFF && !consensusRowScan,
			"Compact key layouts require explicit structural resources and their complete single-row floor-crossing index");
		final DDLFamilySearch.Index index;
		final char[][] memberRows;
		if(resident!=null){
			require(replacement, "Resident preparation must retain its final replacement-profile binding");
			require(prepared!=null || savedStructure,"Resident loading requires the prepared profile metadata");
			// Fixed rows arrive through the suppression-checked fixed-profile loader, not preparedRows.
			requireConsensusCompanion(residentRows!=null && !savedStructure,consensusCompanion,"fixed resident profiles");
			if(prepared!=null){for(FamilyMemberPreparation.Structural profile:prepared){
				require(profile!=null,"Resident profiles must retain their suppression metadata");
				requireConsensusCompanion(profile.consensusSuppressed,consensusCompanion,profile.id);
			}}
			final char[][] rows=residentRows==null ? preparedRows(loaded, prepared, geometry, positionMode, partitions, overlap,
				blacklist,directBlacklist,overlayMax) : residentRows;
			if(residentRows!=null){
				require(residentRows.length==loaded.live.length,
					"Fixed resident replacement rows must match the live roster");
			}
			if(compactKeys){
				index=DDLFamilySearch.Index.parallelForFloorCrossings(replacementNames(loaded.live),rows,threads,geometry.keyLayout());
			}else{index=replacementIndex(loaded.live,rows,threads,positionMode,partitions,options);}
			memberRows=retainMemberRows ? rows : null;
		}else{
			if(replacement && (structuralInputs!=null || retainMemberRows)){
				final char[][] rows=loadReplacementRows(loaded.live,ddlProfiles,geometry,positionMode,
					partitions,overlap,blacklist,width,structuralInputs,overlayMax,consensusCompanion);
				index=replacementIndex(loaded.live,rows,threads,positionMode,partitions,options);
				memberRows=retainMemberRows ? rows : null;
			}else{
				index=replacement ? loadReplacementIndex(loaded.live,ddlProfiles,geometry,threads,
					positionMode,partitions,overlap,blacklist,options) :
					loadIndex(loaded.live,threads);
				memberRows=null;
			}
		}
		final char[][] sumRows=sumAdmission ? consensusRows(loaded.live,geometry,seed,width,
			positionMode,partitions,overlap,blacklist) : null;
		final DDLFamilySearch.Index consensusIndex=sumAdmission ?
			DDLFamilySearch.Index.parallel(replacementNames(loaded.live),sumRows,null,threads) :
			consensusLookup==ConsensusLookup.OFF || overlayMax ? null :
			consensusIndex(loaded.live,geometry,seed,width,positionMode,partitions,overlap,
				blacklist,threads,consensusLookup.needsPositions);
		final DDLFamilySearch.Index overlayIndex=overlayMax ?
			overlayIndex(loaded.live,memberRows,geometry,seed,width,positionMode,partitions,overlap,
				blacklist,threads) : null;
		final ConsensusDiagonalRows consensusDiagonalRows=consensusRowScan && diagonalRowK==0 ?
			consensusDiagonalRows(loaded.live,geometry,seed,width,positionMode,partitions,overlap,blacklist) : null;
		final ProteinKmerGeometry diagonalRowGeometry=diagonalRowK>0 ?
			directDimerRowGeometry(geometry,diagonalRowK) : null;
		final long diagonalRowStarted=diagonalRowK==4 ? System.nanoTime() : 0;
		final int[][] directConsensusRows=diagonalRowK==4 ?
			directConsensusRows(loaded.live,diagonalRowGeometry) : null;
		final long diagonalRowElapsed=diagonalRowK==4 ? System.nanoTime()-diagonalRowStarted : 0;
		final long[][] directConsensusLongRows=diagonalRowK==5 ?
			directConsensusLongRows(loaded.live,diagonalRowGeometry) : null;
		final SearchConfig config=new SearchConfig(index,loaded.live,top,ddlReject,ddlAccept,geometry,seed,
			width,cosineMode,features,null,scalarBounds,false,scalarGates,
			acceptFloor(options,"identityacceptfloor",30,nativePodsumFloor ? 0 : 30,100),
			acceptFloor(options,"blosumacceptfloor",0,0,Float.MAX_VALUE),
			false,false,positionMode,partitions,overlap,blacklist,compact,null,
			loaded.header.alignmentMetric);
		config.consensusIndex=consensusIndex;
		config.consensusRows=consensusDiagonalRows==null ? null : consensusDiagonalRows.rows;
		config.consensusPositions=consensusDiagonalRows==null ? null : consensusDiagonalRows.positions;
		config.directConsensusRows=directConsensusRows;
		config.diagonalRowBuildNanos=diagonalRowElapsed;
		bindPseudoRanking(config,options);
		config.directConsensusLongRows=directConsensusLongRows;
		config.diagonalRowGeometry=diagonalRowGeometry;
		config.overlayIndex=overlayIndex;
		config.sumAdmission=sumAdmission ? FamilySumAdmission.fromRows(sumPolicy,memberRows,sumRows) : null;
		config.consensusDiagonal=consensusLookup.diagonal;
		config.consensusGraded=consensusLookup.graded;
		config.consensusDiagonalTolerance=consensusDiagonalTolerance;
		config.assignmentMemberWeight=memberWeight;
		config.assignmentConsensusWeight=consensusWeight;
		config.assignmentDiagonalWeight=diagonalWeight;
		config.diagonalFilterHits=diagonalFilterHits;
		config.diagonalFilterSpan=diagonalFilterSpan;
		config.diagonalStreakMode=diagonalStreakMode;
		config.diagonalGraduated=diagonalGraduated;
		config.diagonalFilterTiered=diagonalFilterTiered;
		config.diagonalFilterBelowHits=diagonalFilterBelowHits;
		config.queryCoverage=queryCoverage;
		config.queryCoverageRoutes=queryCoverageRoutes;
		config.sharedAssignment=sharedAssignment;
		config.fixedOrdinaryPolicy=fixedPolicy;
		return new LoadedClassifier(config,loaded.header,loaded.all);
	}

	/** Compact v1 family resources fold final positional rows and all live side tables together. */
	public static LoadedClassifier loadCompactCallable(HashMap<String,String> options,int threads,
			FamilyCompactLoader.Loaded loaded,DDLPentamerBlacklist blacklist) throws Exception{
		require(loaded!=null && loaded.header!=null && loaded.all!=null && loaded.live!=null,
			"Compact callable loading needs a fully parsed family resource");
		require(threads>0,"Compact callable loading needs positive worker count");
		final HashMap<String,String> ordinaryOptions=new HashMap<String,String>(options);
		if(FamilyGcPolicyCodec.hasFields(options)){
			FamilyGcPolicyCodec.rejectLegacyFields(options);
			final FamilyGcPolicy policy=FamilyGcPolicyCodec.readFields(options);
			require(FamilyGcPolicyCodec.hasFields(loaded.header.fields) &&
				policy.same(FamilyGcPolicyCodec.readFields(loaded.header.fields)),
				"Corrected compact GC must match the complete embedded policy");
			FamilyGcPolicyCodec.rejectLegacyFields(loaded.header.fields);
			FamilyGcPolicyCodec.removeFields(ordinaryOptions);
		}
		requireOnly(ordinaryOptions,CALLABLE_OPTIONS);
		final MemberLengthRange memberRange=MemberLengthRange.from(options);
		final int top=integer(options,"top"),k=integer(options,"k"),width=integer(options,"width");
		final ProteinKmerGeometry geometry=geometry(options,k);
		validateCompactBlacklist(options,blacklist,geometry);
		final double ddlReject=parseDdlFloor(options.get("ddlreject"));
		final int ddlAccept=integer(options,"ddlaccept");
		final long seed=number(options,"seed");
		if(top<1 || k!=6 || width!=FamilyCompactCodec.DDL_WIDTH || seed!=0 ||
				ddlReject<0 || ddlAccept<=ddlReject || ddlAccept!=1025){
			throw new IllegalArgumentException(
				"Compact callable resources require top>=1, k=6, width=512, seed=0 and ddlaccept=1025");
		}
		final CosineMode cosineMode=cosineMode(options);
		final RankingFeatures features=rankingFeatures(options,cosineMode);
		validateCompactReferenceUse(cosineMode,features,null);
		validateCosineAvailability(loaded.all,cosineMode);
		final ScalarBounds scalarBounds=compactScalarBounds(loaded.header,options,features);
		final boolean scalarGates=optionalBoolean(options,"scalargates",true);
		final double scalarZ=options.containsKey("scalarz") ?
			Double.parseDouble(required(options,"scalarz")) : scalarGates ? 3.8906 : 0;
		final ProteinPositionMode positionMode=positionMode(options,true);
		final int partitions=options.containsKey("partitions") ? integer(options,"partitions") : 4;
		final int overlap=options.containsKey("overlap") ? integer(options,"overlap") : 2;
		if(!Double.isFinite(scalarZ) || (scalarZ!=3.2905 && scalarZ!=3.8906) ||
				positionMode!=ProteinPositionMode.FIXED || partitions!=4 || overlap!=2 ||
				options.containsKey("familyreferences") || options.containsKey("ddlprofiles")){
			throw new IllegalArgumentException(
				"Compact callable resources bind scalar gates, fixed P4/O2 profiles and embedded DDL rows");
		}
		require(loaded.all.length==compactInt(loaded.header,"families") &&
			loaded.live.length==compactInt(loaded.header,"live") &&
			k==compactInt(loaded.header,"k") && width==compactInt(loaded.header,"width") &&
			seed==compactLong(loaded.header,"seed") && ddlReject==compactInt(loaded.header,"ddlreject") &&
			ddlAccept==compactInt(loaded.header,"ddlaccept") &&
			scalarGates==compactBoolean(loaded.header,"scalargates") &&
			!compactBoolean(loaded.header,"indexearlyreject") &&
			"tail".equals(loaded.header.get("namespace")) &&
			"nonempty".equals(loaded.header.get("mode")) &&
			ProteinPositionMode.FIXED.sketch.equals(loaded.header.get("sketch")) &&
			geometry.name().equals(loaded.header.get("geometry")) &&
			"4".equals(loaded.header.get("partitions")) &&
			"2".equals(loaded.header.get("overlap")) &&
			required(options,"blacklistk").equals(loaded.header.get("blacklistk")) &&
			required(options,"blacklistmode").equals(loaded.header.get("blacklistmode")) &&
			required(options,"blacklistwords").equals(loaded.header.get("blacklistwords")) &&
			required(options,"blacklistprovenance").equals(loaded.header.get("blacklistprovenance")) &&
			"2".equals(loaded.header.get("tag_bits")) &&
			"49".equals(loaded.header.get("segment_words")) &&
			FamilyReferenceCodec.FORMULA_VERSION.equals(loaded.header.get("formulaVersion")) &&
			"combined25".equals(loaded.header.get("rankingfeatures")) &&
			"ranking".equals(loaded.header.get("cosine")),
			"Compact header does not match the callable resource policy");
		if(options.containsKey(MemberLengthRange.MIN_KEY)){
			for(FamilyReference family:loaded.all){
				if(!memberRange.containsTotal(family.members,family.residues)){
					throw new IllegalArgumentException("Compact census does not fit declared member range "+
						memberRange+": "+family.id);
				}
			}
		}
		final ProteinSubstitutionMatrix selectedMatrix=FamilyScoringPackage.resolveMatrix(options);
		require(selectedMatrix.name.equals(loaded.header.get("matrix")) &&
			selectedMatrix.binding().equals(loaded.header.get("matrixbinding")),
			"Compact header matrix binding differs from the callable package");
		final int alignmentMinSpan=integer(options,"alignmentminspan");
		if(alignmentMinSpan>1000){throw new IllegalArgumentException("alignmentminspan must be at most1000");}
		final FamilyAlignmentMetric metric=new FamilyAlignmentMetric(
			parseAlignmentMode(required(options,"alignmentmode")),alignmentMinSpan,selectedMatrix,
			options.containsKey("alignmentminpaired") ? integer(options,"alignmentminpaired") : 0);
		final ConsensusLookup consensusLookup=ConsensusLookup.parse(
			options.containsKey("consensuslookup") ? required(options,"consensuslookup") : "off");
		final int consensusDiagonalTolerance=options.containsKey("consensusdiagtolerance") ?
			integer(options,"consensusdiagtolerance") : 2;
		final double memberWeight=nonnegativeDouble(options,"memberweight",1);
		final double consensusWeight=nonnegativeDouble(options,"consensusweight",1);
		final double diagonalWeight=nonnegativeDouble(options,"diagonalweight",0);
		final boolean consensusRowScan=optionalBoolean(options,"consensusrowscan",false);
		final int diagonalFilterHits=options.containsKey("diagonalfilterhits") ?
			integer(options,"diagonalfilterhits") : 0;
		final int diagonalFilterSpan=options.containsKey("diagonalfilterspan") ?
			integer(options,"diagonalfilterspan") : 0;
		final boolean diagonalFilterTiered=options.containsKey("diagonalfilterbelow");
		final double diagonalFilterBelowHits=diagonalFilterTiered ?
			Double.parseDouble(required(options,"diagonalfilterbelow")) : 0;
		final int diagonalRowK=options.containsKey("diagonalrowk") ? integer(options,"diagonalrowk") : 0;
		final DDLDimerDiagonal.Mode diagonalStreakMode=DDLDimerDiagonal.Mode.parse(options.get("diagonalstreak"));
		final DDLDimerDiagonal.GraduatedParameters diagonalGraduated=
			DDLDimerDiagonal.GraduatedParameters.parse(options.get("diagonalgraduated"));
		final boolean sharedAssignment=optionalBoolean(options,"sharedassignment",false);
		final double queryCoverage=coverageFraction(options,"querycoverage",0);
		final FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes=
			FamilyAssignmentOptions.QueryCoverageRoutes.parse(options.get("querycoverageroutes"));
		require(FamilySumAdmission.Policy.parse(options.get("sumadmission"))==FamilySumAdmission.Policy.OFF,
			"Summed occupancy admission currently requires a split-payload classifier recipe");
		if(consensusLookup==ConsensusLookup.OVERLAY_MAX){
			throw new IllegalArgumentException("Compact family resources do not carry consensus-suppression "+
				"proof for consensuslookup=overlaymax");
		}
		if(consensusDiagonalTolerance<0 || consensusDiagonalTolerance>100){
			throw new IllegalArgumentException("consensusdiagtolerance must be in 0..100");
		}
		require(!consensusRowScan || sharedAssignment && positionMode.positional() && !consensusLookup.needsPositions,
			"consensusrowscan requires shared positional assignment without indexed diagonal consensus");
		require(diagonalFilterHits>=0 && diagonalFilterSpan>=0 &&
				(!diagonalFilterTiered || Double.isFinite(diagonalFilterBelowHits) && diagonalFilterBelowHits>0),
			"Diagonal row filters require nonnegative X/Y thresholds and finite positive tier boundaries");
		require(diagonalRowK==0 || (diagonalRowK==4 || diagonalRowK==5) && consensusRowScan,
			"diagonalrowk selects stored geometry(0), direct K4, or direct K5 with consensusrowscan=t");
		require(diagonalStreakMode==DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS || diagonalRowK>0,
			"Non-graded diagonal streak modes require direct K4/K5 rows");
		require(diagonalStreakMode==DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS || diagonalWeight==0 || diagonalRowK==4,
			"Distinct-key gates with nonzero diagonalweight preserve legacy all-pairs sorting only for K4");
		if(diagonalFilterHits>0){require(consensusRowScan,"diagonalfilterhits requires consensusrowscan=t");}
		if(diagonalWeight!=0 && !consensusLookup.needsPositions && !consensusRowScan){
			throw new IllegalArgumentException("diagonalweight requires consensuslookup=diagonal or graded");
		}
		if(consensusLookup!=ConsensusLookup.OFF && indexPruned(options)){
			throw new IllegalArgumentException("Runtime consensus lookup requires exhaustive member indexing");
		}
		final DDLFamilySearch.Index index=replacementIndex(loaded.live,embeddedRows(loaded.live,width),
			threads,positionMode,partitions,options);
		final DDLFamilySearch.Index consensusIndex=consensusLookup==ConsensusLookup.OFF ? null :
			consensusIndex(loaded.live,geometry,seed,width,positionMode,partitions,overlap,
				blacklist,threads,consensusLookup.needsPositions);
		final ConsensusDiagonalRows consensusDiagonalRows=consensusRowScan && diagonalRowK==0 ?
			consensusDiagonalRows(loaded.live,geometry,seed,width,positionMode,partitions,overlap,blacklist) : null;
		final ProteinKmerGeometry diagonalRowGeometry=diagonalRowK>0 ?
			directDimerRowGeometry(geometry,diagonalRowK) : null;
		final long diagonalRowStarted=diagonalRowK==4 ? System.nanoTime() : 0;
		final int[][] directConsensusRows=diagonalRowK==4 ?
			directConsensusRows(loaded.live,diagonalRowGeometry) : null;
		final long diagonalRowElapsed=diagonalRowK==4 ? System.nanoTime()-diagonalRowStarted : 0;
		final long[][] directConsensusLongRows=diagonalRowK==5 ?
			directConsensusLongRows(loaded.live,diagonalRowGeometry) : null;
		final SearchConfig config=new SearchConfig(index,loaded.live,top,ddlReject,ddlAccept,geometry,seed,
			width,cosineMode,features,null,scalarBounds,false,scalarGates,
			acceptFloor(options,"identityacceptfloor",30,30,100),
			acceptFloor(options,"blosumacceptfloor",0,0,Float.MAX_VALUE),
			false,false,positionMode,partitions,overlap,blacklist,true,null,metric);
		config.consensusIndex=consensusIndex;
		config.consensusRows=consensusDiagonalRows==null ? null : consensusDiagonalRows.rows;
		config.consensusPositions=consensusDiagonalRows==null ? null : consensusDiagonalRows.positions;
		config.directConsensusRows=directConsensusRows;
		config.diagonalRowBuildNanos=diagonalRowElapsed;
		bindPseudoRanking(config,options);
		config.directConsensusLongRows=directConsensusLongRows;
		config.diagonalRowGeometry=diagonalRowGeometry;
		config.overlayIndex=null;
		config.consensusDiagonal=consensusLookup.diagonal;
		config.consensusGraded=consensusLookup.graded;
		config.consensusDiagonalTolerance=consensusDiagonalTolerance;
		config.assignmentMemberWeight=memberWeight;
		config.assignmentConsensusWeight=consensusWeight;
		config.assignmentDiagonalWeight=diagonalWeight;
		config.diagonalFilterHits=diagonalFilterHits;
		config.diagonalFilterSpan=diagonalFilterSpan;
		config.diagonalStreakMode=diagonalStreakMode;
		config.diagonalGraduated=diagonalGraduated;
		config.diagonalFilterTiered=diagonalFilterTiered;
		config.diagonalFilterBelowHits=diagonalFilterBelowHits;
		config.queryCoverage=queryCoverage;
		config.queryCoverageRoutes=queryCoverageRoutes;
		config.sharedAssignment=sharedAssignment;
		return bindCompactSidecars(new LoadedClassifier(config,compactHeader(loaded,k,width,seed,scalarZ,metric),
			loaded.all),options,loaded);
	}

	/** Compact family resources fold the released live-order ranking side tables into each record. */
	private static LoadedClassifier bindCompactSidecars(LoadedClassifier base,HashMap<String,String> options,
			FamilyCompactLoader.Loaded loaded)throws Exception{
		final boolean heuristic=options.containsKey("heuristic") || options.containsKey("minqueryaa") ||
			options.containsKey("maxqueryaa");
		final boolean completeGc=FamilyGcPolicyCodec.hasFields(options);
		final boolean gc=completeGc || options.containsKey("familygclambda") || options.containsKey("familygcp") || options.containsKey("gcfilter") ||
			options.containsKey("gc_z");
		require((options.containsKey("heuristic") && options.containsKey("minqueryaa") &&
			options.containsKey("maxqueryaa"))==heuristic,
			"Compact heuristic ranking requires heuristic, minqueryaa and maxqueryaa together");
		require(!gc || heuristic,"Compact GC ranking requires the released heuristic pivot");
		if(!heuristic){return base;}
		require("hitfourth_h020_c150".equals(required(options,"heuristic")),
			"Compact callable resources bind the released common heuristic pivot");
		final LoadedClassifier ranked=base.withHeuristicRanking(new FamilyHeuristicScore(base,
			loaded.lengthMedians,loaded.kdMeans,integer(options,"minqueryaa"),
			integer(options,"maxqueryaa"),required(options,"heuristic")));
		if(!gc){return ranked;}
		if(completeGc){
			FamilyGcPolicyCodec.rejectLegacyFields(options);
			final FamilyGcPolicy policy=FamilyGcPolicyCodec.readFields(options);
			FamilyGcPolicyCodec.requireInterval(policy,integer(options,"minqueryaa"),integer(options,"maxqueryaa"));
			return ranked.withPackagedFamilyGcPenalty(FamilyGcInputs.fromCompact(loaded.live,loaded.liveStableIds,
				loaded.gcMeasured,loaded.gcMeans,loaded.gcSampleSds,policy));
		}
		require(options.containsKey("familygclambda") && options.containsKey("gcfilter") &&
			options.containsKey("gc_z"),
			"Compact GC ranking requires familygclambda, gcfilter and gc_z together");
		final FamilyGcPenalty penalty=FamilyGcInputs.fromCompact(loaded.live,loaded.liveStableIds,
			loaded.gcMeasured,loaded.gcMeans,loaded.gcSampleSds,Double.parseDouble(required(options,"familygclambda")),
			optionalBoolean(options,"gcfilter",true),Double.parseDouble(required(options,"gc_z")))
			.withExponent(FamilyGcPenalty.parseExponent(options.get("familygcp")));
		return ranked.withPackagedFamilyGcPenalty(penalty);
	}

	/** Compact callable packages retain blacklist policy metadata but do not carry content digests. */
	private static void validateCompactBlacklist(HashMap<String,String> options,DDLPentamerBlacklist filter,
			ProteinKmerGeometry geometry){
		require(options.containsKey("blacklist") && filter!=null,"Compact callable resources require a loaded blacklist");
		for(String key:new String[]{"blacklistk","blacklistmode","blacklistwords","blacklistprovenance"}){
			require(options.containsKey(key),"Compact callable blacklist is missing "+key);
		}
		require(!options.containsKey("blacklistsha80"),
			"Compact callable packages bind blacklist provenance, not a stored blacklist sha80");
		try{filter.validate(geometry);}
		catch(IllegalArgumentException e){
			throw new IllegalArgumentException("Compact callable blacklist metadata differs from the loaded filter",e);
		}
		require(compactBlacklistGeometry(geometry) && integer(options,"blacklistk")==6 &&
			DDLPentamerBlacklist.MatchMode.parse(required(options,"blacklistmode"))==
				DDLPentamerBlacklist.MatchMode.REDUCED_LITERAL &&
			integer(options,"blacklistwords")==2048 &&
			filter.size()==2048 && filter.wordLength()==6 &&
			filter.matchMode()==DDLPentamerBlacklist.MatchMode.REDUCED_LITERAL &&
			required(options,"blacklistprovenance").equals(filter.provenance()),
			"Compact callable blacklist metadata differs from the loaded filter");
	}

	/** Compact packages currently accept only nonoverlapping K6 dimers with 120 ordered-pair classes. */
	private static boolean compactBlacklistGeometry(ProteinKmerGeometry geometry){
		final String prefix="dimer6+1,3,5+";
		final String name=geometry==null ? "" : geometry.name();
		return name.startsWith(prefix) && name.substring(prefix.length()).split("/",-1).length==120;
	}

	/** Compact packages pin the shared combined25 scalar normalization in the ten-line header. */
	private static ScalarBounds compactScalarBounds(FamilyCompactCodec.Header header,HashMap<String,String> options,
			RankingFeatures features){
		if(features!=RankingFeatures.COMBINED25){
			if(containsAny(options,new String[]{"scalarbounds","scalarboundssha80","scalarscale"})){
				throw new IllegalArgumentException("Scalar bounds/scale require rankingfeatures=combined25");
			}
			return null;
		}
		require(!options.containsKey("scalarbounds") && !options.containsKey("scalarboundssha80"),
			"Compact callable resources embed scalar bounds in the family header");
		final double[] min=new double[ConsensusScalars.SCALAR_COUNT],
			max=new double[ConsensusScalars.SCALAR_COUNT];
		for(int i=0;i<SCALAR_NAMES.length;i++){
			min[i]=Double.parseDouble(compactHeader(header,SCALAR_NAMES[i]+"_min"));
			max[i]=Double.parseDouble(compactHeader(header,SCALAR_NAMES[i]+"_max"));
		}
		return new ScalarBounds(min,max,Double.parseDouble(required(options,"scalarscale")));
	}

	private static FamilyReferenceCodec.Header compactHeader(FamilyCompactLoader.Loaded loaded,
			int k,int width,long seed,double scalarZ,FamilyAlignmentMetric metric){
		final boolean explicitCosine=hasUnavailableCosine(loaded.all);
		final String schema=metric.minimumPaired>0 ? explicitCosine ? FamilyReferenceCodec.COSINE_PAIRED_MONOMER_SCHEMA :
				FamilyReferenceCodec.PAIRED_MONOMER_SCHEMA :
			metric.scoring.same(FamilyAlignmentScoring.residue(ProteinSubstitutionMatrix.BLOSUM62)) ?
				explicitCosine ? FamilyReferenceCodec.COSINE_ALIGNMENT_MONOMER_SCHEMA :
					FamilyReferenceCodec.ALIGNMENT_MONOMER_SCHEMA :
				explicitCosine ? FamilyReferenceCodec.COSINE_MATRIX_MONOMER_SCHEMA :
					FamilyReferenceCodec.MATRIX_MONOMER_SCHEMA;
		return new FamilyReferenceCodec.Header(schema,k,width,seed,loaded.all.length,loaded.live.length,
			loaded.all.length-loaded.live.length,FamilyReferenceCodec.FORMULA_VERSION,
			FamilyReferenceCodec.SPECTRUM_ENCODING,scalarZ,metric);
	}

	private static char[][] embeddedRows(FamilyReference[] families,int width){
		require(families!=null,"Compact embedded rows require a live family roster");
		final char[][] rows=new char[families.length][];
		for(int i=0; i<families.length; i++){
			final FamilyReference family=families[i];
			require(family!=null && family.members>0 && family.ddl!=null && family.ddl.length==width,
				"Every compact live family must carry one embedded DDL row");
			rows[i]=family.ddl;
		}
		return rows;
	}

	private static int compactInt(FamilyCompactCodec.Header header,String key){
		return Math.toIntExact(compactLong(header,key));
	}

	private static long compactLong(FamilyCompactCodec.Header header,String key){
		final String value=compactHeader(header,key);
		long x=0;
		for(int i=0; i<value.length(); i++){
			final int digit=value.charAt(i)-'0';
			if(digit<0 || digit>9 || x>(Long.MAX_VALUE-digit)/10){
				throw new IllegalArgumentException("Compact header "+key+" must be a nonnegative integer");
			}
			x=x*10+digit;
		}
		return x;
	}

	private static boolean compactBoolean(FamilyCompactCodec.Header header,String key){
		final String value=compactHeader(header,key);
		if("true".equals(value)){return true;}
		if("false".equals(value)){return false;}
		throw new IllegalArgumentException("Compact header "+key+" must be true or false");
	}

	private static String compactHeader(FamilyCompactCodec.Header header,String key){
		final String value=header.get(key);
		if(value==null || value.length()==0){throw new IllegalArgumentException("Compact header missing "+key);}
		return value;
	}

	/** Match modal rows to the physical reference roster before making the live index view. */
	private static char[][] preparedRows(FamilyReferenceLoader.Loaded loaded, FamilyMemberPreparation.Structural[] prepared,
			ProteinKmerGeometry geometry, ProteinPositionMode mode, int partitions, int overlap,
			DDLPentamerBlacklist blacklist,boolean directBlacklist,boolean requireConsensusSuppressed){
		require(prepared!=null && prepared.length==loaded.all.length,
			"Prepared profiles must cover the complete physical roster");
		final char[][] rows=new char[loaded.live.length][];
		final String blacklistPin=blacklist==null ? "none" : blacklist.sha80();
		char[] consensusScratch=null;
		int live=0;
		for(int i=0; i<prepared.length; i++){
			final FamilyMemberPreparation.Structural p=prepared[i];
			final FamilyReference f=loaded.all[i];
			require(p!=null && p.rank==f.rank && p.id.equals(f.id) && p.members==f.members &&
				p.residues==f.residues && p.validWords==f.validWords,
				"Prepared modal profile identity/census differs from its reference at ordinal "+i);
			p.verifyBlacklist(blacklist,directBlacklist);
			require(p.width==loaded.header.width && p.geometry.equals(geometry.profileGeometryName()) &&
				p.positionMode==mode && p.blacklistSha80.equals(blacklistPin) &&
				(!mode.positional() || p.partitions==partitions && p.overlap==overlap),
				"Prepared modal profile width or geometry differs from the deployed query policy: "+p.id);
			if(p.members>0){
				require(p.plain!=null && p.plain.length==p.width && p.positional!=null &&
					p.positional.length==p.width && live<rows.length,
					"Every live prepared family needs both complete modal rows at the declared width: "+p.id);
				require(!requireConsensusSuppressed || p.consensusSuppressed,
					"Overlay MAX needs consensus-suppressed prepared member profiles: "+p.id);
				if(p.consensusSuppressed){
					if(consensusScratch==null){consensusScratch=new char[loaded.header.width];}
					p.verifyConsensusBinding(f,geometry,mode,partitions,overlap,consensusScratch);
				}
				rows[live++]=p.positional;
			}
		}
		require(live==rows.length, "Resident modal rows must match the validated live reference census");
		return rows;
	}

	private static ProteinKmerGeometry geometry(HashMap<String,String> options,int k){
		return geometry(options,k,0,0);
	}
	private static ProteinKmerGeometry geometry(HashMap<String,String> options,int k,int borderMinAa,int borderDivisorAa){
		if(options.containsKey("aabits") && options.containsKey("aapartition")){
			throw new IllegalArgumentException("Use either aabits or aapartition, not both");
		}
		return ProteinKmerGeometry.forSketch(k, options.containsKey("aabits") ?
			options.get("aabits") : options.get("aapartition"),borderMinAa,borderDivisorAa)
			.withKeyBits(options.containsKey("keybits") ? integer(options,"keybits") : 16);
	}

	/** Preserve legacy defaults while rejecting an explicit boolean that contradicts the stored mode. */
	private static ProteinPositionMode positionMode(HashMap<String,String> options,boolean positionalDefault){
		return ProteinPositionMode.resolve(options.get("positionmode"),null,
			options.containsKey("positional") ? Boolean.valueOf(optionalBoolean(options,"positional",false)) : null,
			positionalDefault ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN);
	}

	/** Evaluation-only interpolation/extrapolation of the original acceptance margin, in double precision. */
	public static double evaluationGate(float memberLower,float upper,float floor,double scale){
		require(Float.isFinite(memberLower) && Float.isFinite(upper) && Float.isFinite(floor) && upper>=memberLower,
			"Evaluation margins need finite gates with upper at least member lower");
		require(Double.isFinite(scale) && scale>=0,"Evaluation margin scale must be finite and nonnegative");
		final float current=Math.max(upper,floor);
		if(scale==1){return current;}
		final double base=Math.max(memberLower,floor),gate=base+scale*((double)current-base);
		require(Double.isFinite(gate),"Scaled evaluation threshold overflowed; use a smaller margin scale");
		return gate;
	}

	public static double memberMultiplierGate(float memberLower,float floor,double multiplier){
		require(Float.isFinite(memberLower) && Float.isFinite(floor),
			"Member-multiplier gates need finite stored lowers and runtime floors");
		require(Double.isFinite(multiplier) && multiplier>=0,"Member cutoff multiplier must be finite and nonnegative");
		final double member=memberLower*multiplier,gate=Math.max(floor,member);
		require(Double.isFinite(gate),"Member cutoff multiplier overflowed; use a smaller multiplier");
		return gate;
	}

	/** Lower-bound override is a search view only; the frozen family gates remain immutable. */
	private static float effectiveIdentityLower(FamilyReference family,float floor,float reduction){
		final float lower=Math.min(family.identityLower,Math.max(family.identityLower-reduction,floor));
		assert(Float.isFinite(lower) && lower>=0 && lower<=100) : "Identity lower reduction must clamp to a valid percent";
		return lower;
	}

	/** Converted evaluation lowers are detached from the immutable monomer references. */
	private static float effectiveIdentityLower(FamilyReference family,int ordinal,float floor,float reduction,
			EvaluationMargins margins){
		return margins!=null && (margins.scaledPodsum || margins.negativePercentile) ? margins.identityLower[ordinal] :
			effectiveIdentityLower(family,floor,reduction);
	}

	/** Immutable observed maxima bound to one loaded roster and its calibrated scorer.
	 * Raw evidence is accompanied by its complete reference payload: family names alone
	 * cannot bind a different construction. NA means unobserved, never a measured zero.
	 */
	public static final class IdentityMaxima{
		private IdentityMaxima(LoadedClassifier parent,double[] values,DDLFamilySearch.StructuralInputs inputs_){
			families=parent.config.families;metric=parent.config.alignmentMetric;
			maximum=values;inputs=inputs_;int count=0;
			for(double value:values){if(!Double.isNaN(value)){count++;}}
			observed=count;
		}
		/** Read existing strict-shortlist-union evidence without generating or rescoring negatives. */
		public static IdentityMaxima load(LoadedClassifier parent,Path raw,Path references,Path binding,int threads)throws Exception{
			require(parent!=null && raw!=null && references!=null && binding!=null && threads>0,
				"Identity maxima need the original loaded parent, raw evidence, references and population binding");
			require(parent.config.alignmentMetric.same(parent.header.alignmentMetric),
				"Observed identities cannot be transferred to an uncalibrated scoring view");
			final DDLFamilySearch.StructuralInputs inputs=new DDLFamilySearch.StructuralInputs();
			inputs.track(raw);inputs.track(references);inputs.track(binding);
			verifyBinding(binding,raw,references,parent,inputs);
			final FamilyReferenceLoader.Loaded source=FamilyReferenceLoader.loadMetricBound(
				references.toString(),threads,parent.all.length);
			require(source.header.alignmentMetric.same(parent.header.alignmentMetric) &&
				source.header.k==parent.header.k && source.header.width==parent.header.width &&
				source.header.seed==parent.header.seed && source.all.length==parent.all.length &&
				source.live.length==parent.familyCount(),
				"Maximum evidence must use the original roster geometry and complete alignment/scorer binding");
			for(int i=0;i<source.all.length;i++){
				final FamilyReference a=parent.all[i],b=source.all[i];
				require(a.rank==b.rank && a.id.equals(b.id) && a.members==b.members && a.residues==b.residues &&
					a.validWords==b.validWords && Arrays.equals(a.consensusRaw,b.consensusRaw) &&
					a.identityLower==b.identityLower && a.blosumLower==b.blosumLower &&
					a.alignmentCalibration==b.alignmentCalibration,
					"Maximum evidence construction, consensus or member calibration differs at physical ordinal "+i);
			}
			final double[] values=readRaw(raw,parent);
			inputs.verify();return new IdentityMaxima(parent,values,inputs);
		}
		/** Small reviewed terminal binding; metadata checks do not claim cryptographic identity.
		 * Each file/panel row is kind,name,path,bytes,mtime_ns,queries. Four file rows
		 * name raw,references,preparation,negativepanels; four panel rows name PANELS.
		 */
		private static void verifyBinding(Path binding,Path raw,Path references,LoadedClassifier parent,
				DDLFamilySearch.StructuralInputs inputs)throws Exception{
			final String[] roles={"raw","references","preparation","negativepanels"};
			final Path[] files=new Path[4],panels=new Path[PANELS.length];
			final ByteFile in=ByteFile.makeByteFile(binding.toString(),false);
			final LineParser1 lp=new LineParser1('\t');
			try{
				header(in,"#family_identity_maximum_binding\t1");
				header(in,"kind\tname\tpath\tbytes\tmtime_ns\tqueries");
				for(byte[] line=in.nextLine();line!=null;line=in.nextLine()){
					lp.set(line);require(lp.terms()==6,"Maximum binding rows require six fields");
					final boolean panel=lp.termEquals("panel",0);
					require(panel || lp.termEquals("file",0),"Unknown maximum-binding row kind");
					final int ordinal=column(panel ? PANELS : roles,lp.parseString(1));
					final Path path=Paths.get(lp.parseString(2));
					require(path.isAbsolute() && path.normalize().equals(path),"Maximum binding requires normalized absolute paths");
					final Path[] target=panel ? panels : files;
					require(target[ordinal]==null,"Duplicate maximum binding role: "+lp.parseString(1));target[ordinal]=path;
					inputs.track(path);
					final java.nio.file.attribute.BasicFileAttributes a=Files.readAttributes(path,
						java.nio.file.attribute.BasicFileAttributes.class,java.nio.file.LinkOption.NOFOLLOW_LINKS);
					require(a.isRegularFile() && a.size()>0 && a.size()==lp.parseLong(3) &&
						a.lastModifiedTime().to(java.util.concurrent.TimeUnit.NANOSECONDS)==lp.parseLong(4),
						"Maximum evidence metadata differs from the reviewed binding: "+path);
					require(panel ? lp.parseLong(5)==10000000 : lp.termEquals("NA",5),
						"Maximum population binding requires ten million per fitting panel and NA for files");
				}
			}finally{require(!in.close(),"Maximum population binding reader failed");}
			for(Path file:files){require(file!=null,"Maximum binding is missing a required file");}
			for(Path panel:panels){require(panel!=null,"Maximum binding is missing a fitting subtype");}
			for(int p=0;p<panels.length;p++){
				for(int q=0;q<p;q++){require(!panels[p].equals(panels[q]),"Fitting subtypes require distinct bound panel files");}
			}
			require(files[0].equals(raw) && files[1].equals(references),"Maximum input paths differ from their reviewed binding");
			final HashMap<String,String> recipe=new HashMap<String,String>();
			final ByteFile config=ByteFile.makeByteFile(files[2].toString(),false);
			try{
				for(byte[] line=config.nextLine();line!=null;line=config.nextLine()){
					if(line.length==0 || line[0]=='#'){continue;}
					final String[] pair=Parse.splitOnFirst(new String(line,StandardCharsets.UTF_8),'=');
					require(pair.length==2 && recipe.put(pair[0].toLowerCase(Locale.ROOT),pair[1])==null,
						"Maximum preparation recipe has malformed or duplicate controls");
				}
			}finally{require(!config.close(),"Maximum preparation recipe reader failed");}
			require("strict_shortlist_union".equals(recipe.get("negativeselection")) && "4".equals(recipe.get("fitminhits")) &&
				files[3].toString().equals(recipe.get("negativepanels")),
				"Maximum evidence must name the reviewed four-hit union and exact fitting-panel manifest");
			require(parent.alignmentModeName().equals(recipe.get("alignmentmode")) &&
				Integer.toString(parent.alignmentMinimumSpan()).equals(recipe.get("alignmentminspan")) &&
				Integer.toString(parent.alignmentMinimumPaired()).equals(recipe.getOrDefault("alignmentminpaired","0")),
				"Maximum preparation alignment policy differs from the original model");
			final FamilyAlignmentScoring scoring=parent.alignmentScoring();
			require(scoring.kind==FamilyAlignmentScoring.Kind.PODSUM ? scoring.binding().equals(recipe.get("scoringbinding")) :
				scoring.residueMatrix.name.equals(recipe.getOrDefault("matrix","blosum62")) &&
				(!recipe.containsKey("matrixbinding") || scoring.residueMatrix.binding().equals(recipe.get("matrixbinding"))),
				"Maximum preparation must name the same alignment scorer");
			final ByteFile manifest=ByteFile.makeByteFile(files[3].toString(),false);
			try{
				header(manifest,"panel\tpath\tsha80\tqueries");
				for(int p=0;p<PANELS.length;p++){
					final byte[] line=manifest.nextLine();require(line!=null,"Maximum fitting manifest is incomplete");lp.set(line);
					require(lp.terms()==4 && lp.termEquals(PANELS[p],0) && lp.termEquals(panels[p].toString(),1) && lp.parseLong(3)==10000000,
						"Maximum fitting manifest differs from the exact ordered ten-million panel binding");
				}
				require(manifest.nextLine()==null,"Maximum fitting manifest has extra panels");
			}finally{require(!manifest.close(),"Maximum fitting manifest reader failed");}
		}
		private static double[] readRaw(Path raw,LoadedClassifier parent){
			assert(parent!=null && parent.all.length>=parent.familyCount()) :
				"Raw evidence covers physical references before conversion to live-family ordinals";
			final double[] values=new double[parent.familyCount()];Arrays.fill(values,Double.NaN);
			final ByteFile in=ByteFile.makeByteFile(raw.toString(),false);
			final LineParser1 lp=new LineParser1('\t');
			Throwable failure=null;
			try{
				final byte[] first=in.nextLine();require(first!=null,"Empty identity maximum evidence");
				final String[] columns=new String(first,StandardCharsets.US_ASCII).split("\t",-1);
				for(int i=0;i<columns.length;i++){
					require(!columns[i].isEmpty(),"Empty raw evidence column");
					for(int j=0;j<i;j++){require(!columns[i].equals(columns[j]),"Duplicate raw evidence column: "+columns[i]);}
				}
				require(column(columns,"roster_rank")==0 && column(columns,"family_id")==1 && column(columns,"members")==2,
					"Raw identity evidence must begin with its ordered physical roster");
				final int lower=column(columns,"identity_lower"),upper=column(columns,"identity_upper"),
					mode=column(columns,"alignment_mode"),span=column(columns,"alignment_min_span");
				final structures.IntList familyMax=new structures.IntList(),shortlistMax=new structures.IntList(),
					familyCount=new structures.IntList(),shortlistCount=new structures.IntList();
				for(String name:columns){
					if(!name.endsWith("_family_identity_upper")){continue;}
					final String panel=name.substring(0,name.length()-"_family_identity_upper".length());
					familyMax.add(column(columns,name));shortlistMax.add(column(columns,panel+"_shortlist_identity_upper"));
					familyCount.add(column(columns,panel+"_eligible"));shortlistCount.add(column(columns,panel+"_shortlist_measured"));
				}
				require(familyMax.size==PANELS.length,"Identity maxima require exactly the four bound fitting panels");
				final int[] scanned=new int[PANELS.length];
				for(int p=0;p<PANELS.length;p++){
					require(familyMax.array[p]==column(columns,PANELS[p]+"_family_identity_upper"),
						"Maximum evidence subtypes must match the bound manifest order");
					scanned[p]=column(columns,PANELS[p]+"_scanned");
				}
				int physical=0,live=0;
				for(byte[] line=in.nextLine();line!=null;line=in.nextLine()){
					lp.set(line);require(physical<parent.all.length && lp.terms()==columns.length,
						"Raw maximum evidence has extra rows or a different field count");
					final FamilyReference f=parent.all[physical++];
					require(lp.parseInt(0)==f.rank && lp.termEquals(f.id,1) && lp.parseLong(2)==f.members,
						"Raw maximum evidence has missing, duplicate or reordered family: "+f.id);
					if(f.members==0){
						for(int i=3;i<columns.length;i++){require(lp.termEquals("NA",i),"Empty family must have only NA evidence: "+f.id);}
						continue;
					}
					require(lp.termEquals(parent.alignmentModeName(),mode) && lp.parseInt(span)==parent.alignmentMinimumSpan(),
						"Raw maximum alignment mode/span differs for "+f.id);
					if(f.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED){
						require(!lp.termEquals("NA",lower) && FamilyGateCodec.lower(identity(lp,lower))==f.identityLower,
							"Raw member identity lower differs from original calibration: "+f.id);
					}else{require(lp.termEquals("NA",lower),"Unavailable member calibration must retain NA: "+f.id);}
					double pooled=Double.NaN;
					for(int p=0;p<familyMax.size;p++){
						require(lp.parseLong(scanned[p])==10000000,"Maximum evidence did not scan the complete ten-million fitting panel");
						pooled=mergeMaximum(pooled,lp,familyMax.array[p],familyCount.array[p]);
						pooled=mergeMaximum(pooled,lp,shortlistMax.array[p],shortlistCount.array[p]);
					}
					require(Double.isNaN(pooled) ? lp.termEquals("NA",upper) :
						!lp.termEquals("NA",upper) && Double.compare(pooled,identity(lp,upper))==0,
						"Pooled identity maximum does not equal its measured family/shortlist union: "+f.id);
					values[live++]=pooled;
				}
				require(physical==parent.all.length && live==values.length,"Maximum evidence must cover every physical/live family");
			}catch(RuntimeException|Error e){failure=e;throw e;}
			finally{
				if(in.close()){
					final IllegalStateException e=new IllegalStateException("Identity maximum evidence reader failed: "+raw);
					if(failure==null){throw e;}failure.addSuppressed(e);
				}
			}
			return values;
		}
		private static int column(String[] columns,String name){
			for(int i=0;i<columns.length;i++){if(columns[i].equals(name)){return i;}}
			throw new IllegalArgumentException("Identity maximum evidence is missing column "+name);
		}
		private static double identity(LineParser1 lp,int column){
			// Parsing occurs once per family at load time, not in the scoring hot path.
			final double value=Double.parseDouble(lp.parseString(column));
			require(Double.isFinite(value) && value>=0 && value<=100,"Observed identity must be finite within0..100 percent");
			return value;
		}
		private static double mergeMaximum(double pooled,LineParser1 lp,int maximumColumn,int countColumn){
			final long count=lp.parseLong(countColumn);
			require(count>=0 && count<=10000000 && (count==0)==lp.termEquals("NA",maximumColumn),
				"An identity maximum exists exactly when that exposure measured at least one pair");
			if(count==0){return pooled;}
			final double value=identity(lp,maximumColumn);
			return Double.isNaN(pooled) ? value : Math.max(pooled,value);
		}
		public int observedFamilies(){return observed;}
		public void verify()throws java.io.IOException{inputs.verify();}
		/** A bound check only; it neither aligns nor counts accepted negative queries. */
		public int boundViolations(LoadedClassifier classifier){
			require(boundTo(classifier),"Maximum-bound audit requires the same roster and scorer");
			int count=0;
			for(int i=0;i<maximum.length;i++){
				if(!Double.isNaN(maximum[i]) && classifier.familyIdentityGateAt(i)<FamilyGateCodec.roundUpper(maximum[i])){count++;}
			}
			return count;
		}
		private boolean boundTo(LoadedClassifier classifier){
			return classifier!=null && classifier.config.families==families && classifier.config.alignmentMetric.same(metric);
		}
		private final FamilyReference[] families;
		private final FamilyAlignmentMetric metric;
		private final double[] maximum;
		private final int observed;
		private final DDLFamilySearch.StructuralInputs inputs;
		private static final String[] PANELS={"k5","shadow","reversed","shuffled"};
	}

	/** Immutable alternate thresholds; reference records and all ranking data remain unchanged. */
	private static final class EvaluationMargins{
		EvaluationMargins(SearchConfig config,double scale_){
			this(config,scale_,false);
		}
		EvaluationMargins(SearchConfig config,double value,boolean memberMultiplier_){
			negativePercentile=false;
			identityMaxima=null;identityGlobalOnly=false;
			scaledPodsum=false;identityScale=scoreScale=1;identityLower=null;
			scale=memberMultiplier_ ? 1 : value; memberMultiplier=memberMultiplier_ ? value : Double.NaN;
			memberMultiplierMode=memberMultiplier_;
			identity=new double[config.families.length];blosum=new double[identity.length];
			for(int i=0;i<identity.length;i++){
				final FamilyReference f=config.families[i];
				if(f.members==0){zeroMemberFamilies++;}
				if(f.alignmentCalibration!=FamilyReference.AlignmentCalibration.ENABLED){alignmentUnavailableFamilies++;}
				identity[i]=memberMultiplier_ ? memberMultiplierGate(f.identityLower,config.identityFloor,value) :
					evaluationGate(f.identityLower,f.identityUpper,config.identityFloor,scale);
				blosum[i]=memberMultiplier_ ? memberMultiplierGate(f.blosumLower,config.blosumFloor,value) :
					evaluationGate(f.blosumLower,f.blosumFinal,config.blosumFloor,scale);
				if(memberMultiplier_){
					identityFloorBinding+=binding(f.identityLower,config.identityFloor,value);
					blosumFloorBinding+=binding(f.blosumLower,config.blosumFloor,value);
				}
			}
		}
		/** Scale already effective parent gates, including its floors and retained margin, once. */
		EvaluationMargins(LoadedClassifier parent,double identityScale_,double scoreScale_){
			negativePercentile=false;
			identityMaxima=null;identityGlobalOnly=false;
			scaledPodsum=true;identityScale=identityScale_;scoreScale=scoreScale_;
			scale=parent.evaluationMarginScale();memberMultiplier=0;memberMultiplierMode=false;
			identity=new double[parent.familyCount()];blosum=new double[identity.length];
			identityLower=new float[identity.length];
			for(int i=0;i<identity.length;i++){
				identity[i]=parent.familyIdentityGateAt(i)*identityScale;
				blosum[i]=parent.familyBlosumGateAt(i)*scoreScale;
				identityLower[i]=FamilyGateCodec.lower(parent.familyEffectiveIdentityLowerAt(i)*identityScale);
				require(Double.isFinite(identity[i]) && Double.isFinite(blosum[i]) && identity[i]>=identityLower[i],
					"Scaled evaluation gates must remain finite and preserve upper/lower ordering at family "+i);
			}
		}
		/** Terminal identity-only overlay on the already selected original margin. */
		EvaluationMargins(LoadedClassifier parent,IdentityMaxima maxima,double buffer,double minimum){
			negativePercentile=false;
			identityMaxima=maxima;identityGlobalOnly=false;scaledPodsum=false;identityScale=scoreScale=1;identityLower=null;
			scale=parent.evaluationMarginScale();memberMultiplier=Double.NaN;memberMultiplierMode=false;
			identity=new double[parent.familyCount()];blosum=new double[identity.length];
			for(int i=0;i<identity.length;i++){
				final double old=parent.familyIdentityGateAt(i),maximum=maxima.maximum[i];
				identity[i]=Math.max(old,minimum);
				if(!Double.isNaN(maximum)){identity[i]=Math.max(identity[i],FamilyGateCodec.roundUpper(maximum+buffer));}
				blosum[i]=parent.familyBlosumGateAt(i);
				assert(identity[i]>=old && identity[i]>=minimum) :
					"Identity overlays can only raise the original after-margin gate and must retain the global minimum";
			}
		}
		/** Separate baseline bypasses only the identity upper, never the lower or score gate. */
		EvaluationMargins(LoadedClassifier parent,double minimum){
			negativePercentile=false;
			identityMaxima=null;identityGlobalOnly=true;scaledPodsum=false;identityScale=scoreScale=1;identityLower=null;
			scale=parent.evaluationMarginScale();memberMultiplier=Double.NaN;memberMultiplierMode=false;
			identity=new double[parent.familyCount()];blosum=new double[identity.length];
			Arrays.fill(identity,minimum);
			for(int i=0;i<identity.length;i++){blosum[i]=parent.familyBlosumGateAt(i);}
		}
		/** Detached two-metric gates; the global lower also removes the old score-route veto. */
		EvaluationMargins(LoadedClassifier parent,float lower,float[] identity_,float[] score_){
			this(parent,lower,null,identity_,score_);
		}
		/** Buffered member starts replace the old identity precheck family by family. */
		EvaluationMargins(LoadedClassifier parent,float lower,float[] starts,float[] identity_,float[] score_){
			negativePercentile=true;identityMaxima=null;identityGlobalOnly=false;scaledPodsum=false;
			identityScale=scoreScale=scale=1;memberMultiplier=0;memberMultiplierMode=false;
			require(Float.isFinite(lower) && lower>=0 && lower<=100 && identity_!=null && score_!=null &&
				identity_.length==parent.familyCount() && score_.length==identity_.length,
				"Negative-percentile gates require one ordered pair per live family and a global lower within0..100 percent");
			identity=new double[identity_.length];blosum=new double[identity.length];
			require(starts==null || starts.length==identity.length,"Buffered identity starts must cover the live roster");
			identityLower=starts==null ? new float[identity.length] : starts.clone();
			if(starts==null){Arrays.fill(identityLower,lower);}
			for(int i=0;i<identity.length;i++){
				require(Float.isFinite(identityLower[i]) && identityLower[i]>=lower && identityLower[i]<=100 &&
					Float.isFinite(identity_[i]) && identity_[i]>=identityLower[i] &&
					Float.isFinite(score_[i]) && score_[i]>=0,
					"Negative-percentile gates must be finite, identity>=global lower and score>=0 at live ordinal "+i);
				identity[i]=identity_[i];blosum[i]=score_[i];
				if(!parent.familyAlignmentEnabledAt(i)){alignmentUnavailableFamilies++;}
			}
		}
		private static int binding(float lower,float floor,double multiplier){
			final double member=lower*multiplier;
			return Double.compare(floor,member)>=0 ? 1 : 0;
		}
		final double scale,memberMultiplier;
		final double[] identity,blosum;
		final boolean memberMultiplierMode;
		final boolean scaledPodsum;
		final double identityScale,scoreScale;
		final float[] identityLower;
		final IdentityMaxima identityMaxima;
		final boolean identityGlobalOnly;
		final boolean negativePercentile;
		int identityFloorBinding,blosumFloorBinding,zeroMemberFamilies,alignmentUnavailableFamilies;
	}

	public static final class LoadedClassifier{
		LoadedClassifier(SearchConfig config_,FamilyReferenceCodec.Header header_,FamilyReference[] all_){
			this(config_,header_,all_,new Object());
		}
		private LoadedClassifier(SearchConfig config_,FamilyReferenceCodec.Header header_,FamilyReference[] all_,Object lineage_){
			preparationLineage=lineage_;
			require(config_!=null && header_!=null && all_!=null,"Callable classifier requires a loaded reference package");
			config_.alignmentMetric.scoring.requireAlignmentIdentity();
			header_.alignmentMetric.scoring.requireAlignmentIdentity();
			require(config_.width==header_.width && config_.k==header_.k && config_.seed==header_.seed,
				"Callable query geometry must agree with the reference header before workers allocate their sketches");
			require(all_.length==header_.totalFamilies && config_.families.length==header_.liveFamilies,
				"Callable live and physical family counts must match the reference header");
			config=config_; header=header_; all=all_;
			liveToPhysical=liveToPhysical(config.families,all);
		}
		/** Only actual calibration updates inherit this constant-size lineage capability. */
		boolean samePreparation(LoadedClassifier parent){return parent!=null && preparationLineage==parent.preparationLineage;}
		private final Object preparationLineage;
		/** Immutable loaded package; callers may create one worker per consuming thread. */
		public Worker newWorker(){return new Worker(config);}
		/** Caller-only evidence on the unchanged pinned alignment path. */
		public Worker newWorker(FamilyMatchInformation.Binding information){
			if(information!=null){requireMatchInformation();}
			return new Worker(config,false,information);
		}
		public void requireMatchInformation(){
			require(hasAlignmentOnlyAcceptance() && !config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY) &&
				!config.union && !config.candidateOnly,
				"Information bonuses require pinned alignment-only classification; shortcuts and legacy/provider "+
					"metrics cannot supply exact residue evidence");
		}
		/** Opt-in timed worker for benchmark diagnostics; scientific scoring stays identical. */
		public Worker newWorker(boolean stageCpu){return new Worker(config,stageCpu);}
		/** Opt-in retained pre-X/Y diagnostics for ordinary shared assignment panel capture. */
		public Worker newWorker(boolean stageCpu,boolean retainPreXy){
			return new Worker(config,stageCpu,null,retainPreXy);
		}
		public int familyCount(){return config.families.length;}
		/** Lazily identifies this decoded model and live numbering, independently of caller policy.
		 * Output-disabled callers never invoke this method and pay no hashing cost. Compute at
		 * package load, not in workers or GFF writers. Derived margin views have identical tokens;
		 * calibration updates carry new physical records and receive their own identity.
		 */
		public synchronized FamilyReferenceSnapshot familySnapshot(){
			if(familySnapshot==null){
				familySnapshot=FamilyReferenceSnapshot.fromReferences(header, all, liveToPhysical);
			}
			return familySnapshot;
		}
		/** Read-only statistics from this classifier's actual live-family index. */
		public DDLFamilySearch.Index.PostingStatistics postingStatistics(){return config.index.postingStatistics();}
		/** Roster metadata uses live-family ordinals; original ranks may contain empty-model gaps. */
		public int familyRankAt(int ordinal){return config.families[ordinal].rank;}
		public String familyIdAt(int ordinal){return config.families[ordinal].id;}
		public long familyMembersAt(int ordinal){return config.families[ordinal].members;}
		/** Immutable consensus sequence for diagnostics that remeasure the deployed ranked window. */
		public ProteinSequence familyConsensusAt(int ordinal){return config.families[ordinal].consensus;}
		/** True only when identity/BLOSUM gates are calibrated for this live family. */
		public boolean familyAlignmentEnabledAt(int ordinal){
			return config.families[ordinal].alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED;
		}
		/** Effective strict identity-acceptance gate after global floors and margin scaling. */
		public double familyIdentityGateAt(int ordinal){
			require(config.fixedOrdinaryPolicy==null,"Fixed ordinary policy has no strict identity-upper acceptance gate");
			return config.margins==null ? Math.max(config.families[ordinal].identityUpper,config.identityFloor) :
				config.margins.identity[ordinal];
		}
		/** Effective strict BLOSUM-acceptance gate after global floors and margin scaling. */
		public double familyBlosumGateAt(int ordinal){
			require(config.fixedOrdinaryPolicy==null,"Read fixed ordinary policy and its explicit comparison rule, not a fitted strict gate");
			return config.margins==null ? Math.max(config.families[ordinal].blosumFinal,config.blosumFloor) :
				config.margins.blosum[ordinal];
		}
		/** Effective inclusive lower gate used before the BLOSUM route. */
		public float familyEffectiveIdentityLowerAt(int ordinal){
			require(config.fixedOrdinaryPolicy==null,"Read the explicit fixed ordinary identity lower without fitted-floor reinterpretation");
			return effectiveIdentityLower(config.families[ordinal],ordinal,config.identityFloor,
				config.identityLowerReduction,config.margins);
		}
		/** Pinned alignment mode and span of the loaded package. */
		public String alignmentModeName(){return config.alignmentMetric.name();}
		public int alignmentMinimumSpan(){return config.alignmentMetric.minimumSpan;}
		public int alignmentMinimumPaired(){return config.alignmentMetric.minimumPaired;}
		/** True when workers can reuse FamilyAssignment's exhaustive strict-shortlist diagnostics. */
		public boolean sharedAssignment(){return config.sharedAssignment;}
		/** Effective score identity used by every worker; diagnostic swaps retain separate calibrated gates. */
		public ProteinSubstitutionMatrix alignmentMatrix(){return config.alignmentMetric.matrix;}
		/** Original score identity retained by the immutable reference/calibration header. */
		public ProteinSubstitutionMatrix calibrationMatrix(){return header.alignmentMetric.matrix;}
		/** Original calibration and effective scoring remain separately identifiable. */
		public FamilyAlignmentScoring alignmentScoring(){return config.alignmentMetric.scoring;}
		public FamilyAlignmentScoring calibrationScoring(){return header.alignmentMetric.scoring;}
		public boolean usesScaledPodsumEvaluation(){return config.margins!=null && config.margins.scaledPodsum;}
		public boolean usesIdentityEffectiveFloors(){return config.margins!=null && config.margins.identityMaxima!=null;}
		public boolean usesIdentityGlobalMinimumOnly(){return config.margins!=null && config.margins.identityGlobalOnly;}
		/** True only for the explicitly bound two-metric replacement; absent sidecars retain the old path. */
		public boolean usesNegativePercentileGates(){return config.margins!=null && config.margins.negativePercentile;}
		/** Evaluation-only HEADS overlap. The validated parent roster, shortlist and
		 * fitted gates remain identical; only terminal-gap geometry changes. This is
		 * deliberately separate from loading, calibration and caller defaults.
		 */
		public LoadedClassifier withHeadFreeEndEvaluation(){
			require(config.sharedAssignment && hasAlignmentOnlyAcceptance() &&
				config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_LEFT_TRIM_RIGHT_ALIGNED_QUERY &&
				config.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM &&
				config.alignmentMetric.same(header.alignmentMetric),
				"Free-end evaluation requires the unchanged left-pinned PODSUM HEADS parent and shared assignment");
			require(config.heuristicRanking!=null && config.heuristicRanking.minQueryLength()==100 &&
				config.heuristicRanking.maxQueryLength()==100 && config.lengthPolicy==null &&
				!config.union && !config.candidateOnly,
				"This free-end experiment retains exact100 HEADS, fixed gates and ordinary family search");
			final FamilyAlignmentMetric metric=new FamilyAlignmentMetric(
				FamilyAlignmentMetric.Mode.FREE_END_OVERHANG_ALIGNED_QUERY,
				config.alignmentMetric.minimumSpan, config.alignmentMetric.scoring, config.alignmentMetric.minimumPaired);
			return new LoadedClassifier(new SearchConfig(config, metric, true), header, all);
		}
		/** The package reader validates evidence/roster binding before calling this terminal boundary.
		 * Arrays are copied; unavailable families, raw-score rules and candidate policy stay unchanged.
		 */
		LoadedClassifier withNegativePercentileGates(float lower,float[] identity,float[] score){
			return withNegativePercentileGates(lower,null,identity,score,null);
		}
		/** Uses the same terminal boundary with an explicitly bound per-family recruitment precheck. */
		LoadedClassifier withNegativePercentileGates(float lower,float[] starts,float[] identity,float[] score){
			return withNegativePercentileGates(lower,starts,identity,score,null);
		}
		/** Uses the same terminal boundary plus optional base/M90 comparison gates. */
		LoadedClassifier withNegativePercentileGates(float lower,float[] starts,float[] identity,float[] score,
				AlignmentGateComparison comparison){
			require(config.margins==null && hasAlignmentOnlyAcceptance() &&
				config.alignmentMetric.same(header.alignmentMetric) && config.lengthPolicy==null &&
				config.hitFloors==null && config.familyAdmission==null && !config.lengthScaledShortAdmission &&
				config.lengthRanking==null && config.inverseRarityRanking==null && config.memberScalarMeans==null &&
				config.identityLowerReduction==0 && !config.floorAudit && !config.union && !config.candidateOnly &&
				config.truth==null,
				"Negative-percentile replacement requires the original calibrated alignment-only parent without gate/admission overrides");
			final SearchConfig derived=new SearchConfig(config,config.families,
				new EvaluationMargins(this,lower,starts,identity,score));
			derived.gateComparison=comparison;
			return new LoadedClassifier(derived,header,all);
		}
		/** Borrowed immutable records for the package-local evidence reader, in physical order. */
		FamilyReference[] percentileReferences(){return all.clone();}
		/** Apply last, after selecting the original margin. All subsequent policy copies fail closed. */
		public LoadedClassifier withIdentityEffectiveFloors(IdentityMaxima maxima,double buffer,double minimum){
			require(maxima!=null && maxima.boundTo(this),"Effective identity floors require a matching original classifier");
			require(Double.isFinite(buffer) && buffer>=0 && Double.isFinite(minimum) && minimum>=0 && minimum<=100,
				"Identity floor buffer is nonnegative and finite; minimum must be within0..100 percent");
			requireIdentityEvaluationParent();
			final LoadedClassifier result=new LoadedClassifier(new SearchConfig(config,config.families,
				new EvaluationMargins(this,maxima,buffer,minimum)),header,all);
			require(maxima.boundViolations(result)==0,"Effective identity floor failed its retained maximum-bound check");
			return result;
		}
		/** Explicit baseline: identity upper equals minimum; original after-margin score and lower stay intact. */
		public LoadedClassifier withIdentityGlobalMinimumOnly(double minimum){
			require(Double.isFinite(minimum) && minimum>=0 && minimum<=100,"Global-only identity minimum must be within0..100 percent");
			requireIdentityEvaluationParent();
			return new LoadedClassifier(new SearchConfig(config,config.families,new EvaluationMargins(this,minimum)),header,all);
		}
		private void requireIdentityEvaluationParent(){
			require(!usesIdentityEffectiveFloors() && !usesIdentityGlobalMinimumOnly() &&
				!usesScaledPodsumEvaluation() && !evaluationMemberMultiplierMode(),
				"Combined maxima and global-only identity evaluation are mutually exclusive terminal views");
			require(hasAlignmentOnlyAcceptance() && config.alignmentMetric.same(header.alignmentMetric) &&
				config.lengthPolicy==null && config.hitFloors==null && config.familyAdmission==null && config.sumAdmission==null &&
				!config.lengthScaledShortAdmission && config.lengthRanking==null && config.inverseRarityRanking==null &&
				config.memberScalarMeans==null && config.familyGcPenalty==null && config.identityLowerReduction==0 &&
				!config.floorAudit && !config.union && !config.candidateOnly && config.truth==null,
				"Identity maximum evaluation preserves ordinary calibrated scoring and admission without competing experimental views");
		}

		/** Evaluation-only conversion of a validated residue parent; no calibration or reference rewrite.
		 * Apply the parent's dimensionless margin first. All effective identity gates and
		 * normalized-score acceptance gates are then multiplied exactly once. The inclusive
		 * lower remains float32 and rounds downward once, matching the lower-gate codec.
		 */
		public LoadedClassifier withScaledPodsumEvaluation(final FamilyAlignmentScoring scoring,
				final double identityScale,final double scoreScale){
			require(!usesScaledPodsumEvaluation() && config.alignmentMetric.same(header.alignmentMetric) &&
				header.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20,
				"Scaled PODSUM evaluation requires the unchanged validated residue parent, never a second conversion");
			require(scoring!=null && scoring.kind==FamilyAlignmentScoring.Kind.PODSUM &&
				(scoring.dimerMatrix.alphabetSize==400 && !scoring.dimerMatrix.reduced() ||
					scoring.dimerMatrix.alphabetSize==200 && scoring.dimerMatrix.reduced()) && scoring.gap==32 &&
				scoring.identityUnit==FamilyAlignmentScoring.alignmentIdentity(scoring.dimerMatrix) &&
				scoring.spanUnit==FamilyAlignmentScoring.SpanUnit.RESIDUE_BOUNDING_INTERVAL &&
				scoring.ambiguityPolicy==FamilyAlignmentScoring.AmbiguityPolicy.FAIL_INVALID_SYMBOL,
				"Scaled PODSUM evaluation requires explicit Full400 or reduced200 scores, alignment-alphabet identity, gap32 and residue bounds");
			require(Double.isFinite(identityScale) && identityScale>0 && identityScale<=1 &&
				Double.isFinite(scoreScale) && scoreScale>0 && scoreScale<=1,
				"Evaluation conversion factors must be finite in (0,1]");
			require(hasAlignmentOnlyAcceptance() && !evaluationMemberMultiplierMode() &&
				config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY &&
				config.lengthPolicy==null && config.hitFloors==null && config.familyAdmission==null && config.sumAdmission==null &&
				!config.lengthScaledShortAdmission && config.lengthRanking==null && config.inverseRarityRanking==null &&
				config.memberScalarMeans==null && config.familyGcPenalty==null && !config.floorAudit &&
				!config.union && !config.candidateOnly && config.truth==null,
				"Scaled PODSUM evaluation preserves ordinary fixed admission/ranking without competing experimental views");
			final FamilyAlignmentMetric metric=new FamilyAlignmentMetric(config.alignmentMetric.mode,
				config.alignmentMetric.minimumSpan,scoring,config.alignmentMetric.minimumPaired);
			final EvaluationMargins converted=new EvaluationMargins(this,identityScale,scoreScale);
			return new LoadedClassifier(new SearchConfig(new SearchConfig(config,metric),config.families,converted),header,all);
		}
		/** Explicit diagnostic swap after ordinary package validation; never rewrites empirical gates.
		 * Fresh workers rebuild their scorer and selected-matrix normalization scratch.
		 * Only explicitly released band/blend names are admitted; the original
		 * matrix is also allowed as an exact-parity control. No fitted gate is changed.
		 */
		public LoadedClassifier withUncalibratedMatrix(final ProteinSubstitutionMatrix matrix){
			require(matrix!=null && header.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20 &&
					"pairwise40".equals(header.alignmentMetric.matrix.name),
				"Uncalibrated matrix comparison requires the original pairwise40 reference binding");
			require(config.alignmentMetric.same(header.alignmentMetric),
				"Apply a diagnostic matrix once to the original validated alignment metric");
			require(matrix.same(header.alignmentMetric.matrix) || "pairwise30to50".equals(matrix.name) ||
				"blend25".equals(matrix.name) || "blend50".equals(matrix.name) || "blend75".equals(matrix.name) ||
				"pairwise25to40".equals(matrix.name) || "pairwise30to40".equals(matrix.name) ||
				"pairwise35".equals(matrix.name) || "pairwise25to45".equals(matrix.name),
				"Only released uncalibrated band/blend matrices or exact original-matrix parity are supported");
			require(matrix.scale==header.alignmentMetric.matrix.scale &&
				matrix.linearGap==header.alignmentMetric.matrix.linearGap,
				"Uncalibrated swap must preserve the frozen caller formula's score and gap units");
			require(hasAlignmentOnlyAcceptance() &&
				config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY &&
				config.lengthPolicy==null && config.hitFloors==null && config.familyAdmission==null && config.sumAdmission==null &&
				!config.lengthScaledShortAdmission &&
				!config.union && !config.candidateOnly,
				"Matrix diagnostic preserves fixed admission and pinned alignment; fitted/union/length-policy "+
					"variants are outside this comparison");
			if(matrix.same(config.alignmentMetric.matrix)){return this;}
			final FamilyAlignmentMetric metric=new FamilyAlignmentMetric(config.alignmentMetric.mode,
				config.alignmentMetric.minimumSpan,matrix,config.alignmentMetric.minimumPaired);
			return new LoadedClassifier(new SearchConfig(config,metric),header,all);
		}
		/** Exact amino-acid geometry and effective accepted margin loaded for this view. */
		public String geometryName(){return config.geometry.name();}
		public double evaluationMarginScale(){return config.margins==null ? 1 : config.margins.scale;}
		public boolean evaluationMemberMultiplierMode(){return config.margins!=null && config.margins.memberMultiplierMode;}
		/** Returns the active multiplier; callers must check the mode before requesting this quantity. */
		public double evaluationMemberMultiplier(){
			assert(evaluationMemberMultiplierMode()) :
				"Member multiplier is meaningless when its mode is off; check evaluationMemberMultiplierMode() before access";
			return evaluationMemberMultiplierMode() ? config.margins.memberMultiplier : Double.NaN;
		}
		public int memberMultiplierIdentityFloorBindings(){
			return evaluationMemberMultiplierMode() ? config.margins.identityFloorBinding : 0;
		}
		public int memberMultiplierBlosumFloorBindings(){
			return evaluationMemberMultiplierMode() ? config.margins.blosumFloorBinding : 0;
		}
		public int memberMultiplierZeroMemberFamilies(){
			return evaluationMemberMultiplierMode() ? config.margins.zeroMemberFamilies : 0;
		}
		public int memberMultiplierAlignmentUnavailableFamilies(){
			return evaluationMemberMultiplierMode() ? config.margins.alignmentUnavailableFamilies : 0;
		}
		/** Exact immutable raw-word filter used by query sketching; null means unfiltered. */
		public DDLPentamerBlacklist blacklist(){return config.blacklist;}
		/** Compare actual indexed registers without exposing mutable index storage. */
		public boolean matchesProfiles(char[][] rows){return config.index.matchesProfiles(rows);}
		/** Experimental profile/filter view with frozen references, alignment gates and
		 * ranking metadata. Rows must have been generated using this exact immutable
		 * raw-word filter and the parent's geometry; register bytes alone cannot prove
		 * that provenance. IDs/ranks bind every row to the live roster. Input rows are
		 * copied before parallel index construction and are not retained afterward. */
		public LoadedClassifier withReplacementProfiles(String[] ids,int[] ranks,char[][] rows,
				DDLPentamerBlacklist filter,int threads){
			require(ids!=null && ranks!=null && rows!=null && threads>0 &&
				ids.length==config.families.length && ranks.length==ids.length && rows.length==ids.length,
				"Replacement profiles require one named/ranked row per live family and positive workers");
			require(!config.index.usesPruning() && !config.index.usesDirectCompletion() &&
				config.lengthRanking==null && config.hitFloors==null && config.familyAdmission==null && config.sumAdmission==null &&
				config.lengthPolicy==null && !config.lengthScaledShortAdmission && config.memberScalarMeans==null &&
				config.consensusIndex==null && config.overlayIndex==null &&
				config.inverseRarityRanking==null && !config.union &&
				config.truth==null && !config.candidateOnly,
				"Profile-only comparison preserves ordinary complete-index policy; fitted admission and diagnostic "+
				"policies, including overlay-max, need separate bindings");
			FamilyBlacklistBinding.validateGeometry(filter,config.geometry);
			final char[][] copy=new char[rows.length][];
			for(int i=0; i<rows.length; i++){
				require(config.families[i].id.equals(ids[i]) && config.families[i].rank==ranks[i] &&
					rows[i]!=null && rows[i].length==config.width,
					"Replacement row identity/rank/width differs at live ordinal "+i);
				copy[i]=rows[i].clone();
			}
			final DDLFamilySearch.Index replacement=DDLFamilySearch.Index.parallel(
				replacementNames(config.families),copy,null,threads);
			final SearchConfig derived=new SearchConfig(config,config.families,config.margins,null,config.lengthMode,
				null,config.heuristicRanking,false,null,null,replacement,filter);
			return new LoadedClassifier(derived,header,all);
		}
		/** Expose the resolved production policy so callers can record the configuration they actually loaded. */
		public boolean usesEarlyRejection(){return config.index.usesPruning() && !config.index.usesDirectCompletion();}
		/** Margin-based caller evidence requires every accepted family to have alignment measurements. */
		public boolean hasAlignmentOnlyAcceptance(){
			return config.ddlAccept>config.maxDdlScore() && config.cosineMode!=CosineMode.FULL;
		}
		/** Absolute scale relative to the frozen parent gates, never compounded with a previous evaluation view. */
		public LoadedClassifier withEvaluationMarginScale(double scale){
			if(usesNegativePercentileGates()){
				require(scale==1,"Negative-percentile gates are final thresholds; a margin override would change the fitted policy");
				return this;
			}
			require(!usesScaledPodsumEvaluation(),"Apply the retained parent margin before PODSUM conversion, never afterward");
			require(Double.isFinite(scale) && scale>=0,"Evaluation margin scale must be finite and nonnegative");
			if(scale==1 && config.margins==null){return this;}
			require(config.lengthPolicy==null,
				"Length policy is a terminal deployment view and cannot change its frozen effective gates");
			final EvaluationMargins margins=scale==1 ? null : new EvaluationMargins(config,scale);
			return new LoadedClassifier(new SearchConfig(config,config.families,margins),header,all);
		}
		/** Optional replay view using stored member-derived lowers scaled by a finite nonnegative multiplier. */
		public LoadedClassifier withMemberCutoffMultiplier(double multiplier){
			require(!usesScaledPodsumEvaluation(),"Scaled PODSUM gates cannot be replaced with member-multiplier gates");
			require(Double.isFinite(multiplier) && multiplier>=0,"Member cutoff multiplier must be finite and nonnegative");
			require(config.lengthPolicy==null,
				"Length policy is a terminal deployment view and cannot change its frozen effective gates");
			final EvaluationMargins margins=new EvaluationMargins(config,multiplier,true);
			return new LoadedClassifier(new SearchConfig(config,config.families,margins),header,all);
		}
		/** Absolute member-lower identity relaxation in percentage points; direct upper gates stay unchanged. */
		public LoadedClassifier withIdentityLowerReduction(float percentagePoints){
			require(Float.isFinite(percentagePoints) && percentagePoints>=0,
				"Identity lower reduction must be finite and nonnegative");
			if(percentagePoints==config.identityLowerReduction){return this;}
			require(config.lengthPolicy==null,
				"Length policy is a terminal deployment view and cannot change its frozen effective gates");
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,config.lengthRanking,
				config.lengthMode,config.memberScalarMeans,config.heuristicRanking,config.lengthScaledShortAdmission,
				config.familyAdmission,config.hitFloors,config.index,config.blacklist,percentagePoints),header,all);
		}
		/** Optional terminal query-span guard; route mode selects identity-only or both-route enforcement. */
		public LoadedClassifier withQueryCoverage(double minimum,FamilyAssignmentOptions.QueryCoverageRoutes routes){
			require(Double.isFinite(minimum) && minimum>=0 && minimum<=1,
				"Query coverage must be finite in [0,1]");
			require(routes!=null,"Query coverage routes are required");
			if(minimum==config.queryCoverage && routes==config.queryCoverageRoutes){return this;}
			final SearchConfig derived=new SearchConfig(config,minimum,routes);
			require(minimum<=0 || derived.sharedAssignment && Searcher.runtimeAssignmentOptions(derived)!=null,
				"Positive querycoverage requires sharedassignment=t on a supported runtime classifier");
			return new LoadedClassifier(derived,header,all);
		}
		/** Explicit short-query experiment; the parent index, arrays and reference gates remain immutable.
		 * Query lengths are checked after terminal-stop normalization, before either admission decision. */
		public LoadedClassifier withLengthScaledShortAdmission(){
			if(config.lengthScaledShortAdmission){return this;}
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,
				config.lengthRanking,config.lengthMode,config.memberScalarMeans,config.heuristicRanking,true),header,all);
		}
		public boolean usesLengthScaledShortAdmission(){return config.lengthScaledShortAdmission;}
		/** Uses retained family means before ranking; the parent and calibrated gates remain unchanged. */
		public LoadedClassifier withFamilyMeanAdmission(){
			if(config.familyAdmission!=null){return this;}
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,
				config.lengthRanking,config.lengthMode,config.memberScalarMeans,config.heuristicRanking,
				config.lengthScaledShortAdmission,new FamilyLengthAdmission(config.families)),header,all);
		}
		public boolean usesFamilyMeanAdmission(){return config.familyAdmission!=null;}
		/** Initial fitting probe, bound to the exact live references and their frozen gates.
		 * This is not a selected policy; measure and freeze support before selecting a vector. */
		public FamilyHitFloorVector newFamilyHitFloorProbe(){
			return FamilyHitFloorVector.forClassifier(config);
		}
		/** Explicit family-specific raw admission. Attach ranking and margin views FIRST;
		 * later copies must preserve those choices and the exact reference/index binding. */
		public LoadedClassifier withFamilyHitFloors(final FamilyHitFloorVector floors){
			require(floors!=null && floors.boundToPolicy(config),
				"Family-specific floors must bind the exact loaded references, index, ranking, margins and gates");
			if(config.hitFloors==floors){return this;}
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,
				config.lengthRanking,config.lengthMode,config.memberScalarMeans,config.heuristicRanking,
				config.lengthScaledShortAdmission,config.familyAdmission,floors),header,all);
		}
		public boolean usesFamilyHitFloors(){return config.hitFloors!=null;}
		/** Binds one accepted shared span-penalty coefficient without modifying serialized package bytes. */
		public LoadedClassifier withLengthPolicy(final FamilyLengthPolicy policy){
			require(policy!=null,"Length policy must be loaded and reference-validated by the caller resource");
			require(config.lengthPolicy==null,"Length policy is a terminal deployment view");
			require(config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY,
				"Length policy requires the pinned right/trim-left aligned-query metric");
			return new LoadedClassifier(new SearchConfig(config,policy),header,all);
		}
		/** Uses an accepted policy certificate but applies a caller-supplied amplitude for tradeoff measurement. */
		public LoadedClassifier withExperimentalLengthAmplitude(final FamilyLengthPolicy policy,final float amplitude){
			require(policy!=null,"Length policy must be loaded and reference-validated by the caller resource");
			FamilyLengthAcceptance.validateAmplitude(amplitude);
			require(config.lengthPolicy==null,"Length policy is a terminal deployment view");
			require(config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY,
				"Length policy requires the pinned right/trim-left aligned-query metric");
			return new LoadedClassifier(new SearchConfig(config,policy,amplitude),header,all);
		}
		public boolean usesLengthPolicy(){return config.lengthPolicy!=null;}
		/** Explicit opt-in; the index, references, calibrated metrics and gates stay shared. */
		public LoadedClassifier withLengthRanking(FamilyLengthScore binding,FamilyLengthScore.Mode mode){
			require(binding!=null && mode!=null && binding.boundTo(config),
				"Length model and medians must bind this exact loaded family/index roster");
			require(config.memberScalarMeans==null,
				"A learned ranking model fitted on consensus scalars cannot silently receive member-mean features");
			require(config.heuristicRanking==null && config.inverseRarityRanking==null,
				"Learned and explicit heuristic ranking policies cannot be combined silently");
			return new LoadedClassifier(new SearchConfig(config,binding,mode),header,all);
		}
		/** Explicit pre-top ranking over the existing DDL-eligible pool, without changing admission or calibrated gates. */
		public LoadedClassifier withHeuristicRanking(FamilyHeuristicScore binding)throws Exception{
			require(config.lengthPolicy==null,
				"Length policy is a terminal deployment view and cannot change its frozen ranking");
			require(binding!=null && binding.boundTo(config),"Heuristic inputs must bind this exact loaded family/index roster");
			require(config.lengthRanking==null && config.features==RankingFeatures.COMBINED25 &&
				config.cosineMode==CosineMode.RANKING && config.scalarBounds!=null && config.ddlAccept>config.width &&
				config.inverseRarityRanking==null && !config.union && config.truth==null,
				"Caller heuristics require combined25 ranking, alignment-only acceptance and no learned/union/truth mode");
			binding.verify();
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,null,
				config.lengthMode,config.memberScalarMeans,binding),header,all);
		}
		public boolean usesHeuristicRanking(){return config.heuristicRanking!=null;}
		/** Measured K4 reference-row attachment only, excluding model/index loading. */
		public long diagonalRowBuildNanos(){return config.diagonalRowBuildNanos;}
		/** Attach immutable family means to the released pivot. Every worker call must
		 * then supply query GC availability explicitly, including neutral missing values.
		 * This transient API does not authorize exporting or recalibrating its binding. */
		public LoadedClassifier withFamilyGcPenalty(FamilyGcPenalty binding){
			return withFamilyGcPenalty(binding,false);
		}
		/** Only the package loader supplies the retained resource recipe needed for export. */
		LoadedClassifier withPackagedFamilyGcPenalty(FamilyGcPenalty binding){
			return withFamilyGcPenalty(binding,true);
		}
		private LoadedClassifier withFamilyGcPenalty(FamilyGcPenalty binding,boolean recipeBound){
			require(binding!=null && config.familyGcPenalty==null,"GC ranking needs one explicit immutable family binding");
			// Caller attachment preserves frozen evaluation margins; it does not refit or export gates.
			requireCalibrationUpdatesAllowed(true);
			require(config.heuristicRanking!=null && !config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY),
				"GC ranking requires the released metric-bound common-pivot classifier");
			binding.requireRoster(this);
			if(binding.policy().mode==FamilyGcPolicy.Mode.CORRECTED_POOLED_VARIANCE ||
				binding.policy().corrected() && binding.hasMeanLengths()){
				require(binding.hasMeanLengths(), "Corrected GC must retain measured member lengths for the actual classifier");
				for(int i=0; i<config.families.length; i++){
					final FamilyReference family=config.families[i];
					require(Double.doubleToLongBits(binding.meanLengthAt(i))==
						Double.doubleToLongBits(family.residues/(double)family.members),
						"Corrected GC member lengths differ from the classifier roster at ordinal "+i);
				}
			}
			return new LoadedClassifier(new SearchConfig(config,binding,recipeBound),header,all);
		}
		public boolean usesFamilyGcPenalty(){return config.familyGcPenalty!=null;}
		/** Actual immutable GC power, for recipe reporting and binding validation. */
		public double familyGcExponent(){
			require(config.familyGcPenalty!=null,"GC exponent is defined only for a GC-bound classifier");
			return config.familyGcPenalty.exponent();
		}
		public void verifyHeuristicRanking()throws Exception{
			if(config.heuristicRanking!=null){config.heuristicRanking.verify();}
		}
		/** Explicit inverse-posting-rarity replacement for the raw-hit term in the bound heuristic pivot. */
		public LoadedClassifier withInverseRarityRanking(FamilyInverseRarityScore binding)throws Exception{
			require(config.lengthPolicy==null,
				"Length policy is a terminal deployment view and cannot change its frozen ranking");
			require(binding!=null && binding.boundTo(config),
				"Inverse-rarity inputs must bind this exact loaded family/index roster");
			require(config.lengthRanking==null && config.inverseRarityRanking==null &&
				config.features==RankingFeatures.COMBINED25 && config.cosineMode==CosineMode.RANKING &&
				config.scalarBounds!=null && config.ddlAccept>config.width && !config.union && config.truth==null,
				"Inverse rarity requires the released explicit heuristic pivot without learned/union/truth mode");
			binding.verify();
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,null,
				config.lengthMode,config.memberScalarMeans,config.heuristicRanking,binding),header,all);
		}
		public boolean usesInverseRarityRanking(){return config.inverseRarityRanking!=null;}
		public void verifyInverseRarityRanking(){
			if(config.inverseRarityRanking!=null){config.inverseRarityRanking.verify();}
		}
		/** Explicit alternative ranking array; the original classifier and calibrated gates remain unchanged. */
		public LoadedClassifier withMemberScalarMeans(FamilyMemberScalarMeans binding){
			require(binding!=null && binding.boundTo(config),"Member means must bind this exact loaded family/index roster");
			require(config.scalarBounds!=null && config.features==RankingFeatures.COMBINED25 &&
				config.cosineMode==CosineMode.RANKING,
				"Member-mean arrays replace combined25 ranking coordinates only, never dimer-calibrated gates");
			require(config.lengthRanking==null && config.inverseRarityRanking==null,
				"Member-mean features require their own comparison before reuse by a fitted ranking model");
			binding.verify();
			return new LoadedClassifier(new SearchConfig(config,config.families,config.margins,null,
				config.lengthMode,binding),header,all);
		}
		/** Identify and recheck the optional external means before and after a reproducible evaluation. */
		public boolean usesMemberScalarMeans(){return config.memberScalarMeans!=null;}
		public void verifyMemberScalarMeans(){if(config.memberScalarMeans!=null){config.memberScalarMeans.verify();}}
		/** Creates a shared three-arm configuration; scales are absolute, never compounded. */
		public LengthPairedClassifier lengthPaired(FamilyLengthScore binding,double[] scales){
			require(config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY),
				"Length-paired evidence currently reuses legacy glocal alignments only");
			return new LengthPairedClassifier(this,binding,scales);
		}
		FamilyCalibrationUpdates newCalibrationUpdates(){
			requireCalibrationUpdatesAllowed();
			return new FamilyCalibrationUpdates(config.families,config.ddlReject,config.ddlAccept,
				config.identityFloor,config.blosumFloor,config.alignmentMetric);
		}
		LoadedClassifier withCalibrationUpdates(FamilyCalibrationUpdates updates){
			requireCalibrationUpdatesAllowed();
			require(config.margins==null && updates!=null && updates.boundTo(config),
				"Calibration maxima must be bound to this classifier's live roster and deployed policy");
			final FamilyReference[] live=updates.updated();
			final FamilyReference[] physical=all.clone();
			require(live.length==config.families.length,"Calibration update changed the live roster width");
			for(int i=0;i<live.length;i++){
				final FamilyReference family=live[i], parent=config.families[i];
				require(family!=null && family.rank==parent.rank && family.id.equals(parent.id),
					"Calibration update changed the live roster order or family identity");
				physical[liveToPhysical[i]]=family;
			}
			return new LoadedClassifier(config.withFamilies(live),header,physical,preparationLineage);
		}
		void writeReferences(Path out){
			writeReferences(out, Long.MAX_VALUE);
		}
		/** Preparation's decoded-output bound also covers the final, possibly updated references. */
		long writeReferences(Path out, long maxBytes){
			requireCalibrationUpdatesAllowed();
			require(config.familyAdmission==null,
				"Reference serialization alone does not retain the family-mean admission policy");
			require(!config.lengthScaledShortAdmission,
				"Reference serialization does not retain the length-scaled query admission policy");
			require(config.margins==null,"Evaluation-only thresholds are not a recalibrated reference package");
			require(config.memberScalarMeans==null,
				"Reference serialization does not retain external member means; do not silently export the old array");
			require(config.lengthPolicy==null,
				"Reference serialization does not retain a transient length-penalty deployment policy");
			require(config.inverseRarityRanking==null,
				"Reference serialization does not retain a transient inverse-rarity ranking binding");
			require(!config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY) || config.heuristicRanking==null,
				"Reference serialization does not retain an external caller ranking binding");
			return writeReferences(out,maxBytes,header);
		}
		/** Direct package relocation may narrow only the existing loaded reference payload fields. */
		long writeScaled24References(Path out, long maxBytes){
			final FamilyReferenceCodec.Header scaled=FamilyReferenceCodec.scaled24Header(header,all);
			return writeReferences(out,maxBytes,scaled);
		}
		private long writeReferences(Path out,long maxBytes,FamilyReferenceCodec.Header outputHeader){
			require(maxBytes>0, "Decoded preparation output exceeds maxoutputbytes before final references");
			require(out!=null && !Files.exists(out) && !Files.isSymbolicLink(out),
				"Calibration reference output exists or is a symbolic link: "+out);
			final ByteStreamWriter writer=new ByteStreamWriter(out.toString(),false,false,false);
			final ByteBuilder buffer=new ByteBuilder();
			long bytes=0;
			writer.start();
			try{
				FamilyReferenceCodec.appendHeader(outputHeader,buffer);
				bytes=buffer.length();
				require(bytes<=maxBytes, "Decoded preparation output exceeds maxoutputbytes in final reference header");
				writer.print(buffer);
				for(FamilyReference family:all){
					FamilyReferenceCodec.appendFiveLines(family,buffer.clear(),outputHeader);
					bytes=Math.addExact(bytes, buffer.length());
					require(bytes<=maxBytes, "Decoded preparation output exceeds maxoutputbytes in final references");
					writer.print(buffer);
				}
			}finally{require(!writer.poisonAndWait(),"Calibration reference writer failed; no complete references");}
			return bytes;
		}
		private void requireCalibrationUpdatesAllowed(){
			requireCalibrationUpdatesAllowed(false);
		}
		/** Only GC attachment may retain an existing evaluation margin. All calibration
		 * and export callers use the no-argument guard and still reject that view. */
		private void requireCalibrationUpdatesAllowed(boolean allowEvaluationMargins){
			require(config.alignmentMetric.mode!=FamilyAlignmentMetric.Mode.FREE_END_OVERHANG_ALIGNED_QUERY,
				"Free-end HEADS evaluation cannot be calibrated or exported as the pinned parent package");
			require(!usesNegativePercentileGates(),
				"Negative-percentile replacement cannot be retightened or exported as ordinary member-bounded references");
			require(!usesScaledPodsumEvaluation(),"Scaled PODSUM evaluation is not a recalibrated or exportable reference package");
			require(config.alignmentMetric.scoring.same(header.alignmentMetric.scoring),
				"An uncalibrated evaluation-matrix swap cannot be refitted or exported as calibrated references");
			require(config.familyGcPenalty==null || config.familyGcRecipeBound,
				"Transient GC ranking cannot be exported or recalibrated until its family resources "+
					"and coefficient have a reproducible package binding");
			require(config.hitFloors==null,
				"The family-floor experiment freezes alignment gates; reference export or recalibration must "+
					"not discard its vector");
			require(config.lengthPolicy==null,
				"The length-penalty deployment policy is transient and must not be serialized or recalibrated");
			if(config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY)){
				require(config.familyAdmission==null,
					"Family-mean admission must not reuse calibration measured with another candidate policy");
				require(!config.lengthScaledShortAdmission,
					"The short-query admission comparison freezes family gates; recalibration is not part of this policy");
				require(config.margins==null,"Evaluation-only margins cannot be used for calibration updates");
				require(config.memberScalarMeans==null,"Experimental member-mean arrays have no released recalibration recipe");
				require(config.heuristicRanking==null,"An explicit caller ranking policy has no released recalibration recipe");
				require(config.inverseRarityRanking==null,
					"An inverse-rarity caller ranking policy has no released recalibration recipe");
				return;
			}
			require(config.heuristicRanking!=null && config.heuristicRanking.armName().equals("hitfourth_h020_c150") &&
				(config.width==512 || config.width==1024) && config.seed==0 &&
				config.ddlReject>=0 && config.ddlReject<config.ddlAccept && config.ddlAccept==1025 &&
				config.releasedMetricProfileGeometry() &&
				!config.index.usesPruning() && !config.index.usesDirectCompletion() &&
				config.features==RankingFeatures.COMBINED25 && config.cosineMode==CosineMode.RANKING &&
				config.scalarBounds!=null && config.familyAdmission==null && !config.lengthScaledShortAdmission &&
				(allowEvaluationMargins || config.margins==null) && config.memberScalarMeans==null && config.lengthRanking==null &&
				config.lengthMode==FamilyLengthScore.Mode.OFF && config.inverseRarityRanking==null &&
				!config.union && config.truth==null && !config.candidateOnly,
				"Metric-bound calibration updates are released only for the fixed P4/O2 or plain common-pivot classifier");
		}
		SearchConfig config(){return config;}
		private static int[] liveToPhysical(FamilyReference[] live,FamilyReference[] physical){
			final int[] map=new int[live.length];
			int next=0;
			for(int slot=0;slot<physical.length;slot++){
				final FamilyReference family=physical[slot];
				require(family!=null,"Physical reference roster must be complete");
				if(family.members>0){
					require(next<live.length && live[next]==family,"Live reference roster must follow physical rank order");
					map[next++]=slot;
				}
			}
			require(next==live.length,"Live reference roster has entries missing from the physical roster");
			return map;
		}
		private final SearchConfig config;
		private final FamilyReferenceCodec.Header header;
		private final FamilyReference[] all;
		private final int[] liveToPhysical;
		private FamilyReferenceSnapshot familySnapshot;
	}

	/** One index/model binding shared by all panel workers and all three ranking modes. */
	public static final class LengthPairedClassifier{
		private LengthPairedClassifier(LoadedClassifier base,FamilyLengthScore binding,double[] scales){
			require(base!=null && binding!=null && scales!=null && scales.length==3,
				"Paired classification requires OFF/multiply/add absolute margin scales");
			for(int arm=0;arm<3;arm++){
				configs[arm]=base.withLengthRanking(binding,LENGTH_MODES[arm]).withEvaluationMarginScale(scales[arm]).config;
			}
		}
		public LengthPairedWorker newWorker(){return new LengthPairedWorker(configs);}
		public int familyCount(){return configs[0].families.length;}
		public int familyRankAt(int ordinal){return configs[0].families[ordinal].rank;}
		public String familyIdAt(int ordinal){return configs[0].families[ordinal].id;}
		private final SearchConfig[] configs=new SearchConfig[3];
	}

	/** Receives borrowed arrays in OFF/multiply/add1 order, synchronously; never retain them or re-enter the worker.
	 * Oracle scores are the existing glocal raw-score/full-query-self metric. A mask bit
	 * denotes strict pre-scalar top50 membership, not acceptance. Empty union is ordinal-1/mask0.
	 */
	@FunctionalInterface
	public interface LengthPairedObserver{
		void accept(int queryLength,String[] terminals,int[] familyOrdinals,int[] ddlMatches,
			float[] identities,float[] blosumScores,
			int oracleOrdinal,int oracleMask,int unionSize);
	}

	/** Worker-local union alignment cache; no duplicate DP across ranking arms. */
	public static final class LengthPairedWorker{
		private LengthPairedWorker(SearchConfig[] configs_){
			configs=configs_;searcher=new Searcher(configs[0]);
			final int size=configs[0].families.length;
			seen=new long[size];identityCache=new double[size];blosumCache=new double[size];
			provider=(query,candidate,self,out)->{
				require(seen[candidate.ordinal]==generation,
					"Native classifier may only reuse metrics from this query's strict-list union");
				out.identityPct=identityCache[candidate.ordinal];out.blosum=blosumCache[candidate.ordinal];
			};
		}
		/** Reuses index scores and NN predictions; each union member is DP-aligned exactly once. */
		public void assignObserve(String id,byte[] raw,LengthPairedObserver observer){
			require(observer!=null && generation<Long.MAX_VALUE,
				"Paired observer and a fresh finite query generation are required");
			generation++;
			final ProteinSequence query=new ProteinSequence(id,raw);
			final byte[] clipped=query.length()==raw.length ? raw : Arrays.copyOf(raw,query.length());
			int unionSize=0;
			for(int arm=0;arm<3;arm++){
				searcher.prepare(clipped,query,result,counters,null,arm>0,LENGTH_MODES[arm]);
				topSizes[arm]=searcher.rankedTopSize;
				System.arraycopy(searcher.rankedTop,0,tops[arm],0,topSizes[arm]);
				for(int i=0;i<topSizes[arm];i++){
					final int ordinal=tops[arm][i];
					if(seen[ordinal]!=generation){
						require(unionSize<union.length,"Three strict top50 lists cannot exceed150 distinct families");
						seen[ordinal]=generation;union[unionSize++]=ordinal;
					}
				}
			}
			final int self=ProteinSearcher.selfScore(query);int oracle=-1;double best=0;
			for(int i=0;i<unionSize;i++){
				final int ordinal=union[i];final FamilyReference family=configs[0].families[ordinal];
				FamilyCalibration.align(query,family.consensus,self,metrics);
				identityCache[ordinal]=metrics.identityPct;blosumCache[ordinal]=metrics.blosum;
				if(oracle<0 || metrics.blosum>best ||
						metrics.blosum==best && family.rank<configs[0].families[oracle].rank){
					oracle=ordinal;best=metrics.blosum;
				}
			}
			int mask=0;
			for(int arm=0;arm<3;arm++){
				for(int i=0;i<topSizes[arm];i++){if(tops[arm][i]==oracle){mask|=1<<arm;}}
				if(searcher.prepare(clipped,query,result,counters,null,true,LENGTH_MODES[arm])){
					searcher.alignPrepared(query,result,counters,null,provider,configs[arm].margins);
				}
				terminals[arm]=result.terminal;winners[arm]=result.family;ddl[arm]=result.ddl;
				identities[arm]=result.identity;blosum[arm]=result.blosum;
				require(terminals[arm]!=null && winners[arm]>=-1 && winners[arm]<configs[0].families.length &&
					Float.isFinite(identities[arm]) && Float.isFinite(blosum[arm]),
					"Paired native outcomes must contain finite metrics and a valid terminal");
			}
			require((unionSize==0)==(oracle<0) && (oracle<0 ? mask==0 : mask>0),
				"The shared oracle must belong to at least one nonempty strict list");
			observer.accept(query.length(),terminals,winners,ddl,identities,blosum,oracle,mask,unionSize);
		}
		private final SearchConfig[] configs;
		private final Searcher searcher;
		private final Result result=new Result();private final Counters counters=new Counters();
		private final FamilyCalibration.Metrics metrics=new FamilyCalibration.Metrics();
		private final AlignmentProvider provider;
		private final int[][] tops=new int[3][50];private final int[] topSizes=new int[3],union=new int[150];
		private final long[] seen;private long generation;
		private final double[] identityCache,blosumCache;
		private final String[] terminals=new String[3];private final int[] winners=new int[3],ddl=new int[3];
		private final float[] identities=new float[3],blosum=new float[3];
	}
	private static final FamilyLengthScore.Mode[] LENGTH_MODES={FamilyLengthScore.Mode.OFF,
		FamilyLengthScore.Mode.MULTIPLY,FamilyLengthScore.Mode.ADD};
	@FunctionalInterface
	private interface AlignmentProvider{
		void align(ProteinSequence query,Comparison candidate,int self,FamilyCalibration.Metrics out);
	}

	public static final class Worker{
		Worker(SearchConfig config_){this(config_,false);}
		Worker(SearchConfig config_,boolean stageCpu_){this(config_,stageCpu_,null);}
		Worker(SearchConfig config_,boolean stageCpu_,FamilyMatchInformation.Binding information){
			this(config_,stageCpu_,information,false);
		}
		Worker(SearchConfig config_,boolean stageCpu_,FamilyMatchInformation.Binding information,
				boolean retainPreXy){
			require(!retainPreXy || config_.sharedAssignment,
				"Pre-X/Y retention is only available through the shared FamilyAssignment scorer");
			require(!stageCpu_ || information==null,
				"Information timing needs an explicitly bound worker; do not silently discard its binding");
			require(!stageCpu_ || !config_.sharedAssignment,
				"Shared assignment does not yet expose partitioned StageCPU counters");
			require(information==null || !config_.sharedAssignment,
				"Shared assignment does not yet expose exact-match information");
			config=config_;
			timing=stageCpu_ ? new StageCpu() : null;
			searcher=timing==null ? new Searcher(config_,false,information,retainPreXy) :
				new TimedSearcher(config_,timing);
		}
		/** Single-threaded scratch owner; do not share one worker across caller threads. */
		public Assignment assign(String id,byte[] raw){
			score(id,raw);
			return new Assignment(result,config);
		}
		/** Explicit measured/neutral GC for this query only; unavailable GC uses zero storage. */
		public Assignment assign(String id,byte[] raw,boolean gcAvailable,double queryGc){
			score(id,raw,gcAvailable,queryGc);
			return new Assignment(result,config);
		}
		/** Shared FamilyAssignment runtime adapter, exposed for source-level parity fixtures. */
		public void assignShared(String id,byte[] raw,FamilyAssignment.Result out){
			requireNoQueryGc();assignShared(id,raw,false,0,out);
		}
		/** Explicit measured/neutral GC for the shared FamilyAssignment runtime adapter. */
		public void assignShared(String id,byte[] raw,boolean gcAvailable,double queryGc,
				FamilyAssignment.Result out){
			assignShared(id,raw,gcAvailable,queryGc,out,null);
		}
		/** Explicit acceptance policy; ordinary observer callbacks never enter this overload implicitly. */
		public void assignShared(String id,byte[] raw,FamilyAssignment.Result out,FamilyAssignment.Acceptance refinement){
			requireNoQueryGc();assignShared(id,raw,false,0,out,refinement);
		}
		public void assignShared(String id,byte[] raw,boolean gcAvailable,double queryGc,
				FamilyAssignment.Result out,FamilyAssignment.Acceptance refinement){
			require(out!=null && !active,"Shared assignment cannot reenter its worker");
			final long start=timing==null ? 0 : timing.now();
			active=true;
			try{
				final ProteinSequence query=new ProteinSequence(id,raw);
				final byte[] clipped=query.length()==raw.length ? raw : Arrays.copyOf(raw,query.length());
				searcher.assignShared(query,clipped,gcAvailable,queryGc,sharedAssignmentWork,out,refinement);
				if(out.familyId>=0){counters.assigned++;}else{counters.rejected++;}
			}finally{
				active=false;
				if(timing!=null){counters.stageWorkerNanos+=timing.now()-start;}
			}
		}
		/** Shared FamilyAssignment runtime adapter that also returns the immutable old carrier. */
		public Assignment assignSharedAssignment(String id,byte[] raw,FamilyAssignment.Result out){
			requireNoQueryGc();return assignSharedAssignment(id,raw,false,0,out);
		}
		/** Explicit measured/neutral GC for shared assignment plus immutable old carrier caching. */
		public Assignment assignSharedAssignment(String id,byte[] raw,boolean gcAvailable,double queryGc,
				FamilyAssignment.Result out){
			return assignSharedAssignment(id,raw,gcAvailable,queryGc,out,null);
		}
		public Assignment assignSharedAssignment(String id,byte[] raw,FamilyAssignment.Result out,
				FamilyAssignment.Acceptance refinement){
			requireNoQueryGc();return assignSharedAssignment(id,raw,false,0,out,refinement);
		}
		/** Refinement can veto ordinary passes; returned evidence still describes the selected ordinary alignment.
		 * The explicit callback path accounts for every accepted pair, including nonwinners in legacy grid mode.
		 * Bind Result.firstPassingWinner when diagnostics must retain the ordinary first-passing decision.
		 */
		public Assignment assignSharedAssignment(String id,byte[] raw,boolean gcAvailable,double queryGc,
				FamilyAssignment.Result out,FamilyAssignment.Acceptance refinement){
			require(out!=null && !active,"Shared assignment cannot reenter its worker");
			final long start=timing==null ? 0 : timing.now();
			final long gcCheckedBefore=counters.gcPairsChecked,gcRemovedBefore=counters.gcPairsRemoved;
			active=true;
			try{
				final ProteinSequence query=new ProteinSequence(id,raw);
				final byte[] clipped=query.length()==raw.length ? raw : Arrays.copyOf(raw,query.length());
				searcher.assignShared(query,clipped,gcAvailable,queryGc,searcher.assignmentWork,out,refinement);
				searcher.mapShared(out,result,counters,searcher.assignmentWork.candidates.collectedCount());
				if(refinement!=null){searcher.countAdditionalRefinementAccepts(out,result,counters);}
				result.gcPairsChecked=counters.gcPairsChecked-gcCheckedBefore;
				result.gcPairsRemoved=counters.gcPairsRemoved-gcRemovedBefore;
				if(result.assigned()){counters.assigned++;}else{counters.rejected++;}
				return new Assignment(result,config);
			}finally{
				active=false;
				if(timing!=null){counters.stageWorkerNanos+=timing.now()-start;}
			}
		}

		/** Borrowed result from the last ordinary shared assign/assignObserve call on this worker. */
		public FamilyAssignment.Result lastSharedAssignment(){
			return searcher.lastSharedAssignment();
		}
		/** Summarizes the exhaustive strict-shortlist measurements from the last supplied result. */
		public SharedMeasurementSummary summarizeSharedMeasurements(final FamilyAssignment.Result out){
			require(config.fixedOrdinaryPolicy==null,
				"Fixed ordinary diagnostics use raw shared observations; legacy summaries assume calibrated OR/strict margins");
			require(out!=null && out.measurements!=null,
				"Shared measurement summaries require an exhaustive FamilyAssignment result");
			require(config.lengthPolicy==null,
				"Shared measurement summaries do not retain traceback spans for length-penalty gates");
			final FamilyAssignment.PairMeasurements measurements=out.measurements;
			MeasuredFamily best=null, runnerUp=null;
			for(int rank=0; rank<measurements.size(); rank++){
				if(measurements.state(rank)!=FamilyAlignmentMetric.State.MEASURED){continue;}
				final int family=measurements.familyId(rank);
				final double identityGate=config.margins==null ?
					Math.max(searcher.assignmentFamilies[family].identityUpper,config.identityFloor) :
					config.margins.identity[family];
				final double blosumGate=config.margins==null ?
					Math.max(searcher.assignmentFamilies[family].blosumFinal,config.blosumFloor) :
					config.margins.blosum[family];
				final double activeMargin=Assignment.normalizedAlignmentMargin(
					measurements.assignmentIdentity(rank), measurements.ratio(rank), identityGate, blosumGate);
				final double activeShortfall=alignmentShortfall(
					measurements.assignmentIdentity(rank), measurements.ratio(rank), identityGate, blosumGate);
				final AlignmentGateComparison comparison=config.gateComparison;
				final double baseIdentityGate=comparison==null ? identityGate : comparison.baseIdentity[family];
				final double baseBlosumGate=comparison==null ? blosumGate : comparison.baseBlosum[family];
				final double baseMargin=Assignment.normalizedAlignmentMargin(
					measurements.assignmentIdentity(rank), measurements.ratio(rank), baseIdentityGate, baseBlosumGate);
				final double baseShortfall=alignmentShortfall(
					measurements.assignmentIdentity(rank), measurements.ratio(rank), baseIdentityGate, baseBlosumGate);
				final boolean m90Available=comparison!=null && comparison.m90Identity!=null;
				final double m90Margin=m90Available ? Assignment.normalizedAlignmentMargin(
					measurements.assignmentIdentity(rank), measurements.ratio(rank),
					comparison.m90Identity[family], comparison.m90Blosum[family]) : 0;
				final double m90Shortfall=m90Available ? alignmentShortfall(
					measurements.assignmentIdentity(rank), measurements.ratio(rank),
					comparison.m90Identity[family], comparison.m90Blosum[family]) : 0;
				final MeasuredFamily current=new MeasuredFamily(searcher.assignmentFamilies[family].id, family,
					measurements.assignmentIdentity(rank), measurements.ratio(rank),
					measurements.rawScore(rank), measurements.alignmentCallsThrough(rank),
					activeMargin, activeShortfall, baseMargin, baseShortfall,
					m90Margin, m90Shortfall, m90Available);
				if(best==null || betterMeasured(current,best)){
					runnerUp=best; best=current;
				}else if(runnerUp==null || betterMeasured(current,runnerUp)){
					runnerUp=current;
				}
			}
			return new SharedMeasurementSummary(best, runnerUp);
		}
		/** Development-only primary alignment counts without another alignment or path clone.
		 * The callback runs once per query, with measured counts only for an accepted winner.
		 * Counts are borrowed scratch: read during this call, never mutate or retain them.
		 * Callback exceptions propagate; scratch detaches before the next query.
		 */
		public void assignResidues(String id,byte[] raw,ResidueObserver observer){
			requireNoQueryGc();assignResidues(id,raw,false,0,observer);
		}
		/** Explicit query GC with the same borrowed residue-observer lifetime. */
		public void assignResidues(String id,byte[] raw,boolean gcAvailable,double queryGc,ResidueObserver observer){
			require(observer!=null && !active && searcher.residueCounts==null,
				"Residue observation cannot reenter or replace an active classifier query");
			require(!config.sharedAssignment,"Shared assignment does not yet expose residue traceback counts");
			require(config.ddlAccept>config.width && config.cosineMode!=CosineMode.FULL &&
				!config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY) && !config.union &&
				!config.candidateOnly && config.truth==null,
				"Development counts require ordinary pinned alignment-only classification");
			if(residueScratch==null){residueScratch=new FamilyAlignmentCounts();}
			residueScratch.clear();searcher.residueCounts=residueScratch;
			try{
				score(id,raw,gcAvailable,queryGc);
				final Assignment assignment=new Assignment(result,config);
				if(assignment.assigned()){
					require(residueScratch.measured(),"Accepted winner lacks its exact reference/match traceback counts");
				}else{residueScratch.clear();}
				active=true;
				observer.accept(assignment,residueScratch);
			}finally{active=false;searcher.residueCounts=null;residueScratch.clear();}
		}
		/** Observe the existing raw, ranking, scalar and alignment decisions for one query.
		 * No candidate is added and no extra alignment is performed. Complete raw counts
		 * require exhaustive indexing; cosine-gated and reused diagnostic paths are separate.
		 * Callbacks run synchronously while this worker rejects reentry. A thrown callback
		 * propagates, detaches the observer and leaves the next query free to reset scratch.
		 * Returns the same immutable terminal assignment as assign().
		 */
		public Assignment assignTrace(String id,byte[] raw,CandidateObserver observer){
			requireNoQueryGc();return assignTrace(id,raw,false,0,observer);
		}
		/** Explicit query GC with ordinary candidate/terminal tracing and reentry guards. */
		public Assignment assignTrace(String id,byte[] raw,boolean gcAvailable,double queryGc,CandidateObserver observer){
			require(observer!=null && !active && searcher.candidateObserver==null,
				"Candidate tracing needs an observer and cannot reenter or replace an active query");
			require(!config.sharedAssignment,"Shared assignment does not yet expose candidate trace callbacks");
			require(!config.index.usesPruning() && !config.index.usesDirectCompletion() &&
				!config.union && config.truth==null && !config.candidateOnly &&
				config.cosineMode!=CosineMode.FULL && config.ddlAccept>config.width,
				"Candidate tracing requires exhaustive ordinary alignment-only search without cosine gates or diagnostic reuse");
			searcher.candidateObserver=observer;
			try{assignObserve(id,raw,gcAvailable,queryGc,observer,null);return new Assignment(result,config);}
			finally{searcher.candidateObserver=null;}
		}
		/** Observe the deployed shortlist and scalar gates without performing any alignments.
		 * Uses the same exhaustive preparation and strict top cap as assignTrace(), including
		 * terminal-stop clipping and no backfill after scalar rejection. All ranking/scalar
		 * callbacks complete before the terminal callback. No alignment callback is emitted.
		 * The terminal is candidates_selected, ddl_reject, scalar_reject or no_hit. Its family
		 * and DDL match fields are -1, scores are unmeasured zero placeholders, and state is
		 * NO_ALIGNMENT. Selection is not an assignment or a biological acceptance decision.
		 * Callback exceptions propagate; reentry is forbidden and scratch detaches in finally.
		 */
		public Selection selectTrace(String id,byte[] raw,CandidateObserver observer){
			requireNoQueryGc();return selectTrace(id,raw,false,0,observer);
		}
		/** Explicit query GC for selection-only tracing; clears state even when a callback fails. */
		public Selection selectTrace(String id,byte[] raw,boolean gcAvailable,double queryGc,CandidateObserver observer){
			require(observer!=null && !active && searcher.candidateObserver==null,
				"Candidate selection needs an observer and cannot reenter or replace an active query");
			require(!config.sharedAssignment,"Shared assignment does not yet expose selection-only callbacks");
			require(!config.index.usesPruning() && !config.index.usesDirectCompletion() &&
				!config.union && config.truth==null && !config.candidateOnly &&
				config.cosineMode!=CosineMode.FULL && config.ddlAccept>config.width,
				"Candidate selection requires exhaustive ordinary alignment-only search without cosine gates or diagnostic reuse");
			final long start=timing==null ? 0 : timing.now();
			active=true;searcher.candidateObserver=observer;
			try{
				searcher.setQueryGc(gcAvailable,queryGc);
				final ProteinSequence query=new ProteinSequence(id,raw);
				final byte[] clipped=query.length()==raw.length ? raw : Arrays.copyOf(raw,query.length());
				final boolean selected=searcher.prepare(clipped,query,result,counters,null,false);
				require(result.family==-1 && result.dpAttempts==0 &&
					result.alignmentState==FamilyAlignmentMetric.State.NO_ALIGNMENT,
					"Selection-only preparation cannot assign a family or perform an alignment");
				if(selected){result.terminal="candidates_selected";}
				final Selection selection=new Selection(query.length(),result);
				observer.admission(query.length(),result.admissionFloor,result.admissionFloorMax,result.ddlActive,0);
				observer.accept(query.length(),selection.terminal,-1,-1,0,0,FamilyAlignmentMetric.State.NO_ALIGNMENT);
				return selection;
			}finally{
				searcher.clearQueryGc();searcher.candidateObserver=null;active=false;
				if(timing!=null){counters.stageWorkerNanos+=timing.now()-start;}
			}
		}
		/** Scores once and calls the observer synchronously without allocating an Assignment.
		 * The observer receives values, never mutable model or worker state. It must not
		 * re-enter this worker. A family ordinal of -1 means no accepted family.
		 */
		public void assignObserve(String id,byte[] raw,AssignmentObserver observer){
			assignObserve(id,raw,observer,null);
		}
		/** Explicit measured/missing query GC and one synchronous terminal observation. */
		public void assignObserve(String id,byte[] raw,boolean gcAvailable,double queryGc,AssignmentObserver observer){
			assignObserve(id,raw,gcAvailable,queryGc,observer,null);
		}
		/** Opt-in raw observation runs once after exhaustive index scoring, including
		 * queries rejected by every floor. Borrowed workspace arrays expire on return;
		 * the callback must neither mutate/retain them nor reenter this worker. */
		public void assignObserve(String id,byte[] raw,AssignmentObserver observer,RawHitObserver rawObserver){
			requireNoQueryGc();assignObserve(id,raw,false,0,observer,rawObserver);
		}
		/** Explicit query GC with optional uncensored raw-hit observation from the same index pass. */
		public void assignObserve(String id,byte[] raw,boolean gcAvailable,double queryGc,
				AssignmentObserver observer,RawHitObserver rawObserver){
			require(observer!=null && !active && searcher.rawHitObserver==null,
				"An assignment observer is required and callbacks cannot reenter their worker");
			if(rawObserver!=null){
				require(!config.sharedAssignment,
					"Shared assignment does not yet expose an unweighted raw-hit histogram stream");
				require(!config.index.usesPruning() && !config.index.usesDirectCompletion() &&
					!config.union && config.truth==null && !config.candidateOnly,
					"Uncensored raw-hit observation requires one ordinary exhaustive-index query, "+
						"not a diagnostic or reused-score grid");
			}
			final int length;
			searcher.rawHitObserver=rawObserver;
			try{length=score(id,raw,gcAvailable,queryGc);}finally{searcher.rawHitObserver=null;}
			active=true;
			try{
				final double maxDdl=config.sharedAssignment ?
					config.width*(config.assignmentMemberWeight+config.assignmentConsensusWeight) : config.width;
				if(!Float.isFinite(result.identity) || result.identity<0 || result.identity>100 ||
						!Float.isFinite(result.blosum) || result.ddl< -1 || result.ddl>maxDdl ||
						result.family< -1 || result.family>=config.families.length){
					throw new IllegalStateException("Observed assignment contains invalid family or numeric state");
				}
				observer.admission(length,result.admissionFloor,result.admissionFloorMax,result.ddlActive,result.dpAttempts);
				if(result.assigned()){
					require(result.rankedPosition>=1 && result.rankedPosition<=config.top ||
						result.rankedPosition==-1 && (result.terminal.equals("ddl_accept") || result.terminal.equals("cosine_accept")),
						"An accepting rank must come from the final capped shortlist, or be unavailable for a pre-ranking shortcut");
					observer.acceptingRank(result.family,result.rankedPosition);
				}
				final boolean measuredWinner=result.assigned() && result.alignmentState==FamilyAlignmentMetric.State.MEASURED;
				observer.accept(length,result.terminal,result.family,result.ddl,result.ddlScore,
					result.identity,result.blosum,result.alignmentState,measuredWinner ? result.querySpan : 0,
					measuredWinner ? result.referenceSpan : 0);
			}finally{active=false;}
		}
		private int score(String id,byte[] raw){
			requireNoQueryGc();return score(id,raw,false,0);
		}
		private void requireNoQueryGc(){
			require(config.familyGcPenalty==null,"A GC-bound worker requires explicit measured/missing query GC on every call");
		}
		private int score(String id,byte[] raw,boolean gcAvailable,double queryGc){
			require(!active,"Classifier callbacks cannot reenter their worker or replace its current query workspace");
			final long start=timing==null ? 0 : timing.now();
			final long gcCheckedBefore=counters.gcPairsChecked,gcRemovedBefore=counters.gcPairsRemoved;
			active=true;
			try{
				searcher.setQueryGc(gcAvailable,queryGc);
				final ProteinSequence query=new ProteinSequence(id,raw);
				final byte[] clipped=query.length()==raw.length ? raw : Arrays.copyOf(raw,query.length());
				searcher.search(clipped,query,result,counters,null);
				// These are existing worker-counter deltas, not reconstructed filter outcomes.
				result.gcPairsChecked=counters.gcPairsChecked-gcCheckedBefore;
				result.gcPairsRemoved=counters.gcPairsRemoved-gcRemovedBefore;
				if(result.assigned()){counters.assigned++;}else{counters.rejected++;}
				return query.length();
			}finally{
				searcher.clearQueryGc();active=false;
				if(timing!=null){counters.stageWorkerNanos+=timing.now()-start;}
			}
		}
		/** Cumulative ordinary-search candidate visits to the alignment stage. */
		public long alignmentAttempts(){return counters.candidateDp;}
		/** Actual DP calls from shared assignment, excluding unavailable and short-input visits. */
		public long sharedAlignmentCalls(){
			require(config.sharedAssignment,"Shared alignment work requires sharedassignment=t");
			return counters.sharedAlignmentCalls;
		}
		/** Shared candidate visits skipped before DP because either input is shorter than the span. */
		public long sharedAlignmentInputSkips(){
			require(config.sharedAssignment,"Shared alignment work requires sharedassignment=t");
			return counters.sharedAlignmentInputSkips;
		}
		/** Visits skipped because the family lacks enabled alignment calibration. */
		public long alignmentUnavailable(){return counters.candidateAlignmentUnavailable;}
		/** Failed measurement visits, including short-input skips as well as failed DP calls. */
		public long alignmentFailures(){return counters.candidateAlignmentFailed;}
		/** Opt-in frozen-panel diagnostics add one baseline DP per actual overhang DP.
		 * Enable before scoring; never enable during fitting or for cached providers. */
		public void enableOverhangDiagnostics(){
			require(!active && counters.candidateDp==0 && searcher.overhangOnly && !config.union,
				"Overhang diagnostics require a fresh non-union overhang worker");
			require(!config.sharedAssignment,"Shared assignment does not yet expose overhang diagnostic counters");
			searcher.overhangDiagnostics=true;
		}
		public long overhangCompared(){return searcher.overhangCompared;}
		public long overhangTrimPositive(){return searcher.overhangTrimPositive;}
		public long overhangTrimPositiveNonpositive(){return searcher.overhangTrimPositiveNonpositive;}
		public long overhangMeasured(){return searcher.overhangMeasured;}
		public long overhangSpanFailed(){return searcher.overhangSpanFailed;}
		public long overhangIdentityEligible(){return searcher.overhangIdentityEligible;}
		public long overhangIdentityRemoved(){return searcher.overhangIdentityRemoved;}
		public StageCpuCounts stageCpuCounts(){
			if(timing==null){return null;}
			counters.stageIndexNanos=timing.index;
			counters.stageShortlistNanos=timing.shortlist;
			counters.stageAlignmentNanos=timing.alignment;
			return new StageCpuCounts(counters);
		}
		private final SearchConfig config;
		private final Searcher searcher;
		private final StageCpu timing;
		private boolean active;
		private FamilyAlignmentCounts residueScratch;
		private final Result result=new Result();
		private final FamilyAssignment.Workspace sharedAssignmentWork=new FamilyAssignment.Workspace();
		private final Counters counters=new Counters();
	}

	/** Immutable selection outcome. Selected families passed the strict cap and scalar gates;
	 * their ordinals arrive through CandidateObserver. No family has been aligned or assigned. */
	public static final class Selection{
		private Selection(int queryLength_,Result result){
			queryLength=queryLength_;terminal=result.terminal;
			rawHitFloor=(int)Math.ceil(result.admissionFloor);rawHitFloorMax=(int)Math.ceil(result.admissionFloorMax);
			admittedFamilies=result.ddlActive;selectedFamilies=result.dpShortlist;
		}
		public final int queryLength,rawHitFloor,rawHitFloorMax,admittedFamilies,selectedFamilies;
		public final String terminal;
	}

	/** Reduced timing counters for callers that use the packaged Worker API. */
	public static final class StageCpuCounts{
		public StageCpuCounts(){}
		private StageCpuCounts(Counters counters){
			workerNanos=counters.stageWorkerNanos;
			indexNanos=counters.stageIndexNanos;
			shortlistNanos=counters.stageShortlistNanos;
			alignmentNanos=counters.stageAlignmentNanos;
			validate();
		}
		public void add(StageCpuCounts other){
			if(other==null){return;}
			workerNanos+=other.workerNanos;
			indexNanos+=other.indexNanos;
			shortlistNanos+=other.shortlistNanos;
			alignmentNanos+=other.alignmentNanos;
			validate();
		}
		private void validate(){
			if(workerNanos<0 || indexNanos<0 || shortlistNanos<0 || alignmentNanos<0 ||
					workerNanos<indexNanos+shortlistNanos+alignmentNanos){
				throw new IllegalStateException("Stage CPU counters do not partition worker time");
			}
		}
		public long workerNanos,indexNanos,shortlistNanos,alignmentNanos;
	}

	/** One synchronous callback per completed full index score. Only touched[0..size)
	 * is populated; scores is indexed by live family ordinal. Untouched scores are zero.
	 * Arrays are borrowed and must not be retained, mutated, or used to reenter the worker. */
	@FunctionalInterface
	public interface RawHitObserver{void accept(int[] touched,int[] scores,int size);}
	@FunctionalInterface
	public interface ResidueObserver{void accept(Assignment assignment,FamilyAlignmentCounts counts);}

	/** Optional observations of actual candidate decisions, followed by the ordinary terminal.
	 * Ordinals identify the loaded live roster; clients can obtain IDs/ranks from LoadedClassifier.
	 * Only primitive values and immutable labels escape. Callbacks must not reenter the worker.
	 * Missing events mean the stage was not visited, never a measured zero or a passing gate.
	 */
	public interface CandidateObserver extends AssignmentObserver{
		/** One touched family after complete index scoring; all untouched families have zero hits. */
		default void rawCandidate(int familyOrdinal,int rawHits,int admissionFloor){}
		default void rawCandidate(int familyOrdinal,double rawScore,double admissionFloor){
			rawCandidate(familyOrdinal,(int)rawScore,(int)admissionFloor);
		}
		/** Complete raw-admitted inverse-rarity feature pool before strict top truncation.
		 * Arrays are borrowed worker scratch; read during this callback only. */
		default void fullAdmittedFeatures(String queryId,int queryLength,int size,int[] ordinals,int[] physicalRanks,
				int[] hits,double[] rarity,double[] lengthFactor,double[] combinedCosine,double[] hydrophobicitySimilarity,
				int[] scalarFailureMask){}
		/** Consensus-only stop-relative diagonal hits for fixed side tolerances and the accepted window. */
		default void consensusDiagonalCandidate(int familyOrdinal,int hits0,int hits1,int hits2,int hits4,
				int center,int low,int high){}
		default void consensusDiagonalCandidate(int familyOrdinal,int hits0,int hits1,int hits2,int hits4,
				int center,int low,int high,int consensusSpan){
			consensusDiagonalCandidate(familyOrdinal,hits0,hits1,hits2,hits4,center,low,high);
		}
		/** Positions are one-based within the admitted raw order and the ranked window.
		 * The latter precedes scalar filtering; selected marks the strict top cap without backfill.
		 * Below-floor families have only raw events, not fabricated ranking positions. */
		default void rankedCandidate(int familyOrdinal,int rawHits,int rawPosition,int rankedPosition,boolean selected){}
		default void rankedCandidate(int familyOrdinal,double rawScore,int rawPosition,int rankedPosition,boolean selected){
			rankedCandidate(familyOrdinal,(int)rawScore,rawPosition,rankedPosition,selected);
		}
		/** Actual scalar check for a selected candidate. Zero means no enabled/defined gate failed.
		 * No event means unchecked; bits use the same five-scalar ordering as scalarFailureMask. */
		default void scalarCandidate(int familyOrdinal,int rankedPosition,int failureMask){}
		/** Rounded production scores and the exact effective gates before acceptance/rejection.
		 * Identity acceptance precedes identity-lower rejection and strict BLOSUM acceptance.
		 * A score minus its upper gate may be negative; neither margin is clamped here. */
		default void alignedCandidate(int familyOrdinal,int attempt,float identity,float blosum,
				double identityUpper,double blosumUpper,float identityLower){}
		/** Measured attempt with the span operands used by optional length-penalty policy. */
		default void alignedCandidate(int familyOrdinal,int attempt,float identity,float blosum,
				double identityUpper,double blosumUpper,float identityLower,int querySpan,int referenceSpan){
			alignedCandidate(familyOrdinal,attempt,identity,blosum,identityUpper,blosumUpper,identityLower);
		}
		/** Attempt without measured scores: calibration unavailable or an actual failed alignment.
		 * The reason distinguishes unavailable calibration from a measured attempt's failure state. */
		default void unalignedCandidate(int familyOrdinal,int attempt,String reason,FamilyAlignmentMetric.State state){}
		/** Failed alignment with traceback coordinates. Meaningful only after pairwise DP ran. */
		default void unalignedCandidate(int familyOrdinal,int attempt,String reason,FamilyAlignmentMetric.State state,
				int queryStart,int queryEnd,int referenceStart,int referenceEnd){
			unalignedCandidate(familyOrdinal,attempt,reason,state);
		}
	}

	/** Receives one terminal result. Alignment scores are meaningful only on aligned paths. */
	@FunctionalInterface
	public interface AssignmentObserver{
		void accept(int queryLength,String terminal,int liveFamilyOrdinal,int ddlMatches,float identity,float blosum);
		/** Once per accepted query, before its terminal callback. Rank is one-based in
		 * the final sorted shortlist BEFORE scalar/GC filtering; -1 explicitly means
		 * a shortcut accepted before ranking. Rejections have no event. This is neither
		 * raw DDL position nor compressed alignment-attempt number. */
		default void acceptingRank(int liveFamilyOrdinal,int rankedPosition){}
		default void accept(int queryLength,String terminal,int liveFamilyOrdinal,int ddlMatches,float identity,float blosum,
				FamilyAlignmentMetric.State alignmentState){
			accept(queryLength,terminal,liveFamilyOrdinal,ddlMatches,identity,blosum);
		}
		/** Actual winning traceback spans, not query length. Both are zero for an
		 * unassigned query or a winner without a measured alignment. The default
		 * preserves the existing state-aware and six-argument terminal callbacks.
		 */
		default void accept(int queryLength,String terminal,int liveFamilyOrdinal,int ddlMatches,float identity,float blosum,
				FamilyAlignmentMetric.State alignmentState,int querySpan,int referenceSpan){
			accept(queryLength,terminal,liveFamilyOrdinal,ddlMatches,identity,blosum,alignmentState);
		}
		default void accept(int queryLength,String terminal,int liveFamilyOrdinal,int ddlMatches,double ddlScore,
				float identity,float blosum,FamilyAlignmentMetric.State alignmentState,int querySpan,int referenceSpan){
			accept(queryLength,terminal,liveFamilyOrdinal,ddlMatches,identity,blosum,alignmentState,querySpan,referenceSpan);
		}
		/** Untrimmed raw-hit-admitted pool and actual DP attempts, including rejected queries.
		 * Called once before accept; the default preserves existing observers and lambdas. */
		default void admission(int queryLength,int rawHitFloor,int admittedFamilies,int dpAttempts){}
		/** Configured floor range; both endpoints are equal for fixed/query policies.
		 * Legacy observers receive the minimum. Range-aware reporters override this overload. */
		default void admission(int queryLength,int minimumFloor,int maximumFloor,int admittedFamilies,int dpAttempts){
			admission(queryLength,minimumFloor,admittedFamilies,dpAttempts);
		}
		default void admission(int queryLength,double minimumFloor,double maximumFloor,int admittedFamilies,int dpAttempts){
			admission(queryLength,(int)Math.ceil(minimumFloor),(int)Math.ceil(maximumFloor),
				admittedFamilies,dpAttempts);
		}
	}

	/** Best measured families from one exhaustive shared-assignment strict shortlist. */
	public static final class SharedMeasurementSummary{
		private SharedMeasurementSummary(final MeasuredFamily bestMeasured_,
				final MeasuredFamily runnerUpMeasured_){
			bestMeasured=bestMeasured_;
			runnerUpMeasured=runnerUpMeasured_;
		}
		public final MeasuredFamily bestMeasured, runnerUpMeasured;
	}

	/** One measured family ranked by assignment compatibility order. */
	public static final class MeasuredFamily{
		private MeasuredFamily(final String familyId_, final int liveFamilyOrdinal_,
				final double identity_, final double blosum_, final int rawScore_,
				final int alignmentCallsThrough_, final double activeMargin_,
				final double activeShortfall_, final double baseMargin_,
				final double baseShortfall_, final double m90Margin_,
				final double m90Shortfall_, final boolean m90GateAvailable_){
			familyId=familyId_; liveFamilyOrdinal=liveFamilyOrdinal_;
			identity=identity_; blosum=blosum_; rawScore=rawScore_;
			alignmentCallsThrough=alignmentCallsThrough_; activeMargin=activeMargin_;
			activeShortfall=activeShortfall_; baseMargin=baseMargin_;
			baseShortfall=baseShortfall_; m90Margin=m90Margin_;
			m90Shortfall=m90Shortfall_; m90GateAvailable=m90GateAvailable_;
		}
		public final String familyId;
		public final int liveFamilyOrdinal, rawScore, alignmentCallsThrough;
		public final double identity, blosum, activeMargin, activeShortfall;
		public final double baseMargin, baseShortfall, m90Margin, m90Shortfall;
		public final boolean m90GateAvailable;
	}

	/** Base and M90 gates aligned to the active live-family roster. */
	static final class AlignmentGateComparison{
		AlignmentGateComparison(final float[] baseIdentity_, final float[] baseBlosum_,
				final float[] m90Identity_, final float[] m90Blosum_){
			require(baseIdentity_!=null && baseBlosum_!=null && baseIdentity_.length==baseBlosum_.length,
				"Base comparison gates must cover one live roster");
			require((m90Identity_==null)==(m90Blosum_==null) &&
				(m90Identity_==null || m90Identity_.length==baseIdentity_.length &&
				m90Blosum_.length==baseIdentity_.length),
				"M90 comparison gates must be absent or cover the base live roster");
			baseIdentity=baseIdentity_.clone(); baseBlosum=baseBlosum_.clone();
			m90Identity=m90Identity_==null ? null : m90Identity_.clone();
			m90Blosum=m90Blosum_==null ? null : m90Blosum_.clone();
		}
		final float[] baseIdentity, baseBlosum, m90Identity, m90Blosum;
	}

	/** Same compatibility order used for accepted shared-assignment winners. */
	private static boolean betterMeasured(final MeasuredFamily a, final MeasuredFamily b){
		int comparison=Double.compare(a.blosum,b.blosum);
		if(comparison!=0){return comparison>0;}
		comparison=Double.compare(a.identity,b.identity);
		if(comparison!=0){return comparison>0;}
		if(a.rawScore!=b.rawScore){return a.rawScore>b.rawScore;}
		return a.liveFamilyOrdinal<b.liveFamilyOrdinal;
	}

	/** Positive normalized distance to the nearest enabled OR acceptance gate, zero if accepted. */
	private static double alignmentShortfall(double identity,double blosum,double identityGate,double blosumGate){
		require(Double.isFinite(identity) && identity>=0 && identity<=100 && Double.isFinite(blosum) &&
			Double.isFinite(identityGate) && Double.isFinite(blosumGate),
			"Alignment shortfalls need finite measured scores and applied gates");
		final double shortfall=Math.max(0,Math.min((identityGate-identity)/100,blosumGate-blosum));
		require(Double.isFinite(shortfall),"Alignment gate subtraction overflowed the finite shortfall");
		return shortfall;
	}

	public static final class Assignment{
		Assignment(Result result,SearchConfig config){
			require(config.fixedOrdinaryPolicy==null,
				"Fixed ordinary policy returns FamilyAssignment.Result; legacy Assignment assumes calibrated OR/strict margins");
			rawHitFloor=(int)Math.ceil(result.admissionFloor); rawHitFloorMax=(int)Math.ceil(result.admissionFloorMax);
			familyMeanAdmission=config.familyAdmission!=null; admittedFamilies=result.ddlActive;
			familyHitFloorAdmission=config.hitFloors!=null;
			terminal=result.terminal; ddlMatches=result.ddl; ddlPosition=result.ddlPosition;
			dpAttempt=result.dpAttempt; dpAttempts=result.dpAttempts;
			shortlistCandidates=result.shortlistCandidates;alignmentCalls=result.alignmentCalls;
			hitAdmittedFamilies=result.hitAdmittedFamilies;
			collectedFamilies=result.collectedFamilies;hitRejectedFamilies=result.hitRejectedFamilies;
			alignmentAccepts=result.alignmentAccepts;alignmentInputSkips=result.alignmentInputSkips;
			alignmentUnavailable=result.alignmentUnavailable;alignmentProviderCalls=result.alignmentProviderCalls;
			refinementCalls=result.refinementCalls;refinementRejected=result.refinementRejected;
			refinementSkipped=result.refinementSkipped;
			gcPairsChecked=result.gcPairsChecked;gcPairsRemoved=result.gcPairsRemoved;
			identity=result.identity; blosum=result.blosum; alignmentState=result.alignmentState;
			scoreMeasured=result.combinedMeasured || result.cosineMeasured;
			identityMeasured=blosumMeasured=alignmentState==FamilyAlignmentMetric.State.MEASURED;
			score=result.combinedMeasured ? result.combinedCosine : result.cosineMeasured ? result.cosine : 0;
			if(result.assigned()){
				final FamilyReference family=config.families[result.family];
				familyId=family.id; rosterRank=family.rank; liveFamilyOrdinal=result.family;
				familyMembers=family.members;
				familyMedianLength=config.heuristicRanking==null ? -1 :
					config.heuristicRanking.familyMedianAt(result.family);
			}else{familyId=null; rosterRank=liveFamilyOrdinal=-1; familyMembers=-1; familyMedianLength=0;}
			alignmentMarginMeasured=result.assigned() && identityMeasured && blosumMeasured;
			informationMeasured=result.assigned() && result.informationMeasured;
			informationRatio=informationMeasured ? result.informationRatio : 0;
			rawScore=alignmentMarginMeasured ? result.rawScore : 0;
			denominatorSelf=alignmentMarginMeasured ? result.denominatorSelf : 0;
			querySpan=alignmentMarginMeasured ? result.querySpan : 0;
			referenceSpan=alignmentMarginMeasured ? result.referenceSpan : 0;
			alignmentIntervalAvailable=alignmentMarginMeasured && result.queryStart>=0;
			queryStart=alignmentIntervalAvailable ? result.queryStart : -1;
			queryEnd=alignmentIntervalAvailable ? result.queryEnd : -1;
			referenceStart=alignmentIntervalAvailable ? result.referenceStart : -1;
			referenceEnd=alignmentIntervalAvailable ? result.referenceEnd : -1;
			if(alignmentIntervalAvailable){
				require(queryEnd>=queryStart && referenceStart>=0 && referenceEnd>=referenceStart &&
					queryEnd-queryStart+1==querySpan && referenceEnd-referenceStart+1==referenceSpan &&
					referenceEnd<config.families[result.family].consensus.length(),
					"Winning alignment residue endpoints must match its measured spans and family reference");
			}
			if(alignmentMarginMeasured){
				final FamilyReference family=config.families[result.family];
				final double identityGate=config.margins==null ?
					Math.max(family.identityUpper,config.identityFloor) : config.margins.identity[result.family];
				final double blosumGate=config.margins==null ?
					Math.max(family.blosumFinal,config.blosumFloor) : config.margins.blosum[result.family];
				final double penalty=config.lengthPolicy==null ? 0 :
					FamilyLengthAcceptance.penalty(querySpan,referenceSpan,config.lengthAmplitude);
				alignmentMargin=normalizedAlignmentMargin(identity,blosum,identityGate+penalty,
					blosumGate+FamilyLengthAcceptance.BLOSUM_UNIT*penalty);
				require(alignmentMargin>0,"An alignment-accepted winner must strictly exceed an applied acceptance gate");
			}else{alignmentMargin=0;}
			validate();
		}
		/** Dimensionless winning-gate excess; uses the same rounded metrics and double gates as acceptance. */
		public static double normalizedAlignmentMargin(double identity,double blosum,double identityGate,double blosumGate){
			require(Double.isFinite(identity) && identity>=0 && identity<=100 && Double.isFinite(blosum) &&
				Double.isFinite(identityGate) && Double.isFinite(blosumGate),
				"Alignment margins need finite measured scores and applied gates");
			final double margin=Math.max(0,Math.max((identity-identityGate)/100,blosum-blosumGate));
			require(Double.isFinite(margin),"Alignment gate subtraction overflowed the finite margin");
			return margin;
		}
		public boolean assigned(){return familyId!=null;}
		/** Raw H-admitted list size before X/Y, topN and scalar/GC filters; legacy searches are unsupported. */
		public int hitAdmittedFamilyCount(){
			require(hitAdmittedFamilies>=0,"Raw H-admitted counts require the shared assignment path; legacy counts are unavailable");
			return hitAdmittedFamilies;
		}
		/** Unique collected rows before the hit floor; retained across evidence-cache reuse. */
		public int collectedFamilyCount(){
			require(collectedFamilies>=0,"Collected-family counts require the shared assignment path; legacy counts are unavailable");
			return collectedFamilies;
		}
		/** Collected rows rejected by the hit floor, before diagonal/rank/scalar/GC filtering. */
		public int hitRejectedFamilyCount(){
			require(hitRejectedFamilies>=0,"Hit-rejected counts require the shared assignment path; legacy counts are unavailable");
			return hitRejectedFamilies;
		}
		/** Shared production/replay score contribution; a rejected query contributes zero. */
		public float stopBonus(float scale,boolean marginMode){
			require(Float.isFinite(scale) && scale>=0,"Stop bonus scale must be finite and nonnegative");
			if(!assigned()){return 0;}
			if(!marginMode){return scale;}
			require(alignmentMarginMeasured,
				"Accepted stop lacks measured alignment margin; shortcuts cannot supply graded evidence");
			final double value=scale*alignmentMargin;
			require(Double.isFinite(value) && value>=0 && value<=Float.MAX_VALUE,
				"Scaled alignment margin exceeds the finite caller score range");
			return (float)value;
		}
		/** Independent information rule shared by ordinary calling and replay. */
		public float informationBonus(float scale){
			require(Float.isFinite(scale) && scale>=0,"Information bonus scale must be finite and nonnegative");
			if(!assigned() || scale==0){return 0;}
			require(informationMeasured,"Accepted stop lacks measured information; no flat-bonus or zero fallback is allowed");
			final double value=scale*Math.min(1,informationRatio);
			require(Double.isFinite(value) && value>=0 && value<=Float.MAX_VALUE,
				"Information bonus exceeded the finite caller score range");
			return (float)value;
		}
		private void validate(){
			if(rawHitFloor<0 || rawHitFloorMax<rawHitFloor || admittedFamilies<0 || terminal==null ||
					gcPairsChecked<0 || gcPairsRemoved<0 || gcPairsRemoved>gcPairsChecked ||
					ddlMatches<-1 || ddlMatches>1024 || ddlPosition<0 || dpAttempt<0 || dpAttempts<0 ||
					!Double.isFinite(score) || score<0 || score>1025 || !Float.isFinite(identity) ||
					identity<0 || identity>100 || !Float.isFinite(blosum) || (familyId==null)!=(rosterRank<0) ||
					(familyId==null)!=(liveFamilyOrdinal<0) || familyMembers<-1 ||
					(liveFamilyOrdinal<0 && familyMembers!=-1) ||
					(familyId!=null && !(familyMedianLength==-1 ||
						Double.isFinite(familyMedianLength) && familyMedianLength>0)) ||
					(familyId==null && familyMedianLength!=0) ||
					denominatorSelf<0 || (!alignmentMarginMeasured && (rawScore!=0 || denominatorSelf!=0)) ||
					(alignmentMarginMeasured && denominatorSelf<=0) ||
					querySpan<0 || referenceSpan<0 || (querySpan==0)!=(referenceSpan==0) ||
					!Double.isFinite(alignmentMargin) || alignmentMargin<0 || (!alignmentMarginMeasured && alignmentMargin!=0) ||
					!Double.isFinite(informationRatio) || informationRatio<0 || (!informationMeasured && informationRatio!=0)){
				throw new IllegalStateException("Callable assignment exposed invalid numeric state");
			}
		}
		public final String terminal, familyId;
		public final int rosterRank, liveFamilyOrdinal, ddlMatches, ddlPosition, dpAttempt, dpAttempts;
		/** Number of proteins in the winning live family, or -1 when no family was assigned. */
		public final long familyMembers;
		/** Median member amino-acid length of the winning live family, -1 if unavailable, or zero when unassigned. */
		public final double familyMedianLength;
		/** Ordinary-search work only; copied once before worker scratch is reused.
		 * shortlistCandidates is the ranked top cap before scalar filtering.
		 * Calls exclude unavailable calibration, short-input skips and cached providers.
		 * Ordinary first-passing search has zero or one accept. The explicit callback adapter's
		 * exhaustive/best-selected mode counts every callback-accepted pair, including nonwinners.
		 */
		public final int shortlistCandidates,alignmentCalls,alignmentAccepts,alignmentInputSkips,
			alignmentUnavailable,alignmentProviderCalls;
		/** Explicit decision-callback work, separate from ordinary alignments and optional diagnostics. */
		public final int refinementCalls,refinementRejected,refinementSkipped;
		/** Before-cap H admission from shared assignment; -1 explicitly marks the unsupported legacy path. */
		public final int hitAdmittedFamilies;
		/** Raw pool and hit-floor rejection counts; -1 marks unsupported legacy searches. */
		public final int collectedFamilies,hitRejectedFamilies;
		/** Existing post-scalar GC filter visits/removals for this search, not unique families.
		 * Visits include neutral small/missing-GC rows; cached policy replay adds no visits. */
		public final long gcPairsChecked,gcPairsRemoved;
		/** Configured minimum/maximum floors and exact admitted pool before ranking or scalar gates.
		 * A family-dependent policy has no single query floor; each candidate uses its own bound. */
		public final int rawHitFloor,rawHitFloorMax,admittedFamilies;
		public final boolean familyMeanAdmission;
		public final boolean familyHitFloorAdmission;
		public final double score;
		public final float identity, blosum;
		public final FamilyAlignmentMetric.State alignmentState;
		public final boolean scoreMeasured, identityMeasured, blosumMeasured;
		/** Zero is inert when unmeasured; shortcuts and rejected queries never fabricate alignment evidence. */
		public final double alignmentMargin;
		public final boolean alignmentMarginMeasured;
		/** Uncapped I/I0 of the primary winner; measured zero is usable evidence. */
		public final double informationRatio;
		public final boolean informationMeasured;
		public final int rawScore, denominatorSelf;
		/** Actual measured traceback span; zero only when no real DP alignment was assigned. */
		public final int querySpan, referenceSpan;
		/** True only when the accepted winner retained actual alignment residue bounds.
		 * A score-only provider or sketch shortcut cannot supply interval evidence. */
		public final boolean alignmentIntervalAvailable;
		/** Zero-based inclusive amino-acid residue bounds, or -1 when unavailable.
		 * These bound the alignment, including gaps; PODSUM token paths retain residue bounds,
		 * not a claim that every residue within the interval was paired. */
		public final int queryStart, queryEnd, referenceStart, referenceEnd;
	}

	private static final class CascadeAccumulator implements Accumulator<ProcessThread>{
		CascadeAccumulator(int unionFamilies){if(unionFamilies>0){counters.unionStats=new UnionStats(unionFamilies);}}
		@Override
		public void accumulate(ProcessThread pt){
			counters.add(pt.counters);
			success&=pt.success;
		}
		@Override
		public boolean success(){return success && failure.get()==null;}
		@Override
		public ReadWriteLock rwlock(){return rwlock;}
		final Counters counters=new Counters();
		final AtomicReference<Throwable> failure=new AtomicReference<Throwable>();
		final ReadWriteLock rwlock=new ReentrantReadWriteLock();
		boolean success=true;
	}

	private static final class ProcessThread extends Thread{
		ProcessThread(final int tid_,final Streamer input_,final ByteStreamWriter writer_,final ByteStreamWriter rankWriter_,
				final ByteStreamWriter auditWriter_,final SearchConfig config_,
				final AtomicReference<Throwable> sharedFailure_,final boolean stageCpu_){
			super("FamilyTailCascade-"+tid_);
			input=input_; writer=writer_; rankWriter=rankWriter_; auditWriter=auditWriter_; config=config_;
			sharedFailure=sharedFailure_; stageCpu=stageCpu_;
			if(config.union){counters.unionStats=new UnionStats(config.families.length);}
		}
		@Override
		public void run(){
			try{
				final StageCpu timing=stageCpu ? new StageCpu() : null;
				final Searcher searcher=timing==null ? new Searcher(config) : new TimedSearcher(config,timing);
				final Result result=new Result();
				final long workerStart=timing==null ? 0 : timing.now();
				for(ListNum<Read> batch=input.nextList(); batch!=null; batch=input.nextList()){
					final ByteBuilder out=new ByteBuilder();
					final ByteBuilder ranks=rankWriter==null ? null : new ByteBuilder();
					final ByteBuilder audit=auditWriter==null ? null : new ByteBuilder();
					try{
						if(sharedFailure.get()==null){
							final long start=System.nanoTime();
							try{process(batch,out,ranks,audit,searcher,result);}
							finally{counters.processNanos+=System.nanoTime()-start;}
						}
					}catch(Throwable t){
						out.clear();
						if(ranks!=null){ranks.clear();}
						if(audit!=null){audit.clear();}
						sharedFailure.compareAndSet(null,t);
					}finally{
						writer.add(out,batch.id);
						if(rankWriter!=null){rankWriter.add(ranks,batch.id);}
						if(auditWriter!=null){auditWriter.add(audit,batch.id);}
					}
				}
				if(timing!=null){
					counters.stageWorkerNanos=timing.now()-workerStart;
					counters.stageIndexNanos=timing.index;
					counters.stageShortlistNanos=timing.shortlist;
					counters.stageAlignmentNanos=timing.alignment;
				}
				success=(sharedFailure.get()==null);
			}catch(Throwable t){
				t.printStackTrace();
				KillSwitch.kill("FamilyTailCascade unrecoverable worker dispatch failure");
			}
		}
		private void process(final ListNum<Read> batch,final ByteBuilder out,final ByteBuilder ranks,final ByteBuilder audit,
				final Searcher searcher,final Result result){
			final ByteBuilder line=new ByteBuilder();
			counters.batches++;
			for(Read read : batch.list){
				if(read==null || read.bases==null || read.mate!=null){
					throw new IllegalArgumentException("FamilyTailCascade requires unpaired protein FASTA input");
				}
				final ProteinSequence query=new ProteinSequence(firstToken(read.id),read.bases);
				final byte[] raw=Arrays.copyOf(read.bases, query.length());
				counters.reads++; counters.residues+=query.length();
				if(config.union && config.unionQueries.putIfAbsent(query.id,Boolean.TRUE)!=null){
					throw new IllegalArgumentException("Duplicate union query ID: "+query.id);
				}
				searcher.search(raw,query,result,counters,config.union ? out : null);
				if(result.assigned()){counters.assigned++;}else{counters.rejected++;}
				if(!config.union){writeResult(out,line,result,query,config.families);}
				if(ranks!=null){writeRanks(ranks,result,query.id,config.top,config.families,config.scalarBounds!=null);}
				if(audit!=null){
					audit.append(query.id).tab().append(result.terminal).tab().append(result.ddlActive).tab()
						.append(result.cosineWindow).tab().append(result.dpShortlist).tab().append(result.dpAttempts).tab()
						.append(result.identityRejects).tab().append(result.blosumRejects).tab()
						.append(result.cosineWindow>0 && result.dpAttempts>0 ? "true" : "false");
					if(config.floorAudit){
						if(result.deferredFamily<0){audit.append("\tNA\tNA\tNA\tNA");}
						else{audit.tab().append(config.families[result.deferredFamily].id).tab()
							.append(Float.toString(result.deferredIdentity)).tab().append(Float.toString(result.deferredBlosum)).tab()
							.append(result.deferredBlosumPass ? "true" : "false");}
					}
					audit.nl();
				}
			}
		}
		final Streamer input;
		final ByteStreamWriter writer,rankWriter,auditWriter;
		final SearchConfig config;
		final boolean stageCpu;
		final AtomicReference<Throwable> sharedFailure;
		final Counters counters=new Counters();
		boolean success=false;
	}

	private static void writeResult(final ByteBuilder out,final ByteBuilder line,final Result result,
			final ProteinSequence query,final FamilyReference[] families){
		line.clear().append(query.id).tab().append(result.assigned() ? "assigned" : "no_hit").tab();
		if(result.assigned()){
			final FamilyReference family=families[result.family];
			line.append(family.id).tab().append(family.rank).tab().append(result.ddl).tab();
			if(result.combinedMeasured){line.append(Double.toString(result.combinedCosine));}
			else if(result.cosineMeasured){line.append(Float.toString(result.cosine));}
			else{line.append("NA");}
			line.tab();
			if(result.dpAttempt>0){line.append(Float.toString(result.identity)).tab().append(Float.toString(result.blosum));}
			else{line.append("NA\tNA");}
		}else{line.append("NA\tNA\tNA\tNA\tNA\tNA");}
		out.append(line).nl();
	}

	private static void writeRanks(ByteBuilder out,Result result,String query,int top,FamilyReference[] families,
			boolean combined){
		out.append(query).tab().append(result.truth==null ? "NA" : result.truth.family).tab()
			.append(TRUTH_STATUS[result.boundary]).tab().append(result.windowSize).tab().append(top);
		// Keep the original15 fields in place; the fourth mode is appended after DP attribution.
		for(int mode=0; mode<3; mode++){
			out.tab();
			if(result.truthRanks[mode]==0){out.append("NA");}else{out.append(result.truthRanks[mode]);}
		}
		for(int mode=0; mode<3; mode++){out.tab().append(TRUTH_STATUS[truthStatus(result,mode,top)]);}
		out.tab().append(result.assigned() ? families[result.family].id : "NA").tab();
		if(result.assigned()){
			out.append(result.ddlPosition).tab();
			if(result.dpAttempt==0){out.append("NA");}else{out.append(result.dpAttempt);}
		}else{out.append("NA\tNA");}
		out.tab().append(result.dpAttempts).tab();
		if(result.truthRanks[3]==0){out.append("NA");}else{out.append(result.truthRanks[3]);}
		out.tab().append(TRUTH_STATUS[truthStatus(result,3,top)]);
		if(combined){
			out.tab(); if(result.truthRanks[4]==0){out.append("NA");}else{out.append(result.truthRanks[4]);}
			out.tab().append(TRUTH_STATUS[truthStatus(result,4,top)]);
		}
		out.nl();
	}

	private static int truthStatus(Result result,int mode,int top){
		return result.boundary<4 ? result.boundary : result.truthRanks[mode]<=top ? 5 : 4;
	}

	private static boolean precedes(float score,int rank,float targetScore,int targetRank){
		final int order=Float.compare(score,targetScore);
		return order>0 || (order==0 && rank<targetRank);
	}

	private static boolean precedes(double score,int rank,double targetScore,int targetRank){
		final int order=Double.compare(score,targetScore);
		return order>0 || (order==0 && rank<targetRank);
	}

	static final class Truth{
		Truth(String family_,int ordinal_){family=family_; ordinal=ordinal_;}
		final String family;
		final int ordinal;
	}

	/** Retain exact tokens once; the map is immutable while worker threads read it. */
	static HashMap<String,Truth> loadTruth(Path file,FamilyReference[] families){
		final HashMap<String,Truth> result=new HashMap<String,Truth>();
		if(file==null){return result;}
		final HashMap<String,Integer> ordinals=new HashMap<String,Integer>();
		for(int i=0; i<families.length; i++){ordinals.put(families[i].id,i);}
		final ByteFile reader=ByteFile.makeByteFile(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(reader,"query_id\texpected_family_id");
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				lp.set(line);
				if(lp.terms()!=2){throw new IllegalArgumentException("Malformed truth row: require two tokens");}
				final String query=lp.parseString(0),family=lp.parseString(1);
				truthToken(query); truthToken(family);
			final Integer ordinal=ordinals.get(family);
				if(result.put(query,new Truth(family,ordinal==null ? -1 : ordinal.intValue()))!=null){
					throw new IllegalArgumentException("Duplicate truth query ID: "+query);
				}
			}
		}finally{if(reader.close()){throw new IllegalStateException("Truth map read failed");}}
		return result;
	}

	private static void truthToken(String token){
		if(token==null || token.isEmpty()){throw new IllegalArgumentException("Empty truth ID");}
		for(int i=0; i<token.length(); i++){
			if(token.charAt(i)<=32 || token.charAt(i)>=127){throw new IllegalArgumentException("Malformed truth ID: "+token);}
		}
	}

	static final class SearchConfig{
		SearchConfig(DDLFamilySearch.Index index_,FamilyReference[] families_,int top_,
				double ddlReject_,int ddlAccept_,ProteinKmerGeometry geometry_,long seed_,int width_,
				CosineMode cosineMode_,RankingFeatures features_,HashMap<String,Truth> truth_,
				ScalarBounds scalarBounds_,boolean union_,boolean scalarGates_,float identityFloor_,
				float blosumFloor_,boolean floorAudit_,boolean candidateOnly_,boolean positional_,
				int partitions_,int overlap_,DDLPentamerBlacklist blacklist_,boolean compactFamilyReferences_){
			this(index_,families_,top_,ddlReject_,ddlAccept_,geometry_,seed_,width_,cosineMode_,features_,truth_,scalarBounds_,
				union_,scalarGates_,identityFloor_,blosumFloor_,floorAudit_,candidateOnly_,
				positional_ ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN,partitions_,overlap_,
				blacklist_,compactFamilyReferences_);
		}
		SearchConfig(DDLFamilySearch.Index index_,FamilyReference[] families_,int top_,
				double ddlReject_,int ddlAccept_,ProteinKmerGeometry geometry_,long seed_,int width_,
				CosineMode cosineMode_,RankingFeatures features_,HashMap<String,Truth> truth_,
				ScalarBounds scalarBounds_,boolean union_,boolean scalarGates_,float identityFloor_,
				float blosumFloor_,boolean floorAudit_,boolean candidateOnly_,
				ProteinPositionMode positionMode_,int partitions_,int overlap_,DDLPentamerBlacklist blacklist_,
				boolean compactFamilyReferences_){
			this(index_,families_,top_,ddlReject_,ddlAccept_,geometry_,seed_,width_,cosineMode_,features_,truth_,scalarBounds_,
				union_,scalarGates_,identityFloor_,blosumFloor_,floorAudit_,candidateOnly_,positionMode_,partitions_,overlap_,
				blacklist_,compactFamilyReferences_,null);
		}
		/** All-hit diagnostic views retain the same optional scalar binding as their source classifier. */
		SearchConfig(DDLFamilySearch.Index index_,FamilyReference[] families_,int top_,
				double ddlReject_,int ddlAccept_,ProteinKmerGeometry geometry_,long seed_,int width_,
				CosineMode cosineMode_,RankingFeatures features_,HashMap<String,Truth> truth_,
				ScalarBounds scalarBounds_,boolean union_,boolean scalarGates_,float identityFloor_,
				float blosumFloor_,boolean floorAudit_,boolean candidateOnly_,
				ProteinPositionMode positionMode_,int partitions_,int overlap_,DDLPentamerBlacklist blacklist_,
				boolean compactFamilyReferences_,FamilyMemberScalarMeans memberScalarMeans_){
			this(index_,families_,top_,ddlReject_,ddlAccept_,geometry_,seed_,width_,cosineMode_,features_,truth_,scalarBounds_,
				union_,scalarGates_,identityFloor_,blosumFloor_,floorAudit_,candidateOnly_,positionMode_,partitions_,overlap_,
				blacklist_,compactFamilyReferences_,memberScalarMeans_,FamilyAlignmentMetric.LEGACY);
		}
		SearchConfig(DDLFamilySearch.Index index_,FamilyReference[] families_,int top_,
				double ddlReject_,int ddlAccept_,ProteinKmerGeometry geometry_,long seed_,int width_,
				CosineMode cosineMode_,RankingFeatures features_,HashMap<String,Truth> truth_,
				ScalarBounds scalarBounds_,boolean union_,boolean scalarGates_,float identityFloor_,
				float blosumFloor_,boolean floorAudit_,boolean candidateOnly_,
				ProteinPositionMode positionMode_,int partitions_,int overlap_,DDLPentamerBlacklist blacklist_,
				boolean compactFamilyReferences_,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyAlignmentMetric alignmentMetric_){
			require(Float.isFinite(identityFloor_) && Float.isFinite(blosumFloor_),
				"Accept floors must be finite");
			require(positionMode_!=null,"Classifier mode must match the validated replacement profiles and query sketches");
			require(alignmentMetric_!=null,"Classifier must retain its calibrated alignment metric");
			index=index_; families=families_; top=top_; ddlReject=ddlReject_;
			ddlAccept=ddlAccept_; geometry=geometry_; k=geometry.k(); seed=seed_; width=width_; cosineMode=cosineMode_;
			features=features_; truth=truth_;
			scalarBounds=scalarBounds_;
			memberScalarMeans=memberScalarMeans_;
			consensusIndex=null; overlayIndex=null; consensusRows=consensusPositions=null;
			directConsensusRows=null; directConsensusLongRows=null; diagonalRowGeometry=null;
			consensusDiagonal=false; consensusGraded=false;
			consensusDiagonalTolerance=2;
			assignmentMemberWeight=1; assignmentConsensusWeight=1; assignmentDiagonalWeight=0;
			diagonalFilterHits=diagonalFilterSpan=0;
			diagonalStreakMode=DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS;
			diagonalGraduated=DDLDimerDiagonal.DEFAULT_GRADUATED;
			diagonalFilterTiered=false; diagonalFilterBelowHits=0;
			queryCoverage=0; queryCoverageRoutes=FamilyAssignmentOptions.QueryCoverageRoutes.IDENTITY; sharedAssignment=false;
			union=union_; unionQueries=union ? new java.util.concurrent.ConcurrentHashMap<String,Boolean>() : null;
			scalarGates=scalarGates_;
			candidateOnly=candidateOnly_;
			positionMode=positionMode_; positional=positionMode.positional();
			partitions=partitions_; overlap=overlap_;
			ddl.ProteinBlacklistPolicy.requireStored(geometry,blacklist_==null ? null : blacklist_.sha80());
			blacklist=ddl.ProteinBlacklistPolicy.resolve(geometry,blacklist_);
			alignmentMetric=alignmentMetric_;
			identityFloor=identityFloor_; blosumFloor=blosumFloor_; floorAudit=floorAudit_;
			identityLowerReduction=0;
			margins=null;
			gateComparison=null;
			lengthRanking=null;lengthMode=FamilyLengthScore.Mode.OFF;heuristicRanking=null;inverseRarityRanking=null;
			familyGcPenalty=null;
			familyGcRecipeBound=false;
			lengthScaledShortAdmission=false;
			familyAdmission=null;
			hitFloors=null;
			lengthPolicy=null;lengthAmplitude=0;
			monomerSpectra=features!=RankingFeatures.DIMER || truth!=null ?
				(compactFamilyReferences_ ? new float[families.length][] : new float[families.length][MONOMER_WIDTH]) : null;
			monomerNorms=monomerSpectra==null ? null : new float[families.length];
			if(monomerSpectra!=null){
				// Shared immutable cache: do not repeat family row sums in each worker or per query.
				for(int i=0; i<families.length; i++){
					if(compactFamilyReferences_){
						if(families[i].spectrum.length!=MONOMER_WIDTH){
							throw new IllegalArgumentException("Compact family reference has non-projected spectrum: "+families[i].id);
						}
						monomerSpectra[i]=families[i].spectrum;
						monomerNorms[i]=families[i].spectrumNorm;
					}else{
						dimerRowSums(families[i].spectrum,monomerSpectra[i]);
						monomerNorms[i]=norm(monomerSpectra[i]);
					}
				}
			}
			centeredSpectra=features==RankingFeatures.CENTERED_MONOMER || truth!=null ?
				new float[families.length][MONOMER_WIDTH] : null;
			background=centeredSpectra==null ? null : monomerBackground(families,monomerSpectra);
			centeredNorms=centeredSpectra==null ? null : new float[families.length];
			if(centeredSpectra!=null){
				for(int i=0; i<families.length; i++){
					centerMonomers(monomerSpectra[i],background,centeredSpectra[i]);
					centeredNorms[i]=norm(centeredSpectra[i]);
				}
			}
			combinedSpectra=scalarBounds==null ? null : new double[families.length][COMBINED_WIDTH];
			combinedNorms=scalarBounds==null ? null : new double[families.length];
			fillCombined();
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_){
			this(source,families_,margins_,source.lengthRanking,source.lengthMode);
		}
		private SearchConfig(SearchConfig source,FamilyGcPenalty penalty,boolean recipeBound){
			this(source,source.families,source.margins,source.lengthRanking,source.lengthMode,source.memberScalarMeans,
				source.heuristicRanking,source.inverseRarityRanking,source.lengthScaledShortAdmission,source.familyAdmission,
				source.hitFloors,source.index,source.blacklist,source.identityLowerReduction,source.lengthPolicy,
				source.alignmentMetric,source.lengthAmplitude,penalty,recipeBound);
		}
		private SearchConfig(SearchConfig source,double queryCoverage_,
				FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes_){
			this(source,source.families,source.margins,source.lengthRanking,source.lengthMode,source.memberScalarMeans,
				source.heuristicRanking,source.inverseRarityRanking,source.lengthScaledShortAdmission,
				source.familyAdmission,source.hitFloors,source.index,source.blacklist,source.identityLowerReduction,
				source.lengthPolicy,source.alignmentMetric,source.lengthAmplitude,source.familyGcPenalty,
				source.familyGcRecipeBound);
			queryCoverage=queryCoverage_;
			queryCoverageRoutes=queryCoverageRoutes_;
		}
		private SearchConfig(SearchConfig source,FamilyLengthScore binding,FamilyLengthScore.Mode mode){
			this(source,source.families,source.margins,binding,mode);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode){
			this(source,families_,margins_,binding,mode,source.memberScalarMeans);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,source.heuristicRanking);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,source.inverseRarityRanking);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				FamilyInverseRarityScore inverseRarityRanking_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,inverseRarityRanking_,
				source.lengthScaledShortAdmission,source.familyAdmission,source.hitFloors,source.index,source.blacklist);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				boolean lengthScaledShortAdmission_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,
				lengthScaledShortAdmission_,source.familyAdmission);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,
				lengthScaledShortAdmission_,familyAdmission_,source.hitFloors);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,source.index,source.blacklist);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_,
				DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,source.inverseRarityRanking,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,source.identityLowerReduction);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_,
				DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_,float identityLowerReduction_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,source.inverseRarityRanking,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,identityLowerReduction_,
				source.lengthPolicy,source.alignmentMetric,source.lengthAmplitude);
		}
		/** Reuse matrix-independent index/ranking arrays, retaining every original gate and policy. */
		private SearchConfig(SearchConfig source,FamilyAlignmentMetric metric){
			this(source, metric, false);
		}
		/** Only the explicit HEADS experiment may retain terminal fitted gates across a geometry change. */
		private SearchConfig(SearchConfig source,FamilyAlignmentMetric metric,boolean headFreeEnd){
			this(source,source.families,source.margins,source.lengthRanking,source.lengthMode,source.memberScalarMeans,
				source.heuristicRanking,source.inverseRarityRanking,source.lengthScaledShortAdmission,
				source.familyAdmission,source.hitFloors,
				source.index,source.blacklist,source.identityLowerReduction,source.lengthPolicy,metric,source.lengthAmplitude,
				source.familyGcPenalty,source.familyGcRecipeBound,headFreeEnd);
		}
		private SearchConfig(SearchConfig source,FamilyLengthPolicy lengthPolicy_){
			this(source,lengthPolicy_,lengthPolicy_.amplitude());
		}
		private SearchConfig(SearchConfig source,FamilyLengthPolicy lengthPolicy_,float lengthAmplitude_){
			this(source,source.families,source.margins,source.lengthRanking,source.lengthMode,source.memberScalarMeans,
				source.heuristicRanking,source.inverseRarityRanking,source.lengthScaledShortAdmission,
				source.familyAdmission,source.hitFloors,source.index,
				source.blacklist,source.identityLowerReduction,lengthPolicy_,
				new FamilyAlignmentMetric(source.alignmentMetric.mode,FamilyLengthAcceptance.MIN_OVERLAP,
					source.alignmentMetric.scoring,source.alignmentMetric.minimumPaired),lengthAmplitude_);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				FamilyInverseRarityScore inverseRarityRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_,
				DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,inverseRarityRanking_,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,source.identityLowerReduction);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				FamilyInverseRarityScore inverseRarityRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_,
				DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_,float identityLowerReduction_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,inverseRarityRanking_,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,identityLowerReduction_,
				source.lengthPolicy,source.alignmentMetric,source.lengthAmplitude);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,
				FamilyInverseRarityScore inverseRarityRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,FamilyHitFloorVector hitFloors_,
				DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_,float identityLowerReduction_,
				FamilyLengthPolicy lengthPolicy_,FamilyAlignmentMetric alignmentMetric_,float lengthAmplitude_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,inverseRarityRanking_,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,identityLowerReduction_,
				lengthPolicy_,alignmentMetric_,lengthAmplitude_,source.familyGcPenalty,source.familyGcRecipeBound);
		}
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,FamilyInverseRarityScore inverseRarityRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,
				FamilyHitFloorVector hitFloors_,DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_,
				float identityLowerReduction_,FamilyLengthPolicy lengthPolicy_,FamilyAlignmentMetric alignmentMetric_,
				float lengthAmplitude_,FamilyGcPenalty familyGcPenalty_,
				boolean familyGcRecipeBound_){
			this(source,families_,margins_,binding,mode,memberScalarMeans_,heuristicRanking_,inverseRarityRanking_,
				lengthScaledShortAdmission_,familyAdmission_,hitFloors_,index_,blacklist_,identityLowerReduction_,
				lengthPolicy_,alignmentMetric_,lengthAmplitude_,familyGcPenalty_,familyGcRecipeBound_,false);
		}
		/** Copies the existing immutable search state; the narrow free-end view preserves even terminal gates. */
		private SearchConfig(SearchConfig source,FamilyReference[] families_,EvaluationMargins margins_,
				FamilyLengthScore binding,FamilyLengthScore.Mode mode,FamilyMemberScalarMeans memberScalarMeans_,
				FamilyHeuristicScore heuristicRanking_,FamilyInverseRarityScore inverseRarityRanking_,
				boolean lengthScaledShortAdmission_,FamilyLengthAdmission familyAdmission_,
				FamilyHitFloorVector hitFloors_,DDLFamilySearch.Index index_,DDLPentamerBlacklist blacklist_,
				float identityLowerReduction_,FamilyLengthPolicy lengthPolicy_,FamilyAlignmentMetric alignmentMetric_,
				float lengthAmplitude_,FamilyGcPenalty familyGcPenalty_,boolean familyGcRecipeBound_,boolean headFreeEnd){
			require(!headFreeEnd || source.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_LEFT_TRIM_RIGHT_ALIGNED_QUERY &&
				alignmentMetric_.mode==FamilyAlignmentMetric.Mode.FREE_END_OVERHANG_ALIGNED_QUERY &&
				alignmentMetric_.scoring.same(source.alignmentMetric.scoring) &&
				alignmentMetric_.minimumSpan==source.alignmentMetric.minimumSpan &&
				alignmentMetric_.minimumPaired==source.alignmentMetric.minimumPaired &&
				families_==source.families && margins_==source.margins && index_==source.index,
				"Free-end derivation preserves the actual parent families, gates, index and score/span units");
			require(headFreeEnd || source.margins==null || !source.margins.scaledPodsum && source.margins.identityMaxima==null &&
				!source.margins.identityGlobalOnly && !source.margins.negativePercentile,
				"Converted scoring and identity-maximum evaluation are terminal views; apply other policies to the parent first");
			require(Float.isFinite(identityLowerReduction_) && identityLowerReduction_>=0,
				"Identity lower reduction must be finite and nonnegative");
			index=index_; families=families_; top=source.top; ddlReject=source.ddlReject;
			ddlAccept=source.ddlAccept; geometry=source.geometry; k=source.k; seed=source.seed; width=source.width;
			cosineMode=source.cosineMode; features=source.features; truth=source.truth;
			scalarBounds=source.scalarBounds;
			memberScalarMeans=memberScalarMeans_;
			consensusIndex=source.consensusIndex;
			consensusRows=source.consensusRows;
			consensusPositions=source.consensusPositions;
			directConsensusRows=source.directConsensusRows;
			directConsensusLongRows=source.directConsensusLongRows;
			diagonalRowGeometry=source.diagonalRowGeometry;
			pseudoRank=source.pseudoRank;pseudoWeight=source.pseudoWeight;
			diagonalRowBuildNanos=source.diagonalRowBuildNanos;
			overlayIndex=source.overlayIndex;
			sumAdmission=source.sumAdmission;
			if(sumAdmission!=null){
				require(index==source.index && families.length==sumAdmission.size() &&
					familyAdmission_==null && hitFloors_==null && !lengthScaledShortAdmission_,
					"Summed occupancy floors retain their indexed roster and cannot combine admission policies");
			}
			consensusDiagonal=source.consensusDiagonal;
			consensusGraded=source.consensusGraded;
			consensusDiagonalTolerance=source.consensusDiagonalTolerance;
			assignmentMemberWeight=source.assignmentMemberWeight;
			assignmentConsensusWeight=source.assignmentConsensusWeight;
			assignmentDiagonalWeight=source.assignmentDiagonalWeight;
			diagonalFilterHits=source.diagonalFilterHits;
			diagonalFilterSpan=source.diagonalFilterSpan;
			diagonalStreakMode=source.diagonalStreakMode;
			diagonalGraduated=source.diagonalGraduated;
			diagonalFilterTiered=source.diagonalFilterTiered;
			diagonalFilterBelowHits=source.diagonalFilterBelowHits;
			queryCoverage=source.queryCoverage;
			queryCoverageRoutes=source.queryCoverageRoutes;
			sharedAssignment=source.sharedAssignment;
			fixedOrdinaryPolicy=source.fixedOrdinaryPolicy;
			union=source.union; unionQueries=union ? new java.util.concurrent.ConcurrentHashMap<String,Boolean>() : null;
			scalarGates=source.scalarGates;
			candidateOnly=source.candidateOnly;
			positionMode=source.positionMode; positional=source.positional;
			partitions=source.partitions; overlap=source.overlap;
			ddl.ProteinBlacklistPolicy.requireStored(geometry,blacklist_==null ? null : blacklist_.sha80());
			blacklist=ddl.ProteinBlacklistPolicy.resolve(geometry,blacklist_);
			alignmentMetric=alignmentMetric_;
			identityFloor=source.identityFloor; blosumFloor=source.blosumFloor; floorAudit=source.floorAudit;
			identityLowerReduction=identityLowerReduction_;
			margins=margins_;
			gateComparison=source.gateComparison;
			lengthRanking=binding;lengthMode=mode;
			heuristicRanking=heuristicRanking_==null || index==source.index ?
				heuristicRanking_ : heuristicRanking_.rebindIndex(this);
			inverseRarityRanking=inverseRarityRanking_;
			familyGcPenalty=familyGcPenalty_;
			familyGcRecipeBound=familyGcRecipeBound_;
			require(!familyGcRecipeBound || familyGcPenalty!=null,
				"A GC recipe certificate requires the exact loaded penalty binding");
			if(familyGcPenalty!=null){
				familyGcPenalty.requireRoster(families);
				require(heuristicRanking!=null && heuristicRanking.armName().equals("hitfourth_h020_c150") &&
					binding==null && mode==FamilyLengthScore.Mode.OFF && inverseRarityRanking==null &&
					memberScalarMeans==null && lengthPolicy_==null && hitFloors_==null && familyAdmission_==null &&
					!lengthScaledShortAdmission_ && !union && truth==null && !candidateOnly,
					"Derived GC views preserve the released heuristic and cannot silently combine experimental "+
						"ranking/admission policies");
			}
			lengthScaledShortAdmission=lengthScaledShortAdmission_;
			familyAdmission=familyAdmission_;
			hitFloors=hitFloors_;
			lengthPolicy=lengthPolicy_;lengthAmplitude=lengthPolicy==null ? 0 : lengthAmplitude_;
			if(hitFloors!=null){
				require(hitFloors.boundToPolicy(source) && hitFloors.boundTo(families) && families==source.families &&
					margins==source.margins && heuristicRanking==source.heuristicRanking &&
					inverseRarityRanking==source.inverseRarityRanking,
					"Family-floor views preserve the exact roster, ranking and margins; set those policies before attaching floors");
				require(familyAdmission==null && !lengthScaledShortAdmission &&
					geometry.isExact(5) && width==1024 && seed==0 && ddlReject==6 && ddlAccept==1025 && top==50 &&
					positionMode==ProteinPositionMode.FIXED && partitions==4 && overlap==2 &&
					!index.usesPruning() && !index.usesDirectCompletion(),
					"Family floors require the fixed-six K5/P4/O2/1024 parent with exhaustive indexing, top50 and disabled shortcuts");
				require(binding==null && mode==FamilyLengthScore.Mode.OFF && memberScalarMeans==null &&
					heuristicRanking!=null && heuristicRanking.armName().equals("hitfourth_h020_c150") &&
					features==RankingFeatures.COMBINED25 && cosineMode==CosineMode.RANKING && scalarBounds!=null && scalarGates &&
					alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY &&
					alignmentMetric.minimumSpan==28 &&
					inverseRarityRanking==null && !union && truth==null && !candidateOnly && !floorAudit,
					"Family floors preserve the released short-family metric, scalars and common pivot; "+
						"diagnostic and fitted-ranking modes are separate");
				for(FamilyReference family:families){
					require(family.members>0 && family.members<=Long.MAX_VALUE/99 &&
						family.residues>=40*family.members && family.residues<=99*family.members,
						"Family floors are released only for retained-member totals within forty through "+
							"ninety-nine residues per member");
				}
			}
			require(familyAdmission==null || !lengthScaledShortAdmission && familyAdmission.boundTo(families),
				"Family-mean and query-length admission cannot be combined; family counts must retain their bound roster");
			if(lengthScaledShortAdmission || familyAdmission!=null){
				require(geometry.isExact(5) && width==1024 && seed==0 && ddlReject==6 && ddlAccept==1025 &&
					top==50 && positionMode==ProteinPositionMode.FIXED && partitions==4 && overlap==2 &&
					!index.usesPruning() && !index.usesDirectCompletion(),
					"Length-based admission requires the released exact-K5/P4/O2/1024 policy, fixed6 anchor, "+
						"top50, disabled shortcut and exhaustive index");
				require(binding==null && mode==FamilyLengthScore.Mode.OFF &&
					(heuristicRanking==null || heuristicRanking.armName().equals("hitfourth_h020_c150")) && memberScalarMeans==null &&
					features==RankingFeatures.COMBINED25 && cosineMode==CosineMode.RANKING && scalarBounds!=null &&
					inverseRarityRanking==null &&
					!union && truth==null && !candidateOnly,
					"Length-based admission preserves old combined25 arrays and permits only the released pivot; "+
						"no calibration, diagnostic or learned policies");
			}
			if(lengthPolicy!=null){
				FamilyLengthAcceptance.validateAmplitude(lengthAmplitude);
				require(alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY &&
					alignmentMetric.minimumSpan==FamilyLengthAcceptance.MIN_OVERLAP,
					"Length policy requires explicit transient span28 aligned-query measurement");
				require(binding==null && mode==FamilyLengthScore.Mode.OFF && memberScalarMeans==null &&
					familyAdmission==null && hitFloors==null && !lengthScaledShortAdmission &&
					(margins==null || Double.compare(margins.scale,.985)==0) &&
					(heuristicRanking==null || heuristicRanking.armName().equals("hitfourth_h020_c150")) &&
					identityLowerReduction==0 && inverseRarityRanking==null &&
					!index.usesPruning() && !index.usesDirectCompletion() &&
					ddlAccept>width && cosineMode!=CosineMode.FULL && !floorAudit && !union && truth==null && !candidateOnly,
					"Length policy preserves frozen gates and permits only the released common-pivot ranking");
			}
			require(heuristicRanking==null || binding==null && heuristicRanking.boundTo(this),
				"Derived caller views must preserve the exact heuristic roster and cannot add a learned ranking model");
			monomerSpectra=source.monomerSpectra; monomerNorms=source.monomerNorms;
			centeredSpectra=source.centeredSpectra; centeredNorms=source.centeredNorms; background=source.background;
			if(memberScalarMeans==source.memberScalarMeans){
				combinedSpectra=source.combinedSpectra; combinedNorms=source.combinedNorms;
				require(memberScalarMeans==null || memberScalarMeans.boundTo(this),
					"Derived member-mean views must retain the bound rank/identity/count roster");
			}else{
				combinedSpectra=new double[families.length][COMBINED_WIDTH]; combinedNorms=new double[families.length];
				fillCombined();
			}
			require(inverseRarityRanking==null || binding==null && inverseRarityRanking.boundTo(this),
				"Derived caller views must preserve the exact inverse-rarity roster and cannot add a learned ranking model");
		}
		/** The fitted metric contract permits fixed-coordinate P4/O2 profiles and their plain sibling. */
		boolean releasedMetricProfileGeometry(){
			return positionMode==ProteinPositionMode.PLAIN ||
				positionMode.fixedCoordinates() && partitions==4 && overlap==2;
		}
		private int maxDdlScore(){return consensusIndex==null ? width : 2*width;}
		/** Build immutable normalized family vectors once; query scalar arithmetic is unchanged. */
		private void fillCombined(){
			require(memberScalarMeans==null || scalarBounds!=null && features==RankingFeatures.COMBINED25 &&
				cosineMode==CosineMode.RANKING && memberScalarMeans.boundTo(this),
				"Member means require combined25 ranking and the exact bound family roster; "+
					"dimer gates must not consume these vectors");
			if(combinedSpectra==null){return;}
			assert(features==RankingFeatures.COMBINED25 && cosineMode==CosineMode.RANKING) :
				"Combined vectors must never reach dimer-calibrated cosine gates";
			final double[] rawMeans=memberScalarMeans==null ? null : new double[ConsensusScalars.SCALAR_COUNT];
			for(int i=0;i<families.length;i++){
				if(memberScalarMeans==null){
					// Historical comparison/default path; explicit member-mean views repair the scalar coordinates.
					scalarBounds.combine(monomerSpectra[i],families[i].consensusRaw,false,combinedSpectra[i]);
				}else{
					memberScalarMeans.copyMeans(i,rawMeans);
					scalarBounds.combineComputed(monomerSpectra[i],false,rawMeans,ConsensusScalars.ALL_DEFINED,combinedSpectra[i]);
				}
				combinedNorms[i]=combinedNorm(combinedSpectra[i]);
			}
		}
		SearchConfig withFamilies(FamilyReference[] families_){
			require(alignmentMetric.mode!=FamilyAlignmentMetric.Mode.FREE_END_OVERHANG_ALIGNED_QUERY,
				"Free-end evaluation cannot replace its frozen family references");
			require(hitFloors==null,"Family-floor views cannot replace their frozen reference gates or membership");
			require(lengthPolicy==null,"A length-penalty deployment view cannot replace its frozen reference gates");
			require(familyAdmission==null,
				"Family-mean admission must not silently retain floors while replacing reference membership");
			require(!lengthScaledShortAdmission,"The length-scaled admission study does not authorize family recalibration");
			require(families_!=null && families_.length==families.length,"Updated classifier roster width changed");
			require(margins==null,"Calibration cannot silently discard an evaluation-only margin policy");
			require(lengthRanking==null,"Frozen learned ranking does not authorize per-family calibration updates");
			require(inverseRarityRanking==null,"Inverse-rarity ranking does not authorize per-family calibration updates");
			require(heuristicRanking==null || !alignmentMetric.same(FamilyAlignmentMetric.LEGACY) &&
				heuristicRanking.armName().equals("hitfourth_h020_c150"),
				"Only metric-bound common-pivot calibration may retain a frozen caller heuristic across gate updates");
			return new SearchConfig(this,families_,null);
		}
		final DDLFamilySearch.Index index;
		DDLFamilySearch.Index consensusIndex;
		DDLFamilySearch.Index overlayIndex;
		char[][] consensusRows,consensusPositions;
		int[][] directConsensusRows;
		FamilyAssignmentOptions.PseudoRank pseudoRank=FamilyAssignmentOptions.PseudoRank.OFF;
		double pseudoWeight;
		long diagonalRowBuildNanos;
		long[][] directConsensusLongRows;
		ProteinKmerGeometry diagonalRowGeometry;
		/** Immutable formula-derived cache, initialized before publication and preserved by policy views. */
		FamilySumAdmission sumAdmission;
		final FamilyReference[] families;
		final ProteinKmerGeometry geometry;
		final int top, ddlAccept, k, width, partitions, overlap;
		final double ddlReject;
		final DDLPentamerBlacklist blacklist;
		final FamilyAlignmentMetric alignmentMetric;
		final long seed;
		final CosineMode cosineMode;
		final float[][] monomerSpectra,centeredSpectra;
		final float[] monomerNorms,centeredNorms,background;
		final ScalarBounds scalarBounds;
		final FamilyMemberScalarMeans memberScalarMeans;
		final double[][] combinedSpectra;
		final double[] combinedNorms;
		final RankingFeatures features;
		final HashMap<String,Truth> truth;
		final boolean union,scalarGates,floorAudit,candidateOnly,positional;
		boolean consensusDiagonal;
		boolean consensusGraded;
		int consensusDiagonalTolerance;
		double assignmentMemberWeight,assignmentConsensusWeight,assignmentDiagonalWeight;
		/** Null on every existing fitted/default path; installed only by resident structural loading. */
		FixedOrdinaryPolicy fixedOrdinaryPolicy;
		int diagonalFilterHits,diagonalFilterSpan;
		DDLDimerDiagonal.Mode diagonalStreakMode;
		DDLDimerDiagonal.GraduatedParameters diagonalGraduated;
		boolean diagonalFilterTiered;
		double diagonalFilterBelowHits;
		double queryCoverage;
		FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes;
		boolean sharedAssignment;
		final ProteinPositionMode positionMode;
		final float identityFloor,blosumFloor,identityLowerReduction;
		final EvaluationMargins margins;
			AlignmentGateComparison gateComparison;
		final FamilyLengthScore lengthRanking;
		final FamilyLengthScore.Mode lengthMode;
		final FamilyHeuristicScore heuristicRanking;
		final FamilyGcPenalty familyGcPenalty;
		final boolean familyGcRecipeBound;
		final FamilyInverseRarityScore inverseRarityRanking;
		final boolean lengthScaledShortAdmission;
		final FamilyLengthAdmission familyAdmission;
		final FamilyHitFloorVector hitFloors;
		final FamilyLengthPolicy lengthPolicy;
		final float lengthAmplitude;
		final java.util.concurrent.ConcurrentHashMap<String,Boolean> unionQueries;
	}

	/** Worker-local raw maxima; merge is order-independent. No baseline counts or margins here. */
	private static final class UnionStats{
		UnionStats(int size){
			counts=new long[size]; identity=new double[size]; blosum=new double[size];
		}
		void observe(int ordinal,FamilyCalibration.Metrics metrics){
			if(!Double.isFinite(metrics.identityPct) || metrics.identityPct<0 || metrics.identityPct>100 ||
					!Double.isFinite(metrics.blosum)){
				throw new IllegalArgumentException("Nonfinite or invalid raw union alignment metric");
			}
			if(counts[ordinal]==0){identity[ordinal]=metrics.identityPct; blosum[ordinal]=metrics.blosum;}
			else{
				identity[ordinal]=Math.max(identity[ordinal],metrics.identityPct);
				blosum[ordinal]=Math.max(blosum[ordinal],metrics.blosum);
			}
			counts[ordinal]++;
		}
		void add(UnionStats other){
			for(int i=0; i<counts.length; i++){
				if(other.counts[i]==0){continue;}
				if(counts[i]==0){identity[i]=other.identity[i]; blosum[i]=other.blosum[i];}
				else{identity[i]=Math.max(identity[i],other.identity[i]); blosum[i]=Math.max(blosum[i],other.blosum[i]);}
				counts[i]+=other.counts[i];
			}
		}
		void write(Path out,FamilyReference[] families,long reads,long pairs){
			long sum=0;
			for(long count : counts){
				if(count<0 || count>reads || count>100000){throw new IllegalStateException("Invalid per-family union count");}
				sum+=count;
			}
			if(sum!=pairs){throw new IllegalStateException("Union pair count does not reconcile");}
			// This final table is serial; the ordered batch writer requires add(buffer,batchId), not print.
			final ByteStreamWriter output=new ByteStreamWriter(out.toString(),false,false,false); output.start();
			try{
				output.print("roster_rank\tfamily_id\taligned_count\tidentity_pct_upper\tblosum_a_sq_upper\n");
				for(int i=0; i<families.length; i++){
					if(counts[i]==0){continue;}
					output.print(new ByteBuilder().append(families[i].rank).tab().append(families[i].id).tab().append(counts[i]).tab()
						.append(Double.toString(identity[i])).tab().append(Double.toString(blosum[i])).nl());
				}
			}finally{if(output.poisonAndWait()){throw new IllegalStateException("Union supplemental writer failed");}}
		}
		final long[] counts;
		final double[] identity,blosum;
	}

	static final class Counters{
		void add(final Counters c){
			reads+=c.reads; residues+=c.residues; assigned+=c.assigned; rejected+=c.rejected;
			if(c.stageWorkerNanos!=0){
				stageWorkerNanos+=c.stageWorkerNanos; stageIndexNanos+=c.stageIndexNanos;
				stageShortlistNanos+=c.stageShortlistNanos; stageAlignmentNanos+=c.stageAlignmentNanos;
			}
			queryDdlReject+=c.queryDdlReject; queryDdlAccept+=c.queryDdlAccept;
			queryCosineAccept+=c.queryCosineAccept; queryIdentityAccept+=c.queryIdentityAccept;
			queryBlosumUpperAccept+=c.queryBlosumUpperAccept; queryBlosumLowerAccept+=c.queryBlosumLowerAccept;
			queryExhausted+=c.queryExhausted;
			queryExhaustedAfterDp+=c.queryExhaustedAfterDp;
			queryDdlEmpty+=c.queryDdlEmpty;
			ddlActiveAllSum+=c.ddlActiveAllSum; ddlActivePostDdlSum+=c.ddlActivePostDdlSum;
			postDdlQueries+=c.postDdlQueries;
			for(int i=0; i<winnerCount.length; i++){
				winnerCount[i]+=c.winnerCount[i]; winnerDdlPositionSum[i]+=c.winnerDdlPositionSum[i];
				winnerDpPositionSum[i]+=c.winnerDpPositionSum[i];
			}
			queryCosineAllPruned+=c.queryCosineAllPruned; queryReachingDp+=c.queryReachingDp;
			queryScalarAllPruned+=c.queryScalarAllPruned; scalarComputations+=c.scalarComputations;
			queryGcAllPruned+=c.queryGcAllPruned;gcPairsChecked+=c.gcPairsChecked;gcPairsRemoved+=c.gcPairsRemoved;
			scalarPairsChecked+=c.scalarPairsChecked;
			scalarPairsRemoved+=c.scalarPairsRemoved; scalarPairsKept+=c.scalarPairsKept;
			for(int i=0;i<5;i++){
				scalarFailed[i]+=c.scalarFailed[i]; scalarDisabled[i]+=c.scalarDisabled[i];
				scalarQueryUndefined[i]+=c.scalarQueryUndefined[i]; scalarTested[i]+=c.scalarTested[i];
			}
			candidateDdlLow+=c.candidateDdlLow; candidateDdlHigh+=c.candidateDdlHigh;
			candidateCosineUpper+=c.candidateCosineUpper; candidateCosineLow+=c.candidateCosineLow;
			candidateCosineSurvive+=c.candidateCosineSurvive; candidateDp+=c.candidateDp;
			candidateUnion+=c.candidateUnion;
			candidateRows+=c.candidateRows; queryCandidates+=c.queryCandidates;
			if(c.unionStats!=null){unionStats.add(c.unionStats);}
			candidateIdentityUpper+=c.candidateIdentityUpper;
			candidateIdentityLow+=c.candidateIdentityLow; candidateQueryCoverage+=c.candidateQueryCoverage;
			candidateBlosumUpper+=c.candidateBlosumUpper;
			candidateBlosumLower+=c.candidateBlosumLower; candidateBlosumReject+=c.candidateBlosumReject;
			candidateAlignmentUnavailable+=c.candidateAlignmentUnavailable; candidateAlignmentFailed+=c.candidateAlignmentFailed;
			sharedAlignmentCalls+=c.sharedAlignmentCalls;
			sharedAlignmentInputSkips+=c.sharedAlignmentInputSkips;
			refinementCalls+=c.refinementCalls;candidateRefinementRejected+=c.candidateRefinementRejected;
			candidateRefinementSkipped+=c.candidateRefinementSkipped;
			batches+=c.batches; processNanos+=c.processNanos;
			rankFamilies+=c.rankFamilies; rankCosines+=c.rankCosines;
			rankZeroNorm+=c.rankZeroNorm; rankBoundSkips+=c.rankBoundSkips;
			gateCosines+=c.gateCosines;
			diagnosticQueries+=c.diagnosticQueries; diagnosticFamilies+=c.diagnosticFamilies;
			for(int i=0; i<RANK_MODES.length; i++){
				for(int j=0; j<TRUTH_STATUS.length; j++){truthStatus[i][j]+=c.truthStatus[i][j];}
			}
		}
		long queryTerminals(){return queryDdlReject+queryDdlAccept+queryCosineAccept+queryIdentityAccept+
			queryBlosumUpperAccept+queryBlosumLowerAccept+queryExhausted+queryCandidates;}
		long candidateVisits(){
			return candidateDdlLow+candidateDdlHigh+candidateCosineUpper+candidateCosineLow+
				scalarPairsRemoved+candidateDp;
		}
		long dpPartition(){return candidateIdentityUpper+candidateIdentityLow+candidateQueryCoverage+
			candidateBlosumUpper+candidateBlosumLower+candidateBlosumReject+
			candidateAlignmentUnavailable+candidateAlignmentFailed+candidateUnion+candidateRefinementRejected+candidateRefinementSkipped;}
		/** Original DDL order is descending matches, then roster rank, before top/tie trimming.
		 * DP order is the 1-based actual attempt after cosine filtering/reranking; zero means no DP. */
		void winner(final int stage,final int ddlPosition,final int dpPosition){
			assert(stage>=0 && stage<winnerCount.length && ddlPosition>=1 &&
				(stage<2 ? dpPosition==0 : dpPosition>=1)) :
				"Winning positions must describe an actual stage visit, not the family roster rank: "+
				stage+"/"+ddlPosition+"/"+dpPosition;
			winnerCount[stage]++; winnerDdlPositionSum[stage]+=ddlPosition;
			winnerDpPositionSum[stage]+=dpPosition;
		}
		void printAccounting(double ddlReject){
			validate();
			if(gcPairsChecked>0){System.out.println("FAMILY_TAIL_CASCADE_GC_COUNTS pairs_checked="+gcPairsChecked+
				" pairs_removed="+gcPairsRemoved+" all_pruned_queries="+queryGcAllPruned);}
			System.out.println("FAMILY_TAIL_CASCADE_TERMINALS ddl_accept="+queryDdlAccept+
				" ddl_reject="+(queryDdlReject+queryDdlEmpty)+" cosine_accept="+queryCosineAccept+
				" identity_accept="+queryIdentityAccept+" blosum_accept="+(queryBlosumUpperAccept+queryBlosumLowerAccept)+
				" exhausted_after_dp="+queryExhaustedAfterDp+" cosine_exhausted="+queryCosineAllPruned+
				" scalar_exhausted="+queryScalarAllPruned+
				(gcPairsChecked>0 ? " gc_exhausted="+queryGcAllPruned : ""));
			System.out.println("FAMILY_TAIL_CASCADE_DDL_COUNTS threshold="+formatDdlFloor(ddlReject)+" untrimmed_all_sum="+ddlActiveAllSum+
				" all_queries="+reads+" untrimmed_post_ddl_sum="+ddlActivePostDdlSum+" post_ddl_queries="+postDdlQueries);
			for(int i=0; i<WINNER_STAGES.length; i++){
				System.out.println("FAMILY_TAIL_CASCADE_WINNER_"+WINNER_STAGES[i]+" count="+winnerCount[i]+
					" ddl_position_sum="+winnerDdlPositionSum[i]+" ddl_position_count="+winnerCount[i]+
					" dp_attempt_sum="+winnerDpPositionSum[i]+" dp_attempt_count="+(i<2 ? 0 : winnerCount[i]));
			}
		}
		void printTruth(boolean combined){
			for(int mode=0; mode<(combined ? 5 : 4); mode++){
				long total=0; for(long count : truthStatus[mode]){total+=count;}
				if(total!=reads || total!=diagnosticQueries){
					throw new IllegalStateException("Truth statuses must partition every query");
				}
				final StringBuilder line=new StringBuilder("FAMILY_TAIL_CASCADE_TRUTH_COUNTS mode=").append(RANK_MODES[mode]);
				line.append(" queries=").append(total).append(" mapped_roster_queries=")
					.append(total-truthStatus[mode][0]-truthStatus[mode][1]);
				for(int status=0; status<TRUTH_STATUS.length; status++){
					line.append(' ').append(TRUTH_STATUS[status]).append('=').append(truthStatus[mode][status]);
				}
				System.out.println(line);
			}
			System.out.println("FAMILY_TAIL_CASCADE_DIAGNOSTIC_WORK queries="+diagnosticQueries+
				" window_families="+diagnosticFamilies+" dimer_evaluations="+diagnosticFamilies+
				" monomer_evaluations="+diagnosticFamilies+
				" centered_monomer_evaluations="+diagnosticFamilies+
				(combined ? " combined25_evaluations="+diagnosticFamilies : ""));
		}
		void validate(){
			if(assigned+rejected!=reads || queryTerminals()!=reads || dpPartition()!=candidateDp ||
					queryExhausted!=queryExhaustedAfterDp+queryCosineAllPruned+queryScalarAllPruned+queryGcAllPruned+queryDdlEmpty ||
					rejected!=queryDdlReject+queryExhausted+queryCandidates ||
					postDdlQueries!=reads-queryDdlReject-queryDdlEmpty-queryDdlAccept ||
					queryReachingDp!=queryIdentityAccept+queryBlosumUpperAccept+queryBlosumLowerAccept+queryExhaustedAfterDp ||
					ddlActiveAllSum<ddlActivePostDdlSum || ddlActivePostDdlSum<0 ||
					winnerCount[0]!=queryDdlAccept || winnerCount[1]!=queryCosineAccept ||
					winnerCount[2]!=queryIdentityAccept || winnerCount[3]!=queryBlosumUpperAccept+queryBlosumLowerAccept ||
					queryCosineAllPruned>queryExhausted || queryReachingDp>candidateDp ||
					queryDdlReject+queryDdlAccept+queryCosineAccept+queryCosineAllPruned+
					queryScalarAllPruned+queryGcAllPruned+queryReachingDp>reads ||
					gcPairsRemoved>gcPairsChecked || queryGcAllPruned>gcPairsRemoved ||
					scalarPairsKept+scalarPairsRemoved!=scalarPairsChecked || scalarComputations>reads ||
					candidateCosineUpper+candidateCosineLow+candidateCosineSurvive!=gateCosines ||
					rankCosines+rankZeroNorm+rankBoundSkips!=rankFamilies){
				throw new IllegalStateException("FamilyTailCascade counters do not reconcile");
			}
			long failures=0;
			for(int i=0;i<5;i++){
				if(scalarDisabled[i]+scalarQueryUndefined[i]+scalarTested[i]!=scalarPairsChecked ||
						scalarFailed[i]>scalarTested[i]){
					throw new IllegalStateException("Scalar gate applicability counters do not reconcile");
				}
				failures+=scalarFailed[i];
			}
			if(failures<scalarPairsRemoved || failures>5*scalarPairsRemoved){
				throw new IllegalStateException("Scalar failure overlap does not reconcile");
			}
			for(int i=0; i<winnerCount.length; i++){
				if(winnerDdlPositionSum[i]<winnerCount[i] ||
						(i<2 ? winnerDpPositionSum[i]!=0 : winnerDpPositionSum[i]<winnerCount[i])){
					throw new IllegalStateException("Winning positions do not reconcile for "+WINNER_STAGES[i]);
				}
			}
		}
		void printScalarAccounting(boolean enabled,double z){
			System.out.println("FAMILY_TAIL_CASCADE_SCALAR_COUNTS enabled="+(enabled ? 1 : 0)+
				" pairs_checked="+scalarPairsChecked+
				" pairs_removed="+scalarPairsRemoved+" pairs_kept="+scalarPairsKept+" all_pruned_queries="+queryScalarAllPruned+
				" query_computations="+scalarComputations);
			System.out.println("FAMILY_TAIL_CASCADE_SCALAR_RECIPE z="+z+
				" placement=ranked_top_cap_before_dp backfill=false failure_counts=overlapping_per_scalar");
			for(int i=0;i<5;i++){
				System.out.println("FAMILY_TAIL_CASCADE_SCALAR_"+SCALAR_NAMES[i]+
					" failed="+scalarFailed[i]+" tested="+scalarTested[i]+
					" disabled="+scalarDisabled[i]+" query_undefined="+scalarQueryUndefined[i]);
			}
		}
		void printStageCpu(){
			final long search=stageIndexNanos+stageShortlistNanos+stageAlignmentNanos;
			if(stageIndexNanos<0 || stageShortlistNanos<0 || stageAlignmentNanos<0 || stageWorkerNanos<search){
				throw new IllegalStateException("Stage CPU intervals do not partition worker CPU");
			}
			final String[] names={"index","shortlist","alignment","other_worker"};
			final long[] values={stageIndexNanos,stageShortlistNanos,stageAlignmentNanos,stageWorkerNanos-search};
			for(int i=0;i<names.length;i++){
				System.out.println("FAMILY_TAIL_STAGE_CPU stage="+names[i]+" nanos="+values[i]+
					" seconds="+seconds(values[i])+" percent_worker_cpu="+(stageWorkerNanos==0 ? 0 : 100.0*values[i]/stageWorkerNanos)+
					" percent_search_cpu="+(i==3 || search==0 ? 0 : 100.0*values[i]/search));
			}
			System.out.println("FAMILY_TAIL_STAGE_CPU_TOTAL worker_nanos="+stageWorkerNanos+
				" search_nanos="+search+
				" clock=current_thread_cpu scope=search_workers_only separate_loader_writer_jit_gc_threads_excluded=true"+
				" worker_allocation_and_gc_assist_included=true"+
				" index=sketch_and_index_scan shortlist=prepare_except_index alignment=DP_and_acceptance_loop");
		}
		long stageWorkerNanos,stageIndexNanos,stageShortlistNanos,stageAlignmentNanos;
		long reads,residues,assigned,rejected;
		long queryDdlReject,queryDdlAccept,queryCosineAccept,queryIdentityAccept,queryCosineAllPruned,queryReachingDp;
		long queryBlosumUpperAccept,queryBlosumLowerAccept,queryExhausted;
		long queryDdlEmpty,queryExhaustedAfterDp,postDdlQueries;
		long candidateRows,queryCandidates;
		long queryScalarAllPruned,scalarComputations,scalarPairsChecked,scalarPairsRemoved,scalarPairsKept;
		long queryGcAllPruned,gcPairsChecked,gcPairsRemoved;
		final long[] scalarFailed=new long[5],scalarDisabled=new long[5],scalarQueryUndefined=new long[5],
			scalarTested=new long[5];
		long ddlActiveAllSum,ddlActivePostDdlSum;
		final long[] winnerCount=new long[4],winnerDdlPositionSum=new long[4],winnerDpPositionSum=new long[4];
		static final String[] WINNER_STAGES={"DDL","COSINE","IDENTITY","BLOSUM"};
		long candidateDdlLow,candidateDdlHigh,candidateCosineUpper,candidateCosineLow,candidateCosineSurvive,candidateDp;
		long candidateIdentityUpper,candidateIdentityLow,candidateQueryCoverage;
		long candidateBlosumUpper,candidateBlosumLower,candidateBlosumReject;
		long candidateAlignmentUnavailable,candidateAlignmentFailed;
		long sharedAlignmentCalls,sharedAlignmentInputSkips;
		long refinementCalls,candidateRefinementRejected,candidateRefinementSkipped;
		long candidateUnion;
		UnionStats unionStats;
		long batches,processNanos,rankFamilies,rankCosines,rankZeroNorm,rankBoundSkips,gateCosines;
		long diagnosticQueries,diagnosticFamilies;
		final long[][] truthStatus=new long[RANK_MODES.length][TRUTH_STATUS.length];
	}

	/** Opt-in thread CPU clock. Never instantiated or queried on the normal path. */
	private static final class StageCpu{
		StageCpu(){
			bean=java.lang.management.ManagementFactory.getThreadMXBean();
			if(!bean.isCurrentThreadCpuTimeSupported()){throw new IllegalStateException("Thread CPU timing unsupported");}
			if(!bean.isThreadCpuTimeEnabled()){bean.setThreadCpuTimeEnabled(true);}
			now();
		}
		long now(){
			final long value=bean.getCurrentThreadCpuTime();
			if(value<0){throw new IllegalStateException("Thread CPU timing unavailable");}
			return value;
		}
		final java.lang.management.ThreadMXBean bean;
		long index,shortlist,alignment;
	}
	/** Timing wrappers preserve every production branch, including early returns. */
	private static final class TimedSearcher extends Searcher{
		TimedSearcher(SearchConfig config,StageCpu timing_){super(config); timing=timing_;}
		@Override void scoreIndex(byte[] raw){
			final long start=timing.now();
			try{super.scoreIndex(raw);}finally{timing.index+=timing.now()-start;}
		}
		@Override boolean prepare(byte[] raw,ProteinSequence query,Result result,Counters counters,
				ByteBuilder pairs,boolean reuse){
			final long start=timing.now(),beforeIndex=timing.index;
			try{return super.prepare(raw,query,result,counters,pairs,reuse);}
			finally{timing.shortlist+=timing.now()-start-(timing.index-beforeIndex);}
		}
		@Override void alignPrepared(ProteinSequence query,Result result,Counters counters,ByteBuilder pairs){
			final long start=timing.now();
			try{super.alignPrepared(query,result,counters,pairs);}finally{timing.alignment+=timing.now()-start;}
		}
		final StageCpu timing;
	}

	static class Searcher implements DDLFamilySearch.DiagonalObserver{
		Searcher(final SearchConfig config){
			this(config,false);
		}
		/** Diagnostic workers may retain the strict ranked cap before scalar filtering.
		 * Ordinary workers keep their existing allocation and search behavior. */
		Searcher(final SearchConfig config,final boolean captureTop){
			this(config,captureTop,null);
		}
		Searcher(final SearchConfig config,final boolean captureTop,final FamilyMatchInformation.Binding information_){
			this(config,captureTop,information_,false);
		}
		Searcher(final SearchConfig config,final boolean captureTop,
				final FamilyMatchInformation.Binding information_,final boolean retainPreXy){
			config.alignmentMetric.scoring.requireAlignmentIdentity();
			information=information_;
			index=config.index;
			crossingList=Boolean.parseBoolean(System.getProperty("bbgap.assignment.crossingList","true")) && config.sharedAssignment &&
				config.assignmentMemberWeight==1 && config.consensusIndex==null && config.overlayIndex==null &&
				config.sumAdmission==null && config.familyAdmission==null && config.hitFloors==null &&
				!config.lengthScaledShortAdmission && config.inverseRarityRanking==null && index.supportsFloorCrossings();
			require(index.keyBits()==16 || crossingList,
				"Compact floor-crossing indexes require the single member-stream crossing-list assignment path");
			// Freeze roster slots for this worker. Final consensus/enc references make nonempty validation durable;
			// no deep-copy or immutability claim is made for residue, spectrum or other payload contents.
			families=config.families;
			assignmentFamilies=crossingList ? families.clone() : families;
			if(crossingList){
				require(assignmentFamilies.length==index.families(),"Crossing collection must bind the exact indexed roster size");
				for(int i=0; i<assignmentFamilies.length; i++){
					final FamilyReference family=assignmentFamilies[i];
					require(family!=null && family.consensus!=null && family.consensus.enc!=null && family.consensus.enc.length>0,
						"Crossing collection requires a captured nonempty consensus for every indexed family, including rejected rows");
					// replacementNames binds every runtime CSR row using the tail: namespace.
					require(("tail:"+family.id).equals(index.names[i]),
						"Crossing collection must preserve the index-to-family ordinal mapping at worker capture");
				}
			}
			consensusIndex=config.consensusIndex;
			consensusRows=config.consensusRows;
			consensusPositions=config.consensusPositions;
			directConsensusRows=config.directConsensusRows;
			directConsensusLongRows=config.directConsensusLongRows;
			diagonalRowGeometry=config.diagonalRowGeometry;
			diagonalStreakMode=config.diagonalStreakMode;
			diagonalGraduated=config.diagonalGraduated;
			overlayIndex=config.overlayIndex;
			consensusDiagonal=config.consensusDiagonal;
			consensusGraded=config.consensusGraded;
			consensusDiagonalTolerance=config.consensusDiagonalTolerance;
			indexPruned=index.usesPruning(); indexDirect=index.usesDirectCompletion(); indexOrder=index.scanOrder();
			keyOrder=indexPruned && indexOrder==0 ? new int[config.width] : null;
			occupied=indexPruned && indexOrder==0 ? new int[config.width] : null;
			keyOrigins=indexPruned && (indexOrder==1 || indexOrder==2) ? new ddl.DDLQueryOrigins(config.width) : null;
			truth=config.truth; monomerSpectra=config.monomerSpectra; monomerNorms=config.monomerNorms;
			centeredSpectra=config.centeredSpectra; centeredNorms=config.centeredNorms; background=config.background;
			centered=config.features==RankingFeatures.CENTERED_MONOMER;
			scalarBounds=config.scalarBounds; combinedSpectra=config.combinedSpectra; combinedNorms=config.combinedNorms;
			combined=scalarBounds!=null;
			union=config.union;
			candidateOnly=config.candidateOnly;
			positionMode=config.positionMode; positional=config.positional;
			partitions=config.partitions; overlap=config.overlap;
			blacklist=config.blacklist;
			legacyAlignment=config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY);
			podsumAlignment=config.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM;
			overhangOnly=config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_OVERHANG_ONLY_ALIGNED_QUERY;
			scalarGates=config.scalarGates;
			identityFloor=config.identityFloor; blosumFloor=config.blosumFloor;
			identityLowerReduction=config.identityLowerReduction;
			margins=config.margins;
			lengthMode=config.lengthMode;lengthRanker=config.lengthRanking==null ? null : config.lengthRanking.newWorker();
			heuristicRanker=config.heuristicRanking;
			familyGcPenalty=config.familyGcPenalty;
			inverseRarityRanker=config.inverseRarityRanking;
			lengthScaledShortAdmission=config.lengthScaledShortAdmission;
			familyAdmission=config.familyAdmission;
			hitFloors=config.hitFloors;
			lengthPolicy=config.lengthPolicy;
			lengthAmplitude=config.lengthAmplitude;
			rankedTop=lengthRanker==null && !captureTop ? null : new int[config.top];
			geometry=config.geometry;
			final boolean monomer=config.features==RankingFeatures.MONOMER;
			useCosine=config.cosineMode!=CosineMode.OFF; gateCosine=config.cosineMode==CosineMode.FULL;
			top=config.top; ddlReject=config.ddlReject; ddlAccept=config.ddlAccept; k=config.k; seed=config.seed;
			sketch=new char[config.width]; comparisons=new Comparison[families.length];
			consensusQueryPositions=(consensusIndex!=null && (consensusDiagonal || consensusGraded)) ||
				consensusRows!=null ?
				new char[config.width] : null;
			consensusOrigins=consensusQueryPositions==null ? null : new ddl.DDLQueryOrigins(config.width);
			for(int i=0; i<comparisons.length; i++){
				comparisons[i]=new Comparison(i,families[i],
					centered ? centeredSpectra[i] : monomer ? monomerSpectra[i] : families[i].spectrum,
					centered ? centeredNorms[i] : monomer ? monomerNorms[i] : families[i].spectrumNorm);
			}
			work=new DDLFamilySearch.Workspace(index.families()); queryCounts=new ProteinSpectrum.Spectrum(2);
			inverseRarityScores=inverseRarityRanker==null ? null : new double[index.families()];
			inverseRarityScratch=inverseRarityRanker!=null && inverseRarityRanker.needsQueryMedian() ?
				new double[index.families()] : null;
			querySpectrum=new float[DIMER_WIDTH];
			queryMonomer=config.monomerSpectra==null ? null : new float[MONOMER_WIDTH];
			queryCentered=centeredSpectra==null ? null : new float[MONOMER_WIDTH];
			queryCombined=combined ? new double[COMBINED_WIDTH] : null;
			queryRankingSpectrum=centered ? queryCentered : monomer ? queryMonomer : querySpectrum;
			metrics=new FamilyCalibration.Metrics();
			alignment=config.alignmentMetric.newWorker(information==null ? null : information.background);
			observation=new FamilyAlignmentMetric.Observation();
			assignmentOptions=runtimeAssignmentOptions(config);
			require(config.queryCoverage<=0 || config.sharedAssignment && assignmentOptions!=null,
				"Positive querycoverage requires sharedassignment=t on a supported runtime classifier");
			require(!config.sharedAssignment || assignmentOptions!=null,
				"sharedassignment requested an unsupported classifier shape");
			if(config.sharedAssignment){
				assignmentMemberWork=new DDLFamilySearch.Workspace(index.families());
				assignmentConsensusWork=new DDLFamilySearch.Workspace(index.families());
				assignmentDiagonalWork=new DDLFamilySearch.Workspace(index.families());
				assignmentDiagonalOffsets=new int[config.width];
				assignmentDimerWork=directConsensusRows==null && directConsensusLongRows==null ?
					null : new DDLDimerDiagonal.Workspace();
				assignmentSeen=new DDLFamilySearch.Workspace(index.families());
				assignmentSource=new RuntimeCandidateSource();
				assignmentDescriptors=new RuntimeFamilyDescriptors(config,assignmentFamilies);
				assignmentWork=new FamilyAssignment.Workspace();
				assignmentResult=new FamilyAssignment.Result(false,false,retainPreXy);
			}else{
				assignmentMemberWork=assignmentConsensusWork=assignmentDiagonalWork=assignmentSeen=null;
				assignmentDiagonalOffsets=null;
				assignmentDimerWork=null;
				assignmentSource=null;
				assignmentDescriptors=null;
				assignmentWork=null;
				assignmentResult=null;
			}
		}
		private static FamilyAssignmentOptions runtimeAssignmentOptions(final SearchConfig config){
			if(config.heuristicRanking==null || config.scalarBounds==null || config.combinedSpectra==null ||
					config.combinedNorms==null || !config.heuristicRanking.armName().equals("hitfourth_h020_c150") ||
					config.lengthRanking!=null ||
					config.inverseRarityRanking!=null || config.lengthPolicy!=null ||
					config.lengthScaledShortAdmission || config.familyAdmission!=null || config.hitFloors!=null ||
					config.union || config.truth!=null || config.candidateOnly || config.floorAudit ||
					config.index.usesPruning() || config.index.usesDirectCompletion() ||
					config.cosineMode!=CosineMode.RANKING || config.features!=RankingFeatures.COMBINED25){
				return null;
			}
			final boolean gc=config.familyGcPenalty!=null;
			final FamilyAssignmentOptions options=new FamilyAssignmentOptions(config.assignmentMemberWeight,config.assignmentConsensusWeight,
				config.assignmentDiagonalWeight,config.ddlReject,config.top,
				false,config.scalarGates,gc,config.scalarBounds,config.alignmentMetric,.2,
				gc ? config.familyGcPenalty.coefficient() : 0,
				config.queryCoverage,config.queryCoverageRoutes,
				config.heuristicRanking.minQueryLength(),config.heuristicRanking.maxQueryLength())
				.withGcPolicy(gc ? config.familyGcPenalty.policy() : FamilyGcPolicy.disabled())
				.withDiagonalFilter(config.diagonalFilterHits,config.diagonalFilterSpan)
				.withPseudoRanking(config.pseudoRank,config.pseudoWeight);
			return config.diagonalFilterTiered ?
				options.withDiagonalFilterBelow(config.diagonalFilterBelowHits) : options;
		}
		void assignShared(final ProteinSequence query,final byte[] raw,final boolean gcAvailable,final double queryGc,
				final FamilyAssignment.Workspace work,final FamilyAssignment.Result out){
			assignShared(query,raw,gcAvailable,queryGc,work,out,null);
		}
		void assignShared(final ProteinSequence query,final byte[] raw,final boolean gcAvailable,final double queryGc,
				final FamilyAssignment.Workspace work,final FamilyAssignment.Result out,final FamilyAssignment.Acceptance refinement){
			require(assignmentOptions!=null,
				"This runtime configuration is not bound to the shared FamilyAssignment adapter");
			require(raw!=null && raw.length==query.length(),"Shared runtime adapter needs exact clipped query bytes");
			assignmentRaw=raw;
			try{
				assignmentConsensusSketched=false;
				FamilyAssignment.assign(query,gcAvailable,queryGc,assignmentSource,assignmentDescriptors,
					assignmentOptions,work,out,refinement);
			}finally{assignmentRaw=null;}
		}
		FamilyAssignment.Result lastSharedAssignment(){
			require(sharedSearchRan && assignmentResult!=null,
				"No ordinary shared assignment result is available from this worker");
			return assignmentResult;
		}
		private void searchShared(final byte[] raw,final ProteinSequence query,final Result result,
				final Counters counters){
			assignmentResult.clear();sharedSearchRan=true;
			assignShared(query,raw,queryGcAvailable,queryGc,assignmentWork,assignmentResult);
			mapShared(assignmentResult,result,counters,assignmentWork.candidates.collectedCount());
		}
		private void mapShared(final FamilyAssignment.Result shared,final Result result,final Counters counters,final int collected){
			result.clear();
			final FamilySumAdmission sum=assignmentDescriptors.sumAdmission;
			result.admissionFloor=sum==null ? assignmentOptions.hitFloor : sum.minimum;
			result.admissionFloorMax=sum==null ? assignmentOptions.hitFloor : sum.maximum;
			result.ddlActive=shared.admitted;
			result.hitAdmittedFamilies=shared.admitted+shared.diagonalRejected;
			result.collectedFamilies=collected;result.hitRejectedFamilies=shared.hitRejected;
			assert(result.collectedFamilies==result.hitRejectedFamilies+result.hitAdmittedFamilies) :
				"FamilyAssignment.assign partitions every collected row into hit rejection or H admission before diagonal filtering";
			assert(result.hitAdmittedFamilies>=shared.admitted && result.hitAdmittedFamilies<=families.length) :
				"FamilyAssignment partitions unique H-admitted candidates into X/Y-rejected and admitted families before topN";
			result.shortlistCandidates=shared.shortlist;
			result.dpShortlist=shared.eligible;
			result.dpAttempts=shared.attempted;
			result.alignmentCalls=shared.alignmentCalls;
			result.alignmentInputSkips=shared.inputSkips;
			result.alignmentUnavailable=shared.alignmentUnavailable;
			result.identityRejects=shared.identityRejected;
			result.blosumRejects=shared.scoreRejected;
			result.refinementCalls=shared.refinementCalls;result.refinementRejected=shared.refinementRejected;
			result.refinementSkipped=shared.refinementSkipped;
			counters.ddlActiveAllSum+=shared.admitted;
			if(shared.admitted==0){
				if(shared.hitRejected==0){counters.queryDdlEmpty++;counters.queryExhausted++;}
				else{result.terminal="ddl_reject";counters.queryDdlReject++;}
				return;
			}
			counters.postDdlQueries++;
			counters.ddlActivePostDdlSum+=shared.admitted;
			counters.rankFamilies+=shared.admitted;
			counters.rankCosines+=shared.admitted;
			countSharedFilters(shared,counters);
			if(shared.eligible==0){
				if(shared.gcRejected>0){result.terminal="gc_reject";counters.queryGcAllPruned++;}
				else{result.terminal="scalar_reject";counters.queryScalarAllPruned++;}
				counters.queryExhausted++;return;
			}
			counters.candidateDp+=shared.attempted;
			counters.sharedAlignmentCalls+=shared.alignmentCalls;
			counters.sharedAlignmentInputSkips+=shared.inputSkips;
			counters.candidateAlignmentUnavailable+=shared.alignmentUnavailable;
			counters.candidateAlignmentFailed+=shared.alignmentFailed;
			counters.candidateIdentityLow+=shared.identityRejected;
			counters.candidateQueryCoverage+=shared.queryCoverageRejected;
			counters.candidateBlosumReject+=shared.scoreRejected;
			counters.refinementCalls+=shared.refinementCalls;
			counters.candidateRefinementRejected+=shared.refinementRejected;
			counters.candidateRefinementSkipped+=shared.refinementSkipped;
			if(shared.attempted>0){counters.queryReachingDp++;}
			if(shared.accepted>0){
				//TODO: Legacy exhaustive/best-aligned results can have accepted>1, but mapSharedWinner counts
				// only the winner in dpPartition. Null-callback behavior is retained; the new explicit callback
				// adapter accounts for other accepted outcomes with countAdditionalRefinementAccepts.
				mapSharedWinner(shared,result,counters);return;
			}
			result.terminal=sharedTerminal(shared.terminalOutcome,shared.terminalAlignmentState);
			result.alignmentState=shared.terminalAlignmentState;
			result.clearAssignment();
			if(shared.terminalAlignmentState!=FamilyAlignmentMetric.State.MEASURED){
				result.alignmentState=shared.terminalAlignmentState;
			}
			counters.queryExhausted++;
			counters.queryExhaustedAfterDp++;
		}
		/** Query acceptance/winner statistics are already counted once; add only nonwinning pair outcomes. */
		private void countAdditionalRefinementAccepts(final FamilyAssignment.Result shared,final Result result,
				final Counters counters){
			if(shared.accepted<=1){return;}
			int counted=1;
			for(int rank=0;rank<shared.shortlist;rank++){
				if(rank==shared.winnerRank-1){continue;}
				final FamilyAssignment.Outcome outcome=shared.rankedOutcomeAt(rank);
				if(outcome==FamilyAssignment.Outcome.IDENTITY_ACCEPT){counters.candidateIdentityUpper++;counted++;}
				else if(outcome==FamilyAssignment.Outcome.SCORE_ACCEPT){counters.candidateBlosumUpper++;counted++;}
			}
			assert(counted==shared.accepted) : "FamilyAssignment.accepted counts callback-passing rank outcomes; runtime pair partition must match";
			result.alignmentAccepts=shared.accepted;
		}
		private void countSharedFilters(final FamilyAssignment.Result shared,final Counters counters){
			if(scalarGates){
				counters.scalarPairsChecked+=shared.shortlist;
				counters.scalarPairsRemoved+=shared.scalarRejected;
				counters.scalarPairsKept+=shared.shortlist-shared.scalarRejected;
				for(int rank=0;rank<shared.shortlist;rank++){
					final int family=shared.rankedFamilyIdAt(rank);
					final int failures=shared.rankedScalarFailuresAt(rank);
					for(int s=0;s<5;s++){
						final int bit=1<<s;
						if((families[family].scalarMask&bit)==0){counters.scalarDisabled[s]++;}
						else if((assignmentWork.queryScalarMask&bit)==0){counters.scalarQueryUndefined[s]++;}
						else{counters.scalarTested[s]++;if((failures&bit)!=0){counters.scalarFailed[s]++;}}
					}
				}
			}
			if(familyGcPenalty!=null && familyGcPenalty.filterEnabled()){
				counters.gcPairsChecked+=shared.eligible+shared.gcRejected;
				counters.gcPairsRemoved+=shared.gcRejected;
			}
		}
		private void mapSharedWinner(final FamilyAssignment.Result shared,final Result result,final Counters counters){
			final int rank=shared.winnerRank-1;
			result.family=shared.familyId;
			result.ddlScore=shared.rankedHitsAt(rank);
			result.ddl=(int)result.ddlScore;
			result.ddlPosition=result.rankedPosition=shared.winnerRank;
			result.dpAttempt=shared.winnerAttempt;
			result.combinedCosine=shared.rankedCosineAt(rank);
			result.combinedMeasured=true;
			result.identity=(float)shared.identity;
			result.blosum=(float)shared.ratio;
			result.alignmentState=FamilyAlignmentMetric.State.MEASURED;
			result.rawScore=shared.rawScore;
			result.denominatorSelf=shared.denominatorSelf;
			result.querySpan=shared.queryEnd-shared.queryStart+1;
			result.referenceSpan=shared.referenceEnd-shared.referenceStart+1;
			result.setAlignmentInterval(shared.queryStart, shared.queryEnd, shared.referenceStart, shared.referenceEnd);
			if(shared.winnerOutcome==FamilyAssignment.Outcome.IDENTITY_ACCEPT){
				result.terminal="identity_accept";
				result.alignmentAccepts++;
				counters.candidateIdentityUpper++;
				counters.queryIdentityAccept++;
				counters.winner(2,shared.winnerRank,shared.winnerAttempt);
			}else{
				assert(shared.winnerOutcome==FamilyAssignment.Outcome.SCORE_ACCEPT) :
					"A measured winner must be an identity or score accept";
				result.terminal="blosum_accept";
				result.alignmentAccepts++;
				counters.candidateBlosumUpper++;
				counters.queryBlosumUpperAccept++;
				counters.winner(3,shared.winnerRank,shared.winnerAttempt);
			}
		}
		private static String sharedTerminal(final FamilyAssignment.Outcome outcome,
				final FamilyAlignmentMetric.State state){
			if(outcome==FamilyAssignment.Outcome.ALIGNMENT_UNAVAILABLE){return "alignment_unavailable";}
			if(outcome==FamilyAssignment.Outcome.ALIGNMENT_FAILED){return alignmentTerminal(state);}
			if(outcome==FamilyAssignment.Outcome.IDENTITY_REJECT){return "identity_reject";}
			if(outcome==FamilyAssignment.Outcome.QUERY_COVERAGE_REJECT){return "query_coverage_reject";}
			if(outcome==FamilyAssignment.Outcome.SCORE_REJECT){return "blosum_reject";}
			if(outcome==FamilyAssignment.Outcome.REFINEMENT_REJECT){return "refinement_reject";}
			throw new IllegalStateException("Unsupported terminal shared assignment outcome: "+outcome);
		}
		/** Shared production candidate preparation. Grid reuse changes only the reject threshold;
		 * the scored DDL workspace is still for this exact query. No post-rerank pool is reused. */
		boolean prepare(final byte[] raw, final ProteinSequence query, final Result result, final Counters counters,
				final ByteBuilder pairs, final boolean reuseScores){
			return prepare(raw,query,result,counters,pairs,reuseScores,lengthMode);
		}
		boolean prepare(final byte[] raw,final ProteinSequence query,final Result result,final Counters counters,
				final ByteBuilder pairs,final boolean reuseScores,final FamilyLengthScore.Mode mode){
			require(familyGcPenalty==null || queryGcInitialized,
				"GC ranking requires query-specific availability before preparation");
			assert(!reuseScores || !union && truth==null) : "Grid score reuse must not invoke union or diagnostic side effects";
			require(mode!=null && (mode==FamilyLengthScore.Mode.OFF || lengthRanker!=null),
				"An enabled ranking mode needs its bound worker model");
			if(hitFloors!=null){
				require(raw.length>=40 && raw.length<=99,
					"Family-specific short floors require an actual normalized query length within forty through "+
						"ninety-nine residues");
			}
			if(heuristicRanker!=null){
				require(mode==FamilyLengthScore.Mode.OFF,"A caller heuristic cannot be mixed with a learned ranking arm");
				heuristicRanker.validateQueryLength(raw.length);
			}
			if(inverseRarityRanker!=null){
				require(mode==FamilyLengthScore.Mode.OFF,
					"An inverse-rarity caller heuristic cannot be mixed with a learned ranking arm");
				inverseRarityRanker.validateQueryLength(raw.length);
			}
			if(lengthRanker!=null){
				require(raw.length>=100 && raw.length<=199,
					"The frozen length model supports100..199-aa queries only, including rejected queries");
				if(!reuseScores){
					require(lengthGeneration<Long.MAX_VALUE,"Prediction cache query generation overflow");
					lengthGeneration++;
				}
			}
			rankedTopSize=0;
			result.clear();
			final double admissionFloor=hitFloors!=null ? hitFloors.minimum : familyAdmission!=null ? familyAdmission.minimum :
				lengthScaledShortAdmission ? ShortQueryAdmission.rejectFloor(query.length()) : ddlReject;
			result.admissionFloor=admissionFloor;
			result.admissionFloorMax=hitFloors!=null ? hitFloors.maximum :
				familyAdmission==null ? admissionFloor : familyAdmission.maximum;
			queryScalarsReady=false;
			for(Comparison c : dirty){c.reset();}
			dirty.clear();
			shortlist.clear();
			if(!reuseScores){
				clearConsensusEvents();
				scoreIndex(raw);
			}else{replayConsensusEvents();}
			if(rawHitObserver!=null){
				require(!reuseScores,"A raw-hit observation counts each query once, never a reused grid score");
				rawHitObserver.accept(work.touched,work.scores,work.size);
			}
			double maxDdl=0;
			int ddlActive=0;
			for(int i=0; i<work.size; i++){
				final int family=work.touched[i];
				final double score=score(family);
				final double floor=rawHitFloor(family,admissionFloor);
				if(candidateObserver!=null){candidateObserver.rawCandidate(family,score,floor);}
				maxDdl=Math.max(maxDdl,score);
				if(score>=floor){ddlActive++;}
			}
			counters.ddlActiveAllSum+=ddlActive;
			result.ddlActive=ddlActive;
			final boolean belowAdmission=familyAdmission==null && hitFloors==null ? maxDdl<admissionFloor : ddlActive==0;
			if(belowAdmission && inverseRarityRanker!=null && candidateObserver!=null){fullAdmittedFeatures(query,scalarGates);}
			if(belowAdmission && truth==null){result.terminal="ddl_reject"; counters.queryDdlReject++; return false;}
			for(int i=0; i<work.size; i++){
				final int family=work.touched[i];
				final double ddl=score(family);
				if(ddl>=rawHitFloor(family,admissionFloor)){
					final Comparison c=comparisons[family];
					c.ddlScore=ddl; c.ddlHits=(int)ddl; c.fractionalScore=work.fractional; shortlist.add(c); dirty.add(c);
				}
			}
			Collections.sort(shortlist,DDL_ORDER);
			if(truth!=null){diagnose(raw,query.id,result,counters);}
			if(belowAdmission){result.terminal="ddl_reject"; counters.queryDdlReject++; return false;}
			// With ddlreject=0, an empty touched roster still means no DDL candidate, not DP exhaustion.
			if(shortlist.isEmpty()){
				if(inverseRarityRanker!=null && candidateObserver!=null){fullAdmittedFeatures(query,scalarGates);}
				counters.queryDdlEmpty++; counters.queryExhausted++; return false;
			}
			Comparison best=shortlist.get(0);
			if(best.ddlScore>=ddlAccept){
				best.ddlPosition=1;
				result.set(best); counters.candidateDdlHigh++; counters.queryDdlAccept++;
				result.terminal="ddl_accept";
				counters.winner(0,1,0); return false;
			}
			counters.postDdlQueries++;
			counters.ddlActivePostDdlSum+=ddlActive;
			final boolean learned=mode!=FamilyLengthScore.Mode.OFF;
			final boolean heuristic=heuristicRanker!=null || inverseRarityRanker!=null;
			int limit=learned || heuristic ? shortlist.size() : Math.min(top,shortlist.size());
			if(useCosine){
				if(shortlist.size()>limit){
					final double scoreCutoff=shortlist.get(limit-1).ddlScore;
					while(limit<shortlist.size() && shortlist.get(limit).ddlScore==scoreCutoff){limit++;}
				}
				queryCounts.clear(); queryCounts.add(raw); l1(queryCounts,querySpectrum);
				result.cosineWindow=limit;
				if(combined || queryRankingSpectrum!=querySpectrum){dimerRowSums(querySpectrum,queryMonomer);}
				if(centered){centerMonomers(queryMonomer,background,queryCentered);}
				final float queryNorm=norm(queryRankingSpectrum);
				if(combined && truth==null){
					prepareQueryScalars(raw,counters);
					scalarBounds.combineComputed(queryMonomer,true,queryScalars,queryScalarMask,queryCombined);
				}
				final double queryCombinedNorm=combined ? combinedNorm(queryCombined) : 0;
				if((heuristicRanker!=null && heuristicRanker.usesHydrophobicity()) || inverseRarityRanker!=null){
					require((queryScalarMask&1)!=0,
						"An enabled caller H term requires a measured query KD mean; undefined coordinates cannot be imputed");
				}
				int survivors=0;
				for(int i=0; i<limit; i++){
					final Comparison c=shortlist.get(i); counters.rankFamilies++;
					c.ddlPosition=i+1;
					if(combined){
						c.combinedCosine=combinedCosine(queryCombined,combinedSpectra[c.ordinal],
							queryCombinedNorm,combinedNorms[c.ordinal]);
						c.combinedMeasured=true;
						if(learned){
							final float f=lengthRanker.predict(raw.length,c.ordinal,c.ddlScore,c.combinedCosine,lengthGeneration);
							c.lengthScore=mode==FamilyLengthScore.Mode.MULTIPLY ? c.ddlScore*(double)f : c.ddlScore+(double)f;
						}
						if(inverseRarityRanker!=null){
							c.inverseLengthFactor=inverseRarityRanker.lengthFactor(raw.length,c.ordinal);
							c.inverseHydrophobicity=inverseRarityRanker.hydrophobicitySimilarity(queryScalars[0],c.ordinal);
						}else if(heuristicRanker!=null){
							c.heuristicScore=heuristicRanker.score(raw.length,c.ordinal,c.ddlScore,c.combinedCosine,
								queryScalars[0]);
							if(familyGcPenalty!=null){
								c.heuristicScore=familyGcPenalty.score(c.heuristicScore,c.ordinal,queryGcAvailable,queryGc);
							}
							c.heuristicMeasured=true;
						}
					}else{
						c.cosine=cosine(queryRankingSpectrum,c.rankingSpectrum,queryNorm,c.rankingNorm);
						c.cosineMeasured=true;
					}
					if(combined ? queryCombinedNorm==0 || combinedNorms[c.ordinal]==0 :
							queryNorm==0 || c.rankingNorm==0){counters.rankZeroNorm++;}
					else{counters.rankCosines++;}
					// Ranking-only retains the whole DDL top+ties window; no gate was evaluated.
					if(!gateCosine){shortlist.set(survivors++,c); continue;}
					counters.gateCosines++;
					if(c.cosine>c.family.cosineAccept){
						result.set(c); counters.candidateCosineUpper++; counters.queryCosineAccept++;
						result.terminal="cosine_accept";
						counters.winner(1,c.ddlPosition,0); return false;
					}
					if(c.cosine<c.family.cosineLower){counters.candidateCosineLow++;}
					else{
						counters.candidateCosineSurvive++;
						shortlist.set(survivors++,c);
					}
				}
				while(shortlist.size()>survivors){shortlist.remove(shortlist.size()-1);}
				if(survivors==0){
					result.terminal="cosine_reject";
					counters.queryCosineAllPruned++;
					counters.queryExhausted++;
					return false;
				}
			}else{
				while(shortlist.size()>limit){shortlist.remove(shortlist.size()-1);}
				for(int i=0; i<shortlist.size(); i++){shortlist.get(i).ddlPosition=i+1;}
			}
			if(inverseRarityRanker!=null){scoreInverseRarityRanking(shortlist.size());}
			if(inverseRarityRanker!=null && candidateObserver!=null){
				fullAdmittedFeatures(query,scalarGates);
			}
			Collections.sort(shortlist,heuristic ? HEURISTIC_RANKING_ORDER :
				learned ? LENGTH_RANKING_ORDER : combined ? COMBINED_RANKING_ORDER : RANKING_ORDER);
			result.dpShortlist=Math.min(top,shortlist.size());
			result.shortlistCandidates=result.dpShortlist;
			// Stamp only the strict top cap; scalar/GC compaction preserves these objects.
			for(int i=0;i<result.dpShortlist;i++){shortlist.get(i).rankedPosition=i+1;}
			if(candidateObserver!=null){
				for(int i=0;i<shortlist.size();i++){
					final Comparison c=shortlist.get(i);
					candidateObserver.rankedCandidate(c.ordinal,c.ddlScore,c.ddlPosition,i+1,i<result.dpShortlist);
				}
			}
			if(rankedTop!=null){
				rankedTopSize=result.dpShortlist;
				for(int i=0;i<rankedTopSize;i++){rankedTop[i]=shortlist.get(i).ordinal;}
			}
			if(candidateOnly){
				for(int i=0;i<result.dpShortlist;i++){
					final Comparison c=shortlist.get(i);
					pairs.append(query.id).tab().append(c.family.rank).tab().append(c.family.id).tab()
						.append(c.ddlHits).tab().append(c.ddlPosition).tab().append(i+1).tab().append(result.cosineWindow)
						.tab().append("true").tab().append(Double.toString(c.combinedCosine)).nl();
				}
				counters.candidateRows+=result.dpShortlist; counters.queryCandidates++; result.terminal="candidates_selected";
				return false;
			}
			if(scalarGates){
				prepareQueryScalars(raw,counters);
				int retained=0;
				// Freeze the original top cap first. Filtering never backfills lower-ranked families.
				for(int i=0;i<result.dpShortlist;i++){
					final Comparison c=shortlist.get(i); final FamilyReference f=c.family;
					final int failures=scalarFailureMask(f,queryScalars,queryScalarMask);
					if(candidateObserver!=null){candidateObserver.scalarCandidate(c.ordinal,i+1,failures);}
					counters.scalarPairsChecked++;
					for(int s=0;s<5;s++){
						final int bit=1<<s;
						if((f.scalarMask&bit)==0){counters.scalarDisabled[s]++;}
						else if((queryScalarMask&bit)==0){counters.scalarQueryUndefined[s]++;}
						else{counters.scalarTested[s]++; if((failures&bit)!=0){counters.scalarFailed[s]++;}}
					}
					if(failures!=0){counters.scalarPairsRemoved++;}
					else{counters.scalarPairsKept++; shortlist.set(retained++,c);}
				}
				result.dpShortlist=retained;
				if(retained==0){
					result.clearAssignment(); result.terminal="scalar_reject";
					counters.queryScalarAllPruned++; counters.queryExhausted++; return false;
				}
			}
			if(familyGcPenalty!=null && familyGcPenalty.filterEnabled()){
				int retained=0;
				// Same frozen top cap; preserve the five scalar masks and do not backfill.
				for(int i=0;i<result.dpShortlist;i++){
					final Comparison c=shortlist.get(i);
					counters.gcPairsChecked++;
					if(familyGcPenalty.passes(c.ordinal,queryGcAvailable,queryGc)){shortlist.set(retained++,c);}
					else{counters.gcPairsRemoved++;}
				}
				result.dpShortlist=retained;
				if(retained==0){
					result.clearAssignment();result.terminal="gc_reject";
					counters.queryGcAllPruned++;counters.queryExhausted++;
					return false;
				}
			}
			return true;
		}
		private void scoreInverseRarityRanking(final int size){
			Comparison baselineBest=null;
			for(int i=0;i<size;i++){
				final Comparison c=shortlist.get(i);
				if(inverseRarityScratch!=null){
					inverseRarityScratch[i]=FamilyInverseRarityScore.rarityRatio(c.ddlScore,inverseRarityScores[c.ordinal]);
				}
				final double baseline=FamilyInverseRarityScore.scorePrepared(c.ddlScore, c.inverseLengthFactor,
					c.combinedCosine, c.inverseHydrophobicity);
				if(baselineBest==null || baseline>baselineBest.heuristicScore ||
						(baseline==baselineBest.heuristicScore && c.family.rank<baselineBest.family.rank)){
					baselineBest=c;
				}
				c.heuristicScore=baseline;
			}
			final double median=inverseRarityScratch==null ? 1 : FamilyInverseRarityScore.median(inverseRarityScratch, size);
			for(int i=0;i<size;i++){
				final Comparison c=shortlist.get(i);
				c.heuristicScore=inverseRarityRanker.scorePrepared(c.ddlScore, inverseRarityScores[c.ordinal],
					c.inverseLengthFactor, c.combinedCosine, c.inverseHydrophobicity, median);
				c.heuristicProtected=inverseRarityRanker.protectsBaselineRankOne() && c==baselineBest;
				c.heuristicMeasured=true;
			}
		}
		/** Both pool counting and shortlist insertion must consult the same immutable vector. */
		private double rawHitFloor(final int family,final double queryFloor){
			return hitFloors!=null ? hitFloors.floor(family) :
				familyAdmission!=null ? familyAdmission.floor(family) : queryFloor;
		}
		void scoreIndex(final byte[] raw){
			if(!indexPruned){
				if(consensusIndex!=null && consensusDiagonal){
					DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,sketch,blacklist,
						consensusOrigins,positionMode);
					for(int b=0; b<sketch.length; b++){
						if(sketch[b]!=0){
							final int packed=stopRelativePosition(raw.length,consensusOrigins.first[b]);
							require(packed>0 && packed<=Character.MAX_VALUE,
								"Query origin exceeds the packed diagonal coordinate width");
							consensusQueryPositions[b]=(char)packed;
						}
						else{consensusQueryPositions[b]=0;}
					}
				}else{
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
				}
				work.rarityScores=inverseRarityScores;
				index.score(sketch,work);
				if(consensusIndex!=null){
					if(consensusGraded){
						consensusIndex.scoreAdditiveGradedDiagonal(sketch,consensusQueryPositions,work,
							candidateObserver==null ? null : this);
					}else if(consensusDiagonal){
						consensusIndex.scoreAdditiveDiagonal(sketch,consensusQueryPositions,work,
							consensusDiagonalTolerance,candidateObserver==null ? null : this);
					}else{
						consensusIndex.scoreAdditive(sketch,work);
					}
				}
				return;
			}
			if(indexOrder==3){
				sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
				index.scorePruned(sketch,work,null,sketch.length,sketch.length/2,indexDirect);
			}else if(indexOrder==0){
				sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
				int keys=0;
				for(int bin=0; bin<sketch.length; bin++){if(sketch[bin]!=0){occupied[keys++]=bin;}}
				final int half=(keys+1)/2;
				for(int i=0; i<keys; i++){keyOrder[i]=occupied[i<half ? 2*i : 2*(i-half)+1];}
				index.scorePruned(sketch,work,keyOrder,keys,half,indexDirect);
			}else{
				DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,sketch,blacklist,keyOrigins,positionMode);
				final int[] order=keyOrigins.orderQuadrants(sketch,indexOrder==2);
				index.scorePruned(sketch,work,order,keyOrigins.size,keyOrigins.keysAt[1],indexDirect);
			}
		}
		@Override
		public void accept(int family,int hits0,int hits1,int hits2,int hits4,int center,int low,int high){
			accept(family,hits0,hits1,hits2,hits4,center,low,high,high-low);
		}
		@Override
		public void accept(int family,int hits0,int hits1,int hits2,int hits4,int center,int low,int high,
				int consensusSpan){
			addConsensusEvent(family,hits0,hits1,hits2,hits4,center,low,high,consensusSpan);
			candidateObserver.consensusDiagonalCandidate(family,hits0,hits1,hits2,hits4,center,low,high,
				consensusSpan);
		}
		/** Retains consensus-window telemetry so reused grid floors can emit the same callbacks. */
		private void addConsensusEvent(int family,int hits0,int hits1,int hits2,int hits4,int center,int low,
				int high,int consensusSpan){
			if(consensusEventCount>=consensusEventFamilies.length){
				final int next=consensusEventFamilies.length*2+16;
				consensusEventFamilies=Arrays.copyOf(consensusEventFamilies,next);
				consensusEventValues=Arrays.copyOf(consensusEventValues,next*8);
			}
			final int event=consensusEventCount++, offset=event*8;
			consensusEventFamilies[event]=family;
			consensusEventValues[offset]=hits0;
			consensusEventValues[offset+1]=hits1;
			consensusEventValues[offset+2]=hits2;
			consensusEventValues[offset+3]=hits4;
			consensusEventValues[offset+4]=center;
			consensusEventValues[offset+5]=low;
			consensusEventValues[offset+6]=high;
			consensusEventValues[offset+7]=consensusSpan;
		}
		/** Replays window telemetry when a later floor reuses the already-scored query grid. */
		private void replayConsensusEvents(){
			if(candidateObserver==null){return;}
			for(int event=0;event<consensusEventCount;event++){
				final int offset=event*8;
				candidateObserver.consensusDiagonalCandidate(consensusEventFamilies[event],
					consensusEventValues[offset],consensusEventValues[offset+1],
					consensusEventValues[offset+2],consensusEventValues[offset+3],
					consensusEventValues[offset+4],consensusEventValues[offset+5],
					consensusEventValues[offset+6],consensusEventValues[offset+7]);
			}
		}
		/** Drops the previous query's cached window telemetry before a fresh index pass. */
		private void clearConsensusEvents(){consensusEventCount=0;}
		private double score(final int family){return work.fractional ? work.fractionalScores[family] : work.scores[family];}
		private static double score(final DDLFamilySearch.Workspace work,final int family){
			return work.fractional ? work.fractionalScores[family] : work.scores[family];
		}
		/** Reset only the rows touched by the last lookup so split member/consensus workspaces stay reusable. */
		private static void clear(final DDLFamilySearch.Workspace work){
			for(int i=0;i<work.size;i++){
				final int family=work.touched[i];
				work.scores[family]=0;
				if(work.rawScores!=null){work.rawScores[family]=0;}
				if(work.fractionalScores!=null){work.fractionalScores[family]=0;}
				if(work.rarityScores!=null){work.rarityScores[family]=0;}
			}
			work.size=0;work.postings=0;work.comparedRegisters=0;work.fractional=false;
		}
		int memberHits(final byte[] raw,final int family){
			require(raw!=null && family>=0 && family<families.length && assignmentMemberWork!=null,
				"Single-family member-hit diagnostics require shared-assignment member storage");
			clear(assignmentMemberWork);
			try{
				scoreMemberIndex(raw,assignmentMemberWork);
				return assignmentMemberWork.scores[family];
			}finally{clear(assignmentMemberWork);}
		}
		private void scoreMemberIndex(final byte[] raw,final DDLFamilySearch.Workspace target){
			if(indexPruned){
				if(indexOrder==3){
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
					index.scorePruned(sketch,target,null,sketch.length,sketch.length/2,indexDirect);
				}else if(indexOrder==0){
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
					int keys=0;
					for(int bin=0;bin<sketch.length;bin++){if(sketch[bin]!=0){occupied[keys++]=bin;}}
					final int half=(keys+1)/2;
					for(int i=0;i<keys;i++){keyOrder[i]=occupied[i<half ? 2*i : 2*(i-half)+1];}
					index.scorePruned(sketch,target,keyOrder,keys,half,indexDirect);
				}else{
					DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,sketch,blacklist,
						keyOrigins,positionMode);
					final int[] order=keyOrigins.orderQuadrants(sketch,indexOrder==2);
					index.scorePruned(sketch,target,order,keyOrigins.size,keyOrigins.keysAt[1],indexDirect);
				}
			}else{
				sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
				target.rarityScores=inverseRarityScores;
				index.score(sketch,target);
			}
		}
		private void sketchConsensus(final byte[] raw){
			if(directConsensusRows!=null){
				directConsensusQuerySize=DDLDimerDiagonal.fillRow(raw,diagonalRowGeometry,assignmentDimerWork);
			}else if(directConsensusLongRows!=null){
				directConsensusQuerySize=DDLDimerDiagonal.fillRowLong(raw,diagonalRowGeometry,
					assignmentDimerWork);
			}
			if(consensusQueryPositions!=null){
				DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,sketch,blacklist,
					consensusOrigins,positionMode);
				for(int b=0;b<sketch.length;b++){
					if(sketch[b]!=0){
						final int packed=stopRelativePosition(raw.length,consensusOrigins.first[b]);
						require(packed>0 && packed<=Character.MAX_VALUE,
							"Query origin exceeds the packed diagonal coordinate width");
						consensusQueryPositions[b]=(char)packed;
					}else{consensusQueryPositions[b]=0;}
				}
			}else if(consensusIndex!=null){sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);}
			assignmentConsensusSketched=true;
		}
		private void scoreDiagonalConsensus(final DDLFamilySearch.Workspace target){
			if(consensusGraded){consensusIndex.scoreAdditiveGradedDiagonal(sketch,consensusQueryPositions,target,null);}
			else{consensusIndex.scoreAdditiveDiagonal(sketch,consensusQueryPositions,target,consensusDiagonalTolerance,null);}
		}
		private void merge(FamilyAssignment.Candidates out,int family,int member,int consensus,double diagonal,
				DDLFamilySearch.Workspace seen){
			int slot=seen.scores[family]-1;
			if(slot<0){
				slot=out.size;seen.scores[family]=slot+1;seen.touched[seen.size++]=family;
				out.add(family,member,consensus,diagonal,assignmentFamilies[family]);
			}else{
				out.memberHits[slot]+=member;
				out.consensusHits[slot]+=consensus;
				out.diagonalScores[slot]+=diagonal;
			}
		}
		private void mergeMax(FamilyAssignment.Candidates out,int family,int hits,DDLFamilySearch.Workspace seen){
			int slot=seen.scores[family]-1;
			if(slot<0){
				slot=out.size;seen.scores[family]=slot+1;seen.touched[seen.size++]=family;
				out.add(family,hits,0,0,assignmentFamilies[family]);
			}else if(hits>out.memberHits[slot]){
				out.memberHits[slot]=hits;
			}
		}
		/** Runtime split-hit adapter for the shared construction/runtime assignment function. */
		private final class RuntimeCandidateSource implements FamilyAssignment.CandidateSource{
			@Override
			public void collect(final ProteinSequence query,final FamilyAssignment.Candidates out){
				final byte[] raw=assignmentRaw;
				require(raw!=null && raw.length==query.length(),"Shared runtime collection is missing clipped raw bytes");
				clear(assignmentSeen);
				if(out.allowPreAddRejection && assignmentDescriptors.sumAdmission==null){
					collectBeforeMaterialization(raw,out);
					return;
				}
				if(overlayIndex!=null){
					scoreMemberIndex(raw,assignmentMemberWork);
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
					overlayIndex.score(sketch,assignmentConsensusWork);
					for(int i=0;i<assignmentMemberWork.size;i++){
						final int family=assignmentMemberWork.touched[i];
						mergeMax(out,family,assignmentMemberWork.scores[family],assignmentSeen);
					}
					for(int i=0;i<assignmentConsensusWork.size;i++){
						final int family=assignmentConsensusWork.touched[i];
						mergeMax(out,family,assignmentConsensusWork.scores[family],assignmentSeen);
					}
					return;
				}
				if(assignmentOptions.memberWeightA!=0){
					scoreMemberIndex(raw,assignmentMemberWork);
					for(int i=0;i<assignmentMemberWork.size;i++){
						final int family=assignmentMemberWork.touched[i];
						merge(out,family,assignmentMemberWork.scores[family],0,0,assignmentSeen);
					}
				}
				if(consensusIndex==null){return;}
				sketchConsensus(raw);
				if(assignmentOptions.consensusWeightB!=0){
					clear(assignmentConsensusWork);
					consensusIndex.scoreAdditive(sketch,assignmentConsensusWork);
					for(int i=0;i<assignmentConsensusWork.size;i++){
						final int family=assignmentConsensusWork.touched[i];
						merge(out,family,0,assignmentConsensusWork.scores[family],0,assignmentSeen);
					}
				}
				if(assignmentOptions.diagonalWeightC==0 || (!consensusDiagonal && !consensusGraded)){return;}
				clear(assignmentDiagonalWork);
				scoreDiagonalConsensus(assignmentDiagonalWork);
				for(int i=0;i<assignmentDiagonalWork.size;i++){
					final int family=assignmentDiagonalWork.touched[i];
					merge(out,family,0,0,score(assignmentDiagonalWork,family),assignmentSeen);
				}
			}
			/** Finish every active hit stream before applying the certified global floor.
			 * Existing dense score arrays hold the union evidence; no per-row pending objects are needed. */
			private void collectBeforeMaterialization(final byte[] raw,final FamilyAssignment.Candidates out){
				if(crossingList){
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
					index.scoreFloorCrossings(sketch,assignmentMemberWork,assignmentOptions.hitFloor);
					final int admitted=assignmentMemberWork.crossingCount();
					out.rejectBeforeAdd(assignmentOptions.hitFloor,assignmentMemberWork.size-admitted);
					for(int i=0; i<admitted; i++){
						final int family=assignmentMemberWork.crossingFamilyAt(i);
						out.add(family,assignmentMemberWork.scores[family],0,0,assignmentFamilies[family]);
					}
					return;
				}
				final boolean overlay=overlayIndex!=null;
				final boolean member=overlay || assignmentOptions.memberWeightA!=0;
				final boolean consensus=overlay || consensusIndex!=null && assignmentOptions.consensusWeightB!=0;
				final boolean diagonal=!overlay && consensusIndex!=null && assignmentOptions.diagonalWeightC!=0 &&
					(consensusDiagonal || consensusGraded);
				if(member){scoreMemberIndex(raw,assignmentMemberWork);}
				if(overlay){
					sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,sketch);
					overlayIndex.score(sketch,assignmentConsensusWork);
				}else if(consensusIndex!=null){
					sketchConsensus(raw);
					if(consensus){
						clear(assignmentConsensusWork);
						consensusIndex.scoreAdditive(sketch,assignmentConsensusWork);
					}
					if(diagonal){
						clear(assignmentDiagonalWork);scoreDiagonalConsensus(assignmentDiagonalWork);
					}
				}
				// A single indexed stream already has unique first-touch order; avoid a redundant union pass.
				final DDLFamilySearch.Workspace pending;
				if(member && !consensus && !diagonal){pending=assignmentMemberWork;}
				else{
					if(member){unionTouched(assignmentMemberWork);}
					if(consensus){unionTouched(assignmentConsensusWork);}
					if(diagonal){unionTouched(assignmentDiagonalWork);}
					pending=assignmentSeen;
				}
				emitHitUnion(out,pending,member,consensus,diagonal,overlay);
			}

			/** Emit only after complete union; each pending ordinal has one fully accumulated row. */
			private void emitHitUnion(final FamilyAssignment.Candidates out,final DDLFamilySearch.Workspace pending,
					final boolean member,final boolean consensus,final boolean diagonal,final boolean overlay){
				for(int i=0;i<pending.size;i++){
					final int family=pending.touched[i];
					require(family>=0 && family<assignmentFamilies.length,"Indexed family must belong to the captured runtime roster");
					final int m=member ? assignmentMemberWork.scores[family] : 0;
					final int c=consensus ? assignmentConsensusWork.scores[family] : 0;
					final int memberHits=overlay ? Math.max(m,c) : m,consensusHits=overlay ? 0 : c;
					final double d=diagonal ? score(assignmentDiagonalWork,family) : 0;
					require(m>=0 && c>=0 && Double.isFinite(d) && d>=0 && assignmentFamilies[family]!=null,
						"Pre-add evidence must preserve Candidates.add's finite nonnegative values and captured token");
					final double hits=assignmentOptions.memberWeightA*memberHits+assignmentOptions.consensusWeightB*consensusHits;
					require(Double.isFinite(hits) && hits>=0,"Weighted evidence must be finite and nonnegative before rejection");
					if(hits<assignmentOptions.hitFloor &&
							assignmentDescriptors.validateGlobalFloorRejection(family,assignmentFamilies[family])){
						out.rejectBeforeAdd(assignmentOptions.hitFloor);
					}else{out.add(family,memberHits,consensusHits,d,assignmentFamilies[family]);}
				}
			}

			/** Dense marks deduplicate stream unions while retaining the original first-touch ordering. */
			private void unionTouched(final DDLFamilySearch.Workspace source){
				for(int i=0;i<source.size;i++){
					final int family=source.touched[i];
					if(assignmentSeen.scores[family]==0){
						assignmentSeen.scores[family]=1;assignmentSeen.touched[assignmentSeen.size++]=family;
					}
				}
			}
			@Override
			public void afterHitAdmission(final ProteinSequence query,
					final FamilyAssignment.Candidates out,final int index){
				if(assignmentOptions.pseudoRank!=FamilyAssignmentOptions.PseudoRank.OFF){
					if(!assignmentConsensusSketched){sketchConsensus(assignmentRaw);}
					out.pseudoQueryRow=assignmentDimerWork.entries;
					out.pseudoQueryRowSize=directConsensusQuerySize;
					return;
				}
				scoreConsensusRow(out,index);
			}
			private void scoreConsensusRow(final FamilyAssignment.Candidates out,final int index){
				if(consensusRows==null && directConsensusRows==null && directConsensusLongRows==null){return;}
				if(!assignmentConsensusSketched){sketchConsensus(assignmentRaw);}
				final DDLFamilySearch.DiagonalResult result=assignmentDiagonalResult;
				final int family=out.familyIds[index];
				if(directConsensusRows==null && directConsensusLongRows==null){
					DDLFamilySearch.scoreGradedDiagonal(sketch,consensusQueryPositions,
						consensusRows[family],consensusPositions[family],assignmentOptions.diagonalFilterSpan,
						assignmentDiagonalOffsets,result);
				}else if(directConsensusRows!=null && assignmentOptions.diagonalWeightC!=0 &&
						diagonalStreakMode!=DDLDimerDiagonal.Mode.GRADED_ALL_PAIRS){
					DDLDimerDiagonal.scoreWithLegacySort(assignmentDimerWork.entries,directConsensusQuerySize,
						directConsensusRows[family],assignmentOptions.diagonalFilterSpan,
						diagonalStreakMode,0,diagonalGraduated,assignmentDimerWork,result);
				}else if(directConsensusRows!=null){
					DDLDimerDiagonal.score(assignmentDimerWork.entries,directConsensusQuerySize,
						directConsensusRows[family],assignmentOptions.diagonalFilterSpan,
						diagonalStreakMode,0,diagonalGraduated,assignmentDimerWork,result);
				}else{
					DDLDimerDiagonal.score(assignmentDimerWork.longEntries,directConsensusQuerySize,
						directConsensusLongRows[family],assignmentOptions.diagonalFilterSpan,
						diagonalStreakMode,0,diagonalGraduated,assignmentDimerWork,result);
				}
				out.setDiagonal(index,result);
			}
		}
		/** Borrow FamilyReference data into FamilyAssignment's versioned immutable descriptor view. */
		private static final class RuntimeFamilyDescriptors implements FamilyAssignment.FamilyDescriptors{
			RuntimeFamilyDescriptors(final SearchConfig config,final FamilyReference[] captured){
				families=captured;combinedSpectra=config.combinedSpectra;combinedNorms=config.combinedNorms;
				fixedPolicy=config.fixedOrdinaryPolicy;
				pseudoRows=config.pseudoRank==FamilyAssignmentOptions.PseudoRank.OFF ? null : config.directConsensusRows;
				sumAdmission=config.sumAdmission;
				heuristicRanking=config.heuristicRanking;familyGcPenalty=config.familyGcPenalty;
				identityFloor=config.identityFloor;identityLowerReduction=config.identityLowerReduction;
				blosumFloor=config.blosumFloor;margins=config.margins;
				requirePositiveScore=
					config.alignmentMetric.mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_OVERHANG_ONLY_ALIGNED_QUERY;
				require(heuristicRanking!=null && combinedSpectra!=null && combinedNorms!=null,
					"Runtime shared assignment needs the released combined25 heuristic binding");
			}
			/** Without occupancy-derived replacement, global misses retain token/consensus validation. */
			@Override
			public boolean validateGlobalFloorRejection(final int familyId,final FamilyAssignment.ModelVersion token){
				if(sumAdmission!=null){return false;}
				final byte[] consensus=capturedFamily(familyId,token).consensus.enc;
				require(consensus!=null && consensus.length>0,
					"A captured descriptor must expose its actual nonempty encoded consensus");
				return true;
			}

			/** Admission needs only the captured consensus and the same bound floor returned by load. */
			@Override
			public boolean loadAdmission(final int familyId,final FamilyAssignment.ModelVersion token,
					final FamilyAssignment.FamilyView out){
				final FamilyReference family=capturedFamily(familyId,token);
				out.consensusEncoded=family.consensus.enc;
				if(sumAdmission!=null){out.hasHitFloor=true;out.hitFloor=sumAdmission.floorAt(familyId);}
				return false;
			}

			/** Both descriptor paths must validate the identical roster token before reading any fields. */
			private FamilyReference capturedFamily(final int familyId,final FamilyAssignment.ModelVersion token){
				if(familyId<0 || familyId>=families.length || token!=families[familyId]){
					throw new IllegalArgumentException("Runtime family token does not match the live roster");
				}
				return families[familyId];
			}
			@Override
			public void load(final int familyId,final FamilyAssignment.ModelVersion token,
					final FamilyAssignment.FamilyView out){
				final FamilyReference family=capturedFamily(familyId,token);
				if(sumAdmission!=null){out.hasHitFloor=true;out.hitFloor=sumAdmission.floorAt(familyId);}
				out.consensusEncoded=family.consensus.enc;out.combined25=combinedSpectra[familyId];
				out.pseudoK4Row=pseudoRows==null ? null : pseudoRows[familyId];
				out.combinedNorm=combinedNorms[familyId];out.tieOrdinal=family.rank;
				out.medianLength=heuristicRanking.familyMedianAt(familyId);
				out.meanHydrophobicity=heuristicRanking.usesHydrophobicity() ?
					heuristicRanking.familyHydrophobicityAt(familyId) : 0;
				out.scalarGateMask=family.scalarMask;out.scalarBounds=family.scalarBounds;
				out.alignmentEnabled=family.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED;
				out.identityUnits=FamilyAssignment.IdentityUnits.PERCENT;out.floatMeasurements=true;
				out.identityLower=effectiveIdentityLower(family,familyId,identityFloor,identityLowerReduction,margins);
				out.hasIdentityUpper=true;
				out.independentIdentityUpper=margins!=null && margins.identityGlobalOnly;
				out.identityUpper=margins==null ? Math.max(family.identityUpper,identityFloor) :
					margins.identity[familyId];
				out.scoreCutoff=margins==null ? Math.max(family.blosumFinal,blosumFloor) :
					margins.blosum[familyId];
				out.strictScoreCutoff=true;out.requirePositiveScore=requirePositiveScore;
				if(fixedPolicy!=null){
					// These gates belong to the explicit policy, never to the unavailable calibration fields.
					out.alignmentEnabled=true;out.floatMeasurements=false;
					out.identityLower=fixedPolicy.identityLower;out.hasIdentityUpper=false;out.independentIdentityUpper=false;
					out.identityUpper=0;out.scoreCutoff=fixedPolicy.scoreCutoff;
					out.strictScoreCutoff=fixedPolicy.strictScoreCutoff;out.requirePositiveScore=fixedPolicy.requirePositiveScore;
				}
				out.gcPolicy=familyGcPenalty==null ? FamilyGcPolicy.disabled() : familyGcPenalty.policy();
				if(familyGcPenalty!=null && familyGcPenalty.meanAvailableAt(familyId)){
					out.gcAvailable=true;out.gcMean=familyGcPenalty.meanAt(familyId);
					if(familyGcPenalty.filterEnabledAt(familyId)){
						out.gcFilterEnabled=true;
						out.gcLower=familyGcPenalty.lowerAt(familyId);
						out.gcUpper=familyGcPenalty.upperAt(familyId);
					}
				}
			}
			private final FamilyReference[] families;
			private final FixedOrdinaryPolicy fixedPolicy;
			final int[][] pseudoRows;
			final FamilySumAdmission sumAdmission;
			final double[][] combinedSpectra;
			final double[] combinedNorms;
			final FamilyHeuristicScore heuristicRanking;
			final FamilyGcPenalty familyGcPenalty;
			final boolean requirePositiveScore;
			final float identityFloor,identityLowerReduction,blosumFloor;
			final EvaluationMargins margins;
		}
		private void fullAdmittedFeatures(ProteinSequence query,boolean scalarGates){
			final int size=shortlist.size();
			if(featureOrdinals==null || featureOrdinals.length<families.length){
				featureOrdinals=new int[families.length]; featureRanks=new int[families.length];
				featureHits=new int[families.length]; featureScalarMasks=new int[families.length];
				featureRarity=new double[families.length]; featureLength=new double[families.length];
				featureCosine=new double[families.length]; featureHydrophobicity=new double[families.length];
			}
			for(int i=0; i<size; i++){
				final Comparison c=shortlist.get(i);
				featureOrdinals[i]=c.ordinal; featureRanks[i]=c.family.rank; featureHits[i]=c.ddlHits;
				featureRarity[i]=inverseRarityScores[c.ordinal];
				featureLength[i]=c.inverseLengthFactor;
				featureCosine[i]=c.combinedCosine;
				featureHydrophobicity[i]=c.inverseHydrophobicity;
				featureScalarMasks[i]=scalarGates ? scalarFailureMask(c.family,queryScalars,queryScalarMask) : 0;
			}
			candidateObserver.fullAdmittedFeatures(query.id,query.length(),size,featureOrdinals,featureRanks,featureHits,
				featureRarity,featureLength,featureCosine,featureHydrophobicity,featureScalarMasks);
		}
		void search(final byte[] raw, final ProteinSequence query, final Result result,
				final Counters counters, final ByteBuilder pairs){
			if(assignmentResult!=null){searchShared(raw,query,result,counters);return;}
			if(!prepare(raw,query,result,counters,pairs,false)){return;}
			alignPrepared(query,result,counters,pairs);
		}
		void alignPrepared(final ProteinSequence query,final Result result,final Counters counters,final ByteBuilder pairs){
			alignPrepared(query,result,counters,pairs,null,margins);
		}
		void alignPrepared(final ProteinSequence query,final Result result,final Counters counters,final ByteBuilder pairs,
				final AlignmentProvider provider,final EvaluationMargins chosenMargins){
			require(provider==null || information==null,
				"An aggregate-only alignment provider cannot supply exact-match information");
			require(provider==null || residueCounts==null,"An aggregate-only alignment provider cannot supply residue counts");
			require(provider==null || lengthPolicy==null,
				"Length policy requires real traceback spans, not aggregate cached metrics");
			require(provider==null || !overhangDiagnostics,"Overhang diagnostics cannot compare aggregate cached providers");
			// Calibration visits the full SAME ranked DDL top+ties window. Deployment cap remains top.
			final int alignmentLimit=union ? shortlist.size() : result.dpShortlist;
			final int self=podsumAlignment ? 0 : ProteinSearcher.selfScore(query);
			for(int i=0; i<alignmentLimit; i++){
				final Comparison c=shortlist.get(i);
				result.set(c);
				result.dpAttempt=i+1;
				result.dpAttempts++;
				if(i==0){counters.queryReachingDp++;}
				counters.candidateDp++;
				if(c.family.alignmentCalibration!=FamilyReference.AlignmentCalibration.ENABLED){
					result.terminal="alignment_unavailable";
					c.alignmentState=result.alignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
					counters.candidateAlignmentUnavailable++;result.alignmentUnavailable++;
					if(candidateObserver!=null){
						candidateObserver.unalignedCandidate(c.ordinal,i+1,result.terminal,result.alignmentState);
					}
					continue;
				}
				if(provider==null){
					alignment.measure(query,c.family.consensus,self,observation,residueCounts);
					// INPUT_TOO_SHORT returns before the aligner; failed/short-span DP still counts.
					if(observation.state==FamilyAlignmentMetric.State.INPUT_TOO_SHORT){result.alignmentInputSkips++;}
					else{result.alignmentCalls++;}
					if(overhangDiagnostics && observation.state!=FamilyAlignmentMetric.State.INPUT_TOO_SHORT){
						overhangCompared++;
						if(alignment.maximalTrimScore(query,c.family.consensus)>0){
							overhangTrimPositive++;
							if(observation.rawScore<=0){overhangTrimPositiveNonpositive++;}
						}
						if(observation.measured()){overhangMeasured++;}
						if(observation.state==FamilyAlignmentMetric.State.SPAN_TOO_SHORT){overhangSpanFailed++;}
					}
					c.alignmentState=result.alignmentState=observation.state;
					if(!observation.measured()){
						result.terminal=alignmentTerminal(observation.state);
						counters.candidateAlignmentFailed++;
						if(candidateObserver!=null){
							candidateObserver.unalignedCandidate(c.ordinal,i+1,result.terminal,result.alignmentState,
								observation.queryStart,observation.queryEnd,observation.referenceStart,observation.referenceEnd);
						}
						continue;
					}
					metrics.identityPct=observation.identityPct();
					metrics.blosum=observation.blosum();
					result.querySpan=observation.queryEnd-observation.queryStart+1;
					result.referenceSpan=observation.referenceEnd-observation.referenceStart+1;
					result.setAlignmentInterval(observation.queryStart, observation.queryEnd,
						observation.referenceStart, observation.referenceEnd);
					result.rawScore=observation.rawScore;
					result.denominatorSelf=observation.denominatorSelf;
					if(information!=null){
						require(observation.informationMeasured,"Pinned alignment did not measure requested exact-match information");
						result.informationRatio=information.ratio(observation.information);
						result.informationMeasured=true;
					}
				}else{
					provider.align(query,c,self,metrics);result.alignmentProviderCalls++;
					c.alignmentState=result.alignmentState=FamilyAlignmentMetric.State.MEASURED;
				}
				if(union){
					counters.unionStats.observe(c.ordinal,metrics); counters.candidateUnion++;
					pairs.append(query.id).tab().append(c.family.rank).tab().append(c.family.id).tab()
						.append(c.ddlHits).tab().append(c.ddlPosition).tab().append(i+1).tab().append(result.cosineWindow).tab()
						.append(i<top ? "true" : "false").tab().append(Double.toString(c.combinedCosine)).tab()
						.append(Double.toString(metrics.identityPct)).tab().append(Double.toString(metrics.blosum)).nl();
					result.terminal="union_measured"; continue;
				}
				result.identity=c.identity=(float)metrics.identityPct;
				result.blosum=c.blosum=(float)metrics.blosum;
				final double identityGate=chosenMargins==null ?
					Math.max(c.family.identityUpper,identityFloor) : chosenMargins.identity[c.ordinal];
				final double blosumGate=chosenMargins==null ?
					Math.max(c.family.blosumFinal,blosumFloor) : chosenMargins.blosum[c.ordinal];
				final float identityLower=effectiveIdentityLower(c.family,c.ordinal,identityFloor,identityLowerReduction,chosenMargins);
				if(candidateObserver!=null){
					candidateObserver.alignedCandidate(c.ordinal,i+1,result.identity,result.blosum,
						identityGate,blosumGate,identityLower,result.querySpan,result.referenceSpan);
				}
				final int lengthRoute=lengthPolicy==null ? FamilyLengthAcceptance.REJECT :
					FamilyLengthAcceptance.route(result.identity,result.blosum,identityLower,identityGate,blosumGate,
						result.querySpan,result.referenceSpan,lengthAmplitude);
				final boolean identityAccept=lengthPolicy==null ?
					result.identity>identityGate : lengthRoute==FamilyLengthAcceptance.IDENTITY;
				if(overhangDiagnostics && identityAccept){overhangIdentityEligible++;}
				// Signed calibration is retained above; biological evidence must be positive.
				// Cached providers retain the ratio with a strictly positive self denominator,
				// so its sign is exactly the raw-score sign even without a stored traceback.
				if(overhangOnly && (provider==null ? result.rawScore<=0 : metrics.blosum<=0)){
					if(overhangDiagnostics && identityAccept){overhangIdentityRemoved++;}
					result.terminal="blosum_reject";result.blosumRejects++;counters.candidateBlosumReject++;continue;
				}
				if(identityAccept){
					result.terminal="identity_accept";
					if(provider==null){result.alignmentAccepts++;}
					counters.candidateIdentityUpper++; counters.queryIdentityAccept++;
					counters.winner(2,c.ddlPosition,i+1); return;
				}
				// This legacy diagnostic compares residue scores with the old stored coordinate.
				// It has no cross-alphabet meaning in the explicit converted evaluation view.
				if((chosenMargins==null || !chosenMargins.scaledPodsum && !chosenMargins.negativePercentile) &&
						result.deferredFamily<0 && result.identity>c.family.identityUpper){
					// First suppressed old identity winner; preserve it even if later candidates recover.
					assert(result.identity>=identityLower) :
						"Frozen identity upper includes member lower; a deferred accept must reach BLOSUM";
					result.deferredFamily=c.ordinal; result.deferredIdentity=result.identity; result.deferredBlosum=result.blosum;
					result.deferredBlosumPass=result.blosum>blosumGate;
				}
				if(lengthPolicy!=null){
					final double penalty=FamilyLengthAcceptance.penalty(result.querySpan,result.referenceSpan,lengthAmplitude);
					if(result.identity<identityLower+penalty){
						result.terminal="identity_reject"; result.identityRejects++; counters.candidateIdentityLow++; continue;
					}
				}else if(result.identity<identityLower){
					result.terminal="identity_reject"; result.identityRejects++; counters.candidateIdentityLow++; continue;
				}
				if(lengthPolicy==null ? result.blosum>blosumGate : lengthRoute==FamilyLengthAcceptance.BLOSUM){
					result.terminal="blosum_accept";
					if(provider==null){result.alignmentAccepts++;}
					counters.candidateBlosumUpper++; counters.queryBlosumUpperAccept++;
					counters.winner(3,c.ddlPosition,i+1); return;
				}
				result.terminal="blosum_reject"; result.blosumRejects++; counters.candidateBlosumReject++;
			}
			final FamilyAlignmentMetric.State finalState=result.alignmentState;
			result.clearAssignment();
			if(finalState!=FamilyAlignmentMetric.State.MEASURED){result.alignmentState=finalState;}
			counters.queryExhausted++;
			counters.queryExhaustedAfterDp++;
		}
		void measurePrepared(final ProteinSequence query,final Result result,final Counters counters,
				final int limit,final MetricSink sink){
			require(legacyAlignment,"NN feature export currently supports legacy full-query alignment metrics only");
			final int alignmentLimit=Math.min(Math.min(limit,result.dpShortlist),shortlist.size());
			final int self=ProteinSearcher.selfScore(query);
			for(int i=0; i<alignmentLimit; i++){
				final Comparison c=shortlist.get(i);
				result.set(c);
				result.dpAttempt=i+1;
				result.dpAttempts++;
				if(i==0){counters.queryReachingDp++;}
				counters.candidateDp++;
				FamilyCalibration.align(query,c.family.consensus,self,metrics);
				result.identity=c.identity=(float)metrics.identityPct;
				result.blosum=c.blosum=(float)metrics.blosum;
				sink.accept(i+1,c,metrics);
			}
		}
		interface MetricSink{
			void accept(int rank,Comparison candidate,FamilyCalibration.Metrics metrics);
		}
		/** Inspect the common DDL top+ties window without changing comparison scores or scoring counters. */
		void diagnose(byte[] raw,String id,Result result,Counters counters){
			counters.diagnosticQueries++;
			final Truth expected=truth.get(id); result.truth=expected;
			if(expected==null){result.boundary=0;}
			else if(expected.ordinal<0){result.boundary=1;}
			else{result.boundary=2;}
			int limit=Math.min(top,shortlist.size());
			if(limit>0){
				final double cutoff=shortlist.get(limit-1).ddlScore;
				while(limit<shortlist.size() && shortlist.get(limit).ddlScore==cutoff){limit++;}
			}
			result.windowSize=limit;
			int position=-1;
			if(expected!=null && expected.ordinal>=0){
				for(int i=0; i<shortlist.size(); i++){
					if(shortlist.get(i).ordinal==expected.ordinal){position=i; result.boundary=i<limit ? 4 : 3; break;}
				}
			}
			// Evaluate the entire common window, including DDL-autoaccepted queries and missing truth.
			queryCounts.clear(); queryCounts.add(raw); l1(queryCounts,querySpectrum);
			dimerRowSums(querySpectrum,queryMonomer);
			centerMonomers(queryMonomer,background,queryCentered);
			final float dimerNorm=norm(querySpectrum),monomerNorm=norm(queryMonomer),centeredNorm=norm(queryCentered);
			if(combined){
				prepareQueryScalars(raw,counters);
				scalarBounds.combineComputed(queryMonomer,true,queryScalars,queryScalarMask,queryCombined);
			}
			final double queryCombinedNorm=combined ? combinedNorm(queryCombined) : 0;
			for(int i=0; i<limit; i++){
				final Comparison c=shortlist.get(i);
				c.diagnosticDimer=cosine(querySpectrum,c.family.spectrum,dimerNorm,c.family.spectrumNorm);
				c.diagnosticMonomer=cosine(queryMonomer,monomerSpectra[c.ordinal],monomerNorm,monomerNorms[c.ordinal]);
				c.diagnosticCentered=cosine(queryCentered,centeredSpectra[c.ordinal],centeredNorm,centeredNorms[c.ordinal]);
				if(combined){
					c.diagnosticCombined=combinedCosine(queryCombined,combinedSpectra[c.ordinal],
						queryCombinedNorm,combinedNorms[c.ordinal]);
				}
				counters.diagnosticFamilies++;
			}
			if(position>=0 && position<limit){
				final Comparison target=shortlist.get(position);
				result.truthRanks[0]=position+1; result.truthRanks[1]=result.truthRanks[2]=result.truthRanks[3]=1;
				final double targetDimer=target.ddlScore+target.diagnosticDimer,
					targetMonomer=target.ddlScore+target.diagnosticMonomer;
				final double targetCentered=target.ddlScore+target.diagnosticCentered;
				if(combined){result.truthRanks[4]=1;}
				for(int i=0; i<limit; i++){
					final Comparison c=shortlist.get(i);
					if(precedes(c.ddlScore+c.diagnosticDimer,c.family.rank,targetDimer,target.family.rank)){result.truthRanks[1]++;}
					if(precedes(c.ddlScore+c.diagnosticMonomer,c.family.rank,targetMonomer,target.family.rank)){result.truthRanks[2]++;}
					if(precedes(c.ddlScore+c.diagnosticCentered,c.family.rank,targetCentered,target.family.rank)){
						result.truthRanks[3]++;
					}
					if(combined && precedes(c.ddlScore+c.diagnosticCombined,c.family.rank,
							target.ddlScore+target.diagnosticCombined,target.family.rank)){result.truthRanks[4]++;}
				}
			}
			for(int mode=0; mode<(combined ? 5 : 4); mode++){counters.truthStatus[mode][truthStatus(result,mode,top)]++;}
		}
		final DDLFamilySearch.Index index;
		final FamilyReference[] families;
		private final FamilyReference[] assignmentFamilies;
		/** Experimental constant-floor collector; deliberately off unless selected before worker creation. */
		private final boolean crossingList;
		final ProteinKmerGeometry geometry;
		final int top, ddlAccept, k, partitions, overlap;
		double ddlReject;
		final DDLPentamerBlacklist blacklist;
		final float identityFloor,blosumFloor,identityLowerReduction;
		final EvaluationMargins margins;
		final FamilyLengthScore.Worker lengthRanker;
		final FamilyLengthScore.Mode lengthMode;
		final FamilyHeuristicScore heuristicRanker;
		final FamilyGcPenalty familyGcPenalty;
		final FamilyAssignmentOptions assignmentOptions;
		final RuntimeCandidateSource assignmentSource;
		final RuntimeFamilyDescriptors assignmentDescriptors;
		final DDLFamilySearch.Workspace assignmentMemberWork,assignmentConsensusWork,assignmentDiagonalWork,assignmentSeen;
		final FamilyAssignment.Workspace assignmentWork;
		final FamilyAssignment.Result assignmentResult;
		byte[] assignmentRaw;
		boolean assignmentConsensusSketched;
		int directConsensusQuerySize;
		boolean sharedSearchRan;
		private boolean queryGcInitialized,queryGcAvailable;
		private double queryGc;
		/** Reject stale/malformed values before any early-return scoring branch. */
		void setQueryGc(boolean available,double value){
			require(!queryGcInitialized,"Query GC must be cleared before worker reuse");
			require(Double.isFinite(value) && value>=0 && value<=1 && (available || value==0),
				"Query GC must be a finite measured fraction, or explicit missing with zero storage");
			queryGcAvailable=available;queryGc=value;queryGcInitialized=true;
		}
		void clearQueryGc(){queryGcInitialized=false;queryGcAvailable=false;queryGc=0;}
		final FamilyInverseRarityScore inverseRarityRanker;
		final boolean lengthScaledShortAdmission;
		final FamilyLengthAdmission familyAdmission;
		final FamilyHitFloorVector hitFloors;
		final FamilyLengthPolicy lengthPolicy;
		final float lengthAmplitude;
		final int[] rankedTop;int rankedTopSize;long lengthGeneration;
		final long seed;
		void prepareQueryScalars(byte[] raw,Counters counters){
			if(queryScalarsReady){return;}
			queryScalarMask=ConsensusScalars.computeScalarMask(raw,raw.length,queryScalars,0);
			queryScalarsReady=true; counters.scalarComputations++;
		}
		final boolean useCosine,gateCosine,centered,combined,union,scalarGates,candidateOnly,positional,legacyAlignment,podsumAlignment;
		final ProteinPositionMode positionMode;
		final double[] queryScalars=new double[5];
		int queryScalarMask;
		boolean queryScalarsReady;
		final ScalarBounds scalarBounds;
		final double[][] combinedSpectra;
		final double[] combinedNorms,queryCombined;
		final char[] sketch;
		final Comparison[] comparisons;
		final ArrayList<Comparison> shortlist=new ArrayList<Comparison>();
		final ArrayList<Comparison> dirty=new ArrayList<Comparison>();
		final DDLFamilySearch.Workspace work;
		final double[] inverseRarityScores, inverseRarityScratch;
		int[] featureOrdinals,featureRanks,featureHits,featureScalarMasks;
		double[] featureRarity,featureLength,featureCosine,featureHydrophobicity;
		RawHitObserver rawHitObserver;
		CandidateObserver candidateObserver;
		FamilyAlignmentCounts residueCounts;
		final boolean overhangOnly;
		boolean overhangDiagnostics;
		long overhangCompared,overhangTrimPositive,overhangTrimPositiveNonpositive;
		long overhangMeasured,overhangSpanFailed,overhangIdentityEligible,overhangIdentityRemoved;
		final boolean indexPruned,indexDirect;
		final int indexOrder;
		final int[] keyOrder,occupied;
		final ddl.DDLQueryOrigins keyOrigins;
		final ProteinSpectrum.Spectrum queryCounts;
		final float[] querySpectrum,queryRankingSpectrum,queryMonomer,queryCentered;
		final float[][] monomerSpectra,centeredSpectra;
		final float[] monomerNorms,centeredNorms,background;
		final HashMap<String,Truth> truth;
		final FamilyCalibration.Metrics metrics;
		final FamilyAlignmentMetric.Worker alignment;
		final FamilyAlignmentMetric.Observation observation;
		final FamilyMatchInformation.Binding information;
		final DDLFamilySearch.Index consensusIndex;
		final DDLFamilySearch.Index overlayIndex;
		final char[][] consensusRows,consensusPositions;
		final int[][] directConsensusRows;
		final long[][] directConsensusLongRows;
		final ProteinKmerGeometry diagonalRowGeometry;
		final boolean consensusDiagonal,consensusGraded;
		final int consensusDiagonalTolerance;
		final char[] consensusQueryPositions;
		final ddl.DDLQueryOrigins consensusOrigins;
		final int[] assignmentDiagonalOffsets;
		final DDLDimerDiagonal.Workspace assignmentDimerWork;
		final DDLDimerDiagonal.Mode diagonalStreakMode;
		final DDLFamilySearch.DiagonalResult assignmentDiagonalResult=new DDLFamilySearch.DiagonalResult();
		final DDLDimerDiagonal.GraduatedParameters diagonalGraduated;
		int consensusEventCount;
		int[] consensusEventFamilies=new int[16],consensusEventValues=new int[128];
	}

	private static String alignmentTerminal(FamilyAlignmentMetric.State state){
		if(state==FamilyAlignmentMetric.State.INPUT_TOO_SHORT){return "input_too_short";}
		if(state==FamilyAlignmentMetric.State.NO_ALIGNMENT){return "no_alignment";}
		if(state==FamilyAlignmentMetric.State.SPAN_TOO_SHORT){return "span_too_short";}
		throw new IllegalArgumentException("Measured alignments have no failed terminal");
	}

	static final class Result{
		void clear(){clearAssignment(); dpAttempts=windowSize=0; boundary=0; truth=null; Arrays.fill(truthRanks,0);
			refinementCalls=refinementRejected=refinementSkipped=0;
			gcPairsChecked=gcPairsRemoved=0;
			hitAdmittedFamilies=collectedFamilies=hitRejectedFamilies=-1;
			shortlistCandidates=alignmentCalls=alignmentAccepts=alignmentInputSkips=alignmentUnavailable=
				alignmentProviderCalls=0;
			deferredFamily=-1; deferredIdentity=deferredBlosum=0; deferredBlosumPass=false;
			terminal="no_hit";
			admissionFloor=admissionFloorMax=0;
			ddlActive=cosineWindow=dpShortlist=identityRejects=blosumRejects=0;
		}
		void clearAssignment(){
			informationRatio=0;informationMeasured=false;
			rawScore=denominatorSelf=0;
			querySpan=referenceSpan=0;
			queryStart=queryEnd=referenceStart=referenceEnd=-1;
			family=-1; ddl=-1; ddlScore=-1; cosine=identity=blosum=0; combinedCosine=0;
			cosineMeasured=combinedMeasured=false; ddlPosition=dpAttempt=0; rankedPosition=-1;
			alignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
		}
		void set(Comparison c){
			informationRatio=0;informationMeasured=false;
			rawScore=denominatorSelf=0;
			querySpan=referenceSpan=0;
			queryStart=queryEnd=referenceStart=referenceEnd=-1;
			family=c.ordinal; ddl=c.ddlHits; ddlScore=c.ddlScore; cosine=c.cosine; identity=blosum=0;
			combinedCosine=c.combinedCosine;
			cosineMeasured=c.cosineMeasured; combinedMeasured=c.combinedMeasured;
			ddlPosition=c.ddlPosition; rankedPosition=c.rankedPosition; dpAttempt=0; alignmentState=c.alignmentState;
		}
		boolean assigned(){return family>=0;}
		/** Copy only already measured bounds; unavailable observations retain four explicit sentinels. */
		void setAlignmentInterval(final int qStart, final int qEnd, final int rStart, final int rEnd){
			require(qStart==-1 && qEnd==-1 && rStart==-1 && rEnd==-1 ||
				qStart>=0 && qEnd>=qStart && rStart>=0 && rEnd>=rStart,
				"Alignment endpoints must be complete inclusive residue intervals or all unavailable");
			queryStart=qStart;queryEnd=qEnd;referenceStart=rStart;referenceEnd=rEnd;
		}
		double informationRatio;
		boolean informationMeasured;
		int rawScore,denominatorSelf;
		int querySpan,referenceSpan;
		int queryStart=-1,queryEnd=-1,referenceStart=-1,referenceEnd=-1;
			int family=-1, ddl=-1;
			double ddlScore=-1;
		int deferredFamily=-1;
		float deferredIdentity,deferredBlosum;
		boolean deferredBlosumPass;
		float cosine,identity,blosum;
		double combinedCosine;
		boolean cosineMeasured,combinedMeasured;
		FamilyAlignmentMetric.State alignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
		int ddlPosition,dpAttempt,dpAttempts,windowSize,boundary;
		int rankedPosition=-1;
		int shortlistCandidates,alignmentCalls,alignmentAccepts,alignmentInputSkips,alignmentUnavailable,
			alignmentProviderCalls;
		int refinementCalls,refinementRejected,refinementSkipped;
		int hitAdmittedFamilies=-1,collectedFamilies=-1,hitRejectedFamilies=-1;
		long gcPairsChecked,gcPairsRemoved;
		String terminal="no_hit";
		int ddlActive,cosineWindow,dpShortlist,identityRejects,blosumRejects;
		double admissionFloor,admissionFloorMax;
		Truth truth;
		final int[] truthRanks=new int[RANK_MODES.length];
	}

	static final class Comparison{
		Comparison(int ordinal_,FamilyReference family_,float[] rankingSpectrum_,float rankingNorm_){
			ordinal=ordinal_; family=family_; rankingSpectrum=rankingSpectrum_; rankingNorm=rankingNorm_;
		}
		void reset(){
			ddlScore=ddlHits=-1; ddlPosition=0; rankedPosition=-1; cosine=identity=blosum=0;
			combinedCosine=heuristicScore=0;
			inverseLengthFactor=inverseHydrophobicity=0;
			cosineMeasured=combinedMeasured=heuristicMeasured=heuristicProtected=false;
			fractionalScore=false;
			alignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
		}
		double rank(){return fractionalScore ? ddlScore+cosine : ddlHits+cosine;}
		final int ordinal;
		final FamilyReference family;
		final float[] rankingSpectrum;
		final float rankingNorm;
		int ddlHits=-1,ddlPosition=0;
		int rankedPosition=-1;
		float cosine,identity,blosum;
		float diagnosticDimer,diagnosticMonomer,diagnosticCentered;
		double ddlScore,combinedCosine,diagnosticCombined,lengthScore,heuristicScore,inverseLengthFactor,inverseHydrophobicity;
		boolean cosineMeasured,combinedMeasured,heuristicMeasured,heuristicProtected;
		boolean fractionalScore;
		FamilyAlignmentMetric.State alignmentState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
	}

	private static FamilyReference[] legacyFamilies(Model[] models,Gate[] gates,
			ProteinSpectrum.Spectrum[] spectra,FamilyCensus.Entry[] metadata,int width){
		final FamilyReference[] families=new FamilyReference[models.length];
		for(int i=0; i<families.length; i++){
			final Model model=models[i];
			final Gate gate=gates[i];
			final ProteinSpectrum.Spectrum spectrum=spectra[i];
			final float[] frequencies=new float[DIMER_WIDTH];
			l1(spectrum,frequencies);
			final FamilyCensus.Entry entry=metadata[i];
			families[i]=new FamilyReference(model.id,model.rank,entry.members,entry.residues,
				entry.validWords,model.sequence,new char[width],frequencies,
				FamilyGateCodec.lower(gate.cosineLower),FamilyGateCodec.lower(gate.identityLower),
				FamilyGateCodec.lower(gate.blosumLower),
				(float)gate.cosineUpper,(float)gate.identityUpper,
				(float)gate.blosumFinal);
		}
		return families;
	}

	private static void l1(ProteinSpectrum.Spectrum counts,float[] frequencies){
		if(counts.total==0){
			Arrays.fill(frequencies,0);
		}else{
			for(int i=0; i<frequencies.length; i++){frequencies[i]=(float)(counts.counts[i]/(double)counts.total);}
		}
	}

	/** Raw row sums in ProteinSpectrum's base20 left/right order; not direct residue counts.
	 * Terminal residues and canonical runs of length1 contribute no outgoing dimer. */
	public static void dimerRowSums(float[] dimers,float[] monomers){
		assert(dimers!=null && dimers.length==DIMER_WIDTH && monomers!=null && monomers.length==MONOMER_WIDTH) :
			"ProteinSpectrum k2 uses400 row-major entries; ranking projection requires20 distinct output entries";
		for(int row=0; row<MONOMER_WIDTH; row++){
			float sum=0;
			for(int col=0; col<MONOMER_WIDTH; col++){sum+=dimers[row*MONOMER_WIDTH+col];}
			monomers[row]=sum;
		}
	}

	/** Frozen population bounds; not fitted to the loaded roster or query panel. */
	public static final class ScalarBounds{
		public ScalarBounds(double[] min_,double[] max_,double scale_){
			if(min_==null || max_==null || min_.length!=ConsensusScalars.SCALAR_COUNT ||
					max_.length!=ConsensusScalars.SCALAR_COUNT || (scale_!=1 && scale_!=0.1)){
				throw new IllegalArgumentException("Combined25 requires five bounds and scalarscale=1 or 0.1");
			}
			min=min_.clone(); max=max_.clone(); scale=scale_;
			for(int i=0; i<min.length; i++){
				if(!finite(min[i]) || !finite(max[i]) || !(min[i]<max[i]) || !finite(max[i]-min[i])){
					throw new IllegalArgumentException("Combined25 scalar bounds must have finite positive range: "+SCALAR_NAMES[i]);
				}
			}
		}
		/** Copy raw outgoing row sums unchanged; append full-double consensus/query scalars.
		 * Only queries have the literal-zero override. No per-sequence scratch allocation. */
		public void combine(float[] monomers,byte[] raw,boolean query,double[] out){
			assert(monomers!=null && monomers.length==MONOMER_WIDTH && raw!=null && out!=null && out.length==COMBINED_WIDTH) :
				"Combined25 needs20 raw rows plus5 scalars in a separate reusable output; no residue-frequency substitution";
			boolean nonzero=false;
			for(int i=0; i<MONOMER_WIDTH; i++){
				assert(Float.isFinite(monomers[i]) && monomers[i]>=0) :
					"Nonnegative finite dimer row sums are required for [0,1] cosine";
				out[i]=monomers[i]; nonzero|=monomers[i]!=0;
			}
			if(query && !nonzero){Arrays.fill(out,0); return;}
			final int mask=ConsensusScalars.computeScalarMask(raw,raw.length,out,MONOMER_WIDTH);
			if(mask==0){
				throw new IllegalArgumentException("Combined25 reference has no canonical residues for consensus scalars");
			}
			scaleScalars(out,mask);
		}
		/** Reuse the once-per-query raw scalars for ranking. Undefined coordinates rank as zero;
		 * the autofail gate separately skips them through the validity mask. */
		public void combineComputed(float[] monomers,boolean query,double[] scalars,int mask,double[] out){
			if(monomers==null || monomers.length!=MONOMER_WIDTH || scalars==null || scalars.length!=5 ||
					out==null || out.length!=COMBINED_WIDTH || (mask&~ConsensusScalars.ALL_DEFINED)!=0){
				throw new IllegalArgumentException(
					"Combined25 requires20 monomers,5 scalars,25 output coordinates and a five-bit mask");
			}
			boolean nonzero=false;
			for(int i=0;i<MONOMER_WIDTH;i++){
				assert(Float.isFinite(monomers[i]) && monomers[i]>=0) : "Nonnegative finite monomer rows required";
				out[i]=monomers[i]; nonzero|=monomers[i]!=0;
			}
			if(query && !nonzero){Arrays.fill(out,0); return;}
			if(mask==0){throw new IllegalArgumentException("Combined25 nonzero spectrum has no defined scalars");}
			for(int i=0;i<5;i++){out[MONOMER_WIDTH+i]=scalars[i];}
			scaleScalars(out,mask);
		}
		private void scaleScalars(double[] out,int mask){
			for(int i=0; i<ConsensusScalars.SCALAR_COUNT; i++){
				final double value=out[MONOMER_WIDTH+i];
				if(!finite(value)){throw new IllegalArgumentException("Nonfinite combined25 scalar: "+SCALAR_NAMES[i]);}
				out[MONOMER_WIDTH+i]=(mask&(1<<i))==0 ? 0 : scale*Math.max(0,Math.min(1,(value-min[i])/(max[i]-min[i])));
			}
		}
		private final double[] min,max;
		private final double scale;
	}

	/** All violated enabled/defined scalar intervals, not merely the first failure.
	 * Bounds are inclusive; a passing pair still needs the existing alignment gates. */
	public static int scalarFailureMask(FamilyReference family,double[] values,int queryMask){
		if(family==null || values==null || values.length!=5 || (queryMask&~ConsensusScalars.ALL_DEFINED)!=0){
			throw new IllegalArgumentException("Scalar gate needs a family, five finite query scalars and a five-bit mask");
		}
		int failures=0;
		final int enabled=family.scalarMask&queryMask;
		for(int i=0;i<5;i++){
			if(!Double.isFinite(values[i])){throw new IllegalArgumentException("Nonfinite query scalar: "+SCALAR_NAMES[i]);}
			if((enabled&(1<<i))!=0 && (values[i]<family.scalarBounds[2*i] ||
					values[i]>family.scalarBounds[2*i+1])){failures|=1<<i;}
		}
		return failures;
	}

	private static ScalarBounds scalarBounds(HashMap<String,String> options,RankingFeatures features) throws Exception{
		return scalarBounds(options,features,FamilyCalibration.VerificationMode.SHA80);
	}

	/** Explicit resident input policy; the scalar schema and arithmetic are unchanged. */
	private static ScalarBounds scalarBounds(HashMap<String,String> options,RankingFeatures features,
			FamilyCalibration.VerificationMode verificationMode) throws Exception{
		require(verificationMode!=null,"Scalar bounds need an explicit verification policy");
		if(features!=RankingFeatures.COMBINED25){
			if(containsAny(options,new String[]{"scalarbounds","scalarboundssha80","scalarscale"})){
				throw new IllegalArgumentException("Scalar bounds/scale require rankingfeatures=combined25");
			}
			return null;
		}
		final double scale=Double.parseDouble(required(options,"scalarscale"));
		final Path file=Paths.get(required(options,"scalarbounds")).toAbsolutePath().normalize();
		verifyScalarInput(file,required(options,"scalarboundssha80"),verificationMode);
		final double[] min=new double[ConsensusScalars.SCALAR_COUNT],max=new double[ConsensusScalars.SCALAR_COUNT];
		final ByteFile reader=ByteFile.makeByteFile(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int rows=0;
		try{
			header(reader,"scalar\trows\tmin\tmax\tmin_family\tmax_family");
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				lp.set(line);
				if(rows>=min.length || lp.terms()!=6 || !lp.termEquals(SCALAR_NAMES[rows],0) || lp.parseLong(1)!=79565){
					throw new IllegalArgumentException("Combined25 bounds require five ordered scalar rows from79565 families");
				}
				truthToken(lp.parseString(4)); truthToken(lp.parseString(5));
				min[rows]=Double.parseDouble(lp.parseString(2)); max[rows]=Double.parseDouble(lp.parseString(3)); rows++;
			}
		}finally{if(reader.close()){throw new IllegalStateException("Scalar bounds read failed");}}
		if(rows!=min.length){throw new IllegalArgumentException("Combined25 bounds are incomplete");}
		verifyScalarInput(file,required(options,"scalarboundssha80"),verificationMode);
		return new ScalarBounds(min,max,scale);
	}
	/** Shared combined25 parser for family-side calibration; identical pinned bounds and scaling. */
	public static ScalarBounds combinedBounds(HashMap<String,String> options) throws Exception{
		return scalarBounds(options,RankingFeatures.COMBINED25);
	}
	/** Preparation supplies inherited identity explicitly while retaining the canonical scalar parser. */
	static ScalarBounds combinedBounds(HashMap<String,String> options,
			FamilyCalibration.VerificationMode verificationMode) throws Exception{
		return scalarBounds(options,RankingFeatures.COMBINED25,verificationMode);
	}
	private static void verifyScalarInput(Path file,String identity,
			FamilyCalibration.VerificationMode verificationMode) throws Exception{
		if(verificationMode==FamilyCalibration.VerificationMode.SHA80){pin(file,identity);return;}
		if(!"unmeasured".equals(identity)){DigestSuffix.requireSuffix(identity,"inherited scalar identity");}
		require(Files.isRegularFile(file) && !Files.isSymbolicLink(file),
			"Structural scalar input must be a regular file: "+file);
	}

	public static double combinedNorm(double[] values){
		assert(values!=null && values.length==COMBINED_WIDTH) :
			"Combined cosine requires25 coordinates, not legacy float spectra";
		double sum=0;
		for(double value : values){sum+=value*value;}
		return Math.sqrt(sum);
	}
	/** Shared deployed summed similarity; query/family ordinal breaks exact summed-score ties. */
	public static double combinedRankingScore(int ddl,double cosine){
		assert(ddl>=0 && ddl<=1024 && Double.isFinite(cosine) && cosine>=0 && cosine<=1) :
			"DDL registers and clamped combined cosine bound the ranking score";
		return ddl+cosine;
	}

	/** Fractional assignment evidence retains the qualified unbounded weighted-hit domain. */
	public static double combinedRankingScore(double ddl,double cosine){
		assert(Double.isFinite(ddl) && ddl>=0 && Double.isFinite(cosine) && cosine>=0 && cosine<=1) :
			"Ranking requires finite nonnegative evidence and clamped cosine; FamilyAssignment weights hits "+
			"without a fixed width ceiling: ddl="+ddl+" cosine="+cosine;
		return ddl+cosine;
	}

	public static double combinedCosine(double[] query,double[] reference,double qNorm,double rNorm){
		assert(query!=null && reference!=null && query.length==COMBINED_WIDTH && reference.length==COMBINED_WIDTH &&
			finite(qNorm) && finite(rNorm) && qNorm>=0 && rNorm>=0) :
			"Combined cosine must use finite norms from the same25D vectors";
		if(qNorm==0 || rNorm==0){return 0;}
		double dot=0;
		for(int i=0; i<COMBINED_WIDTH; i++){dot+=query[i]*reference[i];}
		final double value=dot/(qNorm*rNorm);
		if(!Double.isFinite(value)){
			throw new IllegalArgumentException("Combined cosine calculation produced a nonfinite score");
		}
		return Math.max(0,Math.min(1,value));
	}

	/** Member-weighted mean of the existing float row sums, not renormalized residue frequencies.
	 * Visit the loaded roster in order; multiply/add each coordinate and the member total in double,
	 * divide once, then cast each background coordinate once to float. Empty/zero-dimer families
	 * contribute neither numerator nor denominator. validWords counts configured protein words, not dimers.
	 * No eligible members means no defined background; fail during SearchConfig construction, before writers open. */
	public static float[] monomerBackground(FamilyReference[] families,float[][] monomers){
		assert(families!=null && monomers!=null && families.length==monomers.length) :
			"Background rows must match the loaded family roster so member weights apply to the right spectra";
		final double[] sums=new double[MONOMER_WIDTH];
		double members=0;
		for(int i=0; i<families.length; i++){
			final FamilyReference family=families[i];
			if(family.members==0 || family.spectrumNorm==0){continue;}
			assert(monomers[i]!=null && monomers[i].length==MONOMER_WIDTH) :
				"Eligible background family needs20 outgoing-dimer row sums: "+family.id;
			final double weight=family.members;
			members+=weight;
			for(int a=0; a<MONOMER_WIDTH; a++){sums[a]+=weight*monomers[i][a];}
		}
		if(members==0){
			throw new IllegalArgumentException(
				"Centered monomer background requires at least one nonempty family with nonzero dimer spectrum");
		}
		final float[] background=new float[MONOMER_WIDTH];
		for(int a=0; a<MONOMER_WIDTH; a++){background[a]=(float)(sums[a]/members);}
		return background;
	}

	/** Shared reference/query transform. All-zero dimer rows stay literal zero, not -background.
	 * Input and background are immutable; the caller supplies a distinct, reusable output. */
	public static void centerMonomers(float[] monomers,float[] background,float[] centered){
		assert(monomers!=null && background!=null && centered!=null && monomers.length==MONOMER_WIDTH &&
			background.length==MONOMER_WIDTH && centered.length==MONOMER_WIDTH && centered!=monomers && centered!=background) :
			"Centering requires20-entry vectors and a distinct output to preserve raw ranks and the shared background";
		boolean nonzero=false;
		for(float value : monomers){nonzero|=value!=0;}
		if(!nonzero){Arrays.fill(centered,0); return;}
		for(int a=0; a<MONOMER_WIDTH; a++){centered[a]=monomers[a]-background[a];}
	}

	private static float norm(float[] values){
		float sum=0;
		for(float value : values){sum+=value*value;}
		return (float)Math.sqrt(sum);
	}

	private static float cosine(float[] query,float[] reference,float qNorm,float rNorm){
		if(qNorm==0 || rNorm==0){return 0;}
		final float value=simd.Vector.fma(query,reference)/(qNorm*rNorm);
		if(!Float.isFinite(value)){throw new IllegalArgumentException("Cosine calculation produced a nonfinite score");}
		return value>1 ? 1 : value< -1 ? -1 : value;
	}

	private static final Comparator<Comparison> DDL_ORDER=new Comparator<Comparison>(){
		@Override
		public int compare(Comparison a,Comparison b){
			final int score=Double.compare(b.ddlScore,a.ddlScore);
			return score==0 ? Integer.compare(a.family.rank,b.family.rank) : score;
		}
	};

	private static final Comparator<Comparison> RANKING_ORDER=new Comparator<Comparison>(){
		@Override
		public int compare(Comparison a,Comparison b){
			final int score=Double.compare(b.rank(),a.rank());
			return score==0 ? Integer.compare(a.family.rank,b.family.rank) : score;
		}
	};

	private static final Comparator<Comparison> COMBINED_RANKING_ORDER=new Comparator<Comparison>(){
		@Override
		public int compare(Comparison a,Comparison b){
			assert(a.combinedMeasured && b.combinedMeasured) :
				"Combined25 ranking must score the whole top+ties window before ordering candidates";
			final int score=Double.compare(combinedRankingScore(b.ddlScore,b.combinedCosine),
				combinedRankingScore(a.ddlScore,a.combinedCosine));
			return score==0 ? Integer.compare(a.family.rank,b.family.rank) : score;
		}
	};
	private static final Comparator<Comparison> LENGTH_RANKING_ORDER=new Comparator<Comparison>(){
		@Override public int compare(Comparison a,Comparison b){
			assert(a.combinedMeasured && b.combinedMeasured &&
				Double.isFinite(a.lengthScore) && Double.isFinite(b.lengthScore)) :
				"Every eligible raw-hit candidate must have finite learned features before pre-truncation ordering";
			final int score=Double.compare(b.lengthScore,a.lengthScore);
			return score==0 ? Integer.compare(a.family.rank,b.family.rank) : score;
		}
	};
	private static final Comparator<Comparison> HEURISTIC_RANKING_ORDER=new Comparator<Comparison>(){
		@Override public int compare(Comparison a,Comparison b){
			assert(a.combinedMeasured && b.combinedMeasured && a.heuristicMeasured && b.heuristicMeasured &&
				Double.isFinite(a.heuristicScore) && Double.isFinite(b.heuristicScore)) :
				"Every DDL-eligible family must have a finite measured heuristic score before strict-top ordering";
			if(a.heuristicProtected!=b.heuristicProtected){return a.heuristicProtected ? -1 : 1;}
			final int score=Double.compare(b.heuristicScore,a.heuristicScore);
			return score==0 ? Integer.compare(a.family.rank,b.family.rank) : score;
		}
	};

	private static Gates loadGates(Path lower,Path upper,String[] names){
		final HashMap<String,Gate> gates=new HashMap<String,Gate>();
		final ByteFile low=ByteFile.makeByteFile(lower.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(low,FamilyCalibration.CUTOFF_HEADER);
			for(byte[] line=low.nextLine();line!=null;line=low.nextLine()){
				lp.set(line);
				if(lp.terms()!=10){throw new IllegalArgumentException("Wrong lower cutoff field count");}
				if(!lp.parseString(3).equals("CALIBRATED")){continue;}
				final String id=lp.parseString(1);
				if(gates.put(id,new Gate(gateDouble(lp,4),gateDouble(lp,6),gateDouble(lp,8)))!=null){
					throw new IllegalArgumentException("Duplicate lower gate for family: "+id);
				}
			}
		}finally{if(low.close()){throw new IllegalStateException("Lower cutoff read failed");}}
		final ByteFile up=ByteFile.makeByteFile(upper.toString(),false);
		try{
			header(up,"roster_rank\tfamily_id\tnegative_count\tcosine_upper\taligned_count"+
				"\tidentity_pct_upper\tblosum_a_sq_upper");
			for(byte[] line=up.nextLine();line!=null;line=up.nextLine()){
				lp.set(line);
				if(lp.terms()!=7){throw new IllegalArgumentException("Wrong upper cutoff field count");}
				final Gate gate=gates.get(lp.parseString(1));
				if(gate==null){continue;}
				if(gate.upperSet){throw new IllegalArgumentException("Duplicate upper gate for family: "+lp.parseString(1));}
				gate.setRawUpper(gateDouble(lp,3),gateDouble(lp,5),gateDouble(lp,6));
			}
		}finally{if(up.close()){throw new IllegalStateException("Upper cutoff read failed");}}
		final Gate[] linked=new Gate[names.length];
		for(int i=0; i<names.length; i++){
			final Gate gate=gates.remove(names[i].substring(5));
			if(gate==null || !gate.complete()){throw new IllegalArgumentException("Missing calibrated gates: "+names[i]);}
			linked[i]=gate;
		}
		if(!gates.isEmpty()){throw new IllegalArgumentException("Extra calibrated gates: "+gates.keySet());}
		return new Gates(linked);
	}

	private static Gates loadGates(Path[] lowers,Path[] uppers,String[] names,FamilyCensus census){
		final HashMap<String,Gate> gates=new HashMap<String,Gate>();
		final HashMap<String,Boolean> zeros=new HashMap<String,Boolean>();
		final LineParser1 lp=new LineParser1('\t');
		for(Path lower : lowers){
			final ByteFile low=ByteFile.makeByteFile(lower.toString(),false);
			try{
				header(low,FamilyCalibration.CUTOFF_HEADER);
				for(byte[] line=low.nextLine();line!=null;line=low.nextLine()){
					lp.set(line);
					if(lp.terms()!=10){throw new IllegalArgumentException("Wrong lower cutoff field count");}
					final int rank=lp.parseInt(0);
					final String id=lp.parseString(1);
					final int members=lp.parseInt(2);
					final FamilyCensus.Entry entry=census.get(rank,id);
					if(entry.members!=members){throw new IllegalArgumentException("Lower/census member mismatch: "+id);}
					final String status=lp.parseString(3);
					if(members<1){
						if(!status.equals("NO_MEMBERS") || !lp.parseString(4).equals("NA") || lp.parseInt(5)!=0 ||
								!lp.parseString(6).equals("NA") || lp.parseInt(7)!=0 ||
								!lp.parseString(8).equals("NA") || lp.parseInt(9)!=0){
							throw new IllegalArgumentException("Malformed zero-member lower row: "+id);
						}
						if(zeros.put(id,Boolean.TRUE)!=null){throw new IllegalArgumentException("Duplicate zero lower row: "+id);}
					}else{
						if(!status.equals("CALIBRATED")){throw new IllegalArgumentException("Uncalibrated live lower row: "+id);}
						final int cosineRetained=lp.parseInt(5), identityRetained=lp.parseInt(7), blosumRetained=lp.parseInt(9);
						final double cosine=gateDouble(lp,4), identity=gateDouble(lp,6), blosum=gateDouble(lp,8);
						if(!fraction(cosine) || !percent(identity) || !finite(blosum) ||
									!retained(members,cosineRetained) || !retained(members,identityRetained) ||
									!retained(members,blosumRetained)){
							throw new IllegalArgumentException("Malformed live lower row: "+id);
						}
						if(gates.put(id,new Gate(cosine,identity,blosum))!=null){
							throw new IllegalArgumentException("Duplicate lower gate for family: "+id);
						}
					}
				}
			}finally{if(low.close()){throw new IllegalStateException("Lower cutoff read failed");}}
		}
		final HashMap<String,Boolean> uppersSeen=new HashMap<String,Boolean>();
		for(Path upper : uppers){
			final ByteFile up=ByteFile.makeByteFile(upper.toString(),false);
			try{
				header(up,"roster_rank\tfamily_id\tnegative_count\tcosine_upper\taligned_count"+
				"\tidentity_pct_upper\tblosum_a_sq_upper");
				for(byte[] line=up.nextLine();line!=null;line=up.nextLine()){
					lp.set(line);
					if(lp.terms()!=7){throw new IllegalArgumentException("Wrong upper cutoff field count");}
					final int rank=lp.parseInt(0);
					final String id=lp.parseString(1);
					final FamilyCensus.Entry entry=census.get(rank,id);
					if(entry.members<1){throw new IllegalArgumentException("Upper row for zero-member family: "+id);}
					if(lp.parseInt(2)!=100000 || lp.parseInt(4)!=500){
						throw new IllegalArgumentException("Unexpected upper counts: "+id);
					}
					final double cosine=gateDouble(lp,3), identity=gateDouble(lp,5), blosum=gateDouble(lp,6);
					if(!fraction(cosine) || !percent(identity) || !finite(blosum)){
						throw new IllegalArgumentException("Malformed upper row: "+id);
					}
					final Gate gate=gates.get(id);
					if(gate==null){throw new IllegalArgumentException("Upper row lacks lower gate: "+id);}
					if(uppersSeen.put(id,Boolean.TRUE)!=null){
						throw new IllegalArgumentException("Duplicate upper gate for family: "+id);
					}
					gate.setRawUpper(cosine,identity,blosum);
				}
			}finally{if(up.close()){throw new IllegalStateException("Upper cutoff read failed");}}
		}
		final Gate[] linked=new Gate[names.length];
		for(int i=0; i<names.length; i++){
			final String id=names[i].substring(5);
			final Gate gate=gates.remove(id);
			if(gate==null || !gate.complete()){throw new IllegalArgumentException("Missing collection gates: "+id);}
			linked[i]=gate;
		}
		if(!gates.isEmpty() || zeros.size()!=census.zeros){
			throw new IllegalArgumentException("Collection gates do not match census");
		}
		return new Gates(linked);
	}

	private static Gates loadGatesA48(Path[] lowers,Path[] uppers,String[] names,FamilyCensus census){
		final HashMap<String,Gate> gates=new HashMap<String,Gate>();
		final HashMap<String,Boolean> zeros=new HashMap<String,Boolean>();
		final LineParser1 lp=new LineParser1('\t');
		for(Path lower : lowers){
			final ByteFile low=ByteFile.makeByteFile(lower.toString(),false);
			try{
				header(low,FamilyGateCodec.LOWER_HEADER);
				for(byte[] line=low.nextLine();line!=null;line=low.nextLine()){
					lp.set(line);
					if(lp.terms()!=10){throw new IllegalArgumentException("Wrong A48 lower cutoff field count");}
					final int rank=nonnegativeInt(lp,0);
					final String id=lp.parseString(1);
					final int members=nonnegativeInt(lp,2);
					final FamilyCensus.Entry entry=census.get(rank,id);
					if(entry.members!=members){throw new IllegalArgumentException("A48 lower/census member mismatch: "+id);}
					final String status=lp.parseString(3);
					if(members<1){
						if(!status.equals("NO_MEMBERS") || !lp.parseString(4).equals("NA") || nonnegativeInt(lp,5)!=0 ||
								!lp.parseString(6).equals("NA") || nonnegativeInt(lp,7)!=0 ||
								!lp.parseString(8).equals("NA") || nonnegativeInt(lp,9)!=0){
							throw new IllegalArgumentException("Malformed zero-member A48 lower row: "+id);
						}
						if(zeros.put(id,Boolean.TRUE)!=null){throw new IllegalArgumentException("Duplicate zero A48 lower row: "+id);}
					}else{
						if(!status.equals("CALIBRATED")){throw new IllegalArgumentException("Uncalibrated live A48 lower row: "+id);}
						final int cosineRetained=nonnegativeInt(lp,5);
						final int identityRetained=nonnegativeInt(lp,7);
						final int blosumRetained=nonnegativeInt(lp,9);
						final double cosine=FamilyGateCodec.readLower(lp,4);
						final double identity=FamilyGateCodec.readLower(lp,6);
						final double blosum=FamilyGateCodec.readLower(lp,8);
						if(!fraction(cosine) || !percent(identity) || !finite(blosum) ||
									!retained(members,cosineRetained) || !retained(members,identityRetained) ||
									!retained(members,blosumRetained)){
							throw new IllegalArgumentException("Malformed live A48 lower row: "+id);
						}
						if(gates.put(id,new Gate(cosine,identity,blosum))!=null){
							throw new IllegalArgumentException("Duplicate A48 lower gate for family: "+id);
						}
					}
				}
			}finally{if(low.close()){throw new IllegalStateException("A48 lower cutoff read failed");}}
		}
		final HashMap<String,Boolean> uppersSeen=new HashMap<String,Boolean>();
		for(Path upper : uppers){
			final ByteFile up=ByteFile.makeByteFile(upper.toString(),false);
			try{
				header(up,FamilyGateCodec.UPPER_HEADER);
				for(byte[] line=up.nextLine();line!=null;line=up.nextLine()){
					lp.set(line);
					if(lp.terms()!=7){throw new IllegalArgumentException("Wrong A48 upper cutoff field count");}
					final int rank=nonnegativeInt(lp,0);
					final String id=lp.parseString(1);
					final FamilyCensus.Entry entry=census.get(rank,id);
					if(entry.members<1){throw new IllegalArgumentException("A48 upper row for zero-member family: "+id);}
					if(nonnegativeInt(lp,2)!=100000 || nonnegativeInt(lp,4)!=500){
						throw new IllegalArgumentException("Unexpected A48 upper counts: "+id);
					}
					final double cosine=FamilyGateCodec.readCosineAccept(lp,3);
					final double identity=FamilyGateCodec.readUpper(lp,5);
					final double blosum=FamilyGateCodec.readFinalBlosum(lp,6);
					if(!finite(cosine) || cosine<0 ||
							!finite(identity) || identity<0 || !finite(blosum)){
						throw new IllegalArgumentException("Malformed A48 upper row: "+id);
					}
					final Gate gate=gates.get(id);
					if(gate==null){throw new IllegalArgumentException("A48 upper row lacks lower gate: "+id);}
					if(uppersSeen.put(id,Boolean.TRUE)!=null){
						throw new IllegalArgumentException("Duplicate A48 upper gate for family: "+id);
					}
					gate.setFinalUpper(cosine,identity,blosum);
				}
			}finally{if(up.close()){throw new IllegalStateException("A48 upper cutoff read failed");}}
		}
		final Gate[] linked=new Gate[names.length];
		for(int i=0; i<names.length; i++){
			final String id=names[i].substring(5);
			final Gate gate=gates.remove(id);
			if(gate==null || !gate.complete()){throw new IllegalArgumentException("Missing A48 collection gates: "+id);}
			linked[i]=gate;
		}
		if(!gates.isEmpty() || zeros.size()!=census.zeros){
			throw new IllegalArgumentException("A48 collection gates do not match census");
		}
		return new Gates(linked);
	}

	private static double gateDouble(LineParser1 lp,int term){
		return Double.parseDouble(lp.parseString(term));
	}

	private static boolean fraction(final double value){return value>=0 && value<=1 && value<Double.POSITIVE_INFINITY;}
	private static boolean percent(final double value){return value>=0 && value<=100 && value<Double.POSITIVE_INFINITY;}
	private static boolean finite(final double value){
		return value<Double.POSITIVE_INFINITY && value>Double.NEGATIVE_INFINITY;
	}
	private static boolean retained(final int members, final int retained){
		return retained>=members-members/100 && retained<=members;
	}

	private static DDLFamilySearch.Index loadIndex(ReferenceFiles[] references,int k,long seed,int width,
			Path work) throws Exception{
		final Path list=Files.createTempFile(work,"family_tail_cascade_profiles",".tsv");
		try{
			final StringBuilder sb=new StringBuilder();
			for(ReferenceFiles r : references){
				sb.append(r.profiles).append('\t').append(r.profilesHash).append('\t')
					.append(r.summaryHash).append('\n');
			}
			write(list,sb.toString());
			return DDLFamilySearch.loadForSearch(list,width,"nonempty",k,seed,true,false,false);
		}finally{Files.deleteIfExists(list);}
	}

	private static DDLFamilySearch.Index loadIndex(FamilyReference[] families,int threads){
		final String[] names=new String[families.length];
		final char[][] rows=new char[families.length][];
		for(int i=0; i<families.length; i++){
			final FamilyReference family=families[i];
			names[i]="tail:"+family.id;
			rows[i]=family.ddl;
		}
		return DDLFamilySearch.Index.parallel(names,rows,null,threads);
	}

	/** Replace only DDL rows, preserving the pinned package's family order and immutable payloads. */
	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,int threads,
			boolean positional,int partitions,int overlap,DDLPentamerBlacklist blacklist) throws Exception{
		return loadReplacementIndex(families,list,ProteinKmerGeometry.exact(5),threads,
			positional,partitions,overlap,blacklist);
	}

	/** Replace only DDL rows, preserving the pinned package's family order and immutable payloads. */
	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,
			ProteinKmerGeometry geometry,int threads,boolean positional,int partitions,int overlap,
			DDLPentamerBlacklist blacklist) throws Exception{
		return loadReplacementIndex(families,list,geometry,threads,
			positional ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN,partitions,overlap,blacklist);
	}

	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,
			ProteinKmerGeometry geometry,int threads,ProteinPositionMode positionMode,int partitions,
			int overlap,DDLPentamerBlacklist blacklist) throws Exception{
		return DDLFamilySearch.Index.parallel(replacementNames(families),
			loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist),null,threads);
	}

	/** Default to halfway rejection for ordinary four-partition positional search.
	 * Calibration and rank diagnostics retain exhaustive indexing. Explicit direct
	 * completion also suppresses the default, while an explicit early flag wins.
	 */
	private static boolean indexEarlyReject(HashMap<String,String> options){
		assert(options!=null) : "Index policy must resolve from the same validated options used by the loader";
		final boolean production=options.containsKey("familyreferences") && options.containsKey("ddlprofiles") &&
			(!options.containsKey("mode") || options.get("mode").equals("search")) && !options.containsKey("rankout") &&
			positionMode(options,true).positional() &&
			(!options.containsKey("partitions") || integer(options,"partitions")==4) &&
			!optionalBoolean(options,"indexdirect",false);
		return optionalBoolean(options,"indexearlyreject",production);
	}

	/** Validate resolved search policy before reference loading. */
	private static boolean indexPruned(HashMap<String,String> options){
		final boolean early=indexEarlyReject(options),direct=optionalBoolean(options,"indexdirect",false);
		return indexPruned(early,direct,options);
	}

	/** Validate an already resolved search policy before reference loading. */
	private static boolean indexPruned(boolean early,boolean direct,HashMap<String,String> options){
		if(early && direct){
			throw new IllegalArgumentException("indexearlyreject and indexdirect are mutually exclusive experimental modes");
		}
		DDLFamilySearch.Index.parseScanOrder(options.containsKey("indexorder") ? options.get("indexorder") : "plain");
		return early || direct;
	}

	private enum ConsensusLookup{
		OFF(false,false), SUM(false,false), DIAGONAL(true,false), GRADED(true,true), OVERLAY_MAX(false,false);

		ConsensusLookup(boolean needsPositions_,boolean graded_){
			needsPositions=needsPositions_;
			diagonal=needsPositions_;
			graded=graded_;
		}

		private static ConsensusLookup parse(String value){
			final String lower=value.toLowerCase(Locale.ROOT);
			if(lower.equals("off") || lower.equals("false") || lower.equals("f")){return OFF;}
			if(lower.equals("sum") || lower.equals("true") || lower.equals("t")){return SUM;}
			if(lower.equals("diagonal")){return DIAGONAL;}
			if(lower.equals("graded")){return GRADED;}
			if(lower.equals("overlaymax") || lower.equals("overlay_max")){return OVERLAY_MAX;}
			throw new IllegalArgumentException("consensuslookup must be off, sum, diagonal, graded, or overlaymax");
		}

		final boolean needsPositions,diagonal,graded;
	}

	/** Brian's 2026-12-02 rule: suppressed members are valid only with an active consensus-bearing lookup.
	 * Unindexed diagonal rows do not restore missing consensus keys to candidate discovery.
	 */
	static boolean consensusCompanionEnabled(final HashMap<String,String> options){
		assert(options!=null) : "Suppression validation requires the effective callable options";
		final ConsensusLookup lookup=ConsensusLookup.parse(options.getOrDefault("consensuslookup","off"));
		if(lookup==ConsensusLookup.OFF){return false;}
		if(lookup==ConsensusLookup.OVERLAY_MAX){return true;}
		// The legacy search always adds its consensus stream; shared assignment uses explicit weights.
		return !optionalBoolean(options,"sharedassignment",false) ||
			nonnegativeDouble(options,"consensusweight",1)>0 ||
			lookup.needsPositions && nonnegativeDouble(options,"diagonalweight",0)>0;
	}

	/** Check declared metadata, including when the caller omitted the suppression or lookup option. */
	static void requireConsensusCompanion(final boolean suppressed,final boolean enabled,final String source){
		if(suppressed && !enabled){
			throw new IllegalArgumentException("Brian's 2026-12-02 dual-only rule: consensus-suppressed member profiles "+
				"require an enabled second lookup sketch containing consensus keys; off/omitted lookup or "+
				"an inactive consensus stream is invalid: "+source);
		}
	}

	/** The default early-rejection index retains no supplementary packed family rows. */
	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,
			int threads,boolean positional,int partitions,int overlap,DDLPentamerBlacklist blacklist,
			HashMap<String,String> options) throws Exception{
		return loadReplacementIndex(families,list,ProteinKmerGeometry.exact(5),threads,
			positional,partitions,overlap,blacklist,options);
	}

	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,
			ProteinKmerGeometry geometry,int threads,boolean positional,int partitions,int overlap,
			DDLPentamerBlacklist blacklist,HashMap<String,String> options) throws Exception{
		return loadReplacementIndex(families,list,geometry,threads,
			positional ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN,partitions,overlap,blacklist,options);
	}

	static DDLFamilySearch.Index loadReplacementIndex(FamilyReference[] families,Path list,
			ProteinKmerGeometry geometry,int threads,ProteinPositionMode positionMode,
			int partitions,int overlap,DDLPentamerBlacklist blacklist,
			HashMap<String,String> options) throws Exception{
		if(indexPruned(options) && (!positionMode.positional() || partitions!=4)){
			throw new IllegalArgumentException("Experimental index policy requires four positional partitions");
		}
		final int width=options.containsKey("width") ? integer(options,"width") : 1024;
		return replacementIndex(families,
			loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,width,null,
				false,consensusCompanionEnabled(options)),
			threads,positionMode,partitions,options);
	}

	/** File-backed and resident modal rows use the same exhaustive/pruned index policy. */
	private static DDLFamilySearch.Index replacementIndex(FamilyReference[] families, char[][] rows, int threads,
			ProteinPositionMode positionMode, int partitions, HashMap<String,String> options){
		assert(families!=null && rows!=null && rows.length==families.length) :
			"One modal row is required per validated live family";
		if(!indexPruned(options)){return DDLFamilySearch.Index.parallel(replacementNames(families), rows, null, threads);}
		if(!positionMode.positional() || partitions!=4){
			throw new IllegalArgumentException("Experimental index policy requires four positional partitions");
		}
		return DDLFamilySearch.Index.parallelPruned(replacementNames(families), rows, threads,
			indexEarlyReject(options),optionalBoolean(options,"indexdirect",false),
			options.containsKey("indexorder") ? options.get("indexorder") : "plain");
	}

	/** Validate the whole live package roster before callers shard or rebuild a local index. */
	static char[][] loadReplacementRows(FamilyReference[] families,Path list,boolean positional,
			int partitions,int overlap,DDLPentamerBlacklist blacklist) throws Exception{
		return loadReplacementRows(families,list,ProteinKmerGeometry.exact(5),
			positional,partitions,overlap,blacklist);
	}

	/** Validate the whole live package roster before callers shard or rebuild a local index. */
	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			boolean positional,int partitions,int overlap,DDLPentamerBlacklist blacklist) throws Exception{
		return loadReplacementRows(families,list,geometry,
			positional ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN,partitions,overlap,blacklist);
	}

	/** Require the exact stored coordinate system, even when both modes use positional tags. */
	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,
			DDLPentamerBlacklist blacklist) throws Exception{
		return loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,1024);
	}

	/** Explicit width is supplied by the validated classifier; historical helper callers retain1024. */
	private static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,
			int width) throws Exception{
		return loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,width,null);
	}

	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,
			DDLFamilySearch.StructuralInputs structuralInputs) throws Exception{
		return loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,1024,
			structuralInputs);
	}

	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,int width,
			DDLFamilySearch.StructuralInputs structuralInputs) throws Exception{
		return loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,width,
			structuralInputs,false);
	}

	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,int width,
			DDLFamilySearch.StructuralInputs structuralInputs,boolean requireConsensusSuppressed) throws Exception{
		// The explicit true overload is the fixed-profile dual preparation contract; defaults remain single.
		return loadReplacementRows(families,list,geometry,positionMode,partitions,overlap,blacklist,width,
			structuralInputs,requireConsensusSuppressed,requireConsensusSuppressed);
	}

	/** Preserve suppression proof separately from whether the consuming lookup actually uses consensus. */
	static char[][] loadReplacementRows(FamilyReference[] families,Path list,ProteinKmerGeometry geometry,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,int width,
			DDLFamilySearch.StructuralInputs structuralInputs,boolean requireConsensusSuppressed,
			boolean consensusCompanion) throws Exception{
		assert(families!=null && list!=null) : "Replacement needs the accepted live roster and a pinned profile list";
		require(DDLFamilyProfiles.validProfileWidth(width),"Replacement profiles require a supported power-of-two width");
		require(positionMode!=null,"Replacement profile identity requires an explicit coordinate mode");
		for(FamilyReference family:families){
			require(family!=null && family.members>0 && family.ddl.length==width,
				"Every live reference row must match the configured replacement width before index construction");
		}
		final DDLFamilySearch.Index source=structuralInputs==null ?
			DDLFamilySearch.loadForAttribution(list,width,geometry,0,positionMode.sketch,
				positionMode.positional() ? partitions : 1,positionMode.positional() ? overlap : 0,blacklist) :
			DDLFamilySearch.loadForAttributionStructural(list,width,geometry,0,positionMode.sketch,
				positionMode.positional() ? partitions : 1,positionMode.positional() ? overlap : 0,blacklist,structuralInputs);
		if(source.families()!=families.length){
			throw new IllegalArgumentException("Positional and packaged live-family counts differ");
		}
		final HashMap<String,Integer> ordinals=new HashMap<String,Integer>(families.length*2);
		for(int i=0;i<source.names.length;i++){
			if(ordinals.put(source.names[i],i)!=null){
				throw new IllegalArgumentException("Duplicate positional family: "+source.names[i]);
			}
		}
		final char[][] rows=new char[families.length][];
		final char[] consensus=new char[width];
		for(int i=0;i<families.length;i++){
			final String name="tail:"+families[i].id;
			final Integer ordinal=ordinals.remove(name);
			if(ordinal==null){throw new IllegalArgumentException("Missing positional profile for packaged family: "+name);}
			if(requireConsensusSuppressed && !source.consensusBound(ordinal.intValue())){
				throw new IllegalArgumentException("Overlay MAX needs a consensus-suppressed member profile for "+name);
			}
			if(source.consensusBound(ordinal.intValue())){
				requireConsensusCompanion(true,consensusCompanion,name);
				sketchDdl(families[i].consensusRaw,geometry,0,positionMode,partitions,overlap,blacklist,consensus);
				final int expectedKeys=source.consensusKeyCount(ordinal.intValue());
				final long expectedSignature=source.consensusKeySignatureV1(ordinal.intValue());
				final int actualKeys=DDLFamilyProfiles.consensusKeyCount(consensus);
				final long actualSignature=DDLFamilyProfiles.consensusKeySignatureV1(consensus);
				if(expectedKeys!=actualKeys || expectedSignature!=actualSignature){
					throw new IllegalArgumentException("Consensus-bound member profile no longer matches runtime consensus for "+
						name+": expected keys="+expectedKeys+" signature="+Long.toHexString(expectedSignature)+
						", observed keys="+actualKeys+" signature="+Long.toHexString(actualSignature));
				}
			}
			rows[i]=source.profileCopy(ordinal.intValue());
		}
		if(!ordinals.isEmpty()){throw new IllegalArgumentException("Extra positional families outside the accepted package");}
		return rows;
	}

	private static String[] replacementNames(FamilyReference[] families){
		final String[] names=new String[families.length];
		for(int i=0;i<families.length;i++){names[i]="tail:"+families[i].id;}
		return names;
	}

	/** Build the exact runtime consensus rows once for the SUM index and its occupancy rule. */
	private static char[][] consensusRows(final FamilyReference[] families,final ProteinKmerGeometry geometry,
			final long seed,final int width,final ProteinPositionMode positionMode,final int partitions,
			final int overlap,final DDLPentamerBlacklist blacklist){
		require(families!=null && width==FamilySumAdmission.WIDTH,
			"Summed admission derives occupancy from the same width-512 rows as its index");
		final char[][] rows=new char[families.length][width];
		for(int i=0;i<rows.length;i++){
			sketchDdl(families[i].consensusRaw,geometry,seed,positionMode,partitions,overlap,blacklist,rows[i]);
		}
		return rows;
	}

	private static DDLFamilySearch.Index consensusIndex(FamilyReference[] families,ProteinKmerGeometry geometry,
			long seed,int width,ProteinPositionMode positionMode,int partitions,int overlap,
			DDLPentamerBlacklist blacklist,int threads,boolean diagonal){
		require(positionMode!=null && (!diagonal || positionMode.positional()),
			"Diagonal consensus lookup requires positional profiles");
		final char[][] rows=new char[families.length][width];
		final char[][] positions=diagonal ? new char[families.length][width] : null;
		final ddl.DDLQueryOrigins origins=diagonal ? new ddl.DDLQueryOrigins(width) : null;
		for(int i=0; i<families.length; i++){
			final byte[] raw=families[i].consensusRaw;
			if(diagonal){
				DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,rows[i],blacklist,
					origins,positionMode);
				for(int b=0; b<width; b++){
					if(rows[i][b]==0){continue;}
					final int packed=stopRelativePosition(raw.length,origins.first[b]);
					require(packed>0 && packed<=Character.MAX_VALUE,
						"Consensus origin exceeds the packed diagonal coordinate width");
					positions[i][b]=(char)packed;
				}
			}else{
				sketchDdl(raw,geometry,seed,positionMode,partitions,overlap,blacklist,rows[i]);
			}
		}
		return DDLFamilySearch.Index.parallel(replacementNames(families),rows,null,positions,threads);
	}

	private static ConsensusDiagonalRows consensusDiagonalRows(FamilyReference[] families,ProteinKmerGeometry geometry,
			long seed,int width,ProteinPositionMode positionMode,int partitions,int overlap,
			DDLPentamerBlacklist blacklist){
		require(families!=null && positionMode!=null && positionMode.positional(),
			"Row-scan diagonal consensus requires positional profiles");
		final char[][] rows=new char[families.length][width];
		final char[][] positions=new char[families.length][width];
		final ddl.DDLQueryOrigins origins=new ddl.DDLQueryOrigins(width);
		for(int i=0;i<families.length;i++){
			final byte[] raw=families[i].consensusRaw;
			DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,rows[i],blacklist,
				origins,positionMode);
			for(int b=0;b<width;b++){
				if(rows[i][b]==0){continue;}
				final int packed=stopRelativePosition(raw.length,origins.first[b]);
				require(packed>0 && packed<=Character.MAX_VALUE,
					"Consensus origin exceeds the packed diagonal coordinate width");
				positions[i][b]=(char)packed;
			}
		}
		return new ConsensusDiagonalRows(rows,positions);
	}

	/** Validate the optional ranking policy before a loaded configuration is published. */
	private static void bindPseudoRanking(final SearchConfig config,final HashMap<String,String> options){
		final FamilyAssignmentOptions.PseudoRank mode=FamilyAssignmentOptions.PseudoRank.parse(options.get("pseudorank"));
		final double weight=nonnegativeDouble(options,"pseudoweight",0);
		require(mode==FamilyAssignmentOptions.PseudoRank.ADDITIVE || weight==0,
			"Only additive pseudo ranking accepts a nonzero pseudoweight");
		require(mode==FamilyAssignmentOptions.PseudoRank.OFF ||
			optionalBoolean(options,"sharedassignment",false) && config.directConsensusRows!=null &&
			config.alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM &&
			nonnegativeDouble(options,"diagonalweight",0)==0 &&
			!options.containsKey("diagonalfilterbelow") &&
			(!options.containsKey("diagonalfilterhits") || integer(options,"diagonalfilterhits")==0),
			"Pseudo ranking requires shared PODSUM K4 rows without a diagonal ranking/filter policy");
		config.pseudoRank=mode;config.pseudoWeight=weight;
	}

	private static ProteinKmerGeometry directDimerRowGeometry(final ProteinKmerGeometry geometry,
			final int rowK){
		final String name=geometry.name();
		final String prefix="dimer6+1,3,5+";
		require(name.startsWith(prefix),
			"diagonalrowk=4/5 requires a K6 dimer geometry with 1,3,5 starts");
		final ProteinKmerGeometry rowGeometry=ProteinKmerGeometry.dimers(rowK,
			rowK==4 ? "1,3" : "1,3,4", name.substring(prefix.length()));
		require(rowK==4 && rowGeometry.denseDimerKeySpace()==14400 ||
			rowK==5 && rowGeometry.denseDimerKeySpace()==1728000,
			"Direct dimer row geometry requires K4 120^2 or K5 120^3 dense keys");
		return rowGeometry;
	}

	private static int[][] directConsensusRows(final FamilyReference[] families,
			final ProteinKmerGeometry diagonalRowGeometry){
		final int[][] rows=new int[families.length][];
		for(int i=0;i<families.length;i++){
			rows[i]=DDLDimerDiagonal.makeRow(families[i].consensusRaw,diagonalRowGeometry);
		}
		return rows;
	}

	private static long[][] directConsensusLongRows(final FamilyReference[] families,
			final ProteinKmerGeometry diagonalRowGeometry){
		final long[][] rows=new long[families.length][];
		for(int i=0;i<families.length;i++){
			rows[i]=DDLDimerDiagonal.makeRowLong(families[i].consensusRaw,diagonalRowGeometry);
		}
		return rows;
	}

	private static final class ConsensusDiagonalRows{
		ConsensusDiagonalRows(char[][] rows_,char[][] positions_){rows=rows_;positions=positions_;}
		final char[][] rows,positions;
	}

	private static DDLFamilySearch.Index overlayIndex(FamilyReference[] families,char[][] memberRows,
			ProteinKmerGeometry geometry,long seed,int width,ProteinPositionMode positionMode,int partitions,int overlap,
			DDLPentamerBlacklist blacklist,int threads){
		return DDLFamilySearch.Index.parallel(replacementNames(families),
			overlayRows(families,memberRows,geometry,seed,width,positionMode,partitions,overlap,blacklist),
			null,threads);
	}

	static char[][] overlayRows(FamilyReference[] families,char[][] memberRows,ProteinKmerGeometry geometry,
			long seed,int width,ProteinPositionMode positionMode,int partitions,int overlap,
			DDLPentamerBlacklist blacklist){
		require(families!=null && memberRows!=null && families.length==memberRows.length,
			"Overlay rows require one consensus-suppressed member row per live family");
		final char[][] rows=new char[families.length][width];
		final char[] consensus=new char[width];
		for(int i=0;i<families.length;i++){
			require(memberRows[i]!=null && memberRows[i].length==width,
				"Overlay rows require member rows at the configured width");
			sketchDdl(families[i].consensusRaw,geometry,seed,positionMode,partitions,overlap,blacklist,consensus);
			for(int b=0;b<width;b++){
				final char key=consensus[b];
				require(key==0 || memberRows[i][b]!=key,
					"Consensus key survived member suppression for "+families[i].id+" bucket "+b);
				rows[i][b]=key==0 ? memberRows[i][b] : key;
			}
			Arrays.fill(consensus,(char)0);
		}
		return rows;
	}

	/** Convert a selected zero-based left start to a one-based stop-relative coordinate.
	 * Equal C-terminally aligned keys have equal coordinates even in unequal-length sequences.
	 */
	private static int stopRelativePosition(int sequenceLength,int zeroBasedStart){
		require(zeroBasedStart>=0 && zeroBasedStart<sequenceLength,
			"Occupied positional DDL register must record an in-sequence origin; origin="+zeroBasedStart+
			", length="+sequenceLength);
		return sequenceLength-zeroBasedStart;
	}

	static long sketchDdl(byte[] raw,int k,long seed,boolean positional,int partitions,int overlap,
			DDLPentamerBlacklist blacklist,char[] sketch){
		return sketchDdl(raw,ProteinKmerGeometry.exact(k),seed,positional,partitions,overlap,blacklist,sketch);
	}

	static long sketchDdl(byte[] raw,ProteinKmerGeometry geometry,long seed,boolean positional,int partitions,int overlap,
			DDLPentamerBlacklist blacklist,char[] sketch){
		return sketchDdl(raw,geometry,seed,positional ? ProteinPositionMode.FIXED : ProteinPositionMode.PLAIN,
			partitions,overlap,blacklist,sketch);
	}

	static long sketchDdl(byte[] raw,ProteinKmerGeometry geometry,long seed,
			ProteinPositionMode positionMode,int partitions,int overlap,DDLPentamerBlacklist blacklist,
			char[] sketch){
		require(positionMode!=null,"Query sketch mode must match the loaded family coordinate system");
		return positionMode.positional() ?
			DDLFamilyProfiles.sketchPositional(raw,geometry,seed,partitions,overlap,positionMode,sketch,blacklist) :
			DDLFamilyProfiles.sketch(raw,geometry,seed,sketch,blacklist);
	}

	private static LinkedSpectra loadSpectra(ReferenceFiles[] references,String[] names) throws Exception{
		final HashMap<String,ProteinSpectrum.Spectrum> loaded=new HashMap<String,ProteinSpectrum.Spectrum>();
		for(ReferenceFiles r : references){
			final HashMap<String,ProteinSpectrum.Spectrum> map=ProteinSpectrum.load(r.spectra.toString());
			for(String key : map.keySet()){
				if(loaded.put(key,map.get(key))!=null){throw new IllegalArgumentException("Duplicate dimer spectrum: "+key);}
			}
		}
		final ProteinSpectrum.Spectrum[] spectra=new ProteinSpectrum.Spectrum[names.length];
		for(int i=0; i<names.length; i++){
			spectra[i]=loaded.remove(names[i]);
			if(spectra[i]==null || spectra[i].k!=2){
				throw new IllegalArgumentException("Missing or invalid dimer spectrum: "+names[i]);
			}
		}
		if(!loaded.isEmpty()){
			throw new IllegalArgumentException("Unmatched spectra outside DDL profile roster: "+loaded.keySet());
		}
		return new LinkedSpectra(spectra);
	}

	private static FamilyCensus.Entry[] metadata(FamilyCensus census,String[] names){
		final FamilyCensus.Entry[] metadata=new FamilyCensus.Entry[names.length];
		for(int i=0; i<names.length; i++){metadata[i]=census.get(names[i].substring(5));}
		return metadata;
	}

	private static FamilyCensus.Entry[] metadata(Path members,String[] names){
		final HashMap<String,FamilyCensus.Entry> loaded=new HashMap<String,FamilyCensus.Entry>(names.length*2);
		final HashMap<String,Boolean> seen=new HashMap<String,Boolean>(names.length*2);
		final LineParser1 lp=new LineParser1('\t');
		final ByteFile input=ByteFile.makeByteFile(members.toString(),false);
		try{
			header(input,"roster_rank\tfamily_id\tmembers\tresidues\tvalid_words");
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=5){throw new IllegalArgumentException("Wrong members field count");}
				final String id=lp.parseString(1);
				final int count=lp.parseInt(2);
				final long residues=Long.parseLong(lp.parseString(3));
				final long words=Long.parseLong(lp.parseString(4));
				if(count<0 || residues<0 || words<0 || (count==0)!=(residues==0 && words==0) ||
						seen.put(id,Boolean.TRUE)!=null){
					throw new IllegalArgumentException("Malformed members row: "+id);
				}
				if(count==0){continue;}
				if(loaded.put(id,new FamilyCensus.Entry(id,count,residues,words))!=null){
					throw new IllegalArgumentException("Duplicate live members row: "+id);
				}
			}
		}finally{if(input.close()){throw new IllegalStateException("Members read failed");}}
		final FamilyCensus.Entry[] metadata=new FamilyCensus.Entry[names.length];
		for(int i=0; i<names.length; i++){
			final String id=names[i].substring(5);
			final FamilyCensus.Entry entry=loaded.remove(id);
			if(entry==null){throw new IllegalArgumentException("Missing members row: "+id);}
			metadata[i]=entry;
		}
		if(!loaded.isEmpty()){
			throw new IllegalArgumentException("Unmatched members outside DDL profile roster: "+loaded.keySet());
		}
		return metadata;
	}

	private static void validateProfileCensus(ReferenceFiles[] references,FamilyCensus census,int width){
		final HashMap<String,Boolean> seen=new HashMap<String,Boolean>(census.nonempty*2);
		final LineParser1 lp=new LineParser1('\t');
		for(ReferenceFiles r : references){
			final ByteFile input=ByteFile.makeByteFile(r.profiles.toString(),false);
			try{
				header(input,DDLFamilyProfiles.HEADER16);
				for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
					lp.set(line);
					if(lp.terms()!=10){throw new IllegalArgumentException("Wrong profile census field count");}
					final int buckets=lp.parseInt(2), members=lp.parseInt(3);
					final long residues=Long.parseLong(lp.parseString(4)), words=Long.parseLong(lp.parseString(5));
					final String namespace=lp.parseString(0), id=lp.parseString(1), mode=lp.parseString(6);
					if(!namespace.equals("tail")){
						throw new IllegalArgumentException("Unexpected profile row for collection: "+namespace+":"+id);
					}
					if(buckets!=width || !mode.equals("nonempty")){continue;}
					final FamilyCensus.Entry entry=census.get(id);
					if(entry.members<1 || entry.members!=members || entry.residues!=residues || entry.validWords!=words){
						throw new IllegalArgumentException("Profile/census mismatch: "+id);
					}
					if(seen.put(id,Boolean.TRUE)!=null){throw new IllegalArgumentException("Duplicate profile census row: "+id);}
				}
			}finally{if(input.close()){throw new IllegalStateException("Profile census read failed");}}
		}
		if(seen.size()!=census.nonempty){
			throw new IllegalArgumentException("Profile census roster does not cover every live family");
		}
	}

	private static Models loadModels(Path file,DDLFamilySearch.Index index,int maxReference) throws Exception{
		final Model[] models=new Model[index.families()];
		final ArrayList<String> canonicalIds=new ArrayList<String>();
		final HashMap<String,Integer> storage=new HashMap<String,Integer>(index.families()*2);
		for(int i=0; i<index.names.length; i++){
			if(!index.names[i].startsWith("tail:") || storage.put(index.names[i].substring(5),i)!=null){
				throw new IllegalArgumentException("Duplicate or non-tail DDL family: "+index.names[i]);
			}
		}
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int rank=0,found=0;
		try{
			header(input,HbmTailLibrary.MODELS_HEADER);
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=9 || lp.parseInt(0)!=rank){
					throw new IllegalArgumentException("Fixed model roster is not canonical");
				}
				final String id=lp.parseString(1);
				final Integer indexSlot=storage.remove(id);
				if(indexSlot!=null){
					final Path consensus=Paths.get(lp.parseString(2)).resolve("consensus.faa");
					final String hash=lp.parseString(6);
					pin(consensus,hash);
					models[indexSlot.intValue()]=new Model(rank,id,consensus(consensus,maxReference,id));
					pin(consensus,hash);
					canonicalIds.add("tail:"+id); found++;
				}
				rank++;
			}
		}finally{if(input.close()){throw new IllegalStateException("Fixed models read failed");}}
		if(!storage.isEmpty() || found!=models.length){
			throw new IllegalArgumentException("Fixed models missing profile families: "+storage.keySet());
		}
		return new Models(models,canonicalIds.toArray(new String[canonicalIds.size()]));
	}

	private static Models loadModels(Path file,Path consensus,DDLFamilySearch.Index index,
			FamilyCensus census,int maxReference) throws Exception{
		final Model[] models=new Model[index.families()];
		final ArrayList<String> canonicalIds=new ArrayList<String>();
		final HashMap<String,Integer> storage=new HashMap<String,Integer>(index.families()*2);
		for(int i=0; i<index.names.length; i++){
			final String name=index.names[i];
			if(!name.startsWith("tail:") || storage.put(name.substring(5),i)!=null){
				throw new IllegalArgumentException("Duplicate or non-tail DDL family: "+index.names[i]);
			}
			if(census.members(name.substring(5))<1){
				throw new IllegalArgumentException("DDL profile does not identify a live census family: "+name);
			}
		}
		final HashMap<String,ProteinSequence> sequences=loadCombinedConsensus(consensus,maxReference);
		final HashMap<String,Boolean> seen=new HashMap<String,Boolean>(census.size()*2);
		final ByteFile input=ByteFile.makeByteFile1(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int rank=0,found=0;
		try{
			header(input,HbmTailLibrary.MODELS_HEADER);
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=9 || lp.parseInt(0)!=rank){
					throw new IllegalArgumentException("Fixed model roster is not canonical");
				}
				final String id=lp.parseString(1);
				if(rank>=census.size() || !id.equals(census.id(rank)) || seen.put(id,Boolean.TRUE)!=null){
					throw new IllegalArgumentException("Fixed model roster does not match current census: "+id);
				}
				final ProteinSequence sequence=sequences.remove(id);
				if(sequence==null){throw new IllegalArgumentException("Missing combined consensus: "+id);}
				final Integer indexSlot=storage.remove(id);
				if(indexSlot!=null){
					models[indexSlot.intValue()]=new Model(rank,id,sequence);
					canonicalIds.add("tail:"+id); found++;
				}
				rank++;
			}
		}finally{if(input.close()){throw new IllegalStateException("Fixed models read failed");}}
		if(rank!=census.size() || !storage.isEmpty() || found!=models.length || !sequences.isEmpty()){
			throw new IllegalArgumentException("Fixed models/consensuses missing collection profile families");
		}
		return new Models(models,canonicalIds.toArray(new String[canonicalIds.size()]));
	}

	private static HashMap<String,ProteinSequence> loadCombinedConsensus(Path path,int cap){
		//TODO: Possible bug - large early-rejected FASTA inputs can strand FastaStreamerST's producer.
		//FastaStreamerST.close() does not cancel/join; its terminal outputQueue.put at FastaStreamerST.java:232
		//can block after validation exits this loop early; this was not identified as the leaked object.
		final HashMap<String,ProteinSequence> map=new HashMap<String,ProteinSequence>();
		final FileFormat format=FileFormat.testInput(path.toString(),FileFormat.FASTA,null,false,true);
		final Streamer input=StreamerFactory.makeStreamer(format,null,true,-1,false,true,1);
		input.start();
		try{
			for(ListNum<Read> batch=input.nextList(); batch!=null; batch=input.nextList()){
				for(Read read : batch.list){
					if(read==null || read.bases==null || read.mate!=null || read.bases.length<1 || read.bases.length>cap){
						throw new IllegalArgumentException("Invalid combined consensus record");
					}
					final String id=firstToken(read.id);
					if(map.put(id,new ProteinSequence(id,read.bases))!=null){
						throw new IllegalArgumentException("Duplicate combined consensus: "+id);
					}
				}
			}
		}finally{if(ReadWrite.closeStream(input)){throw new IllegalStateException("Combined consensus read failed");}}
		return map;
	}

	private static ProteinSequence consensus(Path path,int cap,String family){
		//TODO: Possible bug - large early-rejected FASTA inputs can strand FastaStreamerST's producer.
		//FastaStreamerST.close() does not cancel/join; its terminal outputQueue.put at FastaStreamerST.java:232
		//can block after validation exits this loop early; this was not identified as the leaked object.
		final FileFormat format=FileFormat.testInput(path.toString(),FileFormat.FASTA,null,false,true);
		final Streamer input=StreamerFactory.makeStreamer(format,null,true,-1,false,true,1);
		input.start();
		ProteinSequence found=null;
		try{
			for(ListNum<Read> batch=input.nextList(); batch!=null; batch=input.nextList()){
				for(Read read : batch.list){
					if(read==null || read.bases==null || read.mate!=null || read.bases.length<1 ||
							read.bases.length>cap || found!=null){
						throw new IllegalArgumentException("Fixed consensus must contain exactly one bounded protein");
					}
					final String id=firstToken(read.id);
					if(!id.equals(family)){
						throw new IllegalArgumentException("Fixed consensus ID "+id+" differs from models family "+family);
					}
					found=new ProteinSequence(id,read.bases);
				}
			}
		}finally{if(ReadWrite.closeStream(input)){throw new IllegalStateException("Fixed consensus read failed");}}
		if(found==null){throw new IllegalArgumentException("Missing fixed consensus: "+path);}
		return found;
	}

	private static ReferenceFiles loadReferenceManifest(Path manifest) throws Exception{
		final Path dir=manifest.getParent();
		final java.util.List<String> lines=Files.readAllLines(manifest,StandardCharsets.US_ASCII);
		if(lines.size()!=8 || !lines.get(0).equals("file\tsha80")){
			throw new IllegalArgumentException("Require exact full-reference result manifest");
		}
		final HashMap<String,Path> files=new HashMap<String,Path>();
		final HashMap<String,String> hashes=new HashMap<String,String>();
		for(int i=1;i<lines.size();i++){
			final String[] fields=lines.get(i).split("\t",-1);
			if(fields.length!=2){throw new IllegalArgumentException("Malformed reference manifest row");}
			final String logical=logicalReferenceName(fields[0]);
			if(files.put(logical,dir.resolve(fields[0]))!=null || hashes.put(logical,fields[1])!=null){
				throw new IllegalArgumentException("Duplicate reference manifest logical file: "+logical);
			}
			pin(dir.resolve(fields[0]),fields[1]);
		}
		for(String name : REFERENCE_FILES){
			if(!files.containsKey(name)){throw new IllegalArgumentException("Missing reference file: "+name);}
		}
		if(!new String(Files.readAllBytes(files.get("PASS")),StandardCharsets.US_ASCII)
				.equals("FAMILY_FULL_REFERENCES_PASS\n")){
			throw new IllegalArgumentException("Full-member references have not passed");
		}
		return new ReferenceFiles(files.get("profiles.tsv"),hashes.get("profiles.tsv"),
			files.get("spectra.tsv"),hashes.get("summary.tsv"),files.get("members.tsv"));
	}

	private static LowerFiles loadLowerManifest(Path manifest) throws Exception{
		final Path dir=manifest.getParent();
		final java.util.List<String> lines=Files.readAllLines(manifest,StandardCharsets.US_ASCII);
		if(lines.size()!=7 || !lines.get(0).equals("file\tsha80")){
			throw new IllegalArgumentException("Require exact lower result manifest");
		}
		final HashMap<String,Path> files=new HashMap<String,Path>();
		for(int i=1;i<lines.size();i++){
			final String[] fields=lines.get(i).split("\t",-1);
			if(fields.length!=2){throw new IllegalArgumentException("Malformed lower manifest row");}
			final String logical=logicalLowerName(fields[0]);
			if(files.put(logical,dir.resolve(fields[0]))!=null){
				throw new IllegalArgumentException("Duplicate lower manifest logical file: "+logical);
			}
			pin(dir.resolve(fields[0]),fields[1]);
		}
		for(String name : LOWER_FILES){
			if(!files.containsKey(name)){throw new IllegalArgumentException("Missing lower file: "+name);}
		}
		if(!new String(Files.readAllBytes(files.get("PASS")),StandardCharsets.US_ASCII)
				.equals("FAMILY_ALL_MEMBER_CALIBRATION_PASS\n")){
			throw new IllegalArgumentException("Full lower calibration has not passed");
		}
		return new LowerFiles(files.get("cutoffs.tsv"));
	}

	private static UpperFiles loadUpperManifest(Path manifest) throws Exception{
		final Path dir=manifest.getParent();
		final java.util.List<String> lines=Files.readAllLines(manifest,StandardCharsets.US_ASCII);
		if(lines.size()!=6 || !lines.get(0).equals("file\tsha80")){
			throw new IllegalArgumentException("Require exact upper result manifest");
		}
		final HashMap<String,Path> files=new HashMap<String,Path>();
		for(int i=1;i<lines.size();i++){
			final String[] fields=lines.get(i).split("\t",-1);
			if(fields.length!=2){throw new IllegalArgumentException("Malformed upper manifest row");}
			if(!contains(UPPER_FILES,fields[0]) || fields[0].endsWith(".gz") ||
					files.put(fields[0],dir.resolve(fields[0]))!=null){
				throw new IllegalArgumentException("Unexpected upper manifest file: "+fields[0]);
			}
			pin(dir.resolve(fields[0]),fields[1]);
		}
		for(String name : UPPER_FILES){
			if(!files.containsKey(name)){throw new IllegalArgumentException("Missing upper file: "+name);}
		}
		if(!new String(Files.readAllBytes(files.get("PASS")),StandardCharsets.US_ASCII)
				.equals("FAMILY_NEGATIVE_UPPER_CALIBRATION_PASS\n")){
			throw new IllegalArgumentException("Upper calibration has not passed");
		}
		return new UpperFiles(files.get("uppers.tsv"));
	}

	private static GateFiles loadGateManifest(Path manifest) throws Exception{
		final Path dir=manifest.getParent();
		final java.util.List<String> lines=Files.readAllLines(manifest,StandardCharsets.US_ASCII);
		final HashMap<String,String> values=new HashMap<String,String>();
		if(lines.size()!=GATE_KEYS.length+1 || !lines.get(0).equals("key\tvalue")){
			throw new IllegalArgumentException("Require exact A48 gate result manifest");
		}
		for(int i=1; i<lines.size(); i++){
			final String[] fields=lines.get(i).split("\t",-1);
			if(fields.length!=2 || !contains(GATE_KEYS,fields[0]) || values.put(fields[0],fields[1])!=null){
				throw new IllegalArgumentException("Malformed A48 gate manifest row");
			}
		}
		if(!FamilyGateCodec.SCHEMA.equals(values.get("schema"))){
			throw new IllegalArgumentException("A48 gate schema mismatch: "+values.get("schema"));
		}
		DigestSuffix.requireSuffix(values.get("raw_lower_sha80"),"raw lower calibration");
		DigestSuffix.requireSuffix(values.get("raw_upper_sha80"),"raw upper calibration");
		final Path cutoffs=dir.resolve("cutoffs.tsv"), uppers=dir.resolve("uppers.tsv");
		final Path recipe=dir.resolve("recipe.txt"), summary=dir.resolve("summary.tsv"), pass=dir.resolve("PASS");
		pin(cutoffs,values.get("cutoffs.tsv")); pin(uppers,values.get("uppers.tsv"));
		pin(recipe,values.get("recipe.txt")); pin(summary,values.get("summary.tsv"));
		pin(pass,values.get("PASS"));
		if(!new String(Files.readAllBytes(pass),StandardCharsets.US_ASCII).equals(FamilyGateExport.PASS+"\n")){
			throw new IllegalArgumentException("A48 gate export has not passed");
		}
		return new GateFiles(cutoffs,uppers);
	}

	private static CollectionFiles loadCollection(HashMap<String,String> options) throws Exception{
		for(String key : SINGLE_SHARD_OPTIONS){
			if(options.containsKey(key)){
				throw new IllegalArgumentException("Single-shard and collection flags are mutually exclusive: "+key);
			}
		}
		final Path referenceIndex=input(options,"referenceindex"), upperIndex=optionalInput(options,"upperindex");
		final Path gateIndex=optionalInput(options,"gateindex");
		if((upperIndex==null)==(gateIndex==null)){
			throw new IllegalArgumentException("Require exactly one of upperindex or gateindex");
		}
		final HashMap<Integer,IndexRow> references=loadReferenceIndex(referenceIndex,gateIndex==null);
		final HashMap<Integer,IndexRow> gates=gateIndex==null ? loadUpperIndex(upperIndex) : loadGateIndex(gateIndex);
		if(references.size()!=gates.size()){
			throw new IllegalArgumentException("Reference and gate indices cover different bucket counts");
		}
		final ArrayList<ReferenceFiles> refList=new ArrayList<ReferenceFiles>(references.size());
		final ArrayList<Path> lowerList=new ArrayList<Path>(references.size());
		final ArrayList<Path> upperList=new ArrayList<Path>(gates.size());
		final FamilyCensus census=new FamilyCensus();
		for(Integer bucket : references.keySet()){
			final IndexRow refRow=references.get(bucket), gateRow=gates.remove(bucket);
			if(gateRow==null || !refRow.sameCensus(gateRow)){
				throw new IllegalArgumentException("Reference/gate index mismatch for bucket: "+bucket);
			}
			final ReferenceFiles refs=loadReferenceManifest(refRow.referenceManifest);
			final LowerFiles lower;
			final UpperFiles upper;
			if(gateIndex==null){
				lower=loadLowerManifest(refRow.lowerManifest);
				upper=loadUpperManifest(gateRow.upperManifest);
			}else{
				final GateFiles gate=loadGateManifest(gateRow.gateManifest);
				lower=new LowerFiles(gate.cutoffs); upper=new UpperFiles(gate.uppers);
			}
			addCensus(refs.members,census,refRow);
			refList.add(refs); lowerList.add(lower.cutoffs); upperList.add(upper.uppers);
		}
		if(!gates.isEmpty()){
			throw new IllegalArgumentException("Gate index has buckets missing from reference index: "+gates.keySet());
		}
		census.finish();
		return new CollectionFiles(refList.toArray(new ReferenceFiles[refList.size()]),
			lowerList.toArray(new Path[lowerList.size()]),upperList.toArray(new Path[upperList.size()]),census,gateIndex!=null);
	}

	private static void addCensus(Path file,FamilyCensus census,IndexRow expected){
		final ByteFile input=ByteFile.makeByteFile(file.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		int families=0, nonempty=0, zeros=0, members=0;
		long residues=0;
		try{
			header(input,"roster_rank\tfamily_id\tmembers\tresidues\tvalid_words");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=5){throw new IllegalArgumentException("Wrong census field count");}
				final int rank=lp.parseInt(0), count=lp.parseInt(2);
				final long aa=Long.parseLong(lp.parseString(3));
				final long valid=Long.parseLong(lp.parseString(4));
				final String id=lp.parseString(1);
				if(count<0 || aa<0 || valid<0 || (count==0)!=(aa==0 && valid==0)){
					throw new IllegalArgumentException("Malformed census row: "+id);
				}
				census.add(rank,id,count,aa,valid);
				families++; members+=count; residues+=aa;
				if(count==0){zeros++;}else{nonempty++;}
			}
		}finally{if(input.close()){throw new IllegalStateException("Census read failed");}}
		if(families!=expected.families || nonempty!=expected.nonempty || zeros!=expected.zeros ||
				members!=expected.members || residues!=expected.residues){
			throw new IllegalArgumentException("Census totals do not match index");
		}
	}

	private static HashMap<Integer,IndexRow> loadReferenceIndex(Path index, boolean loadLower) throws Exception{
		final HashMap<Integer,IndexRow> map=new HashMap<Integer,IndexRow>();
		final ByteFile input=ByteFile.makeByteFile(index.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(input,"bucket\tfamilies\tnonempty\tzeros\tmembers\tresidues\treferences_manifest"+
				"\treferences_sha80\tlower_manifest\tlower_sha80\tlineage");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=11){throw new IllegalArgumentException("Wrong reference index field count");}
				final IndexRow row=new IndexRow(lp,10);
				row.referenceManifest=path(lp.parseString(6)); pin(row.referenceManifest,lp.parseString(7));
				if(loadLower){
					row.lowerManifest=path(lp.parseString(8)); pin(row.lowerManifest,lp.parseString(9));
				}
				if(map.put(Integer.valueOf(row.bucket),row)!=null){
					throw new IllegalArgumentException("Duplicate reference bucket: "+row.bucket);
				}
			}
		}finally{if(input.close()){throw new IllegalStateException("Reference index read failed");}}
		return map;
	}

	private static HashMap<Integer,IndexRow> loadUpperIndex(Path index) throws Exception{
		final HashMap<Integer,IndexRow> map=new HashMap<Integer,IndexRow>();
		final ByteFile input=ByteFile.makeByteFile(index.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(input,"bucket\tfamilies\tnonempty\tzeros\tmembers\tresidues\tupper_rows"+
				"\tupper_manifest\tupper_sha80\tlineage");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=10){throw new IllegalArgumentException("Wrong upper index field count");}
				final IndexRow row=new IndexRow(lp,9);
				if(lp.parseInt(6)!=row.nonempty){
					throw new IllegalArgumentException("Upper row count does not match nonempty count");
				}
				row.upperManifest=path(lp.parseString(7)); pin(row.upperManifest,lp.parseString(8));
				if(map.put(Integer.valueOf(row.bucket),row)!=null){
					throw new IllegalArgumentException("Duplicate upper bucket: "+row.bucket);
				}
			}
		}finally{if(input.close()){throw new IllegalStateException("Upper index read failed");}}
		return map;
	}

	private static HashMap<Integer,IndexRow> loadGateIndex(Path index) throws Exception{
		final HashMap<Integer,IndexRow> map=new HashMap<Integer,IndexRow>();
		final ByteFile input=ByteFile.makeByteFile(index.toString(),false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			header(input,"bucket\tfamilies\tnonempty\tzeros\tmembers\tresidues\tgate_manifest\tgate_sha80\tlineage");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				lp.set(line);
				if(lp.terms()!=9){throw new IllegalArgumentException("Wrong A48 gate index field count");}
				final IndexRow row=new IndexRow(lp,8,true);
				row.gateManifest=path(lp.parseString(6)); pin(row.gateManifest,lp.parseString(7));
				if(map.put(Integer.valueOf(row.bucket),row)!=null){
					throw new IllegalArgumentException("Duplicate A48 gate bucket: "+row.bucket);
				}
			}
		}finally{if(input.close()){throw new IllegalStateException("A48 gate index read failed");}}
		return map;
	}

	private static Path path(String value){return Paths.get(value).toAbsolutePath().normalize();}

	private static String logicalReferenceName(String name){
		if(name.equals("profiles.tsv.gz")){return "profiles.tsv";}
		if(name.equals("spectra.tsv.gz")){return "spectra.tsv";}
		for(String allowed : REFERENCE_FILES){if(name.equals(allowed)){return name;}}
		throw new IllegalArgumentException("Unexpected reference manifest file: "+name);
	}

	private static String logicalLowerName(String name){
		if(name.equals("cutoffs.tsv.gz")){return "cutoffs.tsv";}
		if(name.equals("spectra.tsv.gz")){return "spectra.tsv";}
		for(String allowed : LOWER_FILES){if(name.equals(allowed)){return name;}}
		throw new IllegalArgumentException("Unexpected lower manifest file: "+name);
	}

	private static boolean contains(String[] array,String value){
		for(String s : array){if(s.equals(value)){return true;}}
		return false;
	}

	private static void header(ByteFile input,String value){
		if(!Arrays.equals(input.nextLine(),value.getBytes(StandardCharsets.US_ASCII))){
			throw new IllegalArgumentException("Unexpected input header: "+value);
		}
	}

	private static Path input(HashMap<String,String> options,String key) throws Exception{
		final Path p=Paths.get(required(options,key)).toAbsolutePath().normalize();
		pin(p,required(options,key+"sha80"));
		return p;
	}

	/** Structural identities may be inherited pins or explicit unmeasured markers; neither is recomputed. */
	private static Path input(HashMap<String,String> options,String key,
			DDLFamilySearch.StructuralInputs structuralInputs)throws Exception{
		if(structuralInputs==null){return input(options,key);}
		final String identity=required(options,key+"sha80");
		if(!"unmeasured".equals(identity)){DigestSuffix.requireSuffix(identity,"Inherited input "+key);}
		final Path p=Paths.get(required(options,key)).toAbsolutePath().normalize();
		structuralInputs.track(p);return p;
	}

	private static Path optionalInput(HashMap<String,String> options,String key) throws Exception{
		final String value=options.get(key);
		if(value==null){return null;}
		final String hash=required(options,key+"sha80");
		final Path p=Paths.get(value).toAbsolutePath().normalize();
		pin(p,hash);
		return p;
	}

	private static void pin(Path path,String hash) throws Exception{
		if(!Files.isRegularFile(path) || Files.isSymbolicLink(path)){
			throw new IllegalArgumentException("Require a regular input: "+path);
		}
		if(!DigestSuffix.file(path.toString()).equals(DigestSuffix.requireSuffix(hash,"input sha80"))){
			throw new IllegalArgumentException("Input pin mismatch: "+path);
		}
	}

	private static void pinConfiguredInputs(HashMap<String,String> options,boolean collection,
			boolean familyReferences,Path models,Path in) throws Exception{
		pin(in,required(options,"insha80"));
		if(familyReferences){
			pin(Paths.get(required(options,"familyreferences")).toAbsolutePath().normalize(),
				required(options,"familyreferencessha80"));
		}else if(collection){
			pin(models,required(options,"modelssha80"));
			pin(Paths.get(required(options,"referenceindex")).toAbsolutePath().normalize(),
				required(options,"referenceindexsha80"));
			if(options.containsKey("gateindex")){
				pin(Paths.get(required(options,"gateindex")).toAbsolutePath().normalize(),required(options,"gateindexsha80"));
			}else{
				pin(Paths.get(required(options,"upperindex")).toAbsolutePath().normalize(),required(options,"upperindexsha80"));
			}
			pin(Paths.get(required(options,"consensus")).toAbsolutePath().normalize(),required(options,"consensussha80"));
		}else{
			pin(models,required(options,"modelssha80"));
			pin(Paths.get(required(options,"references")).toAbsolutePath().normalize(),required(options,"referencessha80"));
			pin(Paths.get(required(options,"lower")).toAbsolutePath().normalize(),required(options,"lowersha80"));
			pin(Paths.get(required(options,"upper")).toAbsolutePath().normalize(),required(options,"uppersha80"));
		}
	}

	private static long number(HashMap<String,String> o,String key){return Long.parseLong(required(o,key));}

	private static int integer(HashMap<String,String> o,String key){return Math.toIntExact(number(o,key));}

	private static double nonnegativeDouble(HashMap<String,String> o,String key,double defaultValue){
		final String value=o.get(key);
		final double parsed=value==null ? defaultValue : Double.parseDouble(value);
		if(!Double.isFinite(parsed) || parsed<0){
			throw new IllegalArgumentException(key+" must be finite and nonnegative");
		}
		return parsed;
	}

	private static double coverageFraction(HashMap<String,String> o,String key,double defaultValue){
		final double parsed=nonnegativeDouble(o,key,defaultValue);
		if(parsed>1){throw new IllegalArgumentException(key+" must be in [0,1]");}
		return parsed;
	}

	private static int nonnegativeInt(LineParser1 lp,int term){
		final int length=lp.setBounds(term);
		if(length<1 || length>10){throw new IllegalArgumentException("A48 count/rank must fit a nonnegative int");}
		for(int i=lp.a(); i<lp.b(); i++){
			if(lp.line()[i]<'0' || lp.line()[i]>'9'){
				throw new IllegalArgumentException("A48 count/rank must be decimal");
			}
		}
		final long value=lp.parseLong(term);
		if(value>Integer.MAX_VALUE){throw new IllegalArgumentException("A48 count/rank exceeds signed32 range");}
		return (int)value;
	}

	private static boolean startInputAndWait(final Streamer input,final ArrayList<ProcessThread> workers,
			final CascadeAccumulator accumulator){
		try{
			input.start();
			final ArrayList<ProcessThread> started=new ArrayList<ProcessThread>(workers.size());
			if(SIMULATE_FIRST_START_FAILURE){throw new IllegalStateException("Synthetic FamilyTailCascade first-start failure");}
			for(ProcessThread pt : workers){
				pt.start();
				started.add(pt);
			}
			return ThreadWaiter.waitForThreadsToFinish(started,accumulator);
		}catch(Throwable t){
			t.printStackTrace();
			accumulator.failure.compareAndSet(null,t);
			KillSwitch.kill("FamilyTailCascade failed during worker startup");
		}
		return false;
	}

	private static int threads(HashMap<String,String> o){
		final Integer t=optionalInteger(o,"t"), threads=optionalInteger(o,"threads");
		if(t!=null && threads!=null && t.intValue()!=threads.intValue()){
			throw new IllegalArgumentException("Conflicting t and threads values");
		}
		final int value=(t!=null ? t.intValue() : threads!=null ? threads.intValue() : 1);
		if(value<1){throw new IllegalArgumentException("Threads must be positive: "+value);}
		return value;
	}

	private static Integer optionalInteger(HashMap<String,String> o,String key){
		final String value=o.get(key);
		return value==null ? null : Integer.valueOf(Math.toIntExact(Long.parseLong(value)));
	}

	private static boolean optionalBoolean(HashMap<String,String> o,String key,boolean defaultValue){
		final String value=o.get(key);
		return value==null ? defaultValue : Parse.parseBoolean(value);
	}

	private static void validateCompactReferenceUse(CosineMode cosineMode,RankingFeatures features,Path rankOut){
		if(cosineMode!=CosineMode.RANKING || features!=RankingFeatures.COMBINED25 || rankOut!=null){
			throw new IllegalArgumentException(
				"Compact 20-coordinate familyreferences support only combined25 ranking without rankout/truth diagnostics");
		}
	}

	private static void validateCosineAvailability(FamilyReference[] families,CosineMode cosineMode){
		if(cosineMode==CosineMode.RANKING){return;}
		for(FamilyReference family:families){
			if(family.cosineCalibration==FamilyReference.CosineCalibration.UNAVAILABLE){
				throw new IllegalArgumentException("References with omitted raw cosine support only cosine=ranking: "+family.id);
			}
		}
	}

	private static boolean hasUnavailableCosine(FamilyReference[] families){
		for(FamilyReference family:families){
			if(family.explicitCosineCalibration){return true;}
		}
		return false;
	}

	/** Omitted cosine uses ranking only; explicit boolean aliases retain their historical gates. */
	private static CosineMode cosineMode(HashMap<String,String> options){
		final String value=options.get("cosine");
		if(value==null || value.equalsIgnoreCase("ranking")){return CosineMode.RANKING;}
		if(value.equalsIgnoreCase("full")){return CosineMode.FULL;}
		if(value.equalsIgnoreCase("off")){return CosineMode.OFF;}
		return Parse.parseBoolean(value) ? CosineMode.FULL : CosineMode.OFF;
	}

	enum CosineMode{FULL,RANKING,OFF}
	enum RankingFeatures{DIMER,MONOMER,CENTERED_MONOMER,COMBINED25}

	private static RankingFeatures rankingFeatures(HashMap<String,String> options,CosineMode mode){
		final String value=options.get("rankingfeatures");
		if(value==null || value.equalsIgnoreCase("dimer")){return RankingFeatures.DIMER;}
		final boolean centered=value.equalsIgnoreCase("centered_monomer");
		final boolean combined=value.equalsIgnoreCase("combined25");
		if(!centered && !combined && !value.equalsIgnoreCase("monomer")){
			throw new IllegalArgumentException("rankingfeatures requires dimer, monomer, centered_monomer or combined25");
		}
		if(mode!=CosineMode.RANKING){
			throw new IllegalArgumentException("rankingfeatures="+
				(combined ? "combined25" : centered ? "centered_monomer" : "monomer")+
				" requires cosine=ranking");
		}
		return combined ? RankingFeatures.COMBINED25 : centered ? RankingFeatures.CENTERED_MONOMER : RankingFeatures.MONOMER;
	}

	private static boolean containsAny(HashMap<String,String> options,String[] keys){
		for(String key : keys){if(options.containsKey(key)){return true;}}
		return false;
	}

	private static void require(boolean condition,String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static void requireOnly(HashMap<String,String> options,String[] keys){
		if(options==null){throw new IllegalArgumentException("Missing options");}
		for(String key : options.keySet()){
			boolean found=false;
			for(String allowed : keys){if(allowed.equals(key)){found=true; break;}}
			if(!found){throw new IllegalArgumentException("Unknown callable option: "+key);}
		}
	}

	private static String required(HashMap<String,String> o,String key){
		final String value=o.get(key);
		if(value==null || value.isEmpty()){throw new IllegalArgumentException("Missing option: "+key);}
		return value;
	}

	static ByteStreamWriter writer(Path path){
		final FileFormat format=FileFormat.testOutput(path.toString(),FileFormat.TEXT,null,false,false,false,true);
		return new ByteStreamWriter(format);
	}

	private static void write(Path path,String value) throws Exception{
		Files.write(path,value.getBytes(StandardCharsets.US_ASCII));
	}

	private static String seconds(long nanos){return String.format(Locale.ROOT,"%.6f",nanos*1e-9);}

	static String firstToken(String id){
		if(id==null || id.isEmpty()){throw new IllegalArgumentException("Missing FASTA ID");}
		int end=0; while(end<id.length() && !Character.isWhitespace(id.charAt(end))){end++;}
		if(end==0){throw new IllegalArgumentException("Missing FASTA ID");}
		return id.substring(0,end);
	}

	private static final class ReferenceFiles{
		ReferenceFiles(Path profiles_,String profilesHash_,Path spectra_,String summaryHash_,Path members_){
			profiles=profiles_; profilesHash=profilesHash_; spectra=spectra_; summaryHash=summaryHash_; members=members_;
		}
		final Path profiles,spectra,members;
		final String profilesHash,summaryHash;
	}

	private static final class LowerFiles{
		LowerFiles(Path cutoffs_){cutoffs=cutoffs_;}
		final Path cutoffs;
	}

	private static final class UpperFiles{
		UpperFiles(Path uppers_){uppers=uppers_;}
		final Path uppers;
	}

	private static final class GateFiles{
		GateFiles(Path cutoffs_,Path uppers_){cutoffs=cutoffs_; uppers=uppers_;}
		final Path cutoffs,uppers;
	}

	private static final class CollectionFiles{
		CollectionFiles(ReferenceFiles[] references_,Path[] lowers_,Path[] uppers_,FamilyCensus census_,boolean a48_){
			references=references_; lowers=lowers_; uppers=uppers_; census=census_; a48=a48_;
		}
		final ReferenceFiles[] references;
		final Path[] lowers,uppers;
		final FamilyCensus census;
		final boolean a48;
	}

	private static final class LinkedSpectra{
		LinkedSpectra(ProteinSpectrum.Spectrum[] values_){values=values_;}
		final ProteinSpectrum.Spectrum[] values;
	}

	private static final class Models{
		Models(Model[] values_,String[] canonicalIds_){values=values_; canonicalIds=canonicalIds_;}
		final Model[] values;
		final String[] canonicalIds;
	}

	private static final class Model{
		Model(int rank_,String id_,ProteinSequence sequence_){rank=rank_; id=id_; sequence=sequence_;}
		final int rank;
		final String id;
		final ProteinSequence sequence;
	}

	private static final class FamilyCensus{
		void add(int rank,String id,int members,long residues,long validWords){
			if(rank<0 || id==null || id.isEmpty() || members<0 || residues<0 || validWords<0){
				throw new IllegalArgumentException("Bad census row: "+id);
			}
			while(ids.size()<=rank){ids.add(null); counts.add(null);}
			if(ids.set(rank,id)!=null || byId.put(id,Integer.valueOf(rank))!=null){
				throw new IllegalArgumentException("Duplicate census family: "+id);
			}
			counts.set(rank,new Entry(id,members,residues,validWords));
			if(members==0){zeros++;}else{nonempty++;}
		}
		void finish(){
			for(int i=0; i<ids.size(); i++){
				if(ids.get(i)==null){throw new IllegalArgumentException("Missing census rank: "+i);}
			}
		}
		Entry get(int rank,String id){
			if(rank<0 || rank>=ids.size() || !ids.get(rank).equals(id)){
				throw new IllegalArgumentException("Family/rank not in current census: "+rank+"/"+id);
			}
			return counts.get(rank);
		}
		Entry get(String id){
			final Integer rank=byId.get(id);
			if(rank==null){throw new IllegalArgumentException("Family not in current census: "+id);}
			return counts.get(rank.intValue());
		}
		int members(String id){
			return get(id).members;
		}
		String id(int rank){return ids.get(rank);}
		int size(){return ids.size();}
		final ArrayList<String> ids=new ArrayList<String>();
		final ArrayList<Entry> counts=new ArrayList<Entry>();
		final HashMap<String,Integer> byId=new HashMap<String,Integer>();
		int nonempty,zeros;
		private static final class Entry{
			Entry(String id_,int members_,long residues_,long validWords_){
				id=id_; members=members_; residues=residues_; validWords=validWords_;
			}
			final String id;
			final int members;
			final long residues,validWords;
		}
	}

	private static final class IndexRow{
		IndexRow(LineParser1 lp,int lineageColumn){
			this(lp,lineageColumn,false);
		}
		IndexRow(LineParser1 lp,int lineageColumn,boolean checked){
			bucket=checked ? nonnegativeInt(lp,0) : lp.parseInt(0);
			families=checked ? nonnegativeInt(lp,1) : lp.parseInt(1);
			nonempty=checked ? nonnegativeInt(lp,2) : lp.parseInt(2);
			zeros=checked ? nonnegativeInt(lp,3) : lp.parseInt(3);
			members=checked ? nonnegativeInt(lp,4) : lp.parseInt(4);
			residues=Long.parseLong(lp.parseString(5));
			if(bucket<0 || families<0 || nonempty<0 || zeros<0 || members<0 || residues<0 ||
					families!=nonempty+zeros || (!lp.parseString(lineageColumn).equals("NEW") &&
					!lp.parseString(lineageColumn).equals("REUSED_ACCEPTED"))){
				throw new IllegalArgumentException("Malformed collection index row");
			}
		}
		boolean sameCensus(IndexRow b){
			return bucket==b.bucket && families==b.families && nonempty==b.nonempty &&
				zeros==b.zeros && members==b.members && residues==b.residues;
		}
		final int bucket,families,nonempty,zeros,members;
		final long residues;
		Path referenceManifest,lowerManifest,upperManifest,gateManifest;
	}

	private static final class Gates{
		Gates(Gate[] values_){values=values_;}
		final Gate[] values;
	}

	private static final class Gate{
		Gate(double cosineLower_,double identityLower_,double blosumLower_){
			if(!fraction(cosineLower_) || !percent(identityLower_) || !finite(blosumLower_)){
				throw new IllegalArgumentException("Lower gates must be finite and within their metric domains");
			}
			cosineLower=cosineLower_; identityLower=identityLower_; blosumLower=blosumLower_;
		}
		void setRawUpper(double cosineUpper_,double identityUpper_,double blosumUpper_){
			cosineUpperRaw=cosineUpper_; identityUpperRaw=identityUpper_;
			cosineUpper=FamilyGateCodec.cosineAccept(cosineLower,cosineUpper_);
			identityUpper=FamilyGateCodec.upper(identityLower,identityUpper_);
			blosumFinal=FamilyGateCodec.finalBlosum(blosumLower,blosumUpper_);
			upperSet=true;
		}
		void setFinalUpper(double cosineUpper_,double identityUpper_,double blosumFinal_){
			cosineUpperRaw=cosineUpper_; identityUpperRaw=identityUpper_;
			if(!finite(cosineUpper_) || cosineUpper_<0.72 || cosineUpper_<cosineLower){
				throw new IllegalArgumentException("Invalid final cosine gate");
			}
			cosineUpper=cosineUpper_;
			if(!finite(identityUpper_) || identityUpper_<Math.max(identityLower,30)){
				throw new IllegalArgumentException("Final identity gate must preserve30percent floor and member lower");
			}
			identityUpper=identityUpper_;
			if(!finite(blosumFinal_) || blosumFinal_<blosumLower){
				throw new IllegalArgumentException("Invalid final BLOSUM gate");
			}
			blosumFinal=blosumFinal_;
			upperSet=true;
		}
		boolean complete(){return upperSet;}
		final double cosineLower, identityLower, blosumLower;
		double cosineUpperRaw,identityUpperRaw;
		double cosineUpper,identityUpper,blosumFinal;
		boolean upperSet;
	}

	private static final String[] REFERENCE_FILES={
		"profiles.tsv","spectra.tsv","members.tsv","summary.tsv","recipe.txt","timing.tsv","PASS"
	};
	private static final String[] LOWER_FILES={"cutoffs.tsv","spectra.tsv","summary.tsv","recipe.txt","timing.tsv","PASS"};
	private static final String[] UPPER_FILES={"uppers.tsv","summary.tsv","timing.tsv","recipe.txt","PASS"};
	private static final String[] SINGLE_SHARD_OPTIONS={
		"references","referencessha80","lower","lowersha80","upper","uppersha80"
	};
	private static final String[] COLLECTION_OPTIONS={
		"referenceindex","referenceindexsha80","upperindex","upperindexsha80",
		"gateindex","gateindexsha80","consensus","consensussha80"};
	private static final String[] LEGACY_MODEL_OPTIONS={"models","modelssha80","maxreferenceaa"};
	private static final byte[] OUTPUT_HEADER=
		"query_id\tstatus\tfamily_id\troster_rank\tddl_matches\tcosine\tidentity_pct\tblosum_a_sq\n"
		.getBytes(StandardCharsets.US_ASCII);
	private static final byte[] UNION_PAIR_HEADER=("query_id\troster_rank\tfamily_id"+
		"\tddl_matches\tddl_position\twindow_position\twindow_size\t"+
		"in_deployed_top\tcombined_cosine\tidentity_pct\tblosum_a_sq\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] CANDIDATE_HEADER=("query_id\troster_rank\tfamily_id"+
		"\tddl_matches\tddl_position\twindow_position\twindow_size\t"+
		"in_deployed_top\tcombined_cosine\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] AUDIT_HEADER=("query_id\tterminal_stage\tddl_active_count"+
		"\tcosine_window_size\tdp_shortlist_size\tdp_attempts\t"+
		"identity_reject_count\tblosum_reject_count\tcosine_ranked_to_aligned\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] FLOOR_AUDIT_HEADER=(new String(AUDIT_HEADER,StandardCharsets.US_ASCII).trim()+
		"\tdeferred_identity_family\tdeferred_identity_pct\tdeferred_blosum_a_sq"+
		"\tdeferred_blosum_pass\n").getBytes(StandardCharsets.US_ASCII);
	private static final String[] TRUTH_STATUS={
		"absent_mapping","absent_family","ddl_rejected","outside_window","in_window","in_top"
	};
	private static final String[] RANK_MODES={"ddl","dimer","monomer","centered_monomer","combined25"};
	private static final byte[] RANK_HEADER=("query_id\texpected_family_id\ttruth_boundary"+
		"\twindow_size\ttop\tddl_rank\tdimer_rank\tmonomer_rank\t"+
		"ddl_status\tdimer_status\tmonomer_status\tassigned_family_id\twinner_ddl_position\twinner_dp_attempt\tdp_attempts\t"+
		"centered_monomer_rank\tcentered_monomer_status\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] COMBINED_RANK_HEADER=(new String(RANK_HEADER,StandardCharsets.US_ASCII).trim()+
		"\tcombined25_rank\tcombined25_status\n").getBytes(StandardCharsets.US_ASCII);
	private static final java.util.List<String> OPTIONS=Arrays.asList("references","referencessha80","lower","lowersha80",
		"upper","uppersha80","models","modelssha80","in","insha80","out","top","k","seed","width","maxreads",
		"maxreferenceaa","ddlreject","ddlaccept","referenceindex","referenceindexsha80","upperindex","upperindexsha80",
		"gateindex","gateindexsha80","consensus","consensussha80","familyreferences","familyreferencessha80",
		"maxfamilies","cosine","rankingfeatures","rankout","auditout","truth","truthsha80","t","threads",
		"aabits","aapartition","keybits","scalarbounds","scalarboundssha80","scalarscale",
		"scalargates","scalarz","mode","supplementalout","stagecpu","identityacceptfloor",
		"blosumacceptfloor","flooraudit","candidateonly","positional","positionmode",
		"ddlprofiles","ddlprofilessha80","partitions","overlap","blacklist","blacklistsha80",
		"alignmentmode","alignmentminspan","alignmentminpaired","blacklistk","blacklistmode",
		"blacklistwords","blacklistprovenance","gridaxes","gridcohort","gridwitnessout",
		"gridoffset","gridwitnessselected","indexearlyreject","indexdirect","indexorder",
		"minmemberaa","maxmemberaa","consensuslookup","consensusdiagtolerance",
		"memberweight","consensusweight","diagonalweight","consensusrowscan",
		"diagonalfilterhits","diagonalfilterspan","diagonalfilterbelow","diagonalrowk","diagonalstreak",
		"diagonalgraduated",
		"querycoverage","querycoverageroutes","sharedassignment","sumadmission");
	private static final String[] CALLABLE_OPTIONS={"familyreferences","familyreferencessha80","top","k","seed","width",
			"ddlreject","ddlaccept","cosine","rankingfeatures","aabits","aapartition","keybits",
		"scalarbounds","scalarboundssha80","scalarscale","scalargates","scalarz",
		"identityacceptfloor","blosumacceptfloor","positional","positionmode","ddlprofiles",
		"ddlprofilessha80","partitions","overlap","blacklist","blacklistsha80","blacklistk",
		"blacklistmode","blacklistwords","blacklistprovenance","indexearlyreject",
		"indexdirect","indexorder","alignmentmode","alignmentminspan","alignmentminpaired",
		"minmemberaa","maxmemberaa","matrix","matrixfile","matrixfilesha80","matrixbinding","scoringbinding",
		"heuristic","minqueryaa","maxqueryaa","familygclambda","familygcp","gcfilter","gc_z",
		"consensuslookup","consensusdiagtolerance",
		"memberweight","consensusweight","diagonalweight","consensusrowscan",
		"diagonalfilterhits","diagonalfilterspan","diagonalfilterbelow","diagonalrowk","diagonalstreak",
		"diagonalgraduated","pseudorank","pseudoweight",
		"querycoverage","querycoverageroutes","sharedassignment","sumadmission"};
	private static final String[] RESIDENT_FILE_OPTIONS={"familyreferences","familyreferencessha80",
		"scalarbounds","scalarboundssha80","ddlprofiles","ddlprofilessha80","blacklist",
		"matrix","matrixfile","matrixfilesha80","matrixbinding","scoringbinding",
		"heuristic","minqueryaa","maxqueryaa","familygclambda","familygcp","gcfilter","gc_z"};
	private static final String[] COMPACT_EMBEDDED_OPTIONS={
		"heuristic","minqueryaa","maxqueryaa","familygclambda","familygcp","gcfilter","gc_z"};
	private static final int DIMER_WIDTH=400,MONOMER_WIDTH=20,COMBINED_WIDTH=25;
	private static final String[] SCALAR_NAMES={"hydrophobicity","net_charge","aromaticity","fraction_small","pI_tail"};
	private static final String[] GATE_KEYS={"schema","raw_lower_sha80","raw_upper_sha80","cutoffs.tsv",
		"uppers.tsv","recipe.txt","summary.tsv","PASS"};
	private static final boolean SIMULATE_FIRST_START_FAILURE=Boolean.getBoolean("bbgap.familytailcascade.failfirststart");
}
