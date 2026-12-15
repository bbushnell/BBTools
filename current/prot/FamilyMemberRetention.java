package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;

import ddl.DDLFamilyHoldout;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import dna.Data;
import structures.ByteBuilder;

/**
 * Measures assigned members against their own frozen consensus, without negative queries.
 * Five exact lower-tail statistics share one alignment pass and one sort per metric.
 * Failed alignments count against the full assigned-population rejection quota; they
 * are never inserted into the score arrays as artificial zeros or other scores.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyMemberRetention{

	private FamilyMemberRetention(){}

	/*--------------------------------------------------------------*/
	/*----------------          Entry point         ----------------*/
	/*--------------------------------------------------------------*/

	/** Reads an original preparation recipe and its completed reference package. */
	public static void main(String[] args)throws Exception{
		final PreParser pre=new PreParser(args, FamilyMemberRetention.class, false);
		final Parser parser=new Parser();
		parser.overwrite=false;
		String preparation=null;
		try{
			for(String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg, '=');
				final String key=pair[0].toLowerCase(Locale.ROOT), value=pair.length==2 ? pair[1] : null;
				if(key.equals("preparation")){
					require(preparation==null && value!=null, "Specify preparation=original_recipe exactly once");
					preparation=value;
				}else{require(parser.parse(arg, key, value), "Unknown member-retention argument: "+arg);}
			}
			require(preparation!=null && parser.in1!=null && parser.out1!=null && !parser.overwrite && !parser.append,
				"Require preparation=original_recipe in=completed_preparation out=fresh_directory; never overwrite or append");
			produce(absolute(preparation), absolute(parser.in1), absolute(parser.out1), Shared.threads());
			pre.outstream.println("FAMILY_MEMBER_RETENTION_PASS");
		}finally{Shared.closeStream(pre.outstream);}
	}

	/**
	 * Runs only member measurement; the completed parent supplies the exact scorer and consensus roster.
	 * The preparation recipe supplies the original members and their input bindings.
	 * Output goes into a new directory outside the parent package.
	 */
	public static void produce(Path preparation, Path prepared, Path output, int threads)throws Exception{
		require(threads>0 && !Files.exists(output, LinkOption.NOFOLLOW_LINKS),
			"Member retention requires positive workers and a fresh destination");
		final Stamp recipeStamp=Stamp.read(preparation);
		final HashMap<String, String> options=FamilyNegativePercentile.readPreparationOptions(preparation);
		require("family_preparation_v1".equals(options.get("schema")), "Expected the original family preparation schema");
		final Path references=prepared.resolve("references.tsv.gz"), completion=prepared.resolve("preparation_inputs.tsv");
		require(Files.isRegularFile(prepared.resolve("classifier.config")) && Files.isRegularFile(completion),
			"Member measurement requires a completed parent package, not an unbound reference file");
		final TreeMap<String, Stamp> inputs=new TreeMap<String, Stamp>();
		inputs.put("preparation", recipeStamp);
		inputs.put("references", Stamp.read(references));
		inputs.put("completion", Stamp.read(completion));
		for(String key:MEMBER_INPUTS){
			final Path file=preparation.getParent().resolve(required(options, key)).normalize();
			inputs.put(key, Stamp.read(file));
			options.put(key, file.toString());
		}
		final Path[] chunks=chunkPaths(inputs.get("chunks").path);
		for(int i=0; i<chunks.length; i++){inputs.put("member_chunk_"+i, Stamp.read(chunks[i]));}
		FamilyNegativePercentile.requireCompleted(completion, new Path[]{preparation, references,
			prepared.resolve("classifier.config"), inputs.get("families").path, inputs.get("chunks").path, inputs.get("consensus").path});
		verify(inputs);
		for(Stamp stamp:inputs.values()){
			Path existing=output.getParent();
			while(existing!=null && !Files.exists(existing)){existing=existing.getParent();}
			require(existing!=null && !existing.toRealPath().startsWith(prepared.toRealPath()) &&
				!output.equals(stamp.path), "Member output must not alias or nest inside its completed parent");
		}
		final long start=System.nanoTime();
		final int families=integer(options, "expectedfamilies");
		final FamilyReferenceLoader.Loaded roster=FamilyReferenceLoader.loadMetricBound(references.toString(), threads, families);
		final FamilyAlignmentMetric metric=roster.header.alignmentMetric;
		require(roster.all.length==families && roster.members==number(options, "expectedmembers") &&
			metric.name().equals(required(options, "alignmentmode")) &&
			metric.minimumSpan==integer(options, "alignmentminspan") &&
			metric.minimumPaired==(options.containsKey("alignmentminpaired") ? integer(options, "alignmentminpaired") : 0) &&
			metric.scoring.same(FamilyScoringPackage.resolveScoring(options)),
			"Original member recipe and completed reference scorer/population must agree");
		final MemberLengthRange range=MemberLengthRange.from(options);
		final FamilyReference[] byRank=new FamilyReference[families];
		for(FamilyReference ref:roster.all){
			assert(byRank[ref.rank]==null) : "FamilyReferenceLoader validated distinct in-range ranks before this lookup is built";
			byRank[ref.rank]=ref;
		}
		final Summary[] results=new Summary[families];
		final boolean oldAmino=Shared.AMINO_IN;
		try{
			Shared.AMINO_IN=true;
			final FamilyCalibration.MemberInputs source=new FamilyCalibration.MemberInputs(
				inputs.get("families").path, "unmeasured", inputs.get("chunks").path, "unmeasured",
				inputs.get("consensus").path, "unmeasured", families, roster.members,
				integer(options, "buckets"), integer(options, "batches"), integer(options, "maxreferenceaa"), range,
				FamilyCalibration.VerificationMode.STRUCTURAL);
			for(int bucket=0;bucket<source.bucketCount();bucket++){
				final FamilyCalibration.MemberInput[] rows=source.loadBucket(bucket,
					number(options, "maxbucketmembers"), number(options, "maxbucketbytes"));
				measureBucket(rows, byRank, metric, results, threads);
			}
			source.verifyComplete();
		}finally{Shared.AMINO_IN=oldAmino;}
		for(int rank=0; rank<results.length; rank++){
			final Summary result=results[rank];
			final FamilyReference ref=byRank[rank];
			require(result!=null, "Missing member summary: rank="+rank+" id="+ref.id+" assigned="+ref.members);
			requireAvailability(ref, result.assigned, result.measured, result.failed);
		}
		verify(inputs);
		Files.createDirectories(output);
		write(output.resolve("member_retention.tsv.gz"), roster.all, metric, range, inputs, results);
		verify(inputs);
		final ByteBuilder timing=new ByteBuilder("phase\tfamilies\tmembers\tworkers\twall_seconds\nmember_statistics_including_reference_load_and_output\t");
		timing.append(families).tab().append(roster.members).tab().append(threads).tab()
			.append(Double.toString((System.nanoTime()-start)*1e-9)).nl();
		writeText(output.resolve("timing.tsv"), timing);
		writeText(output.resolve("PASS"), new ByteBuilder("FAMILY_MEMBER_RETENTION_PASS\n"));
	}

	/*--------------------------------------------------------------*/
	/*----------------       Member statistics      ----------------*/
	/*--------------------------------------------------------------*/

	/** Processes a bounded member bucket; worker failures are propagated after every worker joins. */
	private static void measureBucket(FamilyCalibration.MemberInput[] rows, FamilyReference[] references,
			FamilyAlignmentMetric metric, Summary[] results, int threads)throws InterruptedException{
		assert(rows!=null && results.length==references.length) : "Bucket and output roster share canonical physical ranks";
		final AtomicInteger next=new AtomicInteger();
		final AtomicReference<Throwable> failure=new AtomicReference<Throwable>();
		final MemberWorker[] workers=new MemberWorker[Math.min(threads, rows.length)];
		try{
			for(int i=0;i<workers.length;i++){
				workers[i]=new MemberWorker(rows, references, metric, results, next, failure);
				workers[i].start();
			}
		}catch(Throwable problem){failure.compareAndSet(null, problem);}
		boolean interrupted=false;
		for(MemberWorker worker:workers){
			if(worker==null){continue;}
			while(worker.isAlive()){
				try{worker.join();}catch(InterruptedException e){interrupted=true;failure.compareAndSet(null, e);}
			}
		}
		if(interrupted){Thread.currentThread().interrupt();throw new InterruptedException("Member statistics interrupted after worker shutdown");}
		if(failure.get()!=null){throw new IllegalStateException("Member statistics worker failed; no completed output", failure.get());}
	}

	/** A worker owns scorer scratch and each family's two temporary score arrays. */
	private static final class MemberWorker extends Thread{
		MemberWorker(FamilyCalibration.MemberInput[] rows_, FamilyReference[] references_, FamilyAlignmentMetric metric,
				Summary[] results_, AtomicInteger next_, AtomicReference<Throwable> failure_){
			rows=rows_;
			references=references_;
			results=results_;
			next=next_;
			failure=failure_;
			scorer=metric.newWorker();
		}
		@Override public void run(){
			try{
				for(int index=next.getAndIncrement();index<rows.length && failure.get()==null;index=next.getAndIncrement()){
					final FamilyCalibration.MemberInput row=rows[index];
					final FamilyReference ref=references[row.rank];
					require(results[row.rank]==null && ref.id.equals(row.id) && ref.members==row.members.length &&
						(ref.members==0 || Arrays.equals(ref.consensusRaw, row.consensus)),
						"Member input and frozen reference identity/count/consensus differ at rank "+row.rank);
					final double[][] scores=new double[2][row.members.length];
					int measured=0;
					for(byte[] member:row.members){
						final ProteinSequence query=buffers.encode(member);
						scorer.measure(query, ref.consensus, ProteinSearcher.selfScore(query), observation);
						if(observation.measured()){
							scores[0][measured]=observation.identityPct();
							scores[1][measured++]=observation.blosum();
						}
					}
					results[row.rank]=summarize(scores[0], scores[1], measured, row.members.length);
					rows[index]=null;
				}
			}catch(Throwable problem){failure.compareAndSet(null, problem);}
		}
		final FamilyCalibration.MemberInput[] rows;
		final FamilyReference[] references;
		final Summary[] results;
		final AtomicInteger next;
		final AtomicReference<Throwable> failure;
		final FamilyAlignmentMetric.Worker scorer;
		final FamilyCalibration.Buffers buffers=new FamilyCalibration.Buffers();
		final FamilyAlignmentMetric.Observation observation=new FamilyAlignmentMetric.Observation();
	}

	/**
	 * Sorts each measured prefix once. Exact integer rejection quotas include failed members.
	 * Sorting is in place. Cutoffs retain ties and reduce the assigned-population rejection
	 * quota by the failed alignments before choosing a rank from the measured values.
	 */
	public static Summary summarize(double[] identity, double[] score, int measured, int assigned){
		require(assigned>=0 && measured>=0 && measured<=assigned && identity!=null && score!=null &&
			measured<=identity.length && measured<=score.length, "Measured member prefixes must fit the assigned population");
		final Summary result=new Summary(assigned, measured);
		final double[][] values={identity, score};
		for(int metric=0;metric<2;metric++){
			final double[] row=values[metric];
			for(int i=0;i<measured;i++){
				require(Double.isFinite(row[i]) && (metric!=0 || row[i]>=0 && row[i]<=100), "Member observations must be finite in their metric domain");
			}
			Arrays.sort(row, 0, measured);
			for(int r=0;r<DIVISORS.length;r++){
				final int quota=assigned/DIVISORS[r], slot=metric*DIVISORS.length+r;
				if(measured==0){continue;}
				final int index=Math.max(0, quota-result.failed);
				final double value=row[index];
				int below=0, through=0;
				while(below<measured && row[below]<value){below++;}
				through=below;
				while(through<measured && row[through]==value){through++;}
				result.cutoffs[slot]=value;
				result.below[slot]=below;
				result.equal[slot]=through-below;
				result.above[slot]=measured-through;
				result.achievable[slot]=result.failed<=quota;
			}
		}
		return result;
	}

	/** Empty references carry an inert ENABLED enum (FamilyReference.empty and constructor).
	 * Only live families have an alignment availability channel; empty rows must have no counts.
	 * Producer and loader enforce the same contract so a valid EMPTY row survives roundtrip.
	 */
	private static void requireAvailability(FamilyReference ref, int assigned, int measured, int failed){
		final boolean valid=assigned==ref.members && measured>=0 && measured<=assigned && failed==assigned-measured &&
			(assigned==0 ? measured==0 && failed==0 :
				(measured>0)==(ref.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED));
		require(valid, "Member counts and live alignment availability must match the frozen population/scorer: rank="+
			ref.rank+" id="+ref.id+" assigned="+assigned+" expectedAssigned="+ref.members+
			" measured="+measured+" failed="+failed+" alignmentState="+ref.alignmentCalibration+
			" memberState="+(assigned==0 ? "EMPTY" : measured==0 ? "UNAVAILABLE" : "MEASURED"));
	}

	/** A physical-family summary; a zero measured count makes all numeric cutoff storage inactive. */
	public static final class Summary{
		private Summary(int assigned_, int measured_){
			assigned=assigned_;
			measured=measured_;
			failed=assigned-measured;
		}
		public final int assigned, measured, failed;
		public final double[] cutoffs=new double[10];
		public final int[] below=new int[10], equal=new int[10], above=new int[10];
		public final boolean[] achievable=new boolean[10];
	}

	/*--------------------------------------------------------------*/
	/*----------------       Bound file format      ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes all physical rows with explicit missing states and lossless double cutoffs. */
	private static void write(Path path, FamilyReference[] references, FamilyAlignmentMetric metric, MemberLengthRange range,
			TreeMap<String, Stamp> inputs, Summary[] summaries){
		final ByteStreamWriter out=bgzfWriter(path);out.start();
		final ByteBuilder line=new ByteBuilder();
		try{
			out.print(line.append(MAGIC).nl().append("#scoring\t").append(metric.scoring.binding()).nl()
				.append("#alignment\t").append(metric.name()).tab().append(metric.minimumSpan).tab().append(metric.minimumPaired).nl()
				.append("#member_range\t").append(range.min).tab().append(range.max).nl()
				.append("#retention\t0.999,0.9975,0.995,0.99,0.95\n")
				.append("#rule\tassigned_quota_minus_failed;inclusive_cutoff;raw_double;ties_retained\n"));
			for(Map.Entry<String, Stamp> entry:inputs.entrySet()){
				final Stamp s=entry.getValue();
				out.print(line.clear().append("#input\t").append(entry.getKey()).tab().append(s.path.toString()).tab().append(s.size).tab().append(s.modified).nl());
			}
			out.print(line.clear().append(COLUMNS).nl());
			for(int i=0;i<references.length;i++){
				final FamilyReference ref=references[i];final Summary s=summaries[ref.rank];
				for(int metricIndex=0;metricIndex<2;metricIndex++){
					line.clear().append(ref.rank).tab().append(ref.id).tab().append(s.assigned).tab().append(s.measured).tab().append(s.failed)
						.tab().append(metricIndex==0 ? "identity" : "score").tab()
						.append(s.assigned==0 ? "EMPTY" : s.measured==0 ? "UNAVAILABLE" : "MEASURED").tab()
						.append(s.assigned==0 ? "-" : new String(ref.consensusRaw, StandardCharsets.US_ASCII));
					for(int r=0;r<DIVISORS.length;r++){
						final int slot=metricIndex*DIVISORS.length+r;
						line.tab().append(s.measured==0 ? "NA" : Double.toString(s.cutoffs[slot])).tab().append(s.below[slot])
							.tab().append(s.equal[slot]).tab().append(s.above[slot]).tab().append(s.achievable[slot] ? "true" : "false");
					}
					out.print(line.nl());
				}
			}
		}finally{require(!out.poisonAndWait(), "Member-retention writer failed; no completion marker");}
	}

	/** Loads only the small statistics; validates every physical row against the actual export parent. */
	static Binding load(Path path, FamilyTailCascade.LoadedClassifier parent){
		final FamilyReference[] refs=parent.percentileReferences();
		final Binding result=new Binding(refs.length);
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 row=new LineParser1('\t');int lines=0;boolean columns=false, scoring=false, alignment=false, range=false, retention=false, rule=false;
		try{
			require(Arrays.equals(input.nextLine(), MAGIC.getBytes(StandardCharsets.US_ASCII)), "Unknown member-retention schema");
			for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
				row.set(line);
				if(!columns){
					if(row.termEquals("#scoring", 0)){
						require(!scoring && row.terms()==2 && row.termEquals(parent.alignmentScoring().binding(), 1), "Member statistic scorer differs from target");scoring=true;
					}else if(row.termEquals("#alignment", 0)){
						require(!alignment && row.terms()==4 && row.termEquals(parent.alignmentModeName(), 1) &&
							row.parseInt(2)==parent.alignmentMinimumSpan() && row.parseInt(3)==parent.alignmentMinimumPaired(), "Member statistic alignment geometry differs from target");alignment=true;
					}else if(row.termEquals("#member_range", 0)){
						require(!range && row.terms()==3, "Member range must occur once");
						result.minimum=row.parseInt(1);result.maximum=row.parseInt(2);
						new MemberLengthRange(result.minimum, result.maximum);range=true;
					}else if(row.termEquals("#retention", 0)){
						require(!retention && row.terms()==2 && row.termEquals("0.999,0.9975,0.995,0.99,0.95", 1), "Unexpected retained member statistics");retention=true;
					}else if(row.termEquals("#rule", 0)){
						require(!rule && row.terms()==2 && row.termEquals("assigned_quota_minus_failed;inclusive_cutoff;raw_double;ties_retained", 1), "Unexpected member quantile rule");rule=true;
					}else if(row.termEquals("#input", 0)){
						require(row.terms()==5, "Member source needs role/path/size/mtime");
						final String role=row.parseString(1);final Stamp stamp=new Stamp(absolute(row.parseString(2)), row.parseLong(3), row.parseLong(4));
						require(result.inputs.put(role, stamp)==null, "Repeated member source role: "+role);
					}else{
						require(Arrays.equals(line, COLUMNS.getBytes(StandardCharsets.US_ASCII)) && scoring && alignment && range && retention && rule,
							"Member statistics need complete headers before their rows");columns=true;
					}
					continue;
				}
				final int ordinal=lines/2, metricIndex=lines%2;
				require(ordinal<refs.length && row.terms()==33, "Member statistic rows must cover exactly two metrics per physical family");
				final FamilyReference ref=refs[ordinal];
				final int assigned=row.parseInt(2), measured=row.parseInt(3), failed=row.parseInt(4);
				require(row.parseInt(0)==ref.rank && row.termEquals(ref.id, 1) && assigned==ref.members &&
					measured>=0 && measured<=assigned && failed==assigned-measured &&
					row.termEquals(metricIndex==0 ? "identity" : "score", 5), "Member statistic roster/counts differ from target");
				require(row.termEquals(assigned==0 ? "EMPTY" : measured==0 ? "UNAVAILABLE" : "MEASURED", 6) &&
					row.termEquals(assigned==0 ? "-" : new String(ref.consensusRaw, StandardCharsets.US_ASCII), 7), "Member state/consensus differs from target");
				requireAvailability(ref, assigned, measured, failed);
				if(metricIndex==0){result.measured[ref.rank]=measured;}
				else{require(result.measured[ref.rank]==measured, "Identity and score must describe the same measured members");}
				for(int r=0;r<DIVISORS.length;r++){
					final int c=8+5*r;final int below=row.parseInt(c+1), equal=row.parseInt(c+2), above=row.parseInt(c+3);
					final boolean achievable=failed<=assigned/DIVISORS[r] && measured>0;
					require(below>=0 && equal>=0 && above>=0 && (long)below+equal+above==measured &&
						row.termEquals(achievable ? "true" : "false", c+4), "Member tie/quota counts are inconsistent");
					if(measured==0){require(row.termEquals("NA", c), "Unavailable member statistics must not fabricate a cutoff");}
					else{
						final double value=Double.parseDouble(row.parseString(c));
						require(Double.isFinite(value) && equal>0 && (metricIndex!=0 || value>=0 && value<=100) &&
							below<=Math.max(0, assigned/DIVISORS[r]-failed) &&
							(long)below+equal>Math.max(0, assigned/DIVISORS[r]-failed), "Invalid finite member order statistic");
						if(r==0){(metricIndex==0 ? result.identity : result.score)[ref.rank]=value;}
					}
				}
				lines++;
			}
		}finally{require(!input.close(), "Member statistic read failed");}
		require(columns && lines==refs.length*2 && result.inputs.size()>6, "Incomplete member statistic evidence");
		for(String role:new String[]{"preparation", "references", "completion", "families", "chunks", "consensus"}){
			require(result.inputs.containsKey(role), "Missing member evidence role: "+role);
		}
		final Path[] chunks=chunkPaths(result.inputs.get("chunks").path);
		require(result.inputs.size()==chunks.length+6, "Member evidence must retain the complete chunk dependency graph");
		for(int i=0; i<chunks.length; i++){
			final Stamp chunk=result.inputs.get("member_chunk_"+i);
			require(chunk!=null && chunk.path.equals(chunks[i]), "Member payload binding differs from the original chunk manifest");
		}
		verify(result.inputs);return result;
	}

	/** Source bindings and 99.9% cutoffs are indexed by family rank, never by file or live ordinal. */
	static final class Binding{
		Binding(int count){
			identity=new double[count];
			score=new double[count];
			measured=new int[count];
		}
		/** Recheck original member payload metadata before publishing a derived cell. */
		void verify(){FamilyMemberRetention.verify(inputs);}
		/** Capture changes may alter negative exposure, never the nominal member population. */
		void verifyPreparation(HashMap<String, String> options){
			for(String key:MEMBER_INPUTS){
				require(inputs.get(key).path.toString().equals(options.get(key)), "Negative capture uses a different member input: "+key);
			}
			final MemberLengthRange range=MemberLengthRange.from(options);
			require(range.min==minimum && range.max==maximum,
				"Negative capture uses a different member length range");
			verify();
		}
		final double[] identity, score;
		final int[] measured;
		final TreeMap<String, Stamp> inputs=new TreeMap<String, Stamp>();
		int minimum, maximum;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Small-file I/O        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Select level9 external BGZF only while constructing this new durable output stream.
	 * ReadWrite's native fallback caps the level at5, so it cannot satisfy this output contract.
	 * The returned stream has captured its codec; old process defaults are restored before use.
	 */
	static ByteStreamWriter bgzfWriter(Path path){
		require(Data.BGZIP() && Data.BGZIP_VERSION_levelFlag,
			"Member artifacts require bgzip with explicit level9 support; native fallback would change compression");
		final int level=ReadWrite.ZIPLEVEL;
		final boolean use=ReadWrite.USE_BGZIP,enabled=ReadWrite.USE_BGZF,
			nativeAllowed=ReadWrite.ALLOW_NATIVE_BGZF,forced=ReadWrite.FORCE_BGZIP;
		try{
			ReadWrite.ZIPLEVEL=9;
			ReadWrite.USE_BGZIP=ReadWrite.USE_BGZF=ReadWrite.FORCE_BGZIP=true;
			ReadWrite.ALLOW_NATIVE_BGZF=false;
			return new ByteStreamWriter(path.toString(),false,false,true);
		}finally{
			ReadWrite.ZIPLEVEL=level;
			ReadWrite.USE_BGZIP=use;
			ReadWrite.USE_BGZF=enabled;
			ReadWrite.ALLOW_NATIVE_BGZF=nativeAllowed;
			ReadWrite.FORCE_BGZIP=forced;
		}
	}


	/** Reads only the small chunk manifest; payload validation remains in canonical MemberInputs. */
	private static Path[] chunkPaths(Path path){
		final ArrayList<Path> paths=new ArrayList<Path>();
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 row=new LineParser1('\t');
		try{
			require(Arrays.equals(input.nextLine(), DDLFamilyHoldout.CHUNK_HEADER.getBytes(StandardCharsets.US_ASCII)),
				"Member evidence requires the canonical chunk manifest");
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				row.set(line);require(row.terms()==6, "Member chunk declarations need six fields");
				paths.add(absolute(row.parseString(2)));
			}
		}finally{require(!input.close(), "Member chunk manifest read failed");}
		require(!paths.isEmpty(), "Member evidence cannot omit its payload dependency graph");
		return paths.toArray(new Path[paths.size()]);
	}


	/** Structural source identity is observed metadata, never a claim of cryptographic authentication. */
	private static final class Stamp{
		Stamp(Path path_, long size_, long modified_){
			require(size_>=0 && modified_>=0, "Member evidence metadata must be nonnegative");
			path=path_;
			size=size_;
			modified=modified_;
		}
		static Stamp read(Path path)throws Exception{
			final BasicFileAttributes a=Files.readAttributes(path, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
			require(a.isRegularFile(), "Member evidence must be a regular file: "+path);
			return new Stamp(path, a.size(), a.lastModifiedTime().to(TimeUnit.NANOSECONDS));
		}
		final Path path;
		final long size, modified;
	}

	/** Check original metadata after consuming sources; no payload hashing is implied. */
	private static void verify(TreeMap<String, Stamp> inputs){
		try{
			for(Stamp expected:inputs.values()){
				final Stamp actual=Stamp.read(expected.path);
				require(actual.size==expected.size && actual.modified==expected.modified, "Member source changed: "+expected.path);
			}
		}catch(Exception failure){throw new IllegalStateException("Cannot verify member evidence", failure);}
	}
	/** Drain the native writer before publishing the next completion artifact. */
	private static void writeText(Path path, ByteBuilder text){
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(), false, false, false);writer.start();writer.print(text);
		require(!writer.poisonAndWait(), "Member-retention output failed: "+path);
	}
	/** Reject a missing original control instead of inferring a new scientific setting. */
	private static String required(HashMap<String, String> options, String key){
		final String value=options.get(key);require(value!=null && !value.isEmpty(), "Missing member recipe option: "+key);return value;
	}
	private static int integer(HashMap<String, String> options, String key){return Parse.parseIntKMG(required(options, key));}
	private static long number(HashMap<String, String> options, String key){return Parse.parseKMG(required(options, key));}
	/** Canonical absolute paths make source bindings independent of the process directory. */
	private static Path absolute(String text){
		final Path path=Paths.get(text);require(path.isAbsolute() && path.normalize().equals(path), "Require a normalized absolute path: "+text);return path;
	}
	private static void require(boolean condition, String message){if(!condition){throw new IllegalArgumentException(message);}}

	private static final int[] DIVISORS={1000, 400, 200, 100, 20};
	private static final String[] MEMBER_INPUTS={"families", "chunks", "consensus"};
	private static final String MAGIC="#family_member_retention\t1";
	private static final String COLUMNS="roster_rank\tfamily_id\tassigned\tmeasured\tfailed\tmetric\tstate\tconsensus"+
		"\tL999\tbelow999\tequal999\tabove999\tachievable999\tL9975\tbelow9975\tequal9975\tabove9975\tachievable9975"+
		"\tL995\tbelow995\tequal995\tabove995\tachievable995\tL99\tbelow99\tequal99\tabove99\tachievable99"+
		"\tL95\tbelow95\tequal95\tabove95\tachievable95";
}
