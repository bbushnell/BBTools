package test.idaligner;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.Locale;
import java.util.Random;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import idaligner.AffineScore32;
import idaligner.AffineScore32BandedSIMD;
import idaligner.AffineScore32DiagonalActiveSIMDWords;
import idaligner.AffineScore32Hybrid;
import idaligner.AffineScore32SeededHybrid;
import idaligner.DiagonalAligner;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Tools;
import simd.Vector;
import structures.ByteBuilder;

/** Baseline-compatible exact-output fixture and fixed-work kernel benchmark.
 * The guard mode is candidate-only; golden/benchmark use the original public API.
 * @author Ganyu
 */
public final class SimdLayerComparison{

	public static void main(final String[] args){
		final PreParser pp=new PreParser(args, SimdLayerComparison.class, false);
		try{new SimdLayerComparison(pp.args).run();}
		finally{Shared.closeStream(pp.outstream);}
	}

	private SimdLayerComparison(final String[] args){
		final Parser parser=new Parser();
		parser.overwrite=false;
		for(final String arg:args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			final String a=pair[0].toLowerCase(Locale.ROOT);
			final String b=pair.length>1 ? pair[1] : null;
			if(a.equals("mode")){mode=b;}
			else if(a.equals("kernel")){kernel=b;}
			else if(a.equals("loops")){loops=Long.parseLong(b);}
			else if(a.equals("length")){length=Integer.parseInt(b);}
			else if(a.equals("warmup")){warmup=Integer.parseInt(b);}
			else if(a.equals("minseconds")){minSeconds=Double.parseDouble(b);}
			else if(!parser.parse(arg, a, b)){throw new IllegalArgumentException("Unknown option: "+arg);}
		}
		final boolean summary="summary".equals(mode);
		require(parser.out1!=null && (summary ? parser.in1!=null : parser.in1==null)
			&& parser.in2==null && parser.out2==null && !parser.append,
			"Use out= for a fresh result; only summary mode accepts in=completed_timing_directory");
		if(summary){
			require(!parser.overwrite && parser.maxReads<0 && parser.samplerate==1,
				"Timing summaries require all original observations and fresh outputs, without sampling");
		}
		require(loops>0 && length>=16 && length<=4096 && warmup>=0 && Double.isFinite(minSeconds) && minSeconds>=0,
			"Positive fixed loops, length16..4096, nonnegative warmup and minimum compute time are required");
		out=parser.out1;
		in=parser.in1;
	}

	private void run(){
		if("summary".equals(mode)){
			summarizeTimings();
			System.err.println("SIMD_LAYER_TIMING_SUMMARY_COMPLETE");
			return;
		}
		final ByteBuilder result=new ByteBuilder();
		if("golden".equals(mode)){golden(result);}
		else if("guards".equals(mode)){guards(result);}
		else if("benchmark".equals(mode)){benchmark(result);}
		else if("summarytest".equals(mode)){summaryTests(result);}
		else{throw new IllegalArgumentException("mode must be golden, guards, benchmark, summary or summarytest");}
		final ByteStreamWriter writer=new ByteStreamWriter(out, false, false, false);
		writer.start();
		writer.print(result);
		require(!writer.poisonAndWait(), "Result write failed; an incomplete comparison cannot pass");
		System.err.println("SIMD_LAYER_COMPARISON_PASS mode="+mode);
	}

	/** Reads exactly the original five observations per arm/kernel; never runs an aligner. */
	private void summarizeTimings(){
		require(new File(in).isDirectory(), "in= must name the completed comparison directory");
		final String[] arms={"baseline", "candidate"};
		final String[] kernels={"banded", "active", "diagonal"};
		final double[][] user=new double[6][5];
		final double[][] system=new double[6][5];
		final double[][] elapsed=new double[6][5];
		final byte[][] originalClocks=new byte[30][];
		final byte[][] expectedResult=new byte[3][];
		final LineParser1 fields=new LineParser1('\t');
		for(int arm=0; arm<2; arm++){
			for(int k=0; k<3; k++){
				final int group=arm*3+k;
				for(int repeat=0; repeat<5; repeat++){
					final String prefix=new File(in, arms[arm]+"_"+kernels[k]+"_"+(repeat+1)).getPath();
					final byte[] clocks=singleLine(prefix+".time.tsv");
					fields.set(clocks);
					require(fields.terms()==3, "Each original time file must contain user, system and elapsed clocks: "+prefix);
					user[group][repeat]=fields.parseDouble(0);
					system[group][repeat]=fields.parseDouble(1);
					elapsed[group][repeat]=fields.parseDouble(2);
					validateClocks(user[group][repeat], system[group][repeat], elapsed[group][repeat]);
					originalClocks[group*5+repeat]=clocks;
					final byte[] result=singleLine(prefix+".tsv");
					fields.set(result);
					require(fields.terms()==5 && fields.termEquals(kernels[k], 0)
						&& fields.parseInt(1)>=16 && fields.parseInt(1)<=4096
						&& fields.parseLong(2)>0 && fields.parseInt(3)>=0,
						"Each benchmark result must identify its kernel and fixed work: "+prefix);
					fields.parseLong(4);
					if(expectedResult[k]==null){expectedResult[k]=result;}
					require(Arrays.equals(expectedResult[k], result),
						"Fixed work and checksum must match all ten observations of each kernel: "+prefix);
					validateTimingDiagnostic(prefix+".stderr");
				}
			}
		}
		final int[] drop=new int[6];
		final double[][] means=new double[6][3];
		for(int group=0; group<6; group++){
			drop[group]=longestElapsed(elapsed[group]);
			means[group][0]=retainedMean(user[group], drop[group]);
			means[group][1]=retainedMean(system[group], drop[group]);
			means[group][2]=retainedMean(elapsed[group], drop[group]);
		}
		final ByteBuilder raw=new ByteBuilder();
		raw.append("arm\tkernel\trepeat\tuser_seconds\tsystem_seconds\telapsed_seconds\texcluded_longest_elapsed\n");
		for(int group=0; group<6; group++){
			for(int repeat=0; repeat<5; repeat++){
				raw.append(arms[group/3]).tab().append(kernels[group%3]).tab().append(repeat+1)
					.tab().append(originalClocks[group*5+repeat]).tab().append(repeat==drop[group]).nl();
			}
		}
		final ByteBuilder summary=new ByteBuilder();
		summary.append("kernel\tbaseline_excluded_repeat\tcandidate_excluded_repeat\tbaseline_mean_user\tbaseline_mean_system\tbaseline_mean_CPU\tbaseline_mean_elapsed\tcandidate_mean_user\tcandidate_mean_system\tcandidate_mean_CPU\tcandidate_mean_elapsed\tCPU_change_pct\telapsed_change_pct\n");
		for(int k=0; k<3; k++){
			final double[] b=means[k];
			final double[] c=means[k+3];
			final double bc=b[0]+b[1];
			final double cc=c[0]+c[1];
			require(bc>0 && Double.isFinite(bc) && Double.isFinite(cc) && b[2]>0,
				"Relative changes require finite positive baseline CPU and elapsed means");
			final double cpuChange=100*(cc/bc-1);
			final double elapsedChange=100*(c[2]/b[2]-1);
			require(Double.isFinite(cpuChange) && Double.isFinite(elapsedChange),
				"Relative changes must remain finite rather than emitting overflow");
			summary.append(kernels[k]).tab().append(drop[k]+1).tab().append(drop[k+3]+1)
				.tab().append(b[0], 9).tab().append(b[1], 9).tab().append(bc, 9).tab().append(b[2], 9)
				.tab().append(c[0], 9).tab().append(c[1], 9).tab().append(cc, 9).tab().append(c[2], 9)
				.tab().append(cpuChange, 9).tab().append(elapsedChange, 9).nl();
		}
		require(Tools.testOutputFiles(false, false, false, out+".raw.tsv", out+".summary.tsv"),
			"Both summary outputs must be fresh; original measurements and provisional tables stay untouched");
		writeTimingTable(out+".raw.tsv", raw);
		writeTimingTable(out+".summary.tsv", summary);
	}

	private static byte[] singleLine(final String path){
		final ByteFile reader=ByteFile.makeByteFile1(path, false);
		try{
			final byte[] line=reader.nextLine();
			require(line!=null && line.length>0 && reader.nextLine()==null,
				"Exactly one original measurement/result row is required: "+path);
			return line;
		}finally{require(!reader.close(), "Failed to close timing input: "+path);}
	}

	private static void validateTimingDiagnostic(final String path){
		final ByteFile reader=ByteFile.makeByteFile1(path, false);
		int compute=0;
		int passed=0;
		try{
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				final String text=new String(line, StandardCharsets.UTF_8);
				if(text.startsWith("compute_seconds=")){
					final double seconds=Double.parseDouble(text.substring("compute_seconds=".length()));
					require(Double.isFinite(seconds) && seconds>=10,
						"Every measured observation must contain at least ten seconds of computation: "+path);
					compute++;
				}
				if(text.equals("SIMD_LAYER_COMPARISON_PASS mode=benchmark")){passed++;}
			}
		}finally{require(!reader.close(), "Failed to close timing diagnostic: "+path);}
		require(compute==1 && passed==1, "Exactly one completed benchmark must own each diagnostic: "+path);
	}

	private static void validateClocks(final double user, final double system, final double elapsed){
		require(Double.isFinite(user) && user>=0 && Double.isFinite(system) && system>=0
			&& Double.isFinite(user+system) && user+system>0 && Double.isFinite(elapsed) && elapsed>=10,
			"Process clocks must be finite, nonnegative and have at least ten elapsed seconds");
	}

	/** Strict comparison preserves the first repeat when the maximum elapsed time ties. */
	private static int longestElapsed(final double[] values){
		require(values!=null && values.length==5, "The declared comparison requires exactly five repeats");
		int drop=0;
		for(int i=0; i<5; i++){
			require(Double.isFinite(values[i]) && values[i]>=0, "Elapsed selection requires finite nonnegative clocks");
			if(values[i]>values[drop]){drop=i;}
		}
		return drop;
	}

	/** The same elapsed-selected repeat is excluded from every reported clock. */
	private static double retainedMean(final double[] values, final int drop){
		require(values!=null && values.length==5 && drop>=0 && drop<5, "A five-repeat mean needs one declared exclusion");
		double mean=0;
		for(int i=0; i<5; i++){
			require(Double.isFinite(values[i]) && values[i]>=0, "Means require finite nonnegative original clocks");
			if(i!=drop){mean+=values[i]/4;}
		}
		require(Double.isFinite(mean), "The retained timing mean must not overflow");
		return mean;
	}

	private static void writeTimingTable(final String path, final ByteBuilder data){
		assert(data!=null && data.length()>0) : "Completed timing tables must include their schema before writing";
		final ByteStreamWriter writer=new ByteStreamWriter(path, false, false, false);
		writer.start();
		writer.print(data);
		require(!writer.poisonAndWait(), "Timing table write failed: "+path);
	}

	private static void summaryTests(final ByteBuilder result){
		final double[] elapsed={12, 12, 11, 10, 10};
		final int drop=longestElapsed(elapsed);
		require(drop==0 && retainedMean(elapsed, drop)==10.75, "Tied maxima must exclude only the first repeat");
		require(retainedMean(new double[]{1, 100, 1, 1, 1}, drop)==25.75,
			"CPU must use the elapsed exclusion, not independently discard its largest observation");
		boolean rejected=false;
		try{longestElapsed(new double[]{12, Double.NaN, 11, 10, 10});}
		catch(IllegalArgumentException expected){rejected=true;}
		require(rejected, "Nonfinite timing observations must fail before publication");
		rejected=false;
		try{validateClocks(9, 0, 9);}
		catch(IllegalArgumentException expected){rejected=true;}
		require(rejected, "Sub-ten-second observations must never enter the retained means");
		result.append("TIMING_SUMMARY_TESTS_PASS\n");
	}

	private static void golden(final ByteBuilder result){
		require(Shared.SIMD && Vector.simd256, "Golden comparison requires enabled 256-bit SIMD in both arms");
		final AffineScore32 scalar=AffineScore32.msaLike();
		final AffineScore32BandedSIMD band=AffineScore32BandedSIMD.msaLike();
		final AffineScore32DiagonalActiveSIMDWords active=AffineScore32DiagonalActiveSIMDWords.msaLike();
		final AffineScore32Hybrid hybrid=new AffineScore32Hybrid(100, -127, 0, -395, -39, -472, -33,
			AffineScore32Hybrid.Mode.AUTO, 0);
		final AffineScore32SeededHybrid seeded=AffineScore32SeededHybrid.msaLike();
		final DiagonalAligner diagonal=new DiagonalAligner();
		final int[] endpoint=new int[3];
		final int[] position=new int[4];
		int id=0;
		for(final int n:new int[]{1, 7, 8, 15, 16, 17, 31, 32, 63, 64, 127, 257, 513}){
			for(int variant=0; variant<3; variant++){
				final byte[] query=sequence(n, 1701+id);
				final byte[] ref=query.clone();
				if(variant==1){for(int i=3; i<n; i+=17){ref[i]=ref[i]=='A' ? (byte)'C' : (byte)'A';}}
				if(variant==2){for(int i=5; i<n; i+=23){ref[i]='N';}}
				final int incumbent=-395-(n-1)*39;
				final int expected=scalar.score(query, ref);
				final int observed=active.score(query, ref, incumbent);
				require(observed==expected, "Active affine scorer differs from the existing exact scalar oracle");
				final int hybridScore=hybrid.score(query, ref, incumbent);
				final int seededScore=seeded.score(query, ref, 0, n-1, 0, 8, incumbent);
				require(hybridScore==expected && seededScore==expected,
					"Hybrid composition must preserve the exact score on each deterministic fixture");
				final int bandScore=band.scoreWithEndpoint(query, ref, 0, 8, endpoint);
				Arrays.fill(position, 0);
				final float identity=diagonal.align(query, ref, position);
				result.append(id++).tab().append(n).tab().append(variant).tab().append(expected)
					.tab().append(observed).tab().append(hybridScore).tab().append(seededScore)
					.tab().append(bandScore).tab().append(endpoint[1]).tab().append(endpoint[2])
					.tab().append(band.lastBestOnCorridorEdge()).tab().append(Float.floatToIntBits(identity));
				for(final int value:position){result.tab().append(value);}
				result.tab().append(hybrid.lastProcessedCells()).tab().append(hybrid.lastVectorCells())
					.tab().append(seeded.lastBandCells()).tab().append(seeded.lastBandVectorCells())
					.tab().append(seeded.lastExactCells()).tab().append(seeded.lastExactVectorCells()).nl();
			}
		}
		for(final int n:new int[]{8, 17, 65, 129, 513}){
			for(final int delta:new int[]{-3, 0, 3}){
				final byte[] query=sequence(n, 701+n);
				final byte[] window=new byte[n+delta];
				final int cut=n/2;
				System.arraycopy(query, 0, window, 0, cut);
				if(delta<0){System.arraycopy(query, cut-delta, window, cut, n-cut+delta);}
				else{
					Arrays.fill(window, cut, cut+delta, (byte)'A');
					System.arraycopy(query, cut, window, cut+delta, n-cut);
				}
				final byte[] ref=new byte[window.length+14];
				Arrays.fill(ref, (byte)'N');
				System.arraycopy(window, 0, ref, 7, window.length);
				final int incumbent=-395-(n-1)*39;
				final int expected=scalar.score(query, ref, 7, ref.length-8);
				final int observed=active.score(query, ref, 7, ref.length-8, incumbent);
				final int hybridScore=hybrid.score(query, ref, 7, ref.length-8, incumbent);
				final int seededScore=seeded.score(query, ref, 7, ref.length-8, 0, 8, incumbent);
				require(expected==observed && expected==hybridScore && expected==seededScore,
					"Windowed affine paths must match the scalar oracle with insertions and deletions");
				final int bandScore=band.scoreWithEndpoint(query, ref, 7, ref.length-8, 0, 8, endpoint);
				result.append("window").tab().append(n).tab().append(delta).tab().append(expected)
					.tab().append(bandScore).tab().append(endpoint[0]).tab().append(endpoint[1])
					.tab().append(endpoint[2]).tab().append(band.lastBestOnCorridorEdge())
					.tab().append(hybrid.lastProcessedCells()).tab().append(hybrid.lastVectorCells())
					.tab().append(seeded.lastBandCells()).tab().append(seeded.lastBandVectorCells())
					.tab().append(seeded.lastExactCells()).tab().append(seeded.lastExactVectorCells()).nl();
			}
		}
		final byte[] empty=new byte[0];
		require(active.score(empty, empty, 0)==0 && band.score(empty, empty, 0, 8)==0,
			"The original empty-query/reference score contract must survive relocation");
		result.append("empty\t0").nl();
	}

	private static void guards(final ByteBuilder result){
		final boolean available=Vector.simd256;
		final boolean original=Shared.SIMD;
		try{
			Shared.SIMD=false;
			final byte[] query=sequence(64, 1701);
			final int expected=AffineScore32.msaLike().score(query, query);
			final AffineScore32Hybrid hybrid=new AffineScore32Hybrid(100, -127, 0, -395, -39, -472, -33,
				AffineScore32Hybrid.Mode.AUTO, 0);
			final AffineScore32SeededHybrid seeded=AffineScore32SeededHybrid.msaLike();
			require(hybrid.score(query, query, -2852)==expected && hybrid.lastRoute()==AffineScore32Hybrid.Route.ROW,
				"AUTO must honor simd=f even on a capable JVM");
			require(seeded.score(query, query, 0, 63, 0, 8, -2852)==expected && !seeded.lastBandUsable()
				&& seeded.lastExactRoute()==AffineScore32Hybrid.Route.ROW,
				"Disabled seeded AUTO must skip the band and retain exact scalar scoring");
			expectUnavailable(0);
			expectUnavailable(1);
			expectUnavailable(2);
			if(available){
				final AffineScore32Hybrid forced=AffineScore32Hybrid.msaLike(AffineScore32Hybrid.Mode.FORCE_SIMD);
				require(forced.score(query, query, -2852)==expected && forced.lastRoute()==AffineScore32Hybrid.Route.SIMD,
					"FORCE_SIMD retains its explicit override when hardware and API support exist");
			}else{
				boolean rejected=false;
				try{AffineScore32Hybrid.msaLike(AffineScore32Hybrid.Mode.FORCE_SIMD);}
				catch(UnsupportedOperationException expectedFailure){rejected=expectedFailure.getMessage().contains("requires the Vector API");}
				require(rejected, "Unavailable FORCE_SIMD must explain the capability failure before backend initialization");
			}
			if(!available){
				Shared.SIMD=true;
				final AffineScore32Hybrid noWide=AffineScore32Hybrid.msaLike();
				require(noWide.score(query, query, -2852)==expected && noWide.lastRoute()==AffineScore32Hybrid.Route.ROW,
					"A true user preference cannot create unavailable 256-bit capability");
				expectCapabilityFailure(0);
				expectCapabilityFailure(1);
				if(!Vector.simd128){expectCapabilityFailure(2);}
				else{new DiagonalAligner().align(query, query);}
			}
			result.append("GUARDS_PASS\twidth=").append(Vector.SIMD_BITS).nl();
		}finally{Shared.SIMD=original;}
	}

	private static void expectCapabilityFailure(final int kind){
		boolean rejected=false;
		try{
			if(kind==0){AffineScore32BandedSIMD.msaLike();}
			else if(kind==1){AffineScore32DiagonalActiveSIMDWords.msaLike();}
			else{new DiagonalAligner();}
		}catch(UnsupportedOperationException expected){rejected=expected.getMessage().contains("requires the Vector API");}
		require(rejected, "A missing capability must fail before linking the optional vector implementation");
	}

	private static void expectUnavailable(final int kind){
		boolean rejected=false;
		try{
			if(kind==0){AffineScore32BandedSIMD.msaLike();}
			else if(kind==1){AffineScore32DiagonalActiveSIMDWords.msaLike();}
			else{new DiagonalAligner();}
		}catch(UnsupportedOperationException expected){rejected=expected.getMessage().contains("simd=f");}
		require(rejected, "Explicit SIMD construction must reject disabled SIMD with its reason");
	}

	private void benchmark(final ByteBuilder result){
		require(Shared.SIMD && Vector.simd256, "Both benchmark arms require the same enabled 256-bit backend");
		final byte[][] queries=new byte[16][];
		final byte[][] refs=new byte[16][];
		for(int i=0; i<queries.length; i++){
			queries[i]=sequence(length, 931+i);
			refs[i]=queries[i].clone();
			for(int j=11; j<length; j+=29){refs[i][j]=refs[i][j]=='A' ? (byte)'C' : (byte)'A';}
		}
		final AffineScore32BandedSIMD band="banded".equals(kernel) ? AffineScore32BandedSIMD.msaLike() : null;
		final AffineScore32DiagonalActiveSIMDWords active="active".equals(kernel) ? AffineScore32DiagonalActiveSIMDWords.msaLike() : null;
		final DiagonalAligner diagonal="diagonal".equals(kernel) ? new DiagonalAligner() : null;
		require(band!=null || active!=null || diagonal!=null, "kernel must be banded, active or diagonal");
		long checksum=0;
		for(int i=0; i<warmup; i++){checksum+=score(band, active, diagonal, queries[i&15], refs[i&15]);}
		final long start=System.nanoTime();
		for(long i=0; i<loops; i++){checksum+=score(band, active, diagonal, queries[(int)i&15], refs[(int)i&15]);}
		final double seconds=(System.nanoTime()-start)*1e-9;
		System.err.println("compute_seconds="+seconds);
		require(seconds>=minSeconds, "Increase fixed loops: baseline compute must reach the recorded minimum duration");
		result.append(kernel).tab().append(length).tab().append(loops).tab().append(warmup).tab().append(checksum).nl();
	}

	private static int score(final AffineScore32BandedSIMD band,
			final AffineScore32DiagonalActiveSIMDWords active, final DiagonalAligner diagonal,
			final byte[] query, final byte[] ref){
		assert(query.length==ref.length) : "The benchmark preserves equal-length inputs in both variants";
		if(band!=null){return band.score(query, ref, 0, 24);}
		if(active!=null){return active.score(query, ref, -395-(query.length-1)*39);}
		return Float.floatToIntBits(diagonal.align(query, ref));
	}

	private static byte[] sequence(final int length, final long seed){
		assert(length>0) : "Positive deterministic fixture length is required";
		final Random random=new Random(seed);
		final byte[] bases={'A', 'C', 'G', 'T'};
		final byte[] result=new byte[length];
		for(int i=0; i<length; i++){result[i]=bases[random.nextInt(4)];}
		return result;
	}

	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}

	private String mode="golden";
	private String kernel="banded";
	private String out;
	private String in;
	private long loops=1000;
	private int length=512;
	private int warmup=100;
	private double minSeconds=10;
}
