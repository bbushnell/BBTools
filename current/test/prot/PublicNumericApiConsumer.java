package test.prot;

import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;

import parse.LineParser1;
import prot.DigestSuffix;
import prot.FamilyAlignmentMetric;
import prot.FamilyCalibrationUpdates;
import prot.FamilyCompactCodec;
import prot.FamilyHeuristicRanking;
import prot.FamilyHeuristicScore;
import prot.FamilyInverseRarityScore;
import prot.FamilyReference;
import prot.FamilyScoringPackage;
import prot.FamilyTailCascade;
import structures.ByteBuilder;

/** Compile against public BBTools, then run these identical classes against each build.
 * Literal score oracles and boundary cases preserve the public integer contracts.
 * @author Brian Bushnell, Ayaka
 */
public final class PublicNumericApiConsumer{

	/** prepare=fresh_directory runs the existing finite public fixture producer once.
	 * in=that_directory reads the resulting unchanged package for both consumers. */
	public static void main(String[] args)throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		check(assertions, "Run the consumer with assertions enabled");
		check(args.length==1 && args[0].indexOf('=')>0, "Use prepare=fresh_directory or in=fixture_directory");
		final int split=args[0].indexOf('=');
		final String key=args[0].substring(0, split);
		final Path root=Paths.get(args[0].substring(split+1));
		check(root.isAbsolute(), "Fixture paths must be absolute");
		if(key.equals("prepare")){
			check(!Files.exists(root), "Do not overwrite prior fixture inputs");
			Files.createDirectory(root);
			final Method prepare=FamilyHeuristicScoreTest.class.getDeclaredMethod("prepare", Path.class);
			prepare.setAccessible(true);
			final Path config=(Path)prepare.invoke(null, root);
			check(Files.isRegularFile(config), "Public fixture producer must publish its classifier");
			System.out.println("PUBLIC_NUMERIC_API_INPUTS_PASS");
			return;
		}
		check(key.equals("in"), "Unknown consumer option: "+key);
		staticScores();
		compactCallback();
		final FamilyScoringPackage pack=new FamilyScoringPackage(root.resolve("package/classifier.config"));
		final FamilyTailCascade.LoadedClassifier base=pack.loadWithOverrides(1, 50, 5);
		final Path medians=root.resolve("ranked_medians.tsv"), hydro=root.resolve("family_hydro.tsv");
		final FamilyHeuristicRanking ranking=new FamilyHeuristicRanking(base, medians, pin(medians), 100, 149,
			"pivotcompare", hydro, pin(hydro));
		final int minimum=ranking.minimumHits();
		check(minimum==5, "Public minimumHits descriptor and integer value must remain intact");
		final FamilyHeuristicScore score=new FamilyHeuristicScore(base, medians, pin(medians), hydro, pin(hydro),
			100, 149, "hitfourth_h020_c150");
		equal(score.score(100, 0, 7, .5, 1.8), 7+.75+.2);
		reject(()->score.score(100, 0, 1025, .5, 1.8));
		check(INVERSE!=null && PREPARED!=null, "Public method references must link their original integer descriptors");
		final FamilyReference[] empty=new FamilyReference[0];
		final FamilyCalibrationUpdates first=new FamilyCalibrationUpdates(empty, 5, 1025, 30f, 0f);
		final FamilyCalibrationUpdates second=new FamilyCalibrationUpdates(empty, 5, 1025, 30f, 0f, FamilyAlignmentMetric.LEGACY);
		check(first!=second, "Both public constructor descriptors create their own accumulator");
		reject(()->new FamilyCalibrationUpdates(empty, 5, 1025, 29f, 0f));
		reject(()->first.observeAtMargin(0, 2, 6, 40f, 1f, FamilyAlignmentMetric.State.MEASURED, 1));
		pack.verify();
		ranking.verify();
		score.verify();
		System.out.println("PUBLIC_NUMERIC_API_CONSUMER_PASS checks="+checks);
	}

	/** Checks the integer overloads at the 1,024-hit limit and exercises their overflow rejections. */
	private static void staticScores(){
		for(int arm=0; arm<20; arm++){
			for(int hits:new int[]{1, 7, 1024}){
				final double expected=oracle(arm, hits, .5, 100, 200, .75);
				equal(FamilyHeuristicRanking.score(arm, hits, .5, 100, 200, .75), expected);
				if(arm<8){equal(FamilyHeuristicRanking.score(arm, hits, .5, 100, 200), expected);}
			}
		}
		equal(FamilyTailCascade.combinedRankingScore(1024, .5), 1024.5);
		equal(FamilyInverseRarityScore.rarityRatio(7, 14), 2);
		equal(FamilyInverseRarityScore.scorePrepared(1.25, .5, 7, 10, .7, .4, .6),
			(1.25*7+.5*10)*.7+1.5*.4+.2*.6);
		reject(()->FamilyHeuristicRanking.score(6, 1025, .5, 100, 200));
		reject(()->FamilyHeuristicRanking.score(16, 1025, .5, 100, 200, .5));
		reject(()->FamilyInverseRarityScore.rarityRatio(1025, 10));
		reject(()->FamilyInverseRarityScore.scorePrepared(1, 0, 1025, 10, 1, .5, .5));
		boolean rejected=false;
		try{FamilyTailCascade.combinedRankingScore(1025, .5);}catch(AssertionError expected){rejected=true;}
		check(rejected, "The public integer summed-score assertion keeps its1024 register bound");
	}

	/** Both the direct interface call and codec dispatch use a public-compiled v1 sink. */
	private static void compactCallback(){
		final FamilyCompactCodec.Record input=compactRecord();
		final LegacySink sink=new LegacySink();
		final FamilyCompactCodec.RecordSink<FamilyCompactCodec.Record> api=sink;
		final FamilyCompactCodec.Record direct=api.live(input.familyId, input.rank, input.stableId,
			input.members, input.residues, input.validWords, input.cosineLower, input.identityLower, input.blosumLower,
			input.cosineAccept, input.identityUpper, input.blosumFinal, input.scalarMask, input.alignmentCalibration,
			input.scalarBounds, input.lengthMedian, input.kdMean, input.measured, input.meanGc, input.sampleSd,
			input.consensusRaw, input.ddl, input.monomers);
		check(direct.familyId.equals("compat") && sink.calls==1, "Original RecordSink.live descriptor must dispatch");
		final byte[][] lines=lines(FamilyCompactCodec.appendRecord(input, new ByteBuilder()).toBytes());
		final FamilyCompactCodec.Record decoded=FamilyCompactCodec.parseRecord(lines, 0, new LineParser1('\t'), api);
		check(sink.calls==2 && decoded.rank==2 && decoded.stableId==3 && decoded.members==1 &&
			decoded.residues==60 && decoded.validWords==56, "Codec must call the old sink once with retained metadata");
		equal(decoded.identityLower, 30);equal(decoded.identityUpper, 40);equal(decoded.cosineAccept, 1);
		equal(decoded.lengthMedian, 60);equal(decoded.kdMean, .5);equal(decoded.meanGc, .5);
		check(decoded.scalarMask==0 && decoded.alignmentCalibration==FamilyCompactCodec.AlignmentCalibration.ENABLED &&
			decoded.measured==1 && decoded.sampleSd==0, "Legacy callback must retain scalar and calibration metadata");
		check(Arrays.equals(input.consensusRaw, decoded.consensusRaw) && Arrays.equals(input.ddl, decoded.ddl) &&
			Arrays.equals(input.monomers, decoded.monomers) && Arrays.equals(input.scalarBounds, decoded.scalarBounds),
			"Legacy callback payload contents changed");
		check(input.consensusRaw!=decoded.consensusRaw && input.ddl!=decoded.ddl && input.monomers!=decoded.monomers,
			"Decoded payload arrays must be independent of the original record");
	}

	/** Builds the legacy record shared by the callback and fractional codec tests. */
	public static FamilyCompactCodec.Record compactRecord(){
		final char[] ddl=new char[FamilyCompactCodec.DDL_WIDTH];
		ddl[ddl.length-1]=65535;
		final float[] monomers=new float[FamilyCompactCodec.MONOMER_WIDTH];
		monomers[0]=1;
		return new FamilyCompactCodec.Record("compat", 2, 3, 1, 60, 56, 0, 30, 0, 1, 40, 1, 0,
			FamilyCompactCodec.AlignmentCalibration.ENABLED, new double[10], 60, .5, 1, .5, 0,
			new byte[]{'A'}, ddl, monomers);
	}

	/** Split the ten physical rows without retaining the mutable output builder. */
	public static byte[][] lines(byte[] bytes){
		final byte[][] result=new byte[FamilyCompactCodec.LINES_PER_RECORD][];
		int start=0, next=0;
		for(int i=0; i<bytes.length; i++){
			if(bytes[i]=='\n'){
				check(next<result.length, "Unexpected extra compact row");
				result[next++]=Arrays.copyOfRange(bytes, start, i);start=i+1;
			}
		}
		check(next==result.length && start==bytes.length, "Compact fixture requires ten terminated rows");
		return result;
	}

	/** Compiles against the original interface, with no reference to new cosine-state APIs. */
	public static final class LegacySink implements FamilyCompactCodec.RecordSink<FamilyCompactCodec.Record>{
		@Override public FamilyCompactCodec.Record empty(String id, int rank, int stableId){
			return new FamilyCompactCodec.Record(id, rank, stableId, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
				FamilyCompactCodec.AlignmentCalibration.UNAVAILABLE, new double[10], 0, 0, 0, 0, 0,
				new byte[0], new char[FamilyCompactCodec.DDL_WIDTH], new float[FamilyCompactCodec.MONOMER_WIDTH]);
		}
		@Override public FamilyCompactCodec.Record live(String id, int rank, int stableId, long members, long residues, long words,
				float cosineLower, float identityLower, float blosumLower, float cosineAccept, float identityUpper, float blosumFinal,
				int scalarMask, FamilyCompactCodec.AlignmentCalibration alignment, double[] bounds,
				double median, double kd, long measured, double gc, double sd, byte[] sequence, char[] ddl, float[] monomers){
			calls++;
			return new FamilyCompactCodec.Record(id, rank, stableId, members, residues, words, cosineLower, identityLower,
				blosumLower, cosineAccept, identityUpper, blosumFinal, scalarMask, alignment, bounds, median, kd, measured, gc, sd,
				sequence, ddl, monomers);
		}
		public int calls;
	}

	/** Literal established formulas, independent of calls to the production scorers. */
	public static double oracle(int arm, double hits, double cosine, int length, double median, double hydro){
		final double ratio=Math.min(length, median)/Math.max(length, median);
		final double fourth=Math.sqrt(Math.sqrt(ratio));
		switch(arm){
			case 0:return (hits+cosine)*ratio;
			case 1:return hits*ratio+cosine;
			case 2:return (hits+cosine)*Math.sqrt(ratio);
			case 3:return hits*Math.sqrt(ratio)+cosine;
			case 4:return hits;
			case 5:return hits+cosine;
			case 6:return hits*fourth+cosine;
			case 7:return (hits+cosine)*fourth;
			default:
				if(arm<15){return hits*fourth+cosine+new double[]{.05, .1, .2, .4, .8, 1.6, 3.2}[arm-8]*hydro;}
				return hits*fourth+new double[]{.5, 1.5, 2, 1.25, 1.5}[arm-15]*cosine+
					new double[]{.2, .2, .2, .1, .1}[arm-15]*hydro;
		}
	}
	public static String pin(Path path){return DigestSuffix.file(path.toString());}
	/** Compares raw IEEE 754 bits so a change in rounding or the sign of zero fails the test. */
	public static void equal(double actual, double expected){
		check(Double.doubleToRawLongBits(actual)==Double.doubleToRawLongBits(expected),
			"Score operation order changed: "+actual+" versus "+expected);
	}
	public static void reject(Action action){
		boolean rejected=false;
		try{action.run();}catch(IllegalArgumentException expected){rejected=true;}
		check(rejected, "Expected the original invalid-input rejection");
	}
	public static void check(boolean valid, String why){checks++;if(!valid){throw new AssertionError(why);}}
	public interface Action{void run();}

	// The int hit-count parameters bind each method reference to its legacy descriptor at compile time.
	private interface InverseCall{double score(FamilyInverseRarityScore scorer, int length, int ordinal, int hits, double rarity, double cosine, double mean);}
	private interface PreparedCall{double score(FamilyInverseRarityScore scorer, int hits, double rarity, double length, double cosine, double similarity, double median);}
	private static final InverseCall INVERSE=FamilyInverseRarityScore::score;
	private static final PreparedCall PREPARED=FamilyInverseRarityScore::scorePrepared;
	private static int checks;
}
