package test.prot;

import java.nio.file.Path;
import java.nio.file.Paths;

import parse.LineParser1;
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

/** Exercises fractional overloads alongside the retained public integer consumer.
 * @author Brian Bushnell, Ayaka
 */
public final class FamilyNumericApiFractionalTest{

	/** Reads the public fixture package and exercises the overloads that accept fractional hit counts. */
	public static void main(String[] args)throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		check(assertions, "Fractional qualification requires assertions");
		check(args.length==1 && args[0].startsWith("in="), "Use in=public_fixture_directory");
		final Path root=Paths.get(args[0].substring(3));
		check(root.isAbsolute(), "Fixture input must be absolute");
		compactStateBridge();
		for(int arm=0; arm<20; arm++){
			for(double hits:new double[]{.5, 7.25, 1024.5, 2048.5}){
				final double expected=PublicNumericApiConsumer.oracle(arm, hits, .5, 100, 200, .75);
				equal(FamilyHeuristicRanking.score(arm, hits, .5, 100, 200, .75), expected);
				if(arm<8){equal(FamilyHeuristicRanking.score(arm, hits, .5, 100, 200), expected);}
			}
		}
		equal(FamilyTailCascade.combinedRankingScore(2048.5, .25), 2048.75);
		equal(FamilyInverseRarityScore.rarityRatio(1024.5, 2049), 2);
		equal(FamilyInverseRarityScore.scorePrepared(1.25, .5, 7.25, 10, .7, .4, .6),
			(1.25*7.25+.5*10)*.7+1.5*.4+.2*.6);
		reject(()->FamilyInverseRarityScore.rarityRatio(2048.5, 10));
		for(double invalid:new double[]{Double.NaN, Double.POSITIVE_INFINITY, -1, 0}){
			reject(()->FamilyHeuristicRanking.score(6, invalid, .5, 100, 200));
			reject(()->FamilyInverseRarityScore.rarityRatio(invalid, 10));
		}
		final FamilyScoringPackage pack=new FamilyScoringPackage(root.resolve("package/classifier.config"));
		// The package accepts half-hit thresholds. The integer accessor must reject a fractional minimum.
		boolean quarterRejected=false;
		try{pack.loadWithOverrides(1, 50, 5.25);}catch(IllegalArgumentException expected){quarterRejected=true;}
		check(quarterRejected, "DDL floors retain their established exact-half domain;5.25 is invalid");
		final FamilyTailCascade.LoadedClassifier base=pack.loadWithOverrides(1, 50, 5.5);
		final Path medians=root.resolve("ranked_medians.tsv"), hydro=root.resolve("family_hydro.tsv");
		final FamilyHeuristicRanking ranking=new FamilyHeuristicRanking(base, medians, pin(medians), 100, 149,
			"pivotcompare", hydro, pin(hydro));
		equal(ranking.minimumWeightedHits(), 5.5);
		reject(()->ranking.minimumHits());
		final FamilyHeuristicScore score=new FamilyHeuristicScore(base, medians, pin(medians), hydro, pin(hydro),
			100, 149, "hitfourth_h020_c150");
		equal(score.score(100, 0, 7.25, .5, 1.8), 7.25+.75+.2);
		equal(score.score(100, 0, 1024.5, .5, 1.8), 1024.5+.75+.2);
		reject(()->score.score(100, 0, 1025, .5, 1.8));
		final FamilyReference[] empty=new FamilyReference[0];
		final FamilyCalibrationUpdates updates=new FamilyCalibrationUpdates(empty, 5.5, 1025, 30f, 0f);
		final FamilyCalibrationUpdates bound=new FamilyCalibrationUpdates(empty, 5.5, 1025, 30f, 0f, FamilyAlignmentMetric.LEGACY);
		check(updates!=bound, "Both fractional constructor descriptors remain distinct allocations");
		reject(()->updates.observeAtMargin(0, 2, 6.25, 40f, 1f, FamilyAlignmentMetric.State.MEASURED, 1));
		pack.verify();
		ranking.verify();
		score.verify();
		System.out.println("FAMILY_NUMERIC_API_FRACTIONAL_PASS");
	}

	/** Explicit v2 state must never disappear through an old v1-only sink.
	 * Checks that each explicit cosine state survives decoding and that the codec rejects both before calling a v1 sink. */
	private static void compactStateBridge(){
		final FamilyCompactCodec.Record v1=PublicNumericApiConsumer.compactRecord();
		final PublicNumericApiConsumer.LegacySink legacy=new PublicNumericApiConsumer.LegacySink();
		final byte[][] enabled=PublicNumericApiConsumer.lines(
			FamilyCompactCodec.appendRecord(v1, new ByteBuilder(), true).toBytes());
		reject(()->FamilyCompactCodec.parseRecord(enabled, 0, new LineParser1('\t'), legacy));
		check(legacy.calls==0, "Reject explicit state before invoking a legacy callback");
		final FamilyCompactCodec.Record unavailable=new FamilyCompactCodec.Record(v1.familyId, v1.rank, v1.stableId,
			v1.members, v1.residues, v1.validWords, v1.cosineLower, v1.identityLower, v1.blosumLower, 0,
			FamilyCompactCodec.CosineCalibration.UNAVAILABLE, v1.identityUpper, v1.blosumFinal, v1.scalarMask,
			v1.alignmentCalibration, v1.scalarBounds, v1.lengthMedian, v1.kdMean, v1.measured, v1.meanGc, v1.sampleSd,
			v1.consensusRaw, v1.ddl, v1.monomers);
		final byte[][] disabled=PublicNumericApiConsumer.lines(
			FamilyCompactCodec.appendRecord(unavailable, new ByteBuilder(), true).toBytes());
		reject(()->FamilyCompactCodec.parseRecord(disabled, 0, new LineParser1('\t'), legacy));
		check(legacy.calls==0, "Unavailable cosine cannot be flattened by a legacy sink");
		final FamilyCompactCodec.Record decoded=FamilyCompactCodec.parseRecord(disabled, 0, new LineParser1('\t'));
		check(decoded.cosineCalibration==FamilyCompactCodec.CosineCalibration.UNAVAILABLE && decoded.cosineAccept==0,
			"The state-aware built-in sink retains unavailable cosine");
		final FamilyCompactCodec.Record enabledDecoded=FamilyCompactCodec.parseRecord(enabled, 0, new LineParser1('\t'));
		check(enabledDecoded.cosineCalibration==FamilyCompactCodec.CosineCalibration.ENABLED,
			"The state-aware built-in sink retains explicit enabled cosine");
	}

	private static String pin(Path path){return PublicNumericApiConsumer.pin(path);}
	private static void equal(double actual, double expected){PublicNumericApiConsumer.equal(actual, expected);}
	private static void check(boolean valid, String why){PublicNumericApiConsumer.check(valid, why);}
	private static void reject(PublicNumericApiConsumer.Action action){PublicNumericApiConsumer.reject(action);}
}
