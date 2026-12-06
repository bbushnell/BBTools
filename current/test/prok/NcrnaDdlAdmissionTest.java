package test.prok;

import java.util.Arrays;
import java.nio.charset.StandardCharsets;

import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.NcrnaDdlAdmission;
import prok.NcrnaDdlInterleave;
import prok.NcrnaDdlProfileResource;
import prok.NcrnaDdlLayoutVotes;
import prok.NcrnaDdlShortlist;
import prok.BuildNcrnaDdlLayoutCounts;

/** Literal in-place admission, reused membership and serving-order boundaries.
 * No resource, genome, caller or alignment is loaded.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaDdlAdmissionTest{

	public static void main(final String[] args){
		final PreParser pp=new PreParser(args, NcrnaDdlAdmissionTest.class, false);
		final Parser parser=new Parser();
		for(final String arg:pp.args){
			final String[] split=Parse.splitOnFirst(arg, '=');
			final String a=split[0].toLowerCase(java.util.Locale.ROOT);
			final String b=split.length>1 ? split[1] : null;
			if(!parser.parse(arg, a, b)){throw new IllegalArgumentException("Unknown parameter "+arg);}
		}
		membershipAndOrder();
		boundaryAndErrors();
		changingCutoffs();
		relativeCutoffs();
		consensusOnly();
		System.err.println("NCRNA_DDL_ADMISSION_FIXTURES_PASS");
	}

	private static void membershipAndOrder(){
		final NcrnaDdlAdmission admission=new NcrnaDdlAdmission(6, 7, 8);
		final NcrnaDdlInterleave order=new NcrnaDdlInterleave(6);
		final int[] eligible=new int[6];
		eligible[0]=1;
		eligible[1]=5;
		final float[] scores={8, 3, 4, 2, 5, 1}, consensus={0, 3, 4, 7, 8, 0};
		int size=admission.select(scores, consensus, eligible, 2);
		check(size==5 && Arrays.equals(Arrays.copyOf(eligible, size), new int[]{0, 1, 3, 4, 5}),
			"New earlier IDs must not overwrite unread native IDs, and a below-cutoff native member stays eligible");
		check(Arrays.equals(scores, new float[]{8, 3, 4, 7, 8, 1}),
			"Model2's four-plus-four is max4, not sum8; the actual ranking vector must receive the same maximum used for admission");
		order.buildEligibleCaller(scores, eligible, size, 3);
		check(order.size()==3 && order.modelAt(0)==0 && order.modelAt(1)==4 && order.modelAt(2)==3,
			"The unchanged serving order applies maximum-score/original-ID ties and the original cap after admission");

		eligible[0]=2;
		final float[] second={0, 0, 6, 0, 0, 1};
		size=admission.select(second, new float[]{0, 0, 0, 0, 0, 7}, eligible, 1);
		check(size==2 && eligible[0]==2 && eligible[1]==5,
			"Membership scratch must forget old native IDs, retaining this query's below-cutoff native member and exact-cutoff addition");
		order.buildEligibleCaller(second, eligible, size, 3);
		check(order.size()==2 && order.modelAt(0)==5 && order.modelAt(1)==2,
			"Only the current live prefix may reach verification, never stale buffer capacity");

		size=admission.select(new float[6], new float[6], eligible, 0);
		order.buildEligibleCaller(new float[6], eligible, size, 3);
		check(size==0 && order.size()==0, "No native membership and no DDL support cannot reuse an old candidate");
		eligible[0]=0;
		size=admission.select(new float[6], new float[6], eligible, 1);
		check(size==1 && eligible[0]==0, "OR admission must preserve even a zero-DDL native fallback");
	}

	private static void boundaryAndErrors(){
		final NcrnaDdlAdmission admission=new NcrnaDdlAdmission(2, 1024, 1024);
		final int[] eligible=new int[2];
		check(admission.select(new float[]{1024, 1023}, new float[]{0, 1023}, eligible, 0)==1 && eligible[0]==0,
			"The inclusive threshold uses raw hits up to the actual profile-bin maximum");
		reject(()->new NcrnaDdlAdmission(0, 7, 8));
		reject(()->new NcrnaDdlAdmission(6, 0, 8));
		reject(()->new NcrnaDdlAdmission(6, 9, 8));
	}

	/** Calibration traverses both directions without retaining old membership or accepting invalid changes. */
	private static void changingCutoffs(){
		final NcrnaDdlAdmission admission=new NcrnaDdlAdmission(3, 2, 256);
		final float[] scores={1, 2, 3};
		final int[] eligible=new int[3];
		check(admission.select(scores, eligible)==2 && eligible[0]==1 && eligible[1]==2,
			"The initial inclusive cutoff must retain the two qualifying model IDs");
		admission.setMinimumHits(3);
		check(admission.select(scores, eligible)==1 && eligible[0]==2,
			"Raising the cutoff must remove the preceding lower-scoring membership");
		admission.setMinimumHits(1);
		check(admission.select(scores, eligible)==3 && eligible[0]==0 && eligible[2]==2,
			"Lowering the cutoff must restore earlier IDs in ascending admission order");
		reject(()->admission.setMinimumHits(0));
		reject(()->admission.setMinimumHits(257));
		check(admission.select(scores, eligible)==3, "An invalid policy must leave the last valid threshold unchanged");
		admission.setMinimumHits(256);
		check(admission.select(scores, eligible)==0, "A tight valid cutoff must clear the live membership prefix");
	}

	/** Literal inclusivity, absolute-floor dominance, zero/off and independent windows. */
	private static void relativeCutoffs(){
		final NcrnaDdlAdmission admission=new NcrnaDdlAdmission(5, 1, 512);
		final float[] scores={10, 7, 6, 1, 0};
		final int[] eligible=new int[5];
		admission.setTopFraction(.7f);
		check(admission.select(scores, eligible)==2 && eligible[0]==0 && eligible[1]==1,
			"Seven hits exactly meets70percent of this window's ten-hit best model");
		admission.setTopFraction(.75f);
		check(admission.select(scores, eligible)==1 && eligible[0]==0,
			"An integer score must meet the real relative threshold, not a rounded-down hit count");
		admission.setTopFraction(.5f);
		admission.setMinimumHits(8);
		check(admission.select(scores, eligible)==1 && eligible[0]==0,
			"The absolute floor remains binding when it exceeds the relative cutoff");
		admission.setMinimumHits(1);
		check(admission.select(new float[]{4, 2, 1, 0, 0}, eligible)==2 && eligible[1]==1,
			"A new window recomputes its own best count rather than retaining the preceding ten-hit maximum");
		admission.setTopFraction(1);
		check(admission.select(new float[]{5, 5, 4, 1, 0}, eligible)==2 && eligible[0]==0 && eligible[1]==1,
			"A fraction of one keeps every best-score tie in original model order");
		admission.setTopFraction(0);
		check(admission.select(scores, eligible)==4 && eligible[0]==0 && eligible[3]==3,
			"Zero restores the exact absolute-only membership, including lower positive scores");
		for(final float invalid:new float[]{-.1f, 1.1f, Float.NaN, Float.POSITIVE_INFINITY}){
			reject(()->admission.setTopFraction(invalid));
		}
		check(admission.select(scores, eligible)==4, "Invalid fractions cannot mutate the last valid off policy");
		admission.setTopFraction(.9f);
		check(admission.select(new float[5], eligible)==0,
			"A zero best score never bypasses the positive absolute admission floor");
		reject(()->admission.select(new float[5], new float[5], eligible, 0));
	}

	/** An independent full-span word loop catches masking before ambiguity checks. */
	private static void consensusOnly(){
		final String[] names={"first", "same", "ambiguous", "empty"};
		final byte[][] sequences={bytes("acgttgcagtcgatcgacgttgcagtcgatcg"),
			bytes("acgttgcagtcgatcgacgttgcagtcgatcg"), bytes("ACGTANCGTAACGTRYACGT"), bytes("NNNNNNNNNNNN")};
		for(final int bins:new int[]{256, 512, 1024, 2048}){
			final NcrnaDdlProfileResource resource=NcrnaDdlProfileResource.fromConsensus("tmrna", names, sequences, bins);
			check(resource.consensusOnly() && !resource.consensus() && !resource.consensusReplaced(),
				"Direct consensus has one index without an additive or member-replacement score");
			final char[][] expected=new char[sequences.length][];
			for(int model=0; model<sequences.length; model++){
				expected[model]=literalKeys(sequences[model], bins);
				final NcrnaDdlLayoutVotes votes=new NcrnaDdlLayoutVotes(bins);
				votes.add(expected[model]);
				check(Arrays.equals(expected[model], votes.finish().keys), "One consensus voter must retain its own nonempty maxima");
				for(int bin=0; bin<bins; bin++){
					check(resource.key(model, bin)==expected[model][bin], "Reference keys must match strict forward words with only position6of10 masked");
				}
			}
			final float[] scores=new float[sequences.length];
			resource.newScorer().score(sequences[0], scores);
			int occupied=0;
			for(final char key:expected[0]){if(key!=0){occupied++;}}
			check(scores[0]==occupied && scores[1]==occupied && scores[3]==0,
				"A self score counts equal nonzero bins once; duplicate models tie and empty bins never match");
			final NcrnaDdlShortlist shortlist=new NcrnaDdlShortlist(resource, 1);
			shortlist.configureFamilyDdlOnly(occupied);
			shortlist.build(sequences[0], null);
			check(shortlist.size()==1 && shortlist.modelAt(0)==0 && shortlist.score(0)==occupied,
				"Single-index inclusive admission retains the native finite cap and original-ID tie order");
			shortlist.setFamilyDdlPolicy(occupied, 3);
			shortlist.build(sequences[0], null);
			check(shortlist.size()>=2 && shortlist.modelAt(0)==0 && shortlist.modelAt(1)==1,
				"Expanding a finite cap must grow its reusable proposal buffer and retain tied original IDs");
			shortlist.setFamilyDdlPolicy(bins, 1);
			shortlist.build(sequences[0], null);
			check(shortlist.size()==0, "A threshold above this query's occupied bins must clear the expanded shortlist");
			shortlist.setFamilyDdlPolicy(occupied, 1);
			shortlist.build(sequences[0], null);
			check(shortlist.size()==1 && shortlist.modelAt(0)==0,
				"Restoring cutoff and cap must reproduce the original first model without rebuilding profiles");
			shortlist.build(sequences[3], null);
			check(shortlist.size()==0, "An unsupported query must not reuse the preceding emitted prefix");
		}
	}

	private static char[] literalKeys(final byte[] sequence, final int bins){
		final char[] keys=new char[bins];
		for(final int span:new int[]{8, 10}){
			for(int start=0; start+span<=sequence.length; start++){
				long word=0;
				boolean valid=true;
				for(int offset=0; offset<span; offset++){
					final int base=sequence[start+offset]|32;
					final int code=base=='a' ? 0 : base=='c' ? 1 : base=='t' ? 2 : base=='g' ? 3 : -1;
					if(code<0){valid=false; break;}
					word=(word<<2)|code;
				}
				if(!valid){continue;}
				if(span==10){word&=~(3L<<8);}//Sixth base from the left, in the original ten-base span.
				final boolean shortWord=span==8;
				final long tagged=word|BuildNcrnaDdlLayoutCounts.wordTag(span, shortWord, true);
				final long hash=shared.Tools.hash64shift(tagged^12345);
				final int part=BuildNcrnaDdlLayoutCounts.partitionFor(hash, bins, 2, shortWord);
				final int bin=((int)hash&((bins-1)>>>2))|(part<<(Integer.numberOfTrailingZeros(bins)-2));
				final int key=cardinality.DynamicDemiLog.encodeKey(hash, 4, 12);
				if(key>keys[bin]){keys[bin]=(char)key;}
			}
		}
		return keys;
	}
	private static byte[] bytes(final String sequence){return sequence.getBytes(StandardCharsets.US_ASCII);}
	private static void reject(final Runnable action){
		boolean rejected=false;
		try{action.run();}
		catch(final IllegalArgumentException expected){rejected=true;}
		check(rejected, "Invalid model axes and cutoffs must fail before any worker can start");
	}
	private static void check(final boolean condition, final String reason){
		if(!condition){throw new AssertionError(reason);}
	}
}
