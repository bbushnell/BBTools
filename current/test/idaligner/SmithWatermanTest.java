package test.idaligner;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;

import idaligner.SmithWaterman;

/** Checks local identity and reference bounds using a full score matrix and traceback. */
public final class SmithWatermanTest {

	public static void main(String[] args){
		checkExample("TTAAA", "GGAAA", 1f, 2, 4);
		checkExample("AAA", "TTAAATT", 1f, 2, 4);
		checkExample("AA", "AATTAA", 1f, 0, 1);
		checkExample("AANAA", "AACAA", 0.9f, 0, 4);
		checkExample("AAACAAA", "AAAAAA", 6/7f, 0, 5);
		checkExample("AAAAAA", "AAACAAA", 6/7f, 0, 6);
		checkExample("AAA", "TTT", 0f, 0, -1);
		checkExample("", "A", 0f, 0, -1);
		checkExample("A", "", 0f, 0, -1);

		final int[] pos=new int[2];
		float id=SmithWaterman.alignStatic(ascii("AAA"), ascii("TGGAAATT"), pos, 1, 6);
		if(id!=1f || pos[0]!=3 || pos[1]!=5){throw new AssertionError("Window: "+Arrays.toString(pos));}
		if(SmithWaterman.alignStatic(ascii("TTAAATT"), ascii("AAA"), null)!=1f){
			throw new AssertionError("Score-only alignment with swapped inputs");
		}

		ArrayList<byte[]> words=new ArrayList<>();
		words.add(new byte[0]);
		for(int i=0; words.get(i).length<4; i++){
			byte[] prefix=words.get(i);
			for(byte base : ascii("ACN")){
				byte[] next=Arrays.copyOf(prefix, prefix.length+1);
				next[prefix.length]=base;
				words.add(next);
			}
		}
		for(byte[] query : words){
			for(byte[] ref : words){checkAgainstTraceback(query, ref);}
		}
		Random random=new Random(11309);
		for(int i=0; i<2000; i++){
			byte[] query=randomBases(random, 6+random.nextInt(13));
			byte[] ref=randomBases(random, 5+random.nextInt(17));
			checkAgainstTraceback(query, ref);
		}
		System.out.println("Passed "+(words.size()*words.size()+2000)+" local traceback comparisons and the named fixtures.");
	}

	private static byte[] ascii(String s){return s.getBytes(StandardCharsets.US_ASCII);}

	private static byte[] randomBases(Random random, int length){
		byte[] bases=new byte[length];
		for(int i=0; i<length; i++){bases[i]=(byte)"ACGTN".charAt(random.nextInt(5));}
		return bases;
	}

	private static void checkExample(String query, String ref, float expected, int start, int stop){
		int[] pos=new int[2];
		float id=SmithWaterman.alignStatic(ascii(query), ascii(ref), pos);
		if(id!=expected || pos[0]!=start || pos[1]!=stop){
			throw new AssertionError(query+" vs "+ref+": "+id+" "+Arrays.toString(pos));
		}
	}

	private static int weight(byte a, byte b){
		if(a=='N' || b=='N'){return 0;}
		return a==b ? 1 : -1;
	}

	private static void checkAgainstTraceback(byte[] query, byte[] ref){
		int[][] scores=new int[query.length+1][ref.length+1];
		int best=0;
		for(int i=1; i<=query.length; i++){
			for(int j=1; j<=ref.length; j++){
				int diagonal=scores[i-1][j-1]+weight(query[i-1], ref[j-1]);
				int gap=Math.max(scores[i-1][j], scores[i][j-1])-1;
				scores[i][j]=Math.max(0, Math.max(diagonal, gap));
				best=Math.max(best, scores[i][j]);
			}
		}

		int[] pos=new int[2];
		float id=SmithWaterman.alignStatic(query, ref, pos);
		int end=pos[1]+1;
		if(best==0 && id==0f && pos[0]==0 && end==0){return;}
		if(best>0 && end>0 && end<=ref.length){
			for(int i=1; i<=query.length; i++){
				if(scores[i][end]==best && matchesPath(scores, query, ref, i, end, pos[0], 0, 0, id)){return;}
			}
		}
		throw new AssertionError(new String(query, StandardCharsets.US_ASCII)+" vs "+new String(ref, StandardCharsets.US_ASCII)
				+": best score "+best+", reported "+id+" "+Arrays.toString(pos));
	}

	/** Any optimal traceback can resolve a tie. Count identity directly along each candidate path. */
	private static boolean matchesPath(int[][] scores, byte[] query, byte[] ref, int i, int j,
			int start, int columns, int twiceMatches, float id){
		int score=scores[i][j];
		if(score==0){return j==start && twiceMatches/(2f*columns)==id;}
		int w=weight(query[i-1], ref[j-1]);
		if(scores[i-1][j-1]+w==score &&
				matchesPath(scores, query, ref, i-1, j-1, start, columns+1, twiceMatches+1+w, id)){return true;}
		if(scores[i-1][j]-1==score &&
				matchesPath(scores, query, ref, i-1, j, start, columns+1, twiceMatches, id)){return true;}
		return scores[i][j-1]-1==score && matchesPath(scores, query, ref, i, j-1, start, columns+1, twiceMatches, id);
	}
}
