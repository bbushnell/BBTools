package test.ddl;

import ddl.ProteinKmerGeometry;
import dna.AminoAcid;

/** Checks positional dimer keys against base-N arithmetic before narrowing to int. */
public final class ProteinDimerWordTest {
	public static void main(String[] args){
		// Group number is the ordered pair's zero-based ordinal modulo the group count.
		final ProteinKmerGeometry small=ProteinKmerGeometry.dimers(4, "1,3", groups(11));
		if(small.denseDimerKeySpace()!=121){throw new AssertionError("Unexpected dense space");}
		for(int left=0; left<400; left++){
			for(int right=0; right<400; right++){
				long raw=((long)rawPair(left)<<10)|rawPair(right);
				int a=left%11, b=right%11;
				if(small.denseDimerWord(raw)!=11*a+b || small.word(raw)!=16*a+b){
					throw new AssertionError("Incorrect projection at "+left+", "+right);
				}
			}
		}

		final ProteinKmerGeometry wide=ProteinKmerGeometry.dimers(6, "1,2,3,4,5", groups(400));
		if(wide.denseDimerWord(0)!=0){throw new AssertionError("Zero is representable");}
		long maxRaw=0;
		for(int i=0; i<6; i++){maxRaw=(maxRaw<<5)|19;}
		long expected=0, bitPacked=0;
		for(int i=0; i<5; i++){expected=expected*400+399; bitPacked=(bitPacked<<9)|399;}
		if(wide.word(maxRaw)!=bitPacked){throw new AssertionError("Wide-word encoding lost bits");}
		try{
			int truncated=wide.denseDimerWord(maxRaw);
			throw new AssertionError("Returned "+truncated+" for an unrepresentable dense key of "+expected);
		}catch(IllegalArgumentException correct){
			if(!correct.getMessage().contains("int capacity")){throw correct;}
		}
	}

	private static int rawPair(int ordinal){return ((ordinal/20)<<5)|(ordinal%20);}

	private static String groups(int count){
		StringBuilder text=new StringBuilder();
		for(int i=0; i<count; i++){
			if(i>0){text.append('/');}
			for(int pair=i; pair<400; pair+=count){
				if(pair!=i){text.append(',');}
				text.append((char)AminoAcid.numberToAcid[pair/20]);
				text.append((char)AminoAcid.numberToAcid[pair%20]);
			}
		}
		return text.toString();
	}
}
