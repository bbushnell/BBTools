package test.ddl;

import ddl.ProteinKmerFrequency;

/** Count options must fit after suffix multiplication and before narrowing to an integer. */
public final class ProteinKmerFrequencyOptionsTest {
	public static void main(String[] args){
		accept("4","1","2147483647","1");
		accept(".004K",".1d","2.5k","0.03c");
		accept("9223372036854775807","1","2G","3.2m");
		accept("inf","1","1K","1");
		reject("top","4294967297");
		reject("minaa","4294967297");
		reject("maxaa","4294967302");
		reject("top","214748364.9d");
		reject("expected","1844674407370955162d");
		reject("expected","-1844674407370955161d");
		reject("expected","10.0e");
		reject("expected","9223372036854775808");
		reject("top","inf");
		reject("maxaa","");
		System.out.println("Protein census count-option checks passed");
	}

	private static void reject(String key,String value){
		try{
			accept(key.equals("expected") ? value : "4",key.equals("minaa") ? value : "1",
				key.equals("maxaa") ? value : "20",key.equals("top") ? value : "1");
			throw new AssertionError("Accepted "+key+"="+value);
		}catch(IllegalArgumentException e){
			if(!e.getMessage().contains(key)){throw e;}
		}
	}

	private static void accept(String expected,String min,String max,String top){
		new ProteinKmerFrequency(new String[]{"in=fixture.faa","out=unused","expected="+expected,"minaa="+min,
			"maxaa="+max,"top="+top,"population=real","insha80=unmeasured","k=5"});
	}
}
