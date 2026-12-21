package ddl;

/**
 * Guards FindSSU/SSUServer's shared DDL seed-hit default.
 *
 * @author Yelan
 */
public class SSUMinHitsDefaultsTest {

	public static void main(String[] args){
		check("FindSSU default", 5, SSUCompare.DEFAULT_MIN_HITS);
		check("SSUServer default", 5, new SSUServer(new String[0]).minHits());
		check("SSUServer minhits=8", 8, new SSUServer(new String[] {"minhits=8"}).minHits());
		check("SSUServer minhits=5", 5, new SSUServer(new String[] {"minhits=5"}).minHits());
		System.err.println("SSUMinHitsDefaultsTest passed.");
	}

	private static void check(String setting, int expected, int actual){
		if(actual!=expected){throw new AssertionError(setting+" expected "+expected+", got "+actual);}
	}
}
