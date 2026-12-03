package test.jgi;

import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

import assemble.Tadpole;
import jgi.BBMerge;
import kmer.KmerTableSet;

/**
 * Checks configured ownership and budgeting in BBMerge's embedded Tadpole.
 * Run standalone with assertions enabled. This helper does not restore shared
 * settings changed by construction.
 * Exercises five constructor configurations without calling BBMerge processing.
 * Cases cover k=31 with neither cleaner, shave only, or rinse only, and k=93
 * with neither cleaner or shave only.
 * Assertions check ownership in every case and the configured bytes-per-key
 * estimate only for k=31; these checks do not measure heap use.
 * @author Brian Bushnell, Fischl
 */
public final class BBMergeTableMemoryTest{

	/**
	 * Runs the five fixed cases using a temporary paired FASTQ and prints a success
	 * marker after they return, before the finally block attempts to delete the fixture.
	 * @param args Launcher arguments; asserted non-null and otherwise unused
	 * @throws Exception if fixture I/O, construction, or reflective inspection fails
	 * @throws AssertionError if an asserted expectation fails
	 */
	public static void main(String[] args) throws Exception{
		assert(args!=null) : "The test launcher must supply an argument array.";
		final Path input=Files.createTempFile("bbmerge-memory-", ".fq");
		try{
			Files.write(input, "@read/1\nACGT\n+\nIIII\n@read/2\nACGT\n+\nIIII\n".getBytes(StandardCharsets.US_ASCII));
			check(input, 31, false, false);
			check(input, 31, true, false);
			check(input, 31, false, true);
			check(input, 93, false, false);
			check(input, 93, true, false);
			System.out.println("BBMERGE_TABLE_MEMORY_TEST_PASS cases=5");
		}finally{
			Files.delete(input);
		}
	}

	/**
	 * Checks the real constructed table owner; reflection avoids a product-only test API.
	 * Ownership must match {@code shave || rinse}. For k=31, the configured estimate
	 * must be 13 bytes per key without ownership or 17 with ownership.
	 * @param input Existing FASTQ fixture
	 * @param k Requested k-mer length; the caller uses 31 or 93
	 * @param shave Value passed to BBMerge's shave option
	 * @param rinse Value passed to BBMerge's rinse option
	 * @throws Exception if construction or reflective inspection fails
	 * @throws AssertionError if the input or configured expectations fail their checks
	 */
	private static void check(final Path input, final int k, final boolean shave,
			final boolean rinse) throws Exception{
		assert(Files.isRegularFile(input)) : "BBMerge constructor requires the generated FASTQ fixture.";
		final BBMerge merge=new BBMerge(new String[]{"in="+input, "out=null", "t=1",
				"net=null", "kfilter=1", "k="+k, "shave="+shave, "rinse="+rinse});
		final Field embedded=BBMerge.class.getDeclaredField("tadpole");
		embedded.setAccessible(true);
		final Tadpole tadpole=(Tadpole)embedded.get(merge);
		final boolean expected=shave || rinse;
		assert(tadpole!=null && tadpole.useOwnership==expected) :
				"BBMerge only allocates ownership during Shaver cleaning; k="+k+
				", shave="+shave+", rinse="+rinse;
		if(k==31){
			final Field bytes=KmerTableSet.class.getDeclaredField("bytesPerKmer");
			bytes.setAccessible(true);
			final int actual=bytes.getInt(tadpole.tables());
			assert(actual==(expected ? 17 : 13)) :
					"Tadpole1 budgets12 key/count bytes,1 existing contig allowance and4 only for ownership; actual="+actual;
		}
	}
}
