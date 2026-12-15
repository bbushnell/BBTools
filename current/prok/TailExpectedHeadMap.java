package prok;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;

import dna.Data;
import fileIO.ByteFile;
import parse.LineParser1;
import parse.Parse;
import prot.FamilyMatchInformation;
import shared.Tools;

/**
 * Validated expected HEADS family for each observed exact-100 LONG-TAILS family.
 * The file stores live ordinals for speed and string IDs for staleness checks.
 * A copied table from another package must fail before the observer emits rows.
 * The decimal sidecar has one row per TAILS family and validates stored ordinals
 * against both loaded rosters before lookup.
 *
 * @author Yelan
 */
public final class TailExpectedHeadMap{

	/** Resolves the sidecar using the rosters from the loaded cascades. */
	public static TailExpectedHeadMap read(final String name, final StopTailCascadeSupport tails,
			final HeadStartCascadeSupport heads){
		if(name==null){throw new IllegalArgumentException("TAILS-to-HEADS map requires a path");}
		if(tails==null || heads==null){
			throw new IllegalArgumentException("TAILS-to-HEADS map requires loaded TAILS and HEADS packages");
		}
		return read(Paths.get(resolve(name)), tails.exact100LongFamilyIds(), heads.familyIds());
	}

	/** Reads the complete sidecar and validates its table schema, family IDs, and support counts. */
	public static TailExpectedHeadMap read(final Path path, final String[] tailIds, final String[] headIds){
		require(path!=null && Files.isRegularFile(path), "Missing TAILS-to-HEADS sidecar: "+path);
		require(tailIds!=null && headIds!=null && tailIds.length>0 && headIds.length>0,
			"Expected-family sidecar requires nonempty TAILS and HEADS rosters");
		final Entry[] entries=new Entry[tailIds.length];
		final boolean[] seen=new boolean[tailIds.length];
		int mapped=0, rows=0;
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			byte[] line=input.nextLine();
			while(line!=null && line.length>0 && line[0]=='#'){line=input.nextLine();}
			require(Arrays.equals(line, HEADER), "TAILS-to-HEADS sidecar has the wrong schema: "+path);
			for(line=input.nextLine(); line!=null; line=input.nextLine()){
				if(line.length<1 || line[0]=='#'){continue;}
				lp.set(line);
				require(lp.terms()==10, "TAILS-to-HEADS rows require ten columns in "+path);
				final int tailOrdinal=lp.parseInt(0);
				final String tailId=lp.parseString(1);
				final int headOrdinal=lp.parseInt(2);
				final String headId=lp.parseString(3);
				final int support=lp.parseInt(4);
				final int runnerOrdinal=lp.parseInt(5);
				final String runnerId=lp.parseString(6);
				final int runnerSupport=lp.parseInt(7);
				final int supportGap=lp.parseInt(8);
				final boolean ambiguous=Parse.parseBoolean(lp.parseString(9));
				require(tailOrdinal>=0 && tailOrdinal<tailIds.length && !seen[tailOrdinal] &&
					tailIds[tailOrdinal].equals(tailId), "TAILS sidecar ordinal/id mismatch: "+tailId);
				require(support>=0 && runnerSupport>=0 && support>=runnerSupport &&
					support-runnerSupport==supportGap, "Invalid expected-family support counts for "+tailId);
				require(ambiguous==(support>0 && support==runnerSupport),
					"Invalid expected-family ambiguous flag for "+tailId);
				seen[tailOrdinal]=true; rows++;
				if(support<1){
					require(headOrdinal<0 && ".".equals(headId) && runnerOrdinal<0 &&
						".".equals(runnerId), "Unsupported tails require absent HEADS IDs: "+tailId);
					continue;
				}
				require(headOrdinal>=0 && headOrdinal<headIds.length && headIds[headOrdinal].equals(headId),
					"HEADS sidecar ordinal/id mismatch: "+headId);
				if(runnerSupport>0){
					require(runnerOrdinal>=0 && runnerOrdinal<headIds.length &&
						headIds[runnerOrdinal].equals(runnerId),
						"Runner-up HEADS sidecar ordinal/id mismatch: "+runnerId);
				}else{
					require(runnerOrdinal<0 && ".".equals(runnerId),
						"Zero-support runner must be absent for "+tailId);
				}
				entries[tailOrdinal]=new Entry(tailId, headOrdinal, headId, support, runnerOrdinal,
					runnerSupport, supportGap, ambiguous);
				mapped++;
			}
		}finally{require(!input.close(), "TAILS-to-HEADS sidecar read failed: "+path);}
		require(rows==tailIds.length,
			"TAILS-to-HEADS sidecar row count "+rows+" != live TAILS families "+tailIds.length);
		return new TailExpectedHeadMap(entries, rows, mapped);
	}

	/** Checks for collisions between the sidecar and the proposed output files. */
	public static void protectOutputs(final String name, final String[] outputs){
		if(name==null){return;}
		final ArrayList<String> files=new ArrayList<String>();
		files.add(name);
		if(outputs!=null){for(String output : outputs){if(output!=null){files.add(output);}}}
		Tools.testInputFiles(false, true, name);
		Tools.testForDuplicateFiles(true, files.toArray(new String[files.size()]));
		if(!Tools.testOutputFiles(false, false, false, outputs)){
			throw new IllegalArgumentException("Cannot write one or more output files");
		}
	}

	Entry expected(final prot.FamilyTailCascade.Assignment tail,
			final FamilyMatchInformation.View primaryView){
		return tail==null || !tail.assigned() || primaryView!=FamilyMatchInformation.View.LONG ||
			tail.liveFamilyOrdinal<0 ? null :
			expected(tail.liveFamilyOrdinal, tail.familyId, primaryView);
	}

	/**
	 * Looks up a supported mapping for a family from the LONG view.
	 * @param tailOrdinal Live TAILS ordinal
	 * @param tailId Live TAILS family ID
	 * @param primaryView View of the assigned TAILS family
	 * @return The matching sidecar entry, or {@code null} if the mapping is unavailable
	 */
	public Entry expected(final int tailOrdinal, final String tailId,
			final FamilyMatchInformation.View primaryView){
		if(primaryView!=FamilyMatchInformation.View.LONG || tailOrdinal<0 ||
				tailOrdinal>=entries.length){return null;}
		final Entry entry=entries[tailOrdinal];
		return entry!=null && entry.tailId.equals(tailId) ? entry : null;
	}

	/** Returns the number of validated TAILS rows, including rows with zero support. */
	public int rows(){return rows;}

	/** Returns the number of TAILS rows with a supported HEADS mapping. */
	public int mapped(){return mapped;}

	public static final class Entry{
		Entry(final String tailId_, final int headOrdinal_, final String headId_,
				final int support_, final int runnerOrdinal_, final int runnerSupport_,
				final int supportGap_, final boolean ambiguous_){
			tailId=tailId_; headOrdinal=headOrdinal_; headId=headId_; support=support_;
			runnerOrdinal=runnerOrdinal_; runnerSupport=runnerSupport_;
			supportGap=supportGap_; ambiguous=ambiguous_;
		}
		public final int headOrdinal, support, runnerOrdinal, runnerSupport, supportGap;
		public final String tailId, headId;
		public final boolean ambiguous;
	}

	private TailExpectedHeadMap(final Entry[] entries_, final int rows_, final int mapped_){
		entries=entries_; rows=rows_; mapped=mapped_;
	}

	private static String resolve(final String name){
		final String resolved=Data.findPath(name, false);
		if(resolved==null){throw new IllegalArgumentException("Missing TAILS-to-HEADS sidecar: "+name);}
		return resolved;
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private final Entry[] entries;
	private final int rows, mapped;
	private static final byte[] HEADER=("tail_family_ordinal\ttail_family_id\t"+
		"expected_head_family_ordinal\texpected_head_family_id\tsupport\t"+
		"runner_up_head_family_ordinal\trunner_up_head_family_id\trunner_up_support\t"+
		"support_gap\tambiguous\n").trim().getBytes(StandardCharsets.US_ASCII);
}
