package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;

import fileIO.ByteFile;
import map.IntHashMap;
import parse.LineParser1;

/**
 * Authenticates the full-reference identity/role construction for downstream
 * subnet builders. Legacy calibration metadata is neither required nor invented.
 *
 * Loads the pinned full-reference family tables used by subnet and resource builders.
 * The dense reference rank identifies the same family in every table, including
 * families masked as inputs to the network. The role table records the legacy
 * rank and feature mask and enables every extra family under the full-catalog policy.
 * Consumers can use the sorted enabled ranks to select network inputs while retaining
 * the full dictionary for identity lookups.
 * The receipt and its five tables supply every input this reader requires.
 * Any legacy calibration metadata is exposed only as recorded in the receipt.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCFamilyProjectionTables{

	/**
	 * Checks the receipt and its five sibling artifacts before reading the tables.
	 * Validates identity, role, and count agreement across the tables, then checks
	 * all six digest suffixes again before returning.
	 *
	 * @param result normalized absolute path to the completed projection receipt
	 * @param expectedPin recorded digest suffix of that receipt
	 * @throws IllegalArgumentException if an artifact, receipt, or table row fails validation
	 */
	public MagQCFamilyProjectionTables(final Path result, final String expectedPin){
		receiptPath=absolute(result);
		receiptPin=DigestSuffix.requireSuffix(expectedPin, "projection receipt");
		checkPin(receiptPath, receiptPin);
		metadata=readReceipt(receiptPath);
		equal(metadata, "status", "FULL_CATALOG_FAMILY_PROJECTION_TABLE_COMPLETE");
		equal(metadata, "schema_version", "1");
		equal(metadata, "scope", "full_catalog_tracked_universe");
		equal(metadata, "family_policy", "all_full_reference_families");
		equal(metadata, "legacy_policy", "preserve_exact_legacy_roles_and_masks");
		equal(metadata, "extra_policy", "tracked_enabled_for_all_extras");
		equal(metadata, "familylist_occ_total", "global_P_from_accepted_statistics");
		equal(metadata, "legacy_role_source", "legacy_role_manifest");
		equal(metadata, "extra_role_source", "all_extras_tracked_enabled_policy");
		familyCount=integer(metadata, "reference_families");
		legacyCount=integer(metadata, "legacy_families");
		newCount=integer(metadata, "extra_families");
		enabledCount=integer(metadata, "enabled_families");
		maskedCount=integer(metadata, "masked_families");
		require(familyCount>0 && legacyCount>0 && legacyCount<=familyCount &&
			(long)legacyCount+newCount==familyCount && (long)enabledCount+maskedCount==familyCount && enabledCount>0,
			"Full-reference projection counts must partition identities and feature eligibility");
		require(integer(metadata, "active_families")==familyCount && integer(metadata, "extra_masked")==0 &&
			integer(metadata, "extra_enabled")==newCount && integer(metadata, "legacy_masked")==maskedCount &&
			(long)integer(metadata, "legacy_enabled")+newCount==enabledCount,
			"This consumer requires every reference identity, with unchanged feature dispositions");
		ids=new int[familyCount];
		legacyRanks=new int[familyCount];
		enabled=new boolean[familyCount];
		representatives=new String[familyCount];
		enabledRanks=new int[enabledCount];
		final Path dir=receiptPath.getParent();
		for(int i=0; i<NAMES.length; i++){
			paths[i]=dir.resolve(NAMES[i]);
			pins[i]=DigestSuffix.requireSuffix(field(metadata, NAMES[i]+"_sha80"), NAMES[i]);
			checkPin(paths[i], pins[i]);
		}
		readIdentities();
		readRoles();
		readProjection();
		readEnabled();
		readFamilyList();
		verify();
	}

	/** Loads the full rank-to-identity dictionary and checks unique IDs and representatives. */
	private void readIdentities(){
		final IntHashMap uniqueIds=new IntHashMap();
		final HashSet<String> uniqueReps=new HashSet<String>();
		int row=0;
		try(Rows in=new Rows(paths[0])){
			in.header("rank\tfamily_id\tsource_rank\trepresentative");
			while(in.next()){
				in.columns(4);
				require(row<familyCount, "Extra full-reference identity");
				final int rank=in.integer(0), id=in.integer(1), source=in.integer(2);
				final String rep=in.text(3);
				token(rep);
				require(rank==row && source==row && uniqueIds.get(id)<0 && uniqueReps.add(rep),
					"Full-reference identities require dense unchanged source ranks and unique permanent IDs/representatives");
				ids[row]=id;
				representatives[row]=rep;
				uniqueIds.put(id, row);
				row++;
			}
		}
		require(row==familyCount, "Incomplete full-reference identity dictionary");
	}

	/**
	 * Binds reported legacy ranks and network eligibility to the identity dictionary.
	 * Every legacy rank must appear once. Extra rows use legacy rank {@code -1}
	 * and must be feature-enabled.
	 */
	private void readRoles(){
		int row=0, old=0, extras=0, features=0;
		final boolean[] seenLegacy=new boolean[legacyCount];
		try(Rows in=new Rows(paths[1])){
			in.header("selected_rank\tfamily_id\treference_rank\tlegacy_rank\trepresentative\trole\tnetwork_feature\trole_source");
			while(in.next()){
				in.columns(8);
				require(row<familyCount, "Extra selected role");
				final int legacy=in.optionalRank(3);
				final String flag=in.text(6);
				require(in.integer(0)==row && in.integer(1)==ids[row] && in.integer(2)==row &&
					representatives[row].equals(in.text(4)) && in.text(5).equals("tracked") &&
					(flag.equals("true") || flag.equals("false")) &&
					in.text(7).equals(legacy>=0 ? "legacy_role_manifest" : "all_extras_tracked_enabled_policy"),
					"Role row must bind the exact tracked identity and an explicit feature flag/source");
				final boolean feature=flag.equals("true");
				if(legacy>=0){
					require(legacy<legacyCount && !seenLegacy[legacy], "Legacy ranks must be unique and complete");
					seenLegacy[legacy]=true;
					old++;
				}else{
					require(feature, "Every promoted extra must be feature-enabled under the full-catalog policy");
					extras++;
				}
				legacyRanks[row]=legacy;
				enabled[row]=feature;
				if(feature){features++;}
				row++;
			}
		}
		require(row==familyCount && old==legacyCount && extras==newCount && features==enabledCount,
			"Role rows disagree with the admitted family and feature counts");
	}

	/** Checks that every projection row repeats the admitted identity and role disposition. */
	private void readProjection(){
		int row=0;
		try(Rows in=new Rows(paths[2])){
			in.header("reference_rank\tfamily_id\trepresentative\tselected_rank\tlegacy_rank\tdisposition");
			while(in.next()){
				in.columns(6);
				require(row<familyCount, "Extra reference projection row");
				require(in.integer(0)==row && in.integer(1)==ids[row] && representatives[row].equals(in.text(2)) &&
					in.integer(3)==row && in.optionalRank(4)==legacyRanks[row] &&
					in.text(5).equals(enabled[row] ? "ENABLED" : "MASKED"),
					"Projection must retain every identity and the exact role-derived winner disposition");
				row++;
			}
		}
		require(row==familyCount, "Incomplete reference projection");
	}

	/** Loads the headerless, strictly increasing list of all feature-enabled reference ranks. */
	private void readEnabled(){
		int row=0, previous=-1;
		try(Rows in=new Rows(paths[3])){
			while(in.next()){
				in.columns(1);
				final int rank=in.integer(0);
				require(row<enabledCount && rank>previous && rank<familyCount && enabled[rank],
					"Enabled ranks must be sorted, unique and match explicit network_feature=true roles");
				enabledRanks[row++]=rank;
				previous=rank;
			}
		}
		require(row==enabledCount, "Enabled-rank list does not cover every enabled family");
	}

	/**
	 * Checks the full dictionary order and numeric occurrence field in the family list.
	 * The receipt identifies accepted global presence statistics as the source of
	 * {@code occ_total}. This reader validates the recorded field as a nonnegative integer.
	 */
	private void readFamilyList(){
		int row=0;
		try(Rows in=new Rows(paths[4])){
			in.header("#rank\trep_id\tocc_total");
			while(in.next()){
				in.columns(3);require(row<familyCount && in.integer(0)==row && representatives[row].equals(in.text(1)),
					"Family list must retain the projection's rank/representative mapping");
				in.number(2);
				row++;
			}
		}
		require(row==familyCount, "Incomplete family list");
	}

	/**
	 * Call again immediately before publishing derived outputs.
	 *
	 * Rechecks the receipt and all five table digest suffixes.
	 */
	public void verify(){
		checkPin(receiptPath, receiptPin);
		for(int i=0; i<paths.length; i++){checkPin(paths[i], pins[i]);}
	}
	/** Returns a copy of the enabled reference ranks in increasing order. */
	public int[] enabledRanks(){return enabledRanks.clone();}

	/** Returns a copy of the feature eligibility flags indexed by reference rank. */
	public boolean[] enabled(){return enabled.clone();}

	/** Returns the permanent family ID for the given reference rank. */
	public int familyId(final int rank){checkRank(rank);return ids[rank];}

	/** Returns the representative token for the given reference rank. */
	public String representative(final int rank){checkRank(rank);return representatives[rank];}

	/** Returns the pinned full-catalog family list path. */
	public Path familyList(){return paths[4];}

	/** Returns the pinned path of the headerless enabled-rank list. */
	public Path enabledFile(){return paths[3];}

	/** Returns the nonempty receipt value for the given key. */
	public String inputField(final String key){return field(metadata, key);}
	private void checkRank(final int rank){require(rank>=0 && rank<familyCount, "Family rank outside projection dictionary");}

	/** Reads a headerless key-value table with unique keys and two nonempty fields per row. */
	static HashMap<String, String> readReceipt(final Path path){
		final HashMap<String, String> map=new HashMap<String, String>();
		try(Rows in=new Rows(path)){
			while(in.next()){
				in.columns(2);
				final String key=in.text(0), value=in.text(1);
				require(!key.isEmpty() && !value.isEmpty() && map.put(key, value)==null, "Empty or duplicate receipt field");
			}
		}
		return map;
	}
	static String field(final HashMap<String, String> map, final String key){
		final String value=map.get(key);
		require(value!=null && !value.isEmpty(), "Missing receipt field: "+key);
		return value;
	}
	static void equal(final HashMap<String, String> map, final String key, final String expected){
		require(field(map, key).equals(expected), "Unexpected receipt field: "+key);
	}
	static int integer(final HashMap<String, String> map, final String key){
		final long n=number(map, key);
		require(n<=Integer.MAX_VALUE, "Integer overflow: "+key);
		return (int)n;
	}
	static long number(final HashMap<String, String> map, final String key){
		final String value=field(map, key);
		long n=0;
		for(int i=0; i<value.length(); i++){
			final int d=value.charAt(i)-'0';
			require(d>=0 && d<=9 && n<=(Long.MAX_VALUE-d)/10, "Invalid integer field: "+key);
			n=n*10+d;
		}
		return n;
	}
	static Path absolute(final Path path){
		final String text=path.toString();
		require(path.isAbsolute() && path.equals(path.normalize()) && path.getParent()!=null &&
			text.indexOf('\t')<0 && text.indexOf('\n')<0 && text.indexOf('\r')<0,
			"Use a normalized absolute line-safe artifact path");
		return path;
	}
	static void checkPin(final Path path, final String pin){
		require(Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) && DigestSuffix.file(path.toString()).equals(pin), "Artifact missing or changed: "+path);
	}
	static void token(final String value){
		require(!value.isEmpty(), "Empty representative");
		for(int i=0; i<value.length(); i++){
			require(!Character.isWhitespace(value.charAt(i)) && !Character.isISOControl(value.charAt(i)), "Invalid representative token");
		}
	}
	static void require(final boolean pass, final String reason){if(!pass){throw new IllegalArgumentException(reason);}}

	/**
	 * Reads nonempty tab-separated rows with an exact UTF-8 header when requested.
	 * Numeric fields are nonnegative decimal integers with overflow checks.
	 * Only {@code optionalRank} also accepts the exact sentinel {@code -1}.
	 */
	static final class Rows implements AutoCloseable{
		Rows(final Path path_){
			path=path_;
			file=ByteFile.makeByteFile1(path.toString(), false);
		}
		boolean next(){
			line=file.nextLine();
			if(line==null){return false;}
			require(line.length>0, "Empty row: "+path);
			parser.set(line);
			return true;
		}
		void header(final String text){require(next() && Arrays.equals(line, text.getBytes(StandardCharsets.UTF_8)), "Unexpected header: "+path);}
		void columns(final int n){require(parser.terms()==n, "Wrong field count: "+path);}
		String text(final int column){parser.setBounds(column);return new String(line, parser.a(), parser.b()-parser.a(), StandardCharsets.UTF_8);}
		long number(final int column){
			parser.setBounds(column);
			require(parser.a()<parser.b(), "Empty integer: "+path);
			long n=0;
			for(int i=parser.a(); i<parser.b(); i++){
				final int d=line[i]-'0';
				require(d>=0 && d<=9 && n<=(Long.MAX_VALUE-d)/10, "Invalid integer: "+path);
				n=n*10+d;
			}
			return n;
		}
		int integer(final int column){final long n=number(column);require(n<=Integer.MAX_VALUE, "Integer overflow: "+path);return (int)n;}
		int optionalRank(final int column){return parser.termEquals("-1", column) ? -1 : integer(column);}
		@Override public void close(){require(!file.close(), "Read failed: "+path);}
		final Path path;
		final ByteFile file;
		final LineParser1 parser=new LineParser1('\t');
		byte[] line;
	}

	/** Counts admitted from the receipt and checked against the tables. */
	public final int familyCount, legacyCount, newCount, enabledCount, maskedCount;
	public final Path receiptPath;
	public final String receiptPin;
	private final int[] ids, legacyRanks, enabledRanks;
	private final boolean[] enabled;
	private final String[] representatives;
	private final HashMap<String, String> metadata;
	private final Path[] paths=new Path[NAMES.length];
	private final String[] pins=new String[NAMES.length];
	private static final String[] NAMES={"identities.tsv", "selected_roles.tsv", "reference_projection.tsv", "enabled_ranks.txt", "familylist.tsv"};
}
