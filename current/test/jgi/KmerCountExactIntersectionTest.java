package test.jgi;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.TreeSet;

import jgi.KmerCountExact;
import shared.Timer;
import ukmer.HashArrayU1D;
import ukmer.Kmer;
import ukmer.KmerNodeU;
import ukmer.KmerTableSetU;

/**
 * Checks legacy and corrected long-k {@link KmerCountExact#intersectionST_first} reference-only
 * matrix axes through public KmerTableSetU loading. Fixed mode reuses the
 * literal and collision fixtures from the legacy run.
 * @author Jean
 */
public final class KmerCountExactIntersectionTest{

	/** Generates or reuses fixtures, loads ordinary public table sets and checks six cases. */
	public static void main(final String[] args) throws IOException{
		Path dir=null;
		Path fixtureDir=null;
		boolean legacy=true;
		boolean generate=true;
		for(final String arg : args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected flag=value argument: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			final String value=arg.substring(equals+1);
			if("dir".equals(key)){dir=Paths.get(value).toAbsolutePath().normalize();}
			else if("expect".equals(key)){
				require("legacy".equals(value) || "fixed".equals(value), "expect must be legacy or fixed: "+value);
				legacy="legacy".equals(value);
			}else if("fixturedir".equals(key)){
				fixtureDir=Paths.get(value).toAbsolutePath().normalize();
			}else if("fixtures".equals(key)){
				require("generate".equals(value) || "reuse".equals(value), "fixtures must be generate or reuse: "+value);
				generate="generate".equals(value);
			}else{throw new IllegalArgumentException("Unknown option: "+arg);}
		}
		require(dir!=null && Files.isDirectory(dir), "dir must name an existing output directory: "+dir);
		require(legacy || !generate, "expect=fixed must use fixtures=reuse.");
		if(fixtureDir==null){fixtureDir=dir;}
		require(Files.isDirectory(fixtureDir), "fixturedir must name an existing directory: "+fixtureDir);
		final Fixtures fixtures=fixtures(fixtureDir, generate);

		runCase(dir, "literal-wide", fixtures.literalReads, fixtures.literalRefs, 64, 3, 3, true, false,
			legacy ? LITERAL_LEGACY_WIDE : LITERAL_FIXED_WIDE, literalExpected(), true);
		runCase(dir, "literal-narrow", fixtures.literalReads, fixtures.literalRefs, 64, 1, 3, true, legacy,
			LITERAL_FIXED_NARROW, literalExpected(), true);
		runCase(dir, "literal-control", fixtures.literalReads, fixtures.literalRefs, 64, 3, 3, false, false,
			LITERAL_CONTROL, literalExpected(), true);

		runCase(dir, "collision-wide", fixtures.collisionReads, fixtures.collisionRefs, 1024, 2, 2, true, false,
			legacy ? COLLISION_LEGACY_WIDE : COLLISION_FIXED_WIDE, fixtures.collisionExpected, false, fixtures.probeN);
		runCase(dir, "collision-narrow", fixtures.collisionReads, fixtures.collisionRefs, 1024, 1, 2, true, legacy,
			COLLISION_FIXED_NARROW, fixtures.collisionExpected, false, fixtures.probeN);
		runCase(dir, "collision-control", fixtures.collisionReads, fixtures.collisionRefs, 1024, 2, 2, false, false,
			COLLISION_CONTROL, fixtures.collisionExpected, false, fixtures.probeN);
		System.out.println("KMERCOUNTEXACT_INTERSECTION_PASS expect="+(legacy ? "legacy" : "fixed"));
	}

	/*--------------------------------------------------------------*/
	/*----------------        Case Execution        ----------------*/
	/*--------------------------------------------------------------*/

	/** Runs one admitted literal or collision matrix case. */
	private static void runCase(final Path outDir, final String name, final Path readsPath, final Path refsPath,
			final int initialSize,
			final int xMax, final int yMax, final boolean bidirectional, final boolean expectBounds,
			final long[][] expected, final HashMap<String, Integer> expectedRefs, final boolean requireZeroVictims)
			throws IOException{
		runCase(outDir, name, readsPath, refsPath, initialSize, xMax, yMax, bidirectional, expectBounds,
			expected, expectedRefs, requireZeroVictims, -1);
	}

	/** Runs one admitted literal or collision matrix case with an optional exact capacity oracle. */
	private static void runCase(final Path outDir, final String name, final Path readsPath, final Path refsPath,
			final int initialSize, final int xMax, final int yMax, final boolean bidirectional, final boolean expectBounds,
			final long[][] expected, final HashMap<String, Integer> expectedRefs, final boolean requireZeroVictims,
			final int expectedRefCapacity) throws IOException{
		final StringBuilder evidence=new StringBuilder();
		evidence.append("name\t").append(name).append('\n');
		evidence.append("reads\t").append(readsPath).append('\n');
		evidence.append("refs\t").append(refsPath).append('\n');
		evidence.append("xMax\t").append(xMax).append("\nyMax\t").append(yMax)
			.append("\nbidirectional\t").append(bidirectional).append('\n');
		final KmerTableSetU reads=load(readsPath, initialSize);
		final KmerTableSetU refs=fresh(refsPath, initialSize);
		final int readCapacity=table(reads).values().length;
		long[][] actual=null;
		ArrayIndexOutOfBoundsException bounds=null;
		try{
			actual=KmerCountExact.intersectionST_first(reads, refs, xMax, yMax, bidirectional);
		}catch(final ArrayIndexOutOfBoundsException e){
			bounds=e;
		}
		final int targetCapacity=(expectedRefCapacity>0 ? expectedRefCapacity : readCapacity);
		checkTables(name, reads, refs);
		evidence.append("capacity\treads\t").append(readCapacity).append('\n');
		evidence.append("capacity\trefs\t").append(table(refs).values().length).append('\n');
		require(count(reads, SHARED)==1, name+" primary table must admit the shared key once.");
		for(final String key : new TreeSet<String>(expectedRefs.keySet())){
			final int readCount=count(reads, key);
			if(SHARED.equals(key)){require(readCount==1, name+" primary table must admit the shared key once.");}
			else{require(readCount<1, name+" reference-only key reached the primary reads: "+key);}
			evidence.append("primary-count\t").append(key).append('\t').append(readCount).append('\n');
		}
		require(table(refs).values().length==targetCapacity,
			name+" reference capacity changed after helper loading: expected="+targetCapacity+
				" refs="+table(refs).values().length);
		final Placement placement=inspect(name, table(refs), expectedRefs, evidence);
		evidence.append("placement\tprimaryShared\t").append(placement.primaryShared).append('\n');
		evidence.append("placement\tprimaryRefOnly\t").append(placement.primaryRefOnly).append('\n');
		evidence.append("placement\tvictimShared\t").append(placement.victimShared).append('\n');
		evidence.append("placement\tvictimRefOnly\t").append(placement.victimRefOnly).append('\n');
		evidence.append("placement\tvictimTotal\t").append(placement.victimTotal).append('\n');
		System.out.println("case="+name+" capacity reads="+readCapacity+" refs="+table(refs).values().length+
			" placement primaryRefOnly="+placement.primaryRefOnly+" victimRefOnly="+placement.victimRefOnly+
			" victimTotal="+placement.victimTotal);
		if(requireZeroVictims){
			require(placement.victimRefOnly==0 && placement.victimShared==0,
				name+" literal fixture must not depend on victim placement: victims="+placement.victimTotal);
		}else{
			require(placement.primaryRefOnly>0 && placement.victimRefOnly>0,
				name+" collision fixture must exercise both array and victim ref-only paths: primary="
					+placement.primaryRefOnly+", victim="+placement.victimRefOnly);
		}
		if(expectBounds){
			require(bounds!=null, name+" baseline must throw the expected ArrayIndexOutOfBoundsException.");
			require(bounds.getStackTrace().length>0, name+" bounds exception must retain a stack.");
			final StackTraceElement origin=bounds.getStackTrace()[0];
			require(origin.getClassName().equals("jgi.KmerCountExact") && origin.getMethodName().equals("intersectionST_first"),
				name+" bounds exception must originate in KmerCountExact.intersectionST_first: "+origin);
			System.out.println("case="+name+" threw "+bounds.getClass().getSimpleName());
			evidence.append("exception\t").append(bounds.getClass().getName()).append('\n');
			evidence.append("exception-origin\t").append(origin).append('\n');
			for(final StackTraceElement element : bounds.getStackTrace()){
				evidence.append("stack\t").append(element).append('\n');
			}
			bounds.printStackTrace(System.out);
		}else{
			require(bounds==null, name+" must not throw bounds failure.");
			requireMatrix(name, expected, actual);
			final String matrix=matrix(name, actual);
			evidence.append(matrix);
			System.out.print(matrix);
		}
		write(outDir.resolve(name+".tsv"), evidence.toString());
		System.out.println("case="+name+" success");
	}

	/** Loads a table through the normal public process(Timer) lifecycle. */
	private static KmerTableSetU load(final Path input, final int initialSize){
		final KmerTableSetU tables=fresh(input, initialSize);
		tables.process(new Timer());
		return tables;
	}

	/** Constructs an unprocessed KmerTableSetU with the selected public options. */
	private static KmerTableSetU fresh(final Path input, final int initialSize){
		return new KmerTableSetU(tableArgs(input, initialSize), 0);
	}

	/** Returns public loading arguments shared by the probe and collision targets. */
	private static String[] tableArgs(final Path input, final int initialSize){
		return new String[] {
			"k=32", "in="+input, "rcomp=f", "ways=1", "initialsize="+initialSize,
			"prealloc=f", "prefilter=f", "threads=1", "showstats=f"
		};
	}

	/** Checks effective long-k type choices after public loading. */
	private static void checkTables(final String name, final KmerTableSetU reads, final KmerTableSetU refs){
		require(reads.kbig()==32 && refs.kbig()==32, name+" must retain effective k=32.");
		require(!reads.rcomp() && !refs.rcomp(), name+" must keep forward-only rcomp=f.");
		require(reads.tables()!=null && reads.tables().length==1 && refs.tables()!=null && refs.tables().length==1,
			name+" must allocate exactly one table shard per side.");
		require(reads.tables()[0].getClass()==HashArrayU1D.class && refs.tables()[0].getClass()==HashArrayU1D.class,
			name+" must allocate concrete HashArrayU1D shards.");
	}

	/*--------------------------------------------------------------*/
	/*----------------       Fixture Generation     ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes or reuses literal and generated collision FASTA fixtures. */
	private static Fixtures fixtures(final Path dir, final boolean generate) throws IOException{
		final Path literalReads=dir.resolve("literal_reads.fa");
		final Path literalRefs=dir.resolve("literal_refs.fa");
		final Path collisionReads=dir.resolve("collision_reads.fa");
		final Path collisionRefs=dir.resolve("collision_refs.fa");
		final Path keyList=dir.resolve("collision_keys.tsv");
		if(!generate){
			require(Files.isRegularFile(literalReads), "Missing reusable fixture: "+literalReads);
			require(Files.isRegularFile(literalRefs), "Missing reusable fixture: "+literalRefs);
			require(Files.isRegularFile(collisionReads), "Missing reusable fixture: "+collisionReads);
			require(Files.isRegularFile(collisionRefs), "Missing reusable fixture: "+collisionRefs);
			require(Files.isRegularFile(keyList), "Missing reusable key list: "+keyList);
			final int n=table(load(literalReads, 1024)).values().length;
			final HashMap<String, Integer> expected=collisionExpected(readCollisionKeys(keyList));
			System.out.println("generator reused keylist="+keyList+" probeN="+n);
			return new Fixtures(literalReads, literalRefs, collisionReads, collisionRefs, expected, n);
		}
		write(literalReads, ">shared\n"+SHARED+"\n");
		write(literalRefs, ">shared\n"+SHARED+"\n>ref2_a\n"+REF2+"\n>ref2_b\n"+REF2+
			"\n>ref3_a\n"+REF3+"\n>ref3_b\n"+REF3+"\n>ref3_c\n"+REF3+"\n");
		final KmerTableSetU probe=load(literalReads, 1024);
		final HashArrayU1D table=table(probe);
		final int n=table.values().length;
		require(n>60 && n<=4096, "Probe capacity must satisfy 60<N<=4096: N="+n);
		final Generation generation=generateCollisionKeys(table, n);
		final StringBuilder refs=new StringBuilder(">shared\n").append(SHARED).append('\n');
		final StringBuilder keys=new StringBuilder("index\tsequence\n");
		final HashMap<String, Integer> expected=collisionExpected(generation.keys);
		for(int i=0; i<generation.keys.length; i++){
			final String sequence=decode(generation.keys[i]);
			keys.append(i).append('\t').append(sequence).append('\n');
			refs.append(">ref_").append(i).append("_a\n").append(sequence).append('\n')
				.append(">ref_").append(i).append("_b\n").append(sequence).append('\n');
		}
		write(collisionReads, ">shared\n"+SHARED+"\n");
		write(collisionRefs, refs.toString());
		write(keyList, keys.toString());
		System.out.println("generator probeN="+n+" attempts="+generation.attempts+
			" accepted="+generation.accepted+" cell="+generation.cell);
		return new Fixtures(literalReads, literalRefs, collisionReads, collisionRefs, expected, n);
	}

	/** Reads the exact generated collision keys for a fixed rerun. */
	private static long[] readCollisionKeys(final Path keyList) throws IOException{
		final List<String> lines=Files.readAllLines(keyList, StandardCharsets.US_ASCII);
		require(lines.size()==62, "Collision key list must contain header plus 61 keys: "+keyList);
		require("index\tsequence".equals(lines.get(0)), "Unexpected collision key list header: "+lines.get(0));
		final long[] keys=new long[61];
		for(int i=0; i<keys.length; i++){
			final String line=lines.get(i+1);
			final int tab=line.indexOf('\t');
			require(tab>0 && line.indexOf('\t', tab+1)<0, "Malformed collision key line: "+line);
			require(Integer.parseInt(line.substring(0, tab))==i, "Collision key index mismatch: "+line);
			final String sequence=line.substring(tab+1);
			require(sequence.length()==32, "Collision key must be a 32-mer: "+sequence);
			keys[i]=encode(sequence);
		}
		return keys;
	}

	/** Finds 61 distinct nonshared 32-mers with a shared public hash start. */
	private static Generation generateCollisionKeys(final HashArrayU1D probe, final int n){
		final long[][] buckets=new long[n][];
		final int[] sizes=new int[n];
		final int maxAttempts=60*n+2, maxAccepted=60*n+1;
		int attempts=0, accepted=0;
		long candidate=1;
		final Kmer kmer=new Kmer(32);
		while(attempts<maxAttempts && accepted<maxAccepted){
			final long bits=candidate++;
			attempts++;
			if(bits==SHARED_BITS){continue;}
			accepted++;
			fillKmer(bits, kmer);
			final int cell=probe.kmerToCell(kmer);
			require(cell>=0 && cell<n, "Public kmerToCell returned "+cell+" outside observed N="+n);
			if(buckets[cell]==null){buckets[cell]=new long[61];}
			if(sizes[cell]<61){
				buckets[cell][sizes[cell]++]=bits;
				if(sizes[cell]==61){
					final long[] result=new long[61];
					System.arraycopy(buckets[cell], 0, result, 0, result.length);
					return new Generation(result, attempts, accepted, cell);
				}
			}
		}
		throw new AssertionError("Failed to find 61-key public-cell collision group; N="+n+
			", attempts="+attempts+", accepted="+accepted);
	}

	/*--------------------------------------------------------------*/
	/*----------------       Table Inspection       ----------------*/
	/*--------------------------------------------------------------*/

	/** Counts exact keys, values and primary/victim placement in a loaded target table. */
	private static Placement inspect(final String name, final HashArrayU1D table, final HashMap<String, Integer> expected,
			final StringBuilder evidence){
		final HashSet<String> seen=new HashSet<String>();
		final Placement placement=new Placement();
		final Kmer kmer=new Kmer(32);
		final int[] values=table.values();
		for(int cell=0; cell<values.length; cell++){
			if(values[cell]>0){
				final Kmer filled=table.fillKmer(cell, kmer);
				require(filled!=null, name+" positive primary cell did not refill: cell="+cell);
				placement.accept(name, filled.toString(), values[cell], expected, seen, false, cell, evidence);
			}
		}
		int victimIndex=0;
		for(final KmerNodeU node : table.victims()){
			final Kmer filled=node.fillKmer(kmer);
			placement.accept(name, filled.toString(), node.count(), expected, seen, true, victimIndex, evidence);
			victimIndex++;
		}
		require(seen.size()==expected.size(), name+" missing expected keys: seen="+seen.size()+
			" expected="+expected.size());
		return placement;
	}

	/** Returns an exact count from a loaded table using a fresh long-k key. */
	private static int count(final KmerTableSetU tables, final String sequence){
		return tables.getCount(kmer(sequence));
	}

	/** Builds a complete forward-only 32-mer key. */
	private static Kmer kmer(final String sequence){
		require(sequence.length()==32, "Expected a 32-mer: "+sequence);
		final Kmer kmer=new Kmer(32);
		for(int i=0; i<sequence.length(); i++){kmer.addRight(sequence.charAt(i));}
		return kmer;
	}

	/** Fills a reusable key from primitive two-bit storage. */
	private static void fillKmer(final long bits, final Kmer kmer){
		kmer.clearFast();
		for(int shift=62; shift>=0; shift-=2){kmer.addRightNumeric((bits>>>shift)&3);}
	}

	/** Encodes a 32-mer into two-bit primitive storage. */
	private static long encode(final String sequence){
		long bits=0;
		for(int i=0; i<sequence.length(); i++){
			bits=(bits<<2)|base(sequence.charAt(i));
		}
		return bits;
	}

	/** Decodes primitive two-bit storage into a 32-base forward string. */
	private static String decode(long bits){
		final char[] bases=new char[32];
		for(int i=31; i>=0; i--){
			bases[i]=BASES[(int)(bits&3)];
			bits>>>=2;
		}
		return new String(bases);
	}

	/** Returns a two-bit base code. */
	private static int base(final char c){
		switch(c){
			case 'A': return 0;
			case 'C': return 1;
			case 'G': return 2;
			case 'T': return 3;
			default: throw new IllegalArgumentException("Non-ACGT base: "+c);
		}
	}

	/** Writes an owned fixture, rejecting accidental overwrite. */
	private static void write(final Path path, final String text) throws IOException{
		Files.write(path, text.getBytes(StandardCharsets.US_ASCII),
			StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
	}

	/*--------------------------------------------------------------*/
	/*----------------          Assertions         ----------------*/
	/*--------------------------------------------------------------*/

	/** Asserts exact matrix dimensions and cell values. */
	private static void requireMatrix(final String name, final long[][] expected, final long[][] actual){
		require(actual!=null && actual.length==expected.length,
			name+" wrong row count: expected="+expected.length+", actual="+(actual==null ? -1 : actual.length));
		for(int r=0; r<expected.length; r++){
			require(actual[r].length==expected[r].length,
				name+" wrong column count at row "+r+": expected="+expected[r].length+", actual="+actual[r].length);
			for(int c=0; c<expected[r].length; c++){
				require(actual[r][c]==expected[r][c],
					name+" wrong matrix cell ["+r+"]["+c+"]: expected="+expected[r][c]+", actual="+actual[r][c]);
			}
		}
	}

	/** Formats an observed matrix for retained baseline evidence. */
	private static String matrix(final String name, final long[][] actual){
		final StringBuilder sb=new StringBuilder("case=").append(name).append(" matrix\n");
		for(int r=0; r<actual.length; r++){
			for(int c=0; c<actual[r].length; c++){
				if(c>0){sb.append(' ');}
				sb.append(actual[r][c]);
			}
			sb.append('\n');
		}
		return sb.toString();
	}

	/** Throws AssertionError to keep checks live with assertions disabled. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/** Returns the sole concrete loaded table. */
	private static HashArrayU1D table(final KmerTableSetU tables){
		return (HashArrayU1D)tables.tables()[0];
	}

	/** Returns expected counts for the three-key literal fixture. */
	private static HashMap<String, Integer> literalExpected(){
		final HashMap<String, Integer> map=new HashMap<String, Integer>();
		map.put(SHARED, 1);
		map.put(REF2, 2);
		map.put(REF3, 3);
		return map;
	}

	/** Returns expected counts for the generated collision fixture. */
	private static HashMap<String, Integer> collisionExpected(final long[] generated){
		final HashMap<String, Integer> map=new HashMap<String, Integer>();
		map.put(SHARED, 1);
		for(final long bits : generated){map.put(decode(bits), 2);}
		require(map.size()==62, "Collision fixture must contain shared plus 61 distinct generated keys.");
		return map;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/** Owned fixture paths and fixed collision oracle. */
	private static final class Fixtures{
		Fixtures(final Path literalReads_, final Path literalRefs_, final Path collisionReads_,
				final Path collisionRefs_, final HashMap<String, Integer> collisionExpected_, final int probeN_){
			literalReads=literalReads_;
			literalRefs=literalRefs_;
			collisionReads=collisionReads_;
			collisionRefs=collisionRefs_;
			collisionExpected=collisionExpected_;
			probeN=probeN_;
		}
		final Path literalReads, literalRefs, collisionReads, collisionRefs;
		final HashMap<String, Integer> collisionExpected;
		final int probeN;
	}

	/** Primitive collision-generator result plus bounded-search counters. */
	private static final class Generation{
		Generation(final long[] keys_, final int attempts_, final int accepted_, final int cell_){
			keys=keys_;
			attempts=attempts_;
			accepted=accepted_;
			cell=cell_;
		}
		final long[] keys;
		final int attempts, accepted, cell;
	}

	/** Placement counters for exact-key table inspection. */
	private static final class Placement{
		void accept(final String name, final String sequence, final int actual, final HashMap<String, Integer> expected,
					final HashSet<String> seen, final boolean victim, final int location, final StringBuilder evidence){
			final Integer exp=expected.get(sequence);
			require(exp!=null, name+" found unexpected reference key: "+sequence);
			require(actual==exp.intValue(), name+" wrong count for "+sequence+": expected="+exp+", actual="+actual);
			require(seen.add(sequence), name+" saw the same sequence twice: "+sequence);
				evidence.append("reference\t").append(sequence).append('\t').append(actual).append('\t')
					.append(victim ? "victim" : "primary").append('\t').append(location).append('\n');
			if(victim){
				victimTotal++;
				if(SHARED.equals(sequence)){victimShared++;}
				else{victimRefOnly++;}
			}else if(SHARED.equals(sequence)){primaryShared++;}
			else{primaryRefOnly++;}
		}
		int primaryShared, primaryRefOnly, victimShared, victimRefOnly, victimTotal;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	private static final String SHARED="ACGTTGCATGTCAGTACGATCGATGCTAGCTA";
	private static final String REF2="TGCATGACCTGACTGATCGTAGCTAGTCGATC";
	private static final String REF3="GATCGTACCTAGGCTAACGATTCGATCGGAAT";
	private static final long SHARED_BITS=encode(SHARED);
	private static final char[] BASES={'A', 'C', 'G', 'T'};

	private static final long[][] LITERAL_FIXED_WIDE={{0, 0, 1, 1}, {0, 1, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
	private static final long[][] LITERAL_LEGACY_WIDE={{0, 0, 0, 0}, {0, 1, 0, 0}, {1, 0, 0, 0}, {1, 0, 0, 0}};
	private static final long[][] LITERAL_FIXED_NARROW={{0, 0, 1, 1}, {0, 1, 0, 0}};
	private static final long[][] LITERAL_CONTROL={{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};

	private static final long[][] COLLISION_FIXED_WIDE={{0, 0, 61}, {0, 1, 0}, {0, 0, 0}};
	private static final long[][] COLLISION_LEGACY_WIDE={{0, 0, 0}, {0, 1, 0}, {61, 0, 0}};
	private static final long[][] COLLISION_FIXED_NARROW={{0, 0, 61}, {0, 1, 0}};
	private static final long[][] COLLISION_CONTROL={{0, 0, 0}, {0, 1, 0}, {0, 0, 0}};
}
