package prot;

import java.util.Arrays;
import java.util.HashSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.nio.charset.StandardCharsets;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/**
 * Streaming member moments bound to physical family rank and permanent identity.
 * Each worker owns an accumulator; merge only after that worker has joined.
 * GC is unavailable for a family if any member lacks valid nucleotide bases.
 *
 * Accumulates member counts, amino-acid totals, means, and sample deviations
 * for each physical family rank and permanent ID. Each worker owns a separate
 * accumulator. Merge worker accumulators after their workers have joined.
 * A family has GC statistics only when every member has a GC observation.
 * Empty families retain their rank and ID with unavailable statistics.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class FamilyMemberStatistics{

	/**
	 * Reduces assigned rows or merges saved shard moments; no assignment is repeated.
	 *
	 * Reduces saved query and assignment rows, or combines saved shard statistics.
	 */
	public static void main(final String[] args){
		final PreParser pp=new PreParser(args, FamilyMemberStatistics.class, false);
		try{
			final HashMap<String, String> options=new HashMap<String, String>();
			for(String arg:parse.Parser.parseConfig(pp.args)){
				final int eq=arg.indexOf('=');
				require(eq>0 && eq<arg.length()-1, "Expected flag=value");
				final String key=arg.substring(0, eq).toLowerCase(java.util.Locale.ROOT);
				require(Arrays.asList("in", "assignments", "tables", "tablesha80", "families", "out").contains(key) && options.put(key, arg.substring(eq+1))==null,
					"Unknown or duplicate member statistics option: "+key);
			}
			final boolean merge=options.containsKey("tables") || options.containsKey("tablesha80");
			require(options.size()==4 && options.containsKey("families") && options.containsKey("out") &&
				(merge ? options.containsKey("tables") && options.containsKey("tablesha80") :
				options.containsKey("in") && options.containsKey("assignments")),
				"Require families/out and exactly one input mode: in/assignments or tables/tablesha80");
			final String[] ids=readRoster(options.get("families"));
			final FamilyMemberStatistics result=merge ? mergeTables(options.get("tables"), options.get("tablesha80"), ids) :
				reduce(options.get("in"), options.get("assignments"), ids);
			result.write(options.get("out"));
		}finally{Shared.closeStream(pp.outstream);}
	}

	/**
	 * The caller supplies disjoint shard tables; moments alone do not prove membership provenance.
	 *
	 * Checks the digest suffix of the table list and each listed shard before
	 * reading the shard. Entries need distinct, normalized absolute paths and
	 * the same physical roster. The caller establishes that shard membership
	 * is disjoint before merging.
	 *
	 * @param path two-column table of statistics paths and digest suffixes
	 * @param pin expected digest suffix of the table list
	 * @param ids family IDs in physical rank order
	 * @return the combined accumulator
	 */
	public static FamilyMemberStatistics mergeTables(final String path, final String pin, final String[] ids){
		require(path!=null, "Saved-statistics merge requires its explicit table list");
		DigestSuffix.requireSuffix(pin, "member-statistics table list");
		require(DigestSuffix.file(path).equals(pin), "Member-statistics table list differs from its declared identity");
		final FamilyMemberStatistics result=new FamilyMemberStatistics(ids);
		final ByteFile input=ByteFile.makeByteFile1(path, false);
		final LineParser1 row=new LineParser1('\t');
		final HashSet<String> paths=new HashSet<String>();
		int tables=0;
		try{
			require(Arrays.equals(input.nextLine(), "statistics\tsha80".getBytes(StandardCharsets.US_ASCII)),
				"Saved-statistics list requires statistics and sha80 columns");
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				row.set(line);
				require(row.terms()==2, "Each saved-statistics entry requires one path and one identity");
				final String table=row.parseString(0), expected=row.parseString(1);
				final java.nio.file.Path file=java.nio.file.Paths.get(table);
				require(file.isAbsolute() && file.normalize().equals(file) && paths.add(table),
					"Saved-statistics paths must be absolute, normalized and unique: "+table);
				DigestSuffix.requireSuffix(expected, "saved member statistics");
				require(DigestSuffix.file(table).equals(expected), "Saved member statistics changed: "+table);
				result.merge(read(table, ids));
				tables++;
			}
		}finally{require(!input.close(), "Saved-statistics list read failed");}
		require(tables>0, "An empty table list cannot represent a completed member reduction");
		System.err.println("Merged member statistics: tables="+tables);
		return result;
	}

	/**
	 * The canonical family table supplies identity order; its assigned counts describe
	 * its own construction and do not replace counts measured from these query rows.
	 *
	 * Reads the IDs in physical rank order. The roster's historical assigned
	 * counts are checked only for nonnegativity. The new census is measured
	 * and validated using the query and assignment files.
	 */
	private static String[] readRoster(final String path){
		final ByteFile in=ByteFile.makeByteFile1(path, false);
		final LineParser1 row=new LineParser1('\t');
		final ArrayList<String> ids=new ArrayList<String>();
		try{
			require(Arrays.equals(in.nextLine(), "roster_rank\tfamily_id\tassigned".getBytes(StandardCharsets.US_ASCII)), "Expected canonical physical family roster");
			for(byte[] line=in.nextLine(); line!=null; line=in.nextLine()){
				row.set(line);
				require(row.terms()==3 && row.parseInt(0)==ids.size() && row.parseLong(2)>=0,
					"Invalid physical family roster row");
				ids.add(row.parseString(1));
			}
		}finally{require(!in.close(), "Family roster read failed");}
		return ids.toArray(new String[ids.size()]);
	}

	/**
	 * Joins exact escaped bin/query identities in producer order and consumes both files to EOF.
	 *
	 * Joins complete saved query and assignment files in producer order, comparing
	 * the escaped bin and query IDs byte for byte. Validates the normalized
	 * translation length and each winner's roster rank and ID. Explicitly
	 * unassigned queries count toward input coverage only.
	 *
	 * @param rawPath version 2 translation table with per-query metrics
	 * @param assignmentPath complete saved assignment table for those queries
	 * @param ids family IDs in physical rank order
	 * @return statistics of the accepted assignments
	 */
	public static FamilyMemberStatistics reduce(final String rawPath, final String assignmentPath, final String[] ids){
		final FamilyMemberStatistics result=new FamilyMemberStatistics(ids);
		final ByteFile raw=ByteFile.makeByteFile1(rawPath, false);
		ByteFile assigned=null;
		final LineParser1 a=new LineParser1('\t'), b=new LineParser1('\t');
		long queries=0, unassigned=0;
		try{
			assigned=ByteFile.makeByteFile1(assignmentPath, false);
			require(Arrays.equals(raw.nextLine(), "#schema_version\tmagqc_raw_translations_v2".getBytes(StandardCharsets.US_ASCII)), "Member reduction requires per-gene metrics in raw-translations v2");
			expectColumns(raw, "#columns\tbin_id\tquery_id\tnormalized_aa_length\traw_aa\tgc\thh\tcaga");
			final byte[] schema=assigned.nextLine();
			require(Arrays.equals(schema, "#schema_version\tmagqc_whole_gene_comparison_v1".getBytes(StandardCharsets.US_ASCII)) ||
				Arrays.equals(schema, "#schema_version\tmagqc_whole_gene_comparison_v2".getBytes(StandardCharsets.US_ASCII)), "Expected saved whole-gene assignment rows");
			byte[] header;
			while(true){
				header=assigned.nextLine();
				require(header!=null && header.length>0 && header[0]=='#', "Assignment columns must precede data");
				b.set(header);
				if(b.termEquals("#columns", 0)){break;}
				require(!b.termEquals("#sample_queries", 0), "A timing prefix cannot supply construction-member statistics");
			}
			final int columns=b.terms()-1;
			for(int i=0; i<3; i++){require(b.termEquals(new String[]{"bin_id", "query_id", "normalized_aa_length"}[i], i+1), "Assignment identity columns differ");}
			require(b.termEquals("new_rank", 9) && b.termEquals("new_family_id", 10), "Assignment winner columns differ");
			for(byte[] line=raw.nextLine(); line!=null; line=raw.nextLine()){
				final byte[] hit=assigned.nextLine();
				require(hit!=null, "Assignment rows ended before translated genes");
				a.set(line);
				b.set(hit);
				require(a.terms()==7 && b.terms()==columns, "Malformed member/assignment row");
				require(same(a, 0, b, 0) && same(a, 1, b, 1), "Member and assignment bin/query identities differ in producer order");
				final int length=a.parseInt(2), rawLength=a.length(3);
				require(length>0 && b.parseInt(2)==length && (rawLength==length || rawLength==length+1 && a.parseByte(3, rawLength-1)=='*'),
					"Member length must match the actual normalized translation and its assignment");
				final boolean hasGc=!a.termEquals("NA", 4);
				final double gc=hasGc ? number(a, 4) : 0;
				final double hh=number(a, 5), caga=number(a, 6);
				if(hasGc){fraction(gc);}
				fraction(hh);
				fraction(caga);
				final int rank=b.parseInt(8);
				if(rank<0){
					require(rank==-1 && b.termEquals("-1", 9), "Unassigned members need the explicit absent winner");
					unassigned++;
				}else{
					require(rank<ids.length && b.termEquals(ids[rank], 9), "Assigned member rank and permanent identity differ from roster");
					result.add(rank, ids[rank], length, hasGc, gc, hh, caga);
				}
				queries++;
			}
			require(assigned.nextLine()==null, "Assignments contain extra genes after translation EOF");
			long accepted=0;
			for(long count:result.counts){accepted=Math.addExact(accepted, count);}
			require(accepted+unassigned==queries, "Every exported gene must be assigned once or explicitly unassigned");
			System.err.println("Member statistics: queries="+queries+" assigned="+accepted+" unassigned="+unassigned);
		}finally{
			final boolean failed=raw.close() | (assigned!=null && assigned.close());
			require(!failed, "Member/assignment input read failed");
		}
		return result;
	}
	private static void expectColumns(final ByteFile input, final String header){
		final byte[] expected=header.getBytes(StandardCharsets.US_ASCII);
		for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
			require(line.length>0 && line[0]=='#', "Versioned columns must precede member rows");
			if(Arrays.equals(line, expected)){return;}
		}
		throw new IllegalArgumentException("Missing member columns");
	}
	private static boolean same(final LineParser1 a, final int ai, final LineParser1 b, final int bi){
		final int n=a.length(ai);if(n==0 || n!=b.length(bi)){return false;}
		for(int i=0; i<n; i++){if(a.parseByte(ai, i)!=b.parseByte(bi, i)){return false;}}
		return true;
	}
	/** Native decimal parsing on the normal path; Java parsing only for emitted exponents. */
	private static double number(final LineParser1 row, final int field){
		for(int i=0; i<row.length(field); i++){
			final byte c=row.parseByte(field, i);
			if(c=='E' || c=='e'){return Double.parseDouble(row.parseString(field));}
		}
		return row.parseDouble(field);
	}

	/** Owns a copy of the physical roster in rank order. */
	public FamilyMemberStatistics(final String[] familyIds){
		require(familyIds!=null && familyIds.length>0, "Member statistics require the actual physical family roster");
		ids=familyIds.clone();
		final HashSet<String> unique=new HashSet<String>();
		for(String id:ids){require(id!=null && !id.isEmpty() && id.indexOf('\t')<0 && id.indexOf('\n')<0 && unique.add(id),
			"Member statistics require unique line-safe family IDs");}
		counts=new long[ids.length];
		residues=new long[ids.length];
		gcCounts=new long[ids.length];
		means=new double[4][ids.length];
		m2=new double[4][ids.length];
	}

	/**
	 * Exactly one accepted membership contributes; callers handle unassigned queries separately.
	 *
	 * Adds one accepted member to its exact rank and ID.
	 * Length uses normalized amino-acid residues. The composition metrics are
	 * fractions. A missing GC observation affects GC availability for the whole
	 * family, while the other metrics still use every accepted member.
	 * Checked overflow can leave this accumulator partially updated.
	 * Discard the accumulator if it occurs.
	 *
	 * @throws ArithmeticException if a checked count or residue total overflows
	 */
	public void add(final int rank, final String id, final int aaLength, final boolean hasGc,
			final double gc, final double hh, final double caga){
		checkRank(rank, id);
		require(aaLength>0, "Member length is the nonempty normalized emitted protein length");
		fraction(hh);
		fraction(caga);
		if(hasGc){fraction(gc);}
		final long n=counts[rank]=Math.addExact(counts[rank], 1);
		residues[rank]=Math.addExact(residues[rank], aaLength);
		update(LENGTH, rank, aaLength, n);
		update(HH, rank, hh, n);
		update(CAGA, rank, caga, n);
		if(hasGc){update(GC, rank, gc, ++gcCounts[rank]);}
	}

	private void update(final int metric, final int rank, final double x, final long n){
		assert(n>0) : "Member moments use a positive observation count after admission";
		final double delta=x-means[metric][rank];
		means[metric][rank]+=delta/n;
		m2[metric][rank]+=delta*(x-means[metric][rank]);
	}

	/**
	 * Combines an independent, completed accumulator with the same ordered roster.
	 * Means and sums of squared deviations are combined using each metric's
	 * observation count. GC uses its separate count, and the other metrics use
	 * the full member count.
	 * The donor retains its original state. Checked overflow can leave this
	 * accumulator partially updated. Discard this accumulator if it occurs.
	 *
	 * @throws ArithmeticException if a checked count or residue total overflows
	 */
	public void merge(final FamilyMemberStatistics other){
		require(other!=null && other!=this && Arrays.equals(ids, other.ids), "Only independent accumulators over the same roster can merge");
		for(int rank=0; rank<ids.length; rank++){
			for(int metric=0; metric<4; metric++){
				final long a=metric==GC ? gcCounts[rank] : counts[rank];
				final long b=metric==GC ? other.gcCounts[rank] : other.counts[rank];
				if(b==0){continue;}
				final long n=Math.addExact(a, b);
				final double delta=other.means[metric][rank]-means[metric][rank];
				means[metric][rank]+=delta*((double)b/n);
				m2[metric][rank]+=other.m2[metric][rank]+delta*delta*((double)a/n)*b;
			}
			counts[rank]=Math.addExact(counts[rank], other.counts[rank]);
			residues[rank]=Math.addExact(residues[rank], other.residues[rank]);
			gcCounts[rank]=Math.addExact(gcCounts[rank], other.gcCounts[rank]);
		}
	}

	/** The writer must check every physical family, including empty ones, before publication. */
	public void requireCensus(final int rank, final String id, final long members, final long aminoAcids){
		checkRank(rank, id);
		require(counts[rank]==members && residues[rank]==aminoAcids,
			"Member statistics and rebuilt resource census differ for family "+id);
	}
	private void checkRank(final int rank, final String id){
		require(rank>=0 && rank<ids.length && ids[rank].equals(id), "Member statistics require the actual rank/identity pair: "+rank+"/"+id);
	}
	public int families(){return ids.length;}
	public long members(final int rank){return counts[rank];}
	public long residues(final int rank){return residues[rank];}
	/** Checks that the family has members and, for GC, an observation for every member. */
	public boolean available(final int metric, final int rank){
		return counts[rank]>0 && (metric!=GC || gcCounts[rank]==counts[rank]);
	}
	/** Returns a measured mean. Length uses the exact residue and member totals. */
	public double mean(final int metric, final int rank){
		require(available(metric, rank), "A missing member statistic cannot enter a calculation");
		return metric==LENGTH ? (double)residues[rank]/counts[rank] : means[metric][rank];
	}
	/** Returns the sample standard deviation with denominator n-1, or zero for one member. */
	public double sampleSd(final int metric, final int rank){
		require(available(metric, rank), "A missing member statistic has no standard deviation");
		final double variance=m2[metric][rank];
		require(Double.isFinite(variance) && variance>=0, "Member variance must be finite and nonnegative");
		return counts[rank]==1 ? 0 : Math.sqrt(variance/(counts[rank]-1));
	}
	public ByteBuilder append(final ByteBuilder out, final int metric, final int rank, final boolean sd){
		return out.append(available(metric, rank) ? Double.toString(sd ? sampleSd(metric, rank) : mean(metric, rank)) : "NA");
	}

	/**
	 * This small table is an input to resource construction, not a replacement resource.
	 *
	 * Writes one statistics row per physical family, including empty families.
	 * Unavailable measurements are written as {@code NA} for both mean and
	 * sample standard deviation. Resource construction checks this census
	 * against its own matched family members before using the table.
	 */
	public void write(final String path){
		final ByteStreamWriter out=new ByteStreamWriter(path, false, false, false);
		out.start();
		final ByteBuilder row=new ByteBuilder();
		try{
			out.print(row.append(SCHEMA).nl().append(HEADER).nl());
			for(int rank=0; rank<ids.length; rank++){
				row.clear().append(rank).tab().append(ids[rank]).tab().append(counts[rank]).tab().append(residues[rank]);
				for(int metric=0; metric<4; metric++){
					append(row.tab(), metric, rank, false);
					append(row.tab(), metric, rank, true);
				}
				out.print(row.nl());
			}
		}finally{require(!out.poisonAndWait(), "Member statistics output failed");}
	}

	/**
	 * Loads a saved table with exactly one row for each physical rank and ID.
	 * Reconstructs sums of squared deviations from the saved sample standard
	 * deviations and member counts. A pair of {@code NA} GC fields preserves
	 * whole-family unavailability on reload and through later merges.
	 */
	public static FamilyMemberStatistics read(final String path, final String[] ids){
		final FamilyMemberStatistics result=new FamilyMemberStatistics(ids);
		final ByteFile input=ByteFile.makeByteFile1(path, false);
		final LineParser1 row=new LineParser1('\t');
		int rank=0;
		try{
			require(Arrays.equals(input.nextLine(), SCHEMA.getBytes(StandardCharsets.US_ASCII)) &&
				Arrays.equals(input.nextLine(), HEADER.getBytes(StandardCharsets.US_ASCII)), "Unexpected member statistics schema");
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				row.set(line);
				require(rank<ids.length && row.terms()==12 && row.parseInt(0)==rank && row.termEquals(ids[rank], 1),
					"Member statistics must contain each physical rank/identity exactly once in order");
				final long n=row.parseLong(2), aa=row.parseLong(3);
				require(n>=0 && aa>=n && (n>0 || aa==0), "Member statistics census must preserve nonempty protein lengths");
				result.counts[rank]=n;
				result.residues[rank]=aa;
				for(int metric=0; metric<4; metric++){
					final int col=4+2*metric;
					if(n==0 || metric==GC && row.termEquals("NA", col)){
						require(row.termEquals("NA", col) && row.termEquals("NA", col+1),
							"Unavailable moments must both be NA");
						continue;
					}
					final double mean=Double.parseDouble(row.parseString(col)), sd=Double.parseDouble(row.parseString(col+1));
					require(Double.isFinite(mean) && Double.isFinite(sd) && sd>=0 && (n!=1 || sd==0), "Invalid measured member moments");
					if(metric==LENGTH){
						require(mean==(double)aa/n, "Member mean length must equal residues/member count");
					}else{
						fraction(mean);
						require(sd<=1, "Composition sample SD must not exceed one");
					}
					result.means[metric][rank]=mean;
					result.m2[metric][rank]=sd*sd*(n-1);
					require(Double.isFinite(result.m2[metric][rank]), "Stored member variance overflows");
					if(metric==GC){result.gcCounts[rank]=n;}
				}
				rank++;
			}
		}finally{require(!input.close(), "Member statistics read failed");}
		require(rank==ids.length, "Incomplete member statistics roster");
		return result;
	}
	private static void fraction(final double value){require(Double.isFinite(value) && value>=0 && value<=1, "Gene composition metrics are finite fractions in [0,1]");}
	private static void require(final boolean ok, final String why){if(!ok){throw new IllegalArgumentException(why);}}

	public static final int LENGTH=0, GC=1, HH=2, CAGA=3;
	private final String[] ids;
	private final long[] counts, residues, gcCounts;
	private final double[][] means, m2;
	private static final String SCHEMA="#schema_version\tfamily_member_statistics_v1";
	private static final String HEADER="rank\tfamily_id\tmembers\tresidues\tlength_mean\tlength_sample_sd\tgc_mean\tgc_sample_sd\thh_mean\thh_sample_sd\tcaga_mean\tcaga_sample_sd";
}
