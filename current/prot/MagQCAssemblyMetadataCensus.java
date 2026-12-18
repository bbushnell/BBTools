package prot;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;
import java.util.TreeMap;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import map.IntHashSet;
import parse.LineParser1;
import parse.Parser;
import structures.ByteBuilder;
import structures.IntList;

/**
 * Joins saved physical assembly identities to exact-version primary metadata records.
 * Metadata classifications are observations, never inferred closure or gene truth.
 *
 * Joins a saved physical assembly inventory to NCBI and GTDB metadata by exact
 * primary accession and version. Repeated accessions retain a row for each
 * physical entry. The cache roster supplies a separate filename taxid membership
 * comparison.
 * Assembly level and representation are source-reported metadata observations.
 * Circularity, eligibility, and gene truth require separate evidence. The census
 * reads tables and carries assembly and annotation paths as recorded values.
 * Each instance holds mutable census state for one run on one thread.
 *
 * @author Brian Bushnell, Nilou
 */
public final class MagQCAssemblyMetadataCensus{

	/** Expands config arguments and validates the seven census options. */
	public static void main(final String[] args){
		final HashMap<String, String> options=new HashMap<String, String>();
		for(final String arg:Parser.parseConfig(args)){
			final int eq=arg.indexOf('=');
			require(eq>0, "Expected key=value argument");
			final String key=arg.substring(0, eq).toLowerCase(Locale.ROOT), value=arg.substring(eq+1);
			require(key.equals("inventory") || key.equals("ncbi") || key.equals("gtdb") || key.equals("roster")
				|| key.equals("outdir") || key.equals("expected") || key.equals("expectedroster"), "Unknown option: "+key);
			require(!value.isEmpty() && options.put(key, value)==null, "Empty/duplicate option: "+key);
		}
		require(options.size()==7, "Require inventory,ncbi,gtdb,roster,outdir,expected,expectedroster");
		new MagQCAssemblyMetadataCensus().run(options);
	}

	/**
	 * Conserves physical rows; filename taxids are explicitly not substituted for cache groups.
	 *
	 * Validates the expected physical row and cache roster counts, then joins the
	 * metadata snapshots. The sources and summary tables count physical entries.
	 * The separate identity gap table lists distinct taxids missing from either
	 * the cache roster or the physical filenames.
	 * Output files are written in order after validation. A write failure can leave
	 * an incomplete report directory.
	 */
	private void run(final HashMap<String, String> o){
		final String out=o.get("outdir");
		require(!new File(out).exists(), "Fresh output directory required: "+out);
		inventory(o.get("inventory"));
		require(sources.size()==Integer.parseInt(o.get("expected")), "Physical inventory count differs from expected");
		roster(o.get("roster"));
		require(rosterTids.size()==Integer.parseInt(o.get("expectedroster")), "Canonical TID roster count differs from expected");
		metadata(o.get("ncbi"), false);
		final HashSet<String> metadataPaths=new HashSet<String>();
		for(final String path:o.get("gtdb").split(",", -1)){
			require(!path.isEmpty() && metadataPaths.add(path), "Empty/duplicate GTDB snapshot path");
			metadata(path, true);
		}
		final ByteBuilder rows=new ByteBuilder("source_index\tfilename_taxid\tdomain\tassembly_accession\tfasta\tgff\tidentity_evidence\tgff_header_sha80\tfilename_tid_in_cache_roster\tncbi_matches\tncbi_level\tncbi_representation\tncbi_taxid\tncbi_contigs\tncbi_bases\tncbi_version_status\tgtdb_matches\tgtdb_level\tgtdb_representation\tgtdb_taxid\tgtdb_contigs\tgtdb_bases\tmetadata_coverage\tlevel_consensus\trepresentation_consensus\tmetadata_tid_agreement\n");
		final IntHashSet filenameTids=new IntHashSet();
		for(final Source s:sources){
			filenameTids.add(s.tid);
			final Assembly a=assemblies.get(s.accession);
			final String coverage=coverage(a), level=consensus(a, true), rep=consensus(a, false);
			final String tidAgreement=tidAgreement(s, a);
			rows.append(s.index).tab().append(s.tid).tab().append(s.domain).tab().append(s.accession).tab()
				.append(s.fasta).tab().append(s.gff).tab().append(s.evidence).tab().append(s.headerPin).tab()
				.append(rosterTids.contains(s.tid) ? "YES_membership_only" : "NO");
			append(rows, a.ncbi, a.ncbiCount, true);
			append(rows, a.gtdb, a.gtdbCount, false);
			rows.tab().append(coverage).tab().append(level).tab().append(rep).tab().append(tidAgreement).nl();
			count(s.domain, "metadata_coverage", coverage);
			count(s.domain, "level_consensus", level);
			count(s.domain, "ncbi_level", a.ncbiCount==0 ? "MISSING" : a.ncbiCount>1 ? "AMBIGUOUS" : a.ncbi.level);
			count(s.domain, "gtdb_level", a.gtdbCount==0 ? "MISSING" : a.gtdbCount>1 ? "AMBIGUOUS" : a.gtdb.level);
			count(s.domain, "representation_consensus", rep);
			count(s.domain, "metadata_tid_agreement", tidAgreement);
			count(s.domain, "filename_tid_in_cache_roster", rosterTids.contains(s.tid) ? "YES_membership_only" : "NO");
		}
		final ByteBuilder gaps=new ByteBuilder("identity_kind\ttid\tstatus\n");
		int missingFilename=0, extraFilename=0;
		for(int i=0; i<rosterOrder.size; i++){
			final int tid=rosterOrder.get(i);
			if(!filenameTids.contains(tid)){
				gaps.append("cache_roster\t").append(tid).append("\tNO_FILENAME_TID_MATCH\n");
				missingFilename++;
			}
		}
		final IntHashSet reported=new IntHashSet();
		for(final Source s:sources){
			if(!rosterTids.contains(s.tid) && reported.add(s.tid)){
				gaps.append("physical_filename\t").append(s.tid).append("\tNOT_IN_CACHE_TID_ROSTER\n");
				extraFilename++;
			}
		}
		final ByteBuilder summary=new ByteBuilder("domain\tmetric\tcategory\tphysical_entries\n");
		for(final java.util.Map.Entry<String, long[]> e:counts.entrySet()){summary.append(e.getKey()).tab().append(e.getValue()[0]).nl();}
		final ByteBuilder result=new ByteBuilder("status\tMETADATA_CENSUS_ONLY\nphysical_entries\t").append(sources.size())
			.append("\ndistinct_accession_versions\t").append(assemblies.size()).append("\nfilename_tids\t").append(filenameTids.size())
			.append("\ncanonical_cache_tid_groups\t").append(rosterTids.size()).append("\ncache_tids_without_filename_match\t").append(missingFilename)
			.append("\nfilename_tids_outside_cache_roster\t").append(extraFilename)
			.append("\nidentity_contract\tPhysical filename TIDs are not proven cache-group mappings; membership comparison only.\n")
			.append("metadata_contract\tExact primary accession.version only; RS_/GB_ prefix removal allowed; no paired-accession substitution.\n")
			.append("closure_contract\tComplete Genome is source-reported assembly level, not verified circularity or retained single-contig eligibility.\n")
			.append("truth_contract\tNo FASTA or gene features read; no calling, truth or selection changed.\n");
		for(final String key:new String[]{"inventory", "ncbi", "gtdb", "roster"}){result.append(key).tab().append(o.get(key)).nl();}
		require(new File(out).mkdir(), "Could not create output directory: "+out);
		write(out+"/sources.tsv", rows);
		write(out+"/summary.tsv", summary);
		write(out+"/identity_gaps.tsv", gaps);
		write(out+"/result.tsv", result);
		System.out.println("ASSEMBLY_METADATA_CENSUS_PASS physical="+sources.size()+" accessions="+assemblies.size()+" roster="+rosterTids.size());
	}

	/**
	 * Retains one saved inventory row per physical entry, including duplicate assembly identities.
	 *
	 * Retains a row per physical entry, with consecutive zero-based
	 * {@code source_index} values in inventory order. The FASTA path supplies the
	 * domain through its {@code /bacteria5/} or {@code /archaea4/} component.
	 * FASTA paths must be unique. Multiple paths can share an exact assembly
	 * accession and version and use the same metadata lookup.
	 */
	private void inventory(final String path){
		final boolean[] header={false};
		final HashSet<String> paths=new HashSet<String>();
		read(path, lp->{
			if(lp.termStartsWith("#", 0)){return;}
			if(!header[0]){
				require(lp.terms()==8 && lp.termEquals("source_index", 0) && lp.termEquals("assembly_accession", 2)
					&& lp.termEquals("gff_header_sha80", 7), "Unexpected physical inventory schema");
				header[0]=true;
				return;
			}
			require(lp.terms()==8, "Physical inventory row width differs");
			final int index=lp.parseInt(0), tid=lp.parseInt(1);
			final String acc=lp.parseString(2), fasta=lp.parseString(4), evidence=lp.parseString(6);
			require(index==sources.size() && tid>0 && paths.add(fasta), "Nonconsecutive/duplicate/invalid physical identity");
			require(acc.matches("GC[AF]_[0-9]+\\.[1-9][0-9]*"), "Missing exact versioned inventory accession: "+acc);
			require(evidence.equals("MATCHED") || evidence.equals("HEADER_ONLY") || evidence.equals("FILENAME_ONLY"), "Unresolved inventory identity: "+evidence);
			final String domain=fasta.contains("/bacteria5/") ? "Bacteria" : fasta.contains("/archaea4/") ? "Archaea" : null;
			require(domain!=null, "Unknown physical corpus domain: "+fasta);
			sources.add(new Source(index, tid, domain, acc, fasta, lp.parseString(5), evidence, lp.parseString(7)));
			if(!assemblies.containsKey(acc)){assemblies.put(acc, new Assembly());}
		});
		require(header[0] && !sources.isEmpty(), "Empty physical inventory");
	}

	/**
	 * Uses only the canonical cache's ID column; gene counts have no role in this census.
	 *
	 * Loads positive, unique IDs from the first column of the canonical cache roster.
	 * This is the sole source of roster values for the membership comparison.
	 * The report retains the supplied roster order.
	 */
	private void roster(final String path){
		read(path, lp->{
			if(lp.termStartsWith("#", 0)){return;}
			require(lp.terms()==16, "Canonical sparse roster schema differs");
			final int tid=lp.parseInt(0);
			require(tid>0 && rosterTids.add(tid), "Invalid/duplicate canonical roster TID");
			rosterOrder.add(tid);
		});
	}

	/**
	 * Streams the named metadata snapshot once, retaining only requested exact primary accessions.
	 *
	 * Streams one metadata snapshot using its named columns. Looks up the exact
	 * primary accession and version after removing a GTDB {@code RS_} or
	 * {@code GB_} prefix when present. Counts all matching rows per provider and
	 * retains the first for the detailed report. Multiple matches make the
	 * coverage and comparisons ambiguous, even when the rows agree.
	 */
	private void metadata(final String path, final boolean gtdb){
		final HashMap<String, Integer> columns=new HashMap<String, Integer>();
		final int[] width={-1};
		read(path, lp->{
			if(lp.termStartsWith("##", 0)){return;}
			if(width[0]<0){
				for(int i=0; i<lp.terms(); i++){
					String key=lp.parseString(i);
					if(i==0 && key.startsWith("#")){key=key.substring(1);}
					require(columns.put(key, i)==null, "Duplicate metadata header: "+key);
				}
				for(final String key:gtdb ? GTDB_KEYS : NCBI_KEYS){require(columns.containsKey(key), "Missing metadata column: "+key);}
				width[0]=lp.terms();
				return;
			}
			require(lp.terms()==width[0], "Metadata field count differs: "+path);
			String acc=lp.parseString(columns.get(gtdb ? "accession" : "assembly_accession"));
			if(gtdb && (acc.startsWith("RS_") || acc.startsWith("GB_"))){acc=acc.substring(3);}
			final Assembly a=assemblies.get(acc);
			if(a==null){return;}
			final String[] keys=gtdb ? GTDB_KEYS : NCBI_KEYS;
			final Metadata m=new Metadata(value(lp, columns, keys[1]), value(lp, columns, keys[2]), value(lp, columns, keys[3]),
				value(lp, columns, keys[4]), value(lp, columns, keys[5]), gtdb ? "NA" : value(lp, columns, "version_status"));
			if(gtdb){
				a.gtdbCount++;
				if(a.gtdb==null){a.gtdb=m;}
			}else{
				a.ncbiCount++;
				if(a.ncbi==null){a.ncbi=m;}
			}
		});
		require(width[0]>0, "Missing metadata header: "+path);
	}
	/** Normalizes the missing-field spellings in an otherwise matched row. */
	private static String value(final LineParser1 lp, final HashMap<String, Integer> columns, final String key){
		final String s=lp.parseString(columns.get(key));
		return s.isEmpty() || s.equalsIgnoreCase("na") || s.equalsIgnoreCase("none") ? "UNKNOWN" : s;
	}
	private static String coverage(final Assembly a){
		if(a.ncbiCount>1 || a.gtdbCount>1){return "AMBIGUOUS_DUPLICATE_METADATA";}
		return a.ncbiCount==1 ? (a.gtdbCount==1 ? "BOTH" : "NCBI_ONLY") : (a.gtdbCount==1 ? "GTDB_ONLY" : "MISSING");
	}
	/** Uses one unique provider value or requires case-insensitive agreement between two. */
	private static String consensus(final Assembly a, final boolean level){
		if(a.ncbiCount>1 || a.gtdbCount>1){return "AMBIGUOUS";}
		if(a.ncbi==null && a.gtdb==null){return "MISSING";}
		final String n=a.ncbi==null ? null : level ? a.ncbi.level : a.ncbi.representation;
		final String g=a.gtdb==null ? null : level ? a.gtdb.level : a.gtdb.representation;
		return n==null ? g : g==null ? n : n.equalsIgnoreCase(g) ? n : "CONFLICT";
	}
	/** Compares each unique reported taxid with the physical filename taxid. */
	private static String tidAgreement(final Source s, final Assembly a){
		if(a.ncbiCount>1 || a.gtdbCount>1){return "AMBIGUOUS";}
		if(a.ncbi==null && a.gtdb==null){return "MISSING";}
		final String t=Integer.toString(s.tid);
		if((a.ncbi!=null && !a.ncbi.taxid.equals(t)) || (a.gtdb!=null && !a.gtdb.taxid.equals(t))){return "DIFFERS_OR_UNKNOWN";}
		return "AGREES_WITH_FILENAME";
	}
	private static void append(final ByteBuilder b, final Metadata m, final int matches, final boolean ncbi){
		b.tab().append(matches);
		if(m==null){
			b.append("\tNA\tNA\tNA\tNA\tNA");
			if(ncbi){b.append("\tNA");}
			return;
		}
		b.tab().append(m.level).tab().append(m.representation).tab().append(m.taxid).tab().append(m.contigs).tab().append(m.bases);
		if(ncbi){b.tab().append(m.version);}
	}
	private void count(final String domain, final String metric, final String category){
		for(final String d:new String[]{"ALL", domain}){
			final String key=d+"\t"+metric+"\t"+category;
			long[] n=counts.get(key);
			if(n==null){
				n=new long[1];
				counts.put(key, n);
			}
			n[0]++;
		}
	}
	/** Processes the current row while borrowing the reader's parser. */
	private interface Row{void accept(LineParser1 lp);}

	/** Reuses one parser for every row. The callback may use it only during that call. */
	private static void read(final String path, final Row action){
		final ByteFile f=ByteFile.makeByteFile(path, true);
		final LineParser1 lp=new LineParser1('\t');
		try{
			for(byte[] line=f.nextLine(); line!=null; line=f.nextLine()){
				require(line.length>0, "Empty row: "+path);
				lp.set(line);
				action.accept(lp);
			}
		}finally{require(!f.close(), "Read failed: "+path);}
	}
	private static void write(final String path, final ByteBuilder b){
		final ByteStreamWriter w=new ByteStreamWriter(path, false, false, true);
		w.start();
		w.print(b);
		require(!w.poisonAndWait(), "Write failed: "+path);
	}
	private static void require(final boolean value, final String why){if(!value){throw new IllegalArgumentException(why);}}
	private static final class Source{
		Source(int i, int t, String d, String a, String f, String g, String e, String h){
			index=i;
			tid=t;
			domain=d;
			accession=a;
			fasta=f;
			gff=g;
			evidence=e;
			headerPin=h;
		}
		final int index, tid;
		final String domain, accession, fasta, gff, evidence, headerPin;
	}
	private static final class Metadata{
		Metadata(String l, String r, String t, String c, String b, String v){
			level=l;
			representation=r;
			taxid=t;
			contigs=c;
			bases=b;
			version=v;
		}
		final String level, representation, taxid, contigs, bases, version;
	}
	private static final class Assembly{
		Metadata ncbi, gtdb;
		int ncbiCount, gtdbCount;
	}
	private static final String[] NCBI_KEYS={"assembly_accession", "assembly_level", "genome_rep", "taxid", "contig_count", "genome_size", "version_status"};
	private static final String[] GTDB_KEYS={"accession", "ncbi_assembly_level", "ncbi_genome_representation", "ncbi_taxid", "contig_count", "genome_size"};
	private final ArrayList<Source> sources=new ArrayList<Source>();
	private final HashMap<String, Assembly> assemblies=new HashMap<String, Assembly>();
	private final IntHashSet rosterTids=new IntHashSet();
	private final IntList rosterOrder=new IntList();
	private final TreeMap<String, long[]> counts=new TreeMap<String, long[]>();
}
