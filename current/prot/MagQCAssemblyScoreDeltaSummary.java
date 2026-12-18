package prot;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import structures.ByteBuilder;

/**
 * Native paired scorer for MAG-QC whole-bin versus per-contig taxonomy experiments.
 *
 * Compares saved whole-bin taxonomy and per-contig taxonomy scores against the
 * same truth table. Both score reports must cover exactly the truth bins after
 * removing directories and the final extension from score IDs. Each truth bin
 * contributes one absolute completeness error and one absolute contamination
 * error per mode. The truth and both score tables must already use the same
 * units. The tool calculates per-bin errors and pooled and per-regime means
 * directly from the supplied values.
 *
 * @author Brian Bushnell, Yelan
 */
public final class MagQCAssemblyScoreDeltaSummary{

	private MagQCAssemblyScoreDeltaSummary(){}

	/** Accepts key-value report paths or runs the built-in fixture with {@code selftest=t}. */
	public static void main(String[] args) throws Exception{
		final Map<String, String> a=parseArgs(args);
		if(parseBoolean(a.remove("selftest"))){
			require(a.isEmpty(), "selftest takes no data paths");
			selftest();
			return;
		}
		final String truth=take(a, "truth"), taxonomy=take(a, "taxonomy");
		final String contig=take(a, "contig"), out=take(a, "out");
		final int expected=a.containsKey("expected") ? Integer.parseInt(a.remove("expected")) : -1;
		require(a.isEmpty(), "Unknown arguments: "+a.keySet());
		build(truth, taxonomy, contig, out, expected);
	}

	/**
	 * Validates and pairs the three tables before writing either report.
	 * The output directory is created if needed. The writer replaces its
	 * {@code deltas.tsv} and {@code summary.tsv} files in that order.
	 * A write failure can leave an incomplete file or replace one report while
	 * the other still holds data from a previous run.
	 * The expected row count applies to the truth table when nonnegative.
	 */
	static Result build(String truthPath, String taxonomyPath, String contigPath, String outDir,
			int expected) throws Exception{
		final LinkedHashMap<String, Truth> truth=readTruth(truthPath);
		final LinkedHashMap<String, Score> taxonomy=readScores(taxonomyPath);
		final LinkedHashMap<String, Score> contig=readScores(contigPath);
		require(expected<0 || truth.size()==expected,
			"Truth row count "+truth.size()+" != expected "+expected);
		ensureExactIds(truth, taxonomy, "taxonomy");
		ensureExactIds(truth, contig, "contig");
		final Result r=summarize(truth, taxonomy, contig);
		final Path out=Paths.get(outDir);
		if(!Files.isDirectory(out)){Files.createDirectories(out);}
		writeDeltas(out.resolve("deltas.tsv").toString(), r);
		writeSummary(out.resolve("summary.tsv").toString(), r);
		return r;
	}

	/**
	 * Loads synthetic truth rows keyed by the supplied bin_id, rejecting duplicates and non-finite labels.
	 *
	 * An unqualified bin_id is the key expected by the subsequent match. The reader
	 * keeps IDs and row order as supplied after the plain tab-separated header.
	 */
	static LinkedHashMap<String, Truth> readTruth(String path){
		// TODO Close both table readers on exceptions. Validation and parsing failures
		// bypass close(bf), including the duplicate-key rejection in the selftest.
		final LinkedHashMap<String, Truth> rows=new LinkedHashMap<String, Truth>();
		final ByteFile bf=ByteFile.makeByteFile(path, true);
		final LineParser1 lp=new LineParser1((byte)'\t');
		byte[] line=bf.nextLine();
		require(line!=null, "Empty truth table: "+path);
		lp.set(line);
		require(line.length>0 && line[0]!='#', "Truth table needs a native column header: "+path);
		final Map<String, Integer> h=header(lp, 0, path);
		for(line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(line.length==0){continue;}
			lp.set(line);
			require(lp.terms()==h.size(), "Wrong truth field count in "+path+": "+lp.parseString(0));
			final String id=lp.parseString(req(h, "bin_id", path));
			final String regime=lp.parseString(req(h, "regime", path));
			final Truth row=new Truth(regime, finite(lp, h, "completeness", path),
				finite(lp, h, "contamination", path));
			require(rows.put(id, row)==null, "Duplicate truth bin_id: "+id);
		}
		close(bf);
		require(!rows.isEmpty(), "Empty truth table: "+path);
		return rows;
	}

	/**
	 * Loads a ProkCC v4/v5 score table keyed by FASTA basename without extension.
	 *
	 * Reads columns by name and removes only the last extension from the final path
	 * component. Normalized keys must be unique and each score finite.
	 */
	static LinkedHashMap<String, Score> readScores(String path){
		final LinkedHashMap<String, Score> rows=new LinkedHashMap<String, Score>();
		final ByteFile bf=ByteFile.makeByteFile(path, true);
		final LineParser1 lp=new LineParser1((byte)'\t');
		Map<String, Integer> h=null;
		boolean schema=false, columns=false;
		for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(line.length==0){continue;}
			lp.set(line);
			if(line[0]=='#'){
				final String key=lp.parseString(0);
				if("#schema_version".equals(key)){
					require(!schema && lp.terms()==2 &&
						(lp.termEquals("prokcc_assembly_scores_v4", 1) || lp.termEquals("prokcc_assembly_scores_v5", 1)),
						"Invalid or duplicate schema in "+path);
					schema=true;
				}else if("#columns".equals(key)){
					require(!columns, "Duplicate #columns in "+path);
					h=header(lp, 1, path);
					columns=true;
				}
				continue;
			}
			require(schema && columns, "Score row before required headers in "+path);
			require(lp.terms()==h.size(), "Wrong score field count in "+path+": "+lp.parseString(0));
			final String id=baseNoExt(lp.parseString(req(h, "bin_id", path)));
			final Score row=new Score(finite(lp, h, "gene_completeness", path),
				finite(lp, h, "gene_contamination", path),
				lp.parseString(req(h, "qc_phylum", path)));
			require(rows.put(id, row)==null, "Duplicate score bin_id basename: "+id);
		}
		close(bf);
		require(schema, "Missing #schema_version in "+path);
		require(columns, "Missing #columns in "+path);
		require(!rows.isEmpty(), "Empty score table: "+path);
		return rows;
	}

	/**
	 * Joins already-validated matched tables and accumulates paired absolute errors by regime.
	 *
	 * Preserves truth order. Both modes use the same bin count within each summary.
	 */
	static Result summarize(LinkedHashMap<String, Truth> truth, Map<String, Score> taxonomy,
			Map<String, Score> contig){
		final Result r=new Result();
		for(Map.Entry<String, Truth> e:truth.entrySet()){
			final String id=e.getKey();
			final Truth t=e.getValue();
			final Score a=taxonomy.get(id), b=contig.get(id);
			final Delta d=new Delta(id, t.regime, t.comp, a.comp, b.comp, t.contam, a.contam, b.contam,
				a.phylum, b.phylum);
			r.deltas.put(id, d);
			r.all.add(d);
			Summary regime=r.regimes.get(t.regime);
			if(regime==null){
				regime=new Summary();
				r.regimes.put(t.regime, regime);
			}
			regime.add(d);
		}
		return r;
	}

	/** Requires the observed score table's normalized bin IDs to be exactly the truth set. */
	static void ensureExactIds(Map<String, ?> truth, Map<String, ?> observed, String label){
		require(truth.size()==observed.size(), label+" row count "+observed.size()+" != truth "+truth.size());
		for(String id:truth.keySet()){require(observed.containsKey(id), label+" missing "+id);}
		for(String id:observed.keySet()){require(truth.containsKey(id), label+" unexpected "+id);}
	}

	/** Writes one row per truth bin with recorded scores, absolute errors, and reported phyla. */
	private static void writeDeltas(String path, Result r){
		final ByteStreamWriter bsw=writer(path);
		final ByteBuilder bb=new ByteBuilder(1<<16);
		bb.append("bin_id\tregime\ttruth_completeness\ttaxonomy_completeness\tcontig_completeness")
			.append("\ttaxonomy_comp_abs\tcontig_comp_abs\ttruth_contamination\ttaxonomy_contamination")
			.append("\tcontig_contamination\ttaxonomy_contam_abs\tcontig_contam_abs")
			.append("\ttaxonomy_phylum\tcontig_phylum\n");
		for(Delta d:r.deltas.values()){
			bb.append(d.id).tab().append(d.regime);
			append(bb, d.truthComp);
			append(bb, d.taxComp);
			append(bb, d.conComp);
			append(bb, d.taxCompAbs);
			append(bb, d.conCompAbs);
			append(bb, d.truthContam);
			append(bb, d.taxContam);
			append(bb, d.conContam);
			append(bb, d.taxContamAbs);
			append(bb, d.conContamAbs);
			bb.tab().append(d.taxPhylum).tab().append(d.conPhylum).nl();
		}
		bsw.print(bb);
		finishWriter(bsw, path);
	}

	/** Writes one pooled row followed by regime rows in sorted key order. */
	private static void writeSummary(String path, Result r){
		final ByteStreamWriter bsw=writer(path);
		final ByteBuilder bb=new ByteBuilder();
		bb.append("scope\tcount\ttaxonomy_comp_mae\tcontig_comp_mae")
			.append("\ttaxonomy_contam_mae\tcontig_contam_mae\n");
		appendSummary(bb, "all", r.all);
		for(Map.Entry<String, Summary> e:r.regimes.entrySet()){appendSummary(bb, e.getKey(), e.getValue());}
		bsw.print(bb);
		finishWriter(bsw, path);
	}

	/** Divides each absolute-error sum by the paired bin count for this scope. */
	private static void appendSummary(ByteBuilder bb, String label, Summary s){
		bb.append(label).tab().append(s.count);
		append(bb, s.taxComp/s.count);
		append(bb, s.conComp/s.count);
		append(bb, s.taxContam/s.count);
		append(bb, s.conContam/s.count);
		bb.nl();
	}

	/** Checks paired means, v5 column compatibility, and duplicate key rejection. */
	private static void selftest() throws Exception{
		final Path dir=Files.createTempDirectory("magqc-score-delta-");
		try{
			final Path truth=dir.resolve("truth.tsv"), tax=dir.resolve("tax.tsv"), con=dir.resolve("con.tsv");
			Files.write(truth, ("bin_id\tregime\tcompleteness\tcontamination\n"+
				"a\tR1\t1\t0.25\nb\tR2\t0.5\t0\n").getBytes(StandardCharsets.US_ASCII));
			Files.write(tax, scores(score("a.fa", 0.75, 0.20), score("/x/b.fa", 0.40, 0.05)));
			Files.write(con, scores(score("a.fa", 0.80, 0.30), score("b.fa", 0.55, 0.02)));
			final Result r=build(truth.toString(), tax.toString(), con.toString(), dir.resolve("out").toString(), 2);
			require(r.deltas.size()==2 && closeTo(0.175, r.all.taxComp/2) && closeTo(0.125, r.all.conComp/2),
				"Unexpected selftest MAE");
			Files.write(tax, ("#schema_version\tprokcc_assembly_scores_v5\n"
				+"#columns\tbin_id\tgene_completeness\tgene_contamination\tqc_phylum\tqc_confident_level\tqc_confidence_profile_percent\n"
				+"a.fa\t0.75\t0.20\tP\tphylum:84.5\tp:84.5\n"
				+"/x/b.fa\t0.40\t0.05\tP\tNA\tNA\n").getBytes(StandardCharsets.US_ASCII));
			final Result v5=build(truth.toString(), tax.toString(), con.toString(), dir.resolve("out").toString(), 2);
			require(v5.all.taxComp==r.all.taxComp && v5.all.taxContam==r.all.taxContam && v5.deltas.size()==2,
				"Appended v5 confidence metadata must not change v4-compatible score interpretation");
			boolean rejected=false;
			Files.write(tax, scores(score("a.fa", 0.75, 0.20), score("a.fna", 0.40, 0.05)));
			try{readScores(tax.toString());}catch(IllegalArgumentException e){rejected=true;}
			require(rejected, "Duplicate normalized bin IDs were accepted");
		}finally{
			delete(dir.resolve("truth.tsv")); delete(dir.resolve("tax.tsv")); delete(dir.resolve("con.tsv"));
			delete(dir.resolve("out/deltas.tsv")); delete(dir.resolve("out/summary.tsv")); delete(dir.resolve("out"));
			delete(dir);
		}
		System.out.println("MagQCAssemblyScoreDeltaSummary PASS");
	}

	private static String score(String id, double comp, double contam){
		return id+'\t'+comp+'\t'+contam+"\tP\n";
	}

	private static byte[] scores(String a, String b){
		return ("#schema_version\tprokcc_assembly_scores_v4\n"+
			"#columns\tbin_id\tgene_completeness\tgene_contamination\tqc_phylum\n"+
			a+b).getBytes(StandardCharsets.US_ASCII);
	}

	private static Map<String, String> parseArgs(String[] args){
		final LinkedHashMap<String, String> map=new LinkedHashMap<String, String>();
		for(String arg:args){
			final String[] split=arg.split("=", 2);
			require(split.length==2 && !split[0].isEmpty(), "Expected key=value: "+arg);
			require(map.put(split[0].toLowerCase(Locale.ROOT), split[1])==null,
				"Duplicate argument: "+split[0]);
		}
		return map;
	}

	private static String take(Map<String, String> map, String key){
		final String v=map.remove(key);
		if(v==null){throw new IllegalArgumentException("Missing "+key+"=");}
		return v;
	}

	private static boolean parseBoolean(String value){
		return value!=null && ("t".equalsIgnoreCase(value) || "true".equalsIgnoreCase(value));
	}

	private static Map<String, Integer> header(LineParser1 lp, int start, String path){
		final LinkedHashMap<String, Integer> h=new LinkedHashMap<String, Integer>();
		for(int i=start; i<lp.terms(); i++){
			final String key=lp.parseString(i);
			require(h.put(key, i-start)==null, "Duplicate column "+key+" in "+path);
		}
		return h;
	}

	private static int req(Map<String, Integer> h, String key, String path){
		final Integer idx=h.get(key);
		if(idx==null){throw new IllegalArgumentException("Missing column "+key+" in "+path);}
		return idx.intValue();
	}

	private static double finite(LineParser1 lp, Map<String, Integer> h, String key, String path){
		final double v=lp.parseDouble(req(h, key, path));
		require(!Double.isNaN(v) && !Double.isInfinite(v), key+" must be finite in "+path);
		return v;
	}

	/** Uses the platform basename and removes the suffix beginning at its last dot. */
	private static String baseNoExt(String path){
		final String name=new File(path).getName();
		final int dot=name.lastIndexOf('.');
		return dot<0 ? name : name.substring(0, dot);
	}

	private static void append(ByteBuilder bb, double value){
		bb.tab().append(String.format(Locale.ROOT, "%.9g", value));
	}

	private static boolean closeTo(double a, double b){return Math.abs(a-b)<1e-9;}

	private static ByteStreamWriter writer(String path){
		final FileFormat ff=FileFormat.testOutput(path, FileFormat.TXT, null, true, true, false, false);
		final ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		return bsw;
	}

	private static void finishWriter(ByteStreamWriter bsw, String path){
		if(bsw.poisonAndWait()){throw new RuntimeException("Error writing "+path);}
	}

	private static void close(ByteFile bf){
		if(bf.close()){throw new RuntimeException("Error closing "+bf.name());}
	}

	private static void delete(Path p) throws Exception{Files.deleteIfExists(p);}

	private static void require(boolean ok, String msg){
		if(!ok){throw new IllegalArgumentException(msg);}
	}

	/** Per-bin results in truth order and regime totals keyed in sorted order. */
	static final class Result{
		final LinkedHashMap<String, Delta> deltas=new LinkedHashMap<String, Delta>();
		final Summary all=new Summary();
		final TreeMap<String, Summary> regimes=new TreeMap<String, Summary>();
	}

	static final class Truth{
		Truth(String regime_, double comp_, double contam_){
			regime=regime_;
			comp=comp_;
			contam=contam_;
		}
		final String regime;
		final double comp, contam;
	}

	static final class Score{
		Score(double comp_, double contam_, String phylum_){
			comp=comp_;
			contam=contam_;
			phylum=phylum_;
		}
		final double comp, contam;
		final String phylum;
	}

	/** Stores each mode's absolute errors against truth for one paired bin. */
	static final class Delta{
		Delta(String id_, String regime_, double truthComp_, double taxComp_, double conComp_,
				double truthContam_, double taxContam_, double conContam_, String taxPhylum_, String conPhylum_){
			id=id_;
			regime=regime_;
			truthComp=truthComp_;
			taxComp=taxComp_;
			conComp=conComp_;
			truthContam=truthContam_;
			taxContam=taxContam_;
			conContam=conContam_;
			taxCompAbs=Math.abs(taxComp-truthComp);
			conCompAbs=Math.abs(conComp-truthComp);
			taxContamAbs=Math.abs(taxContam-truthContam);
			conContamAbs=Math.abs(conContam-truthContam);
			taxPhylum=taxPhylum_;
			conPhylum=conPhylum_;
		}
		final String id, regime, taxPhylum, conPhylum;
		final double truthComp, taxComp, conComp, taxCompAbs, conCompAbs;
		final double truthContam, taxContam, conContam, taxContamAbs, conContamAbs;
	}

	/** Counts each bin once and retains the two error sums for each score mode. */
	static final class Summary{
		void add(Delta d){
			count++;
			taxComp+=d.taxCompAbs;
			conComp+=d.conCompAbs;
			taxContam+=d.taxContamAbs;
			conContam+=d.conContamAbs;
		}
		int count;
		double taxComp, conComp, taxContam, conContam;
	}
}
