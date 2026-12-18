package prot;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/**
 * Consolidates the existing v1.5 experiment tables without recalculating cells.
 * Numeric text, units, prediction-source labels and original metadata are retained.
 *
 * Consolidates saved v1.5 experiment tables into eight summaries.
 * It copies numeric text and prediction-source labels in their original units.
 * The stacked and endpoint summaries label retained source comments and
 * provenance rows, and the post-training summaries identify their units in
 * dedicated headers.
 *
 * @author Brian Bushnell, Yoimiya
 */
public class MagQCResultConsolidator{

	/** Parses directory arguments and writes the question-level summaries. */
	public static void main(final String[] args){
		final MagQCResultConsolidator x=new MagQCResultConsolidator(args);
		try{x.process();}finally{Shared.closeStream(x.outstream);}
	}

	/**
	 * Uses the standard BBTools argument and output conventions.
	 *
	 * Uses distinct input and output directories. Each file follows the parsed
	 * overwrite setting.
	 *
	 * @param args input and output directories and standard BBTools options
	 */
	public MagQCResultConsolidator(final String[] args){
		final PreParser pp=new PreParser(args, getClass(), false);
		outstream=pp.outstream;
		final Parser parser=new Parser();
		for(final String arg:pp.args){
			final String[] pair=arg.split("=", 2);
			final String key=pair[0].toLowerCase(), value=pair.length==2 ? pair[1] : null;
			if(key.equals("indir")){
				indir=value;
			}else if(key.equals("outdir")){
				outdir=value;
			}else if(!parser.parse(arg, key, value)){throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		if(indir==null || outdir==null || parser.append){
			throw new IllegalArgumentException("Require indir= and outdir=; append is unsupported.");
		}
		overwrite=parser.overwrite;
		if(new File(indir).getAbsoluteFile().equals(new File(outdir).getAbsoluteFile())){
			throw new IllegalArgumentException("Write to a separate output directory to preserve original tables.");
		}
		assert(new File(indir).isDirectory()) : "Input table directory must exist before consolidation: "+indir;
	}

	/**
	 * Each output answers one recorded experimental question.
	 *
	 * Writes the summaries in order and drains each writer before starting the next.
	 * A failure can leave completed earlier summaries.
	 */
	private void process(){
		if(!new File(outdir).isDirectory() && !new File(outdir).mkdirs()){
			throw new IllegalArgumentException("Cannot create output directory: "+outdir);
		}
		stack("endpoint_models_summary.tsv", ENDPOINTS, true);
		switches();
		blendKeys();
		posttrain();
		stack("graft_models_summary.tsv", new String[]{"graft_final1000_comparison", "graft_polish600_comparison"}, true);
		stack("graft_windows_summary.tsv", new String[]{"graft_contamination_windows_comparison"}, true);
		outstream.println("Wrote eight summaries; numeric cells were copied without conversion.");
	}

	/**
	 * Stacks equal-schema rows with an explicit original-table identifier.
	 *
	 * Requires identical header bytes and keeps the supplied table and row order.
	 * Uses NA for an absent arm label. The summary labels MAE as fractions and
	 * copies original numeric bytes.
	 */
	private void stack(final String output, final String[] names, final boolean comparisonSources){
		assert(names.length>0) : "A question summary requires at least one source table: "+output;
		final ArrayList<Table> tables=new ArrayList<Table>();
		for(final String name:names){tables.add(read(name));}
		final byte[] header=tables.get(0).header;
		for(final Table table:tables){
			if(!Arrays.equals(header, table.header)){throw new IllegalArgumentException("Incompatible stacked headers: "+table.name);}
		}
		final ByteStreamWriter writer=writer(output);
		try{
			metadata(writer, tables);
			for(final String name:names){
				if(comparisonSources){provenance(writer, name.replace("_comparison", "_sources"));}
			}
			final ByteBuilder bb=new ByteBuilder();
			bb.append("study\tarm");
			for(final String col:new String(header, java.nio.charset.StandardCharsets.UTF_8).split("\t", -1)){
				bb.append('\t').append(col.endsWith("_mae") ? col+"_fraction" : col);
			}
			writer.print(bb.nl().toBytes());
			for(final Table table:tables){
				String arm="NA";
				for(final byte[] comment:table.comments){
					table.lp.set(comment);
					if(table.lp.terms()==2 && table.lp.termEquals("#arm", 0)){arm=table.lp.parseString(1);}
				}
				for(final byte[] row:table.rows){
					bb.clear().append(table.name).append('\t').append(arm).append('\t').append(row).nl();
					writer.print(bb.toBytes());
				}
			}
		}finally{close(writer, output);}
	}

	/**
	 * Collects the complete curve, fixed cutoffs and pooled optima without refitting.
	 *
	 * Looks up baselines by regime and saved optima by arm and quantity. Retains
	 * source percentage-point errors, cutoff values and reported counts.
	 */
	private void switches(){
		final Table fixed=read("endpoint_switch_fixed"), optimal=read("endpoint_switch_optimal");
		final Table optima=read("endpoint_switch_optima"), curve=read("endpoint_switch_curve");
		final HashMap<String, byte[]> baseline=new HashMap<String, byte[]>(), choices=new HashMap<String, byte[]>();
		for(final byte[] row:fixed.rows){
			fixed.lp.set(row);
			baseline.put(fixed.lp.parseString(fixed.col("regime")), row);
		}
		for(final byte[] row:optima.rows){
			optima.lp.set(row);
			choices.put(optima.lp.parseString(optima.col("arm"))+":"+optima.lp.parseString(optima.col("quantity")), row);
		}
		if(baseline.size()!=6 || choices.size()!=4){throw new IllegalArgumentException("Switch baseline/optimum identities differ from the saved study.");}
		final ByteStreamWriter writer=writer("endpoint_switch_summary.tsv");
		try{
			metadata(writer, Arrays.asList(fixed, optimal, optima, curve));
			provenance(writer, "endpoint_switch_sources");
			writer.println("record_kind\tarm\tquantity\tregime\tn\tcutoff_percent\tmae_pp\tv14_mae_pp\tfixed8_mae_pp\texact_ties\tmagnified_selected\tsaturated_magnified_selected");
			final ByteBuilder bb=new ByteBuilder();
			for(final byte[] row:curve.rows){
				curve.lp.set(row);
				final String regime=curve.lp.parseString(curve.col("regime"));
				final String quantity=curve.lp.parseString(curve.col("quantity"));
				fixed.lp.set(required(baseline, regime));
				bb.clear().append("curve");
				for(final String col:CURVE_COLUMNS){field(bb, curve, col);}
				field(bb, fixed, "v14_"+quantity+"_mae_pp");
				bb.append("\tNA\tNA");
				field(bb, curve, "magnified_selected");
				field(bb, curve, "saturated_magnified_selected");
				writer.print(bb.nl().toBytes());
			}
			for(final Table table:new Table[]{fixed, optimal}){
				for(final byte[] row:table.rows){
					table.lp.set(row);
					for(final String arm:SWITCH_ARMS){
						for(final String quantity:QUANTITIES){
							optima.lp.set(required(choices, arm+":"+quantity));
							bb.clear().append(table==fixed ? "fixed8" : "optimal_by_regime").append('\t').append(arm).append('\t').append(quantity);
							field(bb, table, "regime");
							field(bb, table, "n");
							if(table==fixed){bb.append("\t8");}else{field(bb, optima, "cutoff_percent");}
							field(bb, table, (arm.equals("linear10") ? "times10" : "log")+"_"+quantity+"_mae_pp");
							field(bb, table, "v14_"+quantity+"_mae_pp");
							writer.print(bb.append("\tNA\tNA\tNA\tNA").nl().toBytes());
						}
					}
				}
			}
			for(final byte[] row:optima.rows){
				optima.lp.set(row);
				final String quantity=optima.lp.parseString(optima.col("quantity"));
				fixed.lp.set(required(baseline, "POOLED"));
				bb.clear().append("pooled_optimum");
				field(bb, optima, "arm");
				field(bb, optima, "quantity");
				bb.append("\tPOOLED");
				field(bb, optima, "pooled_n");
				field(bb, optima, "cutoff_percent");
				field(bb, optima, "pooled_mae_pp");
				field(bb, fixed, "v14_"+quantity+"_mae_pp");
				field(bb, optima, "fixed8_mae_pp");
				field(bb, optima, "exact_ties");
				writer.print(bb.append("\tNA\tNA").nl().toBytes());
			}
		}finally{close(writer, "endpoint_switch_summary.tsv");}
	}

	/** Requires each copied baseline/cutoff to come from an observed source row. */
	private static byte[] required(final HashMap<String, byte[]> rows, final String key){
		final byte[] row=rows.get(key);
		if(row==null){throw new IllegalArgumentException("Missing saved result identity: "+key);}
		return row;
	}

	/** Keeps blend windows and alternative keys as two separate questions. */
	private void blendKeys(){
		final Table blend=read("endpoint_blend_blends"), keys=read("endpoint_key_comparison");
		final Table movement=read("endpoint_key_weight_changes");
		if(keys.rows.size()!=movement.rows.size()){throw new IllegalArgumentException("Key movement row count differs.");}
		methodTable(blend, null, BLEND_METHODS, "endpoint_blend_summary.tsv", "endpoint_blend_sources");
		methodTable(keys, movement, KEY_METHODS, "endpoint_key_summary.tsv", "endpoint_key_sources");
	}

	/**
	 * Copies each wide method/quantity cell and optional movement statistic.
	 *
	 * A supplied movement row must match regime and sample count. Only average-key
	 * and two-stage-key rows get movement values. Other movement cells are NA.
	 */
	private void methodTable(final Table table, final Table movement, final String[] methods, final String output, final String sources){
		final ByteStreamWriter writer=writer(output);
		try{
			metadata(writer, movement==null ? Arrays.asList(table) : Arrays.asList(table, movement));
			provenance(writer, sources);
			writer.println("method\tquantity\tregime\tn\tmae_pp\tv14_mae_pp\tchanged_n\tchanged_fraction");
			final ByteBuilder bb=new ByteBuilder();
			for(int r=0; r<table.rows.size(); r++){
				table.lp.set(table.rows.get(r));
				if(movement!=null){
					movement.lp.set(movement.rows.get(r));
					if(!table.lp.termEquals(movement.lp.parseString(movement.col("regime")), table.col("regime")) ||
						!table.lp.termEquals(movement.lp.parseString(movement.col("n")), table.col("n"))){
						throw new IllegalArgumentException("Key/movement row identities differ at "+r);
					}
				}
				for(final String method:methods){
					for(final String quantity:QUANTITIES){
						bb.clear().append(method).append('\t').append(quantity);
						field(bb, table, "regime");
						field(bb, table, "n");
						field(bb, table, method+"_"+quantity+"_mae_pp");
						field(bb, table, "v14_"+quantity+"_mae_pp");
						if(movement!=null && (method.equals("average_key") || method.equals("two_stage_key"))){
							field(bb, movement, method+"_"+quantity+"_changed_n");
							field(bb, movement, method+"_"+quantity+"_changed_fraction");
						}else{bb.append("\tNA\tNA");}
						writer.print(bb.nl().toBytes());
					}
				}
			}
		}finally{close(writer, output);}
	}

	/**
	 * Keeps panel MAE and weighted validation losses in separate question tables.
	 *
	 * Panel rows retain prediction-source labels and report fractional MAE. Validation
	 * rows keep per-head target-space values. The weighted aggregate keeps the
	 * saved MSE and marks both MAE cells NA.
	 */
	private void posttrain(){
		final Table panel=read("posttrain_before_after_panel");
		final Table validation=read("posttrain_before_after_validation");
		final Table summary=read("posttrain_before_after_summary");
		final ByteStreamWriter panelWriter=writer("posttrain_panel_summary.tsv");
		try{
			panelWriter.println("#units\tMAE fractions; five 1000-bin truth regimes. Validation losses are in posttrain_validation_summary.tsv.");
			panelWriter.println("model\tprediction_source\tregime\tmetric\tn\tbefore_mae_fraction\tafter_mae_fraction");
			for(final byte[] row:panel.rows){panelWriter.println(row);}
		}finally{close(panelWriter, "posttrain_panel_summary.tsv");}
		final ByteStreamWriter writer=writer("posttrain_validation_summary.tsv");
		try{
			writer.println("#units\tStored weighted validation losses in each named head target space; not decoded panel errors. Aggregate rows have no reported MAE.");
			writer.println("model\thead_or_aggregate\trows\tweight_total\tbefore_mae\tafter_mae\tbefore_mse\tafter_mse");
			final ByteBuilder bb=new ByteBuilder();
			for(final Table table:new Table[]{validation, summary}){
				for(final byte[] row:table.rows){
					table.lp.set(row);
					bb.clear();
					table.lp.appendTerm(bb, table.col("model"));
					if(table==summary){bb.append("\tweighted_gene_mean");}else{field(bb, table, "head");}
					field(bb, table, "rows");
					field(bb, table, "weight_total");
					if(table==summary){
						bb.append("\tNA\tNA");
						field(bb, table, "before_weighted_gene_mean_mse");
						field(bb, table, "after_weighted_gene_mean_mse");
					}else{
						field(bb, table, "before_mae");
						field(bb, table, "after_mae");
						field(bb, table, "before_mse");
						field(bb, table, "after_mse");
					}
					writer.print(bb.nl().toBytes());
				}
			}
		}finally{close(writer, "posttrain_validation_summary.tsv");}
	}

	/** Copies one cell exactly; absence of a required source column is fatal. */
	private static void field(final ByteBuilder bb, final Table table, final String name){
		assert(table.lp.terms()==table.columns.size()) : "Source row must match its header before copying a cell: "+table.name;
		bb.append('\t');
		table.lp.appendTerm(bb, table.col(name));
	}

	/** Retains original comments under an explicit original-table marker. */
	private static void metadata(final ByteStreamWriter writer, final Iterable<Table> tables){
		for(final Table table:tables){
			writer.println("#source_table\t"+table.name);
			for(final byte[] line:table.comments){writer.println(line);}
		}
	}

	/** Embeds source inventories and cutoff selections as labeled comment records. */
	private void provenance(final ByteStreamWriter writer, final String name){
		final Table table=read(name);
		metadata(writer, Arrays.asList(table));
		final ByteBuilder bb=new ByteBuilder();
		writer.print(bb.append("#source_columns\t").append(name).append('\t').append(table.header).nl().toBytes());
		for(final byte[] row:table.rows){
			bb.clear().append("#source_row\t").append(name).append('\t').append(row).nl();
			writer.print(bb.toBytes());
		}
	}

	/**
	 * Loads small retained result rows through the native byte reader.
	 *
	 * Separates comment lines from the header and rows, skipping empty lines. The
	 * header must name unique nonempty columns, and each row must match its field
	 * count. At least one data row is required.
	 */
	private Table read(final String name){
		final Table table=new Table(name);
		final ByteFile bf=ByteFile.makeByteFile(FileFormat.testInput(indir+"/"+name+".tsv", FileFormat.TXT, null, false, true));
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				if(line.length==0){continue;}
				if(line[0]=='#'){
					table.comments.add(line);
					continue;
				}
				table.lp.set(line);
				if(table.header==null){
					table.header=line;
					for(int c=0; c<table.lp.terms(); c++){
						final String col=table.lp.parseString(c);
						if(col.length()==0 || table.columns.put(col, c)!=null){throw new IllegalArgumentException("Duplicate/empty header in "+name);}
					}
				}else{
					if(table.lp.terms()!=table.columns.size()){throw new IllegalArgumentException("Malformed row in "+name);}
					table.rows.add(line);
				}
			}
		}finally{if(bf.close()){throw new IllegalStateException("Read failed: "+name);}}
		if(table.header==null || table.rows.isEmpty()){throw new IllegalArgumentException("Empty table: "+name);}
		return table;
	}

	/** Starts a native writer; overwrite behavior comes from the standard parser. */
	private ByteStreamWriter writer(final String name){
		final ByteStreamWriter writer=new ByteStreamWriter(FileFormat.testOutput(outdir+"/"+name, FileFormat.TXT, null, false, overwrite, false, false));
		writer.start();
		return writer;
	}

	/** Propagates asynchronous writer failures after draining its queue. */
	private static void close(final ByteStreamWriter writer, final String name){
		if(writer.poisonAndWait()){throw new IllegalStateException("Write failed: "+name);}
	}

	/**
	 * Retained table metadata and byte rows; no numeric values are reparsed.
	 *
	 * A single parser is reused for the current row.
	 */
	private static final class Table{
		Table(final String name_){name=name_;}
		/** Resolves a required column by its actual header rather than position. */
		int col(final String key){
			final Integer index=columns.get(key);
			if(index==null){throw new IllegalArgumentException("Missing column "+key+" in "+name);}
			return index;
		}
		final String name;
		byte[] header;
		final HashMap<String, Integer> columns=new HashMap<String, Integer>();
		final ArrayList<byte[]> rows=new ArrayList<byte[]>(), comments=new ArrayList<byte[]>();
		final LineParser1 lp=new LineParser1('\t');
	}

	private String indir, outdir;
	private boolean overwrite;
	private final PrintStream outstream;
	private static final String[] QUANTITIES={"completeness", "contamination"};
	private static final String[] SWITCH_ARMS={"linear10", "log10"};
	private static final String[] CURVE_COLUMNS={"arm", "quantity", "regime", "n", "cutoff_percent", "mae_pp"};
	private static final String[] BLEND_METHODS={"log_blend6_10", "log_blend8_10", "times10_blend6_10", "times10_blend8_10", "log_hard8", "times10_hard8", "v14"};
	private static final String[] KEY_METHODS={"magnified_key", "average_key", "two_stage_key", "v14"};
	private static final String[] ENDPOINTS={
		"endpoint_c_linear_c_comparison", "endpoint_c_linear_d_comparison",
		"endpoint_c_log_c_comparison", "endpoint_c_log_d_comparison",
		"endpoint_s_log_c_comparison", "endpoint_s_log_d_comparison",
		"endpoint_s_deeper_log_c_approximate_recovery2_comparison",
		"endpoint_s_deeper_log_d_approximate_recovery2_comparison",
		"endpoint_ramp_c_log_d_comparison", "endpoint_ramp_s_log_d_comparison",
		"endpoint_ramp_s_deeper_log_d_approximate_recovery2_comparison",
		"endpoint_ramp_standard_log_post_comparison", "endpoint_ramp_deeper_log_post_comparison"
	};
}
