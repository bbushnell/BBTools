package prot;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Writer;
import stream.WriterFactory;
import structures.ByteBuilder;
import structures.ListNum;

/**
 * Tiles a frozen hardcase FASTA and its source spans in one operation.
 * Each parent record is cut independently at 20000-base offsets; terminal
 * fragments shorter than 5000 bases are discarded. The written FASTA and span
 * table are read back against the parent slices before the directory is published.
 * This tool preserves frozen selections; it neither selects genes nor supplies
 * gene-survival truth. Original-assembly bindings belong to the truth producer.
 *
 * Tiles a frozen hardcase FASTA and its source spans together. Each parent
 * record is cut at 20,000-base intervals, retaining a terminal fragment only
 * when it contains at least 5,000 bases.
 * Tile rows and FASTA records are checked against the same parent slices
 * before publication. Original-assembly bindings and gene-survival truth
 * belong to the separate truth producer.
 *
 * @author Yoimiya
 */
public final class PruningHardcaseTiles{

	/** Parses native BBTools arguments and publishes one paired representation. */
	public static void main(String[] args) throws IOException{
		final PreParser pp=new PreParser(args, PruningHardcaseTiles.class, false);
		final Parser parser=new Parser();
		String in=null, spans=null, bin=null, target=null, out=null;
		for(String arg:pp.args){
			final int eq=arg.indexOf('=');
			if(eq<1){throw new IllegalArgumentException("Expected key=value: "+arg);}
			final String key=arg.substring(0, eq).toLowerCase(), value=arg.substring(eq+1);
			if(key.equals("in")){
				in=value;
			}else if(key.equals("spans")){
				spans=value;
			}else if(key.equals("bin")){
				bin=value;
			}else if(key.equals("target")){
				target=value;
			}else if(key.equals("outdir")){
				out=value;
			}else if(!parser.parse(arg, key, value)){throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		if(in==null || spans==null || bin==null || target==null || out==null){
			throw new IllegalArgumentException("Required: in=parent.fna spans=parent.tsv bin=ID target=source_id outdir=NEW_DIRECTORY");
		}
		final Summary result=build(in, spans, bin, target, out);
		pp.outstream.println("PruningHardcaseTiles PASS: records="+result.records+" min="+result.min
			+" max="+result.max+" bases="+result.bases+" dropped="+(result.nativeDropped+result.foreignDropped));
		Shared.closeStream(pp.outstream);
	}

	private PruningHardcaseTiles(){}

	/**
	 * Generates into a new sibling directory, publishing only after read-back succeeds.
	 *
	 * Checks FASTA and span order before writing the paired outputs. After read-back,
	 * rechecks input fingerprints and writes the receipt. Publication moves the
	 * staged directory to the fresh destination. A failure may leave partial staging.
	 *
	 * @param in frozen parent FASTA path
	 * @param spans matching legacy span table path
	 * @param bin parent bin identifier before the output suffix
	 * @param target source whose retained and dropped bases are classified as native
	 * @param out fresh destination under an existing parent directory
	 * @return construction totals for the published tiles
	 * @throws IOException if output staging or publication fails
	 */
	static Summary build(final String in, final String spans, final String bin,
			final String target, final String out) throws IOException{
		checkId(bin);
		checkId(target);
		final Path destination=new File(out).toPath().toAbsolutePath();
		if(Files.exists(destination)){throw new IllegalArgumentException("Output already exists: "+destination);}
		final String inputHash=ReferenceCdsGeneContributionTable.sha80(in);
		final String spanHash=ReferenceCdsGeneContributionTable.sha80(spans);
		final ArrayList<Span> parents=loadSpans(spans);
		final ArrayList<Read> sequences=readFasta(in);
		validateParents(sequences, parents, bin);
		final Path partial=Files.createTempDirectory(destination.getParent(), destination.getFileName()+".partial-");
		final String fasta=partial.resolve("tiles.fna").toString();
		final String table=partial.resolve("spans.tsv").toString();
		final ArrayList<Tile> tiles=new ArrayList<Tile>();
		final ArrayList<Read> reads=new ArrayList<Read>();
		final Summary summary=new Summary();
		for(int i=0; i<parents.size(); i++){
			final Span parent=parents.get(i);
			final byte[] bases=sequences.get(i).bases;
			final int expected=tileCount(bases.length);
			final long retained=retainedLength(bases.length);
			if(parent.source.equals(target)){
				summary.nativeDropped+=bases.length-retained;
			}else{summary.foreignDropped+=bases.length-retained;}
			if(bases.length<MIN_LENGTH){summary.shortContigs++;}
			for(int n=0; n<expected; n++){
				final int offset=n*TILE_LENGTH, length=Math.min(TILE_LENGTH, bases.length-offset);
				final String id="bin="+bin+"_v4|span="+parent.index+"|source="+parent.source
					+"|contig="+parent.contig+"|start="+(parent.start+offset+1)
					+"|end="+(parent.start+offset+length)+"|offset0="+offset;
				final Tile tile=new Tile(parent, i, offset, length, id);
				tiles.add(tile);
				reads.add(new Read(Arrays.copyOfRange(bases, offset, offset+length), null, id, reads.size()));
				summary.records++;
				summary.bases+=length;
				summary.min=Math.min(summary.min, length);
				summary.max=Math.max(summary.max, length);
			}
		}
		if(reads.isEmpty()){throw new IllegalArgumentException("No retained tiles; partial directory: "+partial);}
		writeFasta(fasta, reads);
		writeSpans(table, tiles, bin, target);
		verifyWritten(fasta, table, sequences, tiles, bin, target);
		if(!inputHash.equals(ReferenceCdsGeneContributionTable.sha80(in))
			|| !spanHash.equals(ReferenceCdsGeneContributionTable.sha80(spans))){
			throw new IllegalArgumentException("Input changed during construction: "+in+" / "+spans);
		}
		final ByteBuilder receipt=new ByteBuilder();
		receipt.append("bin_id\trecords\tmin_length\tmax_length\tbases\tnative_dropped_bp\tforeign_dropped_bp\tshort_parent_records\tparent_fasta_sha80\tparent_spans_sha80\ttiles_fasta_sha80\ttiles_spans_sha80\n");
		receipt.append(bin).tab().append(summary.records).tab().append(summary.min).tab().append(summary.max)
			.tab().append(summary.bases).tab().append(summary.nativeDropped).tab().append(summary.foreignDropped)
			.tab().append(summary.shortContigs).tab().append(inputHash).tab().append(spanHash)
			.tab().append(ReferenceCdsGeneContributionTable.sha80(fasta))
			.tab().append(ReferenceCdsGeneContributionTable.sha80(table)).nl();
		writeText(partial.resolve("tiles.tsv").toString(), receipt);
		Files.move(partial, destination);
		return summary;
	}

	/**
	 * Loads the frozen nine-column legacy span schema, ignoring its old CDS counts.
	 *
	 * Requires consecutive one-based span ordinals, converts source coordinates to
	 * zero-based half-open intervals, and rejects overlaps within one source contig.
	 * The phylum column is also required but ignored.
	 */
	static ArrayList<Span> loadSpans(final String path){
		final ByteFile file=ByteFile.makeByteFile(path, false);
		final LineParser1 lp=new LineParser1('\t');
		final ArrayList<Span> spans=new ArrayList<Span>();
		try{
			final byte[] header=file.nextLine();
			if(header==null || !new String(header, java.nio.charset.StandardCharsets.UTF_8).equals(PARENT_COLUMNS)){
				throw new IllegalArgumentException("Unexpected parent span schema: "+path);
			}
			for(byte[] line=file.nextLine(); line!=null; line=file.nextLine()){
				lp.set(line);
				if(lp.terms()!=9){throw new IllegalArgumentException("Expected nine span fields: "+path);}
				final Span span=new Span(lp.parseInt(0), lp.parseString(1), lp.parseInt(2),
					lp.parseString(4), lp.parseInt(5)-1, lp.parseInt(6));
				if(span.index!=spans.size()+1 || span.start<0 || span.end<=span.start
					|| lp.parseInt(7)!=span.end-span.start || !span.source.equals("tid"+span.tid)){
					throw new IllegalArgumentException("Invalid parent span "+span.index+" in "+path);
				}
				checkId(span.source);
				checkId(span.contig);
				for(Span prior:spans){
					if(prior.source.equals(span.source) && prior.contig.equals(span.contig)
						&& prior.start<span.end && span.start<prior.end){
						throw new IllegalArgumentException("Overlapping parent source spans: "+span.contig);
					}
				}
				spans.add(span);
			}
		}finally{if(file.close()){throw new IllegalStateException("Error reading "+path);}}
		if(spans.isEmpty()){throw new IllegalArgumentException("Empty parent span table: "+path);}
		return spans;
	}

	/**
	 * Verifies every parent header, sequence length and table coordinate before tiling.
	 *
	 * Matches each FASTA record to the span row at the same position, by bin, source,
	 * contig, span ordinal and source bounds.
	 */
	static void validateParents(final ArrayList<Read> reads, final ArrayList<Span> spans, final String bin){
		if(reads.size()!=spans.size()){throw new IllegalArgumentException("Parent FASTA/span count mismatch");}
		for(int i=0; i<reads.size(); i++){
			final Read read=reads.get(i);
			final Span span=spans.get(i);
			final String id=read.id;
			if(!field(id, "bin").equals(bin) || Integer.parseInt(field(id, "span"))!=span.index
				|| !field(id, "source").equals(span.source) || !field(id, "contig").equals(span.contig)
				|| Integer.parseInt(field(id, "start"))!=span.start+1
				|| Integer.parseInt(field(id, "end"))!=span.end || read.length()!=span.end-span.start){
				throw new IllegalArgumentException("Parent FASTA/span binding mismatch: "+id);
			}
		}
	}

	/** Reads complete sequence records through the native ordered FASTA streamer. */
	static ArrayList<Read> readFasta(final String path){
		final FileFormat ff=FileFormat.testInput(path, FileFormat.FASTA, null, true, true);
		final Streamer streamer=StreamerFactory.makeStreamer(ff, null, true, -1, false, true, 1);
		final ArrayList<Read> reads=new ArrayList<Read>();
		streamer.start();
		try{
			for(ListNum<Read> list=streamer.nextList(); list!=null; list=streamer.nextList()){
				reads.addAll(list.list);
			}
		}finally{streamer.close();}
		if(streamer.errorState()){throw new IllegalStateException("Error reading FASTA "+path);}
		return reads;
	}

	/**
	 * Writes a single ordered batch and propagates asynchronous writer failures.
	 *
	 * Waits for completion and calls the writer's error cleanup if submission or
	 * completion fails.
	 */
	static void writeFasta(final String path, final ArrayList<Read> reads){
		final FileFormat ff=FileFormat.testOutput(path, FileFormat.FASTA, null, true, false, false, true);
		final Writer writer=WriterFactory.makeWriter(ff, null, 1, null, false);
		writer.start();
		try{
			writer.add(reads, 0);
			if(writer.poisonAndWait()){throw new IllegalStateException("Error writing FASTA "+path);}
		}catch(Throwable failure){
			writer.finishError();
			throw failure;
		}
	}

	/** Emits original-source coordinates from the same tile objects used for FASTA. */
	private static void writeSpans(final String path, final ArrayList<Tile> tiles,
			final String bin, final String target){
		final ByteBuilder bb=new ByteBuilder();
		bb.append(TILE_COLUMNS).nl();
		for(int i=0; i<tiles.size(); i++){appendTile(bb, tiles.get(i), i+1, bin, target);}
		writeText(path, bb);
	}

	/**
	 * Serializes one tile with both its parent-relative and original-source bounds.
	 *
	 * The parent offset is zero-based and the source bounds are one-based inclusive.
	 * Source equality with the target determines the native or foreign label.
	 */
	private static void appendTile(final ByteBuilder bb, final Tile tile, final int index,
			final String bin, final String target){
		final Span p=tile.parent;
		bb.append(bin).append("_v4").tab().append(index).tab().append(p.source).tab()
			.append(p.source.equals(target) ? "native" : "foreign").tab().append(p.contig).tab()
			.append(p.start+tile.offset+1).tab().append(p.start+tile.offset+tile.length).tab()
			.append(tile.id).tab().append(p.index).tab().append(tile.offset).tab().append(tile.length).nl();
	}

	/**
	 * Checks actual output records, coordinate rows and every base before publication.
	 *
	 * Both files must end at the expected count. Each FASTA identity, length and
	 * base sequence and each span row must match the planned output.
	 */
	static void verifyWritten(final String fasta, final String table, final ArrayList<Read> parents,
			final ArrayList<Tile> tiles, final String bin, final String target){
		final ArrayList<Read> written=readFasta(fasta);
		if(written.size()!=tiles.size()){throw new IllegalArgumentException("Written tile count mismatch");}
		final ByteFile spans=ByteFile.makeByteFile(table, false);
		final ByteBuilder expected=new ByteBuilder();
		try{
			if(!Arrays.equals(spans.nextLine(), TILE_COLUMNS.getBytes(java.nio.charset.StandardCharsets.UTF_8))){
				throw new IllegalArgumentException("Written tile schema mismatch");
			}
			for(int i=0; i<tiles.size(); i++){
				final Tile tile=tiles.get(i);
				final Read read=written.get(i);
				if(!read.id.equals(tile.id) || read.length()!=tile.length
					|| read.length()<MIN_LENGTH || read.length()>TILE_LENGTH){
					throw new IllegalArgumentException("Invalid written tile: "+read.id);
				}
				final byte[] source=parents.get(tile.parentIndex).bases;
				for(int j=0; j<tile.length; j++){
					if(read.bases[j]!=source[tile.offset+j]){
						throw new IllegalArgumentException("Tile base mismatch: "+read.id+" offset "+j);
					}
				}
				expected.clear();
				appendTile(expected, tile, i+1, bin, target);
				final byte[] row=spans.nextLine();
				if(row==null || row.length!=expected.length-1){throw new IllegalArgumentException("Written tile span length mismatch");}
				for(int j=0; j<row.length; j++){
					if(row[j]!=expected.array[j]){throw new IllegalArgumentException("Written tile span mismatch");}
				}
			}
			if(spans.nextLine()!=null){throw new IllegalArgumentException("Extra written tile span");}
		}finally{if(spans.close()){throw new IllegalStateException("Error reading written tile spans");}}
	}

	/** Writes a small TSV and waits for the native writer to close successfully. */
	static void writeText(final String path, final ByteBuilder contents){
		final ByteStreamWriter writer=new ByteStreamWriter(path, false, false, true);
		writer.start();
		writer.print(contents);
		if(writer.poisonAndWait()){throw new IllegalStateException("Error writing "+path);}
	}

	/** Retrieves exactly one pipe-delimited header field; duplicate fields are invalid. */
	private static String field(final String id, final String key){
		String value=null;
		for(String term:id.split("\\|")){
			if(term.startsWith(key+"=")){
				if(value!=null){throw new IllegalArgumentException("Duplicate header field "+key+": "+id);}
				value=term.substring(key.length()+1);
			}
		}
		if(value==null){throw new IllegalArgumentException("Missing header field "+key+": "+id);}
		return value;
	}

	/**
	 * Prevents unescaped identifiers from changing the TSV or FASTA header structure.
	 *
	 * Rejects empty identifiers, whitespace and embedded pipe delimiters.
	 */
	private static void checkId(final String id){
		if(id.isEmpty()){throw new IllegalArgumentException("Empty identifier");}
		for(int i=0; i<id.length(); i++){
			if(Character.isWhitespace(id.charAt(i)) || id.charAt(i)=='|'){
				throw new IllegalArgumentException("Unrepresentable identifier: "+id);
			}
		}
	}

	/**
	 * Number of retained nonoverlapping tiles under the fixed corpus tail rule.
	 *
	 * Counts full tiles, plus the final remainder if it meets the minimum length.
	 */
	static int tileCount(final int length){
		assert(length>=0) : "FASTA lengths must be nonnegative before computing the tile count";
		return length/TILE_LENGTH+(length%TILE_LENGTH>=MIN_LENGTH ? 1 : 0);
	}

	/** Retained bases form a prefix of each independent parent record. */
	static int retainedLength(final int length){
		assert(length>=0) : "Retained-prefix calculation requires a valid parent length";
		return length-(length%TILE_LENGTH<MIN_LENGTH ? length%TILE_LENGTH : 0);
	}

	/** Original-source coordinates are zero-based half-open internally. */
	static final class Span{
		Span(int index_, String source_, int tid_, String contig_, int start_, int end_){
			index=index_;
			source=source_;
			tid=tid_;
			contig=contig_;
			start=start_;
			end=end_;
		}
		final int index, tid, start, end;
		final String source, contig;
	}

	/** Binds a sequence slice to its original-source span. */
	static final class Tile{
		Tile(Span parent_, int parentIndex_, int offset_, int length_, String id_){
			parent=parent_;
			parentIndex=parentIndex_;
			offset=offset_;
			length=length_;
			id=id_;
		}
		final Span parent;
		final int parentIndex, offset, length;
		final String id;
	}

	/**
	 * Per-bin measured construction totals, independent of gene labels.
	 *
	 * Records retained records and bases, short parents, and discarded bases by
	 * source origin.
	 */
	static final class Summary{
		int records, min=Integer.MAX_VALUE, max, shortContigs;
		long bases, nativeDropped, foreignDropped;
	}

	static final int TILE_LENGTH=20000, MIN_LENGTH=5000;
	static final String PARENT_COLUMNS="span_index\tsource_id\ttid\tphylum\tcontig\tstart\tend\tbp\tcds_surviving";
	static final String TILE_COLUMNS="bin_id\tspan_id\tsource_id\torigin\tcontig\tstart_1based\tend_inclusive\toutput_contig\tparent_span_id\toffset0\temitted_length";
}
