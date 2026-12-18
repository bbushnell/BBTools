package prot;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import structures.ByteBuilder;

/**
 * Scores pinned cached raw composite rows with the ordinary native serving contract.
 * No feature regeneration, alternate normalization or duplicate decoder formula.
 *
 * Scores a pinned tab-separated capture of raw composite vectors using the
 * native serving scorer. The scorer applies the model's declared normalization,
 * blending, and error decoding to the captured values in input order.
 * The output carries the capture identity and the roster's recorded source identity
 * for each row.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCCachedReadout{

	/** Runs the diagnostic and prints its published row count. */
	public static void main(final String[] args) throws Exception{
		final long rows=run(args);
		System.out.println("MAGQC_CACHED_READOUT_PASS rows="+rows);
	}

	/**
	 * The final output appears only after row, reader, writer and input-identity checks succeed.
	 *
	 * Reads the schema and width headers in that order, then treats every
	 * remaining line as a data row. The report is published after validating the
	 * row count, closing both streams, and rechecking the model, capture, release
	 * and roster identities.
	 * <p>
	 * Both the output and its sibling {@code .partial} path must be fresh.
	 * As in {@code CellNetWeightBits}, publication links the completed partial
	 * at the output path and then removes the partial name. If removal fails,
	 * the valid report is already published and both names can remain.
	 *
	 * @param args key-value options for the pinned release, capture, and roster,
	 *             the exact row count, and the output path
	 * @return the number of rows in the published report
	 * @throws Exception if input validation, scoring, or report publication fails
	 */
	public static long run(final String[] args) throws Exception{
		assert(args!=null) : "Cached inference requires an explicit argument list to bind its model and raw rows";
		final HashMap<String, String> o=options(args);
		final String release=need(o, "release"), releasePin=need(o, "releasesha80");
		final String input=need(o, "in"), inputPin=need(o, "insha80");
		final String roster=need(o, "roster"), rosterPin=need(o, "rostersha80");
		final long expected=Parse.parseKMG(need(o, "rows"));
		require(expected>0, "rows= must declare a positive exact row count");
		final Path source=Paths.get(input), config=Paths.get(release), output=Paths.get(need(o, "out"));
		require(source.isAbsolute() && config.isAbsolute() && output.isAbsolute(), "Use absolute input, release and output paths");
		final Path partial=Paths.get(output.toString()+".partial");
		require(Files.isRegularFile(source) && !Files.isSymbolicLink(source) &&
			Files.isRegularFile(config) && !Files.isSymbolicLink(config), "Inputs must be regular unlinked files");
		require(!Files.exists(output, LinkOption.NOFOLLOW_LINKS) && !Files.exists(partial, LinkOption.NOFOLLOW_LINKS) &&
			output.getParent()!=null && Files.isDirectory(output.getParent()), "Output and its partial path must be fresh in an existing directory");
		pin(release, releasePin);
		pin(input, inputPin);
		pin(roster, rosterPin);
		final HashMap<String, String> identities=identities(roster, expected);
		final ArrayList<String> configArgs=new ArrayList<String>();
		configArgs.add("config="+release);
		require(o.containsKey("netmetadata")==o.containsKey("netmetadatasha80"), "Model metadata requires its matching pin");
		for(String key:new String[]{"netmetadata", "netmetadatasha80"}){
			if(o.containsKey(key)){configArgs.add(key+"="+o.get(key));}
		}
		final HashMap<String, String> serving=MagQCAssemblyBatch.parseOptions(configArgs.toArray(new String[configArgs.size()]));
		// This diagnostic uses the same deterministic scalar inference as retained panel comparisons.
		//
		// Sets the process-wide SIMD flags before opening the scorer.
		shared.Shared.SIMD_FMA=false;
		shared.Shared.SIMD_FEED_FORWARD=false;
		long rows=0;
		try(Input reader=new Input(input)){
			final LineParser1 p=new LineParser1('\t');
			byte[] line=reader.next();
			require(line!=null, "Missing captured-vector schema header");
			p.set(line);
			require(p.terms()==2 && p.termEquals("#schema", 0) && p.termEquals("magqc_serving_vectors_v1", 1), "Wrong captured-vector schema");
			line=reader.next();
			require(line!=null, "Missing captured-vector width header");
			p.set(line);
			require(p.terms()==2 && p.termEquals("#inputs", 0), "Wrong captured-vector width header");
			final int width=p.parseInt(1);
			require(width>0, "Captured input width must be positive");
			final MagQCNetworkHarness.Scorer scorer=new MagQCNetworkHarness.Scorer(serving, width);
			require(!scorer.dummy, "Scientific cached readout cannot use a dummy network");
			for(String name:scorer.names){
				require(!name.equals("input_sha80") && !name.equals("row_index") && !name.equals("bin_id"),
					"Model output collides with a report identity field");
			}
			final HashSet<String> seen=new HashSet<String>();
			final float[] raw=new float[width];
			final ByteBuilder report=new ByteBuilder(65536);
			report.append("#source\tcached_raw_composite_vectors\n#vectors_sha80\t").append(inputPin).nl();
			report.append("#release_config_sha80\t").append(releasePin).nl();
			report.append("#roster_sha80\t").append(rosterPin).nl();
			report.append("#feature_regeneration\tfalse\n#serving_semantics\tnative_model_declared_blend_and_error_decoding\n");
			scorer.header(report, serving);
			report.setLength(report.length()-1);
			report.append("\tinput_sha80\n");
			try(Output writer=new Output(partial)){
				for(line=reader.next(); line!=null; line=reader.next()){
					p.set(line);
					require(rows<expected && p.terms()==width+1, "Cached row count or input width differs at row "+rows);
					final String id=p.parseString(0);
					require(!id.isEmpty() && Paths.get(id).isAbsolute() && seen.add(id), "Missing, nonabsolute or duplicate bin identity: "+id);
					final String inputIdentity=identities.get(id);
					require(inputIdentity!=null, "Cached bin is absent from the pinned source roster: "+id);
					for(int i=0; i<width; i++){raw[i]=rawFloat(p, i+1);}
					// Public native API owns the only normalization and serving decode.
					// Its small result snapshot is retained until this row is formatted.
					//
					// The scorer owns normalization and output decoding. The returned snapshot
					// stays valid while we format this row and reuse the raw input buffer.
					final float[] prediction=scorer.evaluateCopy(raw);
					assert(prediction.length==scorer.names.length) : "Native scorer output names must describe every emitted value";
					report.append(rows).tab().append(id);
					for(float value:prediction){report.tab().appendSlow(value);}
					report.tab().append(inputIdentity).nl();
					rows++;
					if(report.length()>=65536){
						writer.writer.print(report);
						report.clear();
					}
				}
				require(rows==expected, "Expected "+expected+" cached rows; observed "+rows);
				if(report.length()>0){writer.writer.print(report);}
			}
			// Validate model identity through the ordinary reader's optional immutable
			// metadata route, avoiding a second bulk hash when metadata is supplied.
			MagQCNetworkHarness.pinned(serving, "net", "netsha80");
		}
		pin(input, inputPin);
		pin(release, releasePin);
		pin(roster, rosterPin);
		// Atomic no-replace publication, as in CellNetWeightBits: a competing
		// destination must fail instead of being overwritten after preflight.
		//
		// Linking requires the final name to remain free even after the initial check.
		Files.createLink(output, partial);
		Files.delete(partial);
		return rows;
	}

	/**
	 * Ordinary captured decimals stay on byte parsing; wide/exponent forms use the native safe fallback.
	 *
	 * Parses a finite raw input value. Plain decimals up to 18 bytes with an
	 * optional leading minus sign use the byte parser. Other fields use the slow double parser and are
	 * converted to a float before the finite-value check.
	 */
	private static float rawFloat(final LineParser1 row, final int column){
		assert(row!=null && column>0) : "Cached numeric fields follow the retained bin identity";
		row.setBounds(column);
		final int a=row.a(), b=row.b();
		final byte[] bytes=row.line();
		boolean simple=b>a && b-a<=18, dot=false, digit=false;
		for(int i=a; simple && i<b; i++){
			final byte c=bytes[i];
			if(c>='0' && c<='9'){digit=true;}
			else if(c=='-' && i==a){}
			else if(c=='.' && !dot){dot=true;}
			else{simple=false;}
		}
		final float value=simple && digit ? Parse.parseFloat(bytes, a, b) : (float)Parse.parseDoubleSlow(bytes, a, b);
		require(Float.isFinite(value), "Nonfinite cached input at column "+column);
		return value;
	}

	/**
	 * Joins declared provenance only; no roster truth/taxonomy field enters inference.
	 *
	 * The report takes only the declared path and digest suffix, with one unique
	 * absolute FASTA path per expected row. The scorer takes the captured vector values.
	 */
	private static HashMap<String, String> identities(final String path, final long expected) throws IOException{
		assert(expected>0) : "The exact observation count bounds the retained identity map";
		require(Paths.get(path).isAbsolute(), "The pinned roster path must be absolute");
		final HashMap<String, String> result=new HashMap<String, String>();
		final LineParser1 p=new LineParser1('\t');
		try(Input in=new Input(path)){
			final byte[] header=in.next();
			require(header!=null, "Missing roster header");
			p.set(header);
			int fasta=-1, pin=-1;
			final int width=p.terms();
			for(int i=0; i<width; i++){
				if(p.termEquals("fasta", i)){
					require(fasta<0, "Duplicate roster FASTA column");
					fasta=i;
				}
				if(p.termEquals("accepted_fasta_sha80", i)){
					require(pin<0, "Duplicate roster identity column");
					pin=i;
				}
			}
			require(fasta>=0 && pin>=0, "Roster must identify original FASTA paths and accepted hashes");
			for(byte[] line=in.next(); line!=null; line=in.next()){
				p.set(line);
				require(p.terms()==width && result.size()<expected, "Unexpected roster width or row count");
				final String name=p.parseString(fasta), identity=p.parseString(pin);
				require(Paths.get(name).isAbsolute() && result.put(name, identity)==null, "Duplicate or nonabsolute roster path");
				DigestSuffix.requireSuffix(identity, name);
			}
		}
		require(result.size()==expected, "Roster must contain exactly the requested observation set");
		return result;
	}

	/**
	 * Standard config expansion without PreParser's early output redirection.
	 *
	 * Validates this command's option names. The report stream opens after input and
	 * output checks.
	 */
	private static HashMap<String, String> options(final String[] args){
		assert(args!=null) : "CLI parsing cannot bind an absent argument list";
		final HashMap<String, String> result=new HashMap<String, String>();
		for(String arg:Parser.parseConfig(args)){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected key=value option");
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT), value=arg.substring(equals+1);
			require(KEYS.contains(key) && !value.isEmpty() && result.put(key, value)==null, "Unknown, empty or duplicate option: "+key);
		}
		return result;
	}
	private static String need(final HashMap<String, String> values, final String key){
		final String value=values.get(key);
		require(value!=null && !value.isEmpty(), "Required option: "+key);
		return value;
	}
	private static void pin(final String path, final String expected) throws IOException{
		DigestSuffix.requireSuffix(expected, path);
		require(DigestSuffix.file(path).equals(expected), "Input identity changed: "+path);
	}
	private static void require(final boolean condition, final String message){if(!condition){throw new IllegalArgumentException(message);}}

	/** Turns reader errors reported at close into a failed readout. */
	private static final class Input implements AutoCloseable{
		Input(final String path){file=ByteFile.makeByteFile(path, false);}
		byte[] next(){return file.nextLine();}
		@Override public void close() throws IOException{if(file.close()){throw new IOException("Cached input read failed");}}
		final ByteFile file;
	}
	/** Drains the writer before publication and propagates its reported failure. */
	private static final class Output implements AutoCloseable{
		Output(final Path path){
			writer=new ByteStreamWriter(path.toString(), false, false, true);
			writer.start();
		}
		@Override public void close() throws IOException{if(writer.poisonAndWait()){throw new IOException("Cached readout write failed");}}
		final ByteStreamWriter writer;
	}
	private static final HashSet<String> KEYS=new HashSet<String>(Arrays.asList(
		"release", "releasesha80", "in", "insha80", "roster", "rostersha80", "out", "rows", "netmetadata", "netmetadatasha80"));
	private MagQCCachedReadout(){}
}
