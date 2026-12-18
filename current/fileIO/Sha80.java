package fileIO;

import java.io.BufferedInputStream;
import java.io.FilterInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Locale;
import java.util.Objects;
import java.util.zip.GZIPInputStream;

import parse.Parser;
import parse.PreParser;
import shared.Shared;
import stream.FastaStreamerZT;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ListNum;

/**
 * Reusable stored-byte and sequence-content sha80. Byte output matches the
 * canonical Rust utility: last20lowercase hex of SHA-256,then newline. Sequence
 * content ignores headers,qualities,wrapping and record order, retaining exact
 * sequence bytes/orientation and duplicate multiplicity. Full digest text is
 * never constructed. The API serves callers inside their existing JVM.
 *
 * Computes SHA-256 suffixes for stored bytes, native byte lines, and sequence
 * content. Raw CLI output matches the canonical Rust utility. It writes the
 * final 20 lowercase hexadecimal characters followed by a newline.
 * Sequence mode ignores headers, qualities, wrapping, and record order. It
 * retains literal sequence bytes, orientation, and duplicate multiplicity.
 * The API can be used directly inside an existing JVM and renders only the
 * final ten digest bytes as text.
 *
 * @author Brian Bushnell, Collei
 */
public final class Sha80{

	public static void main(final String[] args) throws Exception{
		final PreParser pre=new PreParser(args, Sha80.class, false);
		try{run(pre.args, System.out);}
		finally{Shared.closeStream(pre.outstream);}
	}

	/**
	 * Repeated in= arguments batch files in one JVM; each result occupies one line.
	 *
	 * Writes one line per input in argument order. Raw mode is the default and
	 * accepts {@code bytes} as an alias. Semantic mode uses the native line
	 * reader. Sequence mode also accepts {@code details=t} to append the
	 * record count, base count, sum, and XOR as tab-separated fields.
	 * Repeat {@code in=} to batch several files in one JVM.
	 *
	 * @param args input paths and options, with standard config expansion
	 * @param out caller-owned output stream
	 * @throws Exception if input processing or output fails
	 */
	public static void run(final String[] args, final PrintStream out) throws Exception{
		require(args!=null && out!=null, "Hash arguments and output stream required");
		String mode="raw";
		boolean details=false;
		final ArrayList<String> paths=new ArrayList<String>();
		for(String arg:Parser.parseConfig(args)){
			final int eq=arg.indexOf('=');
			if(eq<0){
				paths.add(arg);
				continue;
			}
			final String key=arg.substring(0, eq).toLowerCase(Locale.ROOT), value=arg.substring(eq+1);
			if(key.equals("in")){
				require(!value.isEmpty(), "Hash input path must not be empty");
				paths.add(value);
			}else if(key.equals("mode")){
				mode=value.toLowerCase(Locale.ROOT);
			}else if(key.equals("details")){
				require(value.equals("t") || value.equals("f"), "details=t|f required");
				details=value.equals("t");
			}else{throw new IllegalArgumentException("Unknown sha80 option: "+key);}
		}
		if(mode.equals("bytes")){mode="raw";}// Retain the original explicit byte-mode spelling.
		require(!paths.isEmpty() && (mode.equals("raw") || mode.equals("semantic") || mode.equals("sequence")), "Use mode=raw|semantic|sequence and one or more in=FILE");
		require(!details || mode.equals("sequence"), "details=t applies to sequence fingerprints");
		for(String path:paths){
			if(mode.equals("raw")){
				out.println(file(path));
			}else if(mode.equals("semantic")){
				out.println(semantic(path));
			}else{
				final Fingerprint f=sequence(Paths.get(path), null, -1);
				out.print(f.sha80());
				if(details){out.print("\t"+f.contigs+"\t"+f.bases+"\t"+f.sum()+"\t"+f.xor());}
				out.println();
			}
		}
		require(!out.checkError(), "sha80 output failed");
	}

	/*--------------------------------------------------------------*/
	/*----------------        Stored Bytes          ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Hashes arbitrary stored bytes; gzip is not decoded in byte mode.
	 *
	 * Hashes the exact bytes at the literal file path, including stored gzip bytes.
	 */
	public static String file(final String path){return file(path, digest(), new byte[1<<20]);}
	/**
	 * Caller-owned digest/buffer avoids allocation for repeated hashes in one JVM.
	 *
	 * Hashes a file using caller-owned scratch for repeated reads.
	 * Reusing the digest and buffer avoids allocating them for each file.
	 * The digest is reset before reading and after a read failure.
	 * Reserve both scratch objects for this call until it returns.
	 *
	 * @param path the literal file path
	 * @param md SHA-256 digest to reset and use
	 * @param buffer nonempty scratch buffer for input bytes
	 * @return the 20-character lowercase digest suffix
	 */
	public static String file(final String path, final MessageDigest md, final byte[] buffer){
		require(md!=null && "SHA-256".equalsIgnoreCase(md.getAlgorithm()) && buffer!=null && buffer.length>0, "SHA-256 digest and nonempty hash buffer required");
		md.reset();
		try(InputStream in=ReadWrite.getRawFileInputStream(path, false)){
			for(int n=in.read(buffer); n>=0; n=in.read(buffer)){if(n>0){md.update(buffer, 0, n);}}
			final byte[] value=md.digest();
			assert(value.length==32) : "SHA-256 must supply32bytes before taking the canonical sha80 suffix (DigestSuffix.file contract)";
			return suffix(value);
		}catch(Exception e){md.reset();throw new RuntimeException("Failed to hash "+path, e);}
	}
	/** Hashes the supplied in-memory bytes. */
	public static String bytes(final byte[] bytes){
		require(bytes!=null, "Hash byte array required");
		return suffix(digest().digest(bytes));
	}

	/**
	 * SEMANTIC hashes native ByteFile1-emitted lines in order, including empty
	 * lines. Frame: ASCII bbtools_semantic_lines_v1 plus LF, then for each line
	 * an eight-byte big-endian byte length followed by the exact returned bytes.
	 * This distinguishes [ab,c] from [a,bc] without inventing text normalization.
	 * Native ByteFile removes LF and one CR before LF, but retains a lone CR or
	 * unterminated final CR. A final LF alone creates no extra line; another LF
	 * does. Headers, wrapping, empty lines, order and all returned bytes matter.
	 *
	 * Hashes the exact lines returned by {@link ByteFile1}, in order.
	 * The digest starts with ASCII {@code bbtools_semantic_lines_v1} and LF.
	 * Each line contributes its eight-byte big-endian length followed by its
	 * bytes, so empty lines and boundaries between lines affect the result.
	 * The reader removes LF and one preceding CR. It keeps lone CR bytes
	 * and an unterminated final CR. A final LF terminates the last line, and
	 * another LF adds an empty line. Headers, wrapping, spaces, and case are
	 * included in the returned bytes.
	 */
	public static String semantic(final String path){
		final MessageDigest md=digest();
		md.update(SEMANTIC_DOMAIN);
		final byte[] length=new byte[8];
		final ByteFile reader=ByteFile.makeByteFile1(path, false);
		Throwable failure=null;
		try{
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				long n=line.length;
				for(int i=7; i>=0; i--){
					length[i]=(byte)n;
					n>>>=8;
				}
				md.update(length);
				md.update(line);
			}
		}catch(RuntimeException | Error t){failure=t;throw t;}
		finally{
			try{if(reader.close()){throw new IllegalStateException("Native byte-line reader failed: "+path);}}
			catch(RuntimeException | Error t){if(failure==null){throw t;}if(t!=failure){failure.addSuppressed(t);}}
		}
		return suffix(md.digest());
	}
	/** Constructs only the last ten digest bytes as text. */
	public static String suffix(final byte[] digest){
		require(digest!=null && digest.length>=10, "Digest must contain at least ten bytes");
		final char[] out=new char[20];
		for(int i=0; i<10; i++){
			final int b=digest[digest.length-10+i]&255;
			out[2*i]=HEX[b>>>4];
			out[2*i+1]=HEX[b&15];
		}
		return new String(out);
	}

	/*--------------------------------------------------------------*/
	/*----------------      Sequence Content        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Native FASTA/FASTQ Streamer fingerprint. FASTA computes its stored digest
	 * below decompression in the same physical pass. FASTQ uses the native factory;
	 * an optional stored-byte pin then requires one separate raw-byte pass because
	 * that reader does not expose a supplied-stream seam. Standalone FASTQ sequence
	 * mode has no stored pin and does not perform that extra pass. Names without a
	 * recognized FASTA/FASTQ extension receive the native content-prefix probe;
	 * declared FASTA paths avoid that probe and retain their single physical pass.
	 *
	 * Fingerprints literal sequence content from a regular, nonempty FASTA or FASTQ
	 * file, plain or gzip. The native reader must preserve case and symbols.
	 * FASTA computes the stored digest below decompression during the same read.
	 * FASTQ uses the native factory and reads the stored bytes separately only
	 * when the caller supplies a digest suffix. Unrecognized extensions trigger
	 * the native content probe. The reader compares the stored size, modification time, and file key after reading.
	 * The native FASTQ reader has no supplied-stream entry point.
	 *
	 * @param file sequence file to read
	 * @param expectedPin expected stored-byte digest suffix, or null to skip that comparison
	 * @param expectedBytes expected stored size, with a negative value to skip that comparison
	 * @return the sequence fingerprint and the observed stored size
	 * @throws Exception if the format, file identity, or sequence read fails validation
	 */
	public static Fingerprint sequence(final Path file, final String expectedPin, final long expectedBytes) throws Exception{
		require(!Read.TO_UPPER_CASE && !Read.LOWER_CASE_TO_N && !Read.DOT_DASH_X_TO_N && !Read.IUPAC_TO_N && !Read.U_TO_T
			&& !Read.SKIP_SLOW_VALIDATION && Read.JUNK_MODE==Read.CRASH_JUNK, "Sequence sha80 requires case/symbol-preserving native reader defaults");
		final BasicFileAttributes before=attributes(file);
		require(before.isRegularFile() && before.size()>0 && (expectedBytes<0 || before.size()==expectedBytes), "Sequence input must be a nonempty regular file with its expected stored size: "+file);
		final String name=file.toString();
		final boolean probe=!FileFormat.hasFastaOrFastqExtension(name);
		final FileFormat ff=FileFormat.testInput(name, FileFormat.FASTA, null, false, probe);
		require(ff.fasta() || ff.fastq(), "Sequence sha80 accepts FASTA or FASTQ: "+file);
		require(ff.raw() || ff.gzip(), "Sequence sha80 supports plain or gzip compression only: "+file);
		final Fingerprint result;
		if(ff.fasta()){
			final MessageDigest rawDigest=digest();
			try(DigestInputStream raw=new DigestInputStream(new BufferedInputStream(ReadWrite.getRawFileInputStream(name, false), 1<<20), rawDigest)){
				final InputStream borrowed=new FilterInputStream(raw){@Override public void close(){}};
				final InputStream decoded=ff.gzip() ? new GZIPInputStream(borrowed, 65536) : borrowed;
				final ByteFile bytes=new ByteFile1(ff, decoded);
				result=consume(new FastaStreamerZT(ff, 0, -1, bytes));
				// Native EOF closes the borrowed reader. Include any remaining stored tail
				// without reopening the file, before the owning raw stream closes.
				final byte[] tail=new byte[65536];
				while(raw.read(tail)>=0){}
			}
			result.storedSha80=suffix(rawDigest.digest());
		}else{
			result=consume(StreamerFactory.makeStreamer(ff, 0, true, -1, false, true, 0));
			if(expectedPin!=null){result.storedSha80=file(file.toString());}
		}
		if(expectedPin!=null){require(expectedPin.matches("[0-9a-f]{20}") && expectedPin.equals(result.storedSha80), "Stored sequence-file digest differs: "+file);}
		require(result.contigs>0 && same(before, attributes(file)), "Sequence input is empty or changed during fingerprinting: "+file);
		result.storedBytes=before.size();
		return result;
	}

	private static Fingerprint consume(final Streamer reader){
		require(reader!=null, "A native sequence Streamer is required");final Fingerprint result=new Fingerprint();Throwable failure=null;
		try{
			reader.start();
			for(ListNum<Read> list=reader.nextList(); list!=null; list=reader.nextList()){
				for(Read r:list.list){require(r!=null, "Native sequence stream returned a null record");result.add(r.bases);if(r.mate!=null){result.add(r.mate.bases);}}
			}
		}catch(RuntimeException | Error t){failure=t;throw t;}
		finally{try{reader.close();}catch(RuntimeException | Error t){if(failure==null){throw t;}if(t!=failure){failure.addSuppressed(t);}}}
		require(!reader.errorState(), "Native sequence Streamer reported an input error");return result;
	}

	/**
	 * Order-insensitive multiset of per-record sha80 values. Sum modulo2^80 and
	 * counts retain duplicate multiplicity that XOR alone loses. No strand folding,
	 * case conversion, ambiguity masking or sequence trimming occurs.
	 *
	 * Accumulates an order-independent fingerprint of the literal sequence records.
	 * Record and base counts, the sum modulo 2<sup>80</sup>, and the XOR of the
	 * per-record digest suffixes form the summary. Counts and the sum preserve
	 * duplicate contributions even when those contributions cancel in the XOR.
	 * Use one accumulator per reader or worker.
	 */
	public static final class Fingerprint{
		/**
		 * Adds one nonempty record after validating its literal sequence symbols.
		 * Counter overflow throws after updating the sum and XOR. Discard the
		 * accumulator if this happens.
		 *
		 * @throws ArithmeticException if a record or base counter overflows
		 */
		public void add(final byte[] sequence){
			require(sequence!=null && sequence.length>0, "A contig fingerprint requires nonempty sequence");
			for(byte b:sequence){require(b>0 && b<ALLOWED.length && ALLOWED[b], "Unsupported sequence symbol; sequence sha80 never silently replaces bases");}
			final byte[] hash=md.digest(sequence);
			int high=0;
			long low=0;
			for(int i=22; i<24; i++){high=(high<<8)|(hash[i]&255);}
			for(int i=24; i<32; i++){low=(low<<8)|(hash[i]&255L);}
			final long before=sumLow;
			sumLow+=low;
			sumHigh=(sumHigh+high+(Long.compareUnsigned(sumLow, before)<0 ? 1 : 0))&65535;
			xorHigh^=high;
			xorLow^=low;
			contigs=Math.addExact(contigs, 1);
			bases=Math.addExact(bases, sequence.length);
		}
		/** Compares accumulated record and base counts, sum, and XOR. */
		public boolean same(final Fingerprint other){return other!=null && contigs==other.contigs && bases==other.bases && sumLow==other.sumLow && sumHigh==other.sumHigh && xorLow==other.xorLow && xorHigh==other.xorHigh;}
		public String sum(){return hex(sumHigh, sumLow);}
		public String xor(){return hex(xorHigh, xorLow);}
		/** Domain-separated sha80 of the complete canonical multiset summary. */
		public String sha80(){return bytes(("bbtools_sequence_multiset_v1\n"+NORMALIZATION+"\n"+contigs+"\n"+bases+"\n"+sum()+"\n"+xor()+"\n").getBytes(StandardCharsets.US_ASCII));}
		@Override public String toString(){return "contigs="+contigs+",bases="+bases+",sum80="+sum()+",xor80="+xor();}
		private static String hex(final int high, final long low){return String.format(Locale.ROOT, "%04x%016x", high, low);}
		public long contigs, bases, storedBytes;
		/** Stored-byte digest for FASTA and for FASTQ with a supplied pin. */
		public String storedSha80;
		private long sumLow, xorLow;private int sumHigh, xorHigh;private final MessageDigest md=digest();
	}

	/*--------------------------------------------------------------*/
	/*----------------         Utilities            ----------------*/
	/*--------------------------------------------------------------*/

	private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(Exception e){throw new IllegalStateException("SHA-256 is unavailable", e);}}
	private static BasicFileAttributes attributes(final Path p) throws IOException{return Files.readAttributes(p, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);}
	private static boolean same(final BasicFileAttributes a, final BasicFileAttributes b){return b.isRegularFile() && a.size()==b.size() && a.lastModifiedTime().equals(b.lastModifiedTime()) && Objects.equals(a.fileKey(), b.fileKey());}
	private static void require(final boolean ok, final String why){if(!ok){throw new IllegalArgumentException(why);}}
	private Sha80(){}
	public static final String NORMALIZATION="case_sensitive_sequence_bytes;ignore_headers_wrapping_record_order;no_reverse_complement_no_symbol_replacement";
	private static final char[] HEX="0123456789abcdef".toCharArray();
	private static final byte[] SEMANTIC_DOMAIN="bbtools_semantic_lines_v1\n".getBytes(StandardCharsets.US_ASCII);
	private static final String ALPHABET="ACGTURYSWKMBDHVNXacgturyswkmbdhvnx.-";
	private static final boolean[] ALLOWED=new boolean[128];
	static{for(int i=0; i<ALPHABET.length(); i++){ALLOWED[ALPHABET.charAt(i)]=true;}}
}
