package prot;

import java.nio.charset.StandardCharsets;

import parse.LineParser1;
import structures.ByteBuilder;

/**
 * Text only at the retained replay boundary; numeric and geometry grammars stay with their owners.
 * Capture fields use UTF8 with uppercase escapes for percent and C0/DEL bytes.
 * Raw TSV terms use strict UTF8 without those controls; percent, spaces and underscores are literal.
 * ByteFile1 owns framing: LF/CRLF are stripped, a final row may omit LF, and a lone CR is invalid payload.
 *
 * C0 means bytes 0..31 and DEL means 127. Helpers borrow input bytes for the call.
 * Callers keep parser and mutable output/scratch exclusive. Returned strings
 * are independent of later scratch reuse.
 *
 * @author Brian Bushnell, Collei
 */
public final class MagQCReplayText{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Static boundary helpers require no instance. */
	private MagQCReplayText(){}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Decodes one retained raw term; empty metadata is permitted, required identities are checked by callers.
	 *
	 * Leaves the parser bounds at the selected field. Percent escapes remain literal.
	 *
	 * @param parser Nonnull parser holding the current row
	 * @param field Existing zero-based field index
	 * @return The decoded field, including an empty string for an empty field
	 * @throws IllegalArgumentException If the selected bytes violate the raw-text grammar
	 */
	public static String term(final LineParser1 parser, final int field){
		parser.setBounds(field); return term(parser.line(), parser.a(), parser.b());
	}
	/** Decodes a validated raw UTF8 term from a half-open byte range.
	 * Spaces, underscores and percent signs retain their literal values.
	 * @param line Nonnull borrowed source bytes
	 * @param from Inclusive byte offset
	 * @param to Exclusive byte offset; may equal from
	 * @return Decoded text with no trimming or normalization
	 * @throws IllegalArgumentException If the range, UTF8 or raw control bytes are invalid
	 */
	public static String term(final byte[] line, final int from, final int to){
		codepoints(line, from, to, false); return new String(line, from, to-from, StandardCharsets.UTF_8);
	}

	/**
	 * Counts Unicode scalars without allocating, retaining the production NPY width contract.
	 *
	 * A supplementary scalar counts once, independently of its UTF8 or UTF16 width.
	 *
	 * @param line Nonnull borrowed source bytes
	 * @param from Inclusive byte offset
	 * @param to Exclusive byte offset
	 * @return Scalar count, or zero for an empty range
	 * @throws IllegalArgumentException If the range, UTF8 or raw control bytes are invalid
	 */
	public static int termCodepoints(final byte[] line, final int from, final int to){return codepoints(line, from, to, false);}

	/**
	 * Validates a parsed line, allowing TAB separators but no raw CR, LF or other C0/DEL payload.
	 *
	 * An empty row passes this text check. Callers validate column counts, escapes
	 * and field grammars.
	 *
	 * @param line Nonnull row bytes after the reader removes line framing
	 * @throws IllegalArgumentException If UTF8 or permitted row-byte rules are violated
	 */
	public static void line(final byte[] line){codepoints(line, 0, line.length, true);}

	/** Shared UTF8 scalar validation/counting over [from,to). Rejects overlong forms,
	 * surrogates, values above U+10FFFF and malformed/truncated sequences. The tabs
	 * switch permits ASCII TAB for whole-row validation only.
	 */
	private static int codepoints(final byte[] line, final int from, final int to, final boolean tabs){
		require(line!=null && from>=0 && to>=from && to<=line.length, "Retained text range must stay within its source bytes");
		int count=0, at=from;
		while(at<to){
			final int first=line[at++]&255; int value, tail, minimum;
			if(first<128){
				require((first>=32 && first!=127) || (tabs && first=='\t'), "Raw retained TSV cannot contain C0/DEL controls"); count++; continue;
			}
			if(first>=0xc2 && first<=0xdf){
				value=first&31; tail=1; minimum=128;
			}else if(first>=0xe0 && first<=0xef){
				value=first&15; tail=2; minimum=2048;
			}else if(first>=0xf0 && first<=0xf4){
				value=first&7; tail=3; minimum=65536;
			}else{
				throw new IllegalArgumentException("Retained text has an invalid UTF8 leading byte");
			}
			require(at+tail<=to, "Retained text has a truncated UTF8 scalar");
			for(int i=0; i<tail; i++){
				final int next=line[at++]&255; require((next&0xc0)==0x80, "Retained text has an invalid UTF8 continuation byte"); value=(value<<6)|(next&63);
			}
			require(value>=minimum && value<=0x10ffff && (value<0xd800 || value>0xdfff), "Retained text has an overlong, surrogate or out-of-range UTF8 scalar"); count++;
		}
		return count;
	}

	/**
	 * Appends validated scalar UTF8 directly, avoiding ByteBuilder's legacy char-to-byte cast.
	 *
	 * Percent stays literal. ASCII C0/DEL and unpaired UTF16 surrogates are rejected.
	 * An error can leave a valid prefix appended to the original output.
	 *
	 * @param out Nonnull caller-owned destination
	 * @param value Nonnull text; an empty string appends nothing
	 * @return The same destination
	 * @throws IllegalArgumentException If either argument is null or text is invalid
	 */
	public static ByteBuilder appendTerm(final ByteBuilder out, final String value){return append(out, value, false);}
	/** Appends capture text, escaping only '%' and ASCII C0/DEL as uppercase %HH.
	 * Other scalars are written directly as UTF8. A null value is a no-op and returns
	 * out without validating it; null and empty values therefore contribute no bytes.
	 * An error in nonnull text can leave an appended valid prefix.
	 * @param out Caller-owned destination; required when value is nonnull
	 * @param value Text to encode, or null to leave the destination untouched
	 * @return The supplied destination, including null for the null-value no-op
	 * @throws IllegalArgumentException If nonnull text has no destination or invalid surrogates
	 */
	public static ByteBuilder appendCapture(final ByteBuilder out, final String value){return value==null ? out : append(out, value, true);}
	/** Validates UTF16 scalar boundaries while emitting UTF8 incrementally.
	 * Capture mode escapes structural ASCII bytes; raw mode rejects their controls.
	 */
	private static ByteBuilder append(final ByteBuilder out, final String value, final boolean capture){
		require(out!=null && value!=null, "Retained text needs an explicit destination and value");
		for(int i=0; i<value.length(); i++){
			int c=value.charAt(i);
			if(c>=0xd800 && c<=0xdbff){
				require(i+1<value.length() && Character.isLowSurrogate(value.charAt(i+1)), "Retained text has an unpaired high surrogate");
				c=Character.toCodePoint((char)c, value.charAt(++i));
			}else{require(c<0xdc00 || c>0xdfff, "Retained text has an unpaired low surrogate");}
			if(capture && (c=='%' || c<32 || c==127)){
				out.append('%').append(HEX[c>>>4]).append(HEX[c&15]);
			}else if(c<128){
				require(c>=32 && c!=127, "Raw retained TSV cannot contain C0/DEL controls"); out.append((byte)c);
			}else if(c<2048){
				out.append((byte)(0xc0|(c>>>6))).append((byte)(0x80|(c&63)));
			}else if(c<65536){
				out.append((byte)(0xe0|(c>>>12))).append((byte)(0x80|((c>>>6)&63))).append((byte)(0x80|(c&63)));
			}else{
				out.append((byte)(0xf0|(c>>>18))).append((byte)(0x80|((c>>>12)&63))).append((byte)(0x80|((c>>>6)&63))).append((byte)(0x80|(c&63)));
			}
		}
		return out;
	}

	/**
	 * Uses caller-owned scratch only for escaped fields; malformed bytes never become replacement characters.
	 *
	 * Each percent sign must start an uppercase escape for percent, C0 or DEL.
	 * Decoding is single-pass. An unescaped field leaves scratch untouched. An
	 * invalid escape may leave partial scratch. The returned string is independent.
	 *
	 * @param line Borrowed encoded bytes
	 * @param from Inclusive byte offset
	 * @param to Exclusive byte offset
	 * @param scratch Reusable destination required when the range contains '%'
	 * @return Decoded text, including an empty string for an empty range
	 * @throws IllegalArgumentException If the range, UTF8, controls or escape grammar are invalid
	 */
	public static String capture(final byte[] line, final int from, final int to, final ByteBuilder scratch){
		codepoints(line, from, to, false);
		int first=from; while(first<to && line[first]!='%'){first++;}
		if(first==to){return new String(line, from, to-from, StandardCharsets.UTF_8);}
		scratch.clear(); scratch.append(line, from, first-from);
		for(int i=first; i<to; i++){
			if(line[i]!='%'){scratch.append(line[i]); continue;}
			require(i+2<to, "Truncated retained capture percent escape");
			final int value=(hex(line[++i])<<4)|hex(line[++i]);
			require(value=='%' || value<32 || value==127, "Retained capture escape must encode a structural byte");
			scratch.append((byte)value);
		}
		// Only ASCII structural bytes can be unescaped, so validated UTF8 scalars cannot change.
		return new String(scratch.array, 0, scratch.length(), StandardCharsets.UTF_8);
	}
	/** Converts one uppercase ASCII hexadecimal digit to its nibble value. */
	private static int hex(final byte c){
		if(c>='0' && c<='9'){return c-'0';} if(c>='A' && c<='F'){return c-'A'+10;}
		throw new IllegalArgumentException("Retained capture escapes require uppercase hexadecimal digits");
	}
	/** Rejects malformed boundary input regardless of the JVM assertion setting. */
	private static void require(final boolean condition, final String why){if(!condition){throw new IllegalArgumentException(why);}}
	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	/** Uppercase ASCII digits used by the canonical structural-byte escape grammar. */
	private static final char[] HEX="0123456789ABCDEF".toCharArray();
}
