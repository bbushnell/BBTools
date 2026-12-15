package prok;

import parse.LineParser1;
import parse.LineParser2;
import structures.ByteBuilder;

/**
 * Versioned exact A48 helpers for R4 B global tables.
 * Raw64 double columns retain every original bit and are opt-in by marker.
 * Reads and writes marker-versioned A48 fields in the R4 B global tables.
 * Family totals v1 encode counters in A48 and keep the delta sum as decimal.
 * Version 2 preserves the delta sum's double bits, and version 3 uses unsigned
 * 24-bit counters and a signed high-24 float for the delta sum. Normalizer
 * moments use raw64, and expected-family ordinals use a one-based encoding.
 *
 * @author Yelan
 */
public final class R4BGlobalTablesA48 {

	/** Emit the exact v1 A48 family_totals marker and canonical legacy header. */
	public static ByteBuilder appendFamilyTotalsHeader(final ByteBuilder bb){
		check(bb!=null, "Missing R4 B family totals destination");
		return bb.append(FAMILY_TOTALS_MARKER).nl().append(R4BStartResources.TOTAL_HEADER).nl();
	}

	/** Emit one v1 family_totals row with dense index and exact nonnegative counters in A48. */
	public static ByteBuilder appendFamilyTotals(final ByteBuilder bb, final int index,
			final String family, final long seen, final long correct, final long deltaSeen,
			final long upstream, final long downstream, final String signedDeltaSum){
		check(bb!=null && index>=0 && family!=null && seen>=0 && correct>=0 && deltaSeen>=0 &&
			upstream>=0 && downstream>=0 && signedDeltaSum!=null, "Invalid R4 B family-total row");
		checkField(family, "family");
		check(!family.equals("."), "Missing family field");
		checkField(signedDeltaSum, "signed_delta_sum");
		return bb.appendA48(index).tab().append(family).tab().appendA48(seen).tab()
			.appendA48(correct).tab().appendA48(deltaSeen).tab().appendA48(upstream).tab()
			.appendA48(downstream).tab().append(signedDeltaSum).nl();
	}

	/** Emit the v2 A48 family_totals marker with raw64 signed_delta_sum. */
	public static ByteBuilder appendFamilyTotalsRaw64Header(final ByteBuilder bb){
		check(bb!=null, "Missing R4 B family totals destination");
		return bb.append(FAMILY_TOTALS_RAW64_MARKER).nl().append(R4BStartResources.TOTAL_HEADER).nl();
	}

	/** Emit the v3 A48 family_totals marker with high-24 signed_delta_sum. */
	public static ByteBuilder appendFamilyTotalsSigned24Header(final ByteBuilder bb){
		check(bb!=null, "Missing R4 B family totals destination");
		return bb.append(FAMILY_TOTALS_SIGNED24_MARKER).nl().append(R4BStartResources.TOTAL_HEADER).nl();
	}

	/** Emit one v2 family_totals row with counts in A48 and signed_delta_sum as raw64. */
	public static ByteBuilder appendFamilyTotalsRaw64(final ByteBuilder bb, final int index,
			final String family, final long seen, final long correct, final long deltaSeen,
			final long upstream, final long downstream, final double signedDeltaSum){
		check(bb!=null, "Missing R4 B family totals destination");
		validateFamilyTotals(index, family, seen, correct, deltaSeen, upstream, downstream, signedDeltaSum,
			"Invalid raw64 R4 B family-total row");
		bb.appendA48(index).tab().append(family).tab().appendA48(seen).tab()
			.appendA48(correct).tab().appendA48(deltaSeen).tab().appendA48(upstream).tab()
			.appendA48(downstream).tab();
		return appendRaw64(bb, signedDeltaSum).nl();
	}

	/** Emit one v3 family_totals row with counts in A48 and signed_delta_sum in signed high-24 A48. */
	public static ByteBuilder appendFamilyTotalsSigned24(final ByteBuilder bb, final int index,
			final String family, final long seen, final long correct, final long deltaSeen,
			final long upstream, final long downstream, final double signedDeltaSum){
		check(bb!=null, "Missing R4 B family totals destination");
		validateFamilyTotals(index, family, seen, correct, deltaSeen, upstream, downstream, signedDeltaSum,
			"Invalid signed24 R4 B family-total row");
		check(seen<=MAX_UNSIGNED24 && correct<=MAX_UNSIGNED24 && deltaSeen<=MAX_UNSIGNED24 &&
			upstream<=MAX_UNSIGNED24 && downstream<=MAX_UNSIGNED24,
			"Signed24 R4 B family-total counters must fit in exact unsigned24 A48 fields");
		bb.appendA48(index).tab().append(family).tab().appendA48(seen).tab()
			.appendA48(correct).tab().appendA48(deltaSeen).tab().appendA48(upstream).tab()
			.appendA48(downstream).tab();
		return bb.appendFloatA48High24((float)signedDeltaSum).nl();
	}

	private static void validateFamilyTotals(final int index, final String family, final long seen,
			final long correct, final long deltaSeen, final long upstream, final long downstream,
			final double signedDeltaSum, final String message){
		check(index>=0 && family!=null && seen>=0 && correct>=0 && correct<=seen &&
			deltaSeen>=0 && deltaSeen<=seen && upstream>=0 && downstream>=0 &&
			downstream<=deltaSeen && upstream<=deltaSeen-downstream &&
			Double.isFinite(signedDeltaSum) && (deltaSeen>0 || signedDeltaSum==0),
			message);
		checkField(family, "family");
		check(!family.equals("."), "Missing family field");
	}

	/** Emit the exact v1 A48 normalizer marker and canonical legacy header. */
	public static ByteBuilder appendNormalizerHeader(final ByteBuilder bb, final String legacyMarker){
		check(bb!=null && legacyMarker!=null, "Missing R4 B normalizer destination or legacy marker");
		checkLine(legacyMarker, "legacy normalizer marker");
		return bb.append(NORMALIZER_MARKER).nl().append(legacyMarker).nl()
			.append("feature\tpresent\tmean\tpopulation_sd_floor_0.001").nl();
	}

	/** Emit one v1 normalizer row with support in A48 and mean/SD as raw64. */
	public static ByteBuilder appendNormalizer(final ByteBuilder bb, final String feature,
			final long present, final double mean, final double sd){
		check(bb!=null && feature!=null && present>=0 && Double.isFinite(mean) &&
			Double.isFinite(sd) && sd>=0.001, "Invalid raw64 R4 B normalizer row");
		checkField(feature, "normalizer feature");
		bb.append(feature).tab().appendA48(present).tab();
		appendRaw64(bb, mean).tab();
		return appendRaw64(bb, sd).nl();
	}

	/** Emit the exact v1 A48 expected-map marker and canonical legacy header. */
	public static ByteBuilder appendExpectedHeader(final ByteBuilder bb){
		check(bb!=null, "Missing expected HEADS destination");
		return appendExpectedMarker(bb).nl().append(R4BStartResources.EXPECTED_HEADER).nl();
	}

	/** Emit the exact v1 A48 expected-map marker without its header. */
	public static ByteBuilder appendExpectedMarker(final ByteBuilder bb){
		check(bb!=null, "Missing expected HEADS destination");
		return bb.append(EXPECTED_MARKER);
	}

	/** Emit one v1 expected-map row with ordinals stored as +1 A48 values so -1 maps to 0. */
	public static ByteBuilder appendExpected(final ByteBuilder bb, final int tail,
			final String tailId, final int best, final String bestId, final long support,
			final int runner, final String runnerId, final long runnerSupport,
			final long supportGap, final boolean ambiguous){
		check(bb!=null && tail>=0 && best>=-1 && best<Integer.MAX_VALUE && runner>=-1 &&
			runner<Integer.MAX_VALUE && tailId!=null && bestId!=null &&
			support>=0 && runnerId!=null && runnerSupport>=0 && supportGap>=0 &&
			support>=runnerSupport && supportGap==support-runnerSupport &&
			ambiguous==(support>0 && support==runnerSupport) &&
			(best>=0)==(support>0) && (runner>=0)==(runnerSupport>0) &&
			(best<0 || runner<0 || best!=runner && (support!=runnerSupport || best<runner)) &&
			tailId.length()>0 && !tailId.equals(".") &&
			(best<0)==bestId.equals(".") && (runner<0)==runnerId.equals("."),
			"Invalid expected-HEADS row");
		checkField(tailId, "tail_family_id");
		checkField(bestId, "expected_head_family_id");
		checkField(runnerId, "runner_up_head_family_id");
		return bb.appendA48(tail).tab().append(tailId).tab().appendA48(best+1).tab()
			.append(bestId).tab().appendA48(support).tab().appendA48(runner+1).tab()
			.append(runnerId).tab().appendA48(runnerSupport).tab().appendA48(supportGap)
			.tab().append(ambiguous).nl();
	}

	/** Parse an exact nonnegative int using the encoding selected by the table marker. */
	public static int parseInt(final LineParser1 parser, final int term, final boolean a48){
		return a48 ? parseIntA48(parser, term) : parser.parseInt(term);
	}

	/** Parse an exact nonnegative long using the encoding selected by the table marker. */
	public static long parseLong(final LineParser1 parser, final int term, final boolean a48){
		return a48 ? parseLongA48(parser, term) : parser.parseLong(term);
	}

	/** Parse a v3 exact unsigned 24-bit counter while preserving legacy wide counters elsewhere. */
	public static long parseUnsigned24(final LineParser1 parser, final int term){
		final long value=parseLongA48(parser, term);
		check(value<=MAX_UNSIGNED24, "A48 unsigned24 counter field exceeds 24 bits");
		return value;
	}

	/** Parse an A48 ordinal+1 field, restoring the 0 sentinel to the runtime -1 sentinel. */
	public static int parseOrdinalPlusOne(final LineParser1 parser, final int term){
		final int encoded=parseIntA48(parser, term);
		return encoded-1;
	}

	/** Parse a fixed-width raw64 double emitted by appendRaw64, finite in 11 A48 symbols. */
	public static double parseRaw64(final LineParser1 parser, final int term){
		final int length=parser.setBounds(term);
		final byte[] line=parser.line();
		check(length==11, "Raw64 A48 double field must have 11 symbols");
		final int first=line[parser.a()]-48;
		check(first>=0 && first<16, "Raw64 A48 double field exceeds 64 bits");
		long bits=first;
		for(int i=parser.a()+1; i<parser.b(); i++){
			final int digit=line[i]-48;
			check(digit>=0 && digit<64, "Malformed raw64 A48 double field");
			bits=(bits<<6)|digit;
		}
		final double value=Double.longBitsToDouble(bits);
		check(Double.isFinite(value), "Raw64 A48 double field must be finite");
		return value;
	}

	/** Decode a signed_delta_sum field according to the accepted family_totals marker version. */
	public static double parseSignedDeltaSum(final LineParser1 parser, final int term, final int a48Version){
		if(a48Version==2){return parseRaw64(parser, term);}
		if(a48Version==3){
			parser.setBounds(term);
			return LineParser2.parseFloatA48High24(parser.line(), parser.a(), parser.b());
		}
		return Double.parseDouble(parser.parseString(term));
	}

	/** Detect the exact supported family_totals marker and reject unsupported A48 versions. */
	public static boolean isFamilyTotalsMarker(final byte[] line){
		final boolean exact=familyTotalsVersion(line)>0;
		return exact;
	}

	/** Return 0 for legacy family_totals rows, 1 for count-only A48, 2 for raw64 A48, 3 for signed24 A48. */
	public static int familyTotalsVersion(final byte[] line){
		if(matches(line, FAMILY_TOTALS_MARKER)){return 1;}
		if(matches(line, FAMILY_TOTALS_RAW64_MARKER)){return 2;}
		if(matches(line, FAMILY_TOTALS_SIGNED24_MARKER)){return 3;}
		check(!startsWith(line, FAMILY_TOTALS_STEM), "Unsupported R4 B family-total A48 marker");
		return 0;
	}

	/** Detect the exact supported raw64 normalizer marker and reject unsupported versions. */
	public static boolean isNormalizerMarker(final byte[] line){
		final boolean exact=matches(line, NORMALIZER_MARKER);
		check(exact || !startsWith(line, NORMALIZER_STEM),
			"Unsupported R4 B normalizer A48 marker");
		return exact;
	}

	/** Detect the exact supported expected-map marker and reject unsupported A48 versions. */
	public static boolean isExpectedMarker(final byte[] line){
		final boolean exact=matches(line, EXPECTED_MARKER);
		check(exact || !startsWith(line, EXPECTED_STEM),
			"Unsupported expected HEADS A48 marker");
		return exact;
	}

	private static int parseIntA48(final LineParser1 parser, final int term){
		final long value=parseLongA48(parser, term);
		check(value<=Integer.MAX_VALUE, "A48 integer field exceeds int range");
		return (int)value;
	}

	private static long parseLongA48(final LineParser1 parser, final int term){
		final int length=parser.setBounds(term);
		final byte[] line=parser.line();
		check(length>=1 && length<=11, "Malformed A48 integer field");
		check(length==1 || line[parser.a()]!='0', "Noncanonical A48 integer field");
		long value=0;
		for(int i=parser.a(); i<parser.a()+length; i++){
			final long digit=line[i]-48;
			check(digit>=0 && digit<64, "Malformed A48 integer field");
			check(value<=Long.MAX_VALUE>>6, "A48 integer field exceeds signed long range");
			value=(value<<6)|digit;
		}
		return value;
	}

	private static ByteBuilder appendRaw64(final ByteBuilder bb, final double value){
		check(Double.isFinite(value), "Raw64 A48 double field must be finite");
		final long bits=Double.doubleToRawLongBits(value);
		bb.appendA48(bits>>>60);
		final long low=bits&0x0FFFFFFFFFFFFFFFL;
		final int len=low==0 ? 1 : (64-Long.numberOfLeadingZeros(low)+5)/6;
		for(int pad=len; pad<10; pad++){bb.append('0');}
		return bb.appendA48(low);
	}

	private static boolean matches(final byte[] line, final String marker){
		if(line==null || line.length!=marker.length()){return false;}
		for(int i=0; i<line.length; i++){
			if(line[i]!=(byte)marker.charAt(i)){return false;}
		}
		return true;
	}

	private static boolean startsWith(final byte[] line, final String prefix){
		if(line==null || line.length<prefix.length()){return false;}
		for(int i=0; i<prefix.length(); i++){
			if(line[i]!=(byte)prefix.charAt(i)){return false;}
		}
		return true;
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static void checkField(final String text, final String name){
		check(text.length()>0, "Empty "+name+" field");
		for(int i=0; i<text.length(); i++){
			final char c=text.charAt(i);
			check(c!='\t' && c!='\n' && c!='\r', "Delimited "+name+" field");
		}
	}

	private static void checkLine(final String text, final String name){
		check(text.length()>0, "Empty "+name);
		for(int i=0; i<text.length(); i++){
			final char c=text.charAt(i);
			check(c!='\n' && c!='\r', "Multiline "+name);
		}
	}

	private static final String FAMILY_TOTALS_STEM="#r4b_family_totals_a48";
	private static final String FAMILY_TOTALS_PREFIX=FAMILY_TOTALS_STEM+"\t";
	private static final String FAMILY_TOTALS_MARKER=FAMILY_TOTALS_PREFIX+"version=1";
	private static final String FAMILY_TOTALS_RAW64_MARKER=FAMILY_TOTALS_PREFIX+"version=2\tdoubles=raw64";
	private static final String FAMILY_TOTALS_SIGNED24_MARKER=FAMILY_TOTALS_PREFIX+"version=3\tsigned_delta_sum=high24";
	private static final long MAX_UNSIGNED24=0xFFFFFFL;
	private static final String NORMALIZER_STEM="#r4b_normalizer_a48";
	private static final String NORMALIZER_PREFIX=NORMALIZER_STEM+"\t";
	private static final String NORMALIZER_MARKER=NORMALIZER_PREFIX+"version=1\tdoubles=raw64";
	private static final String EXPECTED_STEM="#r4b_tail_expected_head_a48";
	private static final String EXPECTED_PREFIX=EXPECTED_STEM+"\t";
	private static final String EXPECTED_MARKER=EXPECTED_PREFIX+"version=1";
}
