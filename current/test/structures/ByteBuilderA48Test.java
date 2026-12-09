package test.structures;

import java.nio.charset.StandardCharsets;

import parse.LineParser1;
import parse.LineParser2;
import parse.Parse;
import structures.ByteBuilder;

/** Raw A48 floating-point bit roundtrips.
 * @author Yelan
 */
public final class ByteBuilderA48Test{

	/** Verifies ByteBuilder A48 output against both tab-delimited line parsers. */
	public static void main(String[] args){
		if(args.length!=0){throw new IllegalArgumentException("No ByteBuilderA48Test arguments");}
		final long[] bits={0L, Long.MIN_VALUE, Double.doubleToRawLongBits(Double.MIN_VALUE),
			Double.doubleToRawLongBits(-Double.MIN_VALUE), Double.doubleToRawLongBits(1.25),
			Double.doubleToRawLongBits(-2.5), Double.doubleToRawLongBits(Double.POSITIVE_INFINITY),
			Double.doubleToRawLongBits(Double.NEGATIVE_INFINITY), 0x7ff8000000000001L};// Quiet NaN payload.
		final ByteBuilder bb=new ByteBuilder();
		for(int i=0; i<bits.length; i++){
			if(i>0){bb.tab();}
			bb.appendDoubleA48(Double.longBitsToDouble(bits[i]));
		}
		final LineParser1 lp1=new LineParser1('\t');
		lp1.set(bb.toBytes());
		for(int i=0; i<bits.length; i++){
			check(Double.doubleToRawLongBits(lp1.parseDoubleA48(i))==bits[i], "LP1 raw double A48 roundtrip");
		}
		final LineParser2 lp2=new LineParser2('\t');
		lp2.set(bb.toBytes());
		for(int i=0; i<bits.length; i++){
			check(Double.doubleToRawLongBits(lp2.parseDoubleA48())==bits[i], "LP2 streaming raw double A48 roundtrip");
		}
		lp2.set(bb.toBytes());
		for(int i=0; i<bits.length; i++){
			check(Double.doubleToRawLongBits(lp2.parseDoubleA48(i))==bits[i], "LP2 indexed raw double A48 roundtrip");
		}
		checkFloats(lp1, lp2);
		checkRounding();
		checkFiniteGrid();
		checkMalformed();
		System.out.println("BYTE_BUILDER_A48_TEST_PASS checks="+checks);
	}

	private static void checkFloats(final LineParser1 lp1, final LineParser2 lp2){
		final int[] raw={0, 0x80000000, 1, 0x80000001, 0x00010001, 0x807fffff,
			0x00800000, 0x80800000, 0x3f812345, 0xbfa54321, 0x7f7fffff, 0xff7fffff,
			0x7f800000, 0xff800000, 0x7fc00001};
		// Fixed wire values for the original input bits, with low bits omitted at each width.
		final String[] wire18={"0", "P00", "0", "P00", "4", "P7o", "80", "P80", "?h4", "_jE", "Ogo", "ogo"};
		final String[] wire24={"0", "P000", "0", "P000", "40", "P7oo", "800", "P800", "?h4S", "_jE3", "Ogoo", "ogoo"};
		final String[] wire30={"0", "P0000", "0", "P0000", "400", "P7ooo", "8000", "P8000", "?h4SA", "_jE38", "Ogooo", "ogooo"};
		final String[] wire32={"0", "200000", "1", "200001", "@01", "20Oooo", "P000", "20P000", "oPB=5", "2oYD<Q",
			"1oOooo", "3oOooo", "1oP000", "3oP000", "1o`001"};
		final int[] widths={18, 24, 30, 32};
		final String[][] wire={wire18, wire24, wire30, wire32};
		final ByteBuilder field=new ByteBuilder();
		for(int w=0; w<widths.length; w++){
			final int width=widths[w];
			final int shift=32-width;
			for(int i=0; i<wire[w].length; i++){
				final int bits=raw[i];
				final float value=Float.intBitsToFloat(bits);
				final int expected=(bits>>>shift)<<shift;
				final String literal=wire[w][i];
				if(width==32){
					check(field.clear().appendFloatA48(value, width).toString().equals(literal), "Width-aware raw32 A48 wire bytes");
				}
				final byte[] bytes=literal.getBytes(StandardCharsets.US_ASCII);
				check(Float.floatToRawIntBits(Parse.parseFloatA48(bytes, 0, bytes.length, width))==expected,
					"Shared float A48 decoder");
				final byte[] fields=("x\t"+literal+"\ty").getBytes(StandardCharsets.US_ASCII);
				lp1.set(fields);
				lp2.set(fields);
				check(Float.floatToRawIntBits(lp1.parseFloatA48(1, width))==expected, "LP1 indexed float A48 decoder");
				check(Float.floatToRawIntBits(lp2.parseFloatA48(1, width))==expected, "LP2 indexed float A48 decoder");
				check(lp2.parseString().equals("y"), "Indexed float decoder leaves the cursor on the requested field");
				lp2.reset();
				check(lp2.parseString().equals("x"), "Reset permits sequential traversal");
				check(Float.floatToRawIntBits(lp2.parseFloatA48Next(width))==expected, "LP2 sequential float A48 decoder");
				check(lp2.parseString().equals("y"), "Sequential float decoder advances once");
				checkLegacyFloat(lp2, field, fields, literal, value, width, expected);
			}
		}
	}

	private static void checkRounding(){
		final ByteBuilder field=new ByteBuilder();
		for(final int width:new int[]{18, 24, 30}){
			final int unit=1<<(32-width);
			final int half=unit/2;
			for(final int sign:new int[]{0, Integer.MIN_VALUE}){
				checkRounded(field, width, sign, half-1, 0);
				checkRounded(field, width, sign, half, unit);
				checkRounded(field, width, sign, half+1, unit);
				checkRounded(field, width, sign, 0x00800000-half, 0x00800000);
				checkRounded(field, width, sign, 0x3f800000+half-1, 0x3f800000);
				checkRounded(field, width, sign, 0x3f800000+half, 0x3f800000+unit);
				checkRounded(field, width, sign, 0x3f800000+unit+half, 0x3f800000+2*unit);
				checkRounded(field, width, sign, 0x40000000-half, 0x40000000);
				checkRounded(field, width, sign, 0x7f800000-half, 0x7f800000-unit);
				checkRounded(field, width, sign, 0x7f7fffff, 0x7f800000-unit);
			}
		}
	}

	private static void checkRounded(final ByteBuilder field, final int width, final int sign, final int input,
			final int expected){
		final byte[] bytes=field.clear().appendFloatA48(Float.intBitsToFloat(sign|input), width).toBytes();
		final float decoded=Parse.parseFloatA48(bytes, 0, bytes.length, width);
		check(Float.floatToRawIntBits(decoded)==(sign|expected), "Rounded float bits at width "+width+" for "+Integer.toHexString(sign|input));
	}

	/** Uses an independent numerical grid across every finite exponent and both signs. */
	private static void checkFiniteGrid(){
		final ByteBuilder field=new ByteBuilder();
		final int mantissaSpace=1<<23;
		final int[] signs={0, Integer.MIN_VALUE};
		int cases=0;
		for(final int width:new int[]{18, 24, 30}){
			final int unit=1<<(32-width), half=unit/2;
			final int[] offsets={0, 1, half-1, half, half+1, unit-1, unit, unit+half,
				mantissaSpace-unit-1, mantissaSpace-unit, mantissaSpace-half-1, mantissaSpace-half, mantissaSpace-1};
			for(int exponent=0; exponent<255; exponent++){
				final double quantum=Math.scalb(1.0, Math.max(-126, exponent-127)-(width-9));
				for(final int offset:offsets){
					for(final int sign:signs){
						final int raw=sign|(exponent<<23)|offset;
						final float value=Float.intBitsToFloat(raw);
						final double units=Math.abs((double)value)/quantum;
						double nearest=Math.floor(units+0.5)*quantum;
						if(nearest>Float.MAX_VALUE){nearest=Math.floor(units)*quantum;}
						final int expected=Float.floatToRawIntBits((float)Math.copySign(nearest, value));
						field.clear().appendFloatA48(value, width);
						final float decoded=Parse.parseFloatA48(field.array, 0, field.length(), width);
						if(Float.floatToRawIntBits(decoded)!=expected){
							throw new AssertionError("Numeric A48 grid mismatch at width "+width+" for "+Integer.toHexString(raw));
						}
						cases++;
					}
				}
			}
		}
		check(cases==19890, "All finite exponent and boundary cases must run");
		checks+=cases;
		System.out.println("A48_FINITE_ARITHMETIC_PASS cases="+cases);
	}

	private static void checkLegacyFloat(final LineParser2 lp2, final ByteBuilder field, final byte[] fields,
			final String literal, final float value, final int width, final int expected){
		if(width==32){
			check(field.clear().appendFloatA48(value).toString().equals(literal), "Legacy float A48 writer bytes");
			lp2.set(fields);
			check(Float.floatToRawIntBits(lp2.parseFloatA48(1))==expected, "Legacy LP2 indexed float A48 decoder");
			check(lp2.parseString().equals("y"), "Legacy indexed decoder preserves traversal");
			lp2.reset();
			lp2.parseString();
			check(Float.floatToRawIntBits(lp2.parseFloatA48())==expected, "Legacy LP2 sequential float A48 decoder");
			check(lp2.parseString().equals("y"), "Legacy sequential float decoder advances once");
		}else if(width==18 || width==24){
			lp2.set(fields);
			lp2.parseString();
			check(Float.floatToRawIntBits(lp2.parseFloatA48Truncated(width))==expected, "Legacy LP2 truncated float decoder");
			check(lp2.parseString().equals("y"), "Legacy truncated float decoder advances once");
			if(width==24){
				lp2.reset();
				lp2.parseString();
				check(Float.floatToRawIntBits(lp2.parseFloatA48Truncated24())==expected, "Legacy LP2 fixed-width 24-bit decoder");
				check(lp2.parseString().equals("y"), "Legacy fixed-width decoder advances once");
			}
		}
	}

	private static void checkMalformed(){
		reject(() -> new ByteBuilder().appendFloatA48(1f, 12), "Unsupported writer precision");
		reject(() -> new ByteBuilder().appendFloatA48(Float.POSITIVE_INFINITY, 24), "Nonfinite reduced writer input");
		reject(() -> Parse.parseFloatA48(new byte[]{'0'}, 0, 1, 31), "Unsupported reader precision");
		reject(() -> Parse.parseFloatA48(new byte[0], 0, 0, 32), "Empty field");
		reject(() -> Parse.parseFloatA48(new byte[]{'0', '!'}, 0, 2, 24), "Invalid A48 symbol");
		reject(() -> Parse.parseFloatA48(new byte[]{'0', '0', '0', '0', '0'}, 0, 5, 24), "Overlong field");
		reject(() -> Parse.parseFloatA48(new byte[]{'4', '0', '0', '0', '0', '0'}, 0, 6, 32), "Unsigned32 overflow");
		final byte[] nonfinite=new ByteBuilder().appendA48(0x007f8000).toBytes();
		reject(() -> Parse.parseFloatA48(nonfinite, 0, nonfinite.length, 24), "Nonfinite reduced reader input");
	}

	private static void reject(final Runnable parse, final String message){
		try{
			parse.run();
		}catch(IllegalArgumentException expected){
			checks++;
			return;
		}
		throw new AssertionError(message);
	}

	private static void check(boolean condition, String message){
		checks++;
		if(!condition){throw new AssertionError(message);}
	}

	private static int checks;
}
