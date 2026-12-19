package prok;

import java.nio.charset.StandardCharsets;
import java.util.Locale;

import dna.AminoAcid;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.NcrnaTextIO.Input;
import prok.NcrnaTextIO.Output;
import shared.Tools;
import structures.ByteBuilder;

/** Lossless conversion between the legacy sliding endpoint count table and packed gaps.
 * @author Brian, Raiden
 */
public final class PackNcrnaEndpointCounts{

	public static void main(final String[] args){
		final PreParser pre=new PreParser(args, PackNcrnaEndpointCounts.class, false);
		final Parser parser=new Parser();
		boolean decode=false;
		for(final String arg:pre.args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			final String key=pair[0].toLowerCase(Locale.ROOT);
			final String value=pair.length>1 ? pair[1] : null;
			if(key.equals("decode")){decode=Parse.parseBoolean(value);}
			else if(!parser.parse(arg, key, value)){throw new IllegalArgumentException("Unknown option: "+arg);}
		}
		require(parser.in1!=null && parser.out1!=null && !parser.in1.equals(parser.out1),
			"Specify distinct in= and out= paths for conversion");
		final long rows=convert(parser.in1, parser.out1, decode);
		System.err.println("NCRNA_ENDPOINT_COUNTS_CONVERTED rows="+rows);
	}

	private static long convert(final String input, final String output, final boolean decode){
		try(Input in=new Input(input)){
			if(decode){require(packedHeader(in.reader.nextLine()), "Expected the versioned packed endpoint count header");}
			final Header header=readHeader(in, decode);
			try(Output out=new Output(output)){
				if(!decode){out.writer.println(VERSION);}
				out.writer.println("#boundary\t"+header.boundary);
				out.writer.println("#insidecount\t"+header.insideCount);
				out.writer.println("#outsidecount\t"+header.outsideCount);
				out.writer.println("#k\t"+header.k);
				out.writer.println(decode ? LEGACY_COLUMNS : PACKED_COLUMNS);
				final ByteBuilder buffer=new ByteBuilder();
				return readRows(in, header.k, decode, (key, gap, count)->{
					buffer.clear();
					if(decode){
						for(int shift=2*(header.k-1); shift>=0; shift-=2){
							buffer.append(AminoAcid.numberToBase[(key>>>shift)&3]);
						}
					}else{buffer.appendA48(gap);}
					out.writer.print(buffer.tab().append(count).nl());
				});
			}
		}
	}

	/** A versioned count table cannot fall back to the legacy text reader. */
	static boolean packedHeader(final byte[] line){
		if(line==null || !Tools.startsWith(line, VERSION_PREFIX)){return false;}
		final String name=new String(line, StandardCharsets.US_ASCII);
		require(name.equals(VERSION), "Unsupported packed endpoint count version: "+name);
		return true;
	}

	static Header readHeader(final Input in, final boolean packed){
		final String boundary=read(in);
		require(boundary.equals("#boundary\tstart") || boundary.equals("#boundary\tstop"),
			"Endpoint geometry must identify start or stop");
		final int inside=metadata(read(in), "#insidecount\t");
		final int outside=metadata(read(in), "#outsidecount\t");
		final int k=metadata(read(in), "#k\t");
		require(k>=1 && k<=15 && inside+(long)outside==k,
			"The declared inside and outside counts must cover the full 1–15-base key");
		require(read(in).equals(packed ? PACKED_COLUMNS : LEGACY_COLUMNS),
			"Endpoint table columns do not match the selected format");
		return new Header(boundary.substring(10), inside, outside, k);
	}

	/** Decode directly to a consumer with the same key and count checks as the converter. */
	static long readRows(final Input in, final int k, final boolean packed, final CountRow consumer){
		assert(k>0 && k<=15) : "The validated header bounds each packed key to a nonnegative int";
		final int mask=(1<<(2*k))-1;
		final LineParser1 fields=new LineParser1('\t');
		int previous=-1;
		long rows=0;
		for(byte[] line=in.reader.nextLine(); line!=null; line=in.reader.nextLine()){
			fields.set(line);
			if(fields.terms()!=2){throw new IllegalArgumentException("Expected a key and integer count at row "+(rows+1));}
			fields.setBounds(0);
			final int key=packed ? unpackGap(line, fields.a(), fields.b(), previous, mask) : packWord(line, fields.a(), fields.b(), k);
			fields.setBounds(1);
			final int count=decimal(line, fields.a(), fields.b());
			if(key<=previous || count<=0){
				throw new IllegalArgumentException("Expected strictly increasing keys and positive counts at row "+(rows+1));
			}
			consumer.accept(key, key-previous-1, count);
			previous=key;
			rows++;
		}
		return rows;
	}

	static final class Header{
		Header(final String boundary_, final int inside_, final int outside_, final int k_){
			boundary=boundary_;
			insideCount=inside_;
			outsideCount=outside_;
			k=k_;
		}

		final String boundary;
		final int insideCount, outsideCount, k;
	}

	@FunctionalInterface
	interface CountRow{
		void accept(int key, int gap, int count);
	}

	private static int packWord(final byte[] line, final int from, final int to, final int k){
		require(to-from==k, "A legacy endpoint word must have the declared full key length");
		int key=0;
		for(int i=from; i<to; i++){
			final byte base=line[i];
			final int value=base<0 ? -1 : AminoAcid.baseToNumber[base];
			if(value<0 || AminoAcid.numberToBase[value]!=base){throw new IllegalArgumentException("Endpoint words require uppercase A, C, G or T");}
			key=(key<<2)|value;
		}
		return key;
	}

	private static int unpackGap(final byte[] line, final int from, final int to, final int previous, final int mask){
		require(to>from && to-from<=5 && (to-from==1 || line[from]!='0'), "Packed endpoint gaps require canonical one- to five-digit A48 values");
		for(int i=from; i<to; i++){
			if(line[i]<48 || line[i]>111){throw new IllegalArgumentException("Invalid A48 digit in the packed endpoint gap");}
		}
		final long gap=Parse.parseLongA48(line, from, to);
		require(gap<=mask-(long)previous-1, "Packed gap extends beyond the declared full key space");
		return (int)(previous+1L+gap);
	}

	private static int decimal(final byte[] line, final int from, final int to){
		require(to>from && (to-from==1 || line[from]!='0'), "Endpoint counts must be canonical decimal integers");
		int value=0;
		for(int i=from; i<to; i++){
			final int digit=line[i]-'0';
			if(digit<0 || digit>9 || value>(Integer.MAX_VALUE-digit)/10){
				throw new IllegalArgumentException("Endpoint count exceeds the nonnegative native integer range");
			}
			value=value*10+digit;
		}
		return value;
	}

	private static String read(final Input in){
		final byte[] line=in.reader.nextLine();
		require(line!=null, "Incomplete endpoint count header");
		return new String(line, StandardCharsets.US_ASCII);
	}

	private static int metadata(final String line, final String prefix){
		require(line.startsWith(prefix), "Expected endpoint metadata "+prefix.trim());
		final byte[] bytes=line.getBytes(StandardCharsets.US_ASCII);
		return decimal(bytes, prefix.length(), bytes.length);
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static final String VERSION_PREFIX="#NCRNA_PACKED_ENDPOINT_COUNTS_";
	private static final String VERSION=VERSION_PREFIX+"V1";
	private static final String LEGACY_COLUMNS="#kmer\tcount";
	static final String PACKED_COLUMNS="#key_gap_a48\tcount";
}
