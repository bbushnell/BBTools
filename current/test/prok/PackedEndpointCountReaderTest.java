package test.prok;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Locale;

import parse.Parse;
import parse.Parser;
import parse.PreParser;

import prok.PackNcrnaEndpointCounts;
import prok.TrnaBoundaryFeatures.BoundaryType;
import prok.TrnaNinemerTableBuilder;
import prok.TrnaNinemerTableBuilder.LoadedTable;
import shared.Shared;

/** Exercises the same endpoint count loader used by the caller. */
public final class PackedEndpointCountReaderTest{

	public static void main(final String[] args) throws Exception{
		final PreParser pre=new PreParser(args, PackedEndpointCountReaderTest.class, false);
		try{
			final Parser parser=new Parser();
			parser.overwrite=false;
			for(final String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg, '=');
				final String key=pair[0].toLowerCase(Locale.ROOT);
				final String value=pair.length>1 ? pair[1] : null;
				need(parser.parse(arg, key, value), "Unknown packed reader fixture option: "+arg);
			}
			need(parser.out1!=null && parser.in1==null && parser.in2==null && parser.out2==null
				&& !parser.append && !parser.overwrite, "Supply out=fresh_fixture_directory");
			checkTables(Files.createDirectory(Paths.get(parser.out1)));
			pre.outstream.println("NCRNA_PACKED_ENDPOINT_READER_FIXTURES_PASS");
		}finally{
			Shared.closeStream(pre.outstream);
		}
	}

	private static void checkTables(final Path root) throws Exception{
		final Path plain=root.resolve("legacy.tsv");
		final Path packed=root.resolve("packed.tsv");
		final Path compressed=root.resolve("packed.tsv.gz");
		final Path decoded=root.resolve("decoded.tsv");
		final String first="AAAAAAAAAAAAAAA";
		final String next="AAAAAAAAAAAAAAC";
		final String last="TTTTTTTTTTTTTTT";
		final String text="#boundary\tstart\n#insidecount\t9\n#outsidecount\t6\n#k\t15\n#kmer\tcount\n"
			+first+"\t7\n"+next+"\t27\n"+last+"\t2147483647\n";
		Files.write(plain, text.getBytes(StandardCharsets.US_ASCII));
		PackNcrnaEndpointCounts.main(new String[]{"in="+plain, "out="+packed});
		PackNcrnaEndpointCounts.main(new String[]{"in="+plain, "out="+compressed, "pigz=f"});
		PackNcrnaEndpointCounts.main(new String[]{"in="+compressed, "out="+decoded, "decode=t", "unpigz=f"});
		need(Arrays.equals(Files.readAllBytes(plain), Files.readAllBytes(decoded)),
			"Packed writer round trip must preserve the legacy bytes");
		check(TrnaNinemerTableBuilder.loadTable(plain.toString()), first, next, last);
		check(TrnaNinemerTableBuilder.loadTable(packed.toString()), first, next, last);
		check(TrnaNinemerTableBuilder.loadTable(compressed.toString()), first, next, last);

		final String encoded=new String(Files.readAllBytes(packed), StandardCharsets.US_ASCII);
		reject(root.resolve("wrong-version.tsv"), encoded.replace("_V1\n", "_V2\n"));
		reject(root.resolve("missing-version.tsv"), encoded.substring(encoded.indexOf('\n')+1));
		reject(root.resolve("wrong-encoding.tsv"), encoded.replace("#key_gap_a48", "#key_a48"));
		reject(root.resolve("wrong-k.tsv"), encoded.replace("#k\t15", "#k\t14"));
		reject(root.resolve("wrong-boundary.tsv"), encoded.replace("#boundary\tstart", "#boundary\tmiddle"));
		reject(root.resolve("overflow.tsv"), encoded.replace("2147483647", "2147483648"));
		reject(root.resolve("bad-gap.tsv"), encoded.replace("\n0\t7\n", "\nzzzzz\t7\n"));
	}

	private static void check(final LoadedTable table, final String first, final String next, final String last){
		need(table.type==BoundaryType.START && table.k==15 && table.insideCount==9 && table.outsideCount==6,
			"All formats must expose the same endpoint geometry");
		need(count(table, first)==7 && count(table, next)==27 && count(table, last)==Integer.MAX_VALUE,
			"Zero gaps and the full key and count ranges must survive loading");
		need(count(table, "AAAAAAAAAAAAAAG")==0 && count(table, "NAAAAAAAAAAAAAA")==0
			&& table.table.rawCount(first.getBytes(StandardCharsets.US_ASCII), 1)==0,
			"Absent, ambiguous and out-of-bounds words must keep the zero count");
	}

	private static int count(final LoadedTable table, final String word){
		return table.table.rawCount(word.getBytes(StandardCharsets.US_ASCII), 0);
	}

	private static void reject(final Path path, final String text) throws Exception{
		Files.write(path, text.getBytes(StandardCharsets.US_ASCII));
		try{
			TrnaNinemerTableBuilder.loadTable(path.toString());
		}catch(IllegalArgumentException expected){
			return;
		}
		throw new IllegalStateException("Malformed packed count table loaded: "+path);
	}

	private static void need(final boolean condition, final String message){
		if(!condition){throw new IllegalStateException(message);}
	}
}
