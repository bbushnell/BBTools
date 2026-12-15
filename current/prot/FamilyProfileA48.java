package prot;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.HashSet;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/**
 * Metadata-preserving profile I/O using the existing A48 register and integer codecs.
 * One row retains all ten ordinary profile fields, including exact support and occupancy.
 * This row format does not replace member information with consensus or quantize counts.
 * Position-coordinate and consensus-bound schemas remain on their existing readers.
 *
 * Reads ordinary and portable profile rows and dispatches indexed block profiles.
 * The block reader handles the distinct count-bearing and key-only layouts.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyProfileA48{

	private FamilyProfileA48(){}

	/*--------------------------------------------------------------*/
	/*----------------             Export           ----------------*/
	/*--------------------------------------------------------------*/

	/** Convert one existing profile and its summary into a fresh sibling directory. */
	public static void main(final String[] args)throws Exception{
		final PreParser pre=new PreParser(args,FamilyProfileA48.class,false);
		final Parser parser=new Parser();
		parser.overwrite=false;
		boolean blocks=false;
		try{
			for(String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg,'=');
				final String key=pair[0].toLowerCase(java.util.Locale.ROOT);
				final String value=pair.length>1 ? pair[1] : null;
				if(key.equals("layout")){
					require("block_family_fixed".equals(value) || "rows".equals(value),"Unknown profile layout: "+value);
					blocks="block_family_fixed".equals(value);
				}else{require(parser.parse(arg,key,value),"Unknown profile export option: "+arg);}
			}
			require(parser.in1!=null && parser.out1!=null && !parser.overwrite && !parser.append,
				"Require in=ordinary_profile out=fresh_directory; never overwrite or append");
			final long rows=blocks ? FamilyProfileBlockA48.export(Paths.get(parser.in1),Paths.get(parser.out1)) :
				export(Paths.get(parser.in1),Paths.get(parser.out1));
			pre.outstream.println("FAMILY_PROFILE_A48_EXPORT_PASS rows="+rows+" output="+parser.out1);
		}finally{Shared.closeStream(pre.outstream);}
	}

	/**
	 * Retains the original summary bytes and all numeric values; publishes only after clean I/O.
	 * Returns physical rows, not unique families: each family may have several widths/modes.
	 * Uses the established external BGZF9 writer. A failed unpublished directory is preserved.
	 * Publication follows successful stream closure and input verification; a failed export
	 * leaves its staging directory for inspection.
	 */
	public static long export(final Path source,final Path destination)throws Exception{
		require(source!=null && destination!=null,"Profile export requires an input and a fresh destination");
		final Path input=source.toAbsolutePath().normalize(), target=destination.toAbsolutePath().normalize();
		final Path summary=input.getParent().resolve("summary.tsv");
		require(Files.isRegularFile(input) && Files.isRegularFile(summary),"Profile and companion summary must both exist");
		require(!Files.exists(target,LinkOption.NOFOLLOW_LINKS) && !input.startsWith(target) && !summary.startsWith(target),
			"The new profile directory must be absent and cannot enclose an active input: "+target);
		final DDLFamilySearch.StructuralInputs stamps=new DDLFamilySearch.StructuralInputs();
		stamps.track(input);
		stamps.track(summary);
		Files.createDirectories(target.getParent());
		final Path staging=Files.createTempDirectory(target.getParent(),"."+target.getFileName()+"-staging-");
		Files.copy(summary,staging.resolve("summary.tsv"));
		final ByteFile in=ByteFile.makeByteFile1(input.toString(),false);
		long count=0;
		try{
			final byte[] header=in.nextLine();
			require(header!=null && DDLFamilyProfiles.HEADER16.equals(new String(header,StandardCharsets.US_ASCII)),
				"A48 export requires the ordinary ten-field uint16 profile; no coordinate or consensus-bound information may be discarded");
			final ByteStreamWriter out=FamilyMemberRetention.bgzfWriter(staging.resolve("profiles.tsv.gz"));
			out.start();
			final Row row=new Row();
			final ByteBuilder buffer=new ByteBuilder();
			final HashSet<String> names=new HashSet<String>();
			try{
				out.print(new ByteBuilder(MAGIC).nl());
				for(byte[] line=in.nextLine();line!=null;line=in.nextLine()){
					row.read(line,false);
					final String identity=row.namespace+"\t"+row.family+"\t"+row.width+"\t"+row.mode;
					require(names.add(identity),"Duplicate family/width/mode row in profile export: "+identity);
					row.append(buffer.clear());
					out.print(buffer.nl());
					count++;
				}
			}finally{require(!out.poisonAndWait(),"BGZF9 profile output failed: "+staging);}
		}finally{require(!in.close(),"Profile input read failed: "+input);}
		require(count>0,"An empty profile library cannot be published");
		stamps.verify();
		Files.move(staging,target);
		return count;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Reused row I/O        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Identify supported ten-field row schemas and supported block schemas;
	 * unknown A48 layouts never become decimal.
	 * Selects the row or block decoder from an exact supported header.
	 */
	public static String format(final byte[] header){
		if(Arrays.equals(header,DDLFamilyProfiles.HEADER16.getBytes(StandardCharsets.US_ASCII))){return "family_profile_tsv_v1";}
		if(Arrays.equals(header,MAGIC.getBytes(StandardCharsets.US_ASCII))){return "family_profile_a48_v1";}
		final String text=header==null ? null : new String(header,StandardCharsets.US_ASCII);
		if(FamilyProfileBlockA48.recognizes(text)){return FamilyProfileBlockA48.format(text);}
		throw new IllegalArgumentException("Unsupported profile header, version or layout");
	}

	/** Streaming ten-field reader shared by replacement validation, search loading and equality checks. */
	public static final class Reader implements AutoCloseable{
		/** Open a legacy row stream or the bounded block decoder after exact header dispatch. */
		public Reader(final Path path)throws IOException{
			ByteFile input=ByteFile.makeByteFile1(path.toString(),false);
			try{
				kind=FamilyProfileA48.format(input.nextLine());
				if(FamilyProfileBlockA48.isBlockFormat(kind)){
					require(!input.close(),"Profile header reader failed: "+path);
					input=null;
					blocks=new FamilyProfileBlockA48.Reader(path);
				}else{file=input;input=null;}
			}finally{if(input!=null){require(!input.close(),"Profile header reader failed: "+path);}}
		}

		/** Return borrowed decoded arrays, or null only after the terminal structure is checked.
		 * V3 key-only block rows inherit namespace from the verified summary at the caller and carry
		 * placeholder scalar counts with null support and occupancy arrays.
		 */
		public Row next()throws IOException{
			require(!closed,"Cannot read a closed profile stream");
			if(blocks!=null){return blocks.next();}
			final byte[] line=file.nextLine();
			if(line==null){return null;}
			row.namespace=row.family=null;
			try{row.read(line,kind.equals("family_profile_a48_v1"));}
			catch(IllegalArgumentException|IOException failure){
				throw new IllegalArgumentException("Invalid profile family="+row.namespace+":"+row.family+": "+failure.getMessage(),failure);
			}
			return row;
		}

		/** Stable portable-resource identity selected from the actual versioned header. */
		public String format(){return kind;}

		/** Release this reader without suppressing native decompression/close failures. */
		@Override
		public void close()throws IOException{
			if(closed){return;}
			closed=true;
			if(blocks!=null){blocks.close();}
			else{require(!file.close(),"Profile row input failed while closing");}
		}

		private final String kind;
		private final Row row=new Row();
		private ByteFile file;
		private FamilyProfileBlockA48.Reader blocks;
		private boolean closed;
	}

	/** Mutable per-reader scratch. Returned fields and arrays remain borrowed until the next read.
	 * Names are retained once per family; primitive arrays are reused when width is unchanged.
	 */
	public static final class Row{

		/** Read the ordinary decimal schema or this version's A48 schema, without changing values. */
		public void read(final byte[] line,final boolean encoded)throws IOException{
			require(line!=null,"A profile row must contain all ten fields");
			fields.set(line);
			require(fields.terms()==10,"A profile row requires exactly ten fields");
			metadata(encoded);
			if(encoded){
				fields.setBounds(7);
				final int length=fields.b()-fields.a();
				if(registerBytes==null || registerBytes.length<length){registerBytes=new byte[length];}
				System.arraycopy(line,fields.a(),registerBytes,0,length);
				DDLFamilySearch.decodeRegisters(registerBytes,length,ENCODING,values);
			}else{array(7,false,null,values,65535);}
			array(8,encoded,support,null,members);
			array(9,encoded,occupancy,null,members);
		}

		/** Read the seven unchanged metadata fields carried before a block's three arrays. */
		public void readMetadata(final byte[] line){
			require(line!=null,"Missing profile metadata");
			fields.set(line);
			require(fields.terms()==7,"Block profile metadata requires exactly seven fields");
			metadata(true);
		}

		/** Validate scalar domains and prepare reusable primitive arrays for the declared width. */
		private void metadata(final boolean encoded){
			namespace=fields.parseString(0);family=fields.parseString(1);
			require(!namespace.isEmpty() && !family.isEmpty(),"Each profile needs its namespace and family identity");
			width=(int)number(2,encoded,DDLFamilyProfiles.MAX_BUCKETS);
			require(width>0 && Integer.bitCount(width)==1,"Profile width must be a bounded power of two");
			members=(int)number(3,encoded,Integer.MAX_VALUE);
			residues=number(4,encoded,Long.MAX_VALUE);words=number(5,encoded,Long.MAX_VALUE);
			require(members>0,"A live profile must retain a positive contributing-member count");
			mode=fields.parseString(6);
			require(mode.equals("nonempty") || mode.equals("literal"),"Unknown profile mode: "+mode);
			if(values==null || values.length!=width){
				values=new char[width];support=new int[width];occupancy=new int[width];
			}
		}

		/** Retain one borrowed input row in bounded block scratch, reusing its arrays. */
		public void copyFrom(final Row source){
			assert(source!=null && source.values!=null) : "A block retains only fully decoded source rows";
			namespace=source.namespace;family=source.family;mode=source.mode;width=source.width;
			members=source.members;residues=source.residues;words=source.words;
			if(values==null || values.length!=width){values=new char[width];support=new int[width];occupancy=new int[width];}
			System.arraycopy(source.values,0,values,0,width);
			System.arraycopy(source.support,0,support,0,width);
			System.arraycopy(source.occupancy,0,occupancy,0,width);
		}

		/** Emit the unchanged seven scalar/string fields before the independent array streams. */
		public void appendMetadata(final ByteBuilder out){
			assert(out!=null) : "Profile metadata needs a caller-owned byte buffer";
			out.append(namespace).tab().append(family).tab().appendA48(width).tab().appendA48(members)
				.tab().appendA48(residues).tab().appendA48(words).tab().append(mode);
		}

		/** Canonical decoded ten-field TSV for cross-layout equality hashes; no summed counters. */
		public void appendDecoded(final ByteBuilder out){
			assert(out!=null && values!=null) : "Canonical decoded hashing requires a complete row";
			out.append(namespace).tab().append(family).tab().append(width).tab().append(members)
				.tab().append(residues).tab().append(words).tab().append(mode);
			for(int field=0;field<3;field++){
				out.tab();
				for(int i=0;i<width;i++){
					if(i>0){out.append(',');}
					out.append(field==0 ? (int)values[i] : field==1 ? support[i] : occupancy[i]);
				}
			}
		}

		/** Append exact integer fields and packed uint16 keys using existing BBTools A48 primitives. */
		public void append(final ByteBuilder out){
			assert(out!=null && values!=null && values.length==width && support.length==width && occupancy.length==width) :
				"Profile output must retain all three arrays at the declared width";
			out.append(namespace).tab().append(family).tab().appendA48(width).tab().appendA48(members)
				.tab().appendA48(residues).tab().appendA48(words).tab().append(mode).tab();
			DDLFamilySearch.encodeRegisters(values,ENCODING,out);
			appendCounts(out,support);
			appendCounts(out,occupancy);
		}

		/** Counts are full nonnegative int values, never scaled to uint16 or converted to frequencies. */
		private static void appendCounts(final ByteBuilder out,final int[] counts){
			assert(out!=null && counts!=null) : "Every stored count array needs an output buffer";
			out.tab();
			for(int i=0;i<counts.length;i++){
				if(i>0){out.append(',');}
				out.appendA48(counts[i]);
			}
		}

		/** Decode one bounded scalar through the same integer validation as array entries. */
		private long number(final int term,final boolean encoded,final long max){
			fields.setBounds(term);
			return integer(fields.line(),fields.a(),fields.b(),encoded,max);
		}

		/** Parse directly from byte ranges; comma is outside the A48 alphabet. */
		private void array(final int term,final boolean encoded,final int[] counts,final char[] keys,final int max){
			assert((counts==null)!=(keys==null)) : "An array field has one primitive destination";
			fields.setBounds(term);
			final byte[] line=fields.line();
			final int end=fields.b();
			int start=fields.a();
			for(int i=0;i<width;i++){
				int next=start;
				while(next<end && line[next]!=','){next++;}
				final int value=(int)integer(line,start,next,encoded,max);
				if(counts!=null){counts[i]=value;}else{keys[i]=(char)value;}
				require(i==width-1 ? next==end : next<end,"Profile array length differs from its declared width");
				start=next+1;
			}
		}

		public String namespace,family,mode;
		public int width,members;
		public long residues,words;
		public char[] values;
		/** Null only for v3 key-only block rows, which intentionally retain no counts.
		 * Their namespace is supplied by the validated summary and scalar counts are placeholders.
		 */
		public int[] support,occupancy;
		private final LineParser1 fields=new LineParser1('\t');
		private byte[] registerBytes;
	}

	/** Validate symbols and overflow before invoking the existing A48 integer decoder. */
	static long integer(final byte[] line,final int first,final int end,final boolean encoded,final long max){
		require(first<end,"A profile integer cannot be empty");
		final int length=end-first;
		final int radix=encoded ? 64 : 10;
		for(int i=first;i<end;i++){
			final int digit=line[i]-'0';
			require(digit>=0 && digit<radix,"Profile integer has an invalid symbol");
		}
		final long value;
		if(encoded){
			final int bits=64-Long.numberOfLeadingZeros(max),symbols=(bits+5)/6;
			require(length<=symbols && (length<symbols || line[first]-'0'<(1<<((bits-1)%6+1))),
				"A48 profile integer exceeds its field bit width");
			require(length==1 || line[first]!='0',"A48 profile integers must use canonical leading digits");
			value=Parse.parseLongA48(line,first,end);
		}else{
			require(length<=LONG_MAX_DECIMAL.length,"Decimal profile integer exceeds signed64 bits");
			if(length==LONG_MAX_DECIMAL.length){
				for(int i=0;i<length;i++){
					require(line[first+i]<=LONG_MAX_DECIMAL[i],"Decimal profile integer exceeds signed64 bits");
					if(line[first+i]<LONG_MAX_DECIMAL[i]){break;}
				}
			}
			value=Parse.parseLong(line,first,end);
		}
		require(value>=0 && value<=max,"Profile integer exceeds its field range");
		return value;
	}

	private static void require(final boolean valid,final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}

	public static final String MAGIC="#family_profile_a48\tversion=1\tregisters=a48-stream16\tcounts=unscaled-a48\tfields=10";
	public static final String ENCODING="a48-stream16";
	private static final byte[] LONG_MAX_DECIMAL="9223372036854775807".getBytes(StandardCharsets.US_ASCII);
}
