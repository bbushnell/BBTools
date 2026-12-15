package prot;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.HashSet;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prot.FamilyProfileA48.Row;
import shared.Shared;
import stream.bam.BgzfInputStream;
import stream.bam.BgzfOutputStream;
import structures.ByteBuilder;
import structures.LongList;

/** Exact family-major profile blocks with optional full-width occupancy and occupancy-support.
 * Only nonempty profiles with one register width share this representation.
 * Stores profiles in indexed BGZF blocks.
 * Version 2 retains full-width occupancy and the difference between occupancy and support.
 * Version 3 stores family IDs and keys, with the namespace supplied by the summary.
 * Each logical block starts at a BGZF member boundary. The compressed terminal
 * index binds every first-row ordinal to its actual physical compressed offset.
 * A reader permits empty BGZF
 * members and an omitted optional terminator, but requires the {@code #end} record
 * and physical EOF. The writer also emits an empty BGZF member.
 * @author Brian Bushnell, Fischl, Yelan
 */
public final class FamilyProfileBlockA48{

	private FamilyProfileBlockA48(){}

	/*--------------------------------------------------------------*/
	/*----------------             Export           ----------------*/
	/*--------------------------------------------------------------*/

	/** Convert one full A48 profile into a fresh key-only block directory. */
	public static void main(final String[] args)throws Exception{
		final PreParser pre=new PreParser(args,FamilyProfileBlockA48.class,false);
		final Parser parser=new Parser();
		parser.overwrite=false;
		String encoding=FamilyProfileA48.ENCODING;
		try{
			for(String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg,'=');
				final String key=pair[0].toLowerCase(java.util.Locale.ROOT);
				final String value=pair.length>1 ? pair[1] : null;
				if(key.equals("encoding")){
					encoding=value;
				}else{require(parser.parse(arg,key,value),"Unknown key-only block export option: "+arg);}
			}
			require(parser.in1!=null && parser.out1!=null && !parser.overwrite && !parser.append,
				"Require in=ordinary_profile out=fresh_directory; never overwrite or append");
			final long rows=exportKeys(Paths.get(parser.in1),Paths.get(parser.out1),encoding);
			pre.outstream.println("FAMILY_PROFILE_KEYBLOCK_A48_EXPORT_PASS rows="+rows+
				" encoding="+encoding+" output="+parser.out1);
		}finally{Shared.closeStream(pre.outstream);}
	}

	/** Scan global count maxima, then stream bounded blocks into one fresh profile directory. */
	public static long export(final Path source,final Path destination)throws Exception{
		require(source!=null && destination!=null,"Block export requires an input and destination");
		final Path input=source.toAbsolutePath().normalize(),target=destination.toAbsolutePath().normalize();
		final Path summary=input.getParent().resolve("summary.tsv");
		require(Files.isRegularFile(input) && Files.isRegularFile(summary),"Profile and companion summary must exist");
		require(!Files.exists(target,LinkOption.NOFOLLOW_LINKS) && !input.startsWith(target) && !summary.startsWith(target),
			"Block export destination must be absent and outside its inputs: "+target);
		final DDLFamilySearch.StructuralInputs stamps=new DDLFamilySearch.StructuralInputs();
		stamps.track(input);
		stamps.track(summary);
		final Census census=census(input);
		stamps.verify();
		Files.createDirectories(target.getParent());
		final Path staging=Files.createTempDirectory(target.getParent(),"."+target.getFileName()+"-staging-");
		Files.copy(summary,staging.resolve("summary.tsv"));
		write(input,staging.resolve("profiles.tsv.gz"),census,Layout.COUNTS_V2);
		stamps.verify();
		Files.move(staging,target);
		return census.rows;
	}

	/** Export only member-modal keys in a released keys-only v3 block layout. */
	public static long exportKeys(final Path source,final Path destination,final String encoding)throws Exception{
		require(source!=null && destination!=null,"Key-only block export requires an input and destination");
		final Layout layout=Layout.keys(encoding);
		final Path input=source.toAbsolutePath().normalize(),target=destination.toAbsolutePath().normalize();
		final Path summary=input.getParent().resolve("summary.tsv");
		require(Files.isRegularFile(input) && Files.isRegularFile(summary),"Profile and companion summary must exist");
		require(!Files.exists(target,LinkOption.NOFOLLOW_LINKS) && !input.startsWith(target) && !summary.startsWith(target),
			"Key-only block export destination must be absent and outside its inputs: "+target);
		final DDLFamilySearch.StructuralInputs stamps=new DDLFamilySearch.StructuralInputs();
		stamps.track(input);
		stamps.track(summary);
		final String namespace=summaryNamespace(summary);
		final Census census=census(input,namespace);
		stamps.verify();
		Files.createDirectories(target.getParent());
		final Path staging=Files.createTempDirectory(target.getParent(),"."+target.getFileName()+"-staging-");
		Files.copy(summary,staging.resolve("summary.tsv"));
		write(input,staging.resolve("profiles.tsv.gz"),census,layout);
		stamps.verify();
		Files.move(staging,target);
		return census.rows;
	}

	/** Derive fixed widths from every row, retaining identities but never all profile arrays. */
	private static Census census(final Path input)throws IOException{
		return census(input,null);
	}

	/** Derive fixed widths and optionally prove rows share the inherited key-only namespace. */
	private static Census census(final Path input,final String namespace)throws IOException{
		long count=0;
		int width=0,maxOccupancy=0,maxDifference=0;
		final HashSet<String> identities=new HashSet<String>();
		try(FamilyProfileA48.Reader reader=new FamilyProfileA48.Reader(input)){
			for(Row row=reader.next();row!=null;row=reader.next()){
				require(row.support!=null && row.occupancy!=null,
					"Block export requires count-bearing profiles; family="+identity(row));
				validate(row);
				if(namespace!=null && !namespace.equals(row.namespace)){
					throw new IllegalArgumentException("Profile namespace mismatch; expected "+namespace+", found "+row.namespace);
				}
				if(width==0){width=row.width;}
				require(width==row.width,"Block library needs one register width; family="+identity(row));
				require(identities.add(row.namespace+"\t"+row.family),"Repeated block-profile family: "+identity(row));
				for(int i=0;i<width;i++){
					maxOccupancy=Math.max(maxOccupancy,row.occupancy[i]);
					maxDifference=Math.max(maxDifference,row.occupancy[i]-row.support[i]);
				}
				count=Math.addExact(count,1);
			}
		}
		require(count>0,"An empty block library cannot be published");
		return new Census(count,width,digits(maxOccupancy),digits(maxDifference));
	}

	/** Flush synchronously at logical boundaries; the native writer owns one reusable deflater.
	 * Each flush fixes the successor block's compressed offset.
	 */
	private static void write(final Path input,final Path output,final Census census,final Layout layout)throws Exception{
		final Row[] rows=new Row[BLOCK];
		for(int i=0;i<BLOCK;i++){rows[i]=new Row();}
		final LongList offsets=new LongList();
		final ByteBuilder header=new ByteBuilder(),payload=new ByteBuilder();
		char[] keys=new char[BLOCK*census.width];
		long first=0;
		try(FamilyProfileA48.Reader reader=new FamilyProfileA48.Reader(input);
				FileOutputStream file=new FileOutputStream(output.toFile());
				BgzfOutputStream out=new BgzfOutputStream(new BufferedOutputStream(file),9)){
			header.append(layout.magic).nl().append("#library\t").appendA48(census.rows).tab()
				.appendA48(census.width);
			if(layout.counted){header.tab().appendA48(census.occupancyDigits).tab().appendA48(census.differenceDigits);}
			header.nl();
			out.write(header.array,0,header.length);out.flush();
			for(;;){
				int count=0;
				for(;count<BLOCK;count++){
					final Row row=reader.next();if(row==null){break;}
					validate(row);require(row.width==census.width,"Profile width changed between export passes: "+identity(row));
					rows[count].copyFrom(row);
				}
				if(count==0){break;}
				if(keys.length!=count*census.width){keys=new char[count*census.width];}
				encode(rows,count,census,keys,payload.clear(),layout);
				final long offset=file.getChannel().position();
				require(offset>0 && offset<MAX_OFFSET,"Profile offset exceeds BGZF virtual-offset range");
				offsets.add(offset);
				header.clear().append("#block\t").appendA48(first).tab().appendA48(count).tab().appendA48(payload.length).nl();
				out.write(header.array,0,header.length);out.write(payload.array,0,payload.length);out.flush();
				first=Math.addExact(first,count);
			}
			require(first==census.rows,"Profile row count changed between export passes");
			header.clear().append("#index\t").appendA48(offsets.size).tab().appendA48(first).nl();
			out.write(header.array,0,header.length);
			final byte[] entry=new byte[16];
			for(int i=0;i<offsets.size;i++){
				putLong(entry,0,(long)i*BLOCK);putLong(entry,8,offsets.get(i));out.write(entry);
			}
			header.clear().append("#end").nl();out.write(header.array,0,header.length);
			out.flush();out.writeEOF();
		}
	}

	/** Keep the row identity needed by the layout, then serialize arrays in original family/bucket order. */
	private static void encode(final Row[] rows,final int count,final Census census,final char[] keys,final ByteBuilder out,
			final Layout layout){
		assert(count>0 && count<=BLOCK && rows.length>=count) : "A logical profile block holds at most64 complete rows";
		assert(keys.length==Math.multiplyExact(count,census.width)) : "Packed key scratch matches this block extent";
		for(int i=0;i<count;i++){
			if(layout.counted){rows[i].appendMetadata(out);}
			else{out.append(rows[i].family);}
			out.nl();
			System.arraycopy(rows[i].values,0,keys,i*census.width,census.width);
		}
		out.append("keys\t");DDLFamilySearch.encodeRegisters(keys,layout.encoding,out);out.nl();
		if(!layout.counted){return;}
		out.append("occupancy\t");
		for(int i=0;i<count;i++){for(int value:rows[i].occupancy){fixed(out,value,census.occupancyDigits);}}
		out.nl().append("difference\t");
		for(int i=0;i<count;i++){
			for(int b=0;b<census.width;b++){fixed(out,rows[i].occupancy[b]-rows[i].support[b],census.differenceDigits);}
		}
		out.nl();
	}

	/** Fixed digits retain leading ASCII zeros; widths were measured across the complete library. */
	private static void fixed(final ByteBuilder out,final int value,final int width){
		require(value>=0 && digits(value)<=width,"A count exceeds the measured full-library digit width");
		for(int shift=(width-1)*6;shift>=0;shift-=6){out.append((byte)(48+((value>>>shift)&63)));}
	}

	/** The nonempty support subset invariant is checked for every family/register, before subtraction. */
	private static void validate(final Row row){
		require(row.mode.equals("nonempty"),"Block layout requires nonempty mode; family="+identity(row));
		for(int b=0;b<row.width;b++){
			if(row.support[b]<0 || row.support[b]>row.occupancy[b] || row.occupancy[b]>row.members){
				throw new IllegalArgumentException("Require0<=support<=occupancy<=members; family="+identity(row)+
					" bucket="+b+" support="+row.support[b]+" occupancy="+row.occupancy[b]+" members="+row.members);
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------             Reader           ----------------*/
	/*--------------------------------------------------------------*/

	/** One bounded logical block is retained; terminal index entries are checked against observed offsets. */
	public static final class Reader implements AutoCloseable{
		/** Own a native BGZF reader and require the complete exact header before exposing rows. */
		public Reader(final Path path)throws IOException{
			this.path=path.toAbsolutePath().normalize();stamps.track(this.path);
			input=new BgzfInputStream(new BufferedInputStream(new FileInputStream(path.toFile())),true);
			try{
				final byte[] magic=line();
				layout=Layout.parse(magic);
				final byte[] library=line();require(library!=null,"Missing block-profile library descriptor");parser.set(library);
				require(parser.terms()==(layout.counted ? 5 : 3) && parser.termEquals("#library",0),
					"Malformed block-profile library descriptor");
				census=new Census(number(parser,1,Long.MAX_VALUE),(int)number(parser,2,DDLFamilyProfiles.MAX_BUCKETS),
					layout.counted ? (int)number(parser,3,6) : 1,layout.counted ? (int)number(parser,4,6) : 1);
				for(int i=0;i<BLOCK;i++){rows[i]=new Row();}
			}catch(IOException|RuntimeException|Error failure){input.close();throw failure;}
		}

		/** Decode the next block before exposing it; null requires a checked index and physical EOF.
		 * Returns borrowed rows from the active block.
		 */
		public Row next()throws IOException{
			require(!closed,"Cannot read a closed block profile");
			if(at<count){return rows[at++];}
			if(finished){return null;}
			final int first=readByte();require(first>=0,"Truncated block profile before terminal index");
			final long virtual=input.getVirtualOffset();
			require((virtual&65535L)==1,"A logical profile block must start at a BGZF member boundary");
			final long offset=(virtual-1)>>>16;
			final byte[] marker=line(first);
			parser.set(marker);
			if(parser.termEquals("#index",0)){finish(offset);return null;}
			require(parser.terms()==4 && parser.termEquals("#block",0),"Unknown block-profile record");
			require(number(parser,1,Long.MAX_VALUE)==seen,"Block first-row ordinal differs from stream order");
			final int blockCount=(int)number(parser,2,BLOCK),length=(int)number(parser,3,Integer.MAX_VALUE);
			require(blockCount==Math.min(BLOCK,census.rows-seen) && blockCount>0 && length>0,
				"Block row count/extent differs from library descriptor");
			if(keys==null || keys.length!=blockCount*census.width){keys=new char[blockCount*census.width];}
			decode(input,length,rows,blockCount,census,keys,layout);
			offsets.add(offset);seen=Math.addExact(seen,blockCount);count=blockCount;at=1;
			return rows[0];
		}

		/** Require index coverage, physical offsets, exact footer and all native gzip integrity checks. */
		private void finish(final long indexOffset)throws IOException{
			require(parser.terms()==3 && number(parser,1,Integer.MAX_VALUE)==offsets.size &&
				number(parser,2,Long.MAX_VALUE)==seen && seen==census.rows,"Incomplete block index or library row census");
			final byte[] entry=new byte[16];
			for(int i=0;i<offsets.size;i++){
				fully(entry);
				require(getLong(entry,0)==(long)i*BLOCK && getLong(entry,8)==offsets.get(i) && offsets.get(i)<indexOffset,
					"Block index does not address the exact observed compressed group");
			}
			require(Arrays.equals(line(),END_BYTES) && readByte()==-1,"Extra or truncated block-profile trailer");
			stamps.verify();
			dataEnd=indexOffset;
			finished=true;
		}

		/** Independently reopen one validated indexed slice; no neighbouring block is inflated. */
		public Row[] readBlock(final int block)throws IOException{
			require(finished && !closed && block>=0 && block<offsets.size,"Independent block access needs a validated complete index");
			stamps.verify();
			final long first=(long)block*BLOCK,start=offsets.get(block);
			final long end=block+1<offsets.size ? offsets.get(block+1) : dataEnd;
			final Row[] result=new Row[(int)Math.min(BLOCK,census.rows-first)];
			for(int i=0;i<result.length;i++){result[i]=new Row();}
			try(BgzfInputStream part=new BgzfInputStream(new BufferedInputStream(new Slice(path,start,end)),true)){
				final ByteBuilder marker=new ByteBuilder();final byte[] one=new byte[1];
				while(true){
					require(part.read(one,0,1)==1,"Truncated indexed block header");
					if(one[0]=='\n'){break;}
					require(marker.length<1024,"Oversized indexed block header");marker.append(one[0]);
				}
				final LineParser1 fields=new LineParser1('\t');fields.set(marker.toBytes());
				require(fields.terms()==4 && fields.termEquals("#block",0) && number(fields,1,Long.MAX_VALUE)==first &&
					number(fields,2,BLOCK)==result.length,"Index addressed another logical profile block");
				final int length=(int)number(fields,3,Integer.MAX_VALUE);
				decode(part,length,result,result.length,census,new char[result.length*census.width],layout);
				require(part.read(one,0,1)==-1,"Indexed slice contains bytes outside its logical block");
			}
			stamps.verify();return result;
		}

		/** Bulk reads avoid the legacy BGZF single-byte empty-member bug. */
		private int readByte()throws IOException{
			final int count=input.read(one,0,1);return count<0 ? -1 : one[0]&255;
		}

		/** Read a small control line; array payloads use bounded bulk reads instead. */
		private byte[] line()throws IOException{return line(readByte());}

		/** Control records are bounded by the declared fixed schemas, never family data. */
		private byte[] line(final int first)throws IOException{
			if(first<0){return null;}
			text.clear();int value=first;
			while(value!='\n'){
				require(value>=0 && text.length<1024,"Truncated or oversized block-profile control record");
				text.append((byte)value);value=readByte();
			}
			return text.toBytes();
		}

		/** A declared payload/index extent must be fully present before any row can be returned. */
		private void fully(final byte[] data)throws IOException{
			int at=0;
			while(at<data.length){
				final int n=input.read(data,at,data.length-at);require(n>0,"Truncated block-profile payload");at+=n;
			}
		}

		/** Close native inflation and the owned physical file. */
		@Override
		public void close()throws IOException{if(!closed){closed=true;input.close();}}

		private final BgzfInputStream input;
		private final Path path;
		private final DDLFamilySearch.StructuralInputs stamps=new DDLFamilySearch.StructuralInputs();
		private final Census census;
		private final Layout layout;
		private final Row[] rows=new Row[BLOCK];
		private final LineParser1 parser=new LineParser1('\t');
		private final LongList offsets=new LongList();
		private final ByteBuilder text=new ByteBuilder();
		private final byte[] one=new byte[1];
		private char[] keys;
		private long seen,dataEnd;
		private int at,count;
		private boolean finished,closed;
	}

	/** Stream metadata first, then allocate only the exact array extent derived from validated geometry. */
	private static void decode(final BgzfInputStream input,final int length,final Row[] rows,final int count,
			final Census census,final char[] keys,final Layout layout)throws IOException{
		final long positions=(long)count*census.width;
		final long keyBytes=layout.encoding.equals(FamilyProfileA48.ENCODING) ? (positions*16+5)/6 : positions*3;
		final long arrayBytes=keyBytes+"keys\t\n".length()+
			(layout.counted ? positions*(census.occupancyDigits+census.differenceDigits)+
			"occupancy\t\n".length()+"difference\t\n".length() : 0);
		require(arrayBytes<=Integer.MAX_VALUE && length>arrayBytes,"Block payload length cannot contain its declared arrays and metadata");
		int remaining=length;
		final ByteBuilder metadata=new ByteBuilder();final byte[] one=new byte[1];
		for(int i=0;i<count;i++){
			metadata.clear();
			while(true){
				require(remaining>arrayBytes && input.read(one,0,1)==1,"Truncated block metadata or inconsistent declared payload length");
				remaining--;if(one[0]=='\n'){break;}metadata.append(one[0]);
			}
			if(layout.counted){
				rows[i].readMetadata(metadata.toBytes());
				require(rows[i].width==census.width,"Block metadata width differs; family="+identity(rows[i]));
			}else{readKeyMetadata(rows[i],metadata.toBytes(),census.width);}
		}
		require(remaining==arrayBytes,"Declared block payload length differs from metadata plus exact array extents");
		final byte[] payload=new byte[(int)arrayBytes];int read=0;
		while(read<payload.length){final int n=input.read(payload,read,payload.length-read);require(n>0,"Truncated block arrays");read+=n;}
		final Lines lines=new Lines(payload);
		lines.next();final int start=lines.field("keys");
		final byte[] packed=Arrays.copyOfRange(payload,start,lines.end);
		assert(keys.length==Math.multiplyExact(count,census.width)) : "Decoded key scratch matches the declared block geometry";
		DDLFamilySearch.decodeRegisters(packed,packed.length,layout.encoding,keys);
		for(int i=0;i<count;i++){System.arraycopy(keys,i*census.width,rows[i].values,0,census.width);}
		if(!layout.counted){require(lines.position==payload.length,"Extra fields after block-profile keys");return;}
		lines.next();readCounts(lines,rows,count,census.occupancyDigits,false);
		lines.next();readCounts(lines,rows,count,census.differenceDigits,true);
		require(lines.position==payload.length,"Extra fields after block-profile arrays");
		for(int i=0;i<count;i++){validate(rows[i]);}
	}

	/** Reconstruct support from exact nonnegative difference, preserving every original bucket. */
	private static void readCounts(final Lines lines,final Row[] rows,final int count,final int digits,final boolean difference){
		int position=lines.field(difference ? "difference" : "occupancy");
		final long expected=(long)count*rows[0].width*digits;
		require(lines.end-position==expected,"Fixed count stream length differs from block geometry");
		for(int i=0;i<count;i++){
			final Row row=rows[i];
			for(int b=0;b<row.width;b++){
				long value=0;
				for(int j=0;j<digits;j++){
					final int digit=lines.bytes[position++]-48;
					if(digit<0 || digit>=64){throw new IllegalArgumentException("Invalid fixed count digit; family="+identity(row));}
					value=(value<<6)|digit;
				}
				if(value>row.members || (difference && value>row.occupancy[b])){
					throw new IllegalArgumentException("Block count violates nonempty domain; family="+identity(row)+" bucket="+b);
				}
				if(difference){row.support[b]=row.occupancy[b]-(int)value;}else{row.occupancy[b]=(int)value;}
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------             Helpers          ----------------*/
	/*--------------------------------------------------------------*/

	/** Full-library dimensions and exact nonnegative int32 count widths. */
	private static final class Census{
		Census(final long rows_,final int width_,final int occupancy_,final int difference_){
			require(rows_>0 && rows_/BLOCK+(rows_%BLOCK==0 ? 0 : 1)<=Integer.MAX_VALUE,
				"Profile block index exceeds primitive array capacity");
			require(width_>0 && width_<=DDLFamilyProfiles.MAX_BUCKETS && Integer.bitCount(width_)==1 &&
				occupancy_>=1 && occupancy_<=6 && difference_>=1 && difference_<=6,"Invalid block-profile dimensions");
			rows=rows_;width=width_;occupancyDigits=occupancy_;differenceDigits=difference_;
		}
		final long rows;
		final int width,occupancyDigits,differenceDigits;
	}

	/** Scan bounded payload lines without allocating one object per scalar or register. */
	private static final class Lines{
		Lines(final byte[] bytes_){bytes=bytes_;}
		void next(){
			first=position;end=first;
			while(end<bytes.length && bytes[end]!='\n'){end++;}
			require(end<bytes.length,"Truncated block-profile payload line");position=end+1;
		}
		int field(final String name){
			require(end-first>name.length() && bytes[first+name.length()]=='\t',"Missing block field: "+name);
			for(int i=0;i<name.length();i++){require(bytes[first+i]==name.charAt(i),"Wrong block field order: "+name);}
			return first+name.length()+1;
		}
		final byte[] bytes;
		int first,end,position;
	}

	/** Bound compressed input to two checked physical index offsets using one seekable file. */
	private static final class Slice extends InputStream{
		Slice(final Path path,final long first,final long end)throws IOException{
			require(first>=0 && end>first && end<=Files.size(path),"Invalid compressed profile slice");
			file=new FileInputStream(path.toFile());file.getChannel().position(first);remaining=end-first;
		}
		@Override
		public int read()throws IOException{
			if(remaining==0){return -1;}
			final int value=file.read();if(value>=0){remaining--;}return value;
		}
		@Override
		public int read(final byte[] data,final int offset,final int length)throws IOException{
			if(data==null){throw new NullPointerException();}
			if(offset<0 || length<0 || length>data.length-offset){throw new IndexOutOfBoundsException();}
			if(length==0){return 0;}if(remaining==0){return -1;}
			final int n=file.read(data,offset,(int)Math.min(remaining,length));if(n>0){remaining-=n;}return n;
		}
		@Override
		public void close()throws IOException{file.close();}
		private final FileInputStream file;
		private long remaining;
	}

	/** Parse bounded, canonical A48 control integers with the existing product validator. */
	private static long number(final LineParser1 parser,final int term,final long max){
		parser.setBounds(term);return FamilyProfileA48.integer(parser.line(),parser.a(),parser.b(),true,max);
	}

	/** Nonnegative int32 values need at most six A48 digits, including a one-digit zero. */
	private static int digits(final int value){return Math.max(1,(32-Integer.numberOfLeadingZeros(value)+5)/6);}
	private static String identity(final Row row){return row.namespace+":"+row.family;}

	/** Rehydrate a v3 row's family key; namespace comes from the verified companion summary. */
	private static void readKeyMetadata(final Row row,final byte[] line,final int width){
		require(line!=null && line.length>0,"Missing key-only family identity");
		for(byte b:line){require(b!='\t',"Key-only family identity cannot contain TAB");}
		row.namespace="";row.family=new String(line,StandardCharsets.US_ASCII);row.mode="nonempty";
		row.width=width;row.members=1;row.residues=0;row.words=0;
		if(row.values==null || row.values.length!=width){row.values=new char[width];}
		row.support=null;row.occupancy=null;
	}

	/** Return the single namespace that v3 key rows inherit after export. */
	private static String summaryNamespace(final Path summary)throws IOException{
		final java.util.List<String> lines=Files.readAllLines(summary,StandardCharsets.US_ASCII);
		require(lines.size()==2,"Profile summary requires header and one data row");
		final String[] keys=lines.get(0).split("\t",-1),values=lines.get(1).split("\t",-1);
		require(keys.length==values.length,"Malformed profile summary");
		String namespace=null;
		for(int i=0;i<keys.length;i++){
			if(keys[i].equals("namespace")){
				require(namespace==null,"Duplicate summary namespace");
				namespace=values[i];
			}
		}
		require(namespace!=null && namespace.matches("[A-Za-z0-9_-]+"),"Key-only export requires a valid summary namespace");
		return namespace;
	}

	/** Write/read exact little-endian uint64 index words; physical values remain signed-long nonnegative. */
	private static void putLong(final byte[] bytes,final int at,final long value){
		assert(value>=0) : "Index ordinals/physical offsets are nonnegative";
		for(int i=0;i<8;i++){bytes[at+i]=(byte)(value>>>(8*i));}
	}
	private static long getLong(final byte[] bytes,final int at){
		long value=0;for(int i=0;i<8;i++){value|=(bytes[at+i]&255L)<<(8*i);}return value;
	}
	private static void require(final boolean condition,final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	public static final int BLOCK=64;
	public static final String MAGIC="#family_profile_a48\tversion=2\tlayout=block_family_fixed\tblock=64\tregisters=a48-stream16\tcounts=occupancy,difference\tindex=uint64le\tfields=10";
	public static final String MAGIC_KEYS_STREAM16="#family_profile_a48\tversion=3\tlayout=block_family_keys\tblock=64\tregisters=a48-stream16\tcounts=none\tindex=uint64le\tfields=3";
	public static final String MAGIC_KEYS_TRIPLET="#family_profile_a48\tversion=3\tlayout=block_family_keys\tblock=64\tregisters=a48-triplet\tcounts=none\tindex=uint64le\tfields=3";
	private static final byte[] END_BYTES="#end".getBytes(StandardCharsets.US_ASCII);
	private static final long MAX_OFFSET=1L<<48;

	/** True iff a header is one of the exact supported count-bearing or key-only block layouts. */
	public static boolean recognizes(final String header){
		return header!=null && Layout.find(header.getBytes(StandardCharsets.US_ASCII))!=null;
	}

	/** Return the portable resource label for one exact supported block header. */
	public static String format(final String header){
		return Layout.parse(header==null ? null : header.getBytes(StandardCharsets.US_ASCII)).format;
	}

	/** True for exact recognized block resource labels returned by {@link #format}. */
	public static boolean isBlockFormat(final String format){
		if(format!=null){
			for(Layout layout:Layout.values()){
				if(format.equals(layout.format)){return true;}
			}
		}
		return false;
	}

	private enum Layout{
		COUNTS_V2(MAGIC,FamilyProfileA48.ENCODING,true),
		KEYS_STREAM16(MAGIC_KEYS_STREAM16,FamilyProfileA48.ENCODING,false),
		KEYS_TRIPLET(MAGIC_KEYS_TRIPLET,"a48-triplet",false);

		Layout(final String magic_,final String encoding_,final boolean counted_){
			magic=magic_;encoding=encoding_;counted=counted_;
			format=counted ? "family_profile_a48_block_v1" :
				encoding.equals(FamilyProfileA48.ENCODING) ? "family_profile_a48_keyblock_stream16_v1" :
				"family_profile_a48_keyblock_triplet_v1";
		}

		static Layout keys(final String encoding){
			for(Layout layout:values()){
				if(!layout.counted && layout.encoding.equals(encoding)){return layout;}
			}
			throw new IllegalArgumentException("Unknown key-only profile encoding: "+encoding);
		}

		static Layout find(final byte[] magic){
			if(magic!=null){
				for(Layout layout:values()){
					if(Arrays.equals(magic,layout.magic.getBytes(StandardCharsets.US_ASCII))){return layout;}
				}
			}
			return null;
		}

		static Layout parse(final byte[] magic){
			final Layout layout=find(magic);
			if(layout!=null){return layout;}
			throw new IllegalArgumentException("Unsupported block-profile header/version/layout");
		}

		final String magic,encoding,format;
		final boolean counted;
	}
}
