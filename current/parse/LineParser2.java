package parse;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;

import fileIO.ByteFile;
import shared.Tools;
import structures.ByteBuilder;

/** Forward-only scanner with bounded auxiliary memory.
 * Main advantage is having a bounded memory footprint for very long lines.
 * 
 * <p>Forward-only byte scanner retaining only its input and cursor. maxTerm is ignored.
 * Indexed access may revisit the current field but cannot move backwards; reset()
 * restores traversal before field zero. Check hasMore() before no-argument reads.
 * Strings decode as US-ASCII and byte-array results are copies. Input is borrowed;
 * one thread owns each mutable instance. Empty and trailing fields are retained.
 *
 * @author Brian Bushnell
 * @date May 24, 2023
 *
 */
public final class LineParser2 implements LineParser{

	/*--------------------------------------------------------------*/
	/*----------------             Main             ----------------*/
	/*--------------------------------------------------------------*/

	//For testing
	//Syntax: LineParser fname/literal delimiter 
	/** Test method for LineParser2 functionality.
	 * @param args Command-line arguments: [filename/literal, delimiter] */
	public static void main(String[] args){
		assert(args.length==2);
		String fname=args[0];
		String dstring=args[1];
		assert(dstring.length()==1);

		final ArrayList<byte[]> lines;
		if(new File(fname).exists()){
			lines=ByteFile.toLines(fname);
		}else{
			lines=new ArrayList<byte[]>(1);
			lines.add(fname.getBytes());
		}

		LineParser2 lp=new LineParser2(dstring.charAt(0));
		for(byte[] line : lines){
			lp.set(line);
			System.out.println(lp);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Constructors         ----------------*/
	/*--------------------------------------------------------------*/

	/** Constructs a LineParser2 with the specified byte delimiter.
	 * @param delimiter_ The byte value to use as field delimiter */
	public LineParser2(byte delimiter_){delimiter=delimiter_;}

	/** Constructs a LineParser2 with the specified ASCII delimiter.
	 * @param delimiter_ ASCII value of delimiter (must be 0-127) */
	public LineParser2(int delimiter_){
		assert(delimiter_>=0 && delimiter_<=127);
		delimiter=(byte)delimiter_;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public LineParser2 set(byte[] line_){
		reset();
		line=line_;
		return this;
	}

	@Override
	public LineParser2 set(byte[] line_, int maxTerm){
		return set(line_);
	}

	@Override
	public LineParser2 clear(){
		line=null;
		a=b=currentTerm=-1;
		return this;
	}

	@Override
	public LineParser2 reset(){
		a=b=currentTerm=-1;
		return this;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Parse Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Advances to the next field and parses it as an integer.
	 * @return The integer value of the next field */
	public int parseInt(){
		advance();
		return Parse.parseInt(line, a, b);
	}

	/** Advances to the next field and parses it as a long.
	 * @return The long value of the next field */
	public long parseLong(){
		advance();
		return Parse.parseLong(line, a, b);
	}

	/** Advances to the next field and parses it as a float.
	 * @return The float value of the next field */
	public float parseFloat(){
		advance();
		return Parse.parseFloat(line, a, b);
	}

	/** Advances to the next field and parses it as a float using A48 encoding.
	 * @return The float value of the next field decoded from A48 */
	public float parseFloatA48(){return parseFloatA48Next(32);}

	/** Advances to the next field and decodes an A48 float of the specified width. */
	public float parseFloatA48Next(final int bits){
		advance();
		return Parse.parseFloatA48(line, a, b, bits);
	}

	/** Advances to the next field and decodes A48 raw double bits.
	 * Signed zero, infinities and quiet-NaN payloads are preserved.
	 */
	public double parseDoubleA48(){
		advance();
		return Double.longBitsToDouble(Parse.parseLongA48(line, a, b));
	}

	/** Decodes an unsigned24-bit A48 payload as the high24 bits of a finite float32. */
	public float parseFloatA48Truncated24(){
		return parseFloatA48Truncated(24);
	}

	/** Decodes one to precision/6 A48 symbols and fills omitted low float32 bits with zeros. */
	public float parseFloatA48Truncated(final int precision){
		if(precision!=18 && precision!=24){throw new IllegalArgumentException("A48 reduced weight precision must be18 or24");}
		return parseFloatA48Next(precision);
	}

	/** Reads canonical high-24-bit package values without changing the existing width-aware readers. */
	public static float parseFloatA48High24(final byte[] line, final int a, final int b){
		assert(line!=null && a>=0 && a<=b && b<=line.length) :
			"Compact family readers must supply one bounded A48 field before decoding";
		if(b-a>1 && line[a]=='0'){throw new IllegalArgumentException("Noncanonical A48 float24");}
		return Parse.parseFloatA48(line, a, b, 24);
	}

	/** Advances to the next field and parses it as a double.
	 * @return The double value of the next field */
	public double parseDouble(){
		advance();
		return Parse.parseDouble(line, a, b);
	}

	/**
	 * Advances to the next field and returns a byte at the specified offset.
	 * @param offset Offset from the start of the current field
	 * @return The byte at the specified offset within the field
	 */
	public byte parseByte(int offset){
		advance();
		int index=a+offset;
		assert(index<b);
		return line[index];
	}

	/** Advances to the next field and parses it as a String.
	 * @return The String value of the next field */
	public String parseString(){
		int len=advance();
		return new String(line, a, len, StandardCharsets.US_ASCII);
	}

	/*--------------------------------------------------------------*/

	@Override
	public int parseInt(int term){
		advanceTo(term);
		return Parse.parseInt(line, a, b);
	}

	@Override
	public long parseLong(int term){
		advanceTo(term);
		return Parse.parseLong(line, a, b);
	}

	@Override
	public float parseFloat(int term){
		advanceTo(term);
		return Parse.parseFloat(line, a, b);
	}

	/** Advances to the specified term and parses it as a float using A48 encoding.
	 * @param term The term index to advance to
	 * @return The float value of the specified term decoded from A48 */
	public float parseFloatA48(int term){
		return parseFloatA48(term, 32);
	}

	/** Reads the requested A48 float field at the declared storage width. */
	public float parseFloatA48(int term, int bits){
		advanceTo(term);
		return Parse.parseFloatA48(line, a, b, bits);
	}

	/** Advances to the specified term and decodes A48 raw double bits.
	 * Signed zero, infinities and quiet-NaN payloads are preserved.
	 */
	public double parseDoubleA48(int term){
		advanceTo(term);
		return Double.longBitsToDouble(Parse.parseLongA48(line, a, b));
	}

	@Override
	public double parseDouble(int term){
		advanceTo(term);
		return Parse.parseDouble(line, a, b);
	}

	@Override
	public byte parseByte(int term, int offset){
		advanceTo(term);
		int index=a+offset;
		assert(index<b);
		return line[index];
	}

	@Override
	public byte[] parseByteArray(int term){
		int len=advanceTo(term);
		return Arrays.copyOfRange(line, a, b);
	}

	@Override
	public byte[] parseByteArrayFromCurrentField(){
		return Arrays.copyOfRange(line, a, b);
	}

	@Override
	public String parseString(int term){
		int len=advanceTo(term);
		return new String(line, a, len, StandardCharsets.US_ASCII);
	}

	@Override
	public ByteBuilder appendTerm(ByteBuilder bb, int term){
		final int len=setBounds(term);
		for(int i=a; i<b; i++){bb.append(line[i]);}
		return bb;
	}

	/*--------------------------------------------------------------*/

	@Override
	public int parseIntFromCurrentField(){
		return Parse.parseInt(line, a, b);
	}

	@Override
	public String parseStringFromCurrentField(){
		return new String(line, a, b-a, StandardCharsets.US_ASCII);
	}

	/** Returns the first byte of the current field without advancing.
	 * @return The first byte of the current field */
	public byte parseByteFromCurrentField(){
		return line[a];
	}

	/*--------------------------------------------------------------*/
	/*----------------         Query Methods        ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public boolean startsWith(String s){
		return Tools.startsWith(line, s);
	}

	@Override
	public boolean startsWith(char c){
		return Tools.startsWith(line, c);
	}

	@Override
	public boolean startsWith(byte b){
		return Tools.startsWith(line, b);
	}

	@Override
	public boolean termStartsWith(String s, int term){
		final int len=advanceTo(term);
		if(len<s.length()){return false;}
		for(int i=0; i<s.length(); i++){
			char c=s.charAt(i);
			if(c!=line[a+i]){return false;}
		}
		return true;
	}

	@Override
	public boolean termEquals(String s, int term){
		final int len=advanceTo(term);
		if(len!=s.length()){return false;}
		for(int i=0; i<s.length(); i++){
			char c=s.charAt(i);
			if(c!=line[a+i]){return false;}
		}
		return true;
	}

	@Override
	public boolean termEquals(char c, int term){
		final int len=setBounds(term);
		return len==1 && line[a]==c;
	}

	@Override
	public boolean termEquals(byte c, int term){
		final int len=setBounds(term);
		return len==1 && line[a]==c;
	}

	/** Reads an existing current or later field's length without changing the cursor. */
	@Override
	public int length(int term){
		int a0=a, b0=b, c0=currentTerm;
		int len=advanceTo(term);
		a=a0; b=b0; currentTerm=c0;
		return len;
	}

	@Override
	public int currentFieldLength(){
		return b-a;
	}

	@Override
	public byte[] line(){return line;}

	@Override
	public int a(){return a;}

	@Override
	public int b(){return b;}

	/*--------------------------------------------------------------*/
	/*----------------        Advance Methods       ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public int setBounds(int term){
		return advanceTo(term);
	}

	/**
	 * Advances to the next field by moving past the delimiter.
	 * Sets boundaries (a,b) to encompass the next field.
	 * @return Length of the field that was advanced to
	 */
	public final int advance(){
		currentTerm++;
		b++;
		a=b;
		while(b<line.length && line[b]!=delimiter){b++;}
		return b-a;
	}

	/** Advances forward by the specified number of terms/fields.
	 * @param terms Number of fields to advance */
	public void advanceBy(int terms){
		for(; terms>0; terms--){
			advance();
		}
	}

	/** Advances to the field before toTerm unless already at toTerm, in which case nothing moves.
	 * @param toTerm Zero-based target index, no earlier than the current field */
	public void advanceToBefore(int toTerm){
		assert(toTerm>=currentTerm) : "Can't advance backwards: "+currentTerm+">"+toTerm;
		for(toTerm--; currentTerm<toTerm;){
			advance();
		}
	}

	//Advances to actual term
	/**
	 * Advances to the specified term number.
	 * @param toTerm Target term number to advance to
	 * @return Length of the field at the target term
	 */
	private int advanceTo(int toTerm){
		assert(toTerm>=currentTerm) : "Can't advance backwards: "+currentTerm+">"+toTerm;
		for(toTerm--; currentTerm<=toTerm;){
			advance();
		}
		return b-a;
	}

	@Override
	public int incrementA(int amt){
		a+=amt;
		return b-a;
	}

	@Override
	public int incrementB(int amt){
		b+=amt;
		return b-a;
	}

	/**
	 * Manually sets byte boundaries without changing the current field ordinal.
	 * The caller must keep both bounds within the borrowed line, with a_ no greater than b_.
	 * @param a_ Inclusive start position of current field
	 * @param b_ Exclusive end position of current field
	 */
	public void setBounds(int a_, int b_){
		a=a_;
		b=b_;
	}

	@Override
	public boolean hasMore(){
		return b<line.length;
	}

	@Override
	public int lineLength(){
		return line.length;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public String toString(){
		return /*toList().toString()+"\n"*/"a="+a+", b="+b+", line.length="+line.length;
	}

	/** Parses all remaining fields in the line as Strings.
	 * @return ArrayList containing all remaining fields as Strings */
	public ArrayList<String> toList(){
		ArrayList<String> list=new ArrayList<String>();
		do{
			list.add(parseString());
		}while(b<line.length);
		return list;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Start index of the current field */
	private int a=-1;
	/** End index of the current field (exclusive) */
	private int b=-1;
	/** Index of the current term/field being processed */
	private int currentTerm=-1;
	/** The line being parsed as a byte array */
	private byte[] line;

	/** The byte value used as field delimiter */
	public final byte delimiter;

}
