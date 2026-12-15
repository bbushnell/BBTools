package ddl;

import java.io.IOException;

import structures.ByteBuilder;

/** Shared bounded serialization for dense unsigned 16-bit DDL register rows.
 * Binary formats are little-endian; packed A48 text is most-significant-bit first.
 * Methods retain no buffers. Callers own the input, register row and output builder
 * and must prevent concurrent mutation while a call is in progress.
 * @author Yelan
 */
public final class DDLRegisterCodec{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	private DDLRegisterCodec(){}

	/*--------------------------------------------------------------*/
	/*----------------           Decoding           ----------------*/
	/*--------------------------------------------------------------*/

	/** Decodes a complete compact register payload slice into a caller-owned uint16 row. */
	public static void decode(byte[] input, int length, String encoding, char[] row) throws IOException{
		decode(input, 0, length, encoding, row);
	}

	/** Strict decoder for one compact payload slice into a nonempty register row.
	 * Variable A48 has TAB separators and fixed formats have none. The
	 * payload must fill the row exactly, with zero padding and no trailing bytes.
	 * A rejected payload may have already changed part of the destination row.
	 * @param offset first input byte, inclusive
	 * @param length number of bytes to consume
	 * @param encoding one of u16, a48, a48-triplet, a48-stream16, packed18 or packed24
	 * @param row destination registers; its length determines the expected payload size
	 * @throws IOException if the slice, encoding, values or payload length is invalid
	 */
	public static void decode(byte[] input, int offset, int length, String encoding, char[] row) throws IOException{
		if(input==null || encoding==null || row==null || row.length<1 || offset<0 || length<0
				|| offset>input.length || length>input.length-offset){
			throw new IOException("Invalid decoder buffer");
		}
		int cursor=offset;
		final int limit=offset+length;
		if(encoding.equals("u16")){
			if(length!=expectedBytes(row.length, 16, 8)){throw new IOException("Wrong u16 byte count");}
			for(int b=0; b<row.length; b++){row[b]=(char)((input[cursor++]&255)|((input[cursor++]&255)<<8));}
		}else if(encoding.equals("a48-triplet")){
			if(length!=expectedBytes(row.length, 18, 6)){throw new IOException("Wrong triplet byte count");}
			for(int b=0; b<row.length; b++){
				final int high=symbol(input[cursor++]);
				if(high>15){throw new IOException("Triplet exceeds uint16");}
				row[b]=(char)((high<<12)|(symbol(input[cursor++])<<6)|symbol(input[cursor++]));
			}
		}else if(encoding.equals("a48-stream16")){
			if(length!=expectedBytes(row.length, 16, 6)){throw new IOException("Wrong packed A48 byte count");}
			int pending=0, used=0;
			for(int b=0; b<row.length; b++){
				while(used<16){pending=(pending<<6)|symbol(input[cursor++]); used+=6;}
				used-=16; row[b]=(char)(pending>>>used); pending&=(1<<used)-1;
			}
			if(pending!=0){throw new IOException("Nonzero final A48 padding");}
		}else if(encoding.equals("a48")){
			for(int b=0; b<row.length; b++){
				int value=0, digits=0;
				while(cursor<limit && input[cursor]!='\t'){
					if(++digits>3){throw new IOException("Oversized A48 integer");}
					value=(value<<6)|symbol(input[cursor++]);
				}
				if(digits==0 || value>65535){throw new IOException("Missing or oversized A48 value");}
				row[b]=(char)value;
				if(b+1<row.length){
					if(cursor>=limit || input[cursor++]!='\t'){throw new IOException("Missing A48 delimiter");}
				}
			}
		}else if(encoding.equals("packed24") || encoding.equals("packed18")){
			final int bits=encoding.equals("packed24") ? 24 : 18;
			if(length!=expectedBytes(row.length, bits, 8)){throw new IOException("Wrong packed byte count");}
			long pending=0; int used=0;
			for(int b=0; b<row.length; b++){
				while(used<bits){pending|=(long)(input[cursor++]&255)<<used; used+=8;}
				final long value=pending&((1L<<bits)-1);
				if(value>65535){throw new IOException("Packed value exceeds uint16");}
				row[b]=(char)value; pending>>>=bits; used-=bits;
			}
			if(pending!=0){throw new IOException("Nonzero final packed padding");}
		}else{throw new IOException("Unknown encoding: "+encoding);}
		if(cursor!=limit){throw new IOException("Trailing register bytes");}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Encoding           ----------------*/
	/*--------------------------------------------------------------*/

	/** A48 triplets pad each16-bit key to18bits; stream16 packs BEFORE A48 encoding.
	 * The stream is MSB-first, padded only at its final6-bit character. Binary baselines
	 * remain little endian and are explicitly distinct from the requested A48 formats.
	 * Appends one register row without clearing the caller's builder. An empty row
	 * appends no payload bytes.
	 */
	public static void encode(char[] row, String encoding, ByteBuilder buffer){
		assert(row!=null && buffer!=null) : "Serialization requires complete register values and an output buffer";
		if(encoding==null){throw new IllegalArgumentException("Unknown register encoding: null");}
		if(encoding.equals("a48")){
			for(int b=0; b<row.length; b++){if(b>0){buffer.tab();} buffer.appendA48((int)row[b]);}
		}else if(encoding.equals("a48-triplet")){
			for(char value : row){
				buffer.append((byte)(48+(value>>>12))).append((byte)(48+((value>>>6)&63))).append((byte)(48+(value&63)));
			}
		}else if(encoding.equals("a48-stream16")){
			long pending=0; int used=0;
			for(char value : row){
				pending=(pending<<16)|value; used+=16;
				while(used>=6){used-=6; buffer.append((byte)(48+((pending>>>used)&63)));}
				pending&=(1L<<used)-1;
			}
			if(used>0){buffer.append((byte)(48+((pending<<(6-used))&63)));}
		}else{
			final int bits=encoding.equals("u16") ? 16 : encoding.equals("packed24") ? 24 : encoding.equals("packed18") ? 18 : -1;
			if(bits<0){throw new IllegalArgumentException("Unknown register encoding: "+encoding);}
			long pending=0; int used=0;
			for(char value : row){
				pending|=(long)value<<used; used+=bits;
				while(used>=8){buffer.append((byte)pending); pending>>>=8; used-=8;}
			}
			if(used>0){buffer.append((byte)pending);}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Format primitives      ----------------*/
	/*--------------------------------------------------------------*/

	/** Converts one stored A48 byte to its six-bit value, rejecting other bytes. */
	private static int symbol(byte value) throws IOException{
		final int symbol=value-48;
		if(symbol<0 || symbol>63){throw new IOException("Invalid A48 symbol");}
		return symbol;
	}

	/** Returns the ceiling payload size, rejecting rows beyond an int-indexed buffer. */
	private static int expectedBytes(int values, int valueBits, int symbolBits) throws IOException{
		final long bits=(long)values*valueBits;
		final long bytes=(bits+symbolBits-1)/symbolBits;
		if(bytes>Integer.MAX_VALUE){throw new IOException("Register row is too large");}
		return (int)bytes;
	}
}
