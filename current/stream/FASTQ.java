package stream;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;

import dna.Data;
import dna.Gene;
import fileIO.ByteFile;
import fileIO.ReadWrite;
import fileIO.TextFile;
import shared.KillSwitch;
import shared.Shared;
import shared.Tools;
import simd.Vector;
import structures.ByteBuilder;

/**
 * FASTQ/SCARF parsing, serialization and header/quality heuristics.
 * Quality, pairing, custom-header and diagnostic settings are mutable global state;
 * configure them before use and do not assume independent concurrent detection.
 * Byte-quad decoders retain input arrays and convert qualities in place. Detection
 * is heuristic and path-dependent, not a standalone guarantee of valid input.
 *
 * @author Brian Bushnell
 */
public class FASTQ{

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

//	public static boolean isInterleaved(String fname){
//		if(!TEST_INTERLEAVED && !FORCE_INTERLEAVED){return false;}
//		assert(tf.is!=System.in && !tf.name.equals("stdin") && !tf.name.startsWith("stdin."));
//		if(tf.is!=System.in && !tf.name.equals("stdin") && !tf.name.startsWith("stdin.")){return FORCE_INTERLEAVED;}
//		String s=null;
//
//		String[] oct=new String[8];
//	}

//	public static boolean isInterleaved_old(String fname){
////		assert(false) : TEST_INTERLEAVED+", "+FORCE_INTERLEAVED;
//		if(!TEST_INTERLEAVED && !FORCE_INTERLEAVED){
//			testQuality(fname);
//			return false;
//		}
//		assert(!fname.equals("stdin") && !fname.startsWith("stdin."));
//		if(fname.equals("stdin") || fname.startsWith("stdin.")){return FORCE_INTERLEAVED;}
////		TextFile tf=new TextFile(fname);
////		assert(tf.is!=System.in);
////		if(tf.is==System.in){return FORCE_INTERLEAVED;}
//
//		String[] oct=new String[8];
//		int cntr=0;
//
//		{
//			InputStream is=ReadWrite.getInputStream(fname, false, false);
//			BufferedReader br=new BufferedReader(new InputStreamReader(is));
//			try{
//				for(String s=br.readLine(); s!=null && cntr<8; s=br.readLine()){
//					oct[cntr]=s;
//					cntr++;
//				}
//			}catch(IOException e){
//				// TODO Auto-generated catch block
//				e.printStackTrace();
//			}
//		}
//
//		if(oct[0]==null){return false;}
//
//		testQuality(oct);
//
//		if(cntr<8){return false;}
////		assert(false);
//		assert(oct[0]==null || oct[0].startsWith("@")) : "Does not appear to be a valid FASTQ file:\n"+new String(oct[0]);
//		assert(oct[2]==null || oct[2].startsWith("+")) : "Does not appear to be a valid FASTQ file:\n"+new String(oct[2]);
//		assert(oct[4]==null || oct[4].startsWith("@")) : "Does not appear to be a valid FASTQ file:\n"+new String(oct[4]);
//		assert(oct[6]==null || oct[6].startsWith("+")) : "Does not appear to be a valid FASTQ file:\n"+new String(oct[6]);
//
//		if(FORCE_INTERLEAVED){return true;}
//		if(PARSE_CUSTOM && fname.contains("_interleaved.f")){
//			return true;
//		}
//
//		return testPairNames(oct[0], oct[4]);
//	}

	/**
	 * Scans for the first two greater-than-prefixed lines for pairing heuristics.
	 * I/O exceptions are printed and the partially populated array is returned.
	 * @param fname Path to the FASTA file
	 * @return Null for null/stdin names; otherwise two slots, null where a header is missing
	 */
	private static String[] getFirstTwoFastaHeaders(String fname){
		if(fname==null){return null;}
		if(fname.equalsIgnoreCase("stdin") || fname.toLowerCase().startsWith("stdin.")){return null;}

		String[] headers=new String[2];
		int cntr=0;

		{
			//TODO: Probable resource leak - this probe owns the opened input/reader but
			//does not close either on completion or after an IOException.
			InputStream is=ReadWrite.getInputStream(fname, false, false);
			BufferedReader br=new BufferedReader(new InputStreamReader(is));
			try{
				for(String s=br.readLine(); s!=null && cntr<2; s=br.readLine()){
					if(s.startsWith(">")){
						headers[cntr]=s;
						cntr++;
					}
				}
			}catch(IOException e){
				// TODO Auto-generated catch block
				e.printStackTrace();
			}
		}
		return headers;
	}

	/**
	 * Prescans the first octet using the quality heuristic, unless detection is disabled
	 * or the name is null/stdin. May mutate global detection, encoding and warning state.
	 * @param fname Path to the FASTQ file
	 * @return Current input offset, possibly changed by the prescan
	 */
	public static byte testQuality(String fname){
		if(fname==null){return ASCII_OFFSET;}
		if(!DETECT_QUALITY || fname.equalsIgnoreCase("stdin") || fname.toLowerCase().startsWith("stdin.")){return ASCII_OFFSET;}

		ArrayList<String> oct=fileIO.FileFormat.getFirstOctet(fname);
		return testQuality(oct);
	}

	/**
	 * Prescans a file for quality encoding and pairing according to current global flags.
	 * Returns FORCE_INTERLEAVED without loading lines when both tests are disabled;
	 * an unavailable octet also returns that override. Does not restore detection state.
	 *
	 * @param fname Path to the FASTQ file
	 * @param allowIdentical Whether identical read names indicate pairing
	 * @return true if the file appears to contain interleaved pairs
	 */
	public static boolean isInterleaved(final String fname, final boolean allowIdentical){
		if(!DETECT_QUALITY && !TEST_INTERLEAVED){return FORCE_INTERLEAVED;}
		final ArrayList<String> oct=fileIO.FileFormat.getFirstOctet(fname);
		if(oct==null){return FORCE_INTERLEAVED;}

		if(DETECT_QUALITY){testQuality(oct);}
		if(TEST_INTERLEAVED){return testInterleaved(oct, fname, allowIdentical);}
		return FORCE_INTERLEAVED;
	}

	/**
	 * Tests pairing from at least eight nonnull lines, asserting FASTQ header/separator prefixes.
	 * Missing lines return false before overrides. Otherwise FORCE_INTERLEAVED or a
	 * PARSE_CUSTOM filename hint takes precedence over the name-pair heuristic.
	 * Does not validate sequence/quality lengths or quality encoding.
	 *
	 * @param oct List of first few lines from the file
	 * @param fname Original filename for error reporting
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if lines suggest interleaved paired reads
	 */
	public static boolean testInterleaved(ArrayList<String> oct, String fname, boolean allowIdentical){
		if(oct==null || oct.size()<8){return false;}
		for(String s : oct){
			if(s==null){return false;}
		}

		assert(oct.get(0).startsWith("@")) : "File "+fname+"\ndoes not appear to be a valid FASTQ file:\n"+new String(oct.get(0));
		assert(oct.get(2).startsWith("+")) : "File "+fname+"\ndoes not appear to be a valid FASTQ file:\n"+new String(oct.get(2));
		assert(oct.get(4).startsWith("@")) : "File "+fname+"\ndoes not appear to be a valid FASTQ file:\n"+new String(oct.get(4));
		assert(oct.get(6).startsWith("+")) : "File "+fname+"\ndoes not appear to be a valid FASTQ file:\n"+new String(oct.get(6));

		if(FORCE_INTERLEAVED){return true;}
		if(PARSE_CUSTOM && fname.contains("_interleaved.")){return true;}

		boolean b=testPairNames(oct.get(0), oct.get(4), allowIdentical);
		return b;
	}

	/**
	 * Probes two FASTA headers and applies overrides/name heuristics, not sequence validation.
	 * @param fname Path to the FASTA file
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if the file appears to contain interleaved pairs
	 */
	public static boolean testInterleavedFasta(String fname, boolean allowIdentical){
		String[] headers=getFirstTwoFastaHeaders(fname);
		return testInterleavedFasta(headers, fname, allowIdentical);
	}

	/**
	 * Tests nonnull FASTA headers; missing entries return false before overrides.
	 * Asserts greater-than prefixes, then checks FORCE_INTERLEAVED, a custom filename
	 * hint and finally testPairNames. Only the first two headers are compared.
	 *
	 * @param headers Array of FASTA headers to analyze
	 * @param fname Original filename for error reporting
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if headers suggest interleaved paired sequences
	 */
	private static boolean testInterleavedFasta(String[] headers, String fname, boolean allowIdentical){
		if(headers==null || headers.length<2){return false;}
		for(int i=0; i<headers.length; i++){
			if(headers[i]==null){return false;}
		}

		assert(headers[0]==null || headers[0].startsWith(">")) : "File "+fname+"\ndoes not appear to be a valid FASTA file:\n"+new String(headers[0]);
		assert(headers[1]==null || headers[1].startsWith(">")) : "File "+fname+"\ndoes not appear to be a valid FASTA file:\n"+new String(headers[0]);

		if(FORCE_INTERLEAVED){return true;}
		if(PARSE_CUSTOM && fname.contains("_interleaved.")){return true;}

		return testPairNames(headers[0], headers[1], allowIdentical);
	}

	/**
	 * Heuristically prescans up to two complete base/quality line pairs.
	 * SET_QIN or insufficient input returns the current offset. Otherwise may change
	 * input/output offsets, SET_QIN and DETECT_QUALITY, with warning/assertion checks.
	 * String contents are not changed; temporary quality arrays may be adjusted.
	 * This does not check header prefixes or base/quality length agreement.
	 *
	 * @param oct List of FASTQ lines including quality lines
	 * @return Detected ASCII offset (33 or 64)
	 */
	public static byte testQuality(ArrayList<String> oct){
		if(SET_QIN || oct==null || oct.size()<4 || oct.get(0)==null){return ASCII_OFFSET;}
		if(verbose){System.err.println("testQuality()");}
		int qflips=0;
		int onlyValidA33=0;
		for(int k=0; k<2; k++){
			final int a=1+4*k, b=3+4*k;
			if(oct.size()<=b || oct.get(a)==null || oct.get(b)==null){break;}//[FASTQ#001 FIXED] <=b (was <b): oct.get(b) needs size>=b+1, so a 7-line octet (complete read + truncated 2nd) else IndexOutOfBounds right here. (The null checks are dead-defensive — getFirstOctet never adds null.)
			byte[] bases=oct.get(a).getBytes();
			byte[] quals=oct.get(b).getBytes();
			//		assert(false) : Arrays.toString(quals);
			if(verbose){System.err.println(Arrays.toString(quals));}

			if(DETECT_QUALITY && bases.length>=MIN_LENGTH_TO_FORCE_ASCII_33){
				if(ASCII_OFFSET==33){
					//do nothing
				}else{
					if(warnQualityChange){System.err.println("Changed from ASCII-64 to ASCII-33 due to read of length "+bases.length+" while prescanning.");}
					ASCII_OFFSET=33;
					SET_QIN=true;
				}
				DETECT_QUALITY=false;
			}

			for(int i=0; i<quals.length; i++){
				final byte q0=quals[i];
				if(q0<33){onlyValidA33++;}

				int q=q0-ASCII_OFFSET; //Convert from ASCII33 to native.
				if(verbose){System.err.println(q);}
				if(DETECT_QUALITY){
					if(ASCII_OFFSET==33 && (q>QUAL_THRESH || (bases[i]=='N' && (q==31 || q==33)))){
						if(warnQualityChange && qflips<4){
							System.err.println("Changed from ASCII-33 to ASCII-64 on input quality "+(char)q0+" (Q"
									+(q)+") for base "+(char)(bases[i])+" at lines "+a+" and "+b+", position "+i+" while prescanning."
									//+Character.toString((char)(q+ASCII_OFFSET))
									);
						}
						qflips++;
						ASCII_OFFSET=64;
						if(DETECT_QUALITY_OUT){ASCII_OFFSET_OUT=64;}
						for(int j=0; j<=i; j++){
							quals[j]=(byte)(quals[j]-31);
						}
					}else if(ASCII_OFFSET==64 && (q<-5)){
						if(warnQualityChange && qflips<4){
							System.err.println("Changed from ASCII-64 to ASCII-33 on input quality "+(char)q0+" (Q"
									+(q)+") for base "+(char)(bases[i])+" at lines "+a+" and "+b+", position "+i+" while prescanning.");
						}
						ASCII_OFFSET=33;
						if(DETECT_QUALITY_OUT){ASCII_OFFSET_OUT=33;}
						qflips++;
						for(int j=0; j<=i; j++){
							quals[j]=(byte)(quals[j]+31);
						}
					}
				}
				//TODO: Probable bug STR385 - the ASCII64-to-33 branch leaves q computed with the old offset.
				//This assertion can reject that stale value; review caller-state reachability before changing detection policy.
				assert(q>=-5 || IGNORE_BAD_QUALITY) : "ASCII encoding for quality (currently ASCII-"+ASCII_OFFSET+") appears to be wrong for input quality "
								+(q+ASCII_OFFSET)+" for base "+(char)(bases[i])+" at lines "+a+" and "+b+", position "+i+".  Please manually set qin=33 or qin=64.\n"
					+oct.get(k)+"\n"+oct.get(k+3)+"\n"+Arrays.toString(oct.get(k+3).getBytes());
				assert(qflips<2 || IGNORE_BAD_QUALITY) : "Failed to auto-detect quality coding; quitting.  Please manually set qin=33 or qin=64.";
				if(DETECT_QUALITY && qflips==2){
					if(warnQualityChange){System.err.println("WARNING: Quality scores are outside of the normal range (0-41). Assuming ASCII-33.\n");}
					DETECT_QUALITY=false;
					ASCII_OFFSET=33;
					if(DETECT_QUALITY_OUT){ASCII_OFFSET_OUT=33;}
//					warnQualityChange=false;
				}
			}
		}

		if(onlyValidA33>0){ASCII_OFFSET=33;}
		return ASCII_OFFSET;
	}

	/**
	 * Applies the String name heuristic; null Read objects return false, null IDs do not.
	 *
	 * @param r1 First read
	 * @param r2 Second read
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if reads appear to be paired
	 */
	public static boolean testPairNames(Read r1, Read r2, boolean allowIdentical){
		if(r1==null || r2==null){return false;}
		boolean b=testPairNames(r1.id, r2.id, allowIdentical);
//		assert(b==testPairNames_old(r1.id, r2.id, allowIdentical)) : b+"\n"+r1.id+"\n"+r2.id;
//		assert(false);
		return b;
	}

	/**
	 * Heuristically matches nonnull names of identical total length.
	 * The space form matches a common prefix followed by " 1:" and " 2:", ignoring later content.
	 * The last-slash form matches "/1" and "/2" with identical prefixes and remaining suffixes.
	 * Identical names are the final fallback when allowed; this does not link Reads.
	 *
	 * @param id1 First read identifier
	 * @param id2 Second read identifier
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if the names suggest paired reads
	 */
	public static boolean testPairNames(String id1, String id2, boolean allowIdentical){

		final int len1=id1.length();
		final int len2=id2.length();
		if(len1!=len2){return false;} //Can happen in PacBio names, but never Illumina
		final int idxSlash1=id1.lastIndexOf('/');
		final int idxSlash2=id2.lastIndexOf('/');
		final int idxSpace1=id1.indexOf(' ');
		final int idxSpace2=id2.indexOf(' ');

//		System.out.println("idxSlash1="+idxSlash1+", idxSlash2="+idxSlash2+", idxSpace1="+idxSpace1+", idxSpace2="+idxSpace2);

//		System.err.println("A:");

		if(idxSpace1==idxSpace2 && idxSpace1>0 && len1>=idxSpace1+3 && len2>=idxSpace2+3){
			if(id1.charAt(idxSpace1+1)=='1' && id1.charAt(idxSpace1+2)==':' && id2.charAt(idxSpace2+1)=='2' && id2.charAt(idxSpace2+2)==':'){
				for(int i=0; i<idxSpace1; i++){
					if(id1.charAt(i)!=id2.charAt(i)){
						return false;
					}
				}
//				System.err.println("B");
				return true;
			}
		}
//		assert(false) : idxSpace1+", "+idxSpace2+", "+len1+", "+len2+"; "+(idxSpace1==idxSpace2)+", "+(idxSpace1>1)+", "+(len1>=idxSpace1+3)+", "+(len2>=idxSpace2+3);

		if(idxSlash1==idxSlash2 && idxSlash1>0 && len1>=idxSlash1+2 && len2>=idxSlash2+2){
			if(id1.charAt(idxSlash1+1)=='1' && id2.charAt(idxSlash2+1)=='2'){
				for(int i=0; i<idxSlash1; i++){
					if(id1.charAt(i)!=id2.charAt(i)){
						return false;
					}
				}
				//Here we try to weed out PacBio, which will differ after the last slash:
				for(int i=idxSlash1+2; i<len1; i++){
					if(id1.charAt(i)!=id2.charAt(i)){
						return false;
					}
				}
//				System.err.println("C");
				return true;
			}
		}

//		System.err.println("D");
		return (allowIdentical && id1.equals(id2));
	}

	/**
	 * Legacy implementation of pair name testing.
	 *
	 * @param id1 First read identifier
	 * @param id2 Second read identifier
	 * @param allowIdentical Whether identical names indicate pairing
	 * @return true if the names suggest paired reads
	 * @deprecated Use testPairNames instead
	 */
	@Deprecated
	public static boolean testPairNames_old(String id1, String id2, boolean allowIdentical){

		if(id1==null || id2==null){return false;}

		final int idxSlash1=id1.lastIndexOf('/');
		final int idxSlash2=id2.lastIndexOf('/');
		final int idxSpace1=id1.indexOf(' ');
		final int idxSpace2=id2.indexOf(' ');

		if(allowIdentical && idxSlash1<0 && idxSpace1<0){
			return id1.equals(id2);
		}

		//			System.out.println("idxSlash1="+idxSlash1+", idxSlash2="+idxSlash2+", idxSpace1="+idxSpace1+", idxSpace2="+idxSpace2);
		if(idxSlash1==idxSlash2 && idxSlash1>1){
			//				System.out.println("A");
			String[] split1=id1.split("/");
			String[] split2=id2.split("/");
			//				System.out.println(Arrays.toString(split1));
			//				System.out.println(Arrays.toString(split2));

			if(split1.length>1 && split2.length>1 && split1[0].equals(split2[0])){
				//					System.out.println("B");
				if(split1[split1.length-1].contains(" ")){
					split1[split1.length-1]=split1[split1.length-1].split(" ")[0];
					//						System.out.println("B1: "+Arrays.toString(split1));
				}
				if(split2[split2.length-1].contains(" ")){
					split2[split2.length-1]=split2[split2.length-1].split(" ")[0];
					//						System.out.println("B2: "+Arrays.toString(split2));
				}
				if(split1[split1.length-1].equals("1") && split2[split2.length-1].equals("2")){
					//						System.out.println("B3");
					return true;
				}
			}
		}

		if(idxSpace1==idxSpace2 && idxSpace1>=0){
			//				System.out.println("C");
			if(idxSpace1==idxSpace2 && idxSpace1>1){
				//					System.out.println("D");
				String[] split1=id1.split(" ");
				String[] split2=id2.split(" ");
				//					System.out.println(Arrays.toString(split1));
				//					System.out.println(Arrays.toString(split2));

				if(split1.length>1 && split2.length>1 && split1[0].equals(split2[0])){
					//						System.out.println("E");
					if(split1[1].startsWith("1:") && split2[1].startsWith("2:")){return true;}
				}
			}
		}
		return false;
	}

	/**
	 * Estimates initial output capacity from the existing ID, bases and qualities.
	 * This is a sizing hint: custom names and generated qualities may change output size.
	 * @param r The read to measure
	 * @return Capacity estimate, not the exact appended byte count
	 */
	private static int fastqLength(Read r){
		int len=6; //newlines, @, +
		len+=(r.id==null ? Tools.stringLength(r.numericID) : r.id.length());
		len+=r.length();
		len+=(r.quality==null ? 0 : r.quality.length);
		return len;
	}

	/**
	 * Appends one FASTQ entry without the final quality-line newline.
	 * Uses a custom or existing name (numericID fallback) and ASCII_OFFSET_OUT.
	 * Missing qualities are synthesized through Vector.appendFake; null bases yield
	 * empty sequence/quality lines. Retains existing builder contents; callers add the
	 * final newline. Does not validate matching base/quality lengths here.
	 *
	 * @param r The read to convert
	 * @param bb ByteBuilder to append to (created if null)
	 * @return ByteBuilder containing FASTQ-formatted data
	 */
	public static ByteBuilder toFASTQ(Read r, ByteBuilder bb){
		int len=fastqLength(r);
		final String id;
		final byte[] bases=r.bases, quals=r.quality;
		if(TAG_CUSTOM && (r.chrom>-1 && r.stop>-1)){
			id=CustomHeader.toString(r);
			if(id!=null){len+=id.length();}
		}else{
			id=r.id;
		}
		if(bb==null){bb=new ByteBuilder(len);}else{bb.ensureExtra(len);}

		bb.append('@');
		if(id==null){bb.append(r.numericID);}else{bb.append(id);}
		bb.nl();

//		if(bases!=null){for(byte b : bases){sb.append((char)b);}}
//		sb.append('\n');
//		sb.append('+');
//		sb.append('\n');
//		if(quals!=null){for(byte b : quals){sb.append((char)(b+ASCII_OFFSET_OUT));}}

		if(bases==null){
			bb.nl().appendln('+');
			if(verbose){System.err.println("A:\n"+bb);}
		}else{
			bb.append(bases);
			bb.nl().appendln('+');
			if(verbose){System.err.println("B:\n"+bb);}
			if(quals==null){
				final byte q=(byte)(Shared.FAKE_QUAL+ASCII_OFFSET_OUT);
				Vector.appendFake(bases, bb, q, ASCII_OFFSET_OUT);
//				final int blen=bases.length;
//				bb.ensureExtra(blen);
//				for(int i=0, j=bb.length; i<blen; i++, j++){
//					bb.array[j]=(AminoAcid.isFullyDefined(bases[i]) ? q : ASCII_OFFSET_OUT);
//				}
//				bb.length+=blen;
				if(verbose){System.err.println("C:\n"+bb);}
			}else{
				Vector.addAndAppend(quals, bb, ASCII_OFFSET_OUT);
//				bb.ensureExtra(quals.length);
//				for(int i=0, j=bb.length; i<quals.length; i++, j++){
//					byte q=quals[i];
//					bb.array[j]=(byte)(q+ASCII_OFFSET_OUT);
//				}
//				bb.length+=quals.length;
				if(verbose){System.err.println("D:\n"+bb);}
			}
		}
		if(verbose){System.err.println("E:\n"+bb);}

//		sb.append('\n');
		return bb;
	}

//	public static StringBuilder toFASTQ(Read r, StringBuilder sb){
//		int len=fastqLength(r);
//		final String id;
//		final byte[] bases=r.bases, quals=r.quality;
//		if(TAG_CUSTOM && (r.chrom>-1 && r.stop>-1)){
//			id=customID(r);
//			if(id!=null){len+=id.length();}
//		}else{
//			id=r.id;
//		}
//		if(sb==null){sb=new StringBuilder(len);}
//		else{sb.ensureCapacity(len);}
//
//		sb.append('@');
//		if(id==null){sb.append(r.numericID);}
//		else{sb.append(id);}
//		sb.append('\n');
//
////		if(bases!=null){for(byte b : bases){sb.append((char)b);}}
////		sb.append('\n');
////		sb.append('+');
////		sb.append('\n');
////		if(quals!=null){for(byte b : quals){sb.append((char)(b+ASCII_OFFSET_OUT));}}
//
//		if(bases==null){
//			sb.append('\n').append('+').append('\n');
//		}else{
//			char[] buffer=Shared.getTLCB(bases.length);
//			for(int i=0; i<bases.length; i++){buffer[i]=(char)bases[i];}
//			sb.append(buffer, 0, bases.length);
//			sb.append('\n').append('+').append('\n');
//			if(quals==null){
//				final char q=(char)(30+ASCII_OFFSET_OUT);
//				final int blen=bases.length;
//				for(int i=0; i<blen; i++){buffer[i]=q;}
//				sb.append(buffer, 0, blen);
//			}else{
//				for(int i=0; i<quals.length; i++){buffer[i]=(char)(quals[i]+ASCII_OFFSET_OUT);}
//				sb.append(buffer, 0, quals.length);
//			}
//		}
//
////		sb.append('\n');
//		return sb;
//	}

	/**
	 * Converts the TextFile batch returned by toReadList to an array; does not close tf.
	 *
	 * @param tf Text file containing FASTQ data
	 * @param maxReadsToReturn Positive batch-entry limit; an interleaved entry is a pair
	 * @param numericID Starting ID, advanced once per returned root/pair
	 * @param interleaved Whether to treat input as interleaved paired reads
	 * @return Array of parsed Read objects
	 */
	public static Read[] toReads(TextFile tf, int maxReadsToReturn, long numericID, boolean interleaved){
		ArrayList<Read> list=toReadList(tf, maxReadsToReturn, numericID, interleaved);
		assert(list.size()<=maxReadsToReturn);
		return list.toArray(new Read[list.size()]);
	}

	/**
	 * Removes an initial @ or greater-than marker when present; accepts unprefixed text.
	 * Optionally trims at the first Character.isWhitespace character. Returns the
	 * original String when no trimming or marker removal is needed.
	 * @param s Header line from FASTQ file
	 * @return Extracted ID, or null for null/empty input or an empty resulting range
	 */
	public static final String makeId(String s){
		if(s==null || s.length()<1){return null;}
		char c=s.charAt(0);
		int start=0, stop=s.length();
		if(c=='@' || c=='>'){start=1;}
		if(Shared.TRIM_READ_DESCRIPTION){
			for(int i=start; i<stop; i++){
				if(Character.isWhitespace(s.charAt(i))){
					stop=i;
					break;
				}
			}
		}
		return stop<=start ? null : start==0 && stop==s.length() ? s : s.substring(start, stop);
	}

	/**
	 * Extracts an ID from ASCII bytes, accepting @, greater-than or no prefix.
	 * Optional whitespace trimming tests each byte with Character.isWhitespace;
	 * constructs a new US-ASCII String without changing the byte array.
	 * @param s Header line from FASTQ file as byte array
	 * @return Extracted ID, or null for null/empty input or an empty resulting range
	 */
	public static final String makeId(byte[] s){//Seems fast enough
		if(s==null || s.length<1){return null;}
		byte c=s[0];
		int start=0, stop=s.length;
		if(c=='@' || c=='>'){start=1;}
		if(Shared.TRIM_READ_DESCRIPTION){//Could vectorize, unlikely to matter
			for(int i=start; i<stop; i++){
				if(Character.isWhitespace(s[i])){
					stop=i;
					break;
				}
			}
		}
		String id=null;
		if(stop>start){
			try{
				id=new String(s, start, stop-start, StandardCharsets.US_ASCII);
			}catch(OutOfMemoryError e){
				KillSwitch.memKill(e);
			}
		}
		return id;
	}

	/**
	 * Parses four-line records into new arrays, converting qualities and optionally
	 * legacy custom coordinates. Mutates global quality-detection state. Interleaved
	 * roots retain reciprocal mates and share a numericID; this overload does not apply
	 * PAIR_READS or FLIP_R2 after pairing. Partial records or an odd mate at EOF terminate
	 * through the fatal-input helpers. Retains caller ownership of tf; does not close it.
	 *
	 * @param tf Text file containing FASTQ data
	 * @param maxReadsToReturn Positive batch-entry limit; an interleaved entry is a pair
	 * @param numericID Starting ID, advanced once per returned root/pair
	 * @param interleaved Whether to treat input as interleaved paired reads
	 * @return List of parsed Read objects
	 */
	public static ArrayList<Read> toReadList(TextFile tf, int maxReadsToReturn, long numericID, boolean interleaved){
		String s=null;
		ArrayList<Read> list=new ArrayList<Read>(Data.min(16384, maxReadsToReturn));

		String[] quad=new String[4];

		int cntr=0;
		int added=0;

		Read prev=null;

		for(s=tf.nextLine(); s!=null && added<maxReadsToReturn; s=tf.nextLine()){
			quad[cntr]=s;
			cntr++;
			if(cntr==4){
				assert(quad[0].startsWith("@")) : "\nError in "+tf.name+", line "+tf.lineNum+"\n"+quad[0]+"\n"+quad[1]+"\n"+quad[2]+"\n"+quad[3]+"\n";
				assert(quad[2].startsWith("+")) : "\nError in "+tf.name+", line "+tf.lineNum+"\n"+quad[0]+"\n"+quad[1]+"\n"+quad[2]+"\n"+quad[3]+"\n";

//				if(quad[0].startsWith("@HW") || quad[0].startsWith("@FC")){ascii_offset=66;} //TODO: clumsy

				final String id=makeId(quad[0]);

				Read r=null;

				byte[] bases=quad[1].getBytes();
				byte[] quals=quad[3].getBytes();

				if(DETECT_QUALITY && bases.length>=MIN_LENGTH_TO_FORCE_ASCII_33){
					if(ASCII_OFFSET==33){
						//do nothing
					}else{

						if(warnQualityChange){
							if(numericID<1){
								System.err.println("Changed from ASCII-64 to ASCII-33 due to read of length "+bases.length+".");
							}else{
								warnQualityChange=false;
								System.err.println("Warning! Changed from ASCII-64 to ASCII-33 due to read of length "+bases.length+".");
								System.err.println("Up to "+numericID+" prior reads may have been generated with incorrect qualities.");
								System.err.println("If this is a problem you may wish to re-run with the flag 'qin=33' or 'qin=64'.");
							}
						}
						ASCII_OFFSET=33;
					}
					DETECT_QUALITY=false;
//					System.err.println("A: "+numericID+": "+bases.length);
				}

//				assert(false) : Arrays.toString(quals);
				for(int i=0; i<quals.length; i++){
					quals[i]-=ASCII_OFFSET; //Convert from ASCII33 to native.
					if(DETECT_QUALITY && ASCII_OFFSET==33 && (quals[i]>QUAL_THRESH /*|| (bases[i]=='N' && quals[i]>20)*/)){

//						System.err.println("B: "+numericID+": "+bases.length);
						if(warnQualityChange){
							if(numericID<1){
								System.err.println("Changed from ASCII-33 to ASCII-64 on input "+((char)quals[i])+": "+quals[i]+" -> "+(quals[i]-31));
//								assert(false) : FASTQ.DETECT_QUALITY+", "+FASTQ.IGNORE_BAD_QUALITY+", "+FASTQ.ASCII_OFFSET;
							}else{
								warnQualityChange=false;
								System.err.println("Warning! Changed from ASCII-33 to ASCII-64 on input "+((char)quals[i])+": "+quals[i]+" -> "+(quals[i]-31));
								System.err.println("Up to "+numericID+" prior reads may have been generated with incorrect qualities.");
								System.err.println("If this is a problem you may wish to re-run with the flag 'qin=33' or 'qin=64'.");
							}
						}
						ASCII_OFFSET=64;
						for(int j=0; j<=i; j++){
							quals[j]=(byte)(quals[j]-31);
						}
					}
					assert(quals[i]>=-5) : "\n"+quad[0]+"\n"+quad[3];
				}
//				assert(false) : Arrays.toString(quals);
//				assert(false) : new String(quad[0]);
				if(PARSE_CUSTOM && quad[0]!=null && quad[0].indexOf('_')>0){
					String[] answer=quad[0].split("_");
					if(answer.length>=5){
						try{
							int trueChrom=Gene.toChromosome(answer[1]);
							byte trueStrand=Byte.parseByte(answer[2]);
							int trueLoc=Integer.parseInt(answer[3]);
							int trueStop=Integer.parseInt(answer[4]);
							r=new Read(bases, quals, id, numericID, trueStrand, trueChrom, trueLoc, trueStop);
							r.setSynthetic(true);
						}catch(NumberFormatException e){
							throw new RuntimeException(e);
						}
					}
				}
				if(r==null){
					r=new Read(bases, quals, id, numericID);
				}

				cntr=0;

				if(interleaved){
					if(prev==null){prev=r;}else{
						prev.mate=r;
						r.mate=prev;
						r.setPairnum(1);
						list.add(prev);
						added++;
						numericID++;
						prev=null;
					}
				}else{
					list.add(r);
					added++;
					numericID++;
				}

				if(added>=maxReadsToReturn){break;}

//				System.out.println(r.chrom+", "+r.strand+", "+r.loc);
//				assert(false);
			}
		}
		//A batch limit is reached only after a complete record/pair. Residual state therefore
		//means EOF interrupted the input; returning list here would silently discard that data.
		if(cntr!=0){incompleteRecord(tf.name, cntr, quad[0]);}
		if(prev!=null){incompletePair(tf.name, prev);}
		assert(list.size()<=maxReadsToReturn);
		return list;
	}

	/**
	 * Parses four-line batches through quadToRead_slow, transferring line arrays into Reads.
	 * Interleaved entries are first mates with reciprocal links; PAIR_READS=false then
	 * clears the root's mate link, otherwise FLIP_R2 reverse-complements second mates.
	 * An initial unpaired detection pass can force ASCII-33 for long reads. Partial
	 * records or an odd interleaved tail terminate through fatal-input helpers.
	 * Does not close bf; parsing/quality settings are shared globals.
	 *
	 * @param bf ByteFile containing FASTQ data
	 * @param maxReadsToReturn Positive batch-entry limit; an interleaved entry is a pair
	 * @param numericID Starting ID, advanced once per returned root/pair
	 * @param interleaved Whether to treat input as interleaved paired reads
	 * @param flag Read flags for ordinary decoding; custom-coordinate constructors use their own flags
	 * @return List of parsed Read objects
	 */
	public static ArrayList<Read> toReadList(final ByteFile bf, final int maxReadsToReturn, long numericID, final boolean interleaved, final int flag){
		ArrayList<Read> list=new ArrayList<Read>(Data.min(8192, maxReadsToReturn));
		final byte[][] quad=new byte[4][];

		int cntr=0, added=0;
		Read prev=null;

		if(interleaved){
			for(byte[] s=bf.nextLine(); s!=null; s=bf.nextLine()){
				quad[cntr]=s;
				cntr++;
				if(cntr==4){
					cntr=0;
					final Read r=quadToRead_slow(quad, false, bf, numericID, flag);

					if(prev==null){prev=r;}else{
						prev.mate=r;
						r.mate=prev;
						r.setPairnum(1);
						list.add(prev);
						added++;
						numericID++;
						prev=null;
						if(added>=maxReadsToReturn){break;}
					}
				}
			}

			if(!PAIR_READS){
				for(Read r : list){r.mate=null;}
			}else if(FLIP_R2){
				for(Read r : list){r.mate.reverseComplementFast();}
			}

		}else{

			//Prevents problems with PacBio's weird quality numbers.  Usually.
			if(DETECT_QUALITY && numericID==0){//first read
				for(byte[] s=bf.nextLine(); s!=null; s=bf.nextLine()){
					if(cntr==1 && s.length>=MIN_LENGTH_TO_FORCE_ASCII_33){//Chances of ASCII-64 are vanishingly small
//						SET_QIN=true;
						DETECT_QUALITY=false;
						ASCII_OFFSET=33;
					}
					quad[cntr]=s;
					cntr++;
					if(cntr==4){
						cntr=0;
						final Read r=quadToRead_slow(quad, false, bf, numericID, flag);

						list.add(r);
						added++;
						numericID++;
						if(added>=maxReadsToReturn){return list;}
					}
				}
			}

			for(byte[] s=bf.nextLine(); s!=null; s=bf.nextLine()){
				quad[cntr]=s;
				cntr++;
				if(cntr==4){
					cntr=0;
					final Read r=quadToRead_slow(quad, false, bf, numericID, flag);

					list.add(r);
					added++;
					numericID++;
					if(added>=maxReadsToReturn){break;}
				}
			}
		}
		//Do not accept EOF with an unfinished quad or mate; complete batches leave both empty.
		if(cntr!=0){incompleteRecord(bf.name(), cntr, new String(quad[0], StandardCharsets.US_ASCII));}
		if(prev!=null){incompletePair(bf.name(), prev);}
		assert(list.size()<=maxReadsToReturn);
		return list;
	}

	/** Fails loudly before a trailing fragment can be reported as successfully parsed input. */
	private static void incompleteRecord(final String fname, final int lines, final String firstLine){
		assert(lines>0 && lines<4) : "Incomplete FASTQ reporting requires a partial four-line record; lines="+lines;
		errorState=true;
		KillSwitch.kill("Incomplete FASTQ record at end of file '"+fname+"': found "+lines+
			" of 4 lines. The input may be truncated or malformed.\nFirst line of fragment: "+firstLine);
	}

	/** Fails loudly when interleaved input ends after the first complete read of a pair. */
	private static void incompletePair(final String fname, final Read unpaired){
		assert(unpaired!=null) : "Interleaved EOF reporting requires the parsed first read whose mate is missing";
		errorState=true;
		KillSwitch.kill("Incomplete interleaved FASTQ pair at end of file '"+fname+"': read '"+unpaired.id+"' has no mate.");
	}

	/**
	 * Splits at the last two colons into new header/base/quality arrays at slots 0/1/3.
	 * Slot 2 is left untouched, including any prior value in a reused quad. The header
	 * has no added @ and this is intended for the SCARF decoder, not strict FASTQ validation.
	 *
	 * @param scarf SCARF-formatted line as byte array
	 * @param quad Existing quad array to populate (created if null)
	 * @return Supplied or new four-slot array; separator slot is not populated
	 */
	public static byte[][] scarfToQuad(final byte[] scarf, byte[][] quad){

		int a=-1, b=-1;
		final byte colon=':';
		for(int i=scarf.length-1; i>=0; i--){
			if(scarf[i]==colon){
				if(b<0){b=i;}else{
					assert(a<0);
					a=i;
					break;
				}
			}
		}
		if(a<0 || b<0){
			throw new RuntimeException("Misformatted scarf line: "+new String(scarf));
		}
		if(quad==null){quad=new byte[4][];}
		quad[0]=KillSwitch.copyOfRange(scarf, 0, a);
		quad[1]=KillSwitch.copyOfRange(scarf, a+1, b);
		quad[3]=KillSwitch.copyOfRange(scarf, b+1, scarf.length);
		return quad;
	}

	/** Decodes a FASTQ quad, retaining base/quality arrays and converting qualities in place.
	 * Asserts @ header, equal lengths and a null or bare-plus separator. Detection is
	 * limited by numericID in convertQualsVec; ordinary construction uses flag and may
	 * perform Read validation. Custom parsing takes its own path and has no ordinary
	 * fallback here. Not a SCARF entry point; callers must provide all required arrays.
	 * @param quad Header, bases, optional bare plus, ASCII qualities
	 * @param numericID Numeric identifier assigned to the read
	 * @param flag Read flags, including amino mode for quality conversion
	 * @param fname Filename used in assertion diagnostics
	 * @return Decoded Read; see the legacy custom-parser concern below */
	public static Read quadToReadVec(final byte[][] quad, long numericID, final int flag, String fname){
		final byte[] header=quad[0], bases=quad[1], plus=quad[2], quals=quad[3];

		assert(header.length>0 && header[0]==(byte)'@') :
			"\nError in "+fname+", record "+numericID+", with these 4 lines (missing header symbol):\n"+
			new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n";
		assert(plus==null || (plus.length==1 && plus[0]==(byte)'+')) :
			"\nError in "+fname+", record "+numericID+", with these 4 lines: (missing plus)\n"+
			new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n";
		assert(bases.length==quals.length) :
			"\nError in "+fname+", record "+numericID+", with these 4 lines (base-qual length mismatch):\n"+
			new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n";

		final String name=makeId(quad[0]);
		final boolean amino=(flag&Read.AAMASK)!=0;
		convertQualsVec(quals, bases, name, numericID, amino);

		if(PARSE_CUSTOM){
			//TODO: Probable bug - legacy parseCustom can disable PARSE_CUSTOM and return
			//null; unlike quadToRead_slow, this path has no ordinary Read fallback.
			Read r=parseCustom(bases, quals, header, name, numericID);
			assert(r!=null);
			return r;
		}
		try{
			final Read r=new Read(bases, quals, name, numericID, flag);
			if(amino){r.fixQuality();}
			return r;
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
			return null;//Unreachable
		}
	}

	/** Detects on IDs below eight when enabled, then converts the entire quality array.
	 * Amino mode subtracts the offset directly; nucleotide mode uses applyQualityOffset. */
	private static void convertQualsVec(final byte[] quals, final byte[] bases,
			final String name, final long numericID, final boolean amino){
		assert(quals!=null);
		//Select the offset before uniform conversion, avoiding the slow path's retroactive
		//per-element correction and its historical #002 index typo. detectQuals can also
		//modify encoded values during low-quality handling; it is not a read-only probe.
		if(numericID<8 && DETECT_QUALITY){detectQuals(quals, bases, name, numericID);}
		if(amino){
			// STR-018: convert encoding without nucleotide normalization, which would
			// erase protein qualities before Read can apply the amino alphabet.
			for(int i=0; i<quals.length; i++){quals[i]-=ASCII_OFFSET;}
		}else{
			applyQualityOffset(quals, bases, -ASCII_OFFSET);
		}
	}

	/** Shared by quad and scan decoders; honor the explicit no-normalization policy. */
	static void applyQualityOffset(final byte[] quals, final byte[] bases, final int offset){
		assert(quals!=null && bases!=null && quals.length==bases.length) :
			"Quality offset conversion requires a matching base for every quality; lengths must be checked before indexed normalization.";
		if(Read.CHANGE_QUALITY){Vector.applyQualOffset(quals, bases, offset);}else{
			// Offset conversion is mandatory; normalization is not. applyQualOffset
			// also zeros undefined-base qualities and floors called bases at Q2,
			// which violates the explicit CHANGE_QUALITY=false preservation contract.
			// Leave malformed values visible for the caller's validation, not clamped.
			for(int i=0; i<quals.length; i++){quals[i]=(byte)(quals[i]+offset);}
		}
	}

	/** Scans encoded qualities, possibly changing ASCII_OFFSET and shared error/warning flags.
	 * Low-quality handling can modify quals or terminate; this is not a read-only probe.
	 * @return Current input offset after scanning */
	private static int detectQuals(final byte[] quals, final byte[] bases,
			final String name, final long numericID){
		assert(quals!=null);

		for(int i=0; i<quals.length; i++){
			final int q=(quals[i]-ASCII_OFFSET); //Convert from ASCII33 to native.
			if(DETECT_QUALITY && ASCII_OFFSET==33 && (q>QUAL_THRESH /*|| (bases[i]=='N' && q>20)*/)){
				if(warnQualityChange){
					if(numericID<1){
						System.err.println("Changed from ASCII-33 to ASCII-64 on input "+((char)q)+": "+q+" -> "+(q-31));
//						assert(false) : FASTQ.DETECT_QUALITY+", "+FASTQ.IGNORE_BAD_QUALITY+", "+FASTQ.ASCII_OFFSET;
					}else{
						warnQualityChange=false;
						System.err.println("Warning! Changed from ASCII-33 to ASCII-64 on input "+((char)q)+": "+q+" -> "+(q-31));
						System.err.println("Up to "+numericID+" prior reads may have been generated with incorrect qualities.");
						System.err.println("If this is a problem you may wish to re-run with the flag 'qin=33' or 'qin=64'.");
						errorState=true;
					}
				}
				ASCII_OFFSET=64;
			}
			if(q<0){

				if(IGNORE_BAD_QUALITY || q>=-5){
					//Do nothing
				}else if(SET_QIN){
					if(!negativeFive){
						System.err.println("\n***WARNING***: The ASCII quality encoding offset ("+ASCII_OFFSET+") may not be set correctly."
								+ "\nProblematic read number "+numericID+": "+name+"\n");
						errorState=true;
						negativeFive=true;
					}
				}else{
					if(!negativeFive){
						{
							for(int j=0; j<quals.length; j++){quals[j]=Tools.max(quals[j], ASCII_OFFSET);}
							System.err.println("\nThe ASCII quality encoding offset ("+ASCII_OFFSET+") is not set correctly, or the reads are corrupt; quality value below -5.\n" +
									"Please re-run with the flag 'qin=33', 'ignorebadquality', or '-da'.\nProblematic read number "+numericID+":\n" +

						"\n"+name+"\n"+new String(bases)+"\n"+new String(quals)+"\n");
							System.err.println("Offset="+ASCII_OFFSET);
						}
					}

					if(EA && !SET_QIN){KillSwitch.kill();}
					errorState=true;
					negativeFive=true;
				}
			}
		}
		return ASCII_OFFSET;
	}

	/** Parses configured synthetic coordinates, retaining base/quality arrays.
	 * New headers also set insert/original-site data. Legacy failures disable PARSE_CUSTOM
	 * globally and return null after optional warnings; the caller decides any fallback. */
	private static Read parseCustom(byte[] bases, byte[] quals, byte[] header, String id, long numericID){
		Read r=null;
		assert(PARSE_CUSTOM);

		if(PARSE_NEW){
			CustomHeader h=new CustomHeader(id);
			r=new Read(bases, quals, id, numericID, h.strand, h.bbchrom, h.bbstart, h.bbstop());
			r.setSynthetic(true);
			r.setInsert(h.insert);
			r.makeOriginalSite();
		}else{
			if(header!=null && Tools.indexOf(header, (byte)'_')>0){
				String temp=new String(header, StandardCharsets.US_ASCII);
				if(temp.endsWith(" /1") || temp.endsWith(" /2")){temp=temp.substring(0, temp.length()-3);}
				String[] answer=temp.split("_");

				if(answer.length>=5){
					try{
						int trueChrom=Gene.toChromosome(answer[1]);
						byte trueStrand=Byte.parseByte(answer[2]);
						int trueLoc=Integer.parseInt(answer[3]);
						int trueStop=Integer.parseInt(answer[4]);
						r=new Read(bases, quals, id, numericID, trueStrand, trueChrom, trueLoc, trueStop);
						r.setSynthetic(true);
					}catch(NumberFormatException e){
						PARSE_CUSTOM=false;
						if(PARSE_CUSTOM_WARNING){
							System.err.println("Turned off PARSE_CUSTOM because could not parse "+new String(header));
						}
					}
				}else{
					PARSE_CUSTOM=false;
					if(PARSE_CUSTOM_WARNING){
						System.err.println("Turned off PARSE_CUSTOM because answer="+Arrays.toString(answer));
					}
				}
			}else{
				PARSE_CUSTOM=false;
				if(PARSE_CUSTOM_WARNING){
					System.err.println("Turned off PARSE_CUSTOM because quad[0]="+new String(header)+", index="+Tools.indexOf(header, (byte)'_'));
				}
			}
		}
		return r;
	}

	/**
	 * Decodes a quad while converting its quality array in place and retaining bases/quals.
	 * FASTQ requires @ and plus prefixes under assertions; SCARF bypasses those tests.
	 * May change shared quality/custom/error settings. Legacy custom failure falls back
	 * to an ordinary Read. Constructor validation and CHANGE_QUALITY control subsequent
	 * normalization; this method is not a side-effect-free validation interface.
	 *
	 * @param quad 4-element array containing FASTQ components
	 * @param scarf Whether input is in SCARF format
	 * @param bf Source file for error reporting
	 * @param numericID Numeric ID for the read
	 * @param flag Ordinary Read flags; custom-coordinate constructors use their own flags
	 * @return Parsed Read object
	 */
	public static Read quadToRead_slow(final byte[][] quad, boolean scarf, ByteFile bf, long numericID, final int flag){

		if(verbose){
			System.err.println("\nASCII offset is "+ASCII_OFFSET);
			System.err.println("quad:");
			System.err.println(new String(quad[0]));
			System.err.println(new String(quad[1]));
			System.err.println(new String(quad[2]));
			System.err.println(new String(quad[3]));
		}

		assert(scarf || (quad[0].length>0 && quad[0][0]==(byte)'@')) : "\nError in "+bf.name()+", line "+bf.lineNum()+", with these 4 lines:\n"+
			new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n";
		assert(scarf || (quad[0].length>0 && quad[2].length>0 && quad[2][0]==(byte)'+')) : "\nError in "+bf.name()+", line "+bf.lineNum()+", with these 4 lines:\n"+
			new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n";

		//			if(quad[0].startsWith("@HW") || quad[0].startsWith("@FC")){ascii_offset=66;} //TODO: clumsy

		Read r=null;

		final String id=makeId(quad[0]);
		final byte[] bases=quad[1];
		final byte[] quals=quad[3];

//		System.err.println("\n"+new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n");
//		assert(false) : numericID;

		//			assert(false) : Arrays.toString(quals);
		for(int i=0; i<quals.length; i++){
			quals[i]-=ASCII_OFFSET; //Convert from ASCII33 to native.
			if(DETECT_QUALITY && ASCII_OFFSET==33 && (quals[i]>QUAL_THRESH /*|| (bases[i]=='N' && quals[i]>20)*/)){
				if(warnQualityChange){
					if(numericID<1){
						System.err.println("Changed from ASCII-33 to ASCII-64 on input "+((char)quals[i])+": "+quals[i]+" -> "+(quals[i]-31));
//						assert(false) : FASTQ.DETECT_QUALITY+", "+FASTQ.IGNORE_BAD_QUALITY+", "+FASTQ.ASCII_OFFSET;
					}else{
						warnQualityChange=false;
						System.err.println("Warning! Changed from ASCII-33 to ASCII-64 on input "+((char)quals[i])+": "+quals[i]+" -> "+(quals[i]-31));
						System.err.println("Up to "+numericID+" prior reads may have been generated with incorrect qualities.");
						System.err.println("If this is a problem you may wish to re-run with the flag 'qin=33' or 'qin=64'.");
						errorState=true;
					}
				}
				ASCII_OFFSET=64;
				for(int j=0; j<=i; j++){quals[j]-=31;}//[FASTQ#002 FIXED] quals[j] not quals[i]: retroactively correct EACH already-converted qual[0..i] by the 33->64 offset diff (31). The quals[i] typo over-subtracted one element (i+1)x and left 0..i-1 wrong. Matches the correct siblings testQuality:263 + toReadList(TextFile):710.
			}
			if(quals[i]<0){

				if(IGNORE_BAD_QUALITY || quals[i]>=-5){
					//Do nothing
				}else if(SET_QIN){
					if(!negativeFive){
						System.err.println("\n***WARNING***: The ASCII quality encoding offset ("+ASCII_OFFSET+") may not be set correctly."
								+ "\nProblematic read number "+numericID+": "+new String(quad[0])+"\n");
						errorState=true;
						negativeFive=true;
					}
				}else{
					if(!negativeFive){
						{
							for(int j=0; j<quals.length; j++){quals[j]=Tools.max(quals[j], ASCII_OFFSET);}
							System.err.println("\nThe ASCII quality encoding offset ("+ASCII_OFFSET+") is not set correctly, or the reads are corrupt; quality value below -5.\n" +
									"Please re-run with the flag 'qin=33', 'ignorebadquality', or '-da'.\nProblematic read number "+numericID+":\n" +

						"\n"+new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3])+"\n");
							System.err.println("Offset="+ASCII_OFFSET);
						}
					}

					if(EA && !SET_QIN){KillSwitch.kill();}
//					assert(false);
					errorState=true;
					negativeFive=true;
				}
				quals[i]=0;
			}
//			assert(false);
			//				assert(quals[i]>=-5) : "The ASCII quality encoding level is not set correctly.  Quality value below -5:" +
			//						"\n"+new String(quad[0])+"\n"+new String(quad[1])+"\n"+new String(quad[2])+"\n"+new String(quad[3]);
		}
		//			assert(false) : Arrays.toString(quals);
		//			assert(false) : PARSE_CUSTOM+"\n"+new String(quad[0]);
		if(PARSE_CUSTOM){

			if(PARSE_NEW){
				CustomHeader h=new CustomHeader(id);
				r=new Read(bases, quals, id, numericID, h.strand, h.bbchrom, h.bbstart, h.bbstop());
				r.setSynthetic(true);
				r.setInsert(h.insert);
				r.makeOriginalSite();
			}else{
				if(quad[0]!=null && Tools.indexOf(quad[0], (byte)'_')>0){
					String temp=new String(quad[0], StandardCharsets.US_ASCII);
					if(temp.endsWith(" /1") || temp.endsWith(" /2")){temp=temp.substring(0, temp.length()-3);}
					String[] answer=temp.split("_");

					if(answer.length>=5){
						try{
							int trueChrom=Gene.toChromosome(answer[1]);
							byte trueStrand=Byte.parseByte(answer[2]);
							int trueLoc=Integer.parseInt(answer[3]);
							int trueStop=Integer.parseInt(answer[4]);
							r=new Read(bases, quals, id, numericID, trueStrand, trueChrom, trueLoc, trueStop);
							r.setSynthetic(true);
						}catch(NumberFormatException e){
							PARSE_CUSTOM=false;
							if(PARSE_CUSTOM_WARNING){
								System.err.println("Turned off PARSE_CUSTOM because could not parse "+new String(quad[0]));
							}
						}
					}else{
						PARSE_CUSTOM=false;
						if(PARSE_CUSTOM_WARNING){
							System.err.println("Turned off PARSE_CUSTOM because answer="+Arrays.toString(answer));
						}
					}
				}else{
					PARSE_CUSTOM=false;
					if(PARSE_CUSTOM_WARNING){
						System.err.println("Turned off PARSE_CUSTOM because quad[0]="+new String(quad[0])+", index="+Tools.indexOf(quad[0], (byte)'_'));
					}
				}
			}
		}
		if(r==null){
			try{
				r=new Read(bases, quals, id, numericID, flag);
			}catch(OutOfMemoryError e){
				KillSwitch.memKill(e);
			}
		}
		// The native ByteFile reader uses this slow path. Match the quad/scan
		// decoder contract: changequality=f preserves original Phred bytes,
		// including Q0/Q1 and values above MAX_CALLED_QUALITY (native parity IlH0vu).
		// STR-018: amino reads need their own alphabet even without constructor validation.
		if(Read.CHANGE_QUALITY){
			if(r.aminoacid()){r.fixQuality();}else{Vector.capQuality(quals, bases);}
		}
		return r;
	}

	/** Dispatches malformed/missing headers to the slow decoder; otherwise calls quadToReadVec.
	 * The old speculative decoder below the unconditional return is inactive.
	 * Historical note: the speculative version was expected to be faster, but was slower. */
	public static Read quadToRead_fast(final byte[][] quad, final ByteFile bf, final long numericID, final int flag){

		final byte offset=ASCII_OFFSET;
		final byte[] header=quad[0];
		final byte[] bases=quad[1];
		final byte[] quals=quad[3];

		if(header==null || header.length<1 || header[0]!=(byte)'@'){return quadToRead_slow(quad, false, bf, numericID, flag);}
		if(true){return quadToReadVec(quad, numericID, flag, (bf==null ? null : bf.name()));}
		final String id=makeId(header);

//		boolean over=false;
//		int negative=0;
		boolean bad=false;
		for(int i=0; i<quals.length; i++){
			final byte q=(byte)(quals[i]-offset);
			quals[i]=q;
//			if(q<0 || (DETECT_QUALITY && ASCII_OFFSET==33 && q>QUAL_THRESH)){return null;}
			bad|=(q<0 || (DETECT_QUALITY && ASCII_OFFSET==33 && q>QUAL_THRESH));
//			negative=quals[i]|negative;
//			over|=quals[i]>QUAL_THRESH;
		}
		if(bad/*over || negative<0*/){
			FAST_FAILED=true;
			for(int i=0; i<quals.length; i++){quals[i]+=offset;}
			return quadToRead_slow(quad, false, bf, numericID, flag);
		}

		Read r=null;
		try{
			r=new Read(bases, quals, id, numericID, flag);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
		return r;
	}

	/**
	 * Parses a batch of SCARF records, attaching mates for interleaved input.
	 * SCARF is a compact format used by some sequencing platforms.
	 * A consumed first mate without its second mate at EOF terminates the process
	 * with a diagnostic, including when assertions are disabled. Earlier output
	 * may be partial; fatal termination does not guarantee resource cleanup.
	 *
	 * @param tf ByteFile containing SCARF data
	 * @param maxReadsToReturn Batch entry limit; interleaved entries are read pairs
	 * @param numericID Starting numeric ID, advanced once per returned entry
	 * @param interleaved Whether to treat input as interleaved paired reads
	 * @return Nonnull list of parsed entries; second mates remain attached
	 */
	public static ArrayList<Read> toScarfReadList(ByteFile tf, int maxReadsToReturn, long numericID, boolean interleaved){
		byte[] s=null;
		ArrayList<Read> list=new ArrayList<Read>(Data.min(16384, maxReadsToReturn));

		byte[][] quad=new byte[4][];

		int added=0;

		Read prev=null;

		for(s=tf.nextLine(); s!=null && added<maxReadsToReturn; s=tf.nextLine()){
			scarfToQuad(s, quad);
			Read r=quadToRead_slow(quad, true, tf, numericID, 0);

			if(interleaved){
				if(prev==null){prev=r;}else{
					prev.mate=r;
					r.mate=prev;
					r.setPairnum(1);
					list.add(prev);
					added++;
					numericID++;
					prev=null;
				}
			}else{
				list.add(r);
				added++;
				numericID++;
			}

			if(added>=maxReadsToReturn){break;}
		}
		//STR-013: ScarfReadInputStream.hasMore can parse outside its caller's ordinary exception handler.
		//Use the existing fatal-input path so an unmatched mate cannot silently disappear or leave that caller waiting.
		if(prev!=null){
			errorState=true;
			KillSwitch.kill("Incomplete interleaved SCARF pair at end of file '"+tf.name()+
				"': read '"+prev.id+"' has no mate (numeric ID "+prev.numericID+").");
		}
		assert(list.size()<=maxReadsToReturn);
		return list;
	}

	/**
	 * Converts quality score array to ASCII string representation.
	 * Adds the current INPUT ASCII_OFFSET to a new byte array, then uses the default
	 * charset to construct the String. Unlike toFASTQ, this does not use ASCII_OFFSET_OUT.
	 * @param quals Quality scores in internal format
	 * @return ASCII-encoded quality string
	 */
	public static String qualToString(byte[] quals){
		byte[] q2=KillSwitch.allocByte1D(quals.length);
		for(int i=0; i<quals.length; i++){
			q2[i]=(byte)(quals[i]+ASCII_OFFSET);
		}
		return new String(q2);
	}

	/** Return true if this has detected an error */
	public static boolean errorState(){return errorState;}
	/**
	 * Sets or clears the error state flag.
	 * @param b New error state value
	 * @return The error state value that was set
	 */
	public static boolean setErrorState(boolean b){return errorState=b;}

	/*--------------------------------------------------------------*/
	/*----------------      Shared Configuration    ----------------*/
	/*--------------------------------------------------------------*/

	/** Shared error accumulator; not isolated per reader and not a completion signal. */
	private static boolean errorState=false;
	/** Flag indicating quality scores below -5 have been encountered */
	private static boolean negativeFive=false;

	/** Thread-safe incrementer for generating unique numeric IDs.
	 * @return Next available numeric ID */
	private static synchronized long incr(){return incr++;}
	/** Counter for generating unique numeric IDs */
	private static long incr=10000000000L;

	/** Enables parsing of custom header formats with embedded coordinates */
	public static boolean PARSE_CUSTOM=false;
	/** Use new custom header parsing implementation */
	public static boolean PARSE_NEW=true;
	/** Display warnings when custom header parsing fails */
	public static boolean PARSE_CUSTOM_WARNING=true;
	/** Add custom coordinate tags to output headers */
	public static boolean TAG_CUSTOM=false;
	/** Use simplified custom tagging format */
	public static boolean TAG_CUSTOM_SIMPLE=false;
	/** Remove original read names when using custom headers */
	public static boolean DELETE_OLD_NAME=false;
	/** ASCII offset for input quality scores (33 or 64) */
	public static byte ASCII_OFFSET=33;
	/** ASCII offset for output quality scores (33 or 64) */
	public static byte ASCII_OFFSET_OUT=33;

	/** Autodetect interleaving based on read names */
	public static boolean TEST_INTERLEAVED=true;
	/** Test for barcode sequences in read headers */
	public static boolean TEST_BARCODE=false;

	/** Override autodetection and treat input as interleaved */
	public static boolean FORCE_INTERLEAVED=false;
	/** Automatically detect quality score encoding */
	public static boolean DETECT_QUALITY=true;
	/** Automatically detect output quality score encoding */
	public static boolean DETECT_QUALITY_OUT=true;
	/** Add pair number suffix to custom read IDs */
	public static boolean ADD_PAIRNUM_TO_CUSTOM_ID=true;
	/** Add slash and pair number to custom read IDs */
	public static boolean ADD_SLASH_PAIRNUM_TO_CUSTOM_ID=false;
	/** Use space before slash in pair numbering */
	public static boolean SPACE_SLASH=false;
	/** Flag indicating fast parsing has failed and fallback is needed */
	public static boolean FAST_FAILED=false;
	/** Reduce header length to save memory */
	public static boolean SHRINK_HEADERS=false;

	/** Maintain mate relationships for paired reads */
	public static boolean PAIR_READS=true;
	/** Reverse complement the second read in pairs */
	public static boolean FLIP_R2=false;

	/** Minimum read length to force ASCII-33 quality encoding */
	public static final int MIN_LENGTH_TO_FORCE_ASCII_33=200;
	/** Quality threshold for detecting ASCII encoding issues */
	public static final int QUAL_THRESH=54;
	/** Continue processing despite quality score issues */
	public static boolean IGNORE_BAD_QUALITY=false;
	/** Quality input encoding has been manually set */
	public static boolean SET_QIN=false;
	/** Enable verbose debug output */
	public static boolean verbose=false;

	/** Display warnings when quality encoding changes are detected */
	public static boolean warnQualityChange=true;

	/** Snapshot of shared assertion enablement, used by low-quality fatal handling. */
	private static boolean EA=Shared.EA();

}
