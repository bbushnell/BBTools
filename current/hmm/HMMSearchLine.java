package hmm;

import java.nio.charset.StandardCharsets;

import parse.Parse;
import structures.ByteBuilder;

/**
 * Parses a HMMER hmmsearch domain-table row.
 *
 * @author Brian Bushnell
 */
public class HMMSearchLine{

	/**
	 * Parses 22 fixed fields and the optional description.
	 * @param line_ Raw domain-table row
	 */
	public HMMSearchLine(byte[] line_){
		line=line_;
		Fields fields=new Fields(line);
		name=fields.nextString();
		field1=fields.nextString();
		length=fields.nextInt();
		hmmName=fields.nextString();
		accession=fields.nextString();
		field5=fields.nextInt();
		field6=fields.nextDouble();
		field7=(float)fields.nextDouble();
		field8=(float)fields.nextDouble();
		field9=(float)fields.nextDouble();
		field10=(float)fields.nextDouble();
		field11=fields.nextDouble();
		field12=fields.nextDouble();
		field13=(float)fields.nextDouble();
		field14=(float)fields.nextDouble();
		field15=fields.nextInt();
		field16=fields.nextInt();
		field17=fields.nextInt();
		field18=fields.nextInt();
		field19=fields.nextInt();
		field20=fields.nextInt();
		field21=(float)fields.nextDouble();
		field22=fields.description();
	}

	/** Reads the fixed columns in order, skipping runs of spaces or tabs.
	 * Leaves the rest of the row as a description. */
	private static final class Fields{
		Fields(byte[] line_){line=line_;}

		private void advance(){
			start=end;
			while(start<line.length && (line[start]==' ' || line[start]=='\t')){start++;}
			end=start;
			while(end<line.length && line[end]!=' ' && line[end]!='\t'){end++;}
			if(start==end){throw new IllegalArgumentException("Missing HMMER domain-table column "+(column+1));}
			column++;
		}

		String nextString(){advance(); return new String(line, start, end-start, StandardCharsets.US_ASCII);}
		int nextInt(){advance(); return Parse.parseInt(line, start, end);}
		double nextDouble(){advance(); return Parse.parseDoubleSlow(line, start, end);}

		String description(){
			while(end<line.length && (line[end]==' ' || line[end]=='\t')){end++;}
			return new String(line, end, line.length-end, StandardCharsets.UTF_8);
		}

		private final byte[] line;
		private int start, end, column;
	}

	/**
	 * Creates compact tab-delimited text representation of key search result fields.
	 * Includes protein name, sequence length, and HMM model name for summary output.
	 * @return ByteBuilder containing formatted search result summary
	 */
	public ByteBuilder toText(){
		ByteBuilder bb=new ByteBuilder();
		bb.append(name).tab();
		bb.append(length).tab();
		bb.append(hmmName);
		return bb;
	}
	
	/** Returns string representation of the search result using compact text format.
	 * @return String containing tab-delimited summary of key search fields */
	@Override
	public String toString(){
		return toText().toString();
	}
	
	/** Raw byte array containing the original HMM search result line */
	public final byte[] line;

	//protein_1            -            257 ATP-synt_A           PF00119.18   211   
	//1.9e-49  159.6  27.5   
	//1   1   7.3e-51   2.5e-49  159.2  27.5
	//3   210    41   250    38   251 0.87 -
	
	//field0 - protein_1
	/** Protein sequence identifier (field 0) */
	String name;

	//field1 - -
	/** Search result field 1 (typically dash separator) */
	String field1;

	//field2 - 257
	/** Protein sequence length (field 2) */
	int length;

	//field3 - ATP-synt_A
	/** HMM model name (field 3) */
	String hmmName;

	//field4 - PF00119.18
	/** HMM model accession number (field 4) */
	String accession;
	
	//field5 - 211 
	/** HMM search result field 5 (integer value) */
	int field5;

	//field6 - 1.9e-49
	/** HMM search result field 6 (double precision value) */
	double field6;

	//field7 - 159.6
	/** HMM search result field 7 (floating point value) */
	float field7;

	//field8 - 27.5
	/** HMM search result field 8 (floating point value) */
	float field8;

	//field9 - 1
	/** HMM search result field 9 (floating point value) */
	float field9;

	//field10 - 1
	/** HMM search result field 10 (floating point value) */
	float field10;

	//field11 - 7.3e-51
	/** HMM search result field 11 (double precision value) */
	double field11;

	//field12 - 2.5e-49
	/** HMM search result field 12 (double precision value) */
	double field12;

	//field13 - 159.2
	/** HMM search result field 13 (floating point value) */
	float field13;

	//field14 - 27.5
	/** HMM search result field 14 (floating point value) */
	float field14;

	//field15 - 3
	/** HMM search result field 15 (integer value) */
	int field15;

	//field16 - 210
	/** HMM search result field 16 (integer value) */
	int field16;

	//field17 - 41
	/** HMM search result field 17 (integer value) */
	int field17;
	
	//field18 - 250
	/** HMM search result field 18 (integer value) */
	int field18;

	//field19 - 38
	/** HMM search result field 19 (integer value) */
	int field19;

	//field20 - 251
	/** HMM search result field 20 (integer value) */
	int field20;

	//field21 - 0.87
	/** HMM search result field 21 (floating point value) */
	float field21;

	//field22 - -
	/** Free-text target description after the 22 fixed columns */
	String field22;
	
	
}
