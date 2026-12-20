package gff;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import shared.Tools;
import structures.ByteBuilder;

/**
 * Parses and represents Gene Transfer Format (GTF) annotation lines.
 * Provides simple GTF parsing and conversion to GFF format for genomic feature analysis.
 * Supports tab-delimited GTF files with standard fields including genomic coordinates,
 * strand information, and feature attributes.
 *
 * @author Brian Bushnell
 */
public class GtfLine {
	
	/**
	 * Converts GTF file to GFF3 format.
	 * Reads input GTF file line by line, parses each GTF entry, converts to GFF format,
	 * and writes to output file. Automatically adds GFF3 header and column descriptions.
	 * @param args Command line arguments: [0]=input_file, [1]=output_file (optional)
	 */
	public static void main(String[] args) {
		if(args.length<1 || args.length>2){throw new IllegalArgumentException("Usage: GtfLine input.gtf [output.gff]");}
		String in=args[0];
		String out=args.length>1 ? args[1] : "stdout.gff";
		FileFormat input=FileFormat.testInput(in, FileFormat.TEXT, null, true, true);
		FileFormat output=FileFormat.testOutput(out, FileFormat.GFF, null, true, true, false, false);
		GffConversion.checkDistinct(input, output);
		ByteFile bf=ByteFile.makeByteFile(input);
		ByteStreamWriter bsw=null;
		boolean error;
		try{
			bsw=ByteStreamWriter.makeBSW(output);
		
			ByteBuilder bb=new ByteBuilder();
			bb.append("##gff-version 3\n");
			bb.append("#seqid	source	type	start	end	score	strand	phase	attributes\n");
			bsw.print(bb);
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()) {
				if(line.length==0 || Tools.startsWith(line, '#')) {continue;}
				GtfLine gtf=new GtfLine(line);
				GffLine gff=new GffLine(gtf);
				gff.appendTo(bb.clear());//safe reuse: bsw.print copied bytes out, no ref kept
				bsw.print(bb.nl());
			}
		}finally{
			error=bf.close();
			if(bsw!=null){error|=bsw.poisonAndWait();}
		}
		if(error){throw new RuntimeException("I/O error converting "+in+" to "+out);}
	}
	
	/**
	 * Constructs a GTF line by parsing tab-delimited input data.
	 * Parses all standard GTF fields including genomic coordinates, strand information,
	 * and feature attributes. Handles missing values by converting '.' to appropriate
	 * default values (-1 for score and frame).
	 *
	 * @param line Tab-delimited byte array containing GTF data
	 */
	public GtfLine(byte[] line){
		
		LineParser1 lp=new LineParser1('\t');
		lp.set(line);
		
		seqname=lp.parseString(0);
		source=lp.parseString(1);
		feature=lp.parseString(2);
		start=lp.parseInt(3);
		end=lp.parseInt(4);
		hasScore=!lp.termEquals('.', 5);
		score=(hasScore ? Float.parseFloat(lp.parseString(5)) : -1);
		strand=lp.parseByte(6, 0);//col6 first byte; GTF strand is 1 char, idx 0 captures it
		frame=(lp.termEquals('.', 7) ? -1 : lp.parseInt(7));
		attribute=lp.parseString(8);
//		if(start==267921) {System.err.println(lp+" -> "+attribute);}
	}
	
	/** Converts quoted GTF key/value pairs to GFF3 attributes, retaining already formatted terms. */
	String toGffAttributes(){
		if(attribute.equals(".") || attribute.isEmpty()){return ".";}
		StringBuilder result=new StringBuilder();
		int begin=0, termNumber=0;
		boolean quoted=false;
		for(int i=0; i<=attribute.length(); i++){
			if(i<attribute.length()){
				char c=attribute.charAt(i);
				if(quoted && c=='\\' && i+1<attribute.length()){i++; continue;}
				if(c=='"'){quoted=!quoted;}
				if(c!=';' || quoted){continue;}
			}
			String term=attribute.substring(begin, i).trim();
			begin=i+1;
			if(term.isEmpty()){continue;}
			int keyEnd=0;
			while(keyEnd<term.length() && term.charAt(keyEnd)!='=' && !Character.isWhitespace(term.charAt(keyEnd))){keyEnd++;}
			if(result.length()>0){result.append(';');}
			if(keyEnd<term.length() && term.charAt(keyEnd)=='='){
				result.append(term);
			}else if(keyEnd<term.length()){
				String value=term.substring(keyEnd).trim();
				if(value.length()>=2 && value.charAt(0)=='"' && value.charAt(value.length()-1)=='"'){
					value=value.substring(1, value.length()-1).replace("\\\"", "\"").replace("\\\\", "\\");
				}
				result.append(term, 0, keyEnd).append('=').append(GffConversion.escapeValue(value));
			}else{
				result.append("attrib").append(termNumber).append('=').append(GffConversion.escapeValue(term));
			}
			termNumber++;
		}
		return result.length()==0 ? "." : result.toString();
	}

	/** Sequence name/chromosome identifier from GTF record */
	String seqname;
	/** Source program or database that generated the annotation */
	String source;
	/** Feature type (e.g., gene, exon, CDS) */
	String feature;
	/** Start coordinate of the feature (1-based inclusive) */
	int start;
	/** End coordinate of the feature (1-based inclusive) */
	int end;
	/** Feature score or confidence value; -1 if not specified */
	float score;
	/** Distinguishes a numeric -1 from an absent score. */
	final boolean hasScore;
	/** Strand orientation: '+' for forward, '-' for reverse, '.' for unstranded */
	byte strand;
	/** Reading frame for CDS features (0, 1, 2); -1 if not applicable */
	int frame;
	/** Semicolon-separated attribute field containing feature metadata */
	String attribute;
	
}
