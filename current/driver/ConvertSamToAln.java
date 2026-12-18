package driver;

import java.io.OutputStream;
import java.io.PrintWriter;

import fileIO.ReadWrite;
import fileIO.TextFile;

/**
 * Converts SAM alignment files to simplified ALN format.
 * Extracts chromosome, position, and orientation from SAM records.
 * Filters out unmapped reads and compresses output with gzip.
 * @author Brian Bushnell
 */
public class ConvertSamToAln {
	
	/**
	 * Program entry point that converts multiple SAM files.
	 * Processes each filename argument and reports completion status.
	 * @param args SAM filenames to convert
	 */
	public static void main(String[] args){
		for(String s : args){
			convert(s);
			System.out.println("Converted "+s);
		}
	}
	
	/**
	 * Converts a single SAM file to ALN format.
	 * Reads SAM records, extracts alignment information for mapped reads,
	 * and writes chromosome, position, and strand to compressed ALN file.
	 * Output filename replaces .sam extension with .aln.gz.
	 *
	 * @param fname Input SAM filename (may be compressed)
	 */
	public static final void convert(String fname){
		String outname=fname;
		if(outname.toLowerCase().endsWith(".zip")){outname=outname.substring(0, outname.length()-4);}
		if(outname.toLowerCase().endsWith(".gz")){outname=outname.substring(0, outname.length()-3);}
		if(outname.toLowerCase().endsWith(".bz2")){outname=outname.substring(0, outname.length()-4);}
		if(outname.toLowerCase().endsWith(".sam")){outname=outname.substring(0, outname.length()-4);}
		outname=outname+".aln.gz";
		final TextFile tf=new TextFile(fname, false);
		try{
			final OutputStream os=ReadWrite.getOutputStream(outname, false, true, true);
			final PrintWriter out=new PrintWriter(os);
			final boolean writeError;
			try{
				for(String s=tf.nextLine(); s!=null; s=tf.nextLine()){
					if(s.startsWith("@")){continue;}
					final String[] fields=s.split("\t", -1);
					if(fields.length<4 || fields[0].isEmpty() || fields[2].isEmpty()){
						throw new IllegalArgumentException("Malformed SAM row at "+fname+":"+(tf.lineNum+1)
								+": expected QNAME, FLAG, RNAME and POS");
					}
					final int flag, loc;
					try{
						flag=Integer.parseInt(fields[1]);
						loc=Integer.parseInt(fields[3]);
					}catch(NumberFormatException e){
						throw new IllegalArgumentException("Malformed SAM row at "+fname+":"+(tf.lineNum+1)
								+": FLAG and POS must be integers", e);
					}
					if((flag&0x4)==0){
						out.print(fields[2]+"\t"+loc+"\t"+((flag&0x10)!=0 ? "R" : "F")+"\n");
					}
				}
			}finally{
				writeError=ReadWrite.finishWriting(out, os, outname, true);
			}
			if(writeError){throw new IllegalStateException("Error writing "+outname);}
		}finally{
			tf.close();
		}
	}
	
}
