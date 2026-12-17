package jgi;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import shared.Timer;
import shared.Tools;
import stream.SamLine;

/**
 * Utility to split SAM files into separate files based on read strand orientation.
 * Separates mapped reads into plus-strand and minus-strand files, with unmapped reads
 * going to a third file. Optionally includes SAM headers in output files.
 * Mapped records with flag bit {@code 0x10} clear go to plus; mapped records
 * with {@code 0x10} set go to minus; unmapped records have flag bit
 * {@code 0x4} set and go to the unmapped output.
 * @author Brian Bushnell
 */
public class SplitSamFile{

	/**
	 * Program entry point for SAM file splitting by strand.
	 * Processes command-line arguments and performs the split operation.
	 * Arguments:
	 * - args[0]: Input SAM file path
	 * - args[1]: Output file for plus-strand reads (optional)
	 * - args[2]: Output file for minus-strand reads (optional)
	 * - args[3]: Output file for unmapped reads (optional)
	 * - args[4]: "header" to include SAM headers in outputs (optional)
	 *
	 * Trailing omitted outputs are not written, but their records
	 * are still counted. A fifth argument equal to {@code header}, ignoring case,
	 * sends each encountered SAM header line to every present output writer; later
	 * positions are ignored. Empty length-zero lines are skipped.
	 *
	 * @param args Command-line arguments specifying input and output files
	 */
	public static void main(String[] args){
		Timer t=new Timer();

		String in=args[0];
		String outF=args.length>1 ? args[1] : null;
		String outR=args.length>2 ? args[2] : null;
		String outU=args.length>3 ? args[3] : null;
		if(args.length>4){
			if(args[4].equalsIgnoreCase("header")){includeHeader=true;}
		}

		//Validate duplicate and output names before opening input.
		Tools.testForDuplicateFiles(true, in, outF, outR, outU);
		Tools.testOutputFiles(true, false, false, outF, outR, outU);

		ByteFile tf=ByteFile.makeByteFile(in, false);

		final ByteStreamWriter fStream, rStream, uStream;

		fStream=(outF==null ? null : new ByteStreamWriter(outF, true, false, true));
		rStream=(outR==null ? null : new ByteStreamWriter(outR, true, false, true));
		uStream=(outU==null ? null : new ByteStreamWriter(outU, true, false, true));

		if(fStream!=null){fStream.start();}
		if(rStream!=null){rStream.start();}
		if(uStream!=null){uStream.start();}

		long plus=0;
		long minus=0;
		long other=0;

		byte[] s=null;
		for(s=tf.nextLine(); s!=null; s=tf.nextLine()){
			if(s.length>0){
				byte c=s[0];
				if(c=='@'){
					if(includeHeader){
						if(fStream!=null){fStream.println(s);}
						if(rStream!=null){rStream.println(s);}
						if(uStream!=null){uStream.println(s);}
					}
				}else{
					int flag=SamLine.parseFlagOnly(s);
					if(SamLine.mapped(flag)){
						if(SamLine.strand(flag)==0){
							if(fStream!=null){fStream.println(s);}
							plus++;
						}else{
							if(rStream!=null){rStream.println(s);}
							minus++;
						}
					}else{
						if(uStream!=null){uStream.println(s);}
						other++;
					}
				}
			}
		}
		//TODO: JGI-288 propagate boolean error returns from close() and poisonAndWait().
		tf.close();
		if(fStream!=null){fStream.poisonAndWait();}
		if(rStream!=null){rStream.poisonAndWait();}
		if(uStream!=null){uStream.poisonAndWait();}

		System.err.println("Total reads:   \t"+(plus+minus+other));
		System.err.println("Plus reads:    \t"+(plus));
		System.err.println("Minus reads:   \t"+(minus));
		System.err.println("Unmapped reads:\t"+(other));

		t.stop();

		System.err.println("Time:          \t"+t);
	}

	/** Controls whether SAM headers are included in output files. Defaults to false and is not reset after a fifth {@code header} enables fanout. */
	private static boolean includeHeader=false;
}
