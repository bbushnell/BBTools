package jgi;

import java.io.PrintStream;

import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.TextStreamWriter;
import parse.LineParser1;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.SamLine;

/**
 * Splits SAM alignment files into four categories based on mapping properties.
 * Separates reads into plus strand, minus strand, chimeric, and unmapped files.
 * Processes paired-end alignments and categorizes based on strand orientation
 * and mapping status.
 * <p>
 * SAM headers are copied to every enabled output as they are encountered.
 * Alignment records are routed as follows:
 * <ul>
 * <li>unmapped, mate-unmapped, unpaired, or secondary records go to the
 * unmapped output;</li>
 * <li>mapped paired records that are not secondary and whose mates are on a
 * different reference, or have the same observed strand, go to the chimeric
 * output;</li>
 * <li>all remaining records go to the plus or minus output by the first
 * fragment's strand, or by the mate strand for non-first fragments.</li>
 * </ul>
 * The literal output path {@code null}, case-insensitive, suppresses only that
 * writer. Read and bucket counts include every record, including records whose
 * selected writer is suppressed. Missing sequence contributes zero stored bases
 * without CIGAR inference.
 *
 * @author Brian Bushnell
 * @date Jul 23, 2013
 */
public class SplitSam4Way{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Parses command line arguments, processes the input SAM file, and closes a
	 * redirected help and status stream.
	 */
	public static void main(String[] args){
		SplitSam4Way x=new SplitSam4Way(args);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Prints usage and the exact routing policy.
	 */
	private void printOptions(){
		outstream.println("Syntax:\n");
		outstream.println("splitsam4way.sh <input> <outplus> <outminus> <outchimeric> <outunmapped>");
		outstream.println();
		outstream.println("Use exactly five positional arguments after common preprocessing:");
		outstream.println("  input         input SAM file");
		outstream.println("  outplus       plus-strand output, or null to suppress this writer");
		outstream.println("  outminus      minus-strand output, or null to suppress this writer");
		outstream.println("  outchimeric   chimeric output, or null to suppress this writer");
		outstream.println("  outunmapped   unmapped output, or null to suppress this writer");
		outstream.println();
		outstream.println("The literal path 'null' is case-insensitive.");
		outstream.println("SAM headers are copied to every enabled output as they are encountered.");
		outstream.println("Unmapped, mate-unmapped, unpaired, or secondary records go to outunmapped.");
		outstream.println("Mapped paired non-secondary records on different references, or with same");
		outstream.println("observed strands, go to outchimeric.");
		outstream.println("The remaining records go to outplus or outminus by first-fragment strand, or");
		outstream.println("mate strand for non-first fragments.");
		outstream.println("Read and bucket counts include records whose selected writer is suppressed.");
		outstream.println("Missing SEQ contributes zero stored bases without CIGAR inference.\n");
	}

	/**
	 * Opens the selected writers, routes SAM header and alignment lines, and emits
	 * aggregate read, base, and bucket counts.
	 */
	public SplitSam4Way(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		if(args==null || args.length!=5){
			printOptions();
			System.exit(1);
		}

		Timer t=new Timer();
		long reads=0, bases=0;
		long preads=0, mreads=0, creads=0, ureads=0;

		String fin=args[0];
		String fplus=args[1];
		String fminus=args[2];
		String fchimeric=args[3];
		String funmapped=args[4];

		ByteFile tf=ByteFile.makeByteFile(fin, true);
		LineParser1 lp=new LineParser1('\t');
		TextStreamWriter plus=("null".equalsIgnoreCase(fplus) ? null : new TextStreamWriter(fplus, true, false, true, FileFormat.SAM));
		TextStreamWriter minus=("null".equalsIgnoreCase(fminus) ? null : new TextStreamWriter(fminus, true, false, true, FileFormat.SAM));
		TextStreamWriter chimeric=("null".equalsIgnoreCase(fchimeric) ? null : new TextStreamWriter(fchimeric, true, false, true, FileFormat.SAM));
		TextStreamWriter unmapped=("null".equalsIgnoreCase(funmapped) ? null : new TextStreamWriter(funmapped, true, false, true, FileFormat.SAM));

		if(plus!=null){plus.start();}
		if(minus!=null){minus.start();}
		if(chimeric!=null){chimeric.start();}
		if(unmapped!=null){unmapped.start();}

		for(byte[] bytes=tf.nextLine(); bytes!=null; bytes=tf.nextLine()){
			if(bytes[0]=='@'){
				if(plus!=null){plus.println(bytes);}
				if(minus!=null){minus.println(bytes);}
				if(chimeric!=null){chimeric.println(bytes);}
				if(unmapped!=null){unmapped.println(bytes);}
			}else{
				SamLine sl=new SamLine(lp.set(bytes));
				reads++;
//				bases+=sl.seq.length();
				bases+=(sl.seq==null ? 0 : sl.seq.length);

				if(!sl.mapped() || !sl.nextMapped() || !sl.hasMate() || !sl.nonSecondary()){
					if(unmapped!=null){unmapped.println(bytes);}
					ureads++;
//					System.out.println("unmapped: "+sl.mapped()+", "+sl.nextMapped()+", "+sl.hasMate()+", "+!sl.nonSecondary());
				}else if(!sl.pairedOnSameChrom() || sl.strand()==sl.nextStrand()){
					if(chimeric!=null){chimeric.println(bytes);}
					creads++;
//					System.out.println("chimeric: "+sl.pairedOnSameChrom()+", "+(sl.strand()==sl.nextStrand())+", "+sl.strand()+", "+sl.nextStrand()+", "+new String(sl.rname())+", "+new String(sl.rnext()));
				}else if((sl.firstFragment() ? sl.strand() : sl.nextStrand())==Shared.PLUS){
					if(plus!=null){plus.println(bytes);}
					preads++;
				}else if((sl.firstFragment() ? sl.strand() : sl.nextStrand())==Shared.MINUS){
					if(minus!=null){minus.println(bytes);}
					mreads++;
				}else{
					throw new RuntimeException("Unhandled case: "+sl.firstFragment()+", "+sl.lastFragment()+", "+sl.strand()+", "+sl.nextStrand()+"\n"+sl+"\n");
				}
			}
		}

		if(plus!=null){plus.poisonAndWait();}
		if(minus!=null){minus.poisonAndWait();}
		if(chimeric!=null){chimeric.poisonAndWait();}
		if(unmapped!=null){unmapped.poisonAndWait();}

		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, reads, bases, 8));
		outstream.println("Plus Reads:         "+preads);
		outstream.println("Minus Reads:        "+mreads);
		outstream.println("Chimeric Reads:     "+creads);
		outstream.println("Unmapped Reads:     "+ureads);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Help and status output stream, redirected by the PreParser when requested. */
	private PrintStream outstream=System.err;
}
