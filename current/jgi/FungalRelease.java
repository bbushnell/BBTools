package jgi;

import java.io.PrintStream;
import java.util.ArrayList;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.KillSwitch;
import shared.MetadataWriter;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import sort.ReadLengthComparator;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ListNum;
import tracker.ReadStats;

/**
 * Reformats a fungal assembly for release. FASTA is the default input format.
 * <p>
 * Input bases are uppercased by default, uppercase-N runs of at least
 * {@code mingapin} are extended to at least {@code mingapout}, and scaffolds
 * shorter than {@code minlen} after gap extension are discarded.  Retained
 * scaffolds can be sorted, renamed, and written as scaffold FASTA, split on
 * uppercase Ns into {@code mincontig}-filtered contigs, and used to generate
 * optional AGP rows for genome assembly metadata and scaffold-rename legend rows
 * for sequence name mapping.
 *
 * @author Brian Bushnell
 * @date December 9, 2015
 */
public class FungalRelease{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Program entry point. Creates FungalRelease instance and executes processing.
	 * @param args Command-line arguments for configuration */
	public static void main(String[] args){
		Timer t=new Timer();
		FungalRelease x=new FungalRelease(args);
		x.process(t);

		// Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Constructor that parses command-line arguments and initializes file formats.
	 * Applies tool-specific defaults and prepares file descriptors with FASTA fallbacks.
	 * <p>
	 * Pre-parsing may replace the argument array and redirect {@link #outstream}.
	 * Before option parsing, FASTQ interleaving checks are disabled, FASTA output is
	 * wrapped at 60 columns, shared buffers are capped at 4, pigz/unpigz are enabled,
	 * zip threads are set through the shared setter, and input bases are uppercased by
	 * default. Parser-owned arguments fill the primary input/output paths, quality
	 * sidecar paths, extension overrides, overwrite/append flags, and {@code maxReads};
	 * local arguments fill gap thresholds, scaffold and contig minimum lengths, contig
	 * output, contig quality output, AGP and legend paths, starting numeric suffixes,
	 * sorting flags, rename flags, and the {@link Read#containsNonACGTN()} rejection toggle. The constructor
	 * then requires an input path, sets {@code ByteFile.FORCE_MODE_BF2} when neither
	 * BF1 nor BF2 has been forced and more than two shared threads are active, validates
	 * primary scaffold and contig output plus input paths, rejects duplicate names
	 * detected by validation among primary input, scaffold output, and contig output
	 * paths, and creates FileFormat records
	 * with FASTA fallbacks.
	 * @param args Command-line arguments containing file paths and parameters
	 * @throws RuntimeException If the primary input is absent, primary scaffold/contig
	 * output paths are not writable, input paths are not readable, or validation detects
	 * duplicate names among primary input, scaffold output, and contig output paths
	 */
	public FungalRelease(String[] args){
		{// Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
		Shared.FASTA_WRAP=60;

		// Set shared static variables
		Shared.capBuffers(4);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		Read.TO_UPPER_CASE=true;

		// Create a parser object
		Parser parser=new Parser();

		// Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];

			// Break arguments into their constituent parts, in the form of
			// "a=b"
			// Split on the first '=' so values such as output paths
			// may contain '='.
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(parser.parse(arg, a, b)){// Parse standard flags in the parser
				// do nothing after the shared parser accepts the argument
			}else if(a.equals("verbose")){verbose=Parse.parseBoolean(b);
			}else if(a.equals("mingapin")){minGapIn=(int)Parse.parseKMG(b);
			}else if(a.equals("mingap") || a.equals("mingapout")){minGapOut=(int)Parse.parseKMG(b);
			}else if(a.equals("minlen") || a.equals("minlength") || a.equals("minscaf")){minScaf=(int)Parse.parseKMG(b);
			}else if(a.equals("mincontig")){minContig=(int)Parse.parseKMG(b);
			}else if(a.equals("outc") || a.equals("contigs")){outC=b;
			}else if(a.equals("qfoutc")){qfoutC=b;
			}else if(a.equals("sortcontigs")){sortContigs=Parse.parseBoolean(b);
			}else if(a.equals("sortcscaffolds")){sortScaffolds=Parse.parseBoolean(b);
			}else if(a.equals("baniupac")){banIupac=Parse.parseBoolean(b);
			}else if(a.equals("agp")){agpFile=b;
			}else if(a.equals("legend")){legendFile=b;
			}else if(a.equals("scafnum")){scafNum=Parse.parseKMG(b);
			}else if(a.equals("renamescaffolds") || a.equals("rename")){renameScaffolds=Parse.parseBoolean(b);
			}else if(a.equals("contignum")){contigNum=Parse.parseKMG(b);
			}else if(a.equals("renamecontigs")){renameContigs=Parse.parseBoolean(b);
			}else if(a.equals("parse_flag_goes_here")){
				// Set a variable here
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				// throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		{// Process parser fields
			Parser.processQuality();

			maxReads=parser.maxReads;

			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;

			in1=parser.in1;
			qfin1=parser.qfin1;

			out1=parser.out1;
			qfout1=parser.qfout1;

			extin=parser.extin;
			extout=parser.extout;
		}

		assert(FastaReadInputStream.settingsOK());

		// Ensure there is an input file
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}

		// Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){ByteFile.FORCE_MODE_BF2=true;}

		// Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1, outC)){
			outstream.println((out1==null)+", "+out1);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+"\n");
		}

		// Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in1)){throw new RuntimeException("\nCan't read some input files.\n");}

		// Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in1, out1, outC)){throw new RuntimeException("\nSome file names were specified multiple times.\n");}

		// Create output FileFormat objects
		// Create scaffold output FileFormat object
		ffout1=FileFormat.testOutput(out1, FileFormat.FASTA, extout, true, overwrite, append, false);

		// Create contig output FileFormat object
		ffoutC=FileFormat.testOutput(outC, FileFormat.FASTA, extout, true, overwrite, append, false);

		// Create input FileFormat object
		ffin1=FileFormat.testInput(in1, FileFormat.FASTA, extin, true, true);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Starts input and requested scaffold/contig output streams from their configured
	 * descriptors, then runs the normal processing and reporting path.
	 * <p>
	 * Per-run scaffold counters are reset immediately before {@link #processInner};
	 * {@link #errorState} is not reset here. After {@code processInner} returns normally,
	 * accumulated ReadStats are written, the input/scaffold/contig streams are closed,
	 * the caller-supplied timer is stopped, read/base timing is printed, optional metadata
	 * writing is requested asynchronously with input and retained-scaffold counts, and an
	 * {@code errorState} set after normal processing is converted to a terminal
	 * RuntimeException.
	 * @param t Timer for tracking execution performance
	 * @throws RuntimeException If {@code errorState} is set after normal processing
	 */
	void process(Timer t){
		// Create a read input stream
		final ConcurrentReadInputStream cris;
		{
			cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, null, qfin1, null);
			cris.start(); // Start the stream
			if(verbose){outstream.println("Started cris");}
		}

		// Optionally create a read output stream
		final ConcurrentReadOutputStream ros, rosc;
		final int buff=4;
		if(ffout1!=null){
			ros=ConcurrentReadOutputStream.getStream(ffout1, null, qfout1, null, buff, null, false);
			ros.start(); // Start the stream
		}else{ros=null;}
		if(ffoutC!=null){
			rosc=ConcurrentReadOutputStream.getStream(ffoutC, null, qfoutC, null, 4, null, false);
			rosc.start(); // Start the stream
		}else{rosc=null;}

		// Reset counters
		readsProcessed=0;
		basesProcessed=0;
		readsOut=0;
		basesOut=0;

		// Process the read stream
		processInner(cris, ros, rosc);

		if(verbose){outstream.println("Finished; closing streams.");}

		// Write anything that was accumulated by ReadStats
		errorState|=ReadStats.writeAll();
		// Close the read streams
		errorState|=ReadWrite.closeStreams(cris, ros, rosc);

		// Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		MetadataWriter.write(null, readsProcessed, basesProcessed, readsOut, basesOut, false);

		// Throw an exception if there was an error in a thread, writing statistics,
		// closing an input or output stream, or finishing the legend or AGP output.
		if(errorState){throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");}
	}

	/**
	 * Loads retained scaffolds, optionally sorts and renames them for scaffold output,
	 * and optionally derives contig and AGP side products from those scaffold objects.
	 * <p>
	 * When scaffold output is active, {@code sortScaffolds} is applied before
	 * {@code renameScaffolds}; requested legend rows are emitted only inside those scaffold
	 * renames, and {@code ros.add} queues the final scaffold list.  Contig and AGP
	 * generation then iterate the same list. Errors reported by legend and AGP writer
	 * finalization are accumulated into {@link #errorState}.
	 * {@link Read#breakAtGaps(boolean, int)} records AGP rows before optional
	 * contig sorting or renaming, including rows
	 * for pieces excluded from emitted contig FASTA by {@code minContig}.
	 * @param cris Input stream for reading scaffold sequences
	 * @param ros Output stream for processed scaffolds (may be null)
	 * @param rosc Output stream for generated contigs (may be null)
	 */
	void processInner(final ConcurrentReadInputStream cris, final ConcurrentReadOutputStream ros,
			final ConcurrentReadOutputStream rosc){
		ArrayList<Read> scaffolds=getReads(cris);

		final boolean makeLegend=(legendFile!=null);
		ByteStreamWriter bswLegend=(makeLegend ? new ByteStreamWriter(legendFile, overwrite, append, false) : null);
		if(bswLegend!=null){bswLegend.start();}

		if(ros!=null){
			if(sortScaffolds){Shared.sort(scaffolds, ReadLengthComparator.comparator);}
			if(renameScaffolds){
				for(Read r : scaffolds){
					String old=r.id;
					r.id="scaffold_"+scafNum;
					if(bswLegend!=null){bswLegend.println(old+"\t"+r.id);}
					scafNum++;
				}
			}
			ros.add(scaffolds, 0);
		}
		if(bswLegend!=null){errorState|=bswLegend.poisonAndWait();}

		final boolean makeAgp=(agpFile!=null);
		ByteStreamWriter bswAgp=(makeAgp ? new ByteStreamWriter(agpFile, overwrite, append, false) : null);
		if(bswAgp!=null){bswAgp.start();}

		if(rosc!=null || makeAgp){// Process contigs
			ArrayList<Read> contigs=new ArrayList<Read>();
			for(Read r : scaffolds){
				ArrayList<Read> temp=r.breakAtGaps(makeAgp, minContig);
				if(bswAgp!=null){
					bswAgp.print((byte[])r.obj);
					r.obj=null;
				}
				contigs.addAll(temp);
			}
			if(sortContigs){Shared.sort(contigs, ReadLengthComparator.comparator);}
			if(renameContigs){
				for(Read r : contigs){
					r.id="contig_"+contigNum;
					contigNum++;
				}
			}
			if(rosc!=null){rosc.add(contigs, 0);}
		}

		if(bswAgp!=null){errorState|=bswAgp.poisonAndWait();}
	}

	/**
	 * Reads and processes all input sequences from the stream.
	 * Accumulates all passing sequences into a single list.
	 * <p>
	 * Counters first record each input scaffold's original length; then
	 * {@link #processRead(Read)} mutates the read and the returned list keeps only
	 * records whose post-extension length is at least {@code minScaf}.
	 * {@code basesOut} counts the original lengths of those retained records.
	 * @param cris Input stream containing scaffold sequences
	 * @return List of processed scaffolds that pass post-extension length filters
	 */
	private ArrayList<Read> getReads(final ConcurrentReadInputStream cris){
		ArrayList<Read> all=new ArrayList<Read>(10000);

		{
			// Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();
			// Grab the actual read list from the ListNum
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			// Check to ensure pairing is as expected
			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}

			// As long as there is a nonempty read list...
			// ln!=null prevents a compiler potential null access warning
			while(ln!=null && reads!=null && reads.size()>0){
				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");}

				// Loop through each read in the list
				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					assert(r1.mate==null);

					// Track the initial length for statistics
					final int initialLength1=r1.length();

					// Increment counters
					readsProcessed+=1;
					basesProcessed+=initialLength1;

					boolean keep=processRead(r1);
					if(keep){
						all.add(r1);
						readsOut+=1;
						basesOut+=initialLength1;
					}
				}

				// Notify the input stream that the list was used
				cris.returnList(ln);
				if(verbose){outstream.println("Returned a list.");}

				// Fetch a new list
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}

			// Notify the input stream that the final list was used
			if(ln!=null){cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());}
		}

		return all;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Processes a single scaffold sequence through validation and gap handling.
	 * Extends qualifying uppercase-N runs in place and applies length filtering.
	 * <p>
	 * When {@code banIupac} is true, bases reported by
	 * {@link Read#containsNonACGTN()} are fatal through
	 * {@link KillSwitch#exceptionKill(Throwable)}.  The remaining path extends
	 * uppercase-N runs of at least {@code minGapIn} to at least {@code minGapOut},
	 * including terminal runs, then applies the post-extension {@code minScaf}
	 * filter.
	 * On fatal rejection, KillSwitch prints the {@code RuntimeException} stack
	 * trace and halts the VM with status 1.
	 * @param r1 Scaffold sequence to process
	 * @return true if scaffold passes all filters and should be retained
	 */
	boolean processRead(final Read r1){
		//assert (!banIupac || !r1.containsNonACGTN()) : "Non-ACGTN base found in scaffold " + r1.id;
		if(banIupac){
			if(r1.containsNonACGTN()){KillSwitch.exceptionKill(new RuntimeException("Non-ACGTN base found in scaffold "+r1.id));}
		}
		r1.inflateGaps(minGapIn, minGapOut);
		return r1.length()>=minScaf;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Minimum input run of uppercase Ns eligible for gap expansion. */
	private int minGapIn=1;
	/** Minimum output length for an expanded uppercase-N gap. */
	private int minGapOut=10;
	/** Minimum post-expansion scaffold length to retain. */
	private int minScaf=1;
	/** Minimum split contig length requested from Read.breakAtGaps. */
	private int minContig=1;
	/** Next numeric suffix for scaffold renaming. */
	private long scafNum=1;
	/** Next numeric suffix for contig renaming. */
	private long contigNum=1;

	/** Sort retained scaffolds by length before optional scaffold renaming. */
	private boolean sortScaffolds=true;
	/** Sort generated contigs by length before optional contig renaming. */
	private boolean sortContigs=false;
	/** Terminate when {@link Read#containsNonACGTN()} reports a rejected input base. */
	private boolean banIupac=true;
	/** Rename retained scaffold ids with the {@code scaffold_} prefix. */
	private boolean renameScaffolds=true;
	/** Rename generated contig ids with the {@code contig_} prefix. */
	private boolean renameContigs=false;

	/*--------------------------------------------------------------*/
	/*----------------          I/O Fields          ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary assembly input path; FASTA is only the configured fallback format. */
	private String in1=null;

	/** Optional input quality sidecar path. */
	private String qfin1=null;

	/** Primary scaffold output path; FASTA is only the configured fallback format. */
	private String out1=null;
	/** Primary contig output path; FASTA is only the configured fallback format. */
	private String outC=null;

	/** Optional output scaffold quality sidecar path. */
	private String qfout1=null;
	/** Optional output contig quality sidecar path. */
	private String qfoutC=null;

	/** Optional AGP output path populated while splitting scaffolds. */
	private String agpFile=null;
	/** Optional scaffold rename legend output path. */
	private String legendFile=null;

	/** Input extension override forwarded to FileFormat. */
	private String extin=null;
	/** Output extension override forwarded to FileFormat. */
	private String extout=null;

	/*--------------------------------------------------------------*/

	/** Number of input scaffolds processed in the current run. */
	protected long readsProcessed=0;
	/** Original bases in input scaffolds processed in the current run. */
	protected long basesProcessed=0;

	/** Number of retained scaffolds in the current run. */
	protected long readsOut=0;
	/** Original bases in retained scaffolds in the current run. */
	protected long basesOut=0;

	/** Maximum input scaffolds to read, or -1 for unlimited. */
	private long maxReads=-1;

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Input descriptor created after argument validation with a FASTA fallback. */
	private final FileFormat ffin1;

	/** Scaffold output descriptor with a FASTA fallback, or null when disabled. */
	private final FileFormat ffout1;
	/** Contig output descriptor with a FASTA fallback, or null when disabled. */
	private final FileFormat ffoutC;

	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Output stream for status and error messages, possibly redirected by PreParser. */
	private PrintStream outstream=System.err;
	/** Print verbose stream lifecycle messages. */
	public static boolean verbose=false;
	/** Flag indicating whether processing encountered errors. Accumulates worker, input, or output errors. */
	public boolean errorState=false;
	/** Allow output files to be overwritten. */
	private boolean overwrite=false;
	/** Append to output files instead of replacing them. */
	private boolean append=false;
	/** Unused output-ordering placeholder retained from the template. */
	private final boolean ordered=false;
}
