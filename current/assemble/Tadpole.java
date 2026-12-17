package assemble;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;

import dna.AminoAcid;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import jgi.BBMerge;
import jgi.CallPeaks;
import kmer.AbstractKmerTableSet;
import kmer.HashBuffer;
import ml.CellNet;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.KillSwitch;
import shared.ErrorRunMarker;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import shared.TrimRead;
import simd.Vector;
import sort.ContigLengthComparator;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ByteBuilder;
import structures.IntList;
import structures.ListNum;
import structures.LongList;
import tracker.ReadStats;
import ukmer.Kmer;
import ukmer.KmerTableSetU;

/**
 * Shared command, lifecycle and correction machinery for Tadpole1 and Tadpole2.
 * Tadpole began as a short-kmer assembler based on KmerCountExact.
 * Dispatch selects single-word or packed tables; concrete subclasses implement
 * their count queries, traversal and correction kernels. A run owns its table
 * data and mutable contig population. Workers borrow streams and share counts,
 * while retaining separate scratch and counters. Construction also changes
 * process-wide parsing, I/O and kmer settings; instances are not isolated or reentrant.
 * Optional fixindels=f enables conservative general substitution and 1bp
 * insertion/deletion correction when set to true; it is not limited to runs.
 * Competing verified substitutions and indels are withheld in both correction
 * paths; substitution-first discovery must not hide cross-type ambiguity.
 * fixindelsmax=8 bounds sequential edits; fixindelspairs=f enables bounded
 * pair-witness rescue. The old localedit/localeditmax/localeditpairs names
 * remain aliases. hpindel and its hp* controls select a separate specialized
 * homopolymer-repair path, mutually exclusive with fixindels.
 * fixindelsbatch=f optionally groups verified original-coordinate candidates,
 * repairs bounded local regions and rebuilds the read once. It requires dense
 * fixindelsstride=1, no pair lookahead, and fixindelspatchmax>=2*K+5 (default4096).
 * {@code fixindelsnet=<file>}, {@code fixindelssha80=<20hex>}, and {@code fixindelscutoff=<float>}
 * enable one frozen K=62 model as a veto after unique full-context
 * verification; {@code fixindelshighnet=<file>}, {@code fixindelshighsha80=<20hex>}, and
 * {@code fixindelshighcutoff=<float>} add an original-read P50>30 high-depth veto.
 * Neural binding is incompatible with pair/batch modes. pacbio selects the
 * bundled depth specialists and correction defaults; explicit options override.
 * @author Brian Bushnell
 * @date May 15, 2015
 *
 */
public abstract class Tadpole extends ShaveObject{

	/**
	 * Expands configuration and dispatches to same-K rescue or the assembly policy driver.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		args=expandConfigArgs(args);
		if(SameKJoinRescue.requested(args)){
			try{SameKJoinRescue.run(args);}
			finally{Shared.closeStream(outstream);}
			return;
		}
		TadpoleAssemblyPolicy.run(args, false);
	}

	/**
	 * Factory method creating appropriate Tadpole implementation based on k-mer size.
	 * Creates Tadpole2 for effective K>31 or when FORCE_TADPOLE2 is enabled, otherwise Tadpole1.
	 * Sets the initial global core-mask choice before construction; explicit parsed options
	 * may override it. The narrow synchronized assignment does not serialize whole runs.
	 *
	 * @param args Command line arguments containing k-mer size and other parameters
	 * @param setDefaults Whether to reset constructor compression, reader and minimum-probability
	 * defaults before parsing options; explicit options and implementation selection still apply
	 * @return A newly constructed implementation, with Tadpole2 also available by explicit force
	 */
	public static Tadpole makeTadpole(String[] args, boolean setDefaults){
		args=expandConfigArgs(args);
		final int k=preparseK(args);
		if(k>31 || FORCE_TADPOLE2){
			synchronized(Tadpole.class){
				AbstractKmerTableSet.MASK_CORE=false;
			}
			return new Tadpole2(args, setDefaults);
		}else{
			synchronized(Tadpole.class){
				AbstractKmerTableSet.MASK_CORE=true;
			}
			Tadpole tad=new Tadpole1(args, setDefaults);
//			if(!tad.setShave){tad.removeDeadEnds=true;}
//			if(!tad.setRinse){tad.removeBubbles=true;}
			return tad;
		}
	}

	/** Expands config before implementation/phase selection without opening outstream twice. */
	public static String[] expandConfigArgs(final String[] args){
		assert(args!=null) : "Tadpole dispatch requires an argument array before selecting its kmer representation.";
		//Preserve the original invocation for metadata; PreParser will see expanded args.
		if(Shared.COMMAND_LINE==null){Shared.COMMAND_LINE=args.clone();}
		return expandPacBioArgs(Parser.parseConfig(args));
	}

	/** Apply PacBio defaults before K dispatch; explicit options win in either order. */
	private static String[] expandPacBioArgs(final String[] args){
		assert(args!=null) : "PacBio defaults must precede Tadpole implementation selection.";
		boolean pacbio=false, specified=false;
		final ArrayList<String> explicit=new ArrayList<String>(args.length);
		for(final String arg:args){
			final String[] split=arg.split("=", 2);
			String name=split[0];
			while(name.startsWith("-")){name=name.substring(1);}
			if(name.equalsIgnoreCase("pacbio")){
				pacbio=Parse.parseBoolean(split.length>1 ? split[1] : null);
				specified=true;
			}else{
				explicit.add(arg);
			}
		}
		if(!specified){return args;}
		final ArrayList<String> expanded=new ArrayList<String>();
		if(pacbio){
			//Prepend, rather than append, so individual controls retain their usual semantics.
			expanded.add("k=62");
			expanded.add("fixindels=t");
			expanded.add("ecc=f");
			expanded.add("minprob=0");
			expanded.add("fixindelsnet=?tadpole_pacbio_low.bbnet");
			expanded.add("fixindelssha80=d1871ef334d85c3812b6");
			expanded.add("fixindelscutoff=0.93");
			expanded.add("fixindelshighnet=?tadpole_pacbio_high.bbnet");
			expanded.add("fixindelshighsha80=d127d08fb2439bbfbcc0");
			expanded.add("fixindelshighcutoff=0.96");
			//With PacBio selected, ecc requests this correction path, not a second
			//legacy pass. fixindels still selects correct mode when mode is omitted.
			for(int i=0; i<explicit.size(); i++){
				final String[] split=explicit.get(i).split("=", 2);
				String name=split[0];
				while(name.startsWith("-")){name=name.substring(1);}
				if((name.equalsIgnoreCase("ecc") || name.equalsIgnoreCase("ecct")) &&
						Parse.parseBoolean(split.length>1 ? split[1] : null)){
					explicit.set(i, "ecc=f");
				}
			}
		}
		expanded.addAll(explicit);
		return expanded.toArray(new String[expanded.size()]);
	}

	/**
	 * Pre-parses command line arguments to determine k-mer size.
	 * Extracts k-mer value and FORCE_TADPOLE2 flag before full argument processing.
	 * Adjusts k-mer size using Kmer.getMult() and Kmer.getK() for efficient representation.
	 *
	 * @param args Command line arguments
	 * @return Processed k-mer size suitable for table creation
	 */
	public static final int preparseK(String[] args){
		int k=31;
		for(int i=0; i<args.length; i++){
			final String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase(Locale.ROOT);
			String b=split.length>1 ? split[1] : null;
			while(a.charAt(0)=='-'){a=a.substring(1);}

			if(a.equals("k")){
				k=Integer.parseInt(b);
			}else if(a.equals("tad2") || a.equals("tadpole2")){
				FORCE_TADPOLE2=Parse.parseBoolean(b);
			}else if(a.equals("packed")){
				//(Nepgear, 2026-08-19) Must be parsed HERE, not only in the main arg loop:
				//preparseK's k-normalization below is PACKED-sensitive, and the main loop
				//runs after this method has already returned (k=64 packed=t asserted 63,64
				//at Tadpole2:71 because the non-packed formula ran first).
				Kmer.PACKED=Parse.parseBoolean(b);
			}
		}
		//(Nepgear, 2026-08-19) Was Kmer.getMult(k)*Kmer.getK(k) -- non-packed rounding, and
		//under PACKED it rounds UP to mult*FULL_WORD_K (e.g. 62->64). getKbig is the
		//PACKED-aware normalizer (exact under packing, old rounding otherwise).
		return Kmer.getKbig(k);
	}

	/**
	 * Expands and parses options, resolves modes/defaults and validates combinations and paths.
	 * Also updates shared I/O and kmer settings and may load neural resources. Subclasses
	 * create the count-table loader afterward; this constructor does not start processing.
	 * @param args Command line arguments
	 * @param setDefaults Whether to reset the initial compression, byte-reader and minimum-probability defaults
	 */
	public Tadpole(String[] args, boolean setDefaults){
		args=expandConfigArgs(args);
		checkSeedGuardPaths(args);

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), true);
			args=pp.args;
			outstream=pp.outstream;
		}
		kbig=preparseK(args);

		if(setDefaults){
			/* Set global defaults */
			ReadWrite.ZIPLEVEL=2;
			ReadWrite.USE_UNPIGZ=true;
			ReadWrite.USE_PIGZ=true;
			if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
				ByteFile.FORCE_MODE_BF2=true;
			}
			AbstractKmerTableSet.defaultMinprob=0.5;
		}

		/* Initialize local variables with defaults */
		Parser parser=new Parser();
		boolean ecc_=false, ecco_=false, merge_=false, testMerge_=true, vstrict_=false, setEcc_=false;
		boolean markErrors_=false;
		boolean hpIndel_=false;
		boolean hpSingletons_=false;
		boolean hpIsolated_=false;
		boolean hpCompeting_=false;
		boolean hpDeletionCompeting_=false;
		int hpMaxEdits_=1;
		boolean localEdit_=false;
		boolean localEditPairs_=false;
		boolean localEditBatch_=false;
		String localEditNetPath_=null, localEditNetSha80_=null;
		String localEditHighNetPath_=null, localEditHighNetSha80_=null;
		float localEditNetCutoff_=Float.NaN;
		float localEditHighNetCutoff_=Float.NaN;
		int localEditMax_=8, localEditStride_=8;
		int localEditPatchMax_=4096;
		boolean useOwnership_=false, setUseOwnership_=false;
		boolean graphSweepSet=false;

		int prefilter=0;

		/* Parse arguments */
		for(int i=0; i<args.length; i++){

			final String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase(Locale.ROOT);
			String b=split.length>1 ? split[1] : null;

			if(a.equals("in") || a.equals("in1") || a.equals("ine") || a.equals("ine1")){
				in1.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						in1.add(ss);
					}
				}
			}else if(a.equals("in2") || a.equals("ine2")){
				in2.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						in2.add(ss);
					}
				}
			}else if(a.equals("extra")){
				//Do nothing
			}else if(a.equals("out") || a.equals("out1") || a.equals("oute") || a.equals("oute1")){
				out1.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						out1.add(ss);
					}
				}
			}else if(a.equals("out2") || a.equals("oute2")){
				out2.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						out2.add(ss);
					}
				}
			}else if(a.equals("outd") || a.equals("outdiscard") || a.equals("outd1") || a.equals("outdiscard1")){
				outd1.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						outd1.add(ss);
					}
				}
			}else if(a.equals("outd2") || a.equals("outdiscard2")){
				outd2.clear();
				if(b!=null){
					String[] s=b.split(",");
					for(String ss : s){
						outd2.add(ss);
					}
				}
			}else if(a.equals("dot") || a.equals("outdot")){
				outDot=b;
			}else if(a.equals("pretty") || a.equals("fancy") || a.equals("prettydot")){
				prettyDot=Parse.parseBoolean(b);
			}else if(a.equals("contigs")){
				graphContigs=b;
			}else if(a.equals("graphmaxdist")){
				graphMaxDistance=Parse.parseIntKMG(b);
			}else if(a.equals("graphmaxstates")){
				graphMaxStates=Parse.parseIntKMG(b);
			}else if(a.equals("gfa") || a.equals("outgfa")){
				outGfa=b;
			}else if(a.equals("buildthreads") || a.equals("bt")){
				BUILD_THREADS=Integer.parseInt(b);
			}else if(a.equals("processcontigs")){
				processContigs=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("lowDepthContigDiag") || a.equalsIgnoreCase("diagnoseLowDepthContigs") || a.equals("ldcd")){
				lowDepthContigDiag=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("lowDepthContigMaxLen") || a.equals("ldcmaxlen")){
				lowDepthContigMaxLen=(b==null || b.equalsIgnoreCase("auto") ? -1 : Parse.parseIntKMG(b));
			}else if(a.equalsIgnoreCase("lowDepthContigMaxCov") || a.equals("ldcmaxcov")){
				lowDepthContigMaxCov=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("lowDepthContigFraction") || a.equals("ldcfrac")){
				lowDepthContigFraction=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("lowDepthContigTopology") || a.equals("ldctopology")){
				lowDepthContigTopology=parseLowDepthTopology(b);
			}else if(a.equalsIgnoreCase("retainShortContigs") || a.equalsIgnoreCase("retainShortGraph")){
				if(b==null || b.equalsIgnoreCase("auto")){retainShortContigsSet=false;}else{retainShortContigs=Parse.parseBoolean(b); retainShortContigsSet=true;}
			}else if(a.equalsIgnoreCase("sweepLen") || a.equalsIgnoreCase("graphSweepLen")){
				sweepContigLen=Parse.parseIntKMG(b);
				graphSweepSet=true;
			}else if(a.equalsIgnoreCase("evictLowDepthContigs") || a.equalsIgnoreCase("removeLowDepthContigs") || a.equals("ldce")){
				evictLowDepthContigs=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("classifyGraphContigs") || a.equalsIgnoreCase("classifyContigs") || a.equalsIgnoreCase("graphClassify")){
				classifyGraphContigs=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("graphClassLowMaxCov") || a.equals("gclmc")){
				graphClassLowMaxCov=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("graphClassLowFraction") || a.equals("gclf")){
				graphClassLowFraction=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("graphClassMediumFraction") || a.equals("gcmf")){
				graphClassMediumFraction=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("graphClassHighFraction") || a.equals("gchf")){
				graphClassHighFraction=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("emitSuspect") || a.equals("suspect")){
				final boolean x=Parse.parseBoolean(b);
				emitTerminal=x; emitBranchedTerminal=x; emitUnanchored=x; emitLoopback=x;
			}else if(a.equalsIgnoreCase("emitTerminal")){
				emitTerminal=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitBranchedTerminal")){
				emitBranchedTerminal=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitUnanchored")){
				emitUnanchored=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitLoopback")){
				emitLoopback=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitBranchedConnected")){
				emitBranchedConnected=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitMultiConnected")){
				emitMultiConnected=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitSelfLoop")){
				emitSelfLoop=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("emitConnectedMax") || a.equals("ecm")){
				emitConnectedMax=(b==null || b.equalsIgnoreCase("all") || b.equalsIgnoreCase("auto") ? -1 : Integer.parseInt(b));
				classifyGraphContigs=true;
			}else if(a.equalsIgnoreCase("evictSuspect") || a.equals("es")){
				final boolean x=Parse.parseBoolean(b);
				evictTerminal=x; evictBranchedTerminal=x; evictUnanchored=x; evictLoopback=x;
			}else if(a.equalsIgnoreCase("evictTerminal")){
				evictTerminal=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictBranchedTerminal")){
				evictBranchedTerminal=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictUnanchored")){
				evictUnanchored=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictLoopback")){
				evictLoopback=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictBranchedConnected")){
				evictBranchedConnected=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictMultiConnected")){
				evictMultiConnected=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("evictGraphClass") || a.equalsIgnoreCase("evictGraphTopology")){
				evictGraphTopologyMask=parseGraphTopologyMask(b);
			}else if(a.equalsIgnoreCase("evictGraphDepth") || a.equalsIgnoreCase("evictDepth")){
				evictGraphDepthMask=parseGraphDepthMask(b);
			}else if(a.equalsIgnoreCase("evictConnectedAbove") || a.equals("eca")){
				evictConnectedAbove=(b==null || b.equalsIgnoreCase("none") || b.equalsIgnoreCase("false") ? -1 : Integer.parseInt(b));
			}else if(a.equalsIgnoreCase("crossKMaxLen") || a.equalsIgnoreCase("ckml")){
				crossKMaxLen=Tools.max(1, Integer.parseInt(b));
			}else if(a.equals("pop") || a.equalsIgnoreCase("popBubbles")){
				popBubbles=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("bubblePasses")){
				bubblePasses=Tools.max(1, Integer.parseInt(b));
			}else if(a.equalsIgnoreCase("popDirect")){
				BubblePopper.popDirect=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("popIndirect")){
				BubblePopper.popIndirect=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("unzipBubbles") || a.equalsIgnoreCase("unzip")){
				BubblePopper.unzipBubbles=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("resolveRepeats") || a.equalsIgnoreCase("resolveX")){
				resolveRepeats=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("simpleOmnitigs") || a.equalsIgnoreCase("omnitigs")){
				simpleOmnitigs=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("graphCover") || a.equalsIgnoreCase("pathCover")
					|| a.equalsIgnoreCase("nonredundantPaths")){
				graphCover=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("repeatMinSupport") || a.equalsIgnoreCase("rms")){
				repeatMinSupport=Parse.parseIntKMG(b);
			}else if(a.equalsIgnoreCase("repeatMaxNoise") || a.equalsIgnoreCase("rmn")){
				repeatMaxNoise=Parse.parseIntKMG(b);
			}else if(a.equalsIgnoreCase("debranch")){
				BubblePopper.debranch=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("validateGraph")){
				BubblePopper.validateGraph=Parse.parseBoolean(b);
			}else if(a.equals("etr") || a.equalsIgnoreCase("expandTandemRepeats")){
				expandTandemRepeats=Parse.parseBoolean(b);
				assert(false) : "TODO";
			}else if(a.equals("outkmers") || a.equals("outk") || a.equals("dump")){
				outKmers=b;
			}else if(a.equals("mincounttodump")){
				minToDump=Parse.parseIntKMG(b);
			}else if(a.equals("maxcounttodump")){
				maxToDump=Parse.parseIntKMG(b);
			}else if(a.equals("hist") || a.equals("khist")){
				outHist=b;
			}else if(a.equals("gchist")){
				gcHist=Parse.parseBoolean(b);
			}else if(a.equals("ihist") || a.equals("inserthistogram")){
				outInsert=b;
			}else if(a.equals("append") || a.equals("app")){
				append=ReadStats.append=Parse.parseBoolean(b);
			}else if(a.equals("overwrite") || a.equals("ow")){
				overwrite=Parse.parseBoolean(b);
			}else if(a.equals("mode")){
				assert(b!=null) : "Bad parameter: "+arg;
				if(Tools.isDigit(b.charAt(0))){
					processingMode=Parse.parseIntKMG(b);
				}else if(b.equalsIgnoreCase("contig")){
					processingMode=contigMode;
				}else if(b.equalsIgnoreCase("graph")){
					processingMode=graphMode;
				}else if(b.equalsIgnoreCase("extend")){
					processingMode=extendMode;
				}else if(b.equalsIgnoreCase("correct") || b.equalsIgnoreCase("ecc") || b.equalsIgnoreCase("ecct")){
					processingMode=correctMode;
				}else if(b.equalsIgnoreCase("insert")){
					processingMode=insertMode;
				}else if(b.equalsIgnoreCase("discard") || b.equalsIgnoreCase("toss") || b.equalsIgnoreCase("filter")){
					processingMode=discardMode;
				}else{
					assert(false) : "Unknown mode "+b;
				}
			}else if(a.equals("ownership")){
				if("auto".equalsIgnoreCase(b)){
					setUseOwnership_=false;
				}else{
					useOwnership_=Parse.parseBoolean(b);
					setUseOwnership_=true;
				}
			}else if(a.equals("showstats") || a.equals("stats")){
				showStats=Parse.parseBoolean(b);
			}else if(a.equals("maxextension") || a.equals("maxe")){
				extendLeft=extendRight=Parse.parseIntKMG(b);
			}else if(a.equals("extendright") || a.equals("er")){
				extendRight=Parse.parseIntKMG(b);
			}else if(a.equals("extendleft") || a.equals("el")){
				extendLeft=Parse.parseIntKMG(b);
			}else if(a.equals("extensionrollback") || a.equals("extendrollback")){
				extensionRollback=Parse.parseIntKMG(b);
			}else if(a.equals("minextension") || a.equals("mine")){
				minExtension=Parse.parseIntKMG(b);
			}else if(a.equals("maxcontiglength") || a.equals("maxcontig") || a.equals("maxlength") || a.equals("maxlen") || a.equals("maxc")){
				maxContigLen=Parse.parseIntKMG(b);
				if(maxContigLen<0){maxContigLen=1000000000;}
			}else if(a.equals("mincontiglength") || a.equals("mincontiglen") || a.equals("mincontig") || a.equals("minc")){
				if("auto".equalsIgnoreCase(b)){
					minContigLen=-1;
				}else{
					minContigLen=Parse.parseIntKMG(b);
				}
			}else if(a.equals("mincoverage") || a.equals("mincov")){
				minCoverage=Float.parseFloat(b);
			}else if(a.equals("maxcoverage") || a.equals("maxcov")){
				if(b.equalsIgnoreCase("inf")){maxCoverage=Float.MAX_VALUE;}else{maxCoverage=Float.parseFloat(b);}
			}else if(a.equals("branchlower") || a.equals("branchlowerconst") || a.equals("blc")){
				branchLowerConst=Parse.parseIntKMG(b);
			}else if(a.equals("branchmult2") || a.equals("bm2")){
				branchMult2=Parse.parseIntKMG(b);
			}else if(a.equals("branchmult") || a.equals("branchmult1") || a.equals("bm1")){
				branchMult1=Parse.parseIntKMG(b);
			}else if(a.equals("mincount") || a.equals("mindepth") || a.equals("min")){
				minCountSeed=minCountExtend=Parse.parseIntKMG(b);
			}else if(a.equals("mindepthseed") || a.equals("mds") || a.equals("mincountseed") || a.equals("mcs")){
				minCountSeed=Parse.parseIntKMG(b);
			}else if(a.equals("mindepthextend") || a.equals("mde") || a.equals("mincountextend") || a.equals("mce")){
				minCountExtend=Parse.parseIntKMG(b);
			}else if(a.equals("mincountretain") || a.equals("mincr") || a.equals("mindepthretain") || a.equals("mindr")){
				kmerRangeMin=Parse.parseIntKMG(b);
			}else if(a.equals("maxcountretain") || a.equals("maxcr") || a.equals("maxdepthretain") || a.equals("maxdr")){
				kmerRangeMax=Parse.parseIntKMG(b);
			}else if(a.equals("contigpasses")){
				contigPasses=Parse.parseIntKMG(b);
			}else if(a.equals("contigpassmult")){
				contigPassMult=Double.parseDouble(b);
				assert(contigPassMult>=1) : "contigPassMult must be at least 1.";
			}else if(a.equals("threads") || a.equals("t")){
				Shared.setThreads(b);
			}else if(a.equals("showspeed") || a.equals("ss")){
				showSpeed=Parse.parseBoolean(b);
			}else if(a.equals("verbose")){
//				assert(false) : "Verbose flag is currently static final; must be recompiled to change.";
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("verbose2")){
//				assert(false) : "Verbose flag is currently static final; must be recompiled to change.";
				verbose2=Parse.parseBoolean(b);
			}else if(a.equals("ordered")){
				ordered=Parse.parseBoolean(b);
			}else if(a.equals("reads") || a.startsWith("maxreads")){
				maxReads=Parse.parseKMG(b);
			}else if(a.equals("histcolumns")){
				histColumns=Parse.parseIntKMG(b);
			}else if(a.equals("histmax")){
				histMax=Parse.parseIntKMG(b);
			}else if(a.equals("histheader")){
				histHeader=Parse.parseBoolean(b);
			}else if(a.equals("nzo") || a.equals("nonzeroonly")){
				histZeros=!Parse.parseBoolean(b);
			}else if(a.equals("ilb") || a.equals("ignoreleftbranches") || a.equals("ignoreleftjunctions") || a.equals("ibb") || a.equals("ignorebackbranches")){
				extendThroughLeftJunctions=Parse.parseBoolean(b);
			}else if(a.equals("ibo") || a.equals("ignorebadowner")){
				IGNORE_BAD_OWNER=Parse.parseBoolean(b);
			}else if(a.equals("tad2") || a.equals("tadpole2")){
				FORCE_TADPOLE2=Parse.parseBoolean(b);
			}

			else if(a.equals("tid") || a.equalsIgnoreCase("taxid")){
				taxID=Integer.parseInt(b);
			}else if(a.equals("firstid") || a.equalsIgnoreCase("startid") || a.equalsIgnoreCase("idoffset")){
				contigIDOffset=Integer.parseInt(b);
			}else if(a.equals("shortnames")){
				Contig.SHORT_NAMES=Parse.parseBoolean(b);
			}else if(a.equals("veryshortnames")){
				Contig.VERY_SHORT_NAMES=Parse.parseBoolean(b);
			}

			else if(a.equals("maskcore") || a.equals("coremask")){
				AbstractKmerTableSet.MASK_CORE=Kmer.MASK_CORE=Parse.parseBoolean(b);
			}else if(a.equals("packed")){
				//Item 1a/1b validation gate (2026-08-19): lets Tadpole2 be run
				//with the packed ukmer.Kmer layout for real assemble+ECC
				//testing on synth reads, not just isolated Kmer-class tests.
				//Only affects ukmer.Kmer (k>31 / U-suffixed table path); the
				//k<=31 non-U path (AbstractKmerTableSet) is untouched by 1a/1b.
				Kmer.PACKED=Parse.parseBoolean(b);
			}else if(a.equals("hashkmers") || a.equals("kmerhash")){
				hashKmerModeRequested=parseHashMode(b);
				hashKmerModeSpecified=true;
			}else if(a.equals("hollow")){
				hollow=Parse.parseBoolean(b);
			}else if(a.equals("hollowbranchstop")){
				hollowBranchStop=Parse.parseBoolean(b);
			}else if(a.equals("hollowbranchrollback")){
				hollowBranchRollback=Parse.parseBoolean(b);
			}else if(a.equals("hollowrescue")){
				hollowRescue=Parse.parseBoolean(b);
			}else if(a.equals("hollowrescuecompetitor")){
				hollowRescueCompetitor=Parse.parseBoolean(b);
			}else if(a.equals("hollowseedguard")){
				if(b==null && arg.indexOf('=')<0){throw new IllegalArgumentException("hollowseedguard requires an original-read file, or null to disable.");}
				// PreParser normalizes literal null to an empty value before this loop.
				hollowSeedGuardReads=b==null || b.equalsIgnoreCase("null") ? null : b;
			}else if(a.equals("hollowseedguardrelative")){
				hollowSeedGuardRelative=Parse.parseBoolean(b);
			}else if(a.equals("hollowseedguardpartial")){
				hollowSeedGuardPartial=Parse.parseBoolean(b);
			}else if(a.equals("hollowseedguardproposed")){
				hollowSeedGuardProposed=Parse.parseBoolean(b);
			}else if(a.equals("hollowbranchratio")){
				hollowBranchRatio=Parse.parseIntKMG(b);
			}else if(a.equals("hollowbranchsupport")){
				hollowBranchSupport=Parse.parseIntKMG(b);
			}else if(a.equals("seedfromtable")){
				seedFromTable=Parse.parseBoolean(b);
			}else if(a.equals("tipseededwash")){
				tipSeededWash=Parse.parseBoolean(b);
			}else if(a.equals("prealloc") || a.equals("preallocate")){
				preallocRequested=parsePrealloc(b);
			}else if(a.equals("fillfast") || a.equals("fastfill")){
				AbstractKmerTableSet.FAST_FILL=Parse.parseBoolean(b);
			}

			//Shaver
			else if(a.equals("shaverinse") || a.equals("shaveandrinse") || a.equals("wash") || a.equals("sr")){
				if(b==null || Character.isLetter(b.charAt(0))){
					removeDeadEnds=removeBubbles=Parse.parseBoolean(b);
				}else{
					maxShaveDepth=Integer.parseInt(b);
					removeDeadEnds=removeBubbles=(maxShaveDepth>0);
				}
				setShave=setRinse=true;
			}else if(a.equals("shave") || a.equals("removedeadends")){
				if(b==null || Character.isLetter(b.charAt(0))){
					removeDeadEnds=Parse.parseBoolean(b);
				}else{
					maxShaveDepth=Integer.parseInt(b);
					removeDeadEnds=(maxShaveDepth>0);
				}
				setShave=true;
			}else if(a.equals("rinse") || a.equals("shampoo") || a.equals("removebubbles")){
				removeBubbles=Parse.parseBoolean(b);
				setRinse=true;
			}else if(a.equals("maxshavedepth") || a.equals("shavedepth") || a.equals("msd")){
				maxShaveDepth=Integer.parseInt(b);
			}else if(a.equals("shavediscardlength") || a.equals("shavelength") || a.equals("discardlength") || a.equals("sdl")){
				shaveDiscardLen=Integer.parseInt(b);
			}else if(a.equals("shaveexploredistance") || a.equals("shaveexploredist") || a.equals("exploredist") || a.equals("sed")){
				shaveExploreDist=Integer.parseInt(b);
			}else if(a.equals("printeventcounts")){
				Shaver.printEventCounts=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("startFromHighCounts")){
				Shaver.startFromHighCounts=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("shaveFast") || a.equalsIgnoreCase("fastShave")){
				Shaver.shaveFast=Parse.parseBoolean(b);
			}

			//Junk removal
			else if(a.equals("tossjunk") || a.equals("tj")){
				tossJunk=Parse.parseBoolean(b);
			}else if(a.equals("tossdepth") || a.equals("discarddepth")){
				discardLowDepthReads=Integer.parseInt(b);
			}else if(a.equals("lowdepthfraction") || a.equals("ldf") || a.equals("lcf") || a.equals("lddf")){
				lowDepthDiscardFraction=Float.parseFloat(b);
			}else if(a.equals("requirebothbad") || a.equals("rbb")){
				requireBothBad=Parse.parseBoolean(b);
			}else if(a.equals("tossuncorrectable") || a.equals("tu")){
				discardUncorrectable=Parse.parseBoolean(b);
			}

			//Error Correction
			else if(a.equals("ecctail") || a.equals("eccright") || a.equals("tail")){
				ECC_TAIL=Parse.parseBoolean(b);
			}else if(a.equals("pincer") || a.equals("eccpincer")){
				ECC_PINCER=Parse.parseBoolean(b);
			}else if(a.equals("reassemble") || a.equals("eccreassemble")){
				ECC_REASSEMBLE=Parse.parseBoolean(b);
			}else if(a.equals("substitute") || a.equals("eccsubstitute") || a.equals("mutate")){
				ECC_SUBSTITUTE=Parse.parseBoolean(b);
			}else if(a.equals("rollback") || a.equals("eccrollback")){
				ECC_ROLLBACK=Parse.parseBoolean(b);
			}else if(a.equals("bidirectional") || a.equals("requirebidirectional") || a.equals("eccbidirectional") || a.equals("rbi") || a.equals("rb")){
				ECC_REQUIRE_BIDIRECTIONAL=Parse.parseBoolean(b);
			}else if(a.equals("eccall") || a.equals("eccfull")){
				ECC_ALL=Parse.parseBoolean(b);
			}else if(a.equals("aecc") || a.equals("aec") || a.equals("aggressive")){
				ECC_AGGRESSIVE=Parse.parseBoolean(b);
				if(ECC_AGGRESSIVE){
					ECC_CONSERVATIVE=false;
					ecc_=setEcc_=true;
				}
			}else if(a.equals("cecc") || a.equals("cec") || a.equals("conservative")){
				ECC_CONSERVATIVE=Parse.parseBoolean(b);
				if(ECC_CONSERVATIVE){
					ECC_AGGRESSIVE=false;
					ecc_=setEcc_=true;
				}
			}else if(a.equals("ecc") || a.equals("ecct")){
				ecc_=Parse.parseBoolean(b);
				setEcc_=true;
			}else if(a.equals("ecco")){
				ecco_=Parse.parseBoolean(b);
			}else if(a.equals("markerrors")){
				markErrors_=Parse.parseBoolean(b);
			}else if(a.equals("hpindel")){
				hpIndel_=Parse.parseBoolean(b);
			}else if(a.equals("hpmaxedits")){
				hpMaxEdits_=Integer.parseInt(b);
			}else if(a.equals("hpsingletons")){
				hpSingletons_=Parse.parseBoolean(b);
			}else if(a.equals("hpisolated")){
				hpIsolated_=Parse.parseBoolean(b);
			}else if(a.equals("hpcompeting")){
				hpCompeting_=Parse.parseBoolean(b);
			}else if(a.equals("hpdeletioncompeting")){
				hpDeletionCompeting_=Parse.parseBoolean(b);
			}else if(a.equals("fixindels") || a.equals("localedit")){
				localEdit_=Parse.parseBoolean(b);
			}else if(a.equals("fixindelsmax") || a.equals("localeditmax")){
				localEditMax_=Integer.parseInt(b);
			}else if(a.equals("fixindelsstride")){
				localEditStride_=Integer.parseInt(b);
			}else if(a.equals("fixindelspairs") || a.equals("localeditpairs")){
				localEditPairs_=Parse.parseBoolean(b);
			}else if(a.equals("fixindelsbatch")){
				localEditBatch_=Parse.parseBoolean(b);
			}else if(a.equals("fixindelsnet")){
				if(b==null || b.length()==0){throw new IllegalArgumentException("fixindelsnet requires a model path.");}
				localEditNetPath_=b;
			}else if(a.equals("fixindelssha80")){
				if(b==null || b.length()==0){throw new IllegalArgumentException("fixindelssha80 requires 20 lowercase hex characters.");}
				localEditNetSha80_=b;
			}else if(a.equals("fixindelscutoff")){
				localEditNetCutoff_=Float.parseFloat(b);
				if(!Float.isFinite(localEditNetCutoff_)){throw new IllegalArgumentException("fixindelscutoff must be finite.");}
			}else if(a.equals("fixindelshighnet")){
				if(b==null || b.length()==0){throw new IllegalArgumentException("fixindelshighnet requires a model path.");}
				localEditHighNetPath_=b;
			}else if(a.equals("fixindelshighsha80")){
				if(b==null || b.length()==0){throw new IllegalArgumentException("fixindelshighsha80 requires 20 lowercase hex characters.");}
				localEditHighNetSha80_=b;
			}else if(a.equals("fixindelshighcutoff")){
				localEditHighNetCutoff_=Float.parseFloat(b);
				if(!Float.isFinite(localEditHighNetCutoff_)){throw new IllegalArgumentException("fixindelshighcutoff must be finite.");}
			}else if(a.equals("fixindelspatchmax")){
				localEditPatchMax_=Integer.parseInt(b);
			}else if(a.equals("merge")){
				merge_=Parse.parseBoolean(b);
			}else if(a.equals("testmerge")){
				testMerge_=Parse.parseBoolean(b);
			}else if(a.equals("testmergewidth")){
				testMergeWidth=Integer.parseInt(b);
			}else if(a.equals("testmergethresh")){
				testMergeThresh=Integer.parseInt(b);
			}else if(a.equals("testmergemult")){
				testMergeMult=Parse.parseKMG(b);
			}else if(a.equals("vstrict")){
				vstrict_=Parse.parseBoolean(b);
			}else if(a.equals("ep") || a.equals("errorpath")){
				errorPath=Integer.parseInt(b);
			}else if(a.equals("em1") || a.equals("errormult1")){
				errorMult1=Float.parseFloat(b);
			}else if(a.equals("em2") || a.equals("errormult2")){
				errorMult2=Float.parseFloat(b);
			}else if(a.equals("emq") || a.equals("errormultqfactor")){
				errorMultQFactor=Float.parseFloat(b);
			}else if(a.equals("elc") || a.equals("errorlowerconst")){
				errorLowerConst=Integer.parseInt(b);
			}else if(a.equals("mcc") || a.equals("mincountcorrect")){
				minCountCorrect=Integer.parseInt(b);
			}else if(a.equals("psc") || a.equals("pathsimilarityconstant")){
				pathSimilarityConstant=Integer.parseInt(b);
			}else if(a.equals("psf") || a.equals("pathsimilarityfraction")){
				pathSimilarityFraction=Float.parseFloat(b);
			}else if(a.equals("eer") || a.equals("errorextensionreassemble")){
				errorExtensionReassemble=Integer.parseInt(b);
			}else if(a.equals("eep") || a.equals("errorextensionpincer")){
				errorExtensionPincer=Integer.parseInt(b);
			}else if(a.equals("eet") || a.equals("errorextensiontail")){
				errorExtensionTail=Integer.parseInt(b);
			}else if(a.equals("dz") || a.equals("deadzone")){
				deadZone=Integer.parseInt(b);
			}else if(a.equals("window") || a.equals("windowlen") || a.equals("w")){
				windowLen=Integer.parseInt(b);
			}else if(a.equals("windowcount") || a.equals("windowlimit") || a.equals("wc")){
				windowCount=Integer.parseInt(b);
			}else if(a.equals("windowcounthq") || a.equals("windowlimithq") || a.equals("wchq")){
				windowCountHQ=Integer.parseInt(b);
			}else if(a.equals("hqthresh") || a.equals("windowhqthresh") || a.equals("hqt")){
				windowHQThresh=(byte)Integer.parseInt(b);
			}else if(a.equals("qualsum") || a.equals("windowqualsum") || a.equals("qs")){
				windowQualSum=Integer.parseInt(b);
			}

			else if(a.equals("mbb") || a.equals("markbad") || a.equals("markbadbases")){
				if(b==null){b="1";}
				MARK_BAD_BASES=Integer.parseInt(b);
			}else if(a.equals("mdo") || a.equals("markdeltaonly")){
				MARK_DELTA_ONLY=Parse.parseBoolean(b);
			}else if(a.equals("meo") || a.equals("markerrorreadsonly")){
				MARK_ERROR_READS_ONLY=Parse.parseBoolean(b);
			}else if(a.equals("mq") || a.equals("markquality")){
				MARK_QUALITY=(byte)Integer.parseInt(b);
			}

			//Trimming
			else if(a.equals("trim") || a.equals("trimends")){
				if(b==null || Character.isLetter(b.charAt(0))){
					if("auto".equalsIgnoreCase(b)){trimEnds=-1;}else{trimEnds=Parse.parseBoolean(b) ? -1 : 0;}
				}else{
					trimEnds=Integer.parseInt(b);
				}
			}else if(a.equals("trimcircular") || a.equals("trimloop") || a.equals("trimlooploop")){
				trimCircular=Parse.parseBoolean(b);
			}

			else if(a.equalsIgnoreCase("sortbuffers") || a.equalsIgnoreCase("sortbuffer")){
				HashBuffer.SORT_BUFFERS=Parse.parseBoolean(b);
			}

			else if(Parser.parseCommonStatic(arg, a, b)){
				//do nothing
			}else if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(Parser.parseQuality(arg, a, b)){
				//do nothing
			}else if(Parser.parseFasta(arg, a, b)){
				//do nothing
			}else if(parser.parseInterleaved(arg, a, b)){
				//do nothing
			}else if(parser.parseTrim(arg, a, b)){
				//do nothing
			}

			else if(a.equals("prefilter")){
				if(b==null){prefilter=2;}else if(Character.isLetter(b.charAt(0))){prefilter=Parse.parseBoolean(b) ? 2 : 0;}else{prefilter=Integer.parseInt(b);}
			}else if(KmerTableSetU.isValidArgument(a)){
				//Do nothing
			}else{
				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		kmerRangeMin=Tools.max(prefilter+1, kmerRangeMin);
		if(processingMode<0 && graphContigs!=null){processingMode=graphMode;}
		if(processingMode==graphMode){
			//Assembly-only defaults must not activate classification in an immutable input graph.
			if(!graphSweepSet){sweepContigLen=0;}
			popBubbles=false;
		}

		if(outDot!=null || outGfa!=null || popBubbles || resolveRepeats || simpleOmnitigs || graphCover
				|| lowDepthContigDiag || graphClassificationRequested()){processContigs=true;}
		if(processContigs && sweepContigLen>0){classifyGraphContigs=true;}
		if(graphClassificationRequested()){classifyGraphContigs=true;}
		if(!retainShortContigsSet){retainShortContigs=popBubbles || graphClassificationRequested();}
		if(evictLowDepthContigs){retainShortContigs=true;}
		if(lowDepthContigMaxLen==0 || lowDepthContigMaxLen< -1){throw new RuntimeException("lowDepthContigMaxLen must be positive or auto.");}
		//Require membership in each allowed range: comparisons against NaN are false.
		//Positive infinity remains an unbounded ceiling where no finite upper bound is imposed.
		if(!(lowDepthContigMaxCov>=0)){throw new RuntimeException("lowDepthContigMaxCov must be nonnegative: "+lowDepthContigMaxCov);}
		if(!(lowDepthContigFraction>=0 && lowDepthContigFraction<=1)){throw new RuntimeException("lowDepthContigFraction must be from 0 to 1: "+lowDepthContigFraction);}
		if(graphClassificationRequested()){
			if(!(graphClassLowMaxCov>=0)){throw new RuntimeException("graphClassLowMaxCov must be nonnegative: "+graphClassLowMaxCov);}
			if(!(graphClassLowFraction>=0 && graphClassLowFraction<=1)){throw new RuntimeException("graphClassLowFraction must be from 0 to 1: "+graphClassLowFraction);}
			if(!(graphClassMediumFraction>=graphClassLowFraction)){
				throw new RuntimeException("graphClassMediumFraction must be at least graphClassLowFraction: "+
						graphClassMediumFraction+", low="+graphClassLowFraction);
			}
			if(!(graphClassHighFraction>=graphClassMediumFraction)){
				throw new RuntimeException("graphClassHighFraction must be at least graphClassMediumFraction: "+
						graphClassHighFraction+", medium="+graphClassMediumFraction);
			}
		}
		if(evictGraphDepthMask<0 || evictGraphDepthMask>15){throw new RuntimeException("Invalid graph eviction depth mask.");}
		if(evictGraphTopologyMask<0 || evictGraphTopologyMask>255){throw new RuntimeException("Invalid graph eviction topology mask.");}
		if(sweepContigLen<0){throw new RuntimeException("sweeplen must be nonnegative.");}
		if(emitConnectedMax==0 || emitConnectedMax< -1){throw new RuntimeException("emitConnectedMax must be positive or all.");}
		if(evictConnectedAbove==0 || evictConnectedAbove< -1){throw new RuntimeException("evictConnectedAbove must be positive or none.");}
		if(simpleOmnitigs && graphCover){
			throw new RuntimeException("simpleOmnitigs and graphCover are mutually exclusive output modes.");
		}
		if(resolveRepeats){
			if(repeatMinSupport<1 || repeatMaxNoise<0){
				throw new RuntimeException("repeatMinSupport must be positive and repeatMaxNoise must be nonnegative.");
			}
			for(String s : in1){
				if(FileFormat.isStdin(s)){throw new RuntimeException("resolveRepeats requires rereadable file input, not stdin.");}
			}
			for(String s : in2){
				if(s!=null && !"null".equalsIgnoreCase(s) && FileFormat.isStdin(s)){
					throw new RuntimeException("resolveRepeats requires rereadable file input, not stdin.");
				}
			}
		}

		if(ECC_AGGRESSIVE){
			ECC_REQUIRE_BIDIRECTIONAL=false;
			errorExtensionReassemble=0;
			errorExtensionPincer=3;
			errorExtensionTail=4;
			errorMult1=Tools.max(4, errorMult1*0.6f);
			minCountCorrect=Tools.min(minCountCorrect, 3);
			deadZone=0;
			pathSimilarityFraction*=1.4f;
			windowCount=Tools.max(windowCount, 6);
			windowQualSum=Tools.min(windowQualSum, 65);
			windowLen=Tools.min(windowLen, 12);

			ECC_REQUIRE_BIDIRECTIONAL=false;
		}else if(ECC_CONSERVATIVE){
			errorExtensionReassemble+=2;
			errorExtensionPincer+=2;
			errorExtensionTail+=2;
			errorMult1=(errorMult1*1.2f);
			minCountCorrect=Tools.max(minCountCorrect, 4);
			deadZone=Tools.max(deadZone+1, 5);
			pathSimilarityFraction*=0.8f;
			windowLen=Tools.max(windowLen, 12);
			windowCount=Tools.min(windowCount, 4);
			windowQualSum=Tools.min(windowQualSum, 65);

			ECC_REQUIRE_BIDIRECTIONAL=true;
			ECC_ROLLBACK=true;
		}

//		assert(false) : ECC_REASSEMBLE;

		if(trimEnds<0){
			trimEnds=kbig/2;
		}
		if(minContigLen<0){minContigLen=500;}

		if(verbose){
			BubblePopper.verbose=true;
//			assert(false) : "Verbose is disabled.";
//			AbstractKmerTableU.verbose=true;
		}
		THREADS=Shared.threads();

		assert(kmerRangeMax>=kmerRangeMin) : "kmerRangeMax must be at least kmerRangeMin: "+kmerRangeMax+", "+kmerRangeMin;

		if(graphContigs!=null && processingMode!=graphMode){
			throw new IllegalArgumentException("contigs= is only valid with mode=graph.");
		}
		if(processingMode==graphMode){
			if(graphContigs==null || (outDot==null && outGfa==null)){
				throw new IllegalArgumentException("mode=graph requires contigs=<assembly.fa> and dot=<graph.dot> or gfa=<graph.gfa>.");
			}
			if(!out1.isEmpty() || !out2.isEmpty() || !outd1.isEmpty() || !outd2.isEmpty()){
				throw new IllegalArgumentException("mode=graph writes dot=/gfa= only, never recontigged out= sequences.");
			}
			if(graphMaxDistance<0 || graphMaxStates<1 || minCountExtend<1){
				throw new IllegalArgumentException("graphmaxdist must be nonnegative; graphmaxstates and mincountextend must be positive.");
			}
			if(removeDeadEnds || removeBubbles || resolveRepeats || simpleOmnitigs || graphCover
					|| evictLowDepthContigs || graphClassificationRequested() || lowDepthContigDiag
					|| ecc_ || ecco_ || merge_ || hpIndel_ || localEdit_ || markErrors_){
				throw new IllegalArgumentException("mode=graph does not support correction, read merging, washing, or graph simplification flags.");
			}
			popBubbles=false;
			if(append){throw new IllegalArgumentException("mode=graph cannot append independent graphs to one file.");}
			if(!Tools.testInputFiles(true, true, graphContigs)){
				throw new IllegalArgumentException("Cannot read graph assembly: "+graphContigs);
			}
			if(!Tools.testOutputFiles(overwrite, false, false, outDot, outGfa)){
				throw new IllegalArgumentException("Cannot write graph output.");
			}
		}
		if(processingMode<0){//unset
			if(ecc_ || markErrors_ || discardUncorrectable || hpIndel_ || localEdit_){
				processingMode=correctMode;
				outstream.println(hpIndel_ ? "Switching to correct mode because hpindel=t." : localEdit_ ?
					"Switching to correct mode because fixindels=t." : "Switching to correct mode because ecc=t.");
			}else if(extendLeft>0 || extendRight>0){
				processingMode=extendMode;
				outstream.println("Switching to extend mode because an extend flag was set.");
			}else if(tossJunk || discardLowDepthReads>0){
				processingMode=discardMode;
				outstream.println("Switching to discard mode because a discard flag was set.");
			}else{
				processingMode=contigMode;
				//outstream.println("Operating in contig mode.");
			}
		}

		if(processingMode==extendMode || processingMode==correctMode || processingMode==discardMode){

//			{//Use in and out if ine and oute are not specified, in this mode.
//				if(ine1.isEmpty() && ine2.isEmpty()){
//					ine1.addAll(in1);
//					ine2.addAll(in2);
//				}
//				if(oute1.isEmpty() && oute2.isEmpty() && outContigs!=null){
//					oute1.add(outContigs);
//				}
//			}

			if(processingMode==extendMode){
				if(extendLeft==-1){extendLeft=100;}
				if(extendRight==-1){extendRight=100;}
			}else if(processingMode==correctMode){
//				extendLeft=extendRight=0;
				if(!setEcc_){ecc_=!markErrors_ && !hpIndel_ && !localEdit_;}
			}else if(processingMode==discardMode){
				extendLeft=extendRight=0;
				if(!setEcc_){ecc_=false;}
			}
		}
		if(hollow){
			final boolean auxiliary=processingMode==graphMode || (processingMode==contigMode && !seedFromTable);
			if((processingMode!=extendMode && !auxiliary) || !Kmer.PACKED || kbig<=64 || prefilter>0
					|| ((!auxiliary || !tipSeededWash) && (removeDeadEnds || removeBubbles))
					|| ecc_ || ecco_ || merge_ || markErrors_ || hpIndel_ || localEdit_
					|| (!auxiliary && setUseOwnership_ && useOwnership_)){
				throw new IllegalArgumentException("Hollow requires packed K>64, no prefilter/correction/merging, and read extension or a non-seeding assembly/graph phase; washing requires contig-tip seeds.");
			}
		}
		if(hollowBranchRatio<1 || hollowBranchSupport<1){
			throw new IllegalArgumentException("hollowbranchratio and hollowbranchsupport must be positive.");
		}
		if((hollowBranchStop || hollowBranchRollback) && (!hollow || processingMode!=extendMode || kbig<67 || MARK_BAD_BASES>0)){
			throw new IllegalArgumentException("Hollow branch guards require hollow=t, mode=extend, k>=67 and markbadbases=0.");
		}
		if(hollowBranchStop && hollowBranchRollback){
			throw new IllegalArgumentException("Choose either hollowbranchstop or hollowbranchrollback, not both.");
		}
		if(hollowRescue && (!hollow || processingMode!=extendMode || MARK_BAD_BASES>0 || minCountExtend<1)){
			throw new IllegalArgumentException("hollowrescue=t requires hollow=t, mode=extend, mce>=1 and markbadbases=0.");
		}
		if(hollowRescueCompetitor && !hollowRescue){
			throw new IllegalArgumentException("hollowrescuecompetitor=t requires hollowrescue=t.");
		}
		if(hollowSeedGuardRelative && hollowSeedGuardReads==null){
			throw new IllegalArgumentException("hollowseedguardrelative=t requires hollowseedguard=<original-read file>.");
		}
		if(hollowSeedGuardPartial && (hollowSeedGuardReads==null || hollowSeedGuardRelative)){
			throw new IllegalArgumentException("hollowseedguardpartial=t requires hollowseedguard=<original-read file> and hollowseedguardrelative=f.");
		}
		if(hollowSeedGuardProposed && hollowSeedGuardReads==null){
			throw new IllegalArgumentException("hollowseedguardproposed=t requires hollowseedguard=<original-read file>.");
		}
		if(hollowSeedGuardReads!=null){
			if(!hollowRescue || extendLeft!=0 || extendRight<1 || extensionRollback!=0){
				throw new IllegalArgumentException("hollowseedguard requires hollowrescue=t, el=0, er>0 and extendrollback=0; only one rightward transaction is supported.");
			}
			if(FileFormat.isStdio(hollowSeedGuardReads) || hollowSeedGuardReads.indexOf(',')>=0){
				throw new IllegalArgumentException("hollowseedguard requires one rereadable original-read file, not a stream or file list.");
			}
			Tools.testInputFiles(true, true, hollowSeedGuardReads);
		}
		hashKmerMode=resolveHashMode();

		{//Process parser fields
			Parser.parseQuality("","","");
			Parser.processQuality();
		}

		if(setUseOwnership_){
			useOwnership=useOwnership_;
		}else{
			useOwnership=(processingMode==contigMode || removeBubbles || removeDeadEnds);
		}

		final int extraBytesPerKmer;
		{
			int x=0;
			if(useOwnership){x+=4;}
			if(processingMode==correctMode || processingMode==discardMode){}else if(processingMode==contigMode || processingMode==extendMode){x+=1;}
			extraBytesPerKmer=x;
		}

		/* Set final variables; post-process and validate argument combinations */

		if(hpMaxEdits_<1){throw new IllegalArgumentException("hpmaxedits must be positive.");}
		if(localEditMax_<1){throw new IllegalArgumentException("fixindelsmax must be positive.");}
		if(localEditStride_<1){throw new IllegalArgumentException("fixindelsstride must be positive.");}
		if(localEditPairs_ && !localEdit_){throw new IllegalArgumentException("fixindelspairs requires fixindels=t.");}
		if(localEditPatchMax_<1){throw new IllegalArgumentException("fixindelspatchmax must be positive.");}
		if(localEditBatch_ && (!localEdit_ || localEditPairs_ || localEditStride_!=1)){
			throw new IllegalArgumentException("fixindelsbatch=t requires fixindels=t, fixindelsstride=1 and fixindelspairs=f; sparse scanning and pair lookahead are not supported by this mode.");
		}
		if(localEditBatch_ && localEditPatchMax_<2L*kbig+5){throw new IllegalArgumentException("fixindelspatchmax must be at least 2*K+5 to hold a local core and two complete K-base flanks.");}
		final boolean localEditNetBinding_=localEditNetPath_!=null || localEditNetSha80_!=null || !Float.isNaN(localEditNetCutoff_);
		final boolean localEditHighNetBinding_=localEditHighNetPath_!=null || localEditHighNetSha80_!=null || !Float.isNaN(localEditHighNetCutoff_);
		if(localEditNetBinding_ && (localEditNetPath_==null || localEditNetSha80_==null || !Float.isFinite(localEditNetCutoff_) ||
				localEditNetCutoff_<0 || localEditNetCutoff_>1)){
			throw new IllegalArgumentException("Neural veto requires fixindelsnet=<file>, fixindelssha80=<20hex>, and fixindelscutoff=<0..1> together.");
		}
		if(localEditHighNetBinding_ && (localEditHighNetPath_==null || localEditHighNetSha80_==null || !Float.isFinite(localEditHighNetCutoff_) ||
				localEditHighNetCutoff_<0 || localEditHighNetCutoff_>1)){
			throw new IllegalArgumentException("High-depth neural veto requires fixindelshighnet=<file>, fixindelshighsha80=<20hex>, and fixindelshighcutoff=<0..1> together.");
		}
		if(localEditHighNetBinding_ && !localEditNetBinding_){
			throw new IllegalArgumentException("High-depth neural veto requires the low-depth neural veto trio.");
		}
		if(localEditNetBinding_ && (!localEdit_ || kbig!=LocalEditNeuralGate.MODEL_K ||
				localEditPairs_ || localEditBatch_)){
			throw new IllegalArgumentException("Neural veto requires fixindels=t, k=62, fixindelspairs=f and fixindelsbatch=f.");
		}
		if(localEdit_ && (kbig<5 || processingMode!=correctMode || ecc_ || ecco_ || merge_ || markErrors_ || hpIndel_ ||
			extendLeft>0 || extendRight>0 || MARK_BAD_BASES>0)){
			throw new IllegalArgumentException("fixindels requires k>=5 and dedicated correct mode: ecc=f ecco=f merge=f markerrors=f hpindel=f, no extension or base marking.");
		}
		if(hpSingletons_ && !hpIndel_){throw new IllegalArgumentException("hpsingletons requires hpindel=t.");}
		if(hpIsolated_ && !hpIndel_){throw new IllegalArgumentException("hpisolated requires hpindel=t.");}
		if(hpCompeting_ && !hpIndel_){throw new IllegalArgumentException("hpcompeting requires hpindel=t.");}
		if(hpDeletionCompeting_ && !hpIndel_){throw new IllegalArgumentException("hpdeletioncompeting requires hpindel=t.");}
		if(hpIndel_ && (kbig<5 || processingMode!=correctMode || ecc_ || ecco_ || merge_ || markErrors_ ||
			extendLeft>0 || extendRight>0 || MARK_BAD_BASES>0)){
			throw new IllegalArgumentException("Experimental hpindel requires k>=5 and indel-only correct mode: ecc=f ecco=f merge=f markerrors=f, no extension or base marking.");
		}
		hpIndel=hpIndel_;
		hpSingletons=hpSingletons_;
		hpIsolated=hpIsolated_;
		hpCompeting=hpCompeting_;
		hpDeletionCompeting=hpDeletionCompeting_;
		hpMaxEdits=hpMaxEdits_;
		localEdit=localEdit_;
		localEditMax=localEditMax_;
		localEditStride=localEditStride_;
		localEditPairs=localEditPairs_;
		localEditBatch=localEditBatch_;
		localEditPatchMax=localEditPatchMax_;
		localEditNeuralCutoff=localEditNetCutoff_;
		localEditNeuralNet=localEditNetPath_==null ? null :
			LocalEditNeuralGate.loadFrozen(localEditNetPath_, localEditNetSha80_, localEditNetCutoff_);
		localEditNeuralHighCutoff=localEditHighNetCutoff_;
		localEditNeuralHighNet=localEditHighNetPath_==null ? null :
			LocalEditNeuralGate.loadFrozen(localEditHighNetPath_, localEditHighNetSha80_, localEditHighNetCutoff_);
		LocalEditNeuralGate.validateRoutedPair(localEditNeuralNet, localEditNeuralHighNet);
		if(hpIndel){
			outstream.println("EXPERIMENTAL hpindel: unpaired alignment-free reads only; support>=4, original<=2, contrast>4, maxedits="+hpMaxEdits+". Rare true alleles may be changed.");
		}
		if(localEdit){
			//Read.validate otherwise caps Q0/Q1 and high qualities before counting/correction.
			//Preserve original header/quality bytes; only approved edits may replace them.
			Read.CHANGE_QUALITY=false;
			Read.FIX_HEADER=false;
			outstream.println("fixindels: bounded worker-local single-edit correction; maxedits="+localEditMax+
				", profile-stride="+localEditStride+", pair-lookahead="+localEditPairs+".");
			if(localEditNeuralNet!=null){outstream.println("fixindelsnet: frozen neural veto enabled after unique full-context verification.");}
			if(localEditNeuralHighNet!=null){outstream.println("fixindelshighnet: original-read P50 high-depth routing enabled.");}
			if(localEditBatch){outstream.println("fixindelsbatch: original-coordinate local regions, one final read rebuild; max-region-bases="+localEditPatchMax+".");}
		}

		if(markErrors_){
			// Marking is an alternative to correction/overlap editing on a read.
			ecc_=false;
			ecco_=false;
			merge_=false;
		}
		ecc=ecc_;
		markErrors=markErrors_;
		ecco=ecco_;
		merge=merge_;
		testMerge=testMerge_;
		vstrict=vstrict_;

		/* Adjust I/O settings and filenames */

		assert(FastaReadInputStream.settingsOK());

		for(int i=0; i<in1.size(); i++){
			String s=in1.get(i);
			if(s!=null && s.contains("#") && !new File(s).exists()){
				int pound=s.lastIndexOf('#');
				String a=s.substring(0, pound);
				String b=s.substring(pound+1);
				in1.set(i, a+1+b);
				in2.add(a+2+b);
			}
		}

		for(int i=0; i<out1.size(); i++){
			String s=out1.get(i);
			if(s!=null && s.contains("#")){
				int pound=s.lastIndexOf('#');
				String a=s.substring(0, pound);
				String b=s.substring(pound+1);
				out1.set(i, a+1+b);
				out2.add(a+2+b);
			}
		}

		for(int i=0; i<outd1.size(); i++){
			String s=outd1.get(i);
			if(s!=null && s.contains("#")){
				int pound=s.lastIndexOf('#');
				String a=s.substring(0, pound);
				String b=s.substring(pound+1);
				outd1.set(i, a+1+b);
				outd2.add(a+2+b);
			}
		}
		if(hollowSeedGuardReads!=null){
			// Recheck resolved mate/discard filenames: the early check sees raw
			// # placeholders and cannot recognize links reached after expansion.
			final ArrayList<String> outputs=new ArrayList<String>(out1);
			outputs.addAll(out2);
			outputs.addAll(outd1);
			outputs.addAll(outd2);
			outputs.add(outKmers);
			outputs.add(outHist);
			outputs.add(outInsert);
			outputs.add(outDot);
			outputs.add(outGfa);
			TadpoleGraph.checkPaths(hollowSeedGuardReads, new ArrayList<String>(),
					outputs.toArray(new String[outputs.size()]));
		}

		nextTable=new AtomicInteger[contigPasses];
		nextVictims=new AtomicInteger[contigPasses];
		for(int i=0; i<contigPasses; i++){
			nextTable[i]=new AtomicInteger(0);
			nextVictims[i]=new AtomicInteger(0);
		}

		if(!Tools.testOutputFiles(overwrite, append, false, outKmers, outHist)){
			throw new RuntimeException("\nCan't write to some output files; overwrite="+overwrite+"\n");
		}
		if(!Tools.testOutputFiles(overwrite, append, false, out1, out2)){
			throw new RuntimeException("\nCan't write to some output files; overwrite="+overwrite+"\n");
		}
		in1=Tools.fixExtension(in1);
		in2=Tools.fixExtension(in2);
		assert(!in1.isEmpty()) : "Requires at least one input file.";
		if(!Tools.testInputFiles(true, true, in1, in2)){
			throw new RuntimeException("\nCan't read some input files.\n");
		}
		assert(THREADS>0);
		outstream.println("Using "+THREADS+" threads.");
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Protects optional evidence even from PreParser's early outstream opening.
	 * Normal output checks happen too late for that stream; canonical paths and
	 * same-file checks also catch relative aliases, symlinks and hard links. */
	private static void checkSeedGuardPaths(final String[] args){
		assert(args!=null) : "Evidence path checking follows config expansion and precedes any output stream creation.";
		String evidence=null;
		for(String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			if(seedGuardKey(pair[0]).equals("hollowseedguard")){
				evidence=pair.length<2 || "null".equalsIgnoreCase(pair[1]) ? null : pair[1];
			}
		}
		if(evidence==null || evidence.length()==0){return;}
		final ArrayList<String> empty=new ArrayList<String>();
		for(String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			if(pair.length<2 || "null".equalsIgnoreCase(pair[1])){continue;}
			final String key=seedGuardKey(pair[0]);
			if(key.startsWith("out") || key.equals("dot") || key.equals("gfa") || key.equals("dump")
					|| key.equals("hist") || key.equals("khist") || key.equals("ihist") || key.equals("inserthistogram")){
				for(String output : pair[1].split(",")){TadpoleGraph.checkPaths(evidence, empty, output);}
			}
		}
	}

	/** Mirrors PreParser's leading-hyphen normalization without opening its streams. */
	private static String seedGuardKey(final String key){
		assert(key!=null) : "Parse.splitOnFirst supplies the key before PreParser consumes it.";
		int start=0;
		while(start<key.length() && key.charAt(start)=='-'){start++;}
		return key.substring(start).toLowerCase(java.util.Locale.ROOT);
	}

	/**
	 * Main processing method executing the complete assembly pipeline.
	 * Validates output files, loads k-mers, processes based on selected mode,
	 * and outputs configured statistics. Handles parallel histogram
	 * and k-mer output generation when threading is enabled.
	 * After processing succeeds, output failures propagate and table data is cleared
	 * even when an auxiliary output fails. Started output workers finish before cleanup.
	 *
	 * @param t Timer for tracking execution time
	 */
	public final void process(Timer t){

		/* Check for output file collisions */
		Tools.testOutputFiles(overwrite, append, false, outKmers, outHist);

		/* Count kmers */
		process2(processingMode);

		try{
			if(THREADS>1 && outHist!=null && outKmers!=null){
				Timer tout=new Timer();
				tout.start();
				Thread a=new DumpKmersThread();
				Thread b=new MakeKhistThread();
				// Each slot has one writer; joining both workers makes their failures visible here.
				final Throwable[] failures=new Throwable[2];
				a.setUncaughtExceptionHandler((thread, failure) -> failures[0]=failure);
				b.setUncaughtExceptionHandler((thread, failure) -> failures[1]=failure);
				try{
					a.start();
					b.start();
				}finally{
					// A failed second start must not clear tables while the first worker still uses them.
					while(a.isAlive()){
						try{
							a.join();
						}catch(InterruptedException e){
							// Preserve the existing wait policy; both writers must finish before cleanup.
							e.printStackTrace();
						}
					}
					while(b.isAlive()){
						try{
							b.join();
						}catch(InterruptedException e){
							e.printStackTrace();
						}
					}
				}
				final Throwable failure=failures[0]!=null ? failures[0] : failures[1];
				if(failure!=null){
					if(failures[1]!=null && failures[1]!=failure){failure.addSuppressed(failures[1]);}
					throw new RuntimeException("Auxiliary k-mer output worker failed.", failure);
				}
				tout.stop();
				outstream.println("Write Time:                 \t"+tout);
			}else{
				if(outHist!=null){makeKhist();}
				if(outKmers!=null){dumpKmersAsText();}
			}
		}catch(RuntimeException|Error failure){
			errorState=true;
			throw failure;
		}finally{clearData();}

		/* Stop timer and calculate speed statistics */
		t.stop();

		if(showSpeed){
			outstream.println("\nTotal Time:               \t"+t);

			if(processingMode==extendMode || processingMode==correctMode || processingMode==discardMode){
				outstream.println(Tools.readsBasesProcessed(t.elapsed, readsIn, basesIn, 8));
			}
		}

		{
			String outContigs=out1.isEmpty() ? null : out1.get(0);
			if(showStats && outContigs!=null && processingMode==contigMode && FileFormat.isFastaExt(ReadWrite.rawExtension(outContigs)) && !FileFormat.isStdio(outContigs)){
				outstream.println();
				jgi.AssemblyStats2.main(new String[] {"in="+outContigs, "printextended"});
			}
		}

		/* Throw an exception if errors were detected */
		if(errorState){
			throw new RuntimeException(getClass().getSimpleName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/** Writes the configured histogram from loaded tables; implementations must surface output failure. */
	abstract void makeKhist();
	/** Writes the configured kmer dump; implementations must surface output failure. */
	abstract void dumpKmersAsText();
	/**
	 * Loads k-mers from input reads into hash tables.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 * @param t Timer for tracking k-mer loading performance
	 * @return Number of k-mers loaded
	 */
	public abstract long loadKmers(Timer t);

	/**
	 * Drops the contig population and clears primary and optional seed-protection tables.
	 * Does not reset configuration, counters, thread-local scratch or other process-wide state.
	 */
	public final void clearData(){
		allContigs=null;
		tables().clear();
		if(hollowSeedGuardTables!=null){hollowSeedGuardTables.clear();}
	}

	/** Transfers the current list reference to the caller and clears this instance's reference; no copy. */
	final ArrayList<Contig> detachContigs(){
		final ArrayList<Contig> list=allContigs;
		allContigs=null;
		return list;
	}

	/** Retains the supplied mutable population for graph processing without copying it. */
	final void setContigs(ArrayList<Contig> contigs){allContigs=contigs;}

	/** Resolves a live ownership ID without exposing the mutable contig list to subclasses. */
	protected final Contig contigForOwner(final int owner){
		assert(allContigs!=null && owner>=0 && owner<allContigs.size()) :
				"Read-threaded endpoint verification must use a current graph ownership ID: "+owner;
		return allContigs.get(owner);
	}

	/** Mutates each contig's bridge/fusion eligibility before assembly-K edges are discarded. */
	final void markBridgeEndpoints(){
		for(Contig c : allContigs){
			c.leftBridgeEndpoint=(c.leftCode!=LOOP);
			c.rightBridgeEndpoint=(c.rightCode!=LOOP);
			c.markFusionEndpoints();
		}
	}

	/** Clears graph edges while retaining bridge-end eligibility for the next kmer pass. */
	final void clearContigEdges(){
		for(Contig c : allContigs){c.leftEdges=c.rightEdges=null;}
	}

	/** Classifies one contig end from graph-k counts; arrays point inward and outward. */
	final int classifyGraphEnd(final int[] inward, final int[] outward){
		final int outMax=outward[Tools.maxIndex(outward)];
		final int outSecond=outward[Tools.secondHighestPosition(outward)];
		if(outMax<minCountExtend){return DEAD_END;}
		final boolean outBranch=isJunction(outMax, outSecond);
		final int inMax=inward[Tools.maxIndex(inward)];
		final int inSecond=inward[Tools.secondHighestPosition(inward)];
		final boolean inBranch=isJunction(inMax, inSecond);
		return outBranch ? (inBranch ? D_BRANCH : F_BRANCH) : (inBranch ? B_BRANCH : KEEP_GOING);
	}

	/** Returns the depth ratio associated with a refreshed graph-end classification. */
	final float graphEndRatio(final int code, final int[] inward, final int[] outward){
		return code==F_BRANCH || code==D_BRANCH ? calcRatio(outward) :
			(code==B_BRANCH ? calcRatio(inward) : 0);
	}

	/**
	 * Core processing method implementing mode-specific assembly operations.
	 * Loads counts, then performs the chosen graph, assembly or read-processing path.
	 * Mode must match the configuration resolved by construction. Counts, graph state,
	 * reads and counters may already be changed if processing throws; this is not a transaction.
	 * Auxiliary outputs and final table cleanup belong to process(), not this method.
	 * @param mode Selected contig, graph, extension, correction, insert or discard operation
	 */
	public final void process2(int mode){
		if(hollow && mode==contigMode){
			throw new IllegalStateException("Hollow tables cannot seed contigs; construct solid contigs before auxiliary traversal.");
		}
		if(mode==graphMode){
			final ArrayList<String> inputs=new ArrayList<String>(tables().in1);
			inputs.addAll(tables().in2);
			inputs.addAll(tables().extra);
			TadpoleGraph.checkPaths(graphContigs, inputs, outDot, outGfa, outKmers, outHist);
			if(!tables().rcomp() || AbstractKmerTableSet.MASK_MIDDLE || Shared.AMINO_IN){
				throw new IllegalArgumentException("mode=graph requires canonical DNA kmers: rcomp=t, maskmiddle=f, amino=f.");
			}
			loadKmers(new Timer());
			final TadpoleGraph graph=new TadpoleGraph(TadpoleGraph.readContigs(graphContigs),
					new TadpoleGraph.Counts(){
						@Override
						public boolean hollow(){return hollow;}
						@Override
						public int count(final Kmer key){return bridgeCount(key);}
					}, kbig, minCountExtend, graphMaxDistance, graphMaxStates);
			graph.explore(THREADS);
			if(outDot!=null){graph.writeDot(outDot, prettyDot);}
			if(outGfa!=null){graph.writeGfa(outGfa);}
			graph.report();
			return;
		}

		/* Start phase timer */
		Timer t=new Timer();

		/* Fill tables with kmers */
		outstream.println("\nLoading kmers.\n");
		loadKmers(t);

		t.stop();
//		outstream.println("Input:                      \t"+tables.readsIn+" reads \t\t"+tables.basesIn+" bases.");
//		outstream.println("Unique Kmers:               \t"+tables.kmersLoaded);
//		outstream.println("Load Time:                  \t"+t);

		t.start();

		pruneLoadedKmers();

		shaveAndRinse(t, removeDeadEnds, removeBubbles, true);

		if(mode==extendMode || mode==correctMode || mode==discardMode){
			outstream.println("\nExtending/error-correcting/discarding.\n");

			final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
			Read.VALIDATE_IN_CONSTRUCTOR=false;
			extendReads();
			Read.VALIDATE_IN_CONSTRUCTOR=vic;

			if(DISPLAY_PROGRESS){
				outstream.println("\nAfter extending reads:");
				Shared.printMemory();
				outstream.println();
			}

			t.stop();

			outstream.println("Input:                      \t"+readsIn+" reads \t\t"+basesIn+" bases.");
			//TODO: Probable bug - this existing Output summary includes discarded reads/bases;
			//extendReads routes them to the discard stream, but these counters describe all processed reads.
			outstream.println("Output:                     \t"+readsIn+" reads \t\t"+(basesIn+basesExtended+hpInserted-hpDeleted+localEditInsertions-localEditDeletions)+" bases.");
			if(hpIndel){
				outstream.println("HP_INDEL reads_changed="+hpReadsChanged+" proposals="+hpProposals+" withheld_reads="+hpWithheld+
					" inserted="+hpInserted+" deleted="+hpDeleted+" applied_edits="+(hpInserted+hpDeleted));
				outstream.println("HP_LOOKUPS singletons="+hpSingletons+" count="+hpLookups);
				if(hpSingletons){outstream.println("HP_BASELINE_FALLBACK reads="+hpFallbackReads);}
				if(hpIsolated){outstream.println("HP_ISOLATED_RESCUE reads="+hpIsolatedReads+" edits="+hpIsolatedEdits);}
				if(hpCompeting){outstream.println("HP_COMPETING_INSERTION vetoed_proposals="+hpCompetingVetoed);}
				if(hpDeletionCompeting){outstream.println("HP_COMPETING_DELETION vetoed_proposals="+hpDeletionVetoed);}
			}
			if(localEdit){
				outstream.println("LOCAL_EDIT reads_changed="+localEditReadsChanged+" substitutions="+localEditSubstitutions+
					" insertions="+localEditInsertions+" deletions="+localEditDeletions+" cap_hits="+localEditCapHits+
					" pair_lookups="+localEditPairQueries+" neural_evaluations="+localEditNeuralEvaluations+
					" neural_accepted="+localEditNeuralAccepted+" neural_rejected="+localEditNeuralRejected);
				outstream.println("FIXINDELS_GUARD initial_skipped="+localEditInitialSkipped+" rolled_back="+localEditRolledBack);
				if(localEditBatch){outstream.println("FIXINDELS_BATCH selected_regions="+localEditRegions+" edge_deferred="+localEditEdges+
					" size_deferred="+localEditSizes+" boundary_rejected="+localEditBoundaries+" final_rejected="+localEditFinalRejected);}
			}
			if(extendLeft>0 || extendRight>0){
				outstream.println("Bases extended:             \t"+basesExtended);
				outstream.println("Reads extended:             \t"+readsExtended+Tools.format(" \t(%.2f%%)", readsExtended*100.0/readsIn));
			}
			if(ecc){
				long partial=(readsCorrected-readsFullyCorrected);
				outstream.println("Errors detected:            \t"+(basesDetected+basesCorrectedEcco));
				{
					final long corrected=(basesCorrectedTail+basesCorrectedPincer+basesCorrectedReassemble+basesCorrectedSubstitute+basesCorrectedEcco);
					StringBuilder sb=new StringBuilder();
					sb.append("Errors corrected:           \t"+Tools.padRight(corrected, 7)+" \t(");

					String comma="";
					if(ECC_PINCER){
						sb.append(comma).append(basesCorrectedPincer+" pincer");
						comma=", ";
					}
					if(ECC_TAIL || ECC_ALL){
						sb.append(comma).append(basesCorrectedTail+" tail");
						comma=", ";
					}
					if(ECC_REASSEMBLE){
						sb.append(comma).append(basesCorrectedReassemble+" reassemble");
						comma=", ";
					}
					if(ECC_SUBSTITUTE){
						sb.append(comma).append(basesCorrectedSubstitute+" substitute");
						comma=", ";
					}
					if(ecco || merge){
						sb.append(comma).append(basesCorrectedEcco+" overlap");
						comma=", ";
					}

					sb.append(")");
					outstream.println(sb);
				}

				if(ecco || merge){outstream.println("Reads merged:               \t"+Tools.padRight(readsMerged, 7)+
						Tools.format(" \t(%.2f%%)", readsMerged*200.0/readsIn));}
				outstream.println("Reads with errors detected: \t"+Tools.padRight(readsDetected, 7)+
						Tools.format(" \t(%.2f%%)", readsDetected*100.0/readsIn));
				outstream.println("Reads fully corrected:      \t"+Tools.padRight(readsFullyCorrected, 7)+
						Tools.format(" \t(%.2f%% of detected)", readsFullyCorrected*100.0/readsDetected));
				outstream.println("Reads partly corrected:     \t"+Tools.padRight(partial, 7)+
						Tools.format(" \t(%.2f%% of detected)", partial*100.0/readsDetected));
				if(ECC_ROLLBACK || rollbacks>0){
					outstream.println("Rollbacks:                  \t"+Tools.padRight(rollbacks, 7)+
							Tools.format(" \t(%.2f%% of detected)", rollbacks*100.0/readsDetected));
					//Item 3c: substitute attribution and trigger diagnostics, only shown when substitute
					//is enabled (keeps default output unchanged).
					if(ECC_SUBSTITUTE && rollbacks>0){
						outstream.println("Rollbacks (substitute):     \t"+rollbackSubstitute);
						outstream.println("Rollback triggers:          \tover-correction="+rollbackTrigger1+", contradiction="+rollbackTrigger2);
						if(PRINT_ROLLBACK_HIST){
							StringBuilder histSb=new StringBuilder("Rollback corrected-count hist:\t");
							String histComma="";
							for(int hi=0; hi<rollbackCorrectedHist.length; hi++){
								if(rollbackCorrectedHist[hi]>0){
									histSb.append(histComma).append(hi==rollbackCorrectedHist.length-1 ? ">="+hi : ""+hi).append(":").append(rollbackCorrectedHist[hi]);
									histComma=", ";
								}
							}
							outstream.println(histSb);
						}
					}
				}

			}
			if(tossJunk || discardLowDepthReads>=0 || discardUncorrectable){
				outstream.println("Reads discarded:            \t"+readsDiscarded+Tools.format(" \t(%.2f%%)", readsDiscarded*100.0/readsIn));
				outstream.println("Bases discarded:            \t"+basesDiscarded+Tools.format(" \t(%.2f%%)", basesDiscarded*100.0/basesIn));
			}
			if(MARK_BAD_BASES>0 && !markErrors){
				outstream.println("Reads marked:               \t"+readsMarked+Tools.format(" \t(%.2f%%)", readsMarked*100.0/readsIn));
				outstream.println("Bases marked:               \t"+basesMarked+Tools.format(" \t(%.2f%%)", basesMarked*100.0/basesIn));
			}
			if(markErrors){
				outstream.println("Reads marked:               \t"+readsMarked+Tools.format(" \t(%.2f%%)", readsMarked*100.0/readsIn));
				outstream.println("Bases marked:               \t"+basesMarked+Tools.format(" \t(%.2f%%)", basesMarked*100.0/basesIn));
				outstream.println("Exact-K runs marked:        \t"+markExactK);
				outstream.println("Exact-K-minus-one runs:     \t"+markExactKMinus1);
				outstream.println("Edge runs marked:           \t"+markEdgeRuns);
				outstream.println("Skipped end runs:            \t"+markSkippedEnd);
				outstream.println("Skipped merged runs:         \t"+markSkippedMerged);
			}

			outstream.println("Extend/error-correct time:  \t"+t);
		}else{
			/* Build contigs */
			outstream.println("\nBuilding contigs.\n");
			buildContigs(mode);

			if(DISPLAY_PROGRESS){
				outstream.println("\nAfter building contigs:");
				Shared.printMemory();
				outstream.println();
			}

			t.stop();

			if(readsIn>0){outstream.println("Input:                      \t"+readsIn+" reads \t\t"+basesIn+" bases.");}
			outstream.println("Bases generated:            \t"+basesBuilt);
			outstream.println("Contigs generated:          \t"+contigsBuilt);
			outstream.println("Longest contig:             \t"+longestContig);
			if(popBubbles){outstream.println("Bubbles popped:             \t"+bubblesPopped);}
			if(resolveRepeats){outstream.println("X repeats resolved:         \t"+readThreadedRepeatsResolved);}

			outstream.println("Contig-building time:       \t"+t);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Performs graph cleaning operations to remove dead ends and bubbles.
	 * Coordinates shaving (dead-end removal) and rinsing (bubble removal) operations
	 * with optional reporting. If enabled, stops the supplied timer after shaving
	 * and restarts it afterward; an exception bypasses those later steps.
	 *
	 * @param t Timer for tracking operation duration
	 * @param shave Whether to remove dead ends
	 * @param rinse Whether to remove bubbles
	 * @param print Whether to output progress information
	 * @return Number of k-mers removed during cleaning
	 */
	public final long shaveAndRinse(Timer t, boolean shave, boolean rinse, boolean print){
		long removed=0;
		if(shave || rinse){

			if(print){
				if(rinse && shave){
					outstream.println("\nRemoving dead ends and error bubbles.");
				}else if(shave){
					outstream.println("\nRemoving dead ends.");
				}else if(rinse){
					outstream.println("\nRemoving error bubbles.");
				}
			}

			removed=shave(shave, rinse);
			t.stop();

			if(print){
				outstream.println("Kmers removed:              \t"+removed);
				outstream.println("Removal time:               \t"+t);
			}

			t.start();
		}
		return removed;
	}

	/** Applies the configured shave/rinse settings to a table loaded outside process2. */
	final long cleanLoadedKmers(){
		return shaveAndRinse(new Timer(), removeDeadEnds, removeBubbles, true);
	}

	/** Applies configured cleaning using attached contigs as seeds for compact tables. */
	final long cleanLoadedKmers(final ArrayList<Contig> contigs){
		if(!hashOnlyTables()){return cleanLoadedKmers();}
		if(!tipSeededWash){throw new IllegalStateException("Compact wash requires contig-tip seeding.");}
		if(!(removeDeadEnds || removeBubbles)){return 0;}
		outstream.println(removeDeadEnds && removeBubbles ? "\nRemoving tip-seeded dead ends and error bubbles."
				: removeDeadEnds ? "\nRemoving tip-seeded dead ends." : "\nRemoving tip-seeded error bubbles.");
		final Timer timer=new Timer();
		final long removed=shaveFromContigs(contigs, removeDeadEnds, removeBubbles);
		timer.stop();
		outstream.println("Tip-seeded removal time:    \t"+timer);
		return removed;
	}

	/** Applies configured count-range pruning to a table loaded outside process2. */
	final long pruneLoadedKmers(){
		if(kmerRangeMin<=1 && kmerRangeMax==Integer.MAX_VALUE){return 0;}
		if(hashOnlyTables() && kmerRangeMax==Integer.MAX_VALUE){
			final Timer t=new Timer();
			final long removed=tables().regenerate(kmerRangeMin-1);
			t.stop();
			outstream.println("Removed "+removed+" kmers.");
			outstream.println("Remove time: "+t);
			return removed;
		}
		return AbstractRemoveThread.process(THREADS, kmerRangeMin, kmerRangeMax, tables(), true);
	}

	/**
	 * Performs graph shaving operations to remove spurious structures.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer table types.
	 *
	 * @param shave Whether to remove dead ends
	 * @param rinse Whether to remove bubbles
	 * @return Number of k-mers removed
	 */
	abstract long shave(boolean shave, boolean rinse);
	/** Optional contig-tip cleaning entry point; unsupported unless a concrete implementation overrides it. */
	long shaveFromContigs(ArrayList<Contig> contigs, boolean shave, boolean rinse){
		throw new UnsupportedOperationException("Tip-seeded compact washing is unavailable for "+getClass().getSimpleName()+".");
	}
	/**
	 * Initializes table ownership storage before claims; this alone is not a synchronization policy.
	 */
	abstract void initializeOwnership();

	/**
	 * Builds a contig population or insert histogram, then writes configured outputs.
	 * Joins workers before closing borrowed streams on the normal path. Contig output
	 * applies final emission policy and mutates IDs by the requested offset; graph
	 * output may already have been emitted during processing of the earlier population.
	 */
	private final void buildContigs(final int mode){

		if(mode==contigMode){
			allContigs=new ArrayList<Contig>();
			allInserts=null;

			if(useOwnership){
				Timer t=new Timer(outstream, true);
				t.start("Initializing ownership.");
				initializeOwnership();
				t.stop("Time: ");
			}

		}else if(mode==insertMode){
			allContigs=null;
			allInserts=new LongList();
		}else if(mode==extendMode){
			throw new RuntimeException("extendMode: TODO");
		}else{
			throw new RuntimeException("Unknown mode "+mode);
		}

		/* Create read input stream */
		final ConcurrentReadInputStream[] crisa=(mode==contigMode ? null : makeCrisArray(in1, in2));

		runBuildThreads(mode, crisa);

		/* Shut down I/O streams; capture error status */
		if(crisa!=null){
			for(ConcurrentReadInputStream cris : crisa){
				errorState|=ReadWrite.closeStreams(cris);
			}
		}

		if(allContigs!=null){
			Shared.sort(allContigs, ContigLengthComparator.comparator);//longest-first (ContigLengthComparator default)
			if(rawContigTransform!=null){
				allContigs=rawContigTransform.apply(allContigs);
				if(allContigs==null){throw new IllegalStateException("Raw contig transform returned no population.");}
				Shared.sort(allContigs, ContigLengthComparator.comparator);
			}
			if(evictLowDepthContigs){evictLowDepthContigs("pre-graph");}
			if(processContigs){
				processContigs();
			}
		}

		if(outInsert!=null){
			FileFormat ff=FileFormat.testOutput(outInsert, FileFormat.TEXT, 0, 0, true, overwrite, append, false);
			TextStreamWriter tsw=new TextStreamWriter(ff);
			tsw.start();
			for(int i=0; i<allInserts.size; i++){
				long count=allInserts.get(i);
				if(count>0 || histZeros){
					tsw.print(i+"\t"+count+"\n");
				}
			}
			errorState|=tsw.poisonAndWait();
		}

		String outContigs=out1.isEmpty() ? null : out1.get(0);
		if(outContigs!=null){
			nextContigIDOffset=contigIDOffset;
			FileFormat ff=FileFormat.testOutput(outContigs, FileFormat.FA, 0, 0, true, overwrite, append, false);
//			ConcurrentReadOutputStream ros=ConcurrentReadOutputStream.getStream(ff, null, null, null, 4, null, false);
//			ros.start();
			ByteStreamWriter bsw=new ByteStreamWriter(ff);
			bsw.start();
			if(allContigs!=null){
				for(int i=0; i<allContigs.size(); i++){
					Contig r=allContigs.get(i);
					r.id+=contigIDOffset;
					if(r.id>=nextContigIDOffset){nextContigIDOffset=r.id+1L;}
					if(emitContig(r)){
						bsw.println(r);
						contigsWritten++;
						basesWritten+=r.length();
					}
				}
			}
			errorState|=bsw.poisonAndWait();
		}
	}

	/** Exclusive upper bound of retained contig IDs after the latest final output pass. */
	final long nextContigIDOffset(){
		return nextContigIDOffset;
	}

	/** Returns whether one contig passes final length and graph-class emission policy. */
	final boolean emitContig(final Contig c){
		if(c.length()>=minContigLen){return true;}
		if(!classifyGraphContigs || c.graphClass<0){return false;}
		if(c.graphClass==Contig.GRAPH_CONNECTED){return emitConnectedMax<0 || c.graphClassHop<=emitConnectedMax;}
		if(c.graphClass==Contig.GRAPH_TERMINAL){return emitTerminal;}
		if(c.graphClass==Contig.GRAPH_BRANCHED_TERMINAL){return emitBranchedTerminal;}
		if(c.graphClass==Contig.GRAPH_UNANCHORED){return emitUnanchored;}
		if(c.graphClass==Contig.GRAPH_LOOPBACK){return emitLoopback;}
		if(c.graphClass==Contig.GRAPH_BRANCHED_CONNECTED){return emitBranchedConnected;}
		if(c.graphClass==Contig.GRAPH_MULTI_CONNECTED){return emitMultiConnected;}
		if(c.graphClass==Contig.GRAPH_SELF_LOOP){return emitSelfLoop;}
		throw new IllegalStateException("Unknown graph class "+c.graphClass+" on contig "+c.id+".");
	}

	/** Whether any classification, selected-class output or graph cleanup option requests classification. */
	private boolean graphClassificationRequested(){
		return classifyGraphContigs || emitTerminal || emitBranchedTerminal || emitUnanchored || emitLoopback
				|| emitBranchedConnected || emitMultiConnected || emitSelfLoop || emitConnectedMax>0
				|| graphTopologyEvictionRequested() || evictConnectedAbove>0 || sweepContigLen>0;
	}

	/**
	 * Executes parallel build threads for contig construction.
	 * Creates BUILD_THREADS worker threads, manages their lifecycle, and aggregates
	 * statistics including contig counts, base counts, and insert size data.
	 * After successful startup, joins each worker and aggregates its partial results,
	 * then throws for a captured worker failure. It does not cancel peers or roll back
	 * tables/results. Interrupted joins are logged and retried.
	 *
	 * @param mode Processing mode for build threads
	 * @param crisa Array of concurrent read input streams for parallel processing
	 */
	void runBuildThreads(int mode, ConcurrentReadInputStream[] crisa){
		Timer t=new Timer(outstream, true);

		if(BUILD_THREADS<1){BUILD_THREADS=THREADS;}

		/* Create ProcessThreads */
		ArrayList<AbstractBuildThread> alpt=new ArrayList<AbstractBuildThread>(BUILD_THREADS);
		for(int i=0; i<BUILD_THREADS; i++){alpt.add(makeBuildThread(i, mode, crisa));}
		for(AbstractBuildThread pt : alpt){pt.start();}

		/* Wait for threads to die, and gather statistics */
		Throwable workerFailure=null;
		for(AbstractBuildThread pt : alpt){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					pt.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
			if(workerFailure==null && pt.failure!=null){workerFailure=pt.failure;}
			for(Contig contig : pt.contigs){
				allContigs.add(contig);
				contigsBuilt++;
				basesBuilt+=contig.length();
				longestContig=Tools.max(longestContig, contig.length());
			}
			if(allInserts!=null){
				allInserts.incrementBy(pt.insertSizes);
			}

			readsIn+=pt.readsInT;
			basesIn+=pt.basesInT;
			lowqReads+=pt.lowqReadsT;
			lowqBases+=pt.lowqBasesT;
		}
		if(workerFailure!=null){
			errorState=true;
			throw new RuntimeException(getClass().getSimpleName()+" worker thread failed.", workerFailure);
		}
		t.stop("Time: ");
	}

	/**
	 * Builds endpoint edges, optionally filters/rebuilds, resolves repeats and simplifies bubbles.
	 * Graph reports precede optional path extraction; extracted sequence contigs become
	 * the final population. Mutates contigs, edges, ownership and aggregate counters.
	 * Failures do not restore earlier graph state or retract already written outputs.
	 */
	void processContigs(){
		if(resolveRepeats && processingMode!=contigMode){
			throw new RuntimeException("resolveRepeats requires mode=contig.");
		}
		if(simpleOmnitigs && processingMode!=contigMode){
			throw new RuntimeException("simpleOmnitigs requires mode=contig.");
		}
		if(graphCover && processingMode!=contigMode){
			throw new RuntimeException("graphCover requires mode=contig.");
		}
		if(lowDepthContigDiag && processingMode!=contigMode){
			throw new RuntimeException("lowDepthContigDiag requires mode=contig.");
		}
		if(resolveRepeats && crossKGraph()){
			throw new RuntimeException("resolveRepeats is not yet supported during cross-K bridging.");
		}
		if(simpleOmnitigs && crossKGraph()){
			throw new RuntimeException("simpleOmnitigs is not supported on an intermediate cross-K bridge graph.");
		}
		if(graphCover && crossKGraph()){
			throw new RuntimeException("graphCover is not supported on an intermediate cross-K bridge graph.");
		}
//		outstream.println("Initializing contigs.\n");
		Timer t=new Timer(outstream, true);
		outstream.println("Making contig graph.");
		initializeContigs(allContigs);
		runProcessContigThreads();
		outstream.println("Finished contig graph.");
		t.stop("Time: ");
		if(lowDepthContigDiag && !crossKGraph()){diagnoseLowDepthContigs("final");}
		if(graphClassificationRequested() && !crossKGraph()){
			t.start("Classifying pre-simplification contig graph.");
			final ContigGraphClassifier.Result classified=classifyGraphContigs("pre-simplification");
			t.stop("Time: ");
			if(removeGraphClassifiedContigs(classified)>0){
				clearContigEdges();
				t.start("Rebuilding filtered contig graph.");
				initializeContigs(allContigs);
				runProcessContigThreads();
				t.stop("Time: ");
			}
		}

		if(resolveRepeats){
			t.start();
			resolveReadThreadedRepeats();
			t.stop("Time: ");
		}

		if(popBubbles){
			t.start();
			for(int popped=1, i=0; popped>0 && i<bubblePasses; i++){
				popped=popBubbles(BubblePopper.debranch && (i==bubblePasses-1));
			}
			t.stop("Time: ");
		}
		if(graphClassificationRequested() && !crossKGraph()){
			t.start("Classifying final contig graph.");
			classifyGraphContigs("final");
			t.stop("Time: ");
		}

		if(outDot!=null){
			outstream.println("Writing contig graph.");
			ByteStreamWriter bsw=TadpoleDot.open(outDot, prettyDot, kbig);
			ByteBuilder bb=new ByteBuilder(1000);
			final double logLengthPerInch=TadpoleDot.logLengthPerInch(allContigs);
			for(Contig c : allContigs){
				TadpoleDot.node(c, contigIDOffset, kbig, prettyDot, false, logLengthPerInch, bb);
				if(c.leftEdges!=null){
					for(Edge e : c.leftEdges){
						bb.tab();
						TadpoleDot.edge(e, kbig, prettyDot, bb);
					}
				}
				if(c.rightEdges!=null){
					for(Edge e : c.rightEdges){
						bb.tab();
						TadpoleDot.edge(e, kbig, prettyDot, bb);
					}
				}
				bsw.print(bb);
				bb.clear();
			}
			bb.append("}\n");
			bsw.print(bb);
			errorState|=bsw.poisonAndWait();
		}
		if(outGfa!=null){writeGfa();}

		if(simpleOmnitigs || graphCover){
			t.start();
			final int before=allContigs.size();
			final SimpleOmnitigExtractor extractor=new SimpleOmnitigExtractor(allContigs, kbig, minContigLen);
			final ArrayList<Contig> extracted=(graphCover ? extractor.extractNonredundant() : extractor.extract());
			installExtractedContigs(extracted);
			outstream.println((graphCover ? "Graph path cover:            \t" : "Simple omnitigs:             \t")+
					before+" contigs, "+extractor.inputBases()+
					" bases -> "+allContigs.size()+" contigs, "+extractor.outputBases()+" bases.");
			if(graphCover){
				outstream.println("Path-cover joins:           \t"+extractor.selectedJoins()+" of "+
						extractor.pathCandidates()+" candidates; cycles rejected: "+extractor.pathCyclesRejected()+".");
				outstream.println("Sub-threshold joins skipped:\t"+extractor.smallOnlyJoinsDiscarded()+".");
				outstream.println("Copy-aware X centers:       \t"+extractor.xCentersDuplicated()+
						"; center copies emitted: "+extractor.xCopiesEmitted()+"; duplicated center bases: "+
						extractor.xCenterBasesDuplicated()+"; net X bases: "+extractor.xNetBases()+".");
			}else{
				outstream.println("Extended omnitig walks:     \t"+extractor.extendedWalks()+
						"; cycle contigs preserved: "+extractor.preservedCycleContigs()+
						"; cycle walks truncated: "+extractor.truncatedCycleWalks()+".");
			}
			outstream.println("Inexact graph arcs skipped:\t"+extractor.inexactEdges()+".");
			outstream.println("Nonreciprocal arcs skipped:\t"+extractor.nonreciprocalEdges()+".");
			t.stop("Time: ");
		}
	}

	/** Classifies live contigs on independent length, depth, and long-anchor topology axes. */
	private ContigGraphClassifier.Result classifyGraphContigs(final String stage){
		final ArrayList<Contig> live=new ArrayList<Contig>(allContigs.size());
		for(Contig c : allContigs){if(!c.used() && !c.associate()){live.add(c);}}
		final CoverageSummary depthSummary=coverageSummary(live, 0);
		final int kmerPeak=(live.isEmpty() ? 0 : calledMainDepthPeak());
		final float mainDepth=(kmerPeak>0 ? kmerPeak : depthSummary.positionMedian);
		if(!live.isEmpty() && mainDepth<=0){
			throw new IllegalStateException("Graph classification requires a positive main-depth estimate.");
		}
		final float lowCutoff=Tools.min(graphClassLowMaxCov, mainDepth*graphClassLowFraction);
		final float mediumCutoff=mainDepth*graphClassMediumFraction;
		final float highCutoff=mainDepth*graphClassHighFraction;
		final int graphLength=graphClassificationLength();
		final ContigGraphClassifier.Result result=new ContigGraphClassifier(allContigs, graphLength, kbig,
				lowCutoff, mediumCutoff, highCutoff).classify();
		outstream.println("Graph length classes ("+stage+"): short="+result.lengthCount[Contig.LENGTH_SHORT]+"/"+
				result.lengthBases[Contig.LENGTH_SHORT]+", long="+result.lengthCount[Contig.LENGTH_LONG]+"/"+
				result.lengthBases[Contig.LENGTH_LONG]+" (count/bases); minLong="+graphLength+".");
		outstream.println("Graph depth classes ("+stage+"): low="+result.depthCount[Contig.DEPTH_LOW]+"/"+
				result.depthBases[Contig.DEPTH_LOW]+", semilow="+result.depthCount[Contig.DEPTH_SEMILOW]+"/"+
				result.depthBases[Contig.DEPTH_SEMILOW]+", medium="+result.depthCount[Contig.DEPTH_MEDIUM]+"/"+
				result.depthBases[Contig.DEPTH_MEDIUM]+", high="+result.depthCount[Contig.DEPTH_HIGH]+"/"+
				result.depthBases[Contig.DEPTH_HIGH]+" (count/bases); boundaries="+Tools.format("%.2f", lowCutoff)+"/"+
				Tools.format("%.2f", mediumCutoff)+"/"+Tools.format("%.2f", highCutoff)+".");
		final ByteBuilder topology=new ByteBuilder(512);
		topology.append("Graph topology classes (").append(stage).append("): ");
		for(int i=0; i<8; i++){
			if(i>0){topology.append(", ");}
			topology.append(graphTopologyName(i)).append('=').append(result.topology[i].size()).append('/').append(result.topologyBases[i]);
			if(result.maxHop[i]>0){topology.append("@h").append(result.maxHop[i]);}
		}
		outstream.println(topology.append(" (count/bases)."));
		for(int depth=0; depth<4; depth++){printShortGraphCombinations(stage, depth, result);}
		lastGraphClassification=result;
		return result;
	}

	/** Prints short-contig counts and bases for one depth class across all topology categories. */
	private void printShortGraphCombinations(final String stage, final int depth,
			final ContigGraphClassifier.Result result){
		final ByteBuilder bb=new ByteBuilder(384);
		bb.append("Short graph combinations (").append(stage).append(", ").append(graphDepthName(depth)).append("): ");
		for(int topology=0; topology<8; topology++){
			if(topology>0){bb.append(", ");}
			bb.append(graphTopologyName(topology)).append('=').
					append(result.combinationCount[Contig.LENGTH_SHORT][depth][topology]).append('/').
					append(result.combinationBases[Contig.LENGTH_SHORT][depth][topology]);
		}
		outstream.println(bb.append(" (count/bases)."));
	}

	/** Removes selected graph classes after the first graph build and before simplification. */
	private int removeGraphClassifiedContigs(final ContigGraphClassifier.Result result){
		if(!graphTopologyEvictionRequested() && evictConnectedAbove<1 && sweepContigLen<1){return 0;}
		final IdentityHashMap<Contig, Boolean> remove=new IdentityHashMap<Contig, Boolean>();
		long bases=0;
		if(sweepContigLen>0){bases+=addDefaultGraphSweepEvictions(result, remove);}
		for(int topology=0; topology<=Contig.GRAPH_SELF_LOOP; topology++){
			if(evictGraphTopology(topology)){bases+=addGraphEvictions(result.topology[topology], remove);}
		}
		if(evictConnectedAbove>0){
			for(Contig c : result.topology[Contig.GRAPH_CONNECTED]){
				if(c.graphClassHop>evictConnectedAbove && graphEvictionEligible(c) && !remove.containsKey(c)){
					remove.put(c, Boolean.TRUE);
					bases+=c.length();
				}
			}
		}
		if(remove.isEmpty()){
			outstream.println("Graph-class contigs evicted: 0 contigs, 0 bases; cleanupMaxLen="+
					graphCleanupMaxLen()+", cleanupDepthClasses="+graphDepthMaskName(evictGraphDepthMask)+".");
			return 0;
		}
		final ArrayList<Contig> retained=new ArrayList<Contig>(allContigs.size()-remove.size());
		for(Contig c : allContigs){if(!remove.containsKey(c)){retained.add(c);}}
		allContigs=retained;
		outstream.println("Graph-class contigs evicted: "+remove.size()+" contigs, "+bases+
				" bases; retained="+allContigs.size()+", cleanupMaxLen="+graphCleanupMaxLen()+
				", cleanupDepthClasses="+graphDepthMaskName(evictGraphDepthMask)+".");
		return remove.size();
	}

	/** Adds eligible object identities to a removal set and returns newly selected bases. */
	private long addGraphEvictions(final ArrayList<Contig> source, final IdentityHashMap<Contig, Boolean> remove){
		long bases=0;
		for(Contig c : source){
			if(graphEvictionEligible(c) && !remove.containsKey(c)){
				remove.put(c, Boolean.TRUE);
				bases+=c.length();
			}
		}
		return bases;
	}

	/** Removes the benchmark-selected short-contig artifact classes before graph simplification. */
	private long addDefaultGraphSweepEvictions(final ContigGraphClassifier.Result result,
			final IdentityHashMap<Contig, Boolean> remove){
		long bases=0;
		bases+=addDefaultGraphSweepEvictions(result.topology[Contig.GRAPH_UNANCHORED], Contig.DEPTH_MEDIUM, remove);
		bases+=addDefaultGraphSweepEvictions(result.topology[Contig.GRAPH_TERMINAL], Contig.DEPTH_SEMILOW, remove);
		bases+=addDefaultGraphSweepEvictions(result.topology[Contig.GRAPH_BRANCHED_TERMINAL], Contig.DEPTH_SEMILOW, remove);
		return bases;
	}

	/** Adds previously unselected sweep candidates under one topology's depth ceiling. */
	private long addDefaultGraphSweepEvictions(final ArrayList<Contig> source, final int maxDepth,
			final IdentityHashMap<Contig, Boolean> remove){
		long bases=0;
		for(Contig c : source){
			if(defaultGraphSweepEligible(c, sweepContigLen, maxDepth) && !remove.containsKey(c)){
				remove.put(c, Boolean.TRUE);
				bases+=c.length();
			}
		}
		return bases;
	}

	/** Applies the configured cleanup length and depth mask to one classified contig. */
	private boolean graphEvictionEligible(final Contig c){
		return graphEvictionEligible(c, graphCleanupMaxLen(), evictGraphDepthMask);
	}

	/** Tests short length class, inclusive length ceiling and depth-mask membership. */
	public static boolean graphEvictionEligible(final Contig c, final int maxLen, final int depthMask){
		return c.graphLengthClass==Contig.LENGTH_SHORT && c.length()<=maxLen &&
				c.graphDepthClass>=0 && (depthMask&(1<<c.graphDepthClass))!=0;
	}

	/** True for one automatic sweep candidate under its topology-specific depth ceiling. */
	public static boolean defaultGraphSweepEligible(final Contig c, final int maxLen, final int maxDepth){
		return c.graphLengthClass==Contig.LENGTH_SHORT && c.length()<=maxLen &&
				c.graphDepthClass>=Contig.DEPTH_LOW && c.graphDepthClass<=maxDepth;
	}

	/** Whether any explicit topology-eviction flag or mask is enabled. */
	private boolean graphTopologyEvictionRequested(){
		return evictGraphTopologyMask!=0 || evictUnanchored || evictTerminal || evictBranchedTerminal || evictLoopback ||
				evictBranchedConnected || evictMultiConnected;
	}

	/** Combines an exact topology bit with its named eviction option. */
	private boolean evictGraphTopology(final int topology){
		if((evictGraphTopologyMask&(1<<topology))!=0){return true;}
		if(topology==Contig.GRAPH_UNANCHORED){return evictUnanchored;}
		if(topology==Contig.GRAPH_TERMINAL){return evictTerminal;}
		if(topology==Contig.GRAPH_BRANCHED_TERMINAL){return evictBranchedTerminal;}
		if(topology==Contig.GRAPH_LOOPBACK){return evictLoopback;}
		if(topology==Contig.GRAPH_BRANCHED_CONNECTED){return evictBranchedConnected;}
		if(topology==Contig.GRAPH_MULTI_CONNECTED){return evictMultiConnected;}
		return false;
	}

	/** Current inclusive cleanup ceiling; zero leaves no positive-length candidate eligible. */
	private int graphCleanupMaxLen(){
		return sweepContigLen;
	}

	/** Uses a positive sweep length as the long-anchor boundary, otherwise minContigLen. */
	private int graphClassificationLength(){
		return (sweepContigLen>0 ? sweepContigLen : minContigLen);
	}

	/** Reports short low-depth isolate contigs by endpoint topology without deleting sequence. */
	LowDepthDiagnostic diagnoseLowDepthContigs(final String stage){
		final LowDepthDiagnostic result=new LowDepthDiagnostic(stage);
		for(Contig c : allContigs){if(!c.used() && !c.associate()){result.live.add(c);}}
		final CoverageSummary depthSummary=coverageSummary(result.live, 0);
		final int kmerPeak=calledMainDepthPeak();
		final float mainDepth=(kmerPeak>0 ? kmerPeak : depthSummary.positionMedian);
		if(mainDepth<=0){
			outstream.println("Low-depth contig diagnostic ("+stage+"): skipped; no positive contig coverage.");
			lastLowDepthDiagnostic=result;
			return result;
		}
		final int maxLen=(lowDepthContigMaxLen>0 ? lowDepthContigMaxLen : Tools.max(500, 2*kbig));
		final float relativeCutoff=mainDepth*lowDepthContigFraction;
		final float depthCutoff=Tools.min(lowDepthContigMaxCov, relativeCutoff);
		final long[] counts=new long[4], bases=new long[4], lowTips=new long[4];
		long live=0, shortCount=0, absoluteLow=0, relativeLow=0, depthLow=0, topologyEligible=0;
		final Kmer kmer=new Kmer(kbig, hollow);
		for(Contig c : result.live){
			live++;
			final boolean shortEnough=c.length()<=maxLen;
			final boolean absolute=c.coverage<=lowDepthContigMaxCov;
			final boolean relative=c.coverage<=relativeCutoff;
			if(shortEnough){shortCount++;}
			if(absolute){absoluteLow++;}
			if(relative){relativeLow++;}
			if(absolute && relative){depthLow++;}
			final int topology=lowDepthTopology(c);
			if(topology>=0){topologyEligible++;}
			if(!shortEnough || !absolute || !relative || topology<0){continue;}
			result.candidates.add(c);
			counts[topology]++;
			bases[topology]+=c.length();
			if(c.length()>=kbig){
				final int leftDepth=Tools.max(0, bridgeCount(c.leftKmer(kmer)));
				final int rightDepth=Tools.max(0, bridgeCount(c.rightKmer(kmer)));
				if(leftDepth<=depthCutoff && rightDepth<=depthCutoff){lowTips[topology]++;}
			}
		}
		final long candidates=counts[0]+counts[1]+counts[2]+counts[3];
		final long candidateBases=bases[0]+bases[1]+bases[2]+bases[3];
		outstream.println("Low-depth contig diagnostic ("+stage+"): mainDepth="+Tools.format("%.2f", mainDepth)+
				", maxLen="+maxLen+", maxCov="+Tools.format("%.2f", depthCutoff)+" (absolute="+
				Tools.format("%.2f", lowDepthContigMaxCov)+", relative="+
				Tools.format("%.3f", lowDepthContigFraction)+").");
		outstream.println("Depth estimates ("+stage+"): positionMedian="+
				Tools.format("%.2f", depthSummary.positionMedian)+", readMedian="+
				Tools.format("%.2f", depthSummary.readMedian)+", positionRMS="+
				Tools.format("%.2f", depthSummary.positionRms)+", readMean="+
				Tools.format("%.2f", depthSummary.readMean)+", kmerPeak="+kmerPeak+".");
		outstream.println("Candidate filters ("+stage+"): live="+live+", short="+shortCount+", absoluteLow="+
				absoluteLow+", relativeLow="+relativeLow+", bothLow="+depthLow+
				", topologyEligible="+topologyEligible+" (mode="+lowDepthTopologyName(lowDepthContigTopology)+").");
		outstream.println("Low-depth candidates ("+stage+"): "+candidates+" contigs, "+candidateBases+" bases; "+
				"DD="+counts[0]+"/"+bases[0]+", DB="+counts[1]+"/"+bases[1]+
				", BB="+counts[2]+"/"+bases[2]+", other="+counts[3]+"/"+bases[3]+" (count/bases).");
		outstream.println("Candidates with two low terminal kmers ("+stage+"): DD="+lowTips[0]+", DB="+
				lowTips[1]+", BB="+lowTips[2]+", other="+lowTips[3]+".");
		lastLowDepthDiagnostic=result;
		return result;
	}

	/** Mutable diagnostic snapshot retaining live/candidate contig references, not sequence copies. */
	static final class LowDepthDiagnostic{
		LowDepthDiagnostic(final String stage_){stage=stage_;}
		final String stage;
		final ArrayList<Contig> live=new ArrayList<Contig>();
		final ArrayList<Contig> candidates=new ArrayList<Contig>();
	}

	/** Removes conservative short low-depth candidates before graph construction. */
	private void evictLowDepthContigs(final String stage){
		final LowDepthDiagnostic diagnostic=diagnoseLowDepthContigs(stage);
		if(diagnostic.candidates.isEmpty()){
			outstream.println("Low-depth contigs evicted ("+stage+"): 0 contigs, 0 bases.");
			return;
		}
		final IdentityHashMap<Contig, Boolean> remove=new IdentityHashMap<Contig, Boolean>(diagnostic.candidates.size()*2+1);
		long bases=0;
		for(Contig c : diagnostic.candidates){remove.put(c, Boolean.TRUE); bases+=c.length();}
		final ArrayList<Contig> retained=new ArrayList<Contig>(allContigs.size()-diagnostic.candidates.size());
		for(Contig c : allContigs){if(!remove.containsKey(c)){retained.add(c);}}
		allContigs=retained;
		outstream.println("Low-depth contigs evicted ("+stage+"): "+diagnostic.candidates.size()+
				" contigs, "+bases+" bases; retained="+allContigs.size()+".");
	}

	/** Returns a reporting category, or -1 when excluded by the selected topology policy. */
	private int lowDepthTopology(final Contig c){
		final boolean leftDead=c.leftCode==DEAD_END, rightDead=c.rightCode==DEAD_END;
		final boolean leftBack=c.leftCode==B_BRANCH, rightBack=c.rightCode==B_BRANCH;
		if(leftDead && rightDead){return 0;}
		if((leftDead && rightBack) || (rightDead && leftBack)){return 1;}
		if(leftBack && rightBack){return 2;}
		return lowDepthContigTopology==LOW_DEPTH_TOPOLOGY_NOT_LOOP
				&& c.leftCode!=LOOP && c.rightCode!=LOOP ? 3 : -1;
	}

	/** Lazily caches the called histogram peak; later table mutations do not invalidate this cache. */
	private int calledMainDepthPeak(){
		if(cachedMainDepthPeak!=Integer.MIN_VALUE){return cachedMainDepthPeak;}
		final long[] khist=tables().fillHistogram(histMax);
		return cachedMainDepthPeak=CallPeaks.mainPeak(khist, Tools.max(2, tables().filterMax()+2), histMax-1,
				kbig, true, 0.1);
	}

	/** Parses the diagnostic topology policy; null selects the conservative policy. */
	static int parseLowDepthTopology(final String s){
		if(s==null || s.equalsIgnoreCase("conservative") || s.equalsIgnoreCase("dddbbb")){
			return LOW_DEPTH_TOPOLOGY_CONSERVATIVE;
		}
		if(s.equalsIgnoreCase("notloop") || s.equalsIgnoreCase("nonloop")){
			return LOW_DEPTH_TOPOLOGY_NOT_LOOP;
		}
		throw new RuntimeException("lowDepthContigTopology must be conservative or notloop: "+s);
	}

	/** Parses depth names or all/none into a bitmask; null means low only. */
	static int parseGraphDepthMask(final String s){
		if(s==null || s.equalsIgnoreCase("low")){return 1<<Contig.DEPTH_LOW;}
		if(s.equalsIgnoreCase("all")){return 15;}
		if(s.equalsIgnoreCase("none") || s.equalsIgnoreCase("false")){return 0;}
		int mask=0;
		for(String term : s.split(",")){
			if(term.equalsIgnoreCase("low")){
				mask|=1<<Contig.DEPTH_LOW;
			}else if(term.equalsIgnoreCase("semilow") || term.equalsIgnoreCase("semi-low")){
				mask|=1<<Contig.DEPTH_SEMILOW;
			}else if(term.equalsIgnoreCase("medium") || term.equalsIgnoreCase("mid")){
				mask|=1<<Contig.DEPTH_MEDIUM;
			}else if(term.equalsIgnoreCase("high")){
				mask|=1<<Contig.DEPTH_HIGH;
			}else{
				throw new RuntimeException("Unknown graph depth class: "+term);
			}
		}
		return mask;
	}

	/** Parses topology groups into a mask; terminal and connected include their branched variants. */
	public static int parseGraphTopologyMask(final String s){
		if(s==null || s.equalsIgnoreCase("none") || s.equalsIgnoreCase("false")){return 0;}
		if(s.equalsIgnoreCase("all")){return 255;}
		int mask=0;
		for(String term : s.split(",")){
			term=term.toLowerCase().replace("_", "-");
			if(term.equals("unanchored")){
				mask|=1<<Contig.GRAPH_UNANCHORED;
			}else if(term.equals("terminal")){
				mask|=(1<<Contig.GRAPH_TERMINAL)|(1<<Contig.GRAPH_BRANCHED_TERMINAL);
			}else if(term.equals("branched-terminal")){
				mask|=1<<Contig.GRAPH_BRANCHED_TERMINAL;
			}else if(term.equals("loopback")){
				mask|=1<<Contig.GRAPH_LOOPBACK;
			}else if(term.equals("connected")){
				mask|=(1<<Contig.GRAPH_CONNECTED)|(1<<Contig.GRAPH_BRANCHED_CONNECTED)|
						(1<<Contig.GRAPH_MULTI_CONNECTED);
			}else if(term.equals("branched-connected")){
				mask|=1<<Contig.GRAPH_BRANCHED_CONNECTED;
			}else if(term.equals("multi-connected")){
				mask|=1<<Contig.GRAPH_MULTI_CONNECTED;
			}else if(term.equals("self-loop") || term.equals("selfloop")){
				mask|=1<<Contig.GRAPH_SELF_LOOP;
			}else{
				throw new RuntimeException("Unknown graph topology class: "+term);
			}
		}
		return mask;
	}

	/** Formats recognized depth bits in increasing category order; ignores bits outside the four classes. */
	static String graphDepthMaskName(final int mask){
		if(mask==0){return "none";}
		if(mask==15){return "all";}
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<4; i++){
			if((mask&(1<<i))==0){continue;}
			if(sb.length()>0){sb.append(',');}
			sb.append(graphDepthName(i));
		}
		return sb.toString();
	}

	/** Formats recognized topology bits in increasing category order. */
	static String graphTopologyMaskName(final int mask){
		if(mask==0){return "none";}
		if(mask==255){return "all";}
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<8; i++){
			if((mask&(1<<i))==0){continue;}
			if(sb.length()>0){sb.append(',');}
			sb.append(graphTopologyName(i));
		}
		return sb.toString();
	}

	/** Returns a depth label, or unclassified for an unknown value. */
	static String graphDepthName(final int depth){
		if(depth==Contig.DEPTH_LOW){return "low";}
		if(depth==Contig.DEPTH_SEMILOW){return "semilow";}
		if(depth==Contig.DEPTH_MEDIUM){return "medium";}
		if(depth==Contig.DEPTH_HIGH){return "high";}
		return "unclassified";
	}

	/** Returns a topology label, or unclassified for an unknown value. */
	static String graphTopologyName(final int topology){
		if(topology==Contig.GRAPH_UNANCHORED){return "unanchored";}
		if(topology==Contig.GRAPH_TERMINAL){return "terminal";}
		if(topology==Contig.GRAPH_BRANCHED_TERMINAL){return "branched-terminal";}
		if(topology==Contig.GRAPH_LOOPBACK){return "loopback";}
		if(topology==Contig.GRAPH_CONNECTED){return "connected";}
		if(topology==Contig.GRAPH_BRANCHED_CONNECTED){return "branched-connected";}
		if(topology==Contig.GRAPH_MULTI_CONNECTED){return "multi-connected";}
		if(topology==Contig.GRAPH_SELF_LOOP){return "self-loop";}
		return "unclassified";
	}

	/** Names the nonloop policy explicitly; all other values format as conservative. */
	static String lowDepthTopologyName(final int mode){
		return mode==LOW_DEPTH_TOPOLOGY_NOT_LOOP ? "notloop" : "conservative";
	}

	/** Summarizes positive contig coverage without reordering the supplied list.
	 * Position weight is max(1,length-K+1); read-evidence weight multiplies it by
	 * coverage. Weighted medians select the first value reaching half the total,
	 * without interpolation. No qualifying contigs leave zero-valued fields. */
	private CoverageSummary coverageSummary(final ArrayList<Contig> contigs, final int minLength){
		final CoverageSummary result=new CoverageSummary();
		final ArrayList<Contig> sorted=new ArrayList<Contig>(contigs.size());
		for(Contig c : contigs){
			if(c.coverage<=0 || c.length()<minLength){continue;}
			final long positions=Tools.max(1, c.length()-kbig+1);
			sorted.add(c);
			result.positionWeight+=positions;
			result.readWeight+=positions*c.coverage;
			result.squaredDepthSum+=positions*c.coverage*c.coverage;
		}
		if(result.positionWeight<1){return result;}
		Shared.sort(sorted, coverageComparator);
		final double positionTarget=result.positionWeight*0.5;
		final double readTarget=result.readWeight*0.5;
		long positionSum=0;
		double readSum=0;
		for(Contig c : sorted){
			final long positions=Tools.max(1, c.length()-kbig+1);
			positionSum+=positions;
			readSum+=positions*c.coverage;
			if(result.positionMedian<=0 && positionSum>=positionTarget){result.positionMedian=c.coverage;}
			if(result.readMedian<=0 && readSum>=readTarget){result.readMedian=c.coverage;}
		}
		result.positionRms=(float)Math.sqrt(result.squaredDepthSum/result.positionWeight);
		result.readMean=(float)(result.squaredDepthSum/result.readWeight);
		return result;
	}

	/** Mutable weighted-coverage result; read weights are inferred from coverage, not distinct molecules. */
	static final class CoverageSummary{
		float positionMedian, readMedian, positionRms, readMean;
		long positionWeight;
		double readWeight, squaredDepthSum;
	}

	/** Writes current contigs and directed edges as GFA1.0, accumulating writer-close errors.
	 * Sequence emission filters and later path extraction do not filter this graph report. */
	private void writeGfa(){
		outstream.println("Writing GFA contig graph.");
		FileFormat ff=FileFormat.testOutput(outGfa, FileFormat.GFA, null, true, overwrite, append, false);
		ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		ByteBuilder bb=new ByteBuilder(1000);
		bb.append("H\tVN:Z:1.0\tTS:Z:BBTools-Tadpole\tKS:i:").append(kbig).nl();
		for(Contig c : allContigs){
			final int id=c.id+contigIDOffset;
			bb.append("S\tcontig_").append(id).tab().append(c.bases);
			bb.append("\tLN:i:").append(c.length());
			bb.append("\tDP:f:").append(c.coverage, 1);
			bb.append("\tTL:Z:").append(codeStrings[c.leftCode]);
			bb.append("\tTR:Z:").append(codeStrings[c.rightCode]);
			if(c.graphClass>=0){bb.append("\tCL:Z:"); c.appendGraphClass(bb);}
			bb.nl();
			if(c.leftEdges!=null){
				for(Edge e : c.leftEdges){appendGfaLink(e, bb);}
			}
			if(c.rightEdges!=null){
				for(Edge e : c.rightEdges){appendGfaLink(e, bb);}
			}
			bsw.print(bb);
			bb.clear();
		}
		errorState|=bsw.poisonAndWait();
	}

	/** Sets deferred GFA output for multi-k final-graph processing. */
	void setGfaOutput(final String fname){outGfa=fname;}

	/** Appends one oriented graph edge as a GFA link with unspecified overlap. */
	private void appendGfaLink(final Edge e, final ByteBuilder bb){
		bb.append("L\tcontig_").append(e.origin+contigIDOffset).tab();
		bb.append(e.sourceRight() ? '+' : '-').append("\tcontig_").append(e.destination+contigIDOffset).tab();
		bb.append(e.destRight() ? '-' : '+').append("\t*");
		bb.append("\tEC:i:").append(e.depth).append("\tEL:i:").append(e.length).nl();
	}

	/** Replaces graph contigs with terminal sequence outputs and refreshes assembly statistics. */
	private void installExtractedContigs(final ArrayList<Contig> extracted){
		Shared.sort(extracted, ContigLengthComparator.comparator);
		basesBuilt=contigsBuilt=longestContig=0;
		for(int i=0; i<extracted.size(); i++){
			final Contig c=extracted.get(i);
			c.id=i;
			if(c.length()>=minContigLen){
				basesBuilt+=c.length();
				contigsBuilt++;
				longestContig=Tools.max(longestContig, c.length());
			}
		}
		allContigs=extracted;
	}

	/** Collects exact read traversals through closed 2-by-2 repeats, then resolves only unique pairings. */
	private void resolveReadThreadedRepeats(){
		HashMap<Integer, ArrayList<Edge>> destMap=destToEdgeMap();
		final ReadThreadedXResolver resolver=new ReadThreadedXResolver(allContigs, destMap, kbig,
				repeatMinSupport, repeatMaxNoise);
		final int candidates=resolver.findCandidates();
		outstream.println("Closed X-repeat candidates:  \t"+candidates);
		if(candidates<1){return;}

		final ConcurrentReadInputStream[] crisa=makeCrisArray(in1, in2);
		final ArrayList<RepeatEvidenceThread> threads=new ArrayList<RepeatEvidenceThread>(THREADS);
		for(int i=0; i<THREADS; i++){
			RepeatEvidenceThread thread=new RepeatEvidenceThread(crisa, resolver);
			threads.add(thread);
			thread.start();
		}
		Throwable failure=null;
		for(RepeatEvidenceThread thread : threads){
			while(thread.getState()!=Thread.State.TERMINATED){
				try{thread.join();}
				catch(InterruptedException e){Thread.currentThread().interrupt(); throw new RuntimeException(e);}
			}
			if(failure==null && thread.failure!=null){failure=thread.failure;}
		}
		for(ConcurrentReadInputStream cris : crisa){errorState|=ReadWrite.closeStreams(cris);}
		if(failure!=null){errorState=true; throw new RuntimeException("Repeat-evidence thread failed.", failure);}
		outstream.println("X traversal observations:  \t"+resolver.observations());
		outstream.println("X candidates with evidence:\t"+resolver.candidatesWithEvidence());
		outstream.println("Uniquely paired X repeats: \t"+resolver.resolvableCandidates());

		final int resolved=resolver.resolveSupported();
		readThreadedRepeatsResolved+=resolved;
		if(resolved>0){compactGraph();}
		outstream.println("Read-threaded X repeats:   \t"+resolved);
	}

	/** Removes retired graph nodes and renumbers every surviving edge consistently. */
	private void compactGraph(){
		final ArrayList<Contig> live=new ArrayList<Contig>(allContigs.size());
		basesBuilt=contigsBuilt=longestContig=0;
		for(Contig c : allContigs){
			if(!c.used() && !c.associate()){
				live.add(c);
				final int len=c.length();
				if(len>=minContigLen){
					basesBuilt+=len;
					contigsBuilt++;
					longestContig=Tools.max(longestContig, len);
				}
			}
		}
		Shared.sort(live, ContigLengthComparator.comparator);
		final HashMap<Integer, ArrayList<Edge>> destMap=destToEdgeMap();
		final ArrayList<ArrayList<Edge>> inbound=new ArrayList<ArrayList<Edge>>(live.size());
		for(Contig c : live){inbound.add(destMap.get(c.id));}
		for(int i=0; i<live.size(); i++){
			final Contig c=live.get(i);
			c.renumber(i, inbound.get(i));
		}
		allContigs.clear();
		allContigs.addAll(live);
		assert(!BubblePopper.validateGraph || validateContigGraph());
	}

	/** Observes contig-owner paths for one read, collapsing consecutive repeats and splitting at undefined bases.
	 * Implementations reuse scratch and may skip invalid owners; seen belongs to the read pair. */
	abstract void fillOwnerPath(byte[] bases, IntList path, LongList seen, ReadThreadedXResolver resolver);
	/** Whether ownership describes a cross-K bridge graph rather than ordinary assembly ends. */
	abstract boolean crossKGraph();

	/** Reads shared input streams with private path scratch and captures failures for the coordinator. */
	private final class RepeatEvidenceThread extends Thread{
		/** Borrows stream/resolver references; startup and closure remain coordinated outside this constructor. */
		RepeatEvidenceThread(ConcurrentReadInputStream[] crisa_, ReadThreadedXResolver resolver_){
			crisa=crisa_;
			resolver=resolver_;
		}

		/** Starts each stream once under its array monitor, then captures any processing failure. */
		@Override
		public void run(){
			try{
				initializeThreadLocals();
				for(ConcurrentReadInputStream cris : crisa){
					synchronized(crisa){if(!cris.started()){cris.start();}}
					process(cris);
				}
			}catch(Throwable t){failure=t;}
		}

		/** Observes both mates with a shared per-pair seen list; returns input batches on the normal path. */
		private void process(ConcurrentReadInputStream cris){
			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln==null ? null : ln.list);
			while(ln!=null && reads!=null && !reads.isEmpty()){
				for(Read r1 : reads){
					seen.clear();
					fillOwnerPath(r1.bases, path, seen, resolver);
					if(r1.mate!=null){fillOwnerPath(r1.mate.bases, path, seen, resolver);}
				}
				cris.returnList(ln);
				ln=cris.nextList();
				reads=(ln==null ? null : ln.list);
			}
			cris.returnList(ln);
		}

		/** Shared borrowed streams, started once and closed by the coordinator. */
		final ConcurrentReadInputStream[] crisa;
		/** Shared evidence collector. */
		final ReadThreadedXResolver resolver;
		/** Worker-local owner path. */
		final IntList path=new IntList();
		/** Worker-local observations deduplicated across both mates of one pair. */
		final LongList seen=new LongList(4);
		/** Captured worker failure inspected after join. */
		volatile Throwable failure;
	}

	/**
	 * Creates mapping from destination contig IDs to incoming edges.
	 * Builds lookup table for all edges pointing to each contig, enabling
	 * efficient edge updates during bubble popping and graph modifications.
	 * @return Map from destination contig ID to list of incoming edges
	 */
	HashMap<Integer, ArrayList<Edge>> destToEdgeMap(){
		HashMap<Integer, ArrayList<Edge>> destToEdgeMap=new HashMap<Integer, ArrayList<Edge>>();
		for(Contig c : allContigs){
			if(!c.used() && !c.associate()){
				if(c.leftEdges!=null){
					for(Edge e : c.leftEdges){
						Integer d=e.destination;
						ArrayList<Edge> list=destToEdgeMap.get(d);
						if(list==null){
							list=new ArrayList<Edge>(2);
							destToEdgeMap.put(d, list);
						}
						list.add(e);
					}
				}
				if(c.rightEdges!=null){
					for(Edge e : c.rightEdges){
						Integer d=e.destination;
						ArrayList<Edge> list=destToEdgeMap.get(d);
						if(list==null){
							list=new ArrayList<Edge>(2);
							destToEdgeMap.put(d, list);
						}
						list.add(e);
					}
				}
			}
		}
		return destToEdgeMap;
	}

	/**
	 * Removes bubble structures from contig graph to improve assembly contiguity.
	 * Uses BubblePopper to identify and collapse alternative paths between shared
	 * endpoints, with optional debranching to remove short dead-end branches.
	 * Updates assembly statistics and renumbers contigs after modifications.
	 *
	 * @param debranch Whether to remove short dead-end branches
	 * @return Number of bubbles successfully popped
	 */
	int popBubbles(boolean debranch){
		if(!BubblePopper.crossKMerge || verbose){
			outstream.println("Popping bubbles; contigs="+allContigs.size());
		}
		HashMap<Integer, ArrayList<Edge>> destToEdgeMap=destToEdgeMap();

		int bubblesPoppedThisPass=0;
		BubblePopper bp=new BubblePopper(allContigs, destToEdgeMap, kbig, this::isError);

		if(debranch){
			for(Contig c : allContigs){
				bp.debranch(c);
			}
		}

		for(Contig c : allContigs){
			if(!c.used() && (BubblePopper.crossKMerge ? c.leftEdgeCount()>0 || c.rightEdgeCount()>0 :
					c.leftForwardBranch() || c.rightForwardBranch())){
				bubblesPoppedThisPass+=bp.expand(c);
			}
		}
		if(BubblePopper.crossKMerge && verbose){
			outstream.println("Cross-k merge evaluations: "+bp.crossKMergeEvaluations+
					", merged="+bp.crossKMerged+", sourceShape="+bp.crossKRejectedSourceShape+
					", usedOrSelf="+bp.crossKRejectedUsedOrSelf+", depth="+bp.crossKRejectedDepth+
					", destLoop="+bp.crossKRejectedDestLoop+", reciprocal="+bp.crossKRejectedReciprocal+
					", sourceInbound="+bp.crossKRejectedSourceInbound+
					", destInbound="+bp.crossKRejectedDestInbound+".");
		}

		ArrayList<Contig> temp=new ArrayList<Contig>(allContigs.size());

		basesBuilt=0;
		contigsBuilt=0;
		longestContig=0;

		for(Contig c : allContigs){
			if(c.used()){
				assert(!BubblePopper.validateGraph || bp.validate(c));
				//Potentially do something about inbound edges...  there shouldn't be any, though.
			}else{
				bp.removeDeadEdges(c);//Should not be necessary but found cases where it is.

				assert(!BubblePopper.validateGraph || bp.validate(c));
				temp.add(c);
				final int len=c.length();
				if(len>=minContigLen){
					basesBuilt+=len;
					contigsBuilt++;
					longestContig=Tools.max(len, longestContig);
				}
			}
		}
		Shared.sort(temp, ContigLengthComparator.comparator);

		int newID=0;
		destToEdgeMap=destToEdgeMap();
		final ArrayList<ArrayList<Edge>> inbound=new ArrayList<ArrayList<Edge>>(temp.size());
		for(Contig c : temp){inbound.add(destToEdgeMap.get(c.id));}
		for(Contig c : temp){
			//[assemble/Tadpole#001 FIXED 2026-08-27] Cache inbound lists before renumbering:
			//an old-ID/new-ID collision can otherwise make a later lookup return the wrong node's edges.
			c.renumber(newID, inbound.get(newID));
			newID++;
		}

		allContigs.clear();
		allContigs.addAll(temp);
		assert(!BubblePopper.validateGraph || validateContigGraph());

//		for(Contig c : temp){
//			if(!c.used && c.length()>minContigLen){
//
//				allContigs.add(c);
//
//				int len=c.length();
//				basesBuilt+=len;
//				contigsBuilt++;
//				longestContig=Tools.max(len, longestContig);
//			}
//		}
		bubblesPopped+=bubblesPoppedThisPass;

		outstream.println("Popped "+bubblesPoppedThisPass+" bubbles"+(bp.debranch ? "; removed "+bp.branchesRemoved+" branches." : "."));
		return bubblesPoppedThisPass;
	}

	/** Assertion-only full graph consistency check after contig renumbering. */
	private boolean validateContigGraph(){
		HashMap<Integer, ArrayList<Edge>> map=destToEdgeMap();
		BubblePopper checker=new BubblePopper(allContigs, map, kbig);
		for(int i=0; i<allContigs.size(); i++){
			Contig c=allContigs.get(i);
			assert(c.id==i) : c.id+", "+i;
			assert(checker.validate(c));
		}
		return true;
	}

	/**
	 * Executes parallel contig processing threads for connectivity analysis.
	 * Creates worker threads to analyze contig connections and edge relationships,
	 * aggregating edge creation statistics across all threads. After successful startup,
	 * joins all workers before reporting a captured failure; partial counters and graph
	 * mutations are retained. Interrupted joins are logged and retried.
	 */
	void runProcessContigThreads(){
		/* Create ProcessThreads */
		AtomicInteger next=new AtomicInteger(0);
		ArrayList<AbstractProcessContigThread> alpt=new ArrayList<AbstractProcessContigThread>(THREADS);
		for(int i=0; i<THREADS; i++){alpt.add(makeProcessContigThread(allContigs, next));}
		for(AbstractProcessContigThread pt : alpt){pt.start();}

		/* Wait for threads to die, and gather statistics */
		Throwable workerFailure=null;
		long graphEndsRefreshed=0, graphEndCodesChanged=0, edgesMadePass=0;
		long endpointSeedsUnique=0, endpointSeedsMissing=0, endpointSeedsAmbiguous=0;
		long traversalAttempts=0, localHairsIgnored=0, localBubblesIgnored=0;
		long[] endCodeCounts=new long[MAX_CODE], exitCounts=new long[MAX_CODE];
		long[] uniqueEndCodeCounts=new long[MAX_CODE], missingEndCodeCounts=new long[MAX_CODE];
		long[] ambiguousEndCodeCounts=new long[MAX_CODE];
		for(AbstractProcessContigThread pt : alpt){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					pt.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
			if(workerFailure==null && pt.failure!=null){workerFailure=pt.failure;}
			edgesMade+=pt.edgesMadeT;
			edgesMadePass+=pt.edgesMadeT;
			graphEndsRefreshed+=pt.graphEndsRefreshedT;
			graphEndCodesChanged+=pt.graphEndCodesChangedT;
			endpointSeedsUnique+=pt.endpointSeedsUniqueT;
			endpointSeedsMissing+=pt.endpointSeedsMissingT;
			endpointSeedsAmbiguous+=pt.endpointSeedsAmbiguousT;
			traversalAttempts+=pt.traversalAttemptsT;
			localHairsIgnored+=pt.localHairsIgnoredT;
			localBubblesIgnored+=pt.localBubblesIgnoredT;
			for(int i=0; i<MAX_CODE; i++){
				endCodeCounts[i]+=pt.graphEndCodeCountsT[i];
				uniqueEndCodeCounts[i]+=pt.uniqueEndCodeCountsT[i];
				missingEndCodeCounts[i]+=pt.missingEndCodeCountsT[i];
				ambiguousEndCodeCounts[i]+=pt.ambiguousEndCodeCountsT[i];
				exitCounts[i]+=pt.exitCountsT[i];
			}
		}
		if(workerFailure!=null){
			errorState=true;
			throw new RuntimeException(getClass().getSimpleName()+" graph worker thread failed.", workerFailure);
		}
		if(refreshGraphEndpoints && verbose){
			outstream.println("Graph-k endpoints refreshed: "+graphEndsRefreshed+
					"; classifications changed: "+graphEndCodesChanged+".");
			StringBuilder sb=new StringBuilder("Graph-k endpoint topology:");
			for(int i=0; i<endCodeCounts.length; i++){
				if(endCodeCounts[i]>0){sb.append(' ').append(codeStrings[i]).append('=').append(endCodeCounts[i]);}
			}
			outstream.println(sb);
			printGraphEndTopology("unique", uniqueEndCodeCounts);
			printGraphEndTopology("ambiguous", ambiguousEndCodeCounts);
			printGraphEndTopology("missing", missingEndCodeCounts);
		}
		if((crossKGraph() || refreshGraphEndpoints) && verbose){
			final String prefix=(crossKGraph() ? "Cross-k" : "Graph-k");
			outstream.println(prefix+" endpoint seeds: unique="+endpointSeedsUnique+
					", missing="+endpointSeedsMissing+", ambiguous="+endpointSeedsAmbiguous+
					"; traversals="+traversalAttempts+", edges="+edgesMadePass+".");
			StringBuilder sb=new StringBuilder(prefix+" traversal exits:");
			for(int i=0; i<exitCounts.length; i++){
				if(exitCounts[i]>0){sb.append(' ').append(codeStrings[i]).append('=').append(exitCounts[i]);}
			}
			outstream.println(sb);
		}
		if(localHairsIgnored+localBubblesIgnored>0){
			outstream.println("Compact wash branches ignored: hairs="+localHairsIgnored+
					", bubbles="+localBubblesIgnored+".");
		}
	}

	/** Prints endpoint classifications for one terminal-owner category. */
	private void printGraphEndTopology(final String category, final long[] counts){
		StringBuilder sb=new StringBuilder("Graph-k ").append(category).append(" topology:");
		for(int i=0; i<counts.length; i++){
			if(counts[i]>0){sb.append(' ').append(codeStrings[i]).append('=').append(counts[i]);}
		}
		outstream.println(sb);
	}

	/**
	 * Initializes contig connectivity data structures for graph processing.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 * @param contigs List of assembled contigs to initialize
	 */
	public abstract void initializeContigs(ArrayList<Contig> contigs);

	/**
	 * Factory method creating build threads for contig construction.
	 * Returns thread implementation appropriate for k-mer table type.
	 *
	 * @param i Thread identifier
	 * @param mode Processing mode
	 * @param crisa Array of input streams for parallel processing
	 * @return Build thread implementation
	 */
	abstract AbstractBuildThread makeBuildThread(int i, int mode, ConcurrentReadInputStream[] crisa);

	/**
	 * Factory method creating threads for contig processing operations.
	 * Returns thread implementation appropriate for k-mer table type.
	 *
	 * @param contigs List of contigs to process
	 * @param next Atomic counter for work distribution
	 * @return Process thread implementation
	 */
	public abstract AbstractProcessContigThread makeProcessContigThread(ArrayList<Contig> contigs, AtomicInteger next);

	/**
	 * Creates shared read/output streams, runs read workers and merges their counters.
	 * Workers exit the VM on unrecoverable processing failures; ordinary completion
	 * joins them and closes all streams, accumulating close errors in errorState.
	 * This method does not provide cleanup after every possible startup exception.
	 */
	private final void extendReads(){

		/* Create read input stream */
		final ConcurrentReadInputStream[] crisa=makeCrisArray(in1, in2);

		/* Create read input stream */
		final ConcurrentReadOutputStream[] rosa=makeCrosArray(out1, out2);

		/* Create read input stream */
		final ConcurrentReadOutputStream[] rosda=makeCrosArray(outd1, outd2);

		/* Create ProcessThreads */
		ArrayList<ExtendThread> alpt=new ArrayList<ExtendThread>(THREADS);
		for(int i=0; i<THREADS; i++){alpt.add(new ExtendThread(i, crisa, rosa, rosda));}
		for(ExtendThread pt : alpt){pt.start();}

		/* Wait for threads to die, and gather statistics */
		for(ExtendThread pt : alpt){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					pt.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}

			readsIn+=pt.readsInT;
			basesIn+=pt.basesInT;
			lowqReads+=pt.lowqReadsT;
			lowqBases+=pt.lowqBasesT;
			readsExtended+=pt.readsExtendedT;
			basesExtended+=pt.basesExtendedT;
			hpReadsChanged+=pt.hpReadsChangedT;
			hpProposals+=pt.hpProposalsT;
			hpLookups+=pt.hpLookupsT;
			hpFallbackReads+=pt.hpFallbackReadsT;
			hpIsolatedReads+=pt.hpIsolatedReadsT;
			hpIsolatedEdits+=pt.hpIsolatedEditsT;
			hpCompetingVetoed+=pt.hpCompetingVetoedT;
			hpDeletionVetoed+=pt.hpDeletionVetoedT;
			hpWithheld+=pt.hpWithheldT;
			hpInserted+=pt.hpInsertedT;
			hpDeleted+=pt.hpDeletedT;
			localEditReadsChanged+=pt.localEditReadsChangedT;
			localEditSubstitutions+=pt.localEditSubstitutionsT;
			localEditInsertions+=pt.localEditInsertionsT;
			localEditDeletions+=pt.localEditDeletionsT;
			localEditCapHits+=pt.localEditCapHitsT;
			localEditPairQueries+=pt.localEditPairQueriesT;
			localEditInitialSkipped+=pt.localEditInitialSkippedT; localEditRolledBack+=pt.localEditRolledBackT;
			localEditNeuralEvaluations+=pt.localEditNeuralEvaluationsT;
			localEditNeuralAccepted+=pt.localEditNeuralAcceptedT;
			localEditNeuralRejected+=pt.localEditNeuralRejectedT;
			localEditRegions+=pt.localEditRegionsT; localEditEdges+=pt.localEditEdgesT; localEditSizes+=pt.localEditSizesT;
			localEditBoundaries+=pt.localEditBoundariesT; localEditFinalRejected+=pt.localEditFinalRejectedT;
			readsCorrected+=pt.readsCorrectedT;
			basesCorrectedPincer+=pt.basesCorrectedPincerT;
			basesCorrectedTail+=pt.basesCorrectedTailT;
			basesCorrectedReassemble+=pt.basesCorrectedReassembleT;
			basesCorrectedSubstitute+=pt.basesCorrectedSubstituteT;
			readsFullyCorrected+=pt.readsFullyCorrectedT;
			rollbacks+=pt.rollbacksT;
			rollbackSubstitute+=pt.rollbackSubstituteT;
			rollbackTrigger1+=pt.rollbackTrigger1T;
			rollbackTrigger2+=pt.rollbackTrigger2T;
			for(int rbi=0; rbi<rollbackCorrectedHist.length; rbi++){rollbackCorrectedHist[rbi]+=pt.rollbackCorrectedHistT[rbi];}
			readsDetected+=pt.readsDetectedT;
			basesDetected+=pt.basesDetectedT;
			readsMarked+=pt.readsMarkedT;
			basesMarked+=pt.basesMarkedT;
			markExactK+=pt.markExactKT;
			markExactKMinus1+=pt.markExactKMinus1T;
			markEdgeRuns+=pt.markEdgeRunsT;
			markSkippedEnd+=pt.markSkippedEndT;
			markSkippedMerged+=pt.markSkippedMergedT;
			readsDiscarded+=pt.readsDiscardedT;
			basesDiscarded+=pt.basesDiscardedT;

			readsMerged+=pt.readsMergedT;
			readsCorrectedEcco+=pt.readsCorrectedEccoT;
			basesCorrectedEcco+=pt.basesCorrectedEccoT;
		}

		/* Shut down I/O streams; capture error status */
		for(ConcurrentReadInputStream cris : crisa){
			errorState|=ReadWrite.closeStreams(cris);
		}
		/* Shut down I/O streams; capture error status */
		if(rosa!=null){
			for(ConcurrentReadOutputStream ros : rosa){
				errorState|=ReadWrite.closeStream(ros);
			}
		}
		if(rosda!=null){
			for(ConcurrentReadOutputStream ros : rosda){
				errorState|=ReadWrite.closeStream(ros);
			}
		}
	}

	/**
	 * Creates array of concurrent read input streams from file lists.
	 * Supports both single-end and paired-end read files with automatic
	 * format detection and thread-safe access configuration.
	 *
	 * @param list1 Primary read files
	 * @param list2 Mate pair read files (may be empty)
	 * @return Unstarted local streams in the normal non-MPI path, one per primary path;
	 * surplus mate paths are unused. Legacy MPI startup follows the reader factory
	 */
	private final ConcurrentReadInputStream[] makeCrisArray(ArrayList<String> list1, ArrayList<String> list2){
		final ConcurrentReadInputStream[] array;

		array=new ConcurrentReadInputStream[list1.size()];
		for(int i=0; i<list1.size(); i++){
			String a=list1.get(i);
			String b=(list2.size()>i ? list2.get(i): null);
			if(verbose){outstream.println("Creating cris for "+a);}

			final ConcurrentReadInputStream cris;
			{
				FileFormat ff1=FileFormat.testInput(a, FileFormat.FASTA, null, true, true);
				FileFormat ff2=(b==null ? null : FileFormat.testInput(b, FileFormat.FASTA, null, true, true));
				cris=ConcurrentReadInputStream.getReadInputStream(maxReads, false, ff1, ff2);
			}
			array[i]=cris;
		}
		return array;
	}

	/**
	 * Creates array of concurrent read output streams for parallel writing.
	 * Configures unstarted streams using current static ordering/overwrite/append
	 * settings. Output count follows the primary list; surplus mate paths are unused.
	 *
	 * @param list1 Primary output files
	 * @param list2 Mate pair output files (may be empty)
	 * @return Array of configured output streams
	 */
	private final static ConcurrentReadOutputStream[] makeCrosArray(ArrayList<String> list1, ArrayList<String> list2){
		final ConcurrentReadOutputStream[] array;

		array=new ConcurrentReadOutputStream[list1.size()];
		for(int i=0; i<list1.size(); i++){
			String a=list1.get(i);
			String b=(list2.size()>i ? list2.get(i): null);
			if(verbose){outstream.println("Creating cris for "+a);}

			final ConcurrentReadOutputStream cris;
			{
				final int buff=(!ordered ? 12 : Tools.max(32, 2*Shared.threads()));
				FileFormat ff1=FileFormat.testOutput(a, FileFormat.FASTQ, null, true, overwrite, append, ordered);
				FileFormat ff2=(b==null ? null : FileFormat.testOutput(b, FileFormat.FASTQ, null, true, overwrite, append, ordered));
//				assert(false) : list1+", "+list2;
				cris=ConcurrentReadOutputStream.getStream(ff1, ff2, null, null, buff, null, false);
			}
			array[i]=cris;
		}
		return array;
	}

	/** Heuristic merge-border depth check, not proof that a merged read is nonchimeric.
	 * Returns true without checking when the merged sequence is too short for the
	 * configured border windows. Reuses/clears the bitset and count list and mutates Kmer scratch. */
	public boolean mergeOK(Read merged, final int len1, final int len2, final BitSet bs, final IntList countList, final Kmer kmer,
			final int width, final int thresh, final long mult){
		final int len=merged.length();
		final int overlap=Tools.min(len, len1+len2-len);
		final byte[] bases=merged.bases;
		if(len<len1+width+1 || len<len2+width+1 || len<kbig+width){return true;}
//		int valid=corrector.fillKmers(bases, kmers);
		final int a=len-len2-1; //Base to left of first boundary
		final int b=a+1; //Base to right of first boundary
		final int c=len1-1;
		final int d=c+1;

		final int ak=a-kbig+1; //kmer to left of first boundary
		final int bk=b; //kmer to right of first boundary
		final int ck=c-kbig+1; //kmer to left of second boundary
		final int dk=d; //kmer to right of second boundary

		bs.clear();
		if(ak-width>=0 && ak+width<len){bs.set(ak-width, ak+width+1);} //probably from ak-width+1
		if(bk-width>=0 && ck+width<len){bs.set(bk-width, bk+width+1);} //Technically to bk+width
		if(ck-width>=0 && bk+width<len){bs.set(ck-width, ck+width+1);}
		if(dk-width>=0 && dk+width<len){bs.set(dk-width, dk+width+1);}
		tables().fillSpecificCounts(bases, countList, bs, kmer);

		if(ak-width>=0 && ak+width<len){
			int min=countList.get(ak);
			for(int i=ak-width+1; i<ak; i++){min=Tools.min(min, countList.get(i));}
			int min2=countList.get(ak+1);
			for(int i=ak+2; i<=ak+width; i++){min2=Tools.min(min2, countList.get(i));}
			assert(min>=0 && min2>=0);
			if(min>=thresh && min2<=1){return false;}
			if(min2>0 && min>min2*mult){return false;}
		}
		if(ck-width>=0 && ck+width<len){
//			if(dk>=len || countList.get(dk)>1){//Skip this operation if there is an error to the left
				int min=countList.get(ck);
				for(int i=ck-width+1; i<ck; i++){min=Tools.min(min, countList.get(i));}
				int min2=countList.get(ck+1);
				for(int i=ck+2; i<=ck+width; i++){min2=Tools.min(min2, countList.get(i));}
				assert(min>=0 && min2>=0);
				if(min>=thresh && min2<=1){return false;}
				if(min2>0 && min>min2*mult){return false;}
//			}
		}

		if(bk-width>=0 && bk+width<len){
//			if(ak<0 || countList.get(ak)>1){//Skip this operation if there is an error to the right
				int min=countList.get(bk);
				for(int i=bk+1; i<=bk+width; i++){min=Tools.min(min, countList.get(i));}
				int min2=countList.get(bk-1);
				for(int i=bk-width; i<bk-1; i++){min2=Tools.min(min2, countList.get(i));}
				assert(min>=0 && min2>=0);
				if(min>=thresh && min2<=1){return false;}
				if(min2>0 && min>min2*mult){return false;}
//			}
		}
		if(dk-width>=0 && dk+width<len){
			int min=countList.get(dk);
			for(int i=dk+1; i<=dk+width; i++){min=Tools.min(min, countList.get(i));}
			int min2=countList.get(dk-1);
			for(int i=dk-width; i<dk-1; i++){min2=Tools.min(min2, countList.get(i));}
			assert(min>=0 && min2>=0);
			if(min>=thresh && min2<=1){return false;}
			if(min2>0 && min>min2*mult){return false;}
		}
		return true;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/*--------------------------------------------------------------*/
	/*----------------         ExtendThread         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Processes borrowed read batches for correction, filtering and extension.
	 * Owns scratch/counters and optional correction engines; shared streams start
	 * once under their array monitors. Any uncaught processing failure halts the VM.
	 */
	private final class ExtendThread extends Thread{

		/**
		 * Retains borrowed stream arrays and allocates worker-local scratch.
		 * @param id_ Worker identifier retained for diagnostics
		 * @param crisa_ Read input stream array
		 * @param rosa_ Processed-read output streams, possibly absent for an input
		 * @param rosda_ Discard output streams, possibly absent for an input
		 */
		public ExtendThread(int id_, ConcurrentReadInputStream[] crisa_, ConcurrentReadOutputStream[] rosa_, ConcurrentReadOutputStream[] rosda_){
			tid=id_;
			crisa=crisa_;
			rosa=rosa_;
			rosda=rosda_;
			leftCounts=extendThroughLeftJunctions ? null : KillSwitch.allocInt1D(4);
		}

		/** Aborts on failure in every mode; the coordinator must not accept partial work or wait for abandoned output. */
		@Override
		public void run(){
			try{runInner();}
			catch(Throwable failure){
				failure.printStackTrace(outstream);
				KillSwitch.kill(hollowBranchStop || hollowBranchRollback || hollowRescue ? "Experimental Hollow extension worker failed; incomplete outputs must not be used."
					: hpIndel ? "Experimental homopolymer worker failed; incomplete outputs must not be used."
					: localEdit ? "Experimental fixindels worker failed; incomplete outputs must not be used."
					: "Read-processing worker failed; incomplete outputs must not be used.");
			}
		}

		/** Initializes local scratch and processes every input with corresponding optional outputs. */
		private void runInner(){
			initializeThreadLocals();
			for(int i=0; i<crisa.length; i++){
				ConcurrentReadInputStream cris=crisa[i];
				ConcurrentReadOutputStream ros=(rosa!=null && rosa.length>i ? rosa[i] : null);
				ConcurrentReadOutputStream rosd=(rosda!=null && rosda.length>i ? rosda[i] : null);
				synchronized(crisa){
					if(!cris.started()){
						cris.start();
					}
				}
				if(ros!=null){
					synchronized(rosa){
						if(!ros.started()){
							ros.start();
						}
					}
				}
				if(rosd!=null){
					synchronized(rosda){
						if(!rosd.started()){
							rosd.start();
						}
					}
				}
				run(cris, ros, rosd);
			}
		}

		/**
		 * Processes reads from a single input stream through the extension pipeline.
		 * Handles read pairs through error correction, extension, and quality filtering,
		 * directing output to appropriate streams based on processing results. A pair is
		 * discarded only when both mates are marked. Both outputs receive the input batch
		 * ID even for an empty result; input lists return only on the normal path.
		 *
		 * @param cris Input stream for reading sequences
		 * @param ros Output stream for processed reads
		 * @param rosd Output stream for discarded reads
		 */
		private void run(ConcurrentReadInputStream cris, ConcurrentReadOutputStream ros, ConcurrentReadOutputStream rosd){

			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			//While there are more reads lists...
			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning

				final ArrayList<Read> listOut=new ArrayList<Read>(reads.size());
				final ArrayList<Read> listOutD=(rosd==null ? null : new ArrayList<Read>(reads.size()));

				//For each read (or pair) in the list...
				for(int i=0; i<reads.size(); i++){
					final Read r1=reads.get(i);
					final Read r2=r1.mate;

					processReadPair(r1, r2);
					if(r1.discarded() && (r2==null || r2.discarded())){
						readsDiscardedT+=r1.pairCount();
						basesDiscardedT+=r1.pairLength();
						if(listOutD!=null){listOutD.add(r1);}
					}else{
						listOut.add(r1);
					}
				}
				if(ros!=null){ros.add(listOut, ln.id);}
				if(rosd!=null){rosd.add(listOutD, ln.id);}

				//Fetch a new read list
				cris.returnList(ln);
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			cris.returnList(ln);
		}

		/**
		 * Finds overlap between paired reads for merging operations.
		 * Uses either strict or very strict overlap detection based on configuration.
		 *
		 * @param r1 First read in pair
		 * @param r2 Second read in pair
		 * @param ecc Whether error correction should be applied during overlap detection
		 * @return Inferred insert size from BBMerge, or its failure code; not overlap length
		 */
		final int findOverlap(Read r1, Read r2, boolean ecc){
			if(vstrict){
				return BBMerge.findOverlapVStrict(r1, r2, ecc);
			}else{
				return BBMerge.findOverlapStrict(r1, r2, ecc);
			}
		}

		/**
		 * Processes paired reads through merging, extension, and error correction.
		 * Handles read overlap detection, merging validation, error correction,
		 * and post-processing unmerging when required. Updates statistics for
		 * all operations performed.
		 *
		 * @param r10 First read in pair
		 * @param r20 Second read in pair (may be null for single-end)
		 */
		private void processReadPair(final Read r10, final Read r20){
			Read r1=r10, r2=r20;
			if(localEdit){
				//Reject unsupported pair/alignment metadata before any discard or merge path can hide it.
				HomopolymerIndelEdit.requireEditable(r1);
				if(r2!=null){HomopolymerIndelEdit.requireEditable(r2);}
			}
			if(verbose){outstream.println("Considering read "+r1.id+" "+new String(r1.bases));}
			final String r2id=r1.mateId();
			final int initialLength1=r1.length();
			final int initialLength2=r1.mateLength();

			readsInT++;
			basesInT+=r1.length();
			if(r2!=null){
				readsInT++;
				basesInT+=r2.length();
			}

			final Read r1_0=r1, r2_0=r2;
			if((ecco || merge) && r1!=null && r2!=null && !r1.discarded() && !r2.discarded()){
				final int insert=findOverlap(r1, r2, false);
				if(merge){
					if(insert>0){
						r2.reverseComplementFast();
						r1=r1.joinRead(insert);
						r2.reverseComplementFast();
						r2=null;
						if(testMerge && !mergeOK(r1, initialLength1, initialLength2, mergeOKBitsetT, countList, kmerT, testMergeWidth, testMergeThresh, testMergeMult)){
							r1=r1_0;
							r2=r2_0;
						}else{
							r2_0.reverseComplementFast();
							int errors=BBMerge.countErrors(r1_0, r2_0, r1);
							r2_0.reverseComplementFast();
							basesCorrectedEccoT+=errors;
							readsCorrectedEccoT+=(errors>0 ? 1 : 0);
							readsMergedT++;
						}
					}
				}else if(ecco){
//					findOverlap(r1, r2, true);
					if(insert>0){
						r2.reverseComplementFast();
						Read merged=r1.joinRead(insert);
						if(!testMerge || mergeOK(merged, initialLength1, initialLength2, mergeOKBitsetT, countList, kmerT, testMergeWidth, testMergeThresh, testMergeMult)){
							int errors=BBMerge.errorCorrectWithInsert(r1, r2, insert);
							basesCorrectedEccoT+=errors;
							readsCorrectedEccoT+=(errors>0 ?1 : 0);
							readsMergedT++;
						}
						r2.reverseComplementFast();
					}
				}
			}

			processRead(r1);
			processRead(r2);

			//Unmerge
			if(merge && r2==null && r2id!=null && !trackerT.rollback){
				final int to=r1.length()-1;
				final int len=Tools.min(r1.length(), initialLength2);
				r2=r1.subRead(to-len+1, to);
				r2.setPairnum(1);
				r2.reverseComplementFast();
				r2.mate=r1;
				r1.mate=r2;
				r2.id=r2id;

				if(r1.length()>initialLength1){
					r1.bases=Arrays.copyOf(r1.bases, initialLength1);
					if(r1.quality!=null){r1.quality=Arrays.copyOf(r1.quality, initialLength1);}
				}

				r10.bases=r1.bases;
				r10.quality=r1.quality;
				r10.flags=r1.flags;
				r20.bases=r2.bases;
				r20.quality=r2.quality;
				r20.flags=r2.flags;
			}
		}

		/**
		 * Processes individual read through error correction, extension, and quality filtering.
		 * Applies error correction algorithms, junk detection, coverage-based filtering,
		 * bidirectional extension, and optional rollback operations. Updates thread-local
		 * statistics for all processing steps.
		 *
		 * @param r Read to process (may be null)
		 */
		private void processRead(Read r){
			if(r==null){return;}
			if(!r.validated()){r.validate(true);}
			if(r.discarded()){
				lowqBasesT+=r.length();
				lowqReadsT++;
				return;
			}
			if(hpIndel){repairHomopolymers(r);}
			if(localEdit){applyLocalEdits(r);}
			if(markErrors){
				final MarkErrorStats marked=markErrors(r, kmerList, countList, kmerT, trackerT);
				if(marked.marked>0){readsMarkedT++;}
				basesMarkedT+=marked.marked;
				markExactKT+=marked.exactKRuns;
				markExactKMinus1T+=marked.exactKMinus1Runs;
				markEdgeRunsT+=marked.edgeRunsMarked;
				markSkippedEndT+=marked.skippedEndRuns;
				markSkippedMergedT+=marked.skippedMergedRuns;
			}else if(ecc || MARK_BAD_BASES>0){
				final int corrected=errorCorrect(r, leftCounts, rightCounts, kmerList, countList, countList2, builderT, builderT2, trackerT, bitsetT, kmerT, kmerT2);
				final int detected=trackerT.detected();
				final int correctedPincer=trackerT.correctedPincer;
				final int correctedTail=trackerT.correctedTail;
				final int correctedReassemble=trackerT.correctedReassemble();
				final int correctedSubstitute=trackerT.correctedSubstitute;
				final int marked=trackerT.marked;
				assert(corrected==correctedPincer+correctedTail+correctedReassemble+correctedSubstitute) : corrected+", "+trackerT;
				if(marked>0){
					readsMarkedT++;
					basesMarkedT+=marked;
				}
				if(trackerT.rollback){
					rollbacksT++;
					if(trackerT.rollbackSubstitute){rollbackSubstituteT++;}
					if(trackerT.rollbackTrigger==1){rollbackTrigger1T++;}else if(trackerT.rollbackTrigger==2){rollbackTrigger2T++;}
					final int histIdx=Tools.mid(0, trackerT.rollbackCorrectedSnapshot, rollbackCorrectedHistT.length-1);
					rollbackCorrectedHistT[histIdx]++;
				}
				if(detected>0){
					readsDetectedT++;
					basesDetectedT+=detected;
					if(corrected>0){
						readsCorrectedT++;
						basesCorrectedPincerT+=correctedPincer;
						basesCorrectedTailT+=correctedTail;
						basesCorrectedReassembleT+=correctedReassemble;
						basesCorrectedSubstituteT+=correctedSubstitute;
					}
					if(corrected==detected || (corrected>0 && countErrors(countList, r.quality)==0)){
						readsFullyCorrectedT++;
					}else if(discardUncorrectable){
						r.setDiscarded(true);
						if(r.mate!=null && !requireBothBad){
							r.mate.setDiscarded(true);
							return;
						}else if(r.mate==null){return;}
					}
				}
			}

			if(tossJunk && isJunk(r, rightCounts, kmerT)){
				r.setDiscarded(true);
				return;
			}

			if(discardLowDepthReads>=0 && hasKmersAtOrBelow(r, discardLowDepthReads, lowDepthDiscardFraction, kmerT)){
				r.setDiscarded(true);
				if(r.mate!=null && !requireBothBad){
					r.mate.setDiscarded(true);
					return;
				}else if(r.mate==null){return;}
			}

			int extensionRight=0, extensionLeft=0;
			if(extendRight>0){
				extensionRight=extendRead(r, builderT, leftCounts, rightCounts, extendRight, kmerT);
			}
			if(extendLeft>0){
				r.reverseComplement();
				extensionLeft=extendRead(r, builderT, leftCounts, rightCounts, extendLeft, kmerT);
				r.reverseComplement();
			}
			if(extensionRollback>0){
				int leftMod=0, rightMod=0;
				if(extensionLeft>0 && extensionLeft<extendLeft){
					leftMod=Tools.min(extensionLeft, (int)(r.numericID%(extensionRollback+1)));
					extensionLeft-=leftMod;
				}
				if(extensionRight>0 && extensionRight<extendRight){
					rightMod=Tools.min(extensionRight, (int)(r.numericID%(extensionRollback+1)));
					extensionRight-=rightMod;
				}
				if(leftMod>0 || rightMod>0){TrimRead.trimByAmount(r, leftMod, rightMod, 0);}
			}
			final int extension=extensionRight+extensionLeft;
			basesExtendedT+=extension;
			readsExtendedT+=(extension>0 ? 1 : 0);
		}

		/** Applies the bounded worker-local native local-edit kernel. */
		private void applyLocalEdits(final Read r){
			if(localEditBatch){
				assert(localEditPatch!=null && localEditRegionsWorker!=null) : "Batch correction needs one worker-owned selector/executor sharing immutable native counts.";
				final int changed=localEditPatch.correctSelected(r, localEditRegionsWorker, localEditMax);
				localEditSubstitutionsT+=localEditPatch.substitutions; localEditInsertionsT+=localEditPatch.insertions;
				localEditDeletionsT+=localEditPatch.deletions; localEditReadsChangedT+=(changed>0 ? 1 : 0);
				localEditInitialSkippedT+=(localEditPatch.initialRejected ? 1 : 0);
				localEditCapHitsT+=(localEditPatch.budgetRejected ? 1 : 0); localEditRolledBackT+=(localEditPatch.budgetRejected ? 1 : 0);
				localEditRegionsT+=localEditRegionsWorker.regions.finish().size/4;
				localEditEdgesT+=localEditRegionsWorker.regions.edgeDeferred;
				localEditSizesT+=(long)localEditRegionsWorker.regions.sizeDeferred+localEditPatch.sizeRejected;
				localEditBoundariesT+=localEditPatch.boundaryRejected; localEditFinalRejectedT+=localEditPatch.finalRejected;
				return;
			}
			assert(localEditEngine!=null) : "The dedicated correction path requires one worker-local transaction engine.";
			localEditEngine.correct(r, localEditMax, localEditPairs);
			localEditSubstitutionsT=localEditEngine.substitutions; localEditInsertionsT=localEditEngine.insertions;
			localEditDeletionsT=localEditEngine.deletions; localEditReadsChangedT=localEditEngine.changedReads;
			localEditCapHitsT=localEditEngine.cappedReads; localEditPairQueriesT=localEditEngine.pairQueries;
			localEditInitialSkippedT=localEditEngine.initialSkippedReads; localEditRolledBackT=localEditEngine.rolledBackReads;
			localEditNeuralEvaluationsT=localEditEngine.neuralEvaluations;
			localEditNeuralAcceptedT=localEditEngine.neuralAcceptedLoci;
			localEditNeuralRejectedT=localEditEngine.neuralRejectedLoci;
		}

		/** Indel-only opt-in phase; collect against original arrays before any splice.
		 * Table values are observations after graph cleanup, not biological truth. */
		private void repairHomopolymers(final Read r){
			HomopolymerIndelEdit.requireEditable(r);
			final byte[] bases=r.bases;
			if(bases==null || (r.quality!=null && r.quality.length!=bases.length)){
				throw new IllegalArgumentException("hpindel requires sequence and matching quality length, or null quality.");
			}
			hpEdits.clear();
			boolean overlap=false;
			int previousEnd=-1;
			for(int start=0; start<bases.length;){
				int end=start+1;
				while(end<bases.length && bases[end]==bases[start]){end++;}
				if(end-start>=2 || hpSingletons){
					final int delta=hpKernel.propose(bases, start, end);
					hpLookupsT+=hpKernel.queries;
					if(hpKernel.status==HomopolymerIndelProposal.Status.COMPETING_INSERTION){hpCompetingVetoedT++;}
					if(hpKernel.status==HomopolymerIndelProposal.Status.COMPETING_DELETION){hpDeletionVetoedT++;}
					if(delta!=0){
						if(previousEnd>=0 && (long)start-(kbig+1L)<(long)previousEnd+kbig+1L){overlap=true;}
						hpEdits.add(start); hpEdits.add(end); hpEdits.add(delta);
						previousEnd=end;
					}
				}
				start=end;
			}
			final int proposed=hpEdits.size/3;
			hpProposalsT+=proposed;
			if(proposed==0){return;}
			final int policy=hpBatch.selectAccepted(r, hpEdits, overlap, kbig, hpMaxEdits, hpIsolated, hpBaseline);
			if(policy==HomopolymerIndelBatchEdit.WITHHELD){hpWithheldT++; return;}
			final IntList accepted=policy==HomopolymerIndelBatchEdit.DIRECT ? hpEdits : hpBaseline;
			final int oldLength=r.length();
			hpBatch.apply(r, accepted, kbig);
			if(policy==HomopolymerIndelBatchEdit.BASELINE){hpFallbackReadsT++;}
			if(policy==HomopolymerIndelBatchEdit.ISOLATED){hpIsolatedReadsT++; hpIsolatedEditsT+=accepted.size/3;}
			int inserted=0, deleted=0;
			for(int i=2; i<accepted.size; i+=3){if(accepted.get(i)>0){inserted++;}else{deleted++;}}
			assert(r.length()==oldLength+inserted-deleted && inserted+deleted==accepted.size/3) :
				"The accepted original-coordinate batch must explain both output length and applied-event counters.";
			hpReadsChangedT++; hpInsertedT+=inserted; hpDeletedT+=deleted;
		}

		/*--------------------------------------------------------------*/

		/** Borrowed shared input streams, one per primary path. */
		private final ConcurrentReadInputStream[] crisa;
		/** Borrowed processed-read outputs aligned with input indices. */
		private final ConcurrentReadOutputStream[] rosa;
		/** Borrowed discard outputs aligned with input indices. */
		private final ConcurrentReadOutputStream[] rosda;

		/** Optional left-branch counts; null disables those checks in concrete extension paths. */
		private final int[] leftCounts;
		/** Reused four-base right-extension counts. */
		private final int[] rightCounts=KillSwitch.allocInt1D(4);
		/** Per-read correction outcomes, reset by the concrete correction/marking path. */
		private final ErrorTracker trackerT=new ErrorTracker();
		/** Worker-local primary sequence scratch. */
		private final ByteBuilder builderT=new ByteBuilder();
		/** Independent second sequence scratch. */
		private final ByteBuilder builderT2=new ByteBuilder();
		/** Primary packed-word scratch for explicit read-worker calls. */
		private final Kmer kmerT=new Kmer(kbig, hollow);
		/** Independent secondary packed-word scratch. */
		private final Kmer kmerT2=new Kmer(kbig, hollow);
		/** Correction-position scratch. */
		private final BitSet bitsetT=new BitSet(300);
		/** Merge-boundary count-selection scratch. */
		private final BitSet mergeOKBitsetT=new BitSet(300);
		/** Single-word correction scratch, unused by some packed-word adapters. */
		private final LongList kmerList=new LongList();
		/** Primary per-window count profile. */
		private final IntList countList=new IntList();
		/** Secondary profile or proposal scratch according to the correction phase. */
		private final IntList countList2=new IntList();
		/** Optional homopolymer proposals as start/end/delta triples. */
		private final IntList hpEdits=hpIndel ? new IntList() : null;
		/** Alternate accepted triple list for baseline/isolated homopolymer policies. */
		private final IntList hpBaseline=(hpSingletons || hpIsolated) ? new IntList() : null;
		/** Worker-local homopolymer batch selector/editor. */
		private final HomopolymerIndelBatchEdit hpBatch=hpIndel ? new HomopolymerIndelBatchEdit(hpSingletons) : null;
		/** Worker-local proposal kernel over the shared immutable counts. */
		private final HomopolymerIndelProposal hpKernel=hpIndel ? new HomopolymerIndelProposal(kbig,
			new HomopolymerIndelProposal.CountLookup(){
				@Override public int count(final Kmer key){return Tadpole.this.bridgeCount(key);}
			}, 4, 2, 4, hpSingletons, hpCompeting, hpDeletionCompeting) : null;
		long hpLookupsT=0;
		long hpFallbackReadsT=0;
		long hpIsolatedReadsT=0, hpIsolatedEditsT=0;
		long hpCompetingVetoedT=0;
		long hpDeletionVetoedT=0;
		long hpReadsChangedT=0, hpProposalsT=0, hpWithheldT=0, hpInsertedT=0, hpDeletedT=0;
		/** Sequential read transaction with private inference-network copies when configured. */
		private final LocalEditEngine localEditEngine=localEdit && !localEditBatch ? new LocalEditEngine(kbig,
			new LocalEditEngine.CountLookup(){
				@Override public int count(final Kmer key){return Tadpole.this.bridgeCount(key);}
			}, 1, true, localEditStride,
				localEditNeuralNet==null ? null : localEditNeuralNet.copy(false), localEditNeuralCutoff,
				localEditNeuralHighNet==null ? null : localEditNeuralHighNet.copy(false), localEditNeuralHighCutoff) : null;
		/** Count adapter shared only by this worker's batch helpers. */
		private final HomopolymerIndelProposal.CountLookup localEditBatchCounts=localEditBatch ?
			new HomopolymerIndelProposal.CountLookup(){@Override public int count(final Kmer key){return Tadpole.this.bridgeCount(key);}} : null;
		/** Selects bounded original-coordinate correction regions. */
		private final LocalEditPatchRegions localEditRegionsWorker=localEditBatch ? new LocalEditPatchRegions(kbig, localEditBatchCounts, 1, true, 1, localEditPatchMax) : null;
		/** Rebuilds reads from accepted regions with private validation scratch. */
		private final LocalEditPatchCorrector localEditPatch=localEditBatch ? new LocalEditPatchCorrector(kbig, localEditBatchCounts, 1, true, localEditPatchMax) : null;
		long localEditReadsChangedT=0, localEditSubstitutionsT=0, localEditInsertionsT=0, localEditDeletionsT=0;
		long localEditCapHitsT=0, localEditPairQueriesT=0;
		long localEditInitialSkippedT=0, localEditRolledBackT=0;
		long localEditNeuralEvaluationsT=0, localEditNeuralAcceptedT=0, localEditNeuralRejectedT=0;
		long localEditRegionsT=0, localEditEdgesT=0, localEditSizesT=0, localEditBoundariesT=0, localEditFinalRejectedT=0;

		long readsInT=0;
		long basesInT=0;
		long lowqReadsT=0;
		long lowqBasesT=0;
		long readsExtendedT=0;
		long basesExtendedT=0;
		long readsCorrectedT=0;
		long basesCorrectedPincerT=0;
		long basesCorrectedTailT=0;
		long basesCorrectedReassembleT=0;
		long basesCorrectedSubstituteT=0;
		long readsFullyCorrectedT=0;
		long rollbacksT=0;
		long rollbackSubstituteT=0;
		long rollbackTrigger1T=0;
		long rollbackTrigger2T=0;
		final long[] rollbackCorrectedHistT=new long[128];
		long readsDetectedT=0;
		long basesDetectedT=0;
		long readsMarkedT=0;
		long basesMarkedT=0;
		long markExactKT=0;
		long markExactKMinus1T=0;
		long markEdgeRunsT=0;
		long markSkippedEndT=0;
		long markSkippedMergedT=0;
		long readsDiscardedT=0;
		long basesDiscardedT=0;

		long readsMergedT=0;
		long readsCorrectedEccoT=0;
		long basesCorrectedEccoT=0;

		/** Worker identifier retained by construction. */
		private final int tid;

	}

	/*--------------------------------------------------------------*/
	/*----------------       Extension Methods      ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Extends the read rightward using the loaded count graph and returns added bases.
	 * Implementations may replace base/quality arrays and mutate all supplied scratch;
	 * initialize the implementation's thread-local state before the no-Kmer overload.
	 *
	 * @param r Read to extend
	 * @param bb ByteBuilder for sequence construction
	 * @param leftCounts Array for left-side base frequency analysis
	 * @param rightCounts Array for right-side base frequency analysis
	 * @param distance Maximum extension distance in bases
	 * @return Number of bases added during extension
	 */
	public abstract int extendRead(Read r, ByteBuilder bb, int[] leftCounts, int[] rightCounts, int distance);
	/** Explicit-scratch read-extension counterpart; single-word implementations may ignore kmer. */
	public abstract int extendRead(Read r, ByteBuilder bb, int[] leftCounts, int[] rightCounts, int distance, final Kmer kmer);
//	{
//		throw new RuntimeException("Must be overridden.");
//	}

	/**
	 * Extend these bases to the right by at most 'distance'.
	 * Uses implementation-specific junction checks and does not claim ownership.
	 * Returns added bases, with builder/count scratch mutated; this is not a termination code.
	 */
	public abstract int extendToRight2(final ByteBuilder bb, final int[] leftCounts, final int[] rightCounts, final int distance, boolean includeJunctionBase);

	/**
	 * Extend these bases to the right by at most 'distance'.
	 * Uses implementation-specific junction checks without ownership claims.
	 * The base implementation always throws; subclasses provide explicit rolling scratch support.
	 */
	public int extendToRight2(final ByteBuilder bb, final int[] leftCounts, final int[] rightCounts, final int distance, boolean includeJunctionBase, Kmer kmer){
		throw new RuntimeException("Must be overridden.");
	}

	/*--------------------------------------------------------------*/
	/*----------------        Junk Detection        ----------------*/
	/*--------------------------------------------------------------*/

	/** Test a read to see if it could possibly assemble. */
	public abstract boolean isJunk(Read r);

	/**
	 * Tests read to determine if it could possibly assemble using provided data structures.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 *
	 * @param r Read to evaluate
	 * @param localLeftCounts Array for base frequency analysis
	 * @param kmer Kmer object for k-mer operations
	 * @return true if read appears unassemblable (junk), false if potentially assemblable
	 */
	public abstract boolean isJunk(Read r, final int[] localLeftCounts, Kmer kmer);

	/** Tests whether enough defined windows have depth at or below count to meet the
	 * threshold derived from fraction. Short/no-supported-window behavior is implementation-specific. */
	public abstract boolean hasKmersAtOrBelow(Read r, int count, float fraction);

	/** Explicit-scratch counterpart of {@link #hasKmersAtOrBelow(Read, int, float)}. */
	public abstract boolean hasKmersAtOrBelow(Read r, int count, float fraction, Kmer kmer);

	/*--------------------------------------------------------------*/
	/*----------------       Error Correction       ----------------*/
	/*--------------------------------------------------------------*/

	/** Result of markerrors processing for one read. */
	static final class MarkErrorStats{
		int marked;
		int exactKRuns;
		int exactKMinus1Runs;
		int edgeRunsMarked;
		int skippedEndRuns;
		int skippedMergedRuns;
	}

	/** Applies the shared bounded low-count run marker to a Tadpole count profile. */
	final MarkErrorStats markErrorRuns(final byte[] bases, final byte[] quals, final IntList counts){
		final ErrorRunMarker.Result result=ErrorRunMarker.mark(bases, quals, counts.array, counts.size, kbig, errorMult1,
				new ErrorRunMarker.ErrorPredicate(){
					@Override
					public boolean isError(final int high, final int low){return Tadpole.this.isError(high, low);}
				});
		final MarkErrorStats out=new MarkErrorStats();
		out.marked=result.marked;
		out.exactKRuns=result.exactKRuns;
		out.exactKMinus1Runs=result.exactKMinus1Runs;
		out.edgeRunsMarked=result.edgeRunsMarked;
		out.skippedEndRuns=result.skippedEndRuns;
		out.skippedMergedRuns=result.skippedMergedRuns;
		return out;
	}

	/**
	 * Counts potential errors in sequence based on k-mer coverage patterns.
	 * Uses bidirectional error detection comparing adjacent k-mer counts
	 * with quality score integration when available.
	 *
	 * @param counts List of k-mer counts for sequence
	 * @param quals Quality scores for sequence bases (may be null)
	 * @return Number of potential errors detected
	 */
	public final int countErrors(IntList counts, byte[] quals){
		int possibleErrors=0;
		for(int i=1; i<counts.size; i++){
			final int a=counts.get(i-1), b=counts.get(i);
			boolean error;
			if(quals!=null){
				error=isErrorBidirectional(a, b, quals[i-1], quals[i+kbig-1]);
			}else{
				error=isErrorBidirectional(a, b, (byte)20, (byte)20);
			}
			if(error){
				possibleErrors++;
				i+=kbig;
			}
		}
		return possibleErrors;
	}

	/**
	 * Performs error correction on read using k-mer frequency analysis.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 * @param r Read to correct
	 * @return Retained correction events, not necessarily unique positions or biological errors
	 */
	public abstract int errorCorrect(Read r);

	/** Marks bounded low-count runs without attempting correction. */
	public abstract MarkErrorStats markErrors(Read r, LongList kmers, IntList counts, Kmer kmer, ErrorTracker tracker);

	/**
	 * Performs comprehensive error correction using multiple algorithms and data structures.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 *
	 * @param r Read to correct
	 * @param leftCounts Array for left-side base frequency analysis
	 * @param rightCounts Array for right-side base frequency analysis
	 * @param kmers List for k-mer storage
	 * @param counts Primary k-mer count list
	 * @param counts2 Secondary k-mer count list
	 * @param bb Primary sequence builder
	 * @param bb2 Secondary sequence builder
	 * @param tracker Error tracking statistics
	 * @param bs BitSet for position marking
	 * @param kmer Primary k-mer object
	 * @param kmer2 Secondary k-mer object
	 * @return Retained correction events after the implementation's optional rollback
	 */
	public abstract int errorCorrect(Read r, final int[] leftCounts, final int[] rightCounts, LongList kmers, IntList counts, IntList counts2,
			final ByteBuilder bb, final ByteBuilder bb2, final ErrorTracker tracker, final BitSet bs, Kmer kmer, Kmer kmer2);

	/**
	 * Performs inner reassembly algorithm for error correction.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 *
	 * @param bb Sequence builder containing sequence to reassemble
	 * @param quals Quality scores for bases
	 * @param rightCounts Array for right-side base counting
	 * @param counts K-mer count list
	 * @param extension Extension length for reassembly
	 * @param kmer Primary k-mer object
	 * @param kmer2 Secondary k-mer object
	 * @return Number of corrections applied
	 */
	public abstract int reassemble_inner(ByteBuilder bb, byte[] quals, final int[] rightCounts, IntList counts,
			final int extension, final Kmer kmer, final Kmer kmer2);

	/**
	 * Runs up to six directional reassembly passes, continuing only while corrections
	 * and unresolved detections remain. Allocates two proposal builders; the supplied
	 * bb/bb2 parameters are unused. Mutates bases, qualities, counts, tracker and scratch.
	 * Whole-read rollback is the concrete errorCorrect caller's responsibility.
	 *
	 * @param bases Sequence to reassemble
	 * @param quals Quality scores for bases
	 * @param rightCounts Array for base frequency analysis
	 * @param counts Primary k-mer count list
	 * @param counts2 Secondary k-mer count list
	 * @param tracker Error tracking statistics
	 * @param errorExtension Extension length for reassembly operations
	 * @param bb Primary sequence builder
	 * @param bb2 Secondary sequence builder
	 * @param kmer Primary k-mer object
	 * @param regenKmer K-mer object for regeneration
	 * @param bs BitSet for position marking
	 * @return Total number of corrections applied across all passes
	 */
	public final int reassemble(final byte[] bases, final byte[] quals, final int[] rightCounts, final IntList counts, final IntList counts2,
			final ErrorTracker tracker, final int errorExtension, final ByteBuilder bb, final ByteBuilder bb2, final Kmer kmer, final Kmer regenKmer, BitSet bs){
		if(bases.length<kbig+1+deadZone){return 0;}
		final ByteBuilder fromLeft=new ByteBuilder(bases.length);
		final ByteBuilder fromRight=new ByteBuilder(bases.length);

		int detected0=tracker.detectedReassemble;
		int corrected=reassemble_pass(bases, quals, fromLeft, fromRight, rightCounts, counts, counts2, tracker, errorExtension, kmer, regenKmer, bs);

		int correctedIncr=corrected;
		int detectedIncr=tracker.detectedReassemble-detected0;
		int uncorrected=detectedIncr-correctedIncr;

		for(int passes=1; passes<6 && correctedIncr>0 && uncorrected>0; passes++){//Without a pass limit this could, in rare cases, make an infinite loop
			tracker.detectedReassemble-=uncorrected;
			detected0=tracker.detectedReassemble;
			correctedIncr=reassemble_pass(bases, quals, fromLeft, fromRight, rightCounts, counts, counts2, tracker, errorExtension, kmer, regenKmer, bs);

			corrected+=correctedIncr;
			detectedIncr=tracker.detectedReassemble-detected0;
			uncorrected=detectedIncr-correctedIncr;
		}

		return corrected;
	}

	/**
	 * Performs single pass of reassembly error correction algorithm.
	 * Builds directional proposals, compares them, filters proposed changes and
	 * regenerates counts after installation. Proposal conflicts can return zero after
	 * incrementing detected counters. Temporary sequence/quality reversals are undone
	 * on normal paths; proposal builders/counts remain modified. No general exception
	 * transaction restores them. Qualities follow the reverse proposal's coordinates
	 * and are restored in a finally block if that inner call fails.
	 *
	 * @param bases Original sequence being corrected
	 * @param quals Quality scores for bases
	 * @param fromLeft Sequence builder for left-to-right assembly
	 * @param fromRight Sequence builder for right-to-left assembly
	 * @param rightCounts Array for base frequency analysis
	 * @param counts Primary k-mer count list
	 * @param counts2 Secondary k-mer count list
	 * @param tracker Error tracking statistics
	 * @param errorExtension Extension length for reassembly
	 * @param kmer Primary k-mer object
	 * @param kmer2 Secondary k-mer object
	 * @param bs BitSet for position marking
	 * @return Number of corrections applied in this pass
	 */
	public final int reassemble_pass(final byte[] bases, final byte[] quals, final ByteBuilder fromLeft, final ByteBuilder fromRight,
			final int[] rightCounts, final IntList counts, final IntList counts2, final ErrorTracker tracker, final int errorExtension,
			final Kmer kmer, final Kmer kmer2, final BitSet bs){
		if(bases.length<kbig+1+deadZone){return 0;}

		fromLeft.clear();
		fromRight.clear();
		for(byte b : bases){
			fromLeft.append(b);
			fromRight.append(b);
		}

		assert(counts.size>0) : counts+", "+bases.length;

		counts2.clear();
		counts2.addAll(counts);
		reassemble_inner(fromLeft, quals, rightCounts, counts2, errorExtension, kmer, kmer2);

		fromRight.reverseComplementInPlace();
		counts2.clear();
		counts2.addAll(counts);
		counts2.reverse();

		//Both concrete inner methods index quality by the current base orientation.
		Vector.reverseInPlace(quals);
		try{
			reassemble_inner(fromRight, quals, rightCounts, counts2, errorExtension, kmer, kmer2);
		}finally{
			Vector.reverseInPlace(quals);
		}
		fromRight.reverseComplementInPlace();

//		outstream.println(new String(fromRight));
//		outstream.println(copy);
//		outstream.println();

		int correctedInner=0;
		int correctedOuter=0;
		int detectedInner=0;
		int detectedOuter=0;
		boolean rollback=false;

		for(int i=0; i<bases.length; i++){
			byte a=bases[i];
			byte b=fromLeft.get(i);
			byte c=fromRight.get(i);
			if(a!=b || a!=c){
				if(b==c){detectedInner++;}else{
					detectedOuter++;
					if(a!=b && a!=c){
						assert(b!=c);
						rollback=true;
					}
				}
			}
			if(b==a){fromLeft.set(i, (byte)0);}
			if(c==a){fromRight.set(i, (byte)0);}
		}

		final int detected=detectedInner+detectedOuter;
		tracker.detectedReassemble+=detected;
		if(rollback || detected==0){return 0;}
		bs.clear();

		int clearedLeft=clearWindow2(fromLeft, quals, windowLen, windowCount, windowQualSum/*, windowCountHQ, windowHQThresh*/);
		fromRight.reverseInPlace();
		Vector.reverseInPlace(quals);
		int clearedRight=clearWindow2(fromRight, quals, windowLen, windowCount, windowQualSum/*, windowCountHQ, windowHQThresh*/);
		fromRight.reverseInPlace();
		Vector.reverseInPlace(quals);

		for(int i=0; i<bases.length; i++){
			byte a=bases[i];
			byte b=fromLeft.get(i);
			byte c=fromRight.get(i);
			byte d=a;
			if(b==0 && c==0){
				//do nothing
			}else if(b==c){
				d=b;
			}else if(b==0){
				d=c;
			}else if(c==0){
				d=b;
			}else if(b!=c){
//				if(AminoAcid.isFullyDefined(a)){
//					quals[i]=(byte)Tools.max(2, q-3);
//				}
			}

			if(ECC_REQUIRE_BIDIRECTIONAL && b!=c && i>=kbig && i<bases.length-kbig){d=a;}//Clause to force pincer mode in the middle

			if(d!=a){
				byte q=(quals==null ? 30 : quals[i]);
				if(b==c){
					correctedInner++;
					q=(byte)Tools.mid(q+qIncreasePincer, qMinPincer, qMaxPincer);
				}else{
					correctedOuter++;
					q=(byte)Tools.mid(q+qIncreaseTail, qMinTail, qMaxTail);
				}
				if(!rollback){
					bs.set(i);
					bases[i]=d;
					if(quals!=null){quals[i]=q;}
				}
			}
		}

		if(rollback && correctedInner+correctedOuter>0){
			tracker.rollback=true;
			return 0;
		}

		{
			tracker.correctedReassembleInner+=correctedInner;
			tracker.correctedReassembleOuter+=correctedOuter;
		}
		int corrected=correctedOuter+correctedInner;

		if(corrected>0){
			AbstractKmerTableSet tables=tables();
//			counts.clear();
//			tables.fillCounts(bases, counts, kmer);
			tables.regenerateCounts(bases, counts, kmer, bs);
			assert(counts.size>0);
		}

		return corrected;
	}

	/**
	 * Suppresses a suffix of nonzero correction proposals after the first dense-change
	 * or high-quality-sum window. Counts proposals with positive qualities (all proposals
	 * when qualities are null), then clears every proposal from max(0,i-window) to the
	 * builder end on threshold breach. High-quality changes are harder to justify;
	 * this is not a filter that removes low-quality input bases. Mutates only the builder.
	 *
	 * @param bb ByteBuilder containing correction candidates
	 * @param quals Quality scores for bases
	 * @param window Window size for quality assessment
	 * @param limit Maximum corrections allowed in window
	 * @param qsumLimit Maximum summed positive qualities of proposed changes before suffix suppression
	 * @return Number of corrections cleared
	 */
	private static int clearWindow2(final ByteBuilder bb, final byte[] quals, final int window,
			final int limit, final int qsumLimit/*, final int limitHQ, final byte hqThresh*/){
		final int len=bb.length;
		final byte[] array=bb.array;

		int cleared=0;
		int count=0, countHQ=0, qsum=0;
		//count, qsum and countHQ are all windowed (incremented as a correction enters at i, decremented
		//as one leaves at prev). FIXED 2026-07-05, aligned to the canonical twin bloom/BloomFilterCorrector.clearWindow2:
		//(1) [resolves assemble/Tadpole#001] the entry guard read quals[prev] - the LEAVING base, and prev<0
		//    in the first 'window' bases => quals[-window] AIOOBE for k<=window; now quals[i], the entering base;
		//(2) qsum was only incremented (cumulative, not windowed) and countHQ only decremented (never incremented,
		//    so it drifted negative); both are now symmetric so qsum>qsumLimit is a true windowed test.
		for(int i=0, prev=-window; i<len; i++, prev++){
			byte b=array[i];

			if(b!=0 && (quals==null || quals[i]>0)){
				count++;
				if(quals!=null){
					qsum+=quals[i];
					countHQ++;
				}
				if(count>limit || qsum>qsumLimit /*|| countHQ>limitHQ*/){
					for(int j=Tools.max(0, i-window), lim=bb.length(); j<lim; j++){
						if(array[j]!=0){
							array[j]=0;
							cleared++;
						}
					}
					return cleared;
				}
			}
			if(prev>=0 && array[prev]>0 && (quals==null || quals[prev]>0)){
				count--;
				if(quals!=null){
					qsum-=quals[prev];
					countHQ--;
				}
			}
		}
		return cleared;
	}

	/** Marks bases left unprotected by sampled qualifying kmer windows, optionally restricting to boundary/delta positions.
	 * Positive markQuality lowers qualities without replacing called bases; nonpositive
	 * markQuality changes eligible bases to N. Counts selected positions, not necessarily
	 * newly changed bytes: called bases can count again even with already-low or null
	 * qualities. Reuses/clears bs, mutates bases/qualities, and does not regenerate counts. */
	public final int markBadBases(final byte[] bases, final byte[] quals, final IntList counts, final BitSet bs,
			final int minCount, boolean deltaOnly, final byte markQuality){
		if(counts.size<1){return 0;}

		bs.clear();
		assert(counts.size==bases.length-kbig+1) : counts.size+", "+bases.length;

//		boolean flag=true;
		for(int i=0; i<counts.size;){
			final int count=counts.get(i);
			if(count>=minCount){
				bs.set(i, i+kbig);
				i+=kbig;
			}else{
//				flag=false;
				i++;
			}
		}
		{//Last cycle
			final int i=counts.size-1;
			final int count=counts.get(i);
			if(count>=minCount){
				bs.set(i, i+kbig);
			}
		}

		final int card=bs.cardinality();
		final int toMark=bases.length-card;
		int marked=0;
		assert(card<=bases.length);

		int consecutiveBad=0;
		for(int i=0; i<bases.length; i++){
			if(bs.get(i)){
				consecutiveBad=0;
			}else{
				consecutiveBad++;
				boolean mark=((quals!=null && quals[i]>markQuality) || bases[i]!='N');
				if(mark && deltaOnly){
					mark=(consecutiveBad>=kbig) || bs.get(i+1) || (i>0 && bs.get(i-1));
				}
				if(mark){
					marked++;

					if(markQuality<1){
						bases[i]='N';
					}
					if(quals!=null){
						quals[i]=Tools.min(quals[i], (bases[i]=='N' ? 0 : markQuality));
					}
				}
				if(bases[i]=='N' || (quals!=null && quals[i]<=markQuality)){consecutiveBad=0;}
			}
		}

//		assert(toMark==0 && flag) : "toMark="+toMark+"card="+card+"len="+bases.length+"\n"+bs+"\n"+new String(bases)+"\n"+counts+"\nminCount="+minCount+"\n";

		return marked;
	}

	/**
	 * Tests if k-mer count is similar to counts in specified range.
	 * Uses coverage similarity thresholds to determine if counts represent
	 * the same underlying coverage level within measurement variance.
	 *
	 * @param a Reference k-mer count for comparison
	 * @param loc1 Start position in count list
	 * @param loc2 End position in count list
	 * @param counts K-mer count list
	 * @return true if every count in the clipped inclusive range is similar, including an empty range
	 */
	protected final boolean isSimilar(final int a, int loc1, int loc2, final IntList counts){
		loc1=Tools.max(loc1, 0);
		loc2=Tools.min(loc2, counts.size-1);
		for(int i=loc1; i<=loc2; i++){
			if(!isSimilar(a, counts.get(i))){return false;}
		}
		return true;
	}

	/**
	 * Tests if two k-mer counts are similar within configured thresholds.
	 * Uses both constant and proportional similarity criteria for robust comparison.
	 *
	 * @param a First k-mer count
	 * @param b Second k-mer count
	 * @return true if counts are similar within configured tolerance
	 */
	protected final boolean isSimilar(final int a, final int b){
		int min=Tools.min(a, b);
		int max=Tools.max(a, b);
		int dif=max-min;
		assert(dif>=0);
		return (dif<pathSimilarityConstant || dif<max*pathSimilarityFraction);
	}

	/**
	 * Tests if reference count indicates error compared to counts in specified range.
	 * Uses error detection thresholds to identify likely sequencing errors
	 * based on dramatic coverage differences.
	 *
	 * @param a Reference k-mer count
	 * @param loc1 Start position in count list
	 * @param loc2 End position in count list
	 * @param counts K-mer count list
	 * @return true if every count in the clipped inclusive range passes, including an empty range
	 */
	protected final boolean isError(final int a, int loc1, int loc2, final IntList counts){
		loc1=Tools.max(loc1, 0);
		loc2=Tools.min(loc2, counts.size-1);
		for(int i=loc1; i<=loc2; i++){
			if(!isError(a, counts.get(i))){return false;}
		}
		return true;
	}

	/**
	 * Tests for bidirectional error pattern using quality score integration.
	 * Compares k-mer counts in both directions with quality-weighted error thresholds
	 * to identify likely sequencing errors.
	 *
	 * @param a First k-mer count
	 * @param b Second k-mer count
	 * @param qa Quality score for first position
	 * @param qb Quality score for second position
	 * @return true if bidirectional error pattern detected
	 */
	protected final boolean isErrorBidirectional(final int a, final int b, final byte qa, final byte qb){
		return (a>=b ? isError(a, b, qb) : isError(b, a, qa));
	}

	/**
	 * Tests if coverage ratio indicates sequencing error.
	 * Uses configurable error multipliers and lower bounds to identify
	 * dramatic coverage differences characteristic of errors.
	 *
	 * @param high Higher k-mer count
	 * @param low Lower k-mer count
	 * @return true if coverage ratio indicates likely error
	 */
	protected final boolean isError(final int high, final int low){
		float em1;
		if(errorPath==1){
			em1=errorMult1;
		}else if(errorPath==2){
//		if(low<minCountCorrect && high>=minCountCorrect && high>2*low){return true;}
//		final float em1=4;//Tools.mid(errorMult1, 4, low-1); //4;//(low<3 ? 4 : Tools.min(errorMult1, 2*low));
			em1=Tools.mid(errorMult1, 4, low*1.6f-3);
//		final float em1=4;
		}else{throw new RuntimeException(""+errorPath);}

		return (low*em1<high || (low<=errorLowerConst && high>=Tools.max(minCountCorrect, low*errorMult2)));
	}

	/**
	 * Tests if coverage ratio indicates sequencing error with quality integration.
	 * Adjusts error thresholds based on base quality score to improve
	 * error detection accuracy.
	 *
	 * @param high Higher k-mer count
	 * @param low Lower k-mer count
	 * @param q Quality score for position being evaluated
	 * @return true if coverage ratio indicates likely error
	 */
	protected final boolean isError(final int high, final int low, final byte q){
		float em1;
		if(errorPath==1){
			em1=errorMult1*(1+q*errorMultQFactor);
		}else if(errorPath==2){
			if(low<minCountCorrect && high>=minCountCorrect && q<20 && high>2*low){return true;}
			//		final float em1=errorMult1*(1+q*errorMultQFactor);
			em1=Tools.mid(errorMult1, 4, low*(q<=10 ? 1.6f : 2f)-3); //final float em1=4;//(low<3 ? 4 : Tools.min(errorMult1, 2*low));
			em1=em1*(1+q*errorMultQFactor);
		}else{throw new RuntimeException(""+errorPath);}

		return (low*em1<high || (low<=errorLowerConst && high>=Tools.max(minCountCorrect, low*errorMult2)));
	}

	/**
	 * Tests if position represents a single-base substitution error.
	 * Analyzes flanking k-mer coverage patterns to identify isolated
	 * substitution errors suitable for correction.
	 *
	 * @param ca Position index in count array
	 * @param errorExtension Extension distance for context analysis
	 * @param qb Quality score at position
	 * @param counts K-mer count list
	 * @return true if position appears to be substitution error
	 */
	protected final boolean isSubstitution(int ca, int errorExtension, byte qb, IntList counts){
		final int cb=ca+1;
		final int aCount=counts.get(ca);
		final int bCount=counts.get(cb);
		if(isError(aCount, bCount, qb) && isSimilar(aCount, ca-errorExtension, ca-1, counts) &&
				isError(aCount, ca+2, ca+kbig, counts)){
			final int cc=ca+kbig;
			final int cd=cc+1;
			if(cd<counts.size){
				final int cCount=counts.get(cc);
				final int dCount=counts.get(cd);
				if(isError(aCount, dCount) || isError(dCount, cCount, qb)){
					return true;
				}
			}else{return true;}
		}
		return false;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Helper Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Extracts k-mer from sequence at specified position.
	 * Builds k-mer by adding nucleotides sequentially with validation
	 * for ambiguous bases.
	 *
	 * @param bases Sequence containing k-mer
	 * @param loc Starting position of k-mer
	 * @param kmer Kmer object to populate
	 * @return Supplied kmer after a complete defined window, or null with partial scratch on an undefined base
	 */
	protected static final Kmer getKmer(byte[] bases, int loc, Kmer kmer){
		kmer.clear();
		for(int i=loc, lim=loc+kmer.kbig; i<lim; i++){
			byte b=bases[i];
			int x=AminoAcid.baseToNumber[b];
			if(x<0){return null;}
			kmer.addRightNumeric(x);
		}
		assert(kmer.len==kmer.kbig);
		return kmer;
	}

	/**
	 * Tests if position represents a junction based on left and right branch analysis.
	 * Considers position a junction if either direction shows significant branching.
	 *
	 * @param rightMax Highest count in right direction
	 * @param rightSecond Second-highest count in right direction
	 * @param leftMax Highest count in left direction
	 * @param leftSecond Second-highest count in left direction
	 * @return true if either direction indicates junction
	 */
	protected final boolean isJunction(int rightMax, int rightSecond, int leftMax, int leftSecond){
		if(isJunction(rightMax, rightSecond)){return true;}
		return isJunction(leftMax, leftSecond);
	}

	/** Whether the second count is positive and not sufficiently dominated under configured branch thresholds. */
	public final boolean isJunction(int max, int second){
		if(second<1 || second*branchMult1<max || (second<=branchLowerConst && max>=Tools.max(minCountExtend, second*branchMult2))){
			return false;
		}
		if(verbose){outstream.println("Breaking because second-highest was too high:\n" +
				"max="+max+", second="+second+", branchMult1="+branchMult1+"\n" +
				"branchLowerConst="+branchLowerConst+", minCountExtend="+minCountExtend+", branchMult2="+branchMult2+"\n" +
				(second*branchMult1<max)+", "+(second<=branchLowerConst)+", "+(max>=Tools.max(minCountExtend, second*branchMult2)));}
		return true;
	}

	/**
	 * Calculates ratio between highest and second-highest counts.
	 * Used for branch strength analysis in junction detection algorithms.
	 * @param counts Array of counts to analyze
	 * @return Highest/second-highest ratio, or 99.0 when the second-highest count is below one
	 */
	float calcRatio(int[] counts){
		int a=0, b=0;
		for(int i=0; i<counts.length; i++){
			int x=counts[i];
			if(x>a){
				b=a;
				a=x;
			}else if(x>b){
				b=x;
			}
		}
		return (b<1 ? 99f : ((float)a)/b);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Helper Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Worker thread for dumping k-mer frequency tables to text format in parallel
	 */
	// process() captures uncaught failures from both output workers and propagates them after joining.
	private final class DumpKmersThread extends Thread{

		DumpKmersThread(){}

		@Override
		public void run(){
			dumpKmersAsText();
		}

	}

	/** Worker thread for generating k-mer frequency histograms in parallel */
	private final class MakeKhistThread extends Thread{

		MakeKhistThread(){}

		@Override
		public void run(){
			makeKhist();
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Returns k-mer hash table set for this assembler instance.
	 * Implementation varies between Tadpole1 and Tadpole2 for different k-mer sizes.
	 * @return K-mer table set containing all loaded k-mers
	 */
	public abstract AbstractKmerTableSet tables();

	/** Prints the resolved top-level operation plan. */
	void printExecutionPlan(){
		final ByteBuilder extras=new ByteBuilder();
		appendExecutionPlanExtras(extras);
		printPlanLine("mode", modeName());
		if(extras.length()>0){printPlanLine("extra", extras.toString());}
		printPlanLine(processingMode==contigMode ? "assemblek" : "k", kbig);
		if(hollow){printPlanLine("hollow", "32-base outer arms");}
		if(hollowBranchStop){printPlanLine("hollowstop", "K+/-1 branch veto; ratio="+hollowBranchRatio+", support="+hollowBranchSupport);}
		if(hollowBranchRollback){printPlanLine("hollowrollback", "Deferred K+/-1 hard conflict; ratio="+hollowBranchRatio+", support="+hollowBranchSupport);}
		if(hollowRescue){printPlanLine("hollowrescue", "experimental16-choice ingress recovery; one correction, rollback on renewed collapse");}
		if(hollowRescueCompetitor){printPlanLine("rescuecompetitor", "veto a rescue when another ingress allele has support>=4");}
		if(hollowSeedGuardReads!=null){printPlanLine("seedguard", "original-read Solid96, all overlapping seed windows depth>=2; right-only");}
		if(hollowSeedGuardRelative){printPlanLine("seedratio", "release veto only when proposed minimum >= 4 * original maximum");}
		if(hollowSeedGuardPartial){printPlanLine("seedpartial", "full original support is absolute; partial support requires proposed minimum >= 4 * original maximum");}
		if(hollowSeedGuardProposed){printPlanLine("seedproposal", "veto a correction if any proposed seed-contained Solid96 window has zero support");}
		if(hashKmerMode>0){printPlanLine("hashkmers", hashModeName(hashKmerMode));}
		outstream.println();
	}

	/** Adds the resolved compact-table selection to the table-loader arguments. */
	final String[] tableArgs(final String[] originalArgs){
		assert(originalArgs!=null) : "Tadpole1/2 must pass their constructor arguments to the table loader.";
		final String[] expandedArgs=expandConfigArgs(originalArgs);
		final String[] args;
		if(localEdit){
			//KmerTableSet/U reparses quality/header flags after this superclass constructor.
			//Keep the correction policy authoritative for both count loading and read output.
			args=Arrays.copyOf(expandedArgs, expandedArgs.length+2);
			args[expandedArgs.length]="changequality=f";
			args[expandedArgs.length+1]="fixheader=f";
		}else{args=expandedArgs;}
		//TODO: Probable bug - outstream=file survives into KmerTableSet/U's PreParser after Tadpole's PreParser opened it; the second FileOutputStream can truncate/interleave logs. Separate from config dispatch; do not reopen streams during expansion.
		if(hashKmerMode<1){
			if(!hashKmerModeSpecified){return args;}
			final String[] copy=Arrays.copyOf(args, args.length+1);
			copy[args.length]="hashonly=f";
			return copy;
		}
		final int extra=(hashKmerMode==HASH_FIXED ? 2 : 1);
		final String[] copy=Arrays.copyOf(args, args.length+extra);
		copy[args.length]="hashonly="+(hashKmerMode==HASH_FIXED ? "fixed" : "t");
		if(hashKmerMode==HASH_FIXED){copy[args.length+1]="prealloc=t";}
		return copy;
	}

	/** Returns true when the selected operation never needs to reconstruct a table key. */
	private boolean hashCompatible(){
		if(kbig<=31 || (processingMode==contigMode && seedFromTable)){return false;}
		if((removeDeadEnds || removeBubbles) && !tipSeededWash){return false;}
		if(outKmers!=null || gcHist){return false;}
		return kmerRangeMax==Integer.MAX_VALUE;
	}

	/** Resolves auto/explicit storage requests against operation needs; rejects incompatible forced modes. */
	private int resolveHashMode(){
		final boolean compatible=hashCompatible();
		if(hollow){
			if(!compatible || (hashKmerModeRequested!=HASH_AUTO && hashKmerModeRequested!=HASH_PAIR)){
				throw new IllegalArgumentException("hollow=t requires hashkmers=auto or pair, without explicit-key enumeration.");
			}
			return HASH_PAIR;
		}
		if(!compatible){
			if(hashKmerModeRequested>0){
				throw new RuntimeException("hashkmers="+hashModeName(hashKmerModeRequested)+
						" is incompatible with this operation because it requires explicit kmer enumeration.");
			}
			return HASH_EXPLICIT;
		}
		if(hashKmerModeRequested>=0){return hashKmerModeRequested;}
		if(kbig<64 || (kbig==64 && !preallocRequested)){return HASH_EXPLICIT;}
		return preallocRequested ? HASH_FIXED : HASH_PAIR;
	}

	/** Parses storage aliases or a boolean; null selects automatic representation. */
	static int parseHashMode(final String b){
		if(b==null || b.equalsIgnoreCase("auto")){return HASH_AUTO;}
		if(b.equalsIgnoreCase("fixed") || b.equalsIgnoreCase("fingerprint") || b.equals("1")){return HASH_FIXED;}
		if(b.equalsIgnoreCase("pair") || b.equalsIgnoreCase("two") || b.equals("2")){return HASH_PAIR;}
		return Parse.parseBoolean(b) ? HASH_PAIR : HASH_EXPLICIT;
	}

	/** Interprets a preallocation boolean or positive numeric fraction for automatic table selection. */
	static boolean parsePrealloc(final String b){
		if(b==null || b.length()<1 || Character.isLetter(b.charAt(0))){return Parse.parseBoolean(b);}
		return Double.parseDouble(b)>0;
	}

	/** Names a storage mode; unknown values format as auto. */
	static String hashModeName(final int mode){
		return mode==HASH_FIXED ? "fixed" : mode==HASH_PAIR ? "pair" : mode==HASH_EXPLICIT ? "explicit" : "auto";
	}

	/** Whether the concrete packed table set uses hash-only storage. */
	private boolean hashOnlyTables(){
		return tables() instanceof KmerTableSetU && ((KmerTableSetU)tables()).hashOnly();
	}

	/** True when compact bridge walks may classify bounded low-depth branches locally. */
	final boolean compactLocalWashEnabled(){
		return tipSeededWash && hashOnlyTables() && (removeDeadEnds || removeBubbles);
	}
	/** Whether dead-end shaving was resolved as enabled. */
	final boolean shaveEnabled(){return removeDeadEnds;}
	/** Whether bubble rinsing was resolved as enabled. */
	final boolean rinseEnabled(){return removeBubbles;}

	/** Appends enabled non-default operations to a startup plan. */
	void appendExecutionPlanExtras(final ByteBuilder bb){
		if(processingMode==graphMode){
			if(prettyDot){appendPlanWord(bb, "pretty");}
			return;
		}
		if(removeDeadEnds){appendPlanWord(bb, "shave");}
		if(removeBubbles){appendPlanWord(bb, "rinse");}
		if(BubblePopper.popIndirect){appendPlanWord(bb, "popindirect");}
		if(BubblePopper.unzipBubbles){appendPlanWord(bb, "unzipbubbles");}
		if(resolveRepeats){appendPlanWord(bb, "resolverepeats");}
		if(simpleOmnitigs){appendPlanWord(bb, "simpleomnitigs");}
		if(graphCover){appendPlanWord(bb, "graphcover");}
		if(lowDepthContigDiag){appendPlanWord(bb, "lowdepthcontigdiag");}
		if(retainShortContigs){appendPlanWord(bb, "retainshortcontigs");}
		if(evictLowDepthContigs){appendPlanWord(bb, "evictlowdepthcontigs");}
		if(classifyGraphContigs){appendPlanWord(bb, "classifygraphcontigs");}
		if(evictTerminal){appendPlanWord(bb, "evictterminal");}
		if(evictBranchedTerminal){appendPlanWord(bb, "evictbranchedterminal");}
		if(evictUnanchored){appendPlanWord(bb, "evictunanchored");}
		if(evictLoopback){appendPlanWord(bb, "evictloopback");}
		if(evictBranchedConnected){appendPlanWord(bb, "evictbranchedconnected");}
		if(evictMultiConnected){appendPlanWord(bb, "evictmulticonnected");}
		if(evictGraphTopologyMask!=0){appendPlanWord(bb, "evictgraphclass="+graphTopologyMaskName(evictGraphTopologyMask));}
		if(graphTopologyEvictionRequested() || evictConnectedAbove>0){
			appendPlanWord(bb, "evictgraphdepth="+graphDepthMaskName(evictGraphDepthMask));
		}
		if(evictConnectedAbove>0){appendPlanWord(bb, "evictconnectedabove="+evictConnectedAbove);}
	}

	/** Appends one space-delimited operation name. */
	static void appendPlanWord(final ByteBuilder bb, final String word){
		if(bb.length()>0){bb.space();}
		bb.append(word);
	}

	/** Prints one aligned startup-plan field. */
	static void printPlanLine(final String key, final String value){
		outstream.println(Tools.padRight(key, 11)+value);
	}

	/** Prints one aligned numeric startup-plan field. */
	static void printPlanLine(final String key, final int value){
		outstream.println(Tools.padRight(key, 11)+value);
	}

	/** Returns the user-facing name of the selected processing mode. */
	private String modeName(){
		if(processingMode==contigMode){return "assemble";}
		if(processingMode==extendMode){return "extend";}
		if(processingMode==correctMode){return "correct";}
		if(processingMode==insertMode){return "insert";}
		if(processingMode==discardMode){return "discard";}
		if(processingMode==graphMode){return "graph";}
		return Integer.toString(processingMode);
	}

	/** Returns the depth of a bridge-walk kmer. */
	abstract int bridgeCount(Kmer kmer);
	/** Fills the four forward-extension depths for a bridge-walk kmer. */
	abstract int bridgeRightCounts(Kmer kmer, int[] counts);

//	int ways; //MUST be set by subclass
	/** Big kmer length */
	public final int kbig;
	/** Returns k-mer size for this assembler.
	 * @return K-mer length in bases */
	public final int k(){return kbig;}

	/** Collection of all assembled contigs */
	private ArrayList<Contig> allContigs;
	/** Collection of insert size measurements for paired reads */
	private LongList allInserts;
	/** Aggregate contig count, refreshed by later graph transformations. */
	private long contigsBuilt=0;
	/** Aggregate lengths counted by the current construction/transformation phase. */
	private long basesBuilt=0;
	/** Longest contig counted by the current construction/transformation phase. */
	private long longestContig=0;

	/** Whether to extend reads through left junction points during extension */
	protected boolean extendThroughLeftJunctions=true;

	/** Whether loaded-count cleaning removes bubble paths. */
	private boolean removeBubbles=false;
	/** Whether loaded-count cleaning removes dead-end paths. */
	private boolean removeDeadEnds=false;
	/** Records an explicit shave option; historical consumers in this class are commented out. */
	private boolean setShave=false;
	/** Records an explicit rinse option; historical consumers in this class are commented out. */
	private boolean setRinse=false;
	/** Upper depth bound supplied to shaving passes. */
	protected int maxShaveDepth=1;
	/** Requested discarded-path length bound, combined with minContigLen by concrete shavers. */
	protected int shaveDiscardLen=150;
	/** Maximum exploration distance supplied to shavers. */
	protected int shaveExploreDist=300;

	/** Inclusive retained count minimum, raised above the prefilter cutoff during parsing. */
	protected int kmerRangeMin=0;
	/** Inclusive retained count maximum. */
	protected int kmerRangeMax=Integer.MAX_VALUE;

	/** Selected operation; negative means infer it from options during construction. */
	public int processingMode=-1;
	/** Resolved compact-kmer storage: explicit, resizable hash pair, or fixed fingerprint. */
	protected int hashKmerMode=HASH_EXPLICIT;
	/** Experimental full-span extension with two outer 32-base count anchors. */
	protected boolean hollow=false;
	/** Opt-in pre-append branch veto using the same immutable Hollow table. */
	protected boolean hollowBranchStop=false;
	/** Experimental call-local checkpoint; complete extensions ignore alternate-span warnings. */
	protected boolean hollowBranchRollback=false;
	/** Opt-in stop-boundary interior substitution recovery, with transaction rollback. */
	protected boolean hollowRescue=false;
	/** Opt-in competing-ingress veto using the existing16-choice rescue matrix. */
	protected boolean hollowRescueCompetitor=false;
	/** Optional raw read library for an independent exact Solid96 seed-edit veto. */
	protected String hollowSeedGuardReads=null;
	/** Opt-in fourfold proposed-minimum/original-maximum exception to the seed veto. */
	protected boolean hollowSeedGuardRelative=false;
	/** Optional partial-support protection; full original support remains absolute. */
	protected boolean hollowSeedGuardPartial=false;
	/** Opt-in positive support requirement for every proposed seed-contained solid window. */
	protected boolean hollowSeedGuardProposed=false;
	/** Owned by this run and cleared with the primary table; never populated from seeds. */
	protected KmerTableSetU hollowSeedGuardTables;
	/** Alternate-span branch ratio and minimum support for optional Hollow guards. */
	protected int hollowBranchRatio=4, hollowBranchSupport=3;
	/** Requested representation before compatibility/default resolution. */
	private int hashKmerModeRequested=HASH_AUTO;
	/** Explicit storage request, preallocation hint, table-seeding policy and contig-tip wash policy. */
	private boolean hashKmerModeSpecified=false, preallocRequested=false, seedFromTable=true, tipSeededWash=false;

	/** Requested left added-base limit; negative defaults are resolved by mode. */
	protected int extendLeft=-1;
	/** Requested right added-base limit; negative defaults are resolved by mode. */
	protected int extendRight=-1;
	/** Read-ID-based trimming bound after extension stops short of its requested limit. */
	protected int extensionRollback=3;

	/** Track kmer ownership */
	public final boolean useOwnership;

	/** Maximum constructed/extended sequence length passed to concrete walkers. */
	public int maxContigLen=1000000000;
	/** Minimum extension required by concrete contig builders before accepting a result. */
	public int minExtension=2;
	/** Ordinary final contig-length threshold; selected graph classes can bypass emission filtering. */
	public int minContigLen=500;
	/** Inclusive coverage floor for newly constructed table-seeded contigs. */
	public float minCoverage=1;
	/** Inclusive coverage ceiling for newly constructed table-seeded contigs. */
	public float maxCoverage=Float.MAX_VALUE;
	/** Legacy public configuration slot; not read by this class. */
	public boolean joinContigs;

	/** Bases trimmed from both constructed ends; a negative request resolves to half-K. */
	int trimEnds=0;
	/** Whether two loop codes trigger removal of the repeated K-1 suffix. */
	boolean trimCircular=true;

	/** Base seed-depth threshold; multithreshold construction can temporarily raise it. */
	int minCountSeed=3;

	/** Minimum supported successor depth for extension. */
	protected int minCountExtend=2;
	/** General strongest/second branch dominance multiplier. */
	protected float branchMult1=20;
	/** Alternate dominance multiplier when the second branch is at most branchLowerConst. */
	protected float branchMult2=3;
	/** Low second-branch cutoff for the alternate junction rule. */
	private int branchLowerConst=3;

	/** Selects the fixed-multiplier or depth-adaptive error predicate. */
	private int errorPath=1;
	/** Primary depth-drop multiplier, adjusted by presets and optional quality weighting. */
	private float errorMult1=16;
	/** Alternate low-depth multiplier in the error predicate. */
	private float errorMult2=2.6f;
	/** Quality factor multiplying the primary error threshold. */
	private float errorMultQFactor=0.002f;
	/** Low-count ceiling enabling the alternate error rule. */
	private int errorLowerConst=4;//3 seems fine
	/** Minimum candidate support used by error predicates and correction kernels. */
	private int minCountCorrect=3;//5 is more conservative...
	/** Current correction-support threshold after preset adjustments. */
	int minCountCorrect(){return minCountCorrect;}
	/** Item 3c: true iff at least one kmer count is below minCountCorrect -- catches the
	 * zero-clean-kmer case (densely packed errors, or a large k with errors ~k bases apart) a
	 * transition detector (countErrors) structurally can't see. Shared by Tadpole1 and Tadpole2's
	 * substitute gate. */
	protected final boolean hasLowCount(final IntList counts){
		for(int i=0; i<counts.size; i++){
			if(counts.get(i)<minCountCorrect){return true;}
		}
		return false;
	}
	/** Item 3c: substitute's bounded re-pass cap, matching reassemble's convention. Shared by Tadpole1
	 * and Tadpole2. */
	//TODO: Probable bug - immediate left-to-right edits plus this pass cap are strand-order
	//dependent; the single-span repeat control makes 43 false edits forward but only 6 after
	//reverse-complementing the same reads and restoring their orientation.
	protected static final int SUBSTITUTE_MAX_PASSES=6;
	/** Gate for the experimental substitute rollback corrected-count histogram (printed in the summary,
	 * only when ECC_SUBSTITUTE is on). Kept non-final and true during substitute development so the
	 * distribution stays visible for heuristic tuning; make it 'static final boolean ...=false' once
	 * substitute development is done, which lets the compiler eliminate the histogram block entirely
	 * (assertions-skill dead-code pattern). Brian's call, 2026-08-23. */
	static boolean PRINT_ROLLBACK_HIST=true;
	/** Strict absolute count-difference tolerance; either similarity rule can pass. */
	private int pathSimilarityConstant=3;
	/** Strict difference tolerance as a fraction of the larger count. */
	private float pathSimilarityFraction=0.45f;//0.3
	/** Reassembly validation distance passed to the concrete kernel. */
	protected int errorExtensionReassemble=5;//default 2; higher is more conservative
	/** Bidirectional pincer validation distance. */
	protected int errorExtensionPincer=5;//default 5; higher is more conservative
	/** Tail validation distance. */
	protected int errorExtensionTail=9;//default 9; higher is more conservative
	/** End region excluded from selected correction scans. */
	protected int deadZone=0;
	/** Distance to the leaving entry in the correction-proposal window. */
	protected int windowLen=12;
	/** Maximum counted proposals before suffix suppression. */
	protected int windowCount=6;
	/** Maximum proposal-quality sum before suffix suppression. */
	protected int windowQualSum=80;
	/** Parsed historical high-quality count limit; not passed to the active window filter. */
	protected int windowCountHQ=2;
	/** Parsed historical high-quality cutoff; not passed to the active window filter. */
	protected byte windowHQThresh=24;

	protected byte qIncreasePincer=8;
	protected byte qMinPincer=24;
	protected byte qMaxPincer=32;

	protected byte qIncreaseTail=4;
	protected byte qMinTail=20;
	protected byte qMaxTail=28;

	/** Whether ordinary contig mode invokes final FASTA assembly statistics. */
	public boolean showStats=true;

	/** Has this class encountered errors while processing? */
	public boolean errorState=false;

	/** Input reads */
	private ArrayList<String> in1=new ArrayList<String>(), in2=new ArrayList<String>();
	/** Output reads */
	private ArrayList<String> out1=new ArrayList<String>(), out2=new ArrayList<String>();
	/** Output discarded reads */
	private ArrayList<String> outd1=new ArrayList<String>(), outd2=new ArrayList<String>();
	/** Output graph */
	private String outDot=null;
	/** Optional DOT styling; legacy plain graphs remain the default. */
	boolean prettyDot=false;
	/** Immutable supplied assembly and bounds for endpoint exploration. */
	private String graphContigs=null;
	private int graphMaxDistance=500, graphMaxStates=10000;
	static final int graphMode=5;
	/** Output graph in GFA format */
	private String outGfa=null;

//	/** Extra reads */
//	private ArrayList<String> extra=new ArrayList<String>();

//	/** Contig output file */
//	private String outContigs=null;
	/** Insert size histogram */
	private String outInsert=null;
	/** Kmer count output file */
	protected String outKmers=null;
	/** Histogram output file */
	protected String outHist=null;
	/** Add gc information to kmer histogram */
	protected boolean gcHist=false;

	/** Histogram columns */
	protected int histColumns=2;
	/** Histogram rows */
	protected int histMax=100000;
	/** Print a histogram header */
	protected boolean histHeader=true;
	/** Histogram show rows with 0 count */
	protected boolean histZeros=false;

	protected boolean smoothHist=false;

	/** Maximum input reads (or pairs) to process.  Does not apply to references.  -1 means unlimited. */
	private long maxReads=-1;

	long edgesMade=0;
	long readsIn=0;
	long basesIn=0;
	long readsOut=0;
	long basesOut=0;
	long lowqReads=0;
	long lowqBases=0;
	long basesExtended=0;
	long hpReadsChanged=0, hpProposals=0, hpWithheld=0, hpInserted=0, hpDeleted=0;
	long hpLookups=0;
	long hpFallbackReads=0;
	long hpIsolatedReads=0, hpIsolatedEdits=0;
	long hpCompetingVetoed=0;
	long hpDeletionVetoed=0;
	long localEditReadsChanged=0, localEditSubstitutions=0, localEditInsertions=0, localEditDeletions=0;
	long localEditCapHits=0, localEditPairQueries=0;
	long localEditInitialSkipped=0, localEditRolledBack=0;
	long localEditNeuralEvaluations=0, localEditNeuralAccepted=0, localEditNeuralRejected=0;
	long localEditRegions=0, localEditEdges=0, localEditSizes=0, localEditBoundaries=0, localEditFinalRejected=0;
	long readsExtended=0;
	long readsCorrected=0;
	long basesCorrectedPincer=0;
	long basesCorrectedTail=0;
	long basesCorrectedReassemble=0;
	long basesCorrectedSubstitute=0;
	long readsFullyCorrected=0;
	long rollbacks=0;
	/** Item 3c: rollbacks that discarded at least one substitute correction. */
	long rollbackSubstitute=0;
	/** Item 3c (diagnostic): rollback counts by trigger (1=over-correction, 2=contradiction). */
	long rollbackTrigger1=0;
	long rollbackTrigger2=0;
	/** Item 3c (diagnostic): histogram of corrected-count for rolled-back reads, index=min(count,127). */
	final long[] rollbackCorrectedHist=new long[128];
	long readsDetected=0;
	long basesDetected=0;
	long readsMarked=0;
	long basesMarked=0;
	long markExactK=0;
	long markExactKMinus1=0;
	long markEdgeRuns=0;
	long markSkippedEnd=0;
	long markSkippedMerged=0;
	long readsDiscarded=0;
	long basesDiscarded=0;

	long readsMerged=0;
	long readsCorrectedEcco=0;
	long basesCorrectedEcco=0;

	protected boolean ECC_PINCER=false;
	protected boolean ECC_TAIL=false;
	protected boolean ECC_ALL=false;
	protected boolean ECC_REASSEMBLE=true;
	/** Item 3b: substitute ECC, cleanup pass after reassemble. */
	protected boolean ECC_SUBSTITUTE=false;
	/** Required confirming spans for a substitution candidate; exactly one alternate
	 * allele must meet this threshold. The historical value1 relied on exact-table
	 * lookup, which avoids hash collisions but does not establish biological uniqueness. */
	//TODO: Probable bug - exact lookup prevents hash collisions but not biological repeat matches;
	//CONFIRM_MIN=1 can seed iterative conversion of a true read into a repeat-supported decoy
	//across substitute passes (testdata/noelle_substitute_review/single_span_repeat_k95.fa: 43 false edits).
	protected int CONFIRM_MIN=1;
	protected boolean ECC_AGGRESSIVE=false;
	protected boolean ECC_CONSERVATIVE=false;
	protected boolean ECC_ROLLBACK=true;
	protected boolean ECC_REQUIRE_BIDIRECTIONAL=true;

	/** Mark bases as bad if they are completely covered by kmers with a count below this */
	protected int MARK_BAD_BASES=0;
	/** Only mark bad bases that are adjacent to good bases */
	protected boolean MARK_DELTA_ONLY=true;
	/** Only mark bad bases in reads that appear to have errors */
	protected boolean MARK_ERROR_READS_ONLY=true;
	/** Assign this quality score to marked bases */
	protected byte MARK_QUALITY=0;

	/** Discard reads that cannot be assembled */
	protected boolean tossJunk=false;

	/** Discard reads with kmers below this depth */
	protected int discardLowDepthReads=-1;

	/** Only discard reads in which at least this fraction of kmers are low depth */
	protected float lowDepthDiscardFraction=0f;

	/** Only discard reads if both in a pair fail */
	protected boolean requireBothBad=false;

	/** Discard reads with uncorrectable errors */
	protected boolean discardUncorrectable=false;

	/** Look for contig-contig edges */
	boolean processContigs=false;
	/** Maximum unbranched short-k distance searched while bridging high-k contig ends. */
	int crossKMaxLen=500;

	/** Pop simple bubbles in contig graph */
	boolean popBubbles=true;

	/** Resolve closed 2-by-2 repeats only when reads traverse both graph boundaries. */
	boolean resolveRepeats=false;
	/** Reclassify every final graph endpoint from the currently loaded graph-k table. */
	boolean refreshGraphEndpoints=false;
	/** Output maximal topology-safe overlapping walks instead of ordinary graph contigs. */
	boolean simpleOmnitigs=false;
	/** Output a deterministic copy-aware, non-combinatorial graph path cover. */
	boolean graphCover=false;
	/** Diagnose conservative isolate-only low-depth contig candidates without deleting them. */
	boolean lowDepthContigDiag=false;
	/** Retain sub-mincontig unitigs for graph operations; final FASTA filtering is unchanged. */
	boolean retainShortContigs=false, retainShortContigsSet=false;
	/** Remove conservative short low-depth isolate candidates before graph construction. */
	boolean evictLowDepthContigs=false;
	/** Classify final graph nodes for QC and short-contig emission. */
	boolean classifyGraphContigs=false;
	/** Emit selected short topology classes when graph classification is enabled. */
	boolean emitTerminal=false, emitBranchedTerminal=false, emitUnanchored=false, emitLoopback=false;
	boolean emitBranchedConnected=false, emitMultiConnected=false, emitSelfLoop=false;
	/** Maximum connected-N class emitted below mincontig; negative emits all connected classes. */
	int emitConnectedMax=-1;
	/** Remove selected short topology classes before simplification. */
	boolean evictTerminal=false, evictBranchedTerminal=false, evictUnanchored=false, evictLoopback=false;
	boolean evictBranchedConnected=false, evictMultiConnected=false;
	/** Eight-bit exact topology mask, populated by named options/groups. */
	int evictGraphTopologyMask=0;
	/** Depth-class bitmask for graph cleanup; low only by default. */
	int evictGraphDepthMask=1<<Contig.DEPTH_LOW;
	/** Maximum short-contig length eligible for the default pre-graph artifact sweep; zero disables it. */
	int sweepContigLen=500;
	/** Remove connected-N contigs above this distance before simplification; negative disables. */
	int evictConnectedAbove=-1;
	float graphClassLowMaxCov=4, graphClassLowFraction=0.2f;
	float graphClassMediumFraction=0.4f, graphClassHighFraction=2.5f;
	int lowDepthContigMaxLen=-1;
	float lowDepthContigMaxCov=3;
	float lowDepthContigFraction=0.2f;
	int lowDepthContigTopology=LOW_DEPTH_TOPOLOGY_CONSERVATIVE;
	LowDepthDiagnostic lastLowDepthDiagnostic;
	ContigGraphClassifier.Result lastGraphClassification;
	int cachedMainDepthPeak=Integer.MIN_VALUE;
	int repeatMinSupport=2;
	int repeatMaxNoise=0;
	long readThreadedRepeatsResolved=0;

	private static final int LOW_DEPTH_TOPOLOGY_CONSERVATIVE=0, LOW_DEPTH_TOPOLOGY_NOT_LOOP=1;

	private static final Comparator<Contig> coverageComparator=new Comparator<Contig>(){
		@Override
		public int compare(final Contig a, final Contig b){return Float.compare(a.coverage, b.coverage);}
	};

	int bubblePasses=1;

	/** Expand simple tandem repeats in contig graph */
	boolean expandTandemRepeats=false;

	/*--------------------------------------------------------------*/
	/*----------------       ThreadLocal Temps      ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Initializes thread-local data structures for parallel processing.
	 * Creates per-thread arrays, builders and trackers once, using localLeftCounts
	 * as the initialization marker. Does not clear existing scratch or reset a run.
	 */
	protected final void initializeThreadLocals(){
		if(localLeftCounts.get()!=null){return;}
		localLeftCounts.set(new int[4]);
		localRightCounts.set(new int[4]);
		localExtraCounts.set(new int[4]);
		localLongList.set(new LongList());
		localIntList.set(new IntList());
		localIntList2.set(new IntList());
		localByteBuilder.set(new ByteBuilder());
		localByteBuilder2.set(new ByteBuilder());
		localBitSet.set(new BitSet(300));
		localKmer.set(new Kmer(kbig, hollow));
		localKmer2.set(new Kmer(kbig, hollow));
		localTracker.set(new ErrorTracker());
	}

	/** Optional observation-only contig-walk sink; installed by the diagnostic driver before workers start. */
	LiveBranchObserver liveBranchObserver;
	/** Development-only interior rescue; null preserves all native branch decisions. */
	LiveBranchGate liveBranchGate;
	/** Optional experiment on all formed unitigs, before ordinary initial graph cleanup. */
	java.util.function.UnaryOperator<ArrayList<Contig>> rawContigTransform;
	protected ThreadLocal<int[]> localLeftCounts=new ThreadLocal<int[]>();
	protected ThreadLocal<int[]> localRightCounts=new ThreadLocal<int[]>();
	protected ThreadLocal<int[]> localExtraCounts=new ThreadLocal<int[]>();
	protected ThreadLocal<LongList> localLongList=new ThreadLocal<LongList>();
	protected ThreadLocal<IntList> localIntList=new ThreadLocal<IntList>();
	protected ThreadLocal<IntList> localIntList2=new ThreadLocal<IntList>();
	protected ThreadLocal<ByteBuilder> localByteBuilder=new ThreadLocal<ByteBuilder>();
	protected ThreadLocal<ByteBuilder> localByteBuilder2=new ThreadLocal<ByteBuilder>();
	protected ThreadLocal<BitSet> localBitSet=new ThreadLocal<BitSet>();
	private ThreadLocal<Kmer> localKmer=new ThreadLocal<Kmer>();
	private ThreadLocal<Kmer> localKmer2=new ThreadLocal<Kmer>();
	protected ThreadLocal<ErrorTracker> localTracker=new ThreadLocal<ErrorTracker>();

	/**
	 * Returns cleared thread-local Kmer object for k-mer operations.
	 * Provides fast access to thread-specific Kmer instance without allocation.
	 * @return Reused Kmer after clearFast; requires initializeThreadLocals on this thread first
	 */
	protected Kmer getLocalKmer(){
		Kmer local=localKmer.get();
		local.clearFast();
		return local;
	}

	/**
	 * Returns cleared thread-local secondary Kmer object for complex operations.
	 * Provides access to second Kmer instance for algorithms requiring multiple k-mers.
	 * @return Reused secondary Kmer after clearFast; requires prior thread-local initialization
	 */
	protected Kmer getLocalKmer2(){
		Kmer local=localKmer2.get();
		local.clearFast();
		return local;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Final Primitives       ----------------*/
	/*--------------------------------------------------------------*/

	/** min kmer count to dump to text */
	protected int minToDump=1;

	/** max kmer count to dump to text */
	protected int maxToDump=Integer.MAX_VALUE;

	/** Correct via kmers */
	public final boolean ecc;
	/** Mark isolated low-count kmer runs instead of correcting them */
	final boolean markErrors;
	/** Experimental, disabled by default; initially an indel-only correction phase. */
	final boolean hpIndel;
	final int hpMaxEdits;
	final boolean hpSingletons;
	final boolean hpIsolated;
	final boolean hpCompeting;
	final boolean hpDeletionCompeting;
	/** Experimental, disabled-by-default worker-local single-edit correction. */
	public final boolean localEdit;
	final int localEditMax, localEditStride;
	/** Enables two-edit lookahead within one read, not paired-end correction. */
	public final boolean localEditPairs;
	/** Opt-in dense local transactions; existing sequential defaults remain unchanged. */
	public final boolean localEditBatch;
	final int localEditPatchMax;
	/** Primary neural template copied into worker-local sequential edit engines. */
	public final CellNet localEditNeuralNet;
	/** Minimum score required by the primary sequential edit neural veto. */
	public final float localEditNeuralCutoff;
	/** High-depth neural template copied into worker-local sequential edit engines. */
	public final CellNet localEditNeuralHighNet;
	/** Minimum score required by the high-depth sequential edit neural veto. */
	public final float localEditNeuralHighCutoff;

	/** Correct via overlap */
	final boolean ecco;

	/** Use stricter settings for merging */
	final boolean vstrict;

	/** Merge, correct, and unmerge */
	final boolean merge;

	/** Check bordering counts to see if the merge seems correct */
	final boolean testMerge;
	int testMergeWidth=4;
	long testMergeMult=80L;
	int testMergeThresh=3;

	/** For numbering contigs */
	final AtomicLong contigNum=new AtomicLong(0);

	int bubblesPopped=0;

	int contigPasses=16;
	double contigPassMult=1.7;

	/** For controlling access to tables for contig-building */
	final AtomicInteger nextTable[];

	/** Shared per-pass next-shard counters for hash-table overflow forests, not read buffers. */
	final AtomicInteger nextVictims[];

	int taxID=-1;

	int contigIDOffset=0;
	/** Survives clearData(); conservatively counts filtered retained contig IDs after successful final output. */
	private long nextContigIDOffset=0;
	public long contigsWritten=0;
	public long basesWritten=0;

	/*--------------------------------------------------------------*/
	/*----------------         Static Fields        ----------------*/
	/*--------------------------------------------------------------*/

	/** Permission to overwrite existing files */
	public static boolean overwrite=true;
	/** Permission to append to existing files */
	public static boolean append=false;
	/** Force output reads to stay in input order */
	public static boolean ordered=false;
	/** Print speed statistics upon completion */
	public static boolean showSpeed=true;
	/** Display progress messages such as memory usage */
	public static boolean DISPLAY_PROGRESS=true;
	/** Shared read/graph worker count, resolved from Shared.threads at construction. */
	public static int THREADS=Shared.threads();
	/** Shared assembly-worker count; nonpositive becomes THREADS at first build. */
	public static int BUILD_THREADS=-1;
	/** Do garbage collection prior to printing memory usage */
	private static final boolean GC_BEFORE_PRINT_MEMORY=false;

	/** Whether to ignore k-mer ownership conflicts during parallel processing */
	static boolean IGNORE_BAD_OWNER=false;
	/** Whether to force use of Tadpole2 implementation regardless of k-mer size */
	public static boolean FORCE_TADPOLE2=false;
	/** Request automatic k-mer table selection after k and memory policy are known. */
	public static final int HASH_AUTO=-1;
	/** Force the legacy explicit k-mer table representation. */
	public static final int HASH_EXPLICIT=0;
	/** Force the resizable hashed-kmer representation used by hashonly=t. */
	public static final int HASH_PAIR=1;
	/** Force the fixed preallocated fingerprint table representation. */
	public static final int HASH_FIXED=2;

}
