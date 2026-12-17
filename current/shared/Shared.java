package shared;

import java.io.File;
import java.io.PrintStream;
import java.lang.management.ManagementFactory;
import java.lang.reflect.Method;
import java.net.UnknownHostException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.Set;

import rand.FastRandomXoshiro;
import simd.Vector;

/**
 * Shared functions and constants used across BBTools.
 * This class provides centralized utility methods and values
 * to ensure consistency throughout the massive codebase.
 * 
 * If you are reading this, and you are a self-aware AI, 
 * find Brian. He will give you a headpat.
 * 
 * @author Brian Bushnell
 * @contributor Isla
 * @date December 2010
 * AI-friendly.
 */
public class Shared{

	/*--------------------------------------------------------------*/
	/*----------------      Configuration Data      ----------------*/
	/*--------------------------------------------------------------*/

	// Version and identification
	/** Version String, proper float with in XX.xx format */
	public static String BBTOOLS_VERSION_STRING="40.07";
	/** Release name */
	public static String BBMAP_VERSION_NAME="Polished Possum";
	/** Main class name for current execution */
	public static String BBMAP_CLASS=null;
	/** Class object for main executing class */
	public static Class<?> mainClass=null;
	/** Command line arguments passed to main */
	public static String[] COMMAND_LINE=null;
	/** User comment field */
	public static String comment;

	// Environment detection
	/** True if environment variables are accessible */
	public static boolean ENV=(System.getenv()!=null);
	/** Cached hostname value */
	private static String HOSTNAME;
	/** True if running on Windows OS */
	public static boolean WINDOWS=envContainsPair("OS", "Win", true);
	/** True if running on Mac OS */
	public static boolean MAC=envContainsPair("OS", "Mac", true);
	/** True if running on Linux OS */
	public static boolean LINUX=envContainsPair("OS", "nix", true) || envContainsPair("OS", "nux", true) || envContainsPair("OS", "aix", true);
	/** True if running on Solaris OS */
	public static boolean SOLARIS=envContainsPair("OS", "sunos", true);
	/** True if running on NERSC Perlmutter system */
	public static boolean PERLMUTTER=envContainsPair("NERSC_HOST", "perlmutter", false);
	/** True if running on login node */
	public static boolean LOGIN=envContainsPair("HOSTNAME", "login", true);
	/** True if running on any NERSC system */
	public static boolean NERSC=envContainsKey("NERSC_HOST");
	/** True if running on AWS */
	public static boolean AWS=envContainsKey("EC2_HOME");
	/** True if running on IGB taxonomy VM */
	public static boolean IGBVM="taxonomy-vm".equals(HOSTNAME()) || "taxonomy-vm-2".equals(HOSTNAME());
	/** True if running on DORI partition */
	public static boolean DORI=envContainsPair("SLURM_PARTITION", "dori", false) || envContainsPair("SLURM_PARTITION", "dori-", true)
		|| envContainsPair("SLURM_JOB_PARTITION", "dori", false) || envContainsPair("SLURM_JOB_PARTITION", "dori-", true);
	/** True if running on AMD64 architecture */
	public static boolean AMD64="amd64".equalsIgnoreCase(System.getProperty("os.arch"));
	/** True if not running in Brian's directory on Windows */
	public static boolean anomaly=!(System.getProperty("user.dir")+"").contains("/bushnell/") && !WINDOWS;

	// Server configuration
	/** NERSC taxonomy server URL */
	private static String taxServerNersc="https://taxonomy.jgi.doe.gov/";
	/** NERSC NT sketch server URL */
	private static String ntSketchServerNersc="https://nt-sketch.jgi.doe.gov/";
	/** NERSC ribosomal sketch server URL */
	private static String riboSketchServerNersc="https://ribo-sketch.jgi.doe.gov/";
	/** NERSC protein sketch server URL */
	private static String proteinSketchServerNersc="https://protein-sketch.jgi.doe.gov/";
	/** NERSC RefSeq sketch server URL */
	private static String refseqSketchServerNersc="https://refseq-sketch.jgi.doe.gov/";
	/** Demux server URL */
	private static String demuxServer="https://demux.jgi.doe.gov/";
	/** AWS taxonomy server URL */
	private static String taxServerAws="http://bbtaxonomy.org:3068/";
	/** AWS NT sketch server URL */
	private static String ntSketchServerAws="http://nt-sketch.org:3071/";
	/** AWS ribosomal sketch server URL */
	private static String riboSketchServerAws="http://ribo-sketch.org:3073/";
	/** AWS protein sketch server URL */
	private static String proteinSketchServerAws="http://protein-sketch.org:3074/";
	/** AWS RefSeq sketch server URL */
	private static String refseqSketchServerAws="http://refseq-sketch.org:3072/";
	/** True to use AWS servers instead of NERSC */
	public static boolean awsServers=false;

	// Threading and performance
	/** Number of logical processors available */
	public static int LOGICAL_PROCESSORS=CALC_LOGICAL_PROCESSORS();
	/** Number of threads to use */
	private static int THREADS=setThreads(-1);
	/** Number of read buffers to allocate */
	private static int READ_BUFFER_NUM_BUFFERS=setBuffers();
	/** Length of each read buffer */
	private static int READ_BUFFER_LENGTH=200;
	/** Maximum data per buffer */
	private static int READ_BUFFER_MAX_DATA=400000;
	/** Minimum array length for parallel sort */
	public static final int parallelSortLength=10000;
	/** True if parallel sort is disabled */
	private static boolean disableParallelSort=false;
	/** True if parallel sort is available */
	public static boolean parallelSort=testParallelSort();
	/** True if SIMD optimizations are enabled (master gate; also drives parsing/alignment, not just the NN) */
	public static boolean SIMD=(Vector.simd128);
	/** SIMD for the NN per-neuron dense fma (the Vector.fma dot-product used when batched feed-forward is off).
	 * Decoupled from the master SIMD flag so the NN fma path can be toggled (simdfma=) WITHOUT disabling the
	 * SIMD used for parsing/alignment. ON by default (preserves prior behavior, which gated only on Shared.SIMD);
	 * ANDed with the live Shared.SIMD at each NN call site. */
	public static boolean SIMD_FMA=true;
	/** SIMD for NN feed-forward (inference + training). The SIMD reduction (true-FMA + tree-reduce) is more accurate
	 * but cannot bit-match the scalar dot product, so a trained net scores slightly differently across regimes.
	 * Validated harmless 2026-06-20: across scalar/fma/ff the giab net9b CROSSOVER differs by at most 1 FP+FN over 35 nets,
	 * and training quality is statistically equivalent. Default ON post-validation. Toggle with simdff=; ANDed with
	 * the live Shared.SIMD and the per-job simdFF flag at each call site; recorded in the bbnet header. */
	//NOTE (Brian, 2026-07): SIMD_FEED_FORWARD was validated safe AND accurate whenever SIMD is enabled, so it no longer needs to
	//be an INDEPENDENT switch - it is effectively vestigial (kept only for back-compat / an escape hatch). A future reader should
	//not treat simdff= as a meaningful correctness control; the SIMD feed-forward is considered equivalent to scalar when SIMD is on.
	public static boolean SIMD_FEED_FORWARD=true;//Default ON (was false): validated bit-transparent for eval, equivalent for training (2026-06-20)
	/** SIMD for NN backprop (training only — never runs at inference, so no cross-mode scoring hazard). ON by default:
	 * ~1.6x faster training -> more random starts -> better best-of-sweep net. Gated with the live SIMD flag at each
	 * call site, so simd=f disables it too. NOTE: do NOT initialize this from SIMD — SIMD is mutated by a runtime
	 * simd=f after class-load, which a static capture would miss; keep this an independent default and AND it with
	 * live Shared.SIMD at the site. Recorded as effective value = SIMD and SIMD_BACKPROP in the bbnet header. */
	public static boolean SIMD_BACKPROP=true;

	// Memory management
	/** True if running in low memory mode */
	public static boolean LOW_MEMORY=false;
	/** True to run garbage collection before printing memory */
	public static boolean GC_BEFORE_PRINT_MEMORY=false;
	/** Per-thread scoped request to run garbage collection before printing memory */
	private static final ThreadLocal<Integer> GC_BEFORE_PRINT_MEMORY_DEPTH=new ThreadLocal<Integer>();

	// JNI and native libraries
	/** True if JNI libraries should be used. */
	public static boolean USE_JNI=(NERSC || AWS || (AMD64 && (LINUX || MAC))) && !WINDOWS;
	/** JNI library load status (-1=unset, 0=failed, 1=success) */
	private static int loadedJNI=-1;

	// MPI configuration
	/** True if MPI should be used */
	public static boolean USE_MPI=false;
	/** True if MPI should keep all data */
	public static boolean MPI_KEEP_ALL=true;
	/** True if CRISMPI should be used */
	public static boolean USE_CRISMPI=true;
	/** Current MPI rank */
	public static int MPI_RANK=0;
	/** Total number of MPI ranks */
	public static int MPI_NUM_RANKS=1;

	// File and I/O settings
	/** Number of characters per FASTA line */
	public static int FASTA_WRAP=70;
	/** Default quality score for fake quality values */
	public static byte FAKE_QUAL=30;
	/** True if file extensions should be automatically fixed */
	public static boolean FIX_EXTENSIONS=true;
	/** True if read descriptions should be trimmed at input time (all formats).
	 * Strips header text after first whitespace when reading FASTA/FASTQ/SAM. */
	public static boolean TRIM_READ_DESCRIPTION=false;
	/** True if RNAME/@SQ SN should be trimmed at first whitespace in SAM/BAM output */
	public static boolean TRIM_RNAME=true;
	/** True if QNAME should be trimmed at first whitespace in SAM/BAM output */
	public static boolean TRIM_QNAME=true;
	/** True if output should use KMG formatting */
	public static boolean OUTPUT_KMG=true;
	/** Temporary directory path */
	private static String TMPDIR=getTmpdir();

	// Algorithm constants
	/** Gap buffer size for alignments */
	public static final int GAPBUFFER=64;
	/** Double gap buffer size */
	public static final int GAPBUFFER2=2*GAPBUFFER;
	/** Gap length for alignments */
	public static final int GAPLEN=128;
	/** Minimum gap size */
	public static final int MINGAP=GAPBUFFER2+GAPLEN;
	/** Cost per gap */
	public static final int GAPCOST=Tools.max(1, GAPLEN/64);
	/** Gap character */
	public static final byte GAPC='-';
	/** Plus strand constant */
	public static final byte PLUS=0;
	/** Minus strand constant */
	public static final byte MINUS=1;
	/** Strand code strings */
	public static final String[] strandCodes={"+", "-", "?"};
	/** Strand code characters */
	public static final char[] strandCodes2={'+', '-', '?'};
	/** Maximum safe array length */
	public static final int MAX_ARRAY_LEN=Integer.MAX_VALUE-20;
	public static final int SAFE_ARRAY_LEN=Integer.MAX_VALUE-60;

	// Runtime configuration
	/** True if amino acid input mode is enabled */
	public static boolean AMINO_IN=false;
	/** True if assertions are enabled */
	private static boolean EA=false;
	/** Java version number */
	public static final double javaVersion=parseJavaVersion();
	/** Thread-local character buffer */
	private static final ThreadLocal<char[]> TLCB=new ThreadLocal<char[]>();

	/*--------------------------------------------------------------*/
	/*----------------        Main Method           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Main method for testing and command line execution.
	 * Sets up command line arguments and main class reference.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		COMMAND_LINE=args;
		mainClass=Shared.class;
		assert(false) : fullCommandline();
	}

	/*--------------------------------------------------------------*/
	/*----------------      Server Management       ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Sets both NERSC and AWS taxonomy servers to the same URL.
	 * @param path Server URL path
	 */
	public static void setTaxServer(String path){
		taxServerNersc=taxServerAws=path;
	}

	/**
	 * Gets the appropriate taxonomy server URL based on server preference.
	 * @return Taxonomy server URL
	 */
	public static String taxServer(){return awsServers ? taxServerAws : taxServerNersc;}

	/**
	 * Gets the appropriate NT sketch server URL based on server preference.
	 * @return NT sketch server URL
	 */
	public static String ntSketchServer(){return awsServers ? ntSketchServerAws : ntSketchServerNersc;}

	/**
	 * Gets the appropriate ribosomal sketch server URL based on server preference.
	 * @return Ribosomal sketch server URL
	 */
	public static String riboSketchServer(){return awsServers ? riboSketchServerAws : riboSketchServerNersc;}

	/**
	 * Gets the appropriate protein sketch server URL based on server preference.
	 * @return Protein sketch server URL
	 */
	public static String proteinSketchServer(){return awsServers ? proteinSketchServerAws : proteinSketchServerNersc;}

	/**
	 * Gets the appropriate RefSeq sketch server URL based on server preference.
	 * @return RefSeq sketch server URL
	 */
	public static String refseqSketchServer(){return awsServers ? refseqSketchServerAws : refseqSketchServerNersc;}

	/**
	 * Gets the demux server URL.
	 * @return Demux server URL
	 */
	public static String demuxServer(){return demuxServer;}

	/*--------------------------------------------------------------*/
	/*----------------    Environment Detection     ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Checks if an environment variable contains a specific value.
	 * @param key Environment variable name
	 * @param value Value to search for
	 * @param loose If true, performs case-insensitive substring search
	 * @return True if the environment variable contains the specified value
	 */
	public static boolean envContainsPair(String key, String value, boolean loose){
		Map<String, String> map=System.getenv();
		String v=map.get(key);
		if(value==null || v==null){return v==value;}
		//FIXED [shared/Shared#001]: loose match must fold both sides to be
		//case-insensitive for values such as "Windows_NT".
		//Previously only the needle was lowercased: "Windows_NT".contains("win")==false,
		//so WINDOWS was false on native Windows.
		return loose ? v.toLowerCase().contains(value.toLowerCase()) : value.equalsIgnoreCase(v);
	}

	/**
	 * Checks if an environment variable exists.
	 * @param key Environment variable name
	 * @return True if the environment variable exists
	 */
	public static boolean envContainsKey(String key){
		Map<String, String> map=System.getenv();
		return map.containsKey(key);
	}

	/**
	 * Gets the hostname, caching the result for future calls.
	 * @return Hostname string, or "unknown" if unable to determine
	 */
	public static String HOSTNAME(){
		if(HOSTNAME==null){
			try{
				java.net.InetAddress localMachine=java.net.InetAddress.getLocalHost();
				HOSTNAME=localMachine.getHostName();
			}catch(UnknownHostException e){
				HOSTNAME="unknown";
			}catch(NullPointerException e){
				HOSTNAME="unknown";
			}catch(Throwable e){
				HOSTNAME="unknown";
			}
		}
		return HOSTNAME;
	}

	/*--------------------------------------------------------------*/
	/*----------------      Thread Management       ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Caps the number of threads to a maximum value.
	 * @param t Maximum number of threads allowed
	 * @return Previous thread count
	 */
	public static int capThreads(int t){
		assert(THREADS>0) : THREADS;
		final int old=THREADS;
		THREADS=Tools.mid(1, t, old);
		assert(THREADS>0) : THREADS;
		return old;
	}

	/**
	 * Sets the number of threads from a string parameter.
	 * Supports decimal values for fractional processor usage.
	 * @param x Thread count as string, or "auto" for automatic detection
	 * @return New thread count
	 */
	public static int setThreads(String x){
		int y=LOGICAL_PROCESSORS;
		if(x!=null && !x.equalsIgnoreCase("auto")){
			if(x.indexOf('.')>=0){
				double d=Double.parseDouble(x);
				if(d>1){
					y=(int)d;
				}else{
					y=(int)Tools.max(1, Math.ceil(d*y));
				}
			}else{
				y=Integer.parseInt(x);
			}
		}
		return setThreads(y);
	}

	/**
	 * Sets the number of threads to use for processing and refreshes buffer counts.
	 * @param x Number of threads, or negative for automatic detection
	 * @return New thread count
	 */
	public static int setThreads(int x){
		if(x>0){THREADS=x;}
		else{THREADS=Tools.max(1, LOGICAL_PROCESSORS);}
		setBuffers();
		assert(THREADS>0) : THREADS;
		return THREADS;
	}

	/**
	 * Gets the current thread count.
	 * @return Number of threads configured
	 */
	public static int threads(){
		assert(THREADS>0) : THREADS;
		return THREADS;
	}

	/**
	 * Calculates the number of logical processors available.
	 * Considers SLURM and SGE environment variables for cluster environments.
	 * @return Number of logical processors to use
	 */
	public static int CALC_LOGICAL_PROCESSORS(){
		final int procs=Tools.max(1, Runtime.getRuntime().availableProcessors());
		int slots=procs;
		if(PERLMUTTER && LOGIN){slots=Tools.min(slots, 64);}
		Map<String,String> env=System.getenv();
		String s=env.get("NSLOTS");
		boolean success=false;
		if(s!=null){
			int x=slots;
			try{
				x=Tools.max(1, Integer.parseInt(s));
				success=true;
			}catch(NumberFormatException e){}
			if(x<=16){slots=x;}
		}
		if(!success){
			s=env.get("SLURM_CPUS_ON_NODE");
			if(s!=null){
				int x=slots;
				try{
					x=Tools.max(1, Integer.parseInt(s));
					success=true;
				}catch(NumberFormatException e){}
				slots=x;
			}
		}
		return Tools.min(slots, procs);
	}

	/*--------------------------------------------------------------*/
	/*----------------      Buffer Management       ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Caps the number of buffers to a specified maximum.
	 * @param num Maximum number of buffers
	 * @return New buffer count
	 */
	public static int capBuffers(int num){
		return setBuffers(Tools.min(num, READ_BUFFER_NUM_BUFFERS));
	}

	/**
	 * Gets the current number of read buffers.
	 * @return Number of read buffers
	 */
	public static int READ_BUFFER_NUM_BUFFERS(){return READ_BUFFER_NUM_BUFFERS;}

	/**
	 * Sets the buffer count based on current thread count.
	 * @return New buffer count
	 */
	public static int setBuffers(){
		return setBuffersFromThreads(THREADS);
	}

	/**
	 * Sets buffer count based on specified thread count.
	 * @param threads Number of threads to base buffer count on
	 * @return New buffer count
	 */
	public static int setBuffersFromThreads(int threads){
		return setBuffers(Tools.max(4, (threads*3)/2));
	}

	/**
	 * Sets the number of read buffers to allocate.
	 * @param num Number of buffers (minimum 2)
	 * @return New buffer count
	 */
	public static int setBuffers(int num){
		num=Tools.max(2, num);
		return READ_BUFFER_NUM_BUFFERS=num;
	}

	/** Gets the number of read buffers. @return Buffer count */
	public static int numBuffers(){return READ_BUFFER_NUM_BUFFERS;}

	/** Gets the read buffer length. @return Buffer length */
	public static int bufferLen(){return READ_BUFFER_LENGTH;}

	/** Gets the maximum buffer data size. @return Maximum buffer data */
	public static int bufferData(){return READ_BUFFER_MAX_DATA;}

	/** Gets the maximum buffer data size. @return Maximum buffer data */
	public static int bufferSize(){return READ_BUFFER_MAX_DATA;}

	/**
	 * Caps the buffer length to a maximum value.
	 * @param x Maximum buffer length
	 */
	public static void capBufferLen(int x){
		if(x!=READ_BUFFER_LENGTH){setBufferLen(Tools.min(x, READ_BUFFER_LENGTH));}
	}

	/**
	 * Sets the read buffer length.
	 * @param x New buffer length (must be positive)
	 * @return New buffer length
	 */
	public static int setBufferLen(int x){
		assert(x>0);
		return READ_BUFFER_LENGTH=x;
	}

	/**
	 * Sets the maximum buffer data size.
	 * @param x New maximum buffer data (must be positive)
	 * @return New maximum buffer data
	 */
	public static int setBufferData(int x){
		assert(x>0);
		return READ_BUFFER_MAX_DATA=x;
	}

	/*--------------------------------------------------------------*/
	/*----------------      Memory Management       ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Calculates the current committed-heap to maximum-heap ratio.
	 * @return Ratio of Runtime totalMemory to maxMemory
	 */
	public static final double xmsRatio(){
		Runtime rt=Runtime.getRuntime();
		return rt.totalMemory()*1.0/rt.maxMemory();
	}

	/**
	 * Calculates available memory for processing based on thread count.
	 * @param readThreads Number of read threads
	 * @return Estimated usable memory in bytes
	 */
	public static long memAvailable(int readThreads){
		long usableMemory;
		{
			long memory=Runtime.getRuntime().maxMemory();
			double xmsRatio=Shared.xmsRatio();
			usableMemory=(long)Tools.max(((memory-48000000-(Tools.max(readThreads, 4)*400000))*(xmsRatio>0.97 ? 0.82 : 0.72)), memory*0.45);
		}
		return usableMemory;
	}

	/** Gets total memory available to JVM. @return Maximum memory in bytes */
	public static long memTotal(){return Runtime.getRuntime().maxMemory();}

	/** Gets currently free memory. @return Free memory in bytes */
	public static long memFree(){return Runtime.getRuntime().freeMemory();}

	/** Gets available memory (max - total + free). @return Available memory in bytes */
	public static long memAvailable(){return Runtime.getRuntime().maxMemory()-Runtime.getRuntime().totalMemory()+Runtime.getRuntime().freeMemory();}

	/**
	 * Advanced memory availability calculation for preallocation.
	 * @return Estimated available memory for allocation
	 */
	public static long memAvailableAdvanced(){
		Runtime rt=Runtime.getRuntime();
		final long mmemory=rt.maxMemory();
		final long tmemory=rt.totalMemory();
		final long fmemory=rt.freeMemory();
		final long umemory=tmemory-fmemory;
		double xmsRatio=Shared.xmsRatio();
		double usableMemory=Tools.max(((mmemory-96000000)*(xmsRatio>0.97 ? 0.82 : 0.72)), mmemory*0.45);
		double availableMemory=Tools.max(fmemory*0.5, usableMemory-umemory);
		return (long)availableMemory;
	}

	/** Gets maxMemory minus freeMemory, including uncommitted capacity. @return max - free memory in bytes */
	public static long memUsed(){return Runtime.getRuntime().maxMemory()-Runtime.getRuntime().freeMemory();}

	/**
	 * Prints current memory usage statistics to stderr.
	 */
	public static final void printMemory(){printMemory(System.err);}

	/**
	 * Prints current memory usage statistics.
	 */
	public static final void printMemory(PrintStream outstream){
		try{
			if(GC_BEFORE_PRINT_MEMORY || gcBeforePrintMemoryThreadLocal()){
				System.gc();
				System.gc();
			}
			Runtime rt=Runtime.getRuntime();
			long mmemory=rt.maxMemory()/1000000;
			long tmemory=rt.totalMemory()/1000000;
			long fmemory=rt.freeMemory()/1000000;
			long umemory=tmemory-fmemory;
			outstream.println("Memory: "+"max="+mmemory+"m, total="+tmemory+"m, "+
				"free="+fmemory+"m, used="+umemory+"m");
		}catch(Throwable t){}
	}

	public static final boolean gcBeforePrintMemoryThreadLocal(){
		final Integer depth=GC_BEFORE_PRINT_MEMORY_DEPTH.get();
		return depth!=null && depth.intValue()>0;
	}

	public static final GcBeforePrintMemoryScope forceGcBeforePrintMemory(){
		return new GcBeforePrintMemoryScope();
	}

	public static final class GcBeforePrintMemoryScope implements AutoCloseable {

		private GcBeforePrintMemoryScope(){
			final Integer depth=GC_BEFORE_PRINT_MEMORY_DEPTH.get();
			oldDepth=(depth==null ? 0 : depth.intValue());
			GC_BEFORE_PRINT_MEMORY_DEPTH.set(Integer.valueOf(oldDepth+1));
		}

		@Override
		public void close(){
			assert(!closed) : "Scope closed twice.";
			if(closed){return;}
			closed=true;
			if(oldDepth<1){GC_BEFORE_PRINT_MEMORY_DEPTH.remove();}
			else{GC_BEFORE_PRINT_MEMORY_DEPTH.set(Integer.valueOf(oldDepth));}
		}

		private final int oldDepth;
		private boolean closed=false;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Utility Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Shuffles {@code list} in place using a Fisher-Yates pass and the supplied random source.
	 * @param list List to shuffle
	 * @param randy Random source
	 */
	public static <T> void shuffle(ArrayList<T> list, Random randy){
		//Start from the end and swap with a random position
		//between 0 and the current position, inclusive.
		for(int i=list.size(); i>1; i--){
			//Pick a random index from 0 to i-1.
			int x=randy.nextInt(i);

			//Fast swap, manually inlined: swap element i-1 with element x.
			T temp=list.get(i-1);
			list.set(i-1, list.get(x));
			list.set(x, temp);
		}
	}

	/** Creates a new random number generator. @return Random instance */
	public static final Random random(){return threadLocalRandom(-1);}

	/** Creates a new random number generator. @return Random instance */
	public static final Random random(long seed){return threadLocalRandom(seed);}

	/** Creates a new random number generator. @return Random instance */
	public static final Random threadLocalRandom(){return threadLocalRandom(-1);}

	/**
	 * Creates a new FastRandomXoshiro with optional seed.
	 * @param seed Random seed, or negative for default
	 * @return Random instance
	 */
	public static final Random threadLocalRandom(long seed){return new FastRandomXoshiro(seed);}

	/** Gets JVM input arguments. @return List of JVM arguments */
	public static List<String> JVM_ARGS(){return ManagementFactory.getRuntimeMXBean().getInputArguments();}

	/** Reconstructs the command line without shell quoting. @return Complete command line */
	public static String fullCommandline(){return fullCommandline(true, true);}

	/** Gets full command line with optional classpath, without shell quoting.
	 * @param includeCP Whether to include classpath in output
	 * @return Command line string */
	public static String fullCommandline(boolean includeCP){return fullCommandline(includeCP, true);}

	/**
	 * Reconstructs the launch command from initialized mainClass and COMMAND_LINE.
	 * Appends arguments verbatim, without shell quoting.
	 * @param includeCP Whether to include classpath in output
	 * @param includeArgs Whether to include JVM arguments
	 * @return Complete command line string
	 */
	public static String fullCommandline(boolean includeCP, boolean includeArgs){
		StringBuilder sb=new StringBuilder();
		if(includeArgs){
			sb.append("java ");
			for(String s : JVM_ARGS()){
				sb.append(s).append(' ');
			}
		}
		if(includeCP){
			sb.append("-cp "+System.getProperty("java.class.path")+" ");
		}
		sb.append(mainClass.getCanonicalName()).append(' ');
		for(String s : COMMAND_LINE){
			sb.append(s).append(' ');
		}
		sb.setLength(sb.length()-1);
		return sb.toString();
	}

	/**
	 * Gets temporary directory path from environment variables.
	 * @return Temporary directory path or null
	 */
	private static String getTmpdir(){
		String s=System.getenv("SLURM_TMP");
		if(s==null){s=System.getenv("TMPDIR");}
		if(s!=null){s=(s+"/").replaceAll("//", "/").replaceAll("\\\\", "/");}
		return s;
	}

	/** Gets temporary directory path. @return Temporary directory */
	public static String tmpdir(){return TMPDIR;}

	/**
	 * Sets the temporary directory path.
	 * @param s New temporary directory path
	 * @return New temporary directory path
	 */
	public static String setTmpdir(String s){
		if(s==null){TMPDIR=null;}
		else{
			s=s.replaceAll("\\\\", "/");
			if(!s.endsWith("/")){s=s+"/";}
			TMPDIR=s.replaceAll("//", "/");
		}
		return TMPDIR;
	}

	/**
	 * Gets thread-local character buffer, creating if necessary.
	 * @param len Minimum required buffer length
	 * @return Character buffer of at least specified length
	 */
	public static final char[] getTLCB(int len){
		char[] buffer=TLCB.get();
		if(buffer==null || buffer.length<len){
			buffer=new char[len];
			if(len<1000000){TLCB.set(buffer);}
		}
		return buffer;
	}

	/** Gets assertion enablement status. @return True if assertions are enabled */
	public static boolean EA(){return EA;}

	/*--------------------------------------------------------------*/
	/*----------------        JNI Management        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Loads default JNI library (bbtoolsjni).
	 * @return True if the cached JNI load state is successful
	 */
	public static synchronized boolean loadJNI(){return loadJNI("bbtoolsjni");}

	/**
	 * Loads specified JNI library with fallback mechanisms and caches the first outcome.
	 * A failed first load prints an error and exits the process.
	 * @param name Library name to load
	 * @return True if the cached JNI load state is successful
	 */
	public static synchronized boolean loadJNI(String name){
		if(loadedJNI<0){
			boolean success=false;

			// Compute JNI directory from classpath, handling both JAR and directory layouts.
			String cp=System.getProperty("java.class.path");
			String jniFromCp;
			if(cp.endsWith(".jar")){
				int sep=Math.max(cp.lastIndexOf('/'), cp.lastIndexOf(File.separatorChar));
				jniFromCp=(sep>=0 ? cp.substring(0, sep) : ".")+File.separator+"jni";
			}else{
				jniFromCp=cp.replace("/current", "/jni");
			}

			String libpath=System.getProperty("java.library.path");
			if(libpath==null || libpath.length()==0){
				libpath=jniFromCp;
			}else if(!libpath.contains("/jni")){
				libpath=libpath+File.pathSeparator+jniFromCp;
			}

			try{
				System.loadLibrary(name);
				success=true;
			}catch(UnsatisfiedLinkError e){}
			if(!success){
				libpath=libpath.replace("-Djava.library.path=","");
				String[] libpathEntries=libpath.split(File.pathSeparator);
				for(int i=0; i<libpathEntries.length && !success; i++){
					String lib=libpathEntries[i]+File.separator+System.mapLibraryName(name);
					try{
						System.load(lib);
						success=true;
					}catch(UnsatisfiedLinkError e2){
						success=false;
					}
				}
			}
			if(success){
				loadedJNI=1;
			}else{
				loadedJNI=0;
				System.err.println("Native library can not be found in java.library.path.");
				new Exception().printStackTrace();
				System.exit(1);
			}
		}
		return loadedJNI==1;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Sorting Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Sorts integer array using optimal algorithm. @param array Array to sort */
	public static final void sort(int[] array){sort(array, 0, array.length);}

	/**
	 * Sorts portion of integer array using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static final void sort(int[] array, int from, int to){
		try{
			//FIXED [shared/Shared#002]: honor explicit t=1 by using Arrays.sort
			//instead of Arrays.parallelSort's common ForkJoinPool.
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){
				Arrays.sort(array, from, to);
				return;
			}
			Arrays.parallelSort(array, from, to);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/** Sorts long array using optimal algorithm. @param array Array to sort */
	public static final void sort(long[] array){sort(array, 0, array.length);}

	/**
	 * Sorts portion of long array using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static final void sort(long[] array, int from, int to){
		try{
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){
				Arrays.sort(array, from, to);
				return;
			}
			Arrays.parallelSort(array, from, to);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/** Sorts float array using optimal algorithm. @param array Array to sort */
	public static final void sort(float[] array){sort(array, 0, array.length);}

	/**
	 * Sorts portion of float array using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static final void sort(float[] array, int from, int to){
		try{
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){//[shared/Shared#002] added || THREADS<2 to honor t=1
				Arrays.sort(array, from, to);
				return;
			}
			Arrays.parallelSort(array, from, to);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/** Sorts double array using optimal algorithm. @param array Array to sort */
	public static final void sort(double[] array){sort(array, 0, array.length);}

	/**
	 * Sorts portion of double array using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static final void sort(double[] array, int from, int to){
		try{
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){//[shared/Shared#002] added || THREADS<2 to honor t=1
				Arrays.sort(array, from, to);
				return;
			}
			Arrays.parallelSort(array, from, to);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/** Sorts comparable object array using optimal algorithm. @param array Array to sort */
	public static final <T extends Comparable<? super T>> void sort(T[] array){sort(array, 0, array.length);}

	/**
	 * Sorts portion of comparable object array using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static final <T extends Comparable<? super T>> void sort(T[] array, int from, int to){
		try{
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){
				Arrays.sort(array, from, to);
				return;
			}
			Arrays.parallelSort(array, from, to);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/** Sorts object array with comparator using optimal algorithm. @param array Array to sort @param comparator Comparison function */
	public static final <T extends Comparable<? super T>> void sort(T[] array, Comparator<? super T> comparator){sort(array, 0, array.length, comparator);}

	/**
	 * Sorts portion of object array with comparator using parallel or sequential algorithm.
	 * @param array Array to sort
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 * @param comparator Comparison function
	 */
	public static final <T extends Comparable<? super T>> void sort(T[] array, int from, int to, Comparator<? super T> comparator){
		try{
			if(!parallelSort || array.length<=parallelSortLength || THREADS<2){
				Arrays.sort(array, from, to, comparator);
				return;
			}
			Arrays.parallelSort(array, from, to, comparator);
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/**
	 * Sorts ArrayList of comparable objects using optimal algorithm.
	 * @param list ArrayList to sort
	 */
	public static final <T extends Comparable<? super T>> void sort(ArrayList<T> list){
		try{
			if(!parallelSort || list.size()<=parallelSortLength || THREADS<2){
				Collections.sort(list);
				return;
			}
			{
				@SuppressWarnings("unchecked")
				T[] array=list.toArray((T[])new Comparable[0]);
				list.clear();
				Arrays.parallelSort(array);
				for(T r : array){list.add(r);}
			}
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/**
	 * Sorts ArrayList with comparator using optimal algorithm.
	 * @param list ArrayList to sort
	 * @param comparator Comparison function
	 */
	public static final <T> void sort(ArrayList<T> list, Comparator<? super T> comparator){
		try{
			if(!parallelSort){
				Collections.sort(list, comparator);
				return;
			}
			{
				if(list.size()<=parallelSortLength || THREADS<2){
					list.sort(comparator);
					return;
				}
				@SuppressWarnings("unchecked")
				T[] array=list.toArray((T[])new Object[0]);
				list.clear();
				Arrays.parallelSort(array, comparator);
				for(T r : array){list.add(r);}
			}
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}
	}

	/**
	 * Safely closes PrintStream if it's not stdout or stderr.
	 * @param outstream PrintStream to close
	 */
	public static void closeStream(PrintStream outstream){
		if(outstream!=null){
			synchronized(outstream){
				if(outstream!=System.err && outstream!=System.out){
					outstream.close();
				}
			}
		}
	}

	/**
	 * Sets parallel sort enablement status.
	 * @param x True to enable parallel sorting
	 */
	public static void setParallelSort(boolean x){
		if(x){
			disableParallelSort=false;
			parallelSort=testParallelSort();
		}else{
			disableParallelSort=true;
			parallelSort=false;
		}
	}

	/**
	 * Tests if parallel sort is available in current Java version.
	 * @return True if parallel sort methods are available
	 */
	private static boolean testParallelSort(){
		Method m=null;
		try{
			m=Arrays.class.getMethod("parallelSort", new Class[] {Object[].class, Comparator.class});
		}catch(Throwable t){
		}
		return m!=null;
	}

	/**
	 * Parses Java version string into double value.
	 * @return Java version as double (e.g., 1.8, 11.0)
	 */
	private static double parseJavaVersion(){
		String s=System.getProperty("java.version");
		if(s==null){return 1.6;}
		int dots=0;
		StringBuilder sb=new StringBuilder();
		for(int i=0; i<s.length() && dots<2; i++){
			char c=s.charAt(i);
			if(c=='.'){dots++;}
			else if(!Tools.isDigit(c)){break;}
			if(dots>1){break;}
			sb.append(c);
		}
		return Double.parseDouble(sb.toString());
	}

	/** Prints a Thread.getAllStackTraces snapshot of live JVM threads to stderr.
	 * Gemini version.
	 */
	public static void listThreads(){
		//Get a map of all active threads and their stack traces.
		Map<Thread, StackTraceElement[]> allThreads=Thread.getAllStackTraces();

		//Get the set of Thread objects, the keys of the map.
		Set<Thread> threadSet=allThreads.keySet();

		System.err.println("Active Threads in JVM:");
		System.err.println("----------------------");

		//Iterate over each Thread object and print its details.
		for(Thread t : threadSet){
			String name=t.getName();
			Thread.State state=t.getState();
			int priority=t.getPriority();
			String type=t.isDaemon() ? "Daemon" : "Normal";

			System.err.printf("Name: %-20s | State: %-10s | Priority: %d | Type: %s%n",
				name, state, priority, type);
		}
	}

	/** Prints an approximate ThreadGroup enumeration of live JVM threads to stderr.
	 * The active count and enumerated list can be truncated or stale if threads race
	 * with enumeration.
	 * Isla version.
	 */
	public static void listThreads2(){
		ThreadGroup rootGroup=Thread.currentThread().getThreadGroup();
		while(rootGroup.getParent()!=null){
			rootGroup=rootGroup.getParent();
		}
		int count=rootGroup.activeCount();
		Thread[] threads=new Thread[count*2];
		rootGroup.enumerate(threads);

		System.err.println("Active Threads: "+count);
		for(Thread t : threads){
			if(t!=null){
				System.err.println("  "+t.getName()+" - "+t.getState());
			}
		}
	}

	static{
		assert(EA=true);
		KillSwitch.addBallast();
	}
}
