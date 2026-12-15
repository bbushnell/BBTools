package ml;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import structures.ByteBuilder;
import structures.DoubleList;

/**
 * Trains a feed-forward network for CONTINUOUS outputs and saves it in BBNet format
 * (via CellNet's own serializer, so the file is byte-compatible with everything that
 * consumes BBNets).
 * <p>
 * Differences from ml.Trainer: pure MSE regression (no balancing, cutoffs, FPR/FNR
 * machinery), Adam optimizer with cosine learning-rate decay, mini-batches, and input
 * standardization learned from the data and FOLDED INTO the first layer's weights at
 * export, so the saved net takes raw inputs. Hidden layers default to tanh; the output
 * activation is rslog (default), linear, or sigmoid, selected with final=. Sigmoid
 * requires targets in [0,1]; normalize upstream as '#dims N 1' data always is.
 * After writing, the net is reloaded through CellNetParser and checked against the
 * in-memory model (round-trip verification).
 * <p>
 * Input is streamed with ByteFile and parsed with LineParser1, so memory scales with
 * the sample count rather than the file text. Each sample owns one input float array,
 * avoiding Java's single-array length limit for large training matrices.
 *
 * Usage: java ml.RegressionTrainer in=&lt;data.tsv&gt; out=&lt;net.bbnet&gt; dims=16,32,1
 *          [epochs=60] [startepoch=0] [printevery=0] [batch=8192] [lr=0.003] [wd=1e-4] [seed=1]
 *          [vfraction=0.1] [valin=&lt;heldout.tsv&gt;] [simd=t] [threads=1] [vsimd=f]
 *          [final=rslog|linear|sigmoid] [netin=&lt;start.bbnet&gt;] [hidden=tanh,swish,...]
 *          [lrfloorfraction=0] [validatenative=f] [initialcandidate=f] [outmetrics=&lt;history.tsv&gt;]
 *          [preservenative=f]
 *
 * Recovery options are independent and off by default. A positive lrfloorfraction
 * reaches that fraction of lr at the last absolute epoch; zero preserves the old
 * cosine expression. validatenative selects checkpoints by the exported dense
 * FP32 CellNet on every validation row, and requires lossless 32-bit A48 output.
 * It is mutually exclusive with vsimd. initialcandidate admits the unchanged
 * model at effective start epoch minus one; exact ties keep the earlier model.
 * outmetrics records full-precision losses at every candidate. These validation
 * options require a nonempty validation population. A new recovery budget should
 * explicitly set startepoch=1 rather than inherit the parent's epoch header.
 * preservenative requires netin and restores every saved hidden/output function,
 * structural edge (including live zeros), and explicit input normalization/clip.
 * It writes a full-precision sparse checkpoint, does not fold normalization again,
 * and rejects hidden/final overrides, padding and weight normalization. It checks
 * every supplied row against the untouched source before any optimizer update.
 *
 * threads=N&gt;1 (requires simd=t) parallelizes validate() across the same worker pool used for
 * gradient computation (2026-08-31 fix for a validate() that used to be single-threaded
 * regardless of thread count -- see mag-qc results/regressiontrainer_validate_singlethreaded_
 * finding_v1.md). vsimd=t (requires simd=t; independent of, and off by default even when,
 * threads&gt;1) additionally runs validate()'s forward pass through the float/SIMD path
 * (weightsF/biasF) instead of the default double-precision scalar path -- opt-in because it is a
 * precision change, not just a threading change; kept separately gated so a regression in one
 * could never hide inside the other. Both keep validate()'s numerical result close to (not
 * bit-identical to, since floating-point reduction is not associative/commutative) the original
 * single-threaded double path.
 *
 * printevery= controls how often an epoch summary is printed; 0 (default) auto-picks
 * min(5, max(1, epochs/20)), so a short run (e.g. epochs=20) prints every epoch while a long
 * run stays capped at one line per 5 epochs. Set explicitly to override either way.
 *
 * hidden= sets the hidden-layer activations: tanh alone keeps the legacy hard-coded
 * fast path, one non-tanh name is uniform through hiddenFunc, and several names are
 * drawn per cell at random from that set (seeded, so reproducible). Names: tanh sig
 * rslog msig swish esig emsig bell linear. Default 'tanh' is bit-identical to
 * results recorded before this option existed. Derivatives use derivativeXFX(x,fx)
 * because derivativeFX alone is unimplemented for some functions (Swish), so
 * pre-activations are retained during the forward pass -- but only when a non-default
 * activation is in use.
 * Output activation is separate and stays under final=.
 *
 * netin= continues training from an existing net instead of random initialization. In that
 * mode dims= may be omitted (the net supplies them) and training runs in RAW input space:
 * the saved net already has its original standardization folded into layer-1, so
 * re-standardizing would apply a second transform over one already baked in. mean=0/sd=1
 * makes both the forward transform and the export fold exact no-ops. The extraction is
 * verified against CellNet's own feedForward before training starts.
 * <p>
 * The output is a CHECKPOINT: it is rewritten every time validation MSE improves, not only
 * at the end, so a job killed mid-run loses at most the epochs since its last improvement.
 * Each checkpoint records its epoch as CellNet's #epochs header. A plain netin= resume with
 * the SAME epochs= reads that header back and continues the cosine LR schedule from
 * epochsTrained+1, instead of restarting it at full strength on an already-trained net (which
 * was observed in production to knock a converged net backward for many epochs). startepoch=
 * overrides the auto-detected value -- use it when the header is missing/stale, or to force a
 * deliberate schedule reset. Resuming restores the model and epoch only: Adam moments and
 * RNG state are not persisted in the .bbnet format.
 *
 * Input format: same as train.sh — '#dims &lt;in&gt; &lt;out&gt;' header, then tab-delimited
 * floats, inputs first, then &lt;out&gt; target columns. An optional third header
 * value of 1 declares one positive finite weight between inputs and targets.
 * Weighted losses and batch gradients are normalized by weight mass, not row count.
 * MULTIPLE OUTPUTS are supported: the
 * last dims entry sets the output width, loss is summed squared error across outputs, and
 * every output is checked on the round trip. One output remains the common case and its
 * behaviour is unchanged.
 *
 * @author Amber (for Brian), with final= modes by Neptune
 * @date July 2026
 */
public class RegressionTrainer{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Program entry point.
	 * @param args Command line arguments */
	public static void main(String[] args){
		Timer t=new Timer();
		RegressionTrainer x=new RegressionTrainer(args);
		x.process(t);
		Shared.closeStream(x.outstream);
	}

	/**
	 * Constructor; parses arguments, validates them, and prepares file formats.
	 * @param args Command line arguments
	 */
	public RegressionTrainer(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		parse(args);
		in=filePath(in);
		valIn=filePath(valIn);
		netIn=filePath(netIn);
		out=outputPath(out);
		metricsOut=outputPath(metricsOut);
		validateParams();
		checkFileExistence();

		ffin=FileFormat.testInput(in, FileFormat.TXT, null, true, true);
		ffval=(valIn==null ? null : FileFormat.testInput(valIn, FileFormat.TXT, null, true, true));
		//process() atomically claims regular outputs when ow=f, before any writer.
		//Only then may improvements replace this run's own checkpoint.
		ffout=FileFormat.testOutput(out, FileFormat.TXT, null, true, true, false, false);
		ffmetrics=metricsOut==null ? null : FileFormat.testOutput(metricsOut, FileFormat.TXT, null, true, true, false, false);
	}

	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Parses command line arguments.
	 * @param args Command line arguments
	 */
	private void parse(String[] args){
		for(int i=0; i<args.length; i++){
			final String arg=args[i];
			final String[] split=arg.split("=", 2);
			final String a=split[0].toLowerCase();
			final String b=(split.length>1) ? split[1] : null;

			if(a.equals("in") || a.equals("input")){
				in=b;
			}else if(a.equals("valin") || a.equals("validationin")){
				valIn=b;
			}else if(a.equals("out") || a.equals("output")){
				out=b;
			}else if(a.equals("outmetrics")){
				metricsOut=Tools.isNullFileName(b) ? null : b;
			}else if(a.equals("dims")){
				dims=Parse.parseIntArray(b, ",", "x");
			}else if(a.equals("epochs")){
				epochs=Integer.parseInt(b);
			}else if(a.equals("startepoch")){
				startEpoch=Integer.parseInt(b);
			}else if(a.equals("printevery") || a.equals("printeach")){
				printEvery=Integer.parseInt(b);
			}else if(a.equals("batch")){
				batch=Integer.parseInt(b);
			}else if(a.equals("lr") || a.equals("alpha")){
				lr=Double.parseDouble(b);
			}else if(a.equals("lrfloorfraction")){
				lrFloorFraction=Double.parseDouble(b);
			}else if(a.equals("validatenative") || a.equals("vnative")){
				nativeValidation=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("initialcandidate")){
				initialCandidate=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("preservenative")){
				preserveNative=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("wd")){
				wd=Double.parseDouble(b);
			}else if(a.equals("seed")){
				seed=Long.parseLong(b);
			}else if(a.equals("vfraction")){
				vfraction=Double.parseDouble(b);
				vfractionSet=true;
			}else if(a.equals("final")){
				finalType=parseFinalType(b);
				finalTypeSet=true;
			}else if(a.equals("hidden") || a.equals("hiddenfunctions")){
				hiddenSpec=b;
				hiddenSpecSet=true;
			}else if(a.equals("bungeelambda")){
				bungeeLambda=Double.parseDouble(b);
				bungeeLambdaSet=true;
			}else if(a.equals("netin") || a.equals("innet")){
				netIn=b;
			}else if(a.equals("sparse")){
				useSparse=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("normalize") || a.equals("normalizeweights")){
				normalize=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("normfactor")){
				normFactor=Float.parseFloat(b);
			}else if(a.equals("normshrink")){
				normShrink=Float.parseFloat(b);
			}else if(a.equals("pad8") || a.equals("padlayers")){
				padLayers=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("simd")){
				useSimd=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("vsimd") || a.equals("validatesimd")){
				//Phase 2 (2026-08-31): validate() via the float/SIMD forward pass instead of the
				//double scalar path. Independent of, and off by default even when, simd=t --
				//kept as a separate opt-in flag so a precision regression here can never be
				//confused with the phase-1 threading change. Requires simd=t (weightsF/biasF only
				//exist when useSimd=true); validateParams() enforces this.
				vsimd=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("threads") || a.equals("t")){
				threads=Integer.parseInt(b);
			}else if(a.equals("sort")){
				sortSamples=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("setsize") || a.equals("subsetsize")){
				setSize=Integer.parseInt(b);
			}else if(a.equals("density") || a.equals("maxdensity")){
				density=Float.parseFloat(b);
			}else if(a.equals("density1")){
				density1=Float.parseFloat(b);
			}else if(a.equals("edgeblock") || a.equals("edgeblocksize")){
				edgeBlockSize=Integer.parseInt(b);
			}else if(a.equals("checkexponents") || a.equals("checkexp")){
				checkExponents=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("forcejavaparsedouble") || a.equals("fjpd")){
				Tools.FORCE_JAVA_PARSE_DOUBLE=Parse.parseBoolean(b);
			}else if(a.equals("ow") || a.equals("overwrite")){
				overwrite=Parse.parseBoolean(b);
			}else{
				outstream.println("Unknown parameter "+arg);
				assert(false) : "Unknown parameter "+arg;
				throw new IllegalArgumentException("Unknown parameter "+arg);
			}
		}
	}

	/** Translates a final= term into a Function constant selector.
	 * @param b Argument value
	 * @return FINAL_LINEAR, FINAL_RSLOG, or FINAL_SIGMOID */
	private static int parseFinalType(String b){
		if(b==null){throw new IllegalArgumentException("final requires a value");}
		if(b.equalsIgnoreCase("linear")){return FINAL_LINEAR;}
		if(b.equalsIgnoreCase("rslog")){return FINAL_RSLOG;}
		if(b.equalsIgnoreCase("sigmoid") || b.equalsIgnoreCase("sig")){return FINAL_SIGMOID;}
		throw new IllegalArgumentException("final must be linear, rslog, or sigmoid: "+b);
	}

	/** Validates parameter ranges and required arguments. */
	private void validateParams(){
		if(preserveNative && (netIn==null || hiddenSpecSet || finalTypeSet || padLayers || edgeBlockSize!=1 || normalize)){
			throw new IllegalArgumentException("preservenative requires netin, block size one, no hidden/final override, no padding and no weight normalization");
		}
		if(in==null || out==null){
			throw new IllegalArgumentException("required: in=, out=");
		}
		if(dims==null && netIn==null){
			throw new IllegalArgumentException("required: dims= (or netin=, which supplies them)");
		}
		if(vfraction<0 || vfraction>=1){
			throw new IllegalArgumentException("vfraction must be in [0,1): "+vfraction);
		}
		if(valIn!=null && vfractionSet && vfraction>0){
			throw new IllegalArgumentException("Use either valin= or vfraction>0, not both.");
		}
		if(threads<1){throw new IllegalArgumentException("threads must be positive: "+threads);}
		if(threads>1 && !useSimd){
			throw new IllegalArgumentException("threads>1 currently requires simd=t.");
		}
		if(vsimd && !useSimd){
			throw new IllegalArgumentException("vsimd=t requires simd=t (weightsF/biasF are only "
				+"populated when useSimd=true).");
		}
		if(nativeValidation && vsimd){
			throw new IllegalArgumentException("validatenative and vsimd select different validation paths; choose only one");
		}
		if(!Double.isFinite(lr) || lr<0){throw new IllegalArgumentException("lr must be finite and nonnegative: "+lr);}
		if(!Double.isFinite(lrFloorFraction) || lrFloorFraction<0 || lrFloorFraction>1){
			throw new IllegalArgumentException("lrfloorfraction must be finite and in [0,1]: "+lrFloorFraction);
		}
		//netin may supply dimensions later; scalar settings still require validation now.
		if(dims!=null && dims.length<2){
			throw new IllegalArgumentException("dims needs at least an input and output layer");
		}
		if(epochs<1){throw new IllegalArgumentException("epochs must be positive: "+epochs);}
		if(startEpoch<0){throw new IllegalArgumentException("startepoch must be >=0 (0 means "
			+"auto-detect from netin's #epochs header): "+startEpoch);}
		if(printEvery<0){throw new IllegalArgumentException("printevery must be >=0 (0 means "
			+"auto: min(5, max(1, epochs/20))): "+printEvery);}
		if(batch<1){throw new IllegalArgumentException("batch must be positive: "+batch);}
		if(!Double.isFinite(bungeeLambda) || bungeeLambda<0){
			throw new IllegalArgumentException("bungeelambda must be finite and nonnegative: "+bungeeLambda);
		}
		if(padLayers && dims!=null){
			//Round hidden layers up to whole SIMD lanes so the vector kernels have no scalar
			//tail.  Input and output widths are fixed by the data and are left alone; the
			//added neurons are real and train normally, so this changes the model, not just
			//its layout, which is why it is opt-in.
			final StringBuilder sb=new StringBuilder();
			for(int i=1; i<dims.length-1; i++){
				final int padded=((dims[i]+LANE-1)/LANE)*LANE;
				if(padded!=dims[i]){sb.append(' ').append(dims[i]).append("->").append(padded);}
				dims[i]=padded;
			}
			if(sb.length()>0){outstream.println("pad8: hidden layers"+sb);}
		}
		if(density<=0 || density>1){
			throw new IllegalArgumentException("density must be in (0,1]: "+density);
		}
		if(density1>1){
			throw new IllegalArgumentException("density1 must be <=1: "+density1);
		}
		if(edgeBlockSize<1){
			throw new IllegalArgumentException("edgeblock must be positive: "+edgeBlockSize);
		}
	}

	/** Ensures input is readable and output is writable. */
	private void checkFileExistence(){
		// Diagnose normalized duplicate names before assertion-dependent overwrite checks.
		if(!Tools.testForDuplicateFiles(true, in, valIn, out, metricsOut)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
		if((preserveNative || nativeValidation || initialCandidate || metricsOut!=null) && netIn!=null){
			Tools.testForDuplicateFiles(true, netIn, out, metricsOut);
		}
		if(!Tools.testOutputFiles(overwrite, false, false, out, metricsOut)){
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out+"\n");
		}
		if(!Tools.testInputFiles(false, true, in, valIn)){
			throw new RuntimeException("\nCan't read an input file.\n");
		}
		checkOutputAliases();
	}

	/** Resolve relative paths, symbolic links and existing hard links before opening outputs. */
	private void checkOutputAliases(){
		final String[] inputs={in, valIn};
		for(final String input:inputs){
			rejectAlias(input, out);
			rejectAlias(input, metricsOut);
		}
		rejectAlias(netIn, metricsOut);
		if(preserveNative || nativeValidation || initialCandidate || metricsOut!=null){rejectAlias(netIn, out);}
		rejectAlias(out, metricsOut);
	}

	/** FileFormat trims names and normalizes separators; the raw writer maps pipes to underscores.
	 * Pass that same spelling to validation, reservation, writing and checkpoint readback. */
	private static String outputPath(final String name){
		final String path=filePath(name);
		return path==null ? null : path.replace('|', '_');
	}

	/** Same spelling used by FileFormat before opening an input. */
	private static String filePath(final String name){
		return name==null ? null : name.trim().replace('\\', '/');
	}

	private static void rejectAlias(final String first, final String second){
		if(first==null || second==null || Tools.isNullFileName(first) || Tools.isNullFileName(second)){return;}
		try{
			final File a=new File(first).getCanonicalFile();
			final File b=new File(second).getCanonicalFile();
			final boolean sameExisting=Files.exists(a.toPath()) && Files.exists(b.toPath())
				&& Files.isSameFile(a.toPath(), b.toPath());
			if(a.equals(b) || sameExisting){
				throw new IllegalArgumentException("Output aliases an input or another output: "+first+" and "+second);
			}
		}catch(IOException e){throw new IllegalArgumentException("Cannot resolve output aliases", e);}
	}

	/** CREATE_NEW closes the interval between argument checking and the first checkpoint.
	 * Once claimed, later writes may replace this run's own output. Explicit ow=t
	 * retains its requested replacement semantics. No writer runs before this succeeds. */
	private void claimOutputs(){
		if(outputsClaimed){throw new IllegalStateException("Output ownership was already established for this trainer");}
		checkOutputAliases();
		if(!overwrite){
			OutputClaim checkpoint=null;
			try{
				checkpoint=claimOutput(ffout);
				if(ffmetrics!=null){claimOutput(ffmetrics);}
			}catch(RuntimeException failure){
				if(checkpoint!=null){checkpoint.rollback(failure);}
				throw failure;
			}
		}
		outputsClaimed=true;
	}

	private static OutputClaim claimOutput(final FileFormat format){
		if(format.stdio() || format.devnull()){return null;}
		final Path path=new File(format.name()).toPath();
		try{
			final Path parent=path.toAbsolutePath().getParent();
			if(parent!=null){Files.createDirectories(parent);}
			Files.createFile(path);
			return new OutputClaim(path);
		}
		catch(IOException e){throw new IllegalStateException("Cannot claim fresh output: "+path, e);}
	}

	/** Roll back only this run's still-empty reservation if the other output cannot be claimed. */
	private static final class OutputClaim{
		OutputClaim(final Path path_) throws IOException{
			path=path_;
			key=Files.readAttributes(path, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS).fileKey();
		}
		void rollback(final RuntimeException failure){
			try{
				final BasicFileAttributes now=Files.readAttributes(path, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
				if(key==null || !key.equals(now.fileKey()) || !now.isRegularFile() || now.size()!=0){
					throw new IOException("Reservation changed; refusing to remove it: "+path);
				}
				Files.delete(path);
			}catch(IOException e){failure.addSuppressed(e);}
		}
		private final Path path;
		private final Object key;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Loads data, trains the network, exports it, and verifies the round trip.
	 * @param t Timer for tracking execution time
	 */
	public void process(Timer t){
		if(netIn!=null){loadInitialNet();}
		loadData();
		standardize();
		shuffleAndSplit();
		allocateModel();
		if(preserveNative && useSimd){setupFloat();}
		if(netIn!=null){verifyLoadedNet();}
		if((preserveNative || nativeValidation || initialCandidate || metricsOut!=null) && numValid<1){
			throw new IllegalArgumentException("Native validation, initial candidates and metric output require nonempty validation data");
		}
		if(nativeValidation && (net.weightBits()!=32 || !CellNet.codingA48Out
			|| (!preserveNative && (!net.dense || CellNet.OUT_SPARSE)))){
			throw new IllegalArgumentException("Native checkpoint selection requires lossless 32-bit A48 output and dense rows unless preservenative is enabled");
		}
		effectiveStartEpoch(); //Reject an exhausted schedule before creating an output.
		claimOutputs();
		train();
		exportNet();
		roundTripCheck();

		t.stop();
		outstream.println("Time: \t"+t);

		if(errorState){
			throw new RuntimeException(getClass().getName()
				+" terminated in an error state; the output may be corrupt.");
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Loads training data and, when supplied, a separate external validation set. */
	private void loadData(){
		numInputs=dims[0];
		numOutputs=dims[dims.length-1];
		trainingData=loadData(ffin, in);
		numSamples=trainingData.size();
		validationData=(ffval==null ? null : loadData(ffval, valIn));

		outstream.println("loaded "+numSamples+" training samples"
			+(validationData==null ? "" : ", "+validationData.size()+" external validation samples")
			+", dims="+Arrays.toString(dims));
		if(numSamples<1){throw new RuntimeException("No samples were loaded from "+in);}
		if(validationData!=null && validationData.size()<1){
			throw new RuntimeException("No samples were loaded from "+valIn);
		}
	}

	/**
	 * Loads one data file, retrying with exact float parsing if requested exponent
	 * detection finds scientific notation.
	 * @param ff Input format
	 * @param name Input path, used in diagnostics
	 * @return Parsed regression data
	 */
	private RegressionData loadData(final FileFormat ff, final String name){
		RegressionData data=readVectors(ff, name);
		if(data==null){
			//Parse's fast path does not support exponents: outside of assertions it reads
			//'e' as a digit and silently returns a wrong number, so re-read exactly.
			Tools.FORCE_JAVA_PARSE_DOUBLE=true;
			outstream.println("Note: exponent notation detected in "+name
				+"; re-reading with exact float parsing.");
			data=readVectors(ff, name);
		}
		return data;
	}

	/**
	 * Streams one input file into row-oriented input and target arrays.
	 * @param ff Input format
	 * @param name Input path, used in diagnostics
	 * @return Parsed data, or null if exact parsing must be enabled and retried
	 */
	private RegressionData readVectors(final FileFormat ff, final String name){
		final ArrayList<float[]> vectorList=new ArrayList<float[]>();
		final ArrayList<float[]> targetList=new ArrayList<float[]>();
		final LineParser1 lp=new LineParser1('\t');
		DoubleList weightList=null;
		boolean weighted=false;

		//Hoisted out of the loop so the common case costs one test, not one per line
		final boolean check=checkExponents && !Tools.FORCE_JAVA_PARSE_DOUBLE;

		final ByteFile bf=ByteFile.makeByteFile(ff);
		try{for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(line.length==0){continue;}
			if(line[0]=='#'){
				if(Tools.startsWith(line, "#dims")){
					checkHeader(line, lp, name);
					if(lp.terms()>3 && (lp.terms()!=4 || !lp.termEquals("0", 3) && !lp.termEquals("1", 3))){
						throw new IllegalArgumentException("Expected #dims inputs outputs [0|1] in "+name);
					}
					final boolean declared=lp.terms()==4 && lp.termEquals("1", 3);
					if(declared && (lp.parseInt(1)!=numInputs || lp.parseInt(2)!=numOutputs)){
						throw new IllegalArgumentException("Weighted header must match dims= to locate the weight column in "+name);
					}
					if(!vectorList.isEmpty() && declared!=weighted){
						throw new IllegalArgumentException("Weight layout changed after data rows in "+name);
					}
					weighted=declared;
					if(weighted && weightList==null){weightList=new DoubleList();}
					if(!weighted){weightList=null;}
				}
				continue;
			}
			if(check && hasExponent(line)){
				return null;
			}
			lp.set(line);
			final int targetStart=numInputs+(weighted ? 1 : 0);
			if(weighted && lp.terms()!=targetStart+numOutputs){
				throw new IllegalArgumentException("Weighted row has wrong column count in "+name);
			}
			if(lp.terms()<targetStart+numOutputs){continue;}//Legacy unweighted handling.
			if(weighted){
				final double weight=parseRowWeight(lp, numInputs);
				if(!Double.isFinite(weight) || weight<=0){
					throw new IllegalArgumentException("Row weight must be finite and positive in "+name+": "+weight);
				}
				if(useSimd && (!Float.isFinite((float)weight) || (float)weight<=0)){
					throw new IllegalArgumentException("SIMD row weight must be representable as a positive finite float in "+name);
				}
				weightList.add(weight);
			}
			final float[] vector=new float[numInputs];
			final float[] target=new float[numOutputs];
			for(int i=0; i<numInputs; i++){vector[i]=lp.parseFloat(i);}
			for(int k=0; k<numOutputs; k++){target[k]=lp.parseFloat(targetStart+k);}
			vectorList.add(vector);
			targetList.add(target);
		}}finally{errorState|=bf.close();}
		return new RegressionData(vectorList, targetList, weightList==null ? null : weightList.toArray());
	}

	/** Fast decimal weights allocate nothing; unusual/long syntax uses the strict JDK parser. */
	private static double parseRowWeight(final LineParser1 parser, final int column){
		parser.setBounds(column);
		final int a=parser.a(), b=parser.b();
		final byte[] line=parser.line();
		boolean fast=b>a && b-a<=18;
		int dots=0, digits=0;
		for(int i=a; i<b && fast; i++){
			final byte c=line[i];
			if(c=='.'){fast=(++dots==1);}
			else if(c>='0' && c<='9'){digits++;}
			else{fast=false;}
		}
		return fast && digits>0 ? Parse.parseDouble(line, a, b) : Parse.parseDoubleSlow(line, a, b);
	}

	/** @param line A data line
	 * @return True if the line contains exponent notation */
	private static boolean hasExponent(final byte[] line){
		for(int i=0; i<line.length; i++){
			final byte c=line[i];
			if(c=='e' || c=='E'){return true;}
		}
		return false;
	}

	/**
	 * Warns if the file's own '#dims' header disagrees with dims=.  The header is
	 * advisory here: dims= remains authoritative, because it also carries the hidden
	 * layer sizes.  A mismatch in the input count means the columns are being read
	 * with the wrong stride, which produces a silently wrong net.
	 * @param line The '#dims' header line
	 * @param lp Parser to use
	 * @param source Input path, used in warnings
	 */
	private void checkHeader(byte[] line, LineParser1 lp, String source){
		lp.set(line);
		if(lp.terms()<2){return;}
		if(lp.terms()>=3){
			final int headerOutputs=lp.parseInt(2);
			if(headerOutputs!=numOutputs){
				outstream.println("WARNING: "+source+" header declares "+headerOutputs
					+" outputs but dims= declares "+numOutputs+".");
			}
		}
		final int headerInputs=lp.parseInt(1);
		if(headerInputs!=numInputs){
			outstream.println("WARNING: "+source+" header declares "+headerInputs
				+" inputs but dims= declares "+numInputs
				+"; columns will be read with the dims= stride.");
		}
	}

	/** Computes unweighted per-column mean and standard deviation across all in= rows,
	 * before the internal validation split; netin= instead sets mean=0/sd=1. */
	private void standardize(){
		mean=new double[numInputs];
		sd=new double[numInputs];
		if(netIn!=null){
			//Continuing from an existing net, so train in RAW input space.
			//The saved net already has the ORIGINAL standardization folded into its layer-1
			//weights, and those folded weights are what we just loaded.  Re-standardizing here
			//would apply a second transform on top of one already baked in, and the export fold
			//would apply a third -- silently, since the round-trip check compares the written net
			//against the in-memory model and both would be wrong identically.
			//mean=0, sd=1 makes both the forward transform and the export fold exact no-ops.
			Arrays.fill(sd, 1);
			return;
		}
		for(float[] vector : trainingData.inputs){
			for(int i=0; i<numInputs; i++){mean[i]+=vector[i];}
		}
		for(int i=0; i<numInputs; i++){mean[i]/=numSamples;}
		for(float[] vector : trainingData.inputs){
			for(int i=0; i<numInputs; i++){
				final double d=vector[i]-mean[i];
				sd[i]+=d*d;
			}
		}
		for(int i=0; i<numInputs; i++){
			final double x=Math.sqrt(sd[i]/numSamples);
			//A constant column standardizes to zero regardless of scale.  Using 1e-9 here
			//makes exportNet create enormous opposing weights and bias; their float casts
			//lose cancellation precision even though the feature carries no information.
			sd[i]=(x<1e-9 ? 1 : x);
		}
	}

	/** Shuffles training indices and configures internal or external validation. */
	private void shuffleAndSplit(){
		randy=new Random(seed);
		perm=new int[numSamples];
		for(int i=0; i<numSamples; i++){perm[i]=i;}
		for(int i=numSamples-1; i>0; i--){
			final int j=randy.nextInt(i+1);
			final int t=perm[i]; perm[i]=perm[j]; perm[j]=t;
		}
		if(validationData==null){
			numValid=(int)(numSamples*vfraction);
			numTrain=numSamples-numValid;
		}else{
			numTrain=numSamples;
			numValid=validationData.size();
		}
		if(numTrain<1){throw new RuntimeException("vfraction leaves no training samples.");}
	}

	/**
	 * Allocates weights, biases, Adam state, and activation scratch.
	 * Each layer's weights are one flat row-major array of size rows*cols, indexed
	 * [i*cols+j], which keeps a neuron's inputs contiguous.
	 */
	private void allocateModel(){
		layers=dims.length-1;
		weights=new double[layers][];
		bias=new double[layers][];
		mW=new double[layers][]; vW=new double[layers][];
		mB=new double[layers][]; vB=new double[layers][];
		gW=new double[layers][]; gB=new double[layers][];

		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			weights[l]=new double[rows*cols];
			bias[l]=new double[rows];
			mW[l]=new double[rows*cols]; vW[l]=new double[rows*cols];
			mB[l]=new double[rows]; vB[l]=new double[rows];
			gW[l]=new double[rows*cols]; gB[l]=new double[rows];

			if(netIn!=null){//continue from the loaded net rather than random init
				final Cell[] layer=net.net[l+1];
				for(int i=0, p=0; i<rows; i++, p+=cols){
					bias[l][i]=layer[i].bias();
					final float[] w=layer[i].weights;
					if(preserveNative){
						for(int j=0; j<w.length; j++){weights[l][p+layer[i].inputs[j]]=w[j];}
					}else{
						for(int j=0; j<cols; j++){weights[l][p+j]=w[j];}
					}
				}
			}else{
				final double scale=1.0/Math.sqrt(cols);
				for(int i=0, p=0; i<rows; i++){
					for(int j=0; j<cols; j++, p++){weights[l][p]=randy.nextGaussian()*scale;}
				}
			}
		}

		act=new double[dims.length][];
		preAct=new double[dims.length][];
		delta=new double[dims.length][];
		for(int i=0; i<dims.length; i++){
			act[i]=new double[dims[i]];
			preAct[i]=new double[dims[i]];
			delta[i]=new double[dims[i]];
		}
		scratchA=new double[maxDim()];
		scratchB=new double[maxDim()];

		assignHiddenFunctions();
		if(bungeeLambda>0 && bungeeNodes==0){
			throw new IllegalArgumentException("Positive bungeelambda requires BSIG/BTANH hidden neurons");
		}
		buildNetAndMask();
	}

	/** Maps an activation name to its Function type constant.
	 * @param name Activation name
	 * @return One of the Function type constants */
	private static int functionType(String name){
		final String n=name.trim().toLowerCase();
		if(n.equals("tanh")){return Function.TANH;}
		if(n.equals("sig") || n.equals("sigmoid")){return Function.SIG;}
		if(n.equals("rslog")){return Function.RSLOG;}
		if(n.equals("msig")){return Function.MSIG;}
		if(n.equals("swish") || n.equals("silu")){return Function.SWISH;}
		if(n.equals("relu")){return Function.RELU;}
		if(n.equals("leaky_relu") || n.equals("leakyrelu")){return Function.LEAKYRELU;}
		if(n.equals("gelu")){return Function.GELU;}
		if(n.equals("gelu_tanh") || n.equals("gelutanh")){return Function.GELUTANH;}
		if(n.equals("elu")){return Function.ELU;}
		if(n.equals("mish")){return Function.MISH;}
		if(n.equals("softplus")){return Function.SOFTPLUS;}
		if(n.equals("esig")){return Function.ESIG;}
		if(n.equals("emsig")){return Function.EMSIG;}
		if(n.equals("bell")){return Function.BELL;}
		if(n.equals("linear")){return Function.LINEAR;}
		if(n.equals("bsig")){return Function.BSIG;}
		if(n.equals("btanh")){return Function.BTANH;}
		throw new IllegalArgumentException("Unknown hidden activation: "+name);
	}

	/**
	 * Assigns hidden-layer activations.  The tanh default leaves hiddenFunc null so the
	 * hard-coded tanh path runs — that keeps the default both fast and bit-identical to
	 * every result recorded before this option existed.  A single non-tanh name is uniform
	 * through hiddenFunc; several names make each hidden cell draw one at random from the
	 * seeded set, so a mixed net is reproducible.
	 * <p>
	 * Output-layer activation is NOT touched here; it stays under final=.
	 */
	private void assignHiddenFunctions(){
		if(preserveNative){
			restoreNativeFunctions();
			return;
		}
		// New bungee continuations must preserve the saved per-node function map;
		// redrawing the same proportions is not restoration of the same network.
		if(netIn!=null && restoreBungeeFunctions()){return;}
		//TODO: Probable bug - the legacy non-bungee netin path still draws from
		//hiddenSpec instead of restoring saved mixed functions. verifyLoadedNet
		//may reject that mismatch; unchanged here to keep the legacy task scoped.
		final String[] names=hiddenSpec.split(",");
		final int[] types=new int[names.length];
		for(int i=0; i<names.length; i++){types[i]=functionType(names[i]);}

		if(types.length==1 && types[0]==Function.TANH){return;}//fast path, bit-exact

		hiddenFunc=new Function[dims.length][];
		hiddenType=new int[dims.length][];
		final int[] counts=new int[Function.TYPES.length];
		for(int l=1; l<layers; l++){//hidden activation layers only
			hiddenFunc[l]=new Function[dims[l]];
			hiddenType[l]=new int[dims[l]];
			for(int i=0; i<dims[l]; i++){
				final int t=(types.length==1) ? types[0] : types[randy.nextInt(types.length)];
				hiddenType[l][i]=t;
				hiddenFunc[l][i]=Function.getFunction(t);
				counts[t]++;
				if(t==Function.BSIG || t==Function.BTANH){bungeeNodes++;}
			}
		}
		final StringBuilder sb=new StringBuilder("hidden activations:");
		for(int t=0; t<counts.length; t++){
			if(counts[t]>0){sb.append(' ').append(Function.getFunction(t).name())
				.append('=').append(counts[t]);}
		}
		outstream.println(sb);
	}

	/** Restore each saved function, including distinct output heads, without drawing a new map. */
	private void restoreNativeFunctions(){
		assert(netIn!=null && !net.dense) : "Native continuation owns an explicit sparse training copy";
		hiddenFunc=new Function[dims.length][];
		hiddenType=new int[dims.length][];
		for(int l=1; l<layers; l++){
			hiddenFunc[l]=new Function[dims[l]];
			hiddenType[l]=new int[dims[l]];
			for(int row=0; row<dims[l]; row++){
				final Function function=net.net[l][row].function;
				if(function instanceof BungeeFormula){
					throw new IllegalArgumentException("Formula continuation requires its formula-aware trainer");
				}
				hiddenFunc[l][row]=function;
				hiddenType[l][row]=function.type();
				if(function.type()==Function.BSIG || function.type()==Function.BTANH){bungeeNodes++;}
			}
		}
		if(bungeeNodes>0){
			if(!bungeeLambdaSet){throw new IllegalArgumentException("Bungee continuation requires explicit bungeelambda");}
			validateBungeeMetadata(net);
		}
		nativeOutputFunctions=new Function[numOutputs];
		for(int head=0; head<numOutputs; head++){
			final Function function=net.net[layers][head].function;
			if(function instanceof BungeeFormula || function.type()==Function.BSIG || function.type()==Function.BTANH){
				throw new IllegalArgumentException("Bungee functions are supported only on hidden nodes during native continuation");
			}
			nativeOutputFunctions[head]=function;
		}
	}

	/** Identical float subtract, multiply and clip operations to CellNet.normalizeInput.
	 * Returning a float also preserves native preprocessing on the scalar-double trainer. */
	private float nativeInput(final float value, final int column){
		if(nativeMean==null){return value;}
		float result=value-nativeMean[column];
		result*=nativeInverseStd[column];
		if(!Float.isFinite(result)){throw new IllegalArgumentException("Nonfinite normalized input at column "+column);}
		if(nativeClip>0){result=result>nativeClip ? nativeClip : result< -nativeClip ? -nativeClip : result;}
		return result;
	}

	/** Legacy output arithmetic is unchanged unless native preservation is selected. */
	private double outputActivation(final double value, final int head){
		return preserveNative ? nativeOutputFunctions[head].activate(value) : fin(value, finalType);
	}

	private double outputDerivative(final double value, final double output, final int head){
		return preserveNative ? nativeOutputFunctions[head].derivativeXFX(value, output) : finDeriv(output, finalType);
	}

	/** Restores only the new bungee lineage; legacy admission stays unchanged. */
	private boolean restoreBungeeFunctions(){
		assert(netIn!=null && net!=null) : "Bungee restoration requires the already loaded source network";
		for(int l=1; l<layers; l++){
			for(Cell cell : net.net[l]){
				final int type=cell.function.type();
				if(type==Function.BSIG || type==Function.BTANH){bungeeNodes++;}
			}
		}
		if(bungeeNodes==0){return false;}
		if(hiddenSpecSet || !bungeeLambdaSet){
			throw new IllegalArgumentException("Bungee netin preserves its saved hidden functions; omit hidden= and specify bungeelambda= explicitly");
		}
		validateBungeeMetadata(net);
		hiddenFunc=new Function[dims.length][];
		hiddenType=new int[dims.length][];
		for(int l=1; l<layers; l++){
			hiddenFunc[l]=new Function[dims[l]];
			hiddenType[l]=new int[dims[l]];
			for(int i=0; i<dims[l]; i++){
				hiddenFunc[l][i]=net.net[l][i].function;
				hiddenType[l][i]=hiddenFunc[l][i].type();
			}
		}
		return true;
	}

	/** Bungee is a new lineage: missing or incompatible metadata is not legacy
	 * compatibility. An explicit CLI lambda may change strength, but the source
	 * must still identify its own valid strength and the same reduction/epsilon. */
	public static void validateBungeeMetadata(final CellNet source){
		if(source==null){throw new IllegalArgumentException("Bungee continuation requires a source network");}
		for(final Cell[] layer:source.net){
			for(final Cell cell:layer){
				if(cell.function instanceof BungeeFormula){
					throw new IllegalArgumentException("Formula networks support native inference; use the formula-aware GPU trainer for continuation");
				}
			}
		}
		assert(source.tags!=null) : "CellNetParser and CellNet.header require a nonnull custom-metadata map";
		final String epsilon=source.tags.get("bungee_epsilon");
		final String lambda=source.tags.get("bungee_lambda");
		final String reduction=source.tags.get("bungee_reduction");
		if(epsilon==null || lambda==null || !BUNGEE_REDUCTION.equals(reduction)){
			throw new IllegalArgumentException("Bungee continuation requires epsilon, lambda and compatible reduction metadata");
		}
		final double savedEpsilon=Double.parseDouble(epsilon), savedLambda=Double.parseDouble(lambda);
		if(savedEpsilon!=BTanh.EPSILON || !Double.isFinite(savedLambda) || savedLambda<0){
			throw new IllegalArgumentException("Invalid or incompatible bungee metadata: epsilon="+epsilon+", lambda="+lambda);
		}
	}

	/** Adds the per-row restoring gradient; batch reduction later divides by
	 * weight mass. One neuron denominator spans all bungee hidden layers. */
	private double addRestoringGradient(final double taskGradient, final Function function,
			final double preactivation, final double rowWeight){
		assert(Double.isFinite(rowWeight) && rowWeight>0) : "Restoring and task gradients must share validated row weights";
		final double unit=function.restoringGradient(preactivation);
		if(unit==0 || bungeeLambda==0){return taskGradient;}
		assert(bungeeNodes>0) : "Only registered bungee neurons contribute restoring force; denominator must count them";
		return taskGradient+(bungeeLambda/bungeeNodes)*rowWeight*unit;
	}

	/**
	 * Loads an existing net to continue training from, instead of random initialization.
	 * Supplies dims if they were not given and validates them if they were.
	 */
	private void loadInitialNet(){
		net=CellNetParser.load(netIn);
		if(net==null){throw new RuntimeException("Could not load a net from "+netIn);}
		if(preserveNative){
			ShrinkNNPruner.validate(net);
			if(CellNet.OUT_DENSE || !CellNet.codingA48Out){
				throw new IllegalArgumentException("preservenative requires explicit sparse A48 output to retain live zero edges");
			}
			nativeParent=net;
			net=net.copySparseForTraining();
			nativeMean=net.inputMeanCopy();
			nativeInverseStd=net.inputInverseStdCopy();
			nativeClip=net.inputClip();
		}
		if(padLayers){
			throw new IllegalArgumentException("pad8 cannot be combined with netin: padding "
				+"would change the architecture away from the loaded net");
		}
		final int[] netDims=new int[net.net.length];
		for(int i=0; i<netDims.length; i++){netDims[i]=net.net[i].length;}
		if(dims==null){
			dims=netDims;
		}else if(!Arrays.equals(dims, netDims)){
			throw new IllegalArgumentException("dims="+Arrays.toString(dims)
				+" does not match the net in "+netIn+" "+Arrays.toString(netDims));
		}
		outstream.println("netin: continuing from "+netIn+" "+Arrays.toString(dims)
			+(preserveNative ? "; preserving saved functions, topology and input preprocessing"
			: "; training in RAW input space, no re-standardization"));
	}

	/**
	 * Confirms the weights were extracted correctly, by checking that this trainer's own
	 * forward pass reproduces the loaded net's output on the first min(1000,numSamples)
	 * training samples within tolerance 1e-3.
	 * <p>
	 * This is the check that matters for netin, and it is NOT the same as the export
	 * round-trip: that one compares the written net against the in-memory model, so if both
	 * are wrong in the same way it passes anyway. This bounded prefix compares against an
	 * INDEPENDENT implementation -- CellNet's own feedForward.
	 */
	private void verifyLoadedNet(){
		if(preserveNative){
			verifyNativeExtraction(trainingData);
			if(validationData!=null){verifyNativeExtraction(validationData);}
			outstream.println("Native continuation: preserved topology and checked every supplied input against the source before updates");
			nativeParent=null;
			return;
		}
		final int n=Math.min(1000, numSamples);
		double maxDiff=0;
		for(int s=0; s<n; s++){
			final float[] vector=trainingData.inputs[s];
			net.applyInput(vector);
			net.feedForward();
			final double[] b=predict(vector, weights, bias);
			for(int k=0; k<numOutputs; k++){
				maxDiff=Math.max(maxDiff, Math.abs(net.getOutput(k)-b[k]));
			}
		}
		final boolean ok=(maxDiff<1e-3);
		if(nativeValidation || initialCandidate || metricsOut!=null){
			outstream.println("netin load check vs source net: maxDiff="+plain(maxDiff)+" over "+n
				+" samples "+(ok ? "(OK)" : "(FAILED - weights were not extracted correctly)"));
		}else{
			outstream.println(String.format(
				"netin load check vs source net: maxDiff=%.2e over %d samples %s",
				maxDiff, n, (ok ? "(OK)" : "(FAILED - weights were not extracted correctly)")));
		}
		if(!ok){
			throw new RuntimeException("netin verification failed; refusing to train from a "
				+"model that does not reproduce the net it was loaded from.");
		}
	}

	/** Check representation conversion separately from the selected training backend.
	 * The fixed FP32 bound matches node-fold parity; no optimizer update may hide a miss. */
	private void verifyNativeExtraction(final RegressionData data){
		assert(nativeParent!=null && preserveNative) : "Extraction compares against the untouched source network";
		for(int row=0; row<data.size(); row++){
			final float[] input=data.inputs[row];
			nativeParent.applyInput(input).feedForward();
			net.applyInput(input).feedForward();
			final float[] trainedFloat=useSimd ? predictF(input,actF) : null;
			final double[] trainedDouble=useSimd ? null : predict(input,weights,bias);
			for(int head=0; head<numOutputs; head++){
				final double original=nativeParent.getOutput(head);
				final double copied=net.getOutput(head);
				final double trained=useSimd ? trainedFloat[head] : trainedDouble[head];
				final double tolerance=1e-5+2e-5*Math.abs(original);
				if(!Double.isFinite(original) || !Double.isFinite(copied) || !Double.isFinite(trained)){
					throw new IllegalStateException("Nonfinite native continuation prediction at row "+row+", output "+head);
				}
				if(Math.abs(original-copied)>tolerance || Math.abs(original-trained)>tolerance){
					throw new IllegalStateException("Native continuation extraction differs at row "+row+", output "+head
						+"; source="+plain(original)+", copied="+plain(copied)+", trainer="+plain(trained));
				}
			}
		}
	}

	/** Exact full-precision checkpoint structure and preprocessing, independent of predictions. */
	public static void verifyNativeRoundTrip(final CellNet expected, final CellNet actual){
		if(expected==null || actual==null || actual.dense || actual.weightBits()!=32 || !Arrays.equals(expected.dims, actual.dims)
			|| !Arrays.equals(expected.inputMeanCopy(), actual.inputMeanCopy())
			|| !Arrays.equals(expected.inputInverseStdCopy(), actual.inputInverseStdCopy())
			|| Float.floatToIntBits(expected.inputClip())!=Float.floatToIntBits(actual.inputClip())){
			throw new IllegalStateException("Native checkpoint changed representation, dimensions or input preprocessing");
		}
		for(int l=1; l<expected.layers; l++){
			for(int row=0; row<expected.dims[l]; row++){
				final Cell before=expected.net[l][row];
				final Cell after=actual.net[l][row];
				if(!before.function.name().equals(after.function.name()) || !Arrays.equals(before.inputs,after.inputs)
					|| !Arrays.equals(before.weights,after.weights)
					|| Float.floatToIntBits(before.bias())!=Float.floatToIntBits(after.bias())){
					throw new IllegalStateException("Native checkpoint changed function, edge mask or parameter at layer "+l+", row "+row);
				}
			}
		}
	}

	/**
	 * Creates the CellNet that will later be exported and, when density is below 1,
	 * derives the edge mask from the topology CellNet generated for itself rather than
	 * reimplementing its edge selection.  Taking the mask from the net is what keeps the
	 * trained model and the written file agreeing about which edges exist.
	 * Masked-out weights are zeroed here and never updated afterward.
	 */
	private void buildNetAndMask(){
		if(preserveNative){
			edgeMask=new boolean[layers][];
			for(int l=0; l<layers; l++){
				final int cols=dims[l];
				edgeMask[l]=new boolean[weights[l].length];
				for(int row=0; row<dims[l+1]; row++){
					for(final int source:net.net[l+1][row].inputs){edgeMask[l][row*cols+source]=true;}
				}
			}
			return;
		}
		if(netIn==null){
			//Export assigns each cell's function explicitly. Initialize only topology
			//and weights so another trainer's global activation rates remain untouched.
			net=new CellNet(dims, Math.max(0, seed), density, density1, edgeBlockSize,
				new ArrayList<String>(), true);
			net.randomizeEdgesAndWeights();
		}//else the net was already loaded by loadInitialNet(), and IS the export target

		//With netin, any weight the source net left at exactly 0 is a pruned edge and must
		//stay pruned, exactly as it would from density=.
		if(netIn==null && density>=1 && density1<=0){return;}

		edgeMask=new boolean[layers][];
		long kept=0, total=0;
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final boolean[] mask=new boolean[rows*cols];
			final Cell[] layer=net.net[l+1];
			final double[] w=weights[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				final float[] netWeights=layer[i].weights;
				for(int j=0; j<cols; j++){
					//makeEdgesDense leaves unselected edges at exactly 0 and randomizes the rest
					final boolean on=(netWeights[j]!=0);
					mask[p+j]=on;
					if(on){kept++;}else{w[p+j]=0;}
					total++;
				}
			}
			edgeMask[l]=mask;
		}
		outstream.println("density="+density+": kept "+kept+" of "+total+" edges ("
			+String.format("%.1f%%", 100.0*kept/Math.max(1, total))+")");
	}

	/** @return The largest layer width, for scratch allocation */
	private int maxDim(){
		int max=0;
		for(int d : dims){max=Math.max(max, d);}
		return max;
	}

	/** Runs the training loop, retaining the best-validating weights. */
	private void train(){
		final int[] order=new int[numTrain];
		for(int i=0; i<numTrain; i++){order[i]=perm[i];}

		if(sortSamples){
			//Unseen samples start at the same default error magnitude ml.Sample uses, so
			//nothing has been "learned" until it has actually been visited once.
			sampleError=new float[numSamples];
			sampleEpoch=new int[numSamples];
			Arrays.fill(sampleError, 1f);
			if(setSize<1 || setSize>numTrain){setSize=numTrain;}
			outstream.println("sort=t: "+setSize+" of "+numTrain+" training samples per epoch");
		}

		if(useSimd){
			if(!preserveNative){setupFloat();} //Native preflight already initialized this exact backend once.
			setupGradientWorkers();
			outstream.println("simd=t: training in float (Shared.SIMD="+shared.Shared.SIMD
				+"); results will be close to but not identical to the scalar path");
		}

		long step=0;
		bestValid=Double.MAX_VALUE;

		//Resuming from a checkpoint restarts the cosine LR schedule and Adam's moment
		//estimates at full strength unless told otherwise -- observed in production (Brian,
		//2026-08-28) to knock an already-converged net backward for many epochs before it
		//recovers, if it recovers before epochs runs out. Auto-detecting startEpoch from the
		//loaded net's own #epochs header fixes the schedule; it does not restore Adam's
		//moments, which are not persisted in the .bbnet format -- a resumed run still takes a
		//smaller, LR-scaled kick at its first step for that reason.
		final int effStart=effectiveStartEpoch();
		if(effStart>1){
			outstream.println("resuming: net.epochsTrained="+net.epochsTrained
				+", continuing schedule at epoch "+effStart+" of "+epochs);
		}
		final int effPrintEvery=(printEvery>0) ? printEvery : Math.min(5, Math.max(1, epochs/20));
		ByteStreamWriter metrics=null;
		final ByteBuilder metricRow=ffmetrics==null ? null : new ByteBuilder();
		try{
			if(ffmetrics!=null){
				metrics=new ByteStreamWriter(ffmetrics);
				metrics.start();
				metrics.println("#validation_path="+(nativeValidation ? "native_fp32" : vsimd ? "trainer_float" : "trainer_double"));
				metrics.println("#simd_enabled="+Shared.SIMD+" global_batched_simd="+Shared.SIMD_FEED_FORWARD
					+" global_dot_simd="+Shared.SIMD_FMA+" network_batched_simd="+net.simdFF);
				metrics.println("epoch\toptimizer_updates\tlearning_rate\tonline_train_mse\tvalidation_mse\tbest_validation_mse\tselected");
			}
			if(initialCandidate){
				if(useSimd){syncFloatToDouble();}
				bestValid=validate();
				if(!Double.isFinite(bestValid)){throw new IllegalStateException("Initial validation loss is not finite");}
				bestWeights=deepCopy(weights);
				bestBias=deepCopy(bias);
				net.epochsTrained=effStart-1;
				exportNet();
				writeMetrics(metrics, metricRow, effStart-1, 0, 0, 0, bestValid, true, true);
			}
			for(int ep=effStart; ep<=epochs; ep++){
				final int active=(sortSamples ? prioritize(order, ep) : numTrain);
				if(!sortSamples){
					for(int i=numTrain-1; i>0; i--){
						final int j=randy.nextInt(i+1);
						final int t=order[i]; order[i]=order[j]; order[j]=t;
					}
				}
				final double lrNow=learningRate(lr, ep, epochs, lrFloorFraction);
				double trainMse=0;
				final double epochMass=trainingWeightMass(order, 0, active);

				for(int start=0; start<active; start+=batch){
					final int end=Math.min(active, start+batch);
					final double mass=trainingWeightMass(order, start, end);
					if(useSimd){
						if(gradientPool==null){//Exact legacy order for the default one-thread path
							zeroGradientsF();
							for(int s=start; s<end; s++){
								trainMse+=accumulateGradientF(order[s], actF, preActF,
									deltaF, gwF, gbF);
							}
						}else{
							trainMse+=accumulateParallelBatchF(order, start, end);
						}
					}else{
						zeroGradients();
						for(int s=start; s<end; s++){
							trainMse+=accumulateGradient(order[s]);
						}
					}

					step++;
					if(useSimd){applyAdamF(mass, step, lrNow);}else{applyAdam(mass, step, lrNow);}
					if(normalize && normFactor>1e-4f){normalizeWeights();}
				}

				if(useSimd){syncFloatToDouble();}
				final double validMse=validate();
				final boolean improved=validMse<bestValid;
				if(improved){
					bestValid=validMse;
					bestWeights=deepCopy(weights);
					bestBias=deepCopy(bias);
					//Checkpoint: persist the improved net immediately, so a job killed mid-run
					//(node failure, preemption) doesn't lose all epochs of progress -- only
					//whatever improvement happened since the last checkpoint (Brian, 2026-08-27).
					//weights/bias at this point ARE the just-improved values exportNet reads.
					//Recording the epoch here (not just at loop end) is what lets a future netin=
					//resume auto-detect the right startEpoch, even if this job dies before epochs
					//is reached (Brian, 2026-08-28).
					net.epochsTrained=ep;
					exportNet();
				}
				writeMetrics(metrics, metricRow, ep, step, lrNow, trainMse/epochMass, validMse, improved, false);
				if(ep%effPrintEvery==0 || ep==effStart || ep==epochs){
					outstream.println(String.format(
						"epoch %d lr=%.5f trainMSE=%.6f valMSE=%.6f best=%.6f",
						ep, lrNow, trainMse/epochMass, validMse, bestValid));
				}
			}
		}finally{
			try{shutdownGradientWorkers();}
			finally{if(metrics!=null){errorState|=metrics.poisonAndWait();}}
		}

		if(bestWeights!=null){weights=bestWeights; bias=bestBias;}
	}

	/** Validate the absolute schedule before output ownership or training resources are acquired. */
	private int effectiveStartEpoch(){
		final long candidate=startEpoch>0 ? startEpoch
			: netIn!=null && net.epochsTrained>0 ? net.epochsTrained+1L : 1L;
		if(candidate<1 || candidate>epochs){
			throw new IllegalArgumentException("startEpoch="+candidate+" exceeds epochs="+epochs
				+"; nothing left to train (net.epochsTrained="+net.epochsTrained+")");
		}
		return (int)candidate;
	}

	/** Writes only measured values; the zero-update row has no learning rate or training-pass loss. */
	private void writeMetrics(final ByteStreamWriter writer, final ByteBuilder row, final int epoch,
			final long updates, final double rate, final double trainMse, final double validMse,
			final boolean selected, final boolean initial){
		if(writer==null){return;}
		assert(row!=null && epoch>=0 && updates>=0) : "Epoch metrics describe an existing candidate and its completed optimizer updates";
		if(!Double.isFinite(validMse) || !Double.isFinite(bestValid) || (!initial && !Double.isFinite(trainMse))){
			throw new IllegalStateException("Cannot record nonfinite measured losses");
		}
		row.clear().append(epoch).tab().append(updates).tab();
		if(initial){row.append("NA\tNA");}
		else{row.append(plain(rate)).tab().append(plain(trainMse));}
		writer.print(row.tab().append(plain(validMse)).tab().append(plain(bestValid)).tab().append(selected).nl());
	}

	/** Round-trip decimal metadata; exponent notation is not admitted in new recovery outputs. */
	private static String plain(final double value){
		if(!Double.isFinite(value)){throw new IllegalStateException("Cannot format a nonfinite recovery measurement");}
		return BigDecimal.valueOf(value).toPlainString();
	}

	/**
	 * Orders the training indices by priority and returns how many to train this epoch.
	 * <p>
	 * Priority follows ml.Sample.calcPivot(): error magnitude, minus a decay in the epoch
	 * the sample was last visited, sorted descending.  The decay term is what makes this
	 * safe — without it a sample the net happens to fit early would never be revisited and
	 * could drift arbitrarily far out of date.  The excess-error branch in calcPivot() is
	 * deliberately not ported: it distinguishes overshooting a positive label from
	 * undershooting it, which has no meaning for a continuous target.
	 * <p>
	 * Sorting is done on packed longs (sortable float key in the high half, index in the
	 * low half) to avoid boxing every index.  The selected prefix is then shuffled, so
	 * batches stay mixed rather than being ordered hardest-first inside the batch.
	 *
	 * @param order Training indices, reordered in place
	 * @param epoch Current epoch, 1-based
	 * @return Number of leading entries of order to train on
	 */
	private int prioritize(final int[] order, final int epoch){
		final long[] keys=new long[numTrain];
		for(int i=0; i<numTrain; i++){
			final int s=order[i];
			final float pivot=sampleError[s]-sampleEpoch[s]*EPOCH_MULT;
			//Negate for descending, then map to a signed-order-preserving int
			keys[i]=(((long)sortableInt(-pivot))<<32) | (s & 0xFFFFFFFFL);
		}
		Arrays.sort(keys);
		for(int i=0; i<numTrain; i++){order[i]=(int)(keys[i] & 0xFFFFFFFFL);}

		final int active=Math.min(setSize, numTrain);
		for(int i=active-1; i>0; i--){//shuffle only the selected prefix
			final int j=randy.nextInt(i+1);
			final int t=order[i]; order[i]=order[j]; order[j]=t;
		}
		for(int i=0; i<active; i++){sampleEpoch[order[i]]=epoch;}
		return active;
	}

	/** Maps a float onto an int whose signed ordering matches the float's ordering.
	 * @param f Value to map
	 * @return Order-preserving int */
	private static int sortableInt(final float f){
		final int i=Float.floatToIntBits(f);
		return (i>=0) ? i : (i ^ 0x7FFFFFFF);
	}

	/**
	 * Builds float mirrors of the model for the vectorized path.
	 * Each neuron gets its own contiguous float[] because simd.Vector.fma operates on whole
	 * arrays with no offset, and a transposed copy is kept per layer because the backward
	 * pass reads the weight matrix column-wise, which is neither contiguous nor vectorizable
	 * in row-major order.
	 */
	private void setupFloat(){
		weightsF=new float[layers][][]; gwF=new float[layers][][]; wT=new float[layers][][];
		mWF=new float[layers][][]; vWF=new float[layers][][];
		biasF=new float[layers][]; gbF=new float[layers][];
		mBF=new float[layers][]; vBF=new float[layers][];
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			weightsF[l]=new float[rows][cols]; gwF[l]=new float[rows][cols];
			mWF[l]=new float[rows][cols]; vWF[l]=new float[rows][cols];
			biasF[l]=new float[rows]; gbF[l]=new float[rows];
			mBF[l]=new float[rows]; vBF[l]=new float[rows];
			wT[l]=new float[cols][rows];
			final double[] w=weights[l], b=bias[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				biasF[l][i]=(float)b[i];
				for(int j=0; j<cols; j++){weightsF[l][i][j]=(float)w[p+j];}
			}
		}
		actF=new float[dims.length][]; deltaF=new float[dims.length][];
		preActF=new float[dims.length][];
		for(int i=0; i<dims.length; i++){actF[i]=new float[dims[i]]; deltaF[i]=new float[dims[i]];
			preActF[i]=new float[dims[i]];}
		refreshTranspose();
		if(useSparse && edgeMask!=null){buildSparse();}
		if(vsimd){
			scratchActF=new float[dims.length][];
			for(int i=0; i<dims.length; i++){scratchActF[i]=new float[dims[i]];}
		}
	}

	/** Allocates a fixed worker pool.  Worker 0 aliases the master's SIMD scratch and
	 * gradient arrays, additional workers own distinct arrays, and each task gets exclusive
	 * access to its assigned worker while Adam/model updates remain serial. */
	private void setupGradientWorkers(){
		gradientThreadCount=Math.min(threads, Math.min(batch, numTrain));
		if(gradientThreadCount<=1){return;}
		gradientWorkers=new ArrayList<GradWorker>(gradientThreadCount);
		gradientWorkers.add(new GradWorker(actF, preActF, deltaF, gwF, gbF));
		for(int i=1; i<gradientThreadCount; i++){
			gradientWorkers.add(new GradWorker(newFloatLayerBuffers(), newFloatLayerBuffers(),
				newFloatLayerBuffers(), newFloatWeightBuffers(), newFloatBiasBuffers()));
		}
		gradientPool=Executors.newFixedThreadPool(gradientThreadCount);
		validateWorkers=new ArrayList<ValidateWorker>(gradientThreadCount);
		for(int i=0; i<gradientThreadCount; i++){validateWorkers.add(new ValidateWorker());}
		outstream.println("threads="+gradientThreadCount
			+": deterministic per-worker SIMD gradients and validation; Adam reduction remains serial");
	}

	/** @return Fresh per-layer activation or delta buffers. */
	private float[][] newFloatLayerBuffers(){
		final float[][] x=new float[dims.length][];
		for(int i=0; i<dims.length; i++){x[i]=new float[dims[i]];}
		return x;
	}

	/** @return Fresh per-layer weight-gradient buffers. */
	private float[][][] newFloatWeightBuffers(){
		final float[][][] x=new float[layers][][];
		for(int l=0; l<layers; l++){x[l]=new float[dims[l+1]][dims[l]];}
		return x;
	}

	/** @return Fresh per-layer bias-gradient buffers. */
	private float[][] newFloatBiasBuffers(){
		final float[][] x=new float[layers][];
		for(int l=0; l<layers; l++){x[l]=new float[dims[l+1]];}
		return x;
	}

	/**
	 * Builds the index sets for sparse forward and backward passes, once.
	 * Only the VALUES change as training proceeds, so the indices are built here and only
	 * refreshed values are copied afterwards.
	 * <p>
	 * Index sets are built in ascending order deliberately. Sorted unique indices mean a
	 * full-width sparse row is an identity map, so callers can route those rows directly
	 * to dense Vector overloads while shorter rows retain indexed sparse semantics.
	 */
	private void buildSparse(){
		spWIdx=new int[layers][][]; spTIdx=new int[layers][][];
		spW=new float[layers][][]; spT=new float[layers][][];
		long keptFwd=0;
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final boolean[] mask=edgeMask[l];
			spWIdx[l]=new int[rows][]; spW[l]=new float[rows][];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				int n=0;
				for(int j=0; j<cols; j++){if(mask[p+j]){n++;}}
				final int[] idx=new int[n];
				for(int j=0, k=0; j<cols; j++){if(mask[p+j]){idx[k++]=j;}}
				spWIdx[l][i]=idx; spW[l][i]=new float[n];
				keptFwd+=n;
			}
			spTIdx[l]=new int[cols][]; spT[l]=new float[cols][];
			for(int j=0; j<cols; j++){
				int n=0;
				for(int i=0; i<rows; i++){if(mask[i*cols+j]){n++;}}
				final int[] idx=new int[n];
				for(int i=0, k=0; i<rows; i++){if(mask[i*cols+j]){idx[k++]=i;}}
				spTIdx[l][j]=idx; spT[l][j]=new float[n];
			}
		}
		refreshSparse();
		outstream.println("sparse kernels: "+keptFwd+" live edges; block="+edgeBlockSize
			+((edgeBlockSize&7)==0 ? " (vectorized)" : " (scalar gather; use edgeblock=8 to vectorize)"));
	}

	/** Copies current weight values into the sparse views; the index sets never change. */
	private void refreshSparse(){
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final float[][] w=weightsF[l];
			for(int i=0; i<rows; i++){
				final int[] idx=spWIdx[l][i]; final float[] dst=spW[l][i]; final float[] wi=w[i];
				for(int k=0; k<idx.length; k++){dst[k]=wi[idx[k]];}
			}
			for(int j=0; j<cols; j++){
				final int[] idx=spTIdx[l][j]; final float[] dst=spT[l][j];
				for(int k=0; k<idx.length; k++){dst[k]=w[idx[k]][j];}
			}
		}
	}

	/** Rebuilds the transposed weight views after the weights change. */
	private void refreshTranspose(){
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final float[][] w=weightsF[l], t=wT[l];
			for(int i=0; i<rows; i++){
				final float[] wi=w[i];
				for(int j=0; j<cols; j++){t[j][i]=wi[j];}
			}
		}
	}

	/**
	 * Vectorized forward and backward pass for one sample.
	 * @param sample Index of the sample
	 * @return Possibly weighted sum of squared output errors for this sample
	 */
	private double accumulateGradientF(final int sample, final float[][] actLocal,
			final float[][] preActLocal, final float[][] deltaLocal,
			final float[][][] gwLocal, final float[][] gbLocal){
		final float[] vector=trainingData.inputs[sample];
		final float[] target=trainingData.targets[sample];
		final float[] a0=actLocal[0];
		for(int i=0; i<numInputs; i++){a0[i]=preserveNative ? nativeInput(vector[i],i) : (float)((vector[i]-mean[i])/sd[i]);}

		for(int l=0; l<layers; l++){
			final int rows=dims[l+1];
			final float[][] w=weightsF[l];
			final float[] b=biasF[l], prev=actLocal[l], next=actLocal[l+1];
			if(spW==null){
				for(int i=0; i<rows; i++){
					final float z=b[i]+simd.Vector.fma(prev, w[i]);
					if(hiddenFunc!=null){preActLocal[l+1][i]=z;}
					next[i]=(l==layers-1) ? (float)outputActivation(z, i)
						: (float)(hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
				}
			}else{//gather only the live edges instead of multiplying through the pruned zeros
				final float[][] sw=spW[l]; final int[][] si=spWIdx[l];
				for(int i=0; i<rows; i++){
					final float[] swi=sw[i];
					final float z=b[i]+(swi.length==prev.length ? simd.Vector.fma(swi, prev) :
						simd.Vector.fma(swi, prev, si[i], edgeBlockSize, true));
					if(hiddenFunc!=null){preActLocal[l+1][i]=z;}
					next[i]=(l==layers-1) ? (float)outputActivation(z, i)
						: (float)(hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
				}
			}
		}

		final float[] outs=actLocal[layers];
		final double rowWeight=trainingData.rowWeights==null ? 1 : trainingData.rowWeights[sample];
		double sqErr=0, absErr=0;
		for(int k=0; k<numOutputs; k++){
			final double outv=outs[k];
			final double err=outv-target[k];
			sqErr+=err*err;
			absErr+=Math.abs(err);
			deltaLocal[layers][k]=(float)(2*err*outputDerivative(preActLocal[layers][k], outv, k));
			if(trainingData.rowWeights!=null){deltaLocal[layers][k]=(float)(deltaLocal[layers][k]*rowWeight);}
		}
		if(sampleError!=null){sampleError[sample]=(float)(absErr/numOutputs);}

		for(int l=layers-1; l>=0; l--){
			final int rows=dims[l+1], cols=dims[l];
			final float[] prev=actLocal[l], dNext=deltaLocal[l+1], gb=gbLocal[l];
			final float[][] gw=gwLocal[l];
			for(int i=0; i<rows; i++){
				final float d=dNext[i];
				gb[i]+=d;
				simd.Vector.addProduct(gw[i], prev, d);//gw[i] += prev*d
			}
			if(l>0){
				final float[] dCur=deltaLocal[l];
				if(spT==null){
					final float[][] t=wT[l];
					for(int j=0; j<cols; j++){
						final double taskGradient=simd.Vector.fma(dNext, t[j])*(hiddenFunc==null
							? (1-prev[j]*prev[j])
							: hiddenFunc[l][j].derivativeXFX(preActLocal[l][j], prev[j]));
						dCur[j]=(float)addRestoringGradient(taskGradient, hiddenFunc==null ? Tanh.instance : hiddenFunc[l][j],
							preActLocal[l][j], rowWeight);
					}
				}else{
					final float[][] st=spT[l]; final int[][] si=spTIdx[l];
					for(int j=0; j<cols; j++){
						final float[] stj=st[j];
						final double taskGradient=(stj.length==dNext.length ? simd.Vector.fma(stj, dNext) :
							simd.Vector.fma(stj, dNext, si[j], edgeBlockSize, true))
							*(hiddenFunc==null ? (1-prev[j]*prev[j])
								: hiddenFunc[l][j].derivativeXFX(preActLocal[l][j], prev[j]));
						dCur[j]=(float)addRestoringGradient(taskGradient, hiddenFunc==null ? Tanh.instance : hiddenFunc[l][j],
							preActLocal[l][j], rowWeight);
					}
				}
			}
		}
		return trainingData.rowWeights==null ? sqErr : sqErr*rowWeight;
	}

	/** Runs one batch on fixed worker partitions and reduces gradients in worker order. */
	private double accumulateParallelBatchF(final int[] order, final int start, final int end){
		final int activeWorkers=Math.min(gradientThreadCount, end-start);
		final int base=(end-start)/activeWorkers, extra=(end-start)%activeWorkers;
		int from=start;
		for(int i=0; i<activeWorkers; i++){
			final int to=from+base+(i<extra ? 1 : 0);
			gradientWorkers.get(i).prepare(order, from, to);
			from=to;
		}

		final List<Future<Void>> futures;
		try{
			futures=gradientPool.invokeAll(gradientWorkers.subList(0, activeWorkers));
		}catch(InterruptedException e){
			Thread.currentThread().interrupt();
			throw new RuntimeException("Interrupted while accumulating a training batch.", e);
		}
		for(Future<Void> future : futures){
			try{future.get();}
			catch(InterruptedException e){
				Thread.currentThread().interrupt();
				throw new RuntimeException("Interrupted while joining a training batch.", e);
			}catch(ExecutionException e){
				final Throwable cause=e.getCause();
				if(cause instanceof Error){throw (Error)cause;}
				if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
				throw new RuntimeException("Gradient worker failed.", cause);
			}
		}

		double sqErr=0;
		for(int i=0; i<activeWorkers; i++){sqErr+=gradientWorkers.get(i).sqErr;}
		for(int i=1; i<activeWorkers; i++){addGradientsF(gradientWorkers.get(i));}
		return sqErr;
	}

	/** Adds one worker's private gradients into the master accumulators. */
	private void addGradientsF(final GradWorker worker){
		for(int l=0; l<layers; l++){
			for(int i=0; i<gwF[l].length; i++){simd.Vector.add(gwF[l][i], worker.gw[l][i]);}
			simd.Vector.add(gbF[l], worker.gb[l]);
		}
	}

	/** Requests worker interruption after the epoch loop exits or throws. */
	private void shutdownGradientWorkers(){
		if(gradientPool!=null){
			gradientPool.shutdownNow();
			gradientPool=null;
		}
	}

	/** Float Adam update, then refresh the transpose the backward pass reads.
	 * @param mass Sum of row weights, or batch size for legacy unweighted input
	 * @param step Global step count
	 * @param lrNow Current learning rate */
	private void applyAdamF(final double mass, final long step, final double lrNow){
		final float divisor=(float)mass;
		if(!Float.isFinite(divisor) || divisor<=0){throw new IllegalArgumentException("Float batch weight mass is not representable: "+mass);}
		final float c1=(float)(1-Math.pow(BETA1, step)), c2=(float)(1-Math.pow(BETA2, step));
		final float b1=(float)BETA1, b2=(float)BETA2, eps=(float)EPS, lrF=(float)lrNow, wdF=(float)wd;
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final boolean[] mask=(edgeMask==null) ? null : edgeMask[l];
			final float[][] w=weightsF[l], gw=gwF[l], mw=mWF[l], vw=vWF[l];
			final float[] b=biasF[l], gb=gbF[l], mb=mBF[l], vb=vBF[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				final float[] wi=w[i], gi=gw[i], mi=mw[i], vi=vw[i];
				for(int j=0; j<cols; j++){
					if(mask!=null && !mask[p+j]){continue;}
					final float g=gi[j]/divisor+wdF*wi[j];
					mi[j]=b1*mi[j]+(1-b1)*g;
					vi[j]=b2*vi[j]+(1-b2)*g*g;
					wi[j]-=lrF*(mi[j]/c1)/((float)Math.sqrt(vi[j]/c2)+eps);
				}
				final float g=gb[i]/divisor;
				mb[i]=b1*mb[i]+(1-b1)*g;
				vb[i]=b2*vb[i]+(1-b2)*g*g;
				b[i]-=lrF*(mb[i]/c1)/((float)Math.sqrt(vb[i]/c2)+eps);
			}
		}
		//Only the values moved; sparse index sets are structural and never change.
		if(spW==null){refreshTranspose();}else{refreshSparse();}
	}

	/**
	 * Z-score weight standardization, ported from CellNet.normalizeDense().
	 * Statistics are taken over NON-ZERO weights only and zeros are left untouched, so a
	 * density mask survives normalization; the result is blended with the original by
	 * normFactor rather than replacing it, and magnitudes are floored to avoid underflow.
	 * The blend strength decays after each application, so normalization is strong early
	 * and fades as training settles.
	 */
	private void normalizeWeights(){
		for(int l=0; l<layers; l++){
			if(useSimd){normalizeLayerF(weightsF[l]);}
			else{normalizeLayer(weights[l]);}
		}
		//TODO: Probable bug (untested): normalization changes weightsF after applyAdamF
		//refreshed spW/spT, but only wT is refreshed below. Sparse forward/backward
		//passes can then read stale values when useSimd && spW!=null and
		//normalize && normFactor>1e-4f; sparse and normalize are off by default.
		if(useSimd){refreshTranspose();}
		normFactor*=normShrink;
	}

	/** @param w One layer's weights, flat row-major */
	private void normalizeLayer(final double[] w){
		double sum=0, sumSq=0; int n=0;
		for(double f : w){if(f!=0){sum+=f; sumSq+=f*f; n++;}}
		if(n<2){return;}
		final double mean=sum/n;
		double stdev=Math.sqrt(Math.max(0, sumSq/n-mean*mean));
		if(stdev<0.001){stdev=0.001;}
		final double invStdev=1/stdev, keep=1-normFactor;
		for(int i=0; i<w.length; i++){
			final double f=w[i];
			if(f!=0){
				final double target=(f-mean)*invStdev;
				final double v=keep*f+normFactor*target;
				w[i]=(Math.abs(v)<1e-12) ? 1e-12 : v;
			}
		}
	}

	/** @param layer One layer's weights, one row per neuron; statistics span the whole layer
	 * exactly as CellNet.normalizeDense does, not each neuron separately */
	private void normalizeLayerF(final float[][] layer){
		double sum=0, sumSq=0; int n=0;
		for(float[] w : layer){
			for(float f : w){if(f!=0){sum+=f; sumSq+=f*f; n++;}}
		}
		if(n<2){return;}
		final double mean=sum/n;
		double stdev=Math.sqrt(Math.max(0, sumSq/n-mean*mean));
		if(stdev<0.001){stdev=0.001;}
		final double invStdev=1/stdev, keep=1-normFactor;
		for(float[] w : layer){
			for(int i=0; i<w.length; i++){
				final float f=w[i];
				if(f!=0){
					final double target=(f-mean)*invStdev;
					final double v=keep*f+normFactor*target;
					w[i]=(float)((Math.abs(v)<1e-12) ? 1e-12 : v);
				}
			}
		}
	}

	/** Clears the float gradient accumulators. */
	private void zeroGradientsF(){
		zeroGradientsF(gwF, gbF);
	}

	/** Clears one worker's float gradient accumulators. */
	private void zeroGradientsF(final float[][][] gw, final float[][] gb){
		for(int l=0; l<layers; l++){
			for(float[] row : gw[l]){Arrays.fill(row, 0f);}
			Arrays.fill(gb[l], 0f);
		}
	}

	/** Copies the float model back into the double arrays, so validation, export and the
	 * round-trip check all keep running on one code path regardless of how training ran. */
	private void syncFloatToDouble(){
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final double[] w=weights[l], b=bias[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				b[i]=biasF[l][i];
				for(int j=0; j<cols; j++){w[p+j]=weightsF[l][i][j];}
			}
		}
	}

	/** Clears the gradient accumulators in place, rather than reallocating per batch. */
	private void zeroGradients(){
		for(int l=0; l<layers; l++){
			Arrays.fill(gW[l], 0);
			Arrays.fill(gB[l], 0);
		}
	}

	/**
	 * Forward and backward pass for one sample, accumulating into gW and gB.
	 * @param sample Index of the sample
	 * @return Possibly weighted sum of squared output errors for this sample
	 */
	private double accumulateGradient(final int sample){
		final float[] vector=trainingData.inputs[sample];
		final float[] target=trainingData.targets[sample];
		final double[] a0=act[0];
		for(int i=0; i<numInputs; i++){a0[i]=preserveNative ? nativeInput(vector[i],i) : (vector[i]-mean[i])/sd[i];}

		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final double[] w=weights[l], b=bias[l], prev=act[l], next=act[l+1];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				double z=b[i];
				for(int j=0; j<cols; j++){z+=w[p+j]*prev[j];}
				if(hiddenFunc!=null){preAct[l+1][i]=z;}
				next[i]=(l==layers-1) ? outputActivation(z, i)
					: (hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
			}
		}

		final double[] outs=act[layers];
		final double rowWeight=trainingData.rowWeights==null ? 1 : trainingData.rowWeights[sample];
		double sqErr=0, absErr=0;
		for(int k=0; k<numOutputs; k++){
			final double outv=outs[k];
			final double err=outv-target[k];
			sqErr+=err*err;
			absErr+=Math.abs(err);
			delta[layers][k]=2*err*outputDerivative(preAct[layers][k], outv, k);
			if(trainingData.rowWeights!=null){delta[layers][k]*=rowWeight;}
		}
		if(sampleError!=null){sampleError[sample]=(float)(absErr/numOutputs);}

		for(int l=layers-1; l>=0; l--){
			final int rows=dims[l+1], cols=dims[l];
			final double[] w=weights[l], gw=gW[l], gb=gB[l];
			final double[] prev=act[l], dNext=delta[l+1];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				final double d=dNext[i];
				gb[i]+=d;
				for(int j=0; j<cols; j++){gw[p+j]+=d*prev[j];}
			}
			if(l>0){
				final double[] dCur=delta[l];
				for(int j=0; j<cols; j++){
					double sum=0;
					for(int i=0; i<rows; i++){sum+=dNext[i]*w[i*cols+j];}
					final double taskGradient=sum*(hiddenFunc==null ? (1-prev[j]*prev[j])
						: hiddenFunc[l][j].derivativeXFX(preAct[l][j], prev[j]));
					dCur[j]=addRestoringGradient(taskGradient, hiddenFunc==null ? Tanh.instance : hiddenFunc[l][j],
						preAct[l][j], rowWeight);
				}
			}
		}
		return trainingData.rowWeights==null ? sqErr : sqErr*rowWeight;
	}

	/**
	 * Applies one Adam update using the accumulated gradients.
	 * @param mass Row weight mass used for gradient averaging
	 * @param step Global step count, for bias correction
	 * @param lrNow Current learning rate
	 */
	private void applyAdam(final double mass, final long step, final double lrNow){
		assert(Double.isFinite(mass) && mass>0) : "Validated positive row weights must have finite batch mass";
		final double c1=1-Math.pow(BETA1, step), c2=1-Math.pow(BETA2, step);
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final double[] w=weights[l], b=bias[l];
			final double[] gw=gW[l], gb=gB[l];
			final double[] mw=mW[l], vw=vW[l], mb=mB[l], vb=vB[l];
			final boolean[] mask=(edgeMask==null) ? null : edgeMask[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				for(int j=0; j<cols; j++){
					final int q=p+j;
					if(mask!=null && !mask[q]){continue;}//pruned edge stays exactly 0
					final double g=gw[q]/mass+wd*w[q];
					mw[q]=BETA1*mw[q]+(1-BETA1)*g;
					vw[q]=BETA2*vw[q]+(1-BETA2)*g*g;
					w[q]-=lrNow*(mw[q]/c1)/(Math.sqrt(vw[q]/c2)+EPS);
				}
				final double g=gb[i]/mass;
				mb[i]=BETA1*mb[i]+(1-BETA1)*g;
				vb[i]=BETA2*vb[i]+(1-BETA2)*g*g;
				b[i]-=lrNow*(mb[i]/c1)/(Math.sqrt(vb[i]/c2)+EPS);
			}
		}
	}

	/** @return Weighted mean of summed squared output errors over all validation rows.
	 * Dispatches across the existing gradient worker pool when available (phase-1 acceleration,
	 * 2026-08-31 -- validate() was previously a single-threaded, non-SIMD bottleneck that
	 * dominated per-epoch wall time regardless of batch/thread configuration; see
	 * mag-qc results/regressiontrainer_validate_singlethreaded_finding_v1.md). Falls back to
	 * sumSquaredErrorRange(0, numValid, ...) whenever no pool exists and vsimd is false
	 * (useSimd=false or threads&lt;=1), or to the float/SIMD sumSquaredErrorRangeF when vsimd=true.
	 * The double loop body is a direct extraction of the original inline code (same
	 * sample-to-index mapping, same per-sample computation, same accumulation order), so this
	 * path preserves the original's exact behavior and numerics, though the source itself was
	 * refactored into a separate method and is no longer byte-for-byte the same source text. */
	private double validate(){
		//TODO: Probable bug - the legacy no-validation path's sentinel can reach exportNet's
		//human-readable valMSE log. Recovery/metric modes reject empty validation in process().
		if(numValid<1){return Double.MAX_VALUE;}
		if(nativeValidation){
			updateExportWeights();
			return nativeValidationLoss(net, null);
		}
		final double sum;
		if(gradientPool!=null && gradientThreadCount>1){
			sum=validateParallel();
		}else if(vsimd){
			sum=sumSquaredErrorRangeF(0, numValid, scratchActF);
		}else{
			sum=sumSquaredErrorRange(0, numValid, scratchA, scratchB);
		}
		return sum/validationWeightMass();
	}

	/** Uses raw stored rows and double error accumulation over native FP32 predictions.
	 * When expected is supplied, every reloaded prediction must match bit-for-bit. */
	private double nativeValidationLoss(final CellNet model, final CellNet expected){
		assert(numValid>0) : "Native checkpoint selection requires the fixed nonempty validation population";
		if((!preserveNative && !model.dense) || !Arrays.equals(model.dims, dims)){
			throw new IllegalStateException("Native validation model does not match the training dimensions and representation");
		}
		final RegressionData data=validationData==null ? trainingData : validationData;
		double sum=0;
		for(int i=0; i<numValid; i++){
			final int sample=validationData==null ? perm[numTrain+i] : i;
			final float[] input=data.inputs[sample];
			final float[] target=data.targets[sample];
			final double weight=data.rowWeights==null ? 1 : data.rowWeights[sample];
			if(expected!=null){expected.applyInput(input).feedForward();}
			model.applyInput(input).feedForward();
			for(int k=0; k<numOutputs; k++){
				final float prediction=model.getOutput(k);
				if(expected!=null && Float.floatToIntBits(prediction)!=Float.floatToIntBits(expected.getOutput(k))){
					throw new IllegalStateException("Reloaded native prediction differs at validation row "+i+", output "+k);
				}
				final double error=prediction-(double)target[k];
				sum+=error*error*weight;
			}
		}
		if(!Double.isFinite(sum)){throw new IllegalStateException("Native validation produced a nonfinite squared-error sum");}
		return sum/validationWeightMass();
	}

	/** Sums the selected training weights; the unweighted path retains the exact integer divisor. */
	private double trainingWeightMass(final int[] order, final int start, final int end){
		assert(start>=0 && end>start && end<=order.length) : "A training batch must contain valid selected rows";
		if(trainingData.rowWeights==null){return end-start;}
		double sum=0;
		for(int i=start; i<end; i++){sum+=trainingData.rowWeights[order[i]];}
		return checkedMass(sum);
	}

	/** Uses the same external or shuffled internal validation rows as the error accumulation. */
	private double validationWeightMass(){
		final RegressionData data=validationData==null ? trainingData : validationData;
		if(data.rowWeights==null){return numValid;}
		double sum=0;
		for(int i=0; i<numValid; i++){sum+=data.rowWeights[validationData==null ? perm[numTrain+i] : i];}
		return checkedMass(sum);
	}

	/** Overflow must fail before a weighted loss or gradient silently becomes zero. */
	private static double checkedMass(final double mass){
		if(!Double.isFinite(mass) || mass<=0){throw new IllegalArgumentException("Invalid total row weight: "+mass);}
		return mass;
	}

	/** Float/SIMD forward pass (Phase 2, 2026-08-31) -- same computation as
	 * accumulateGradientF's forward half, using the live weightsF/biasF (no separate sync
	 * needed, unlike the double predict() path which requires syncFloatToDouble() first). Needs
	 * one EXACT-width buffer per layer (actBuf[l].length must equal dims[l]), not a pair of
	 * maxDim()-sized swapped buffers like the double predict() -- simd.Vector.fma(a,b) asserts
	 * a.length==b.length with no bound parameter, so a row of weightsF[l] (length dims[l]) can
	 * only be matched against an activation buffer of that exact length, and that length differs
	 * layer to layer. actBuf must have length dims.length, mirroring actLocal in GradWorker. */
	private float[] predictF(final float[] vector, final float[][] actBuf){
		final float[] a0=actBuf[0];
		for(int i=0; i<numInputs; i++){a0[i]=preserveNative ? nativeInput(vector[i],i) : (float)((vector[i]-mean[i])/sd[i]);}
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1];
			final float[][] w=weightsF[l];
			final float[] b=biasF[l], prev=actBuf[l], next=actBuf[l+1];
			if(spW==null){
				for(int i=0; i<rows; i++){
					final float z=b[i]+simd.Vector.fma(prev, w[i]);
					next[i]=(l==layers-1) ? (float)outputActivation(z, i)
						: (float)(hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
				}
			}else{
				final float[][] sw=spW[l]; final int[][] si=spWIdx[l];
				for(int i=0; i<rows; i++){
					final float[] swi=sw[i];
					final float z=b[i]+(swi.length==prev.length ? simd.Vector.fma(swi, prev) :
						simd.Vector.fma(swi, prev, si[i], edgeBlockSize, true));
					next[i]=(l==layers-1) ? (float)outputActivation(z, i)
						: (float)(hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
				}
			}
		}
		return actBuf[layers];//caller reads the first numOutputs entries
	}

	/** Float/SIMD counterpart to sumSquaredErrorRange -- same index mapping, same reduction
	 * shape, but calling predictF against weightsF/biasF instead of predict() against
	 * weights/bias. Targets are already float, so no cast is needed on that side. */
	private double sumSquaredErrorRangeF(final int start, final int end, final float[][] actBuf){
		double sum=0;
		if(validationData==null){
			for(int i=start; i<end; i++){
				final int sample=perm[numTrain+i];
				final float[] p=predictF(trainingData.inputs[sample], actBuf);
				final float[] target=trainingData.targets[sample];
				for(int k=0; k<numOutputs; k++){
					final double e=trainingData.rowWeights==null ? p[k]-target[k] : (double)p[k]-target[k];
					sum+=trainingData.rowWeights==null ? e*e : e*e*trainingData.rowWeights[sample];
				}
			}
		}else{
			for(int i=start; i<end; i++){
				final float[] p=predictF(validationData.inputs[i], actBuf);
				final float[] target=validationData.targets[i];
				for(int k=0; k<numOutputs; k++){
					final double e=validationData.rowWeights==null ? p[k]-target[k] : (double)p[k]-target[k];
					sum+=validationData.rowWeights==null ? e*e : e*e*validationData.rowWeights[i];
				}
			}
		}
		return sum;
	}

	/** Sum of squared error over validation indices [start,end) using caller-supplied scratch
	 * buffers, so this can run concurrently from multiple threads without sharing the instance's
	 * scratchA/scratchB fields. Index i addresses the internal validation split
	 * (perm[numTrain+i]) when validationData is null, or row i of validationData otherwise --
	 * the same sample-to-index mapping the original serial validate() always used. */
	private double sumSquaredErrorRange(final int start, final int end,
			final double[] curBuf, final double[] nextBuf){
		double sum=0;
		if(validationData==null){
			for(int i=start; i<end; i++){
				final int sample=perm[numTrain+i];
				final double[] p=predict(trainingData.inputs[sample], weights, bias, curBuf, nextBuf);
				final float[] target=trainingData.targets[sample];
				for(int k=0; k<numOutputs; k++){
					final double e=p[k]-target[k];
					sum+=trainingData.rowWeights==null ? e*e : e*e*trainingData.rowWeights[sample];
				}
			}
		}else{
			for(int i=start; i<end; i++){
				final double[] p=predict(validationData.inputs[i], weights, bias, curBuf, nextBuf);
				final float[] target=validationData.targets[i];
				for(int k=0; k<numOutputs; k++){
					final double e=p[k]-target[k];
					sum+=validationData.rowWeights==null ? e*e : e*e*validationData.rowWeights[i];
				}
			}
		}
		return sum;
	}

	/** Splits the validation range across the existing gradient worker pool, giving each worker
	 * its own scratch buffers (never the shared scratchA/scratchB), and reduces partial sums in
	 * FIXED worker-index order -- not completion order -- so the result is deterministic and
	 * reproducible across runs at a given thread count. Mirrors accumulateParallelBatchF's
	 * partition/dispatch/reduce shape. Floating-point addition is not associative, so this sum
	 * is not bit-identical to the serial loop's sample-order accumulation, only numerically
	 * equivalent to double precision within reordering error -- the same class of difference the
	 * existing parallel gradient reduction already accepts. */
	private double validateParallel(){
		final int activeWorkers=Math.min(gradientThreadCount, numValid);
		final int base=numValid/activeWorkers, extra=numValid%activeWorkers;
		int from=0;
		for(int i=0; i<activeWorkers; i++){
			final int to=from+base+(i<extra ? 1 : 0);
			validateWorkers.get(i).prepare(from, to);
			from=to;
		}

		final List<Future<Void>> futures;
		try{
			futures=gradientPool.invokeAll(validateWorkers.subList(0, activeWorkers));
		}catch(InterruptedException e){
			Thread.currentThread().interrupt();
			throw new RuntimeException("Interrupted while validating.", e);
		}
		for(Future<Void> future : futures){
			try{future.get();}
			catch(InterruptedException e){
				Thread.currentThread().interrupt();
				throw new RuntimeException("Interrupted while joining a validation task.", e);
			}catch(ExecutionException e){
				final Throwable cause=e.getCause();
				if(cause instanceof Error){throw (Error)cause;}
				if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
				throw new RuntimeException("Validation worker failed.", cause);
			}
		}

		double sum=0;
		for(int i=0; i<activeWorkers; i++){sum+=validateWorkers.get(i).sqErr;}
		return sum;
	}

	/**
	 * Forward pass for one sample using reusable scratch buffers.
	 * @param vector Raw input vector
	 * @param w Weight arrays
	 * @param b Bias arrays
	 * @return Network output
	 */
	private double[] predict(final float[] vector, final double[][] w, final double[][] b){
		return predict(vector, w, b, scratchA, scratchB);
	}

	/** Same forward pass as {@link #predict(float[], double[][], double[][])}, but with
	 * explicit scratch buffers so multiple threads can call it concurrently without sharing
	 * the instance's scratchA/scratchB fields (each caller must supply its own pair, each
	 * sized at least maxDim()). */
	private double[] predict(final float[] vector, final double[][] w, final double[][] b,
			final double[] scratchA_, final double[] scratchB_){
		double[] cur=scratchA_, next=scratchB_;
		for(int i=0; i<numInputs; i++){cur[i]=preserveNative ? nativeInput(vector[i],i) : (vector[i]-mean[i])/sd[i];}
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final double[] wl=w[l], bl=b[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				double z=bl[i];
				for(int j=0; j<cols; j++){z+=wl[p+j]*cur[j];}
				next[i]=(l==layers-1) ? outputActivation(z, i)
					: (hiddenFunc==null ? Math.tanh(z) : hiddenFunc[l+1][i].activate(z));
			}
			final double[] t=cur; cur=next; next=t;
		}
		return cur;//caller reads the first numOutputs entries
	}

	/**
	 * Updates the existing export CellNet from the trained weights,
	 * folding input standardization into the first layer so the saved net takes
	 * raw inputs.
	 */
	private void updateExportWeights(){
		if(preserveNative){
			for(int l=0; l<layers; l++){
				final int cols=dims[l];
				for(int row=0; row<dims[l+1]; row++){
					final Cell cell=net.net[l+1][row];
					for(int edge=0; edge<cell.inputs.length; edge++){
						cell.weights[edge]=(float)weights[l][row*cols+cell.inputs[edge]];
						if(!Float.isFinite(cell.weights[edge])){throw new IllegalStateException("Nonfinite native checkpoint weight");}
					}
					final float value=(float)bias[l][row];
					if(!Float.isFinite(value)){throw new IllegalStateException("Nonfinite native checkpoint bias");}
					cell.setBias(value, true);
				}
			}
			return;
		}
		//net and its topology were built in buildNetAndMask(); only the values change here,
		//so a pruned edge trained as 0 is written into a slot the topology already agrees is 0.
		for(int l=0; l<layers; l++){
			final int rows=dims[l+1], cols=dims[l];
			final Cell[] layer=net.net[l+1];
			final double[] wl=weights[l], bl=bias[l];
			for(int i=0, p=0; i<rows; i++, p+=cols){
				final Cell c=layer[i];
				c.function=Function.getFunction((l==layers-1) ? finalFunction()
					: (hiddenType==null ? Function.TANH : hiddenType[l+1][i]));
				double b=bl[i];
				for(int j=0; j<cols; j++){
					double w=wl[p+j];
					if(l==0){//fold (x-mean)/sd into weights and bias
						w/=sd[j];
						b-=wl[p+j]*mean[j]/sd[j];
					}
					c.weights[j]=(float)w;
				}
				c.setBias((float)b, true);
			}
		}

	}

	/** Writes the current native parameters; validation may update those parameters without writing. */
	private void exportNet(){
		if(!outputsClaimed){throw new IllegalStateException("Cannot write a checkpoint before claiming its output");}
		updateExportWeights();
		//Record the training command in the header as a #CL line, matching train.sh nets so the
		//saved .bbnet is self-documenting; CellNetParser reads #CL back into commands, and a netin=
		//continuation appends its command below the source net's, preserving the full history.
		//Guarded to run once: exportNet is now also called mid-training as a checkpoint (once per
		//improving epoch), and would otherwise append a duplicate #CL line on every checkpoint.
		if(!cmdLineRecorded){
			net.commands.add("#CL "+Shared.fullCommandline(false, true));
			cmdLineRecorded=true;
		}
		if(bungeeNodes>0){
			net.tags.put("bungee_epsilon", Double.toString(BTanh.EPSILON));
			net.tags.put("bungee_lambda", Double.toString(bungeeLambda));
			net.tags.put("bungee_reduction", BUNGEE_REDUCTION);
		}

		final ByteBuilder bb=net.toBytes();
		final ByteStreamWriter bsw=new ByteStreamWriter(ffout);
		bsw.start();
		bsw.print(bb);
		errorState|=bsw.poisonAndWait();
		outstream.println("wrote "+out+" (valMSE="+String.format("%.6f", bestValid)+")");
	}

	/** @return The Function constant matching the selected output activation */
	private int finalFunction(){
		if(finalType==FINAL_LINEAR){return Function.LINEAR;}
		if(finalType==FINAL_RSLOG){return Function.RSLOG;}
		return Function.SIG;
	}

	/**
	 * Reloads the written net and compares it against the in-memory model on the first
	 * min(1000,numSamples) training samples with tolerance 1e-3, catching many export and
	 * serialization errors that training metrics cannot.
	 */
	private void roundTripCheck(){
		final CellNet check=CellNetParser.load(out);
		if(preserveNative){verifyNativeRoundTrip(net,check);}
		if(nativeValidation){
			final double loadedLoss=nativeValidationLoss(check, net);
			if(Double.doubleToLongBits(loadedLoss)!=Double.doubleToLongBits(bestValid)){
				throw new IllegalStateException("Reloaded full-monitor loss differs from the selected native checkpoint: "+plain(loadedLoss)+" vs "+plain(bestValid));
			}
			outstream.println("round-trip native validation: "+numValid+" rows, MSE="+plain(loadedLoss)+" (OK)");
			return;
		}
		final int n=Math.min(1000, numSamples);
		double maxDiff=0;
		for(int s=0; s<n; s++){
			final float[] vector=trainingData.inputs[s];
			check.applyInput(vector);
			check.feedForward();
			final double[] b=predict(vector, weights, bias);
			for(int k=0; k<numOutputs; k++){
				maxDiff=Math.max(maxDiff, Math.abs(check.getOutput(k)-b[k]));
			}
		}
		final boolean ok=(maxDiff<1e-3);
		if(initialCandidate || metricsOut!=null){
			outstream.println("round-trip check vs in-memory model: maxDiff="+plain(maxDiff)+" over "+n
				+" samples "+(ok ? "(OK)" : "(SUSPICIOUS!)"));
		}else{
			outstream.println(String.format(
				"round-trip check vs in-memory model: maxDiff=%.2e over %d samples %s",
				maxDiff, n, (ok ? "(OK)" : "(SUSPICIOUS!)")));
		}
		errorState|=!ok;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Cosine rate for a 1-based absolute epoch. A zero floor retains the exact legacy expression. */
	public static double learningRate(final double initial, final int epoch, final int lastEpoch, final double floorFraction){
		if(!Double.isFinite(initial) || initial<0 || !Double.isFinite(floorFraction)
			|| floorFraction<0 || floorFraction>1 || lastEpoch<1 || epoch<1 || epoch>lastEpoch){
			throw new IllegalArgumentException("Invalid cosine learning-rate parameters");
		}
		assert(epoch<=lastEpoch) : "The learning-rate schedule must include this optimizer epoch";
		if(floorFraction==0){return initial*0.5*(1+Math.cos(Math.PI*(epoch-1)/lastEpoch));}
		if(lastEpoch==1){return initial;}
		final double cosine=0.5*(1+Math.cos(Math.PI*(epoch-1)/(lastEpoch-1)));
		return initial*(floorFraction+(1-floorFraction)*cosine);
	}

	/**
	 * Output-layer activation.
	 * @param z Pre-activation value
	 * @param finalType FINAL_LINEAR, FINAL_RSLOG, or FINAL_SIGMOID
	 * @return Activated value
	 */
	static double fin(double z, int finalType){
		if(finalType==FINAL_LINEAR){return z;}
		if(finalType==FINAL_RSLOG){return (z<0) ? -Math.log(1-z) : Math.log(1+z);}
		return 1.0/(1.0+Math.exp(-z));
	}

	/**
	 * Derivative of the output activation, expressed in terms of the ACTIVATED value.
	 * @param outv Activated output value
	 * @param finalType FINAL_LINEAR, FINAL_RSLOG, or FINAL_SIGMOID
	 * @return d(activation)/dz at that point
	 */
	static double finDeriv(double outv, int finalType){
		if(finalType==FINAL_LINEAR){return 1;}
		if(finalType==FINAL_RSLOG){return Math.exp(-Math.abs(outv));}
		return outv*(1-outv);
	}

	/** Deep copy of a ragged double array.
	 * @param x Source array
	 * @return An independent copy */
	private static double[][] deepCopy(double[][] x){
		final double[][] copy=new double[x.length][];
		for(int i=0; i<x.length; i++){copy[i]=x[i].clone();}
		return copy;
	}

	/** Row-oriented regression inputs and targets from one source file. */
	private static final class RegressionData{

		RegressionData(ArrayList<float[]> inputList, ArrayList<float[]> targetList){
			this(inputList, targetList, null);
		}

		RegressionData(ArrayList<float[]> inputList, ArrayList<float[]> targetList, double[] rowWeights_){
			if(inputList.size()!=targetList.size()){
				throw new IllegalArgumentException("Input/target row count mismatch: "
					+inputList.size()+" != "+targetList.size());
			}
			inputs=inputList.toArray(new float[inputList.size()][]);
			targets=targetList.toArray(new float[targetList.size()][]);
			if(rowWeights_!=null && rowWeights_.length!=inputs.length){
				throw new IllegalArgumentException("Row weights must align one-to-one with input/target rows");
			}
			rowWeights=rowWeights_;
		}

		int size(){return inputs.length;}

		/** Input vectors, one row per sample */
		final float[][] inputs;
		/** Target vectors, aligned one-to-one with inputs */
		final float[][] targets;
		/** Null preserves the legacy unweighted calculation without an allocated unit-weight vector. */
		final double[] rowWeights;
	}

	/** Reusable task with borrowed forward/backward scratch and gradient buffers.
	 * Worker 0 borrows the master's arrays; other workers receive distinct arrays. */
	private final class GradWorker implements Callable<Void>{

		GradWorker(float[][] act_, float[][] preAct_, float[][] delta_,
				float[][][] gw_, float[][] gb_){
			actLocal=act_; preActLocal=preAct_; deltaLocal=delta_; gw=gw_; gb=gb_;
		}

		void prepare(int[] order_, int start_, int end_){
			order=order_; start=start_; end=end_; sqErr=0;
			zeroGradientsF(gw, gb);
		}

		@Override
		public Void call() throws Exception{
			double sum=0;
			for(int s=start; s<end; s++){
				if((s&63)==0 && Thread.currentThread().isInterrupted()){
					throw new InterruptedException("Gradient worker interrupted.");
				}
				sum+=accumulateGradientF(order[s], actLocal, preActLocal, deltaLocal, gw, gb);
			}
			sqErr=sum;
			return null;
		}

		/** Worker-private activation, pre-activation and delta scratch */
		private final float[][] actLocal, preActLocal, deltaLocal;
		/** Worker-private weight gradients */
		private final float[][][] gw;
		/** Worker-private bias gradients */
		private final float[][] gb;
		/** Shared shuffled-row order for the current batch */
		private int[] order;
		/** Half-open order range for the current task */
		private int start, end;
		/** Possibly weighted sum of squared errors accumulated by the worker */
		private double sqErr;
	}

	/** Reusable task with private forward-pass scratch buffers, for parallel validation. */
	private final class ValidateWorker implements Callable<Void>{

		ValidateWorker(){
			curBuf=new double[maxDim()];
			nextBuf=new double[maxDim()];
			if(vsimd){
				actBufF=new float[dims.length][];
				for(int i=0; i<dims.length; i++){actBufF[i]=new float[dims[i]];}
			}
		}

		void prepare(final int start_, final int end_){start=start_; end=end_; sqErr=0;}

		@Override
		public Void call() throws Exception{
			sqErr=vsimd ? sumSquaredErrorRangeF(start, end, actBufF)
				: sumSquaredErrorRange(start, end, curBuf, nextBuf);
			return null;
		}

		/** Worker-private double-path current/next activation buffers */
		private final double[] curBuf, nextBuf;
		/** Worker-private float/SIMD activation buffers; null unless vsimd=true */
		private float[][] actBufF;
		/** Half-open validation range for the current task */
		private int start, end;
		/** Sum of squared errors accumulated by the worker */
		private double sqErr;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Training-vector path */
	private String in=null;
	/** Optional external validation vectors; never included in normalization or training */
	private String valIn=null;
	/** Destination .bbnet path */
	private String out=null;
	/** Optional full-precision epoch metrics; never used as training input. */
	private String metricsOut=null;
	/** Set only after output alias checks and any required atomic fresh-file claims succeed. */
	private boolean outputsClaimed=false;
	/** Existing .bbnet to continue training from, instead of random initialization */
	private String netIn=null;
	/** Comma-separated hidden activations; one name is uniform, several are drawn per cell */
	private String hiddenSpec="tanh";
	/** Distinguishes an explicit function override from the fresh-training default. */
	private boolean hiddenSpecSet=false;
	/** Per-network restoring strength; never stored in a shared Function singleton. */
	private double bungeeLambda=0;
	/** Continuation must state its restoring strength rather than silently reset it. */
	private boolean bungeeLambdaSet=false;
	/** Count across every bungee hidden neuron, not one denominator per layer. */
	private long bungeeNodes=0;
	/** Serialized normalization contract; changing it changes the meaning of lambda. */
	public static final String BUNGEE_REDUCTION="row_weighted_mean_of_all_bungee_hidden_neurons";
	/** Per-cell hidden activation, indexed [activationLayer][cell]; null means default tanh */
	private Function[][] hiddenFunc;
	/** Type code per cell, parallel to hiddenFunc, for export */
	private int[][] hiddenType;
	/** Network architecture, including input width, hidden-layer widths, and output width */
	private int[] dims=null;

	/** Last epoch number in the cosine learning-rate schedule */
	private int epochs=60;
	/**
	 * Epoch to resume the cosine LR schedule and checkpoint numbering from; 0 means
	 * auto-detect. With netin=, auto-detect reads the loaded net's own #epochs header
	 * (CellNet.epochsTrained, set by CellNetParser) and resumes at epochsTrained+1, preserving
	 * the model/epoch schedule but not Adam moments or RNG state. Set explicitly to override
	 * a stale/absent header, or to force a deliberate LR-schedule reset.
	 */
	private int startEpoch=0;
	/**
	 * Print an epoch summary every printEvery epochs; 0 means auto: min(5, max(1, epochs/20)).
	 * The auto default gives short runs (e.g. epochs=20, common for quick hyperparameter checks)
	 * a summary every epoch, while long runs (100s of epochs) stay capped at one per 5 so the
	 * log doesn't flood -- the old hardcoded "every 5" under-reported short diagnostic runs,
	 * where every epoch's trend matters and there are few enough of them that spam isn't a risk.
	 */
	private int printEvery=0;
	/** Rows per gradient update */
	private int batch=8192;
	/** Initial learning rate before cosine decay */
	private double lr=0.003;
	/** Zero preserves the legacy schedule exactly; positive fractions reach this floor at the final epoch. */
	private double lrFloorFraction=0;
	/** Select checkpoints with the exported model's native FP32 forward path. */
	private boolean nativeValidation=false;
	/** Opt-in continuation preserving saved functions, explicit edges and preprocessing. */
	private boolean preserveNative=false;
	private CellNet nativeParent;
	private float[] nativeMean, nativeInverseStd;
	private float nativeClip;
	private Function[] nativeOutputFunctions;
	/** Admit the unchanged starting model at effective start epoch minus one. */
	private boolean initialCandidate=false;
	/** Coupled L2 weight-decay term added to weight gradients before Adam moments */
	private double wd=1e-4;
	/** Random seed for row shuffling, initialization, topology, and hidden-function assignment */
	private long seed=1;
	/** Fraction of shuffled input rows held out for validation when valin= is absent */
	private double vfraction=0.1;
	/** Whether vfraction was supplied explicitly, for rejecting ambiguous valin combinations */
	private boolean vfractionSet=false;
	/** Output activation selector: FINAL_RSLOG, FINAL_LINEAR, or FINAL_SIGMOID */
	private int finalType=FINAL_RSLOG;
	private boolean finalTypeSet=false;
	/** Allow an existing out= file to be overwritten */
	private boolean overwrite=true;
	/** Fraction of hidden-layer edges to keep; 1 is fully connected. The output layer is always dense. */
	private float density=1f;
	/** Density override for the first hidden layer; 0 uses density */
	private float density1=0f;
	/** Block size for structured sparsity, passed through to CellNet */
	private int edgeBlockSize=1;
	/**
	 * Scan input lines for exponent notation, which Parse's fast path silently misreads.
	 * OFF by default: BBTools never emits scientific notation, and the scan costs ~8% of a
	 * load-dominated run, so it is not worth charging every run for a case that cannot occur.
	 * Turn it on for vector files produced by other tools, or use fjpd to force exact parsing.
	 */
	private boolean checkExponents=false;
	/**
	 * Train in float using the vectorized kernels in the simd package.
	 * OFF by default: SIMD reductions sum in a different order than scalar code, so results
	 * are close but not bit-identical (see simd/Vector.java:165), and this trainer's whole
	 * verification story rests on reproducing the scalar path exactly.
	 */
	private boolean useSimd=false;
	/** Phase 2 (2026-08-31): validate() via the float/SIMD forward pass. Independent opt-in,
	 * requires useSimd=true; see the "vsimd" argument and validateParams(). */
	private boolean vsimd=false;
	/** Maximum SIMD gradient workers; one preserves the historical accumulation path */
	private int threads=1;
	/** Round hidden-layer widths up to a whole number of SIMD lanes */
	private boolean padLayers=false;
	/**
	 * Use gathered sparse kernels instead of multiplying through the pruned zeros.
	 * OFF by default because it usually loses: the gather destroys the contiguous access
	 * SIMD depends on, and the overhead is comparable to the arithmetic it skips. Measured
	 * 26% SLOWER at density=0.75 on a narrow net, and only 9% faster at density=0.25 on a
	 * wide one despite skipping 71% of the edges. Worth trying only at aggressive pruning
	 * with wide layers.
	 */
	private boolean useSparse=false;
	/** Apply z-score weight standardization during training (CellNet's NORMALIZE_WEIGHTS is also off by default) */
	private boolean normalize=false;
	/** Blend strength for normalization; CellNet's default */
	private float normFactor=0.125f;
	/** Per-application decay of the blend strength; CellNet's default */
	private float normShrink=0.999f;
	/** Prioritize hard/stale samples instead of visiting everything uniformly */
	private boolean sortSamples=false;
	/** Training samples visited per epoch when sorting; 0 or more than available means all */
	private int setSize=0;

	/*--------------------------------------------------------------*/

	/** Training rows; also contains the internal validation rows when valin is absent */
	private RegressionData trainingData;
	/** Separate held-out rows when valin is supplied */
	private RegressionData validationData;
	/** Number of input rows available before the train/validation split */
	private int numSamples;
	/** Input feature width */
	private int numInputs;
	/** Output width; 1 is the classic scalar case */
	private int numOutputs;
	/** Available training rows after validation is reserved; sort/setsize may visit fewer */
	private int numTrain;
	/** Number of rows evaluated by validate() */
	private int numValid;
	/** Shuffled training indices; the suffix is internal validation only when valin is absent */
	private int[] perm;

	/** Unweighted per-input mean learned from all in= rows and folded into exported weights */
	private double[] mean;
	/** Unweighted per-input standard deviation; zero-variance inputs use 1 */
	private double[] sd;

	/** Number of weight/bias transitions between layers */
	private int layers;
	/** Per-layer weights, flat row-major, indexed [i*cols+j] */
	private double[][] weights;
	/** Per-layer biases */
	private double[][] bias;
	/** Adam first and second moments for weights and biases */
	private double[][] mW, vW, mB, vB;
	/** Mini-batch gradient accumulators for weights and biases */
	private double[][] gW, gB;
	/** Deep copies of the lowest-validation weights and biases */
	private double[][] bestWeights, bestBias;
	/** Lowest validation error seen so far */
	private double bestValid=Double.MAX_VALUE;
	/** Set once exportNet's #CL line has been recorded, so mid-training checkpoint
	 * writes (one per improving epoch) don't duplicate it on every call. */
	private boolean cmdLineRecorded=false;

	/** The net that will be exported; its topology also defines the edge mask */
	private CellNet net;
	/** Per-layer edge mask, flat row-major; null when fully connected */
	private boolean[][] edgeMask;

	/** Double-path forward activations */
	private double[][] act;
	/** Pre-activation values; kept only when a hidden function needs them for its derivative */
	private double[][] preAct;
	/** Double-path backpropagation deltas */
	private double[][] delta;
	/** Prediction scratch; predict() returns one of these borrowed buffers */
	private double[] scratchA, scratchB;
	/** Phase-2 float/SIMD validation scratch, allocated only when vsimd=true */
	private float[][] scratchActF;

	/** Deterministic source for shuffling, topology and hidden-function choices */
	private Random randy;

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Parsed input format */
	private final FileFormat ffin;
	/** Parsed external-validation format; null when valin is absent */
	private final FileFormat ffval;
	/** Parsed output format */
	private final FileFormat ffout;
	/** Optional epoch-metric output. */
	private final FileFormat ffmetrics;

	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Output activation constants stored in finalType */
	static final int FINAL_LINEAR=0, FINAL_RSLOG=1, FINAL_SIGMOID=2;

	/** Float mirrors used only by the vectorized path; each neuron's weights are contiguous */
	private float[][][] weightsF, gwF, mWF, vWF;
	/** Per-layer transposed weights, so the backward pass reads contiguous rows */
	private float[][][] wT;
	/** Sparse views used when a density mask is present: values plus the index sets they gather through */
	private float[][][] spW, spT;
	/** Gather indices for sparse forward and transposed backward views */
	private int[][][] spWIdx, spTIdx;
	/** Float bias mirrors, gradients and Adam moments */
	private float[][] biasF, gbF, mBF, vBF;
	/** Float forward activations and backpropagation deltas */
	private float[][] actF, deltaF;
	/** Float pre-activation values, kept only when a hidden function needs them */
	private float[][] preActF;
	/** Active worker count after capping by threads, batch size and numTrain */
	private int gradientThreadCount=1;
	/** Reusable gradient workers, each with private scratch and gradient buffers */
	private ArrayList<GradWorker> gradientWorkers;
	/** Reusable validation workers sharing the gradient pool */
	private ArrayList<ValidateWorker> validateWorkers;
	/** Fixed pool for reusable gradient and validation tasks */
	private ExecutorService gradientPool;

	/** Most recent absolute error per sample; null unless sorting */
	private float[] sampleError;
	/** Epoch each sample was last visited; null unless sorting */
	private int[] sampleEpoch;

	/** Float lanes in a 256-bit vector; the pad8 rounding unit */
	private static final int LANE=8;

	/** Adam decay constants and epsilon */
	private static final double BETA1=0.9, BETA2=0.999, EPS=1e-8;
	/** Epoch decay in the sort priority, matching ml.Sample.EPOCH_MULT */
	private static final float EPOCH_MULT=1/256f;

	/** Diagnostic and progress stream */
	private PrintStream outstream=System.err;
	/** Fatal parse or processing state, following BBTools tool convention */
	public boolean errorState=false;

}
