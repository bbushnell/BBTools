package ml;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Locale;
import java.util.Random;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Tools;
import structures.ByteBuilder;

/**
 * Iterative degree-constrained pruning with isolated native trainer processes.
 * Validation is recalculated from predictions, never rounded network headers.
 * Each round is retained; the default output is the penultimate accepted net.
 * @author Brian Bushnell, Fischl
 */
public final class ShrinkNN{

	/** Runs the shrink CLI. Native trainers execute separately to isolate global state. */
	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args, ShrinkNN.class, false);
		try{
			if(ShrinkNNGuide.requested(pp.args)){ShrinkNNGuide.run(pp.args, pp.outstream);}
			else{new ShrinkNN(pp.args, pp.outstream).run();}
		}finally{
			Shared.closeStream(pp.outstream);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Initialization         ----------------*/
	/*--------------------------------------------------------------*/

	/** Parses driver options; trainer-specific parameters belong in trainerconfig. */
	private ShrinkNN(final String[] args, final PrintStream stream){
		outstream=stream;
		final Parser parser=new Parser();
		parser.overwrite=false;
		for(final String arg:args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			final String a=pair[0].toLowerCase(Locale.ROOT);
			final String b=pair.length>1 ? pair[1] : null;
			if(a.equals("guide")){continue;}// Already resolved by the entry point.
			require(b!=null && !b.isEmpty(), "Expected a value for "+a);
			if(a.equals("train") || a.equals("data")){train=b;}
			else if(a.equals("validate") || a.equals("valin")){validate=b;}
			else if(a.equals("work")){work=b;}
			else if(a.equals("bbtools")){bbtools=b;}
			else if(a.equals("trainerconfig")){trainerConfig=b;}
			else if(a.equals("trainertype")){trainer=b.toLowerCase(Locale.ROOT);}
			else if(a.equals("epochs")){epochs=Parse.parseIntKMG(b);}
			else if(a.equals("rounds") || a.equals("maxrounds")){rounds=Parse.parseIntKMG(b);}
			else if(a.equals("seed")){seed=Long.parseLong(b);}
			else if(a.equals("threads") || a.equals("t")){threads=Parse.parseIntKMG(b);}
			else if(a.equals("trainerheap")){trainerHeap=b;}
			else if(a.equals("rate")){rate=Double.parseDouble(b);}
			else if(a.equals("denseregression")){denseRegression=Double.parseDouble(b);}
			else if(a.equals("bestregression")){bestRegression=Double.parseDouble(b);}
			else if(a.equals("minedges")){minEdges=Parse.parseIntKMG(b);}
			else if(a.equals("minedgefraction")){minFraction=Double.parseDouble(b);}
			else if(a.equals("maxnodeloss")){maxNodeLoss=Double.parseDouble(b);}
			else if(a.equals("flowsamples")){flowSamples=Parse.parseIntKMG(b);}
			else if(a.equals("ranking")){ranking=b.toLowerCase(Locale.ROOT);}
			else if(a.equals("metric")){metric=b.toLowerCase(Locale.ROOT);}
			else if(a.equals("cutoff")){cutoff=Double.parseDouble(b);}
			else if(a.equals("fpcost")){fpCost=Double.parseDouble(b);}
			else if(a.equals("retainback")){retainBack=Parse.parseIntKMG(b);}
			else if(a.equals("in") || a.equals("out") || a.equals("ow") || a.equals("overwrite")){
				parser.parse(arg, a, b);
			}else{throw new IllegalArgumentException("Unknown parameter: "+arg);}
		}
		require(!parser.overwrite, "ShrinkNN requires fresh output paths (ow=f)");
		in=parser.in1;
		out=parser.out1;
		checkOptions();
	}

	/** Fails before making a work directory for malformed parameters or path aliases. */
	private void checkOptions(){
		require(in!=null && out!=null && train!=null && validate!=null && bbtools!=null,
			"Required: in=network out=shrunk train=rows validate=rows bbtools=runtime-directory");
		require(trainer.equals("train") || trainer.equals("regressiontrainer"), "trainertype must be train or regressiontrainer");
		require(metric.equals("mse") || metric.equals("cost"), "metric must be mse or cost");
		require(ranking.equals("four") || ranking.equals("magnitude"), "ranking must be four or magnitude");
		require(epochs>0 && rounds>0 && threads>0 && seed>=0 && flowSamples>0 && retainBack>=0,
			"Positive epochs/rounds/threads/flowsamples and nonnegative seed/retainback required");
		require(rate>0 && rate<=0.5 && minEdges>=1 && minFraction>=0 && minFraction<=1 &&
			maxNodeLoss>0 && maxNodeLoss<=0.5, "Invalid pruning rate or degree restrictions");
		require(Double.isFinite(denseRegression) && denseRegression>=0 &&
			Double.isFinite(bestRegression) && bestRegression>=0, "Regression tolerances must be finite and nonnegative");
		require(Double.isFinite(cutoff) && Double.isFinite(fpCost) && fpCost>0, "Invalid classification cutoff or FP cost");
		require(trainerHeap.matches("[1-9][0-9]*[kKmMgG]?"), "trainerheap must be a Java heap size, e.g. 2g");
		in=absolute(in);
		out=absolute(out);
		train=absolute(train);
		validate=absolute(validate);
		bbtools=absolute(bbtools);
		if(trainerConfig!=null){trainerConfig=absolute(trainerConfig);}
		work=absolute(work==null ? out+".work" : work);
		require(!new File(out).exists() && !new File(work).exists(), "Output and work paths must be NEW; no overwrite");
		require(!out.equals(work), "Output network and work directory must differ");
		for(String path:new String[]{in, train, validate}){require(new File(path).isFile(), "Missing input: "+path);}
		require(!train.equals(validate), "Training and validation must be different files");
		if(trainerConfig!=null){require(new File(trainerConfig).isFile(), "Missing trainerconfig");}
		require(new File(bbtools, trainer+".sh").isFile(), "Missing trainer wrapper in bbtools directory");
	}

	/*--------------------------------------------------------------*/
	/*----------------         Shrink loop          ----------------*/
	/*--------------------------------------------------------------*/

	/** Runs the accepted-model chain; failed recovery never becomes the next parent. */
	private void run() throws Exception{
		final CellNet original=CellNetParser.load(in, false);
		ShrinkNNPruner.validate(original);
		final Data training=readData(train, original.dims[0], original.numOutputs());
		final Data validation=readData(validate, original.dims[0], original.numOutputs());
		if(trainer.equals("regressiontrainer")){regressionArguments(original);}
		final double denseLoss=loss(original, validation, metric, cutoff, fpCost);
		final Path root=Files.createDirectory(new File(work).toPath());
		final Path baseline=root.resolve("round000.bbnet");
		if(ReadWrite.compressionType(in)==null){Files.copy(new File(in).toPath(), baseline);}
		else{writeNetwork(original, baseline.toString(), false);}
		final ArrayList<Path> accepted=new ArrayList<Path>();
		accepted.add(baseline);
		CellNet parent=original;
		double bestSparse=Double.NaN;
		String stop="round_limit";
		final ByteStreamWriter table=writer(root.resolve("rounds.tsv").toString());
		table.println("round\tbefore\trequested\tremoved\tedges\tvalidation_loss\tdense_loss\tbest_sparse_before\tlimit\taccepted\tmodel");
		try{
			for(int round=1; round<=rounds; round++){
				final double[][] means=ranking.equals("four") ? meanActivations(parent, training, flowSamples, seed) : null;
				final ShrinkNNPruner.Result result=ShrinkNNPruner.prune(parent, original, means,
					rate, minEdges, minFraction, maxNodeLoss);
				if(result.removed==0){
					stop="degree_floor_or_rounding";
					break;
				}
				final Path dir=Files.createDirectory(root.resolve(String.format(Locale.ROOT, "round%03d", round)));
				final Path pruned=dir.resolve("pruned.bbnet"), recovered=dir.resolve("recovered.bbnet");
				writeNetwork(result.network, pruned.toString(), trainer.equals("regressiontrainer"));
				final ArrayList<String> command=trainerCommand(pruned, recovered, result.network, round);
				writeCommand(command, dir.resolve("command.txt"));
				outstream.println("ShrinkNN round "+round+": "+result.before+" -> "+
					(result.before-result.removed)+" edges; training "+epochs+" epochs/batches");
				final Process process=new ProcessBuilder(command).redirectErrorStream(true)
					.redirectOutput(dir.resolve("trainer.log").toFile()).start();
				final int exit=process.waitFor();
				require(exit==0 && Files.isRegularFile(recovered),
					"Trainer failed in "+dir+" (exit "+exit+"); inspect trainer.log; no successful output published");
				final CellNet candidate=CellNetParser.load(recovered.toString(), false);
				ShrinkNNPruner.validate(candidate);
				ShrinkNNPruner.checkSubset(candidate, result.network, true);
				final double candidateLoss=loss(candidate, validation, metric, cutoff, fpCost);
				final double limit=acceptanceLimit(denseLoss, bestSparse, denseRegression, bestRegression);
				final boolean pass=candidateLoss<=limit;
				final ByteBuilder row=new ByteBuilder();
				row.append(round).tab().append(result.before).tab().append(result.requested).tab().append(result.removed).tab();
				final String lossText=plainLoss(candidateLoss);
				final String limitText=plainLoss(limit);
				row.append(ShrinkNNPruner.countEdges(candidate)).tab().append(lossText).tab();
				row.append(plainLoss(denseLoss)).tab().append(plainLoss(bestSparse)).tab();
				row.append(limitText).tab().append(pass).tab().append(recovered.toString()).nl();
				table.print(row);
				outstream.println("ShrinkNN round "+round+": loss="+lossText+", limit="+limitText+", pass="+pass);
				if(!pass){
					stop="recovery_failed";
					break;
				}
				accepted.add(recovered);
				parent=candidate;
				bestSparse=Double.isNaN(bestSparse) ? candidateLoss : Math.min(bestSparse, candidateLoss);
			}
		}finally{
			if(table.poisonAndWait()){throw new IOException("Failed writing rounds.tsv");}
		}
		final int selected=selectedIndex(accepted.size(), retainBack);
		final Path chosen=accepted.get(selected);
		if(ReadWrite.compressionType(out)==null){Files.copy(chosen, new File(out).toPath());}
		else{writeNetwork(CellNetParser.load(chosen.toString(), false), out, false);}
		final ByteStreamWriter report=writer(root.resolve("selection.tsv").toString());
		report.println("key\tvalue");
		report.println("stop\t"+stop);
		report.println("metric\t"+metric);
		report.println("dense_loss\t"+plainLoss(denseLoss));
		report.println("accepted_pruned_rounds\t"+(accepted.size()-1));
		report.println("selected_round\t"+selected);
		report.println("selected_source\t"+chosen);
		report.println("output\t"+out);
		if(report.poisonAndWait()){throw new IOException("Failed writing selection.tsv");}
		outstream.println("ShrinkNN finished: "+stop+"; selected round "+selected+" -> "+out);
	}

	/**
	 * Requires BOTH lower-is-better recovery bounds. Before the first sparse pass,
	 * only the original-network bound exists; rounded header metrics are never used.
	 */
	public static double acceptanceLimit(final double dense, final double bestSparse,
			final double denseRegression, final double bestRegression){
		require(Double.isFinite(dense) && dense>=0, "Invalid dense baseline loss");
		require(Double.isNaN(bestSparse) || Double.isFinite(bestSparse) && bestSparse>=0, "Invalid sparse loss");
		return Double.isNaN(bestSparse) ? dense*(1+denseRegression)
			: Math.min(dense*(1+denseRegression), bestSparse*(1+bestRegression));
	}

	/** Returns the selected history index, where index zero is the original network. */
	public static int selectedIndex(final int passingCount, final int retainBack){
		require(passingCount>0 && retainBack>=0, "Selection requires a baseline and nonnegative retainback");
		return Math.max(0, passingCount-1-retainBack);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Trainer adapter      ----------------*/
	/*--------------------------------------------------------------*/

	/** Invokes the existing wrappers with mandatory identity/mask flags applied last. */
	private ArrayList<String> trainerCommand(final Path input, final Path output, final CellNet model, final int round){
		final ArrayList<String> cmd=new ArrayList<String>();
		cmd.add("bash");
		cmd.add(new File(bbtools, trainer+".sh").toString());
		if(trainerConfig!=null){cmd.add("config="+trainerConfig);}
		cmd.add("in="+train);
		cmd.add("netin="+input);
		cmd.add("epochs="+epochs);
		cmd.add("seed="+Math.addExact(seed, round-1));
		cmd.add("t="+threads);
		// Each round owns a NEW directory, but trainers rewrite their best checkpoint.
		cmd.add("-Xmx"+trainerHeap);
		cmd.add("-ea");
		cmd.add("ow=t");
		cmd.add("forceJavaParseDouble=t");
		if(trainer.equals("train")){
			cmd.add("validate="+validate);
			cmd.add("out=null");
			cmd.add("outb="+output);
			cmd.add("outsparse=t");
			cmd.add("nets=1");
			cmd.add("cycles=1");
			cmd.add("scan=0");
			cmd.add("balance=0");
			cmd.add("dump=f");
			cmd.add("shuffleseed="+Math.addExact(seed, round-1));
		}else{
			cmd.add("valin="+validate);
			cmd.add("out="+output);
			cmd.add("startepoch=1");
			cmd.add("normalize=f");
			cmd.addAll(regressionArguments(model));
		}
		return cmd;
	}

	/**
	 * RegressionTrainer currently reassigns hidden functions rather than copying them.
	 * Only uniform hidden functions, supported outputs and identity preprocessing are safe.
	 */
	private static ArrayList<String> regressionArguments(final CellNet net){
		require(net.inputMeanCopy()==null, "RegressionTrainer continuation cannot preserve explicit input normalization");
		Function hidden=null;
		for(int l=1; l<net.layers-1; l++){
			for(Cell c:net.net[l]){
				if(hidden==null){hidden=c.function;}
				require(c.function==hidden, "Mixed hidden activations require trainertype=train with the current RegressionTrainer");
			}
		}
		final Function output=net.finalLayer[0].function;
		for(final Cell c:net.finalLayer){
			require(c.function==output, "Mixed output activations are unsupported by RegressionTrainer");
		}
		final String name=output.name().toLowerCase(Locale.ROOT);
		require(name.equals("sig") || name.equals("rslog") || name.equals("linear"), "Unsupported regression output: "+name);
		for(int l=1; l<net.layers; l++){
			for(Cell c:net.net[l]){
				for(float w:c.weights){
					require(w!=0 || c.inputs==null && net.zeroAbsent(),
						"RegressionTrainer would discard an explicit live zero edge");
				}
			}
		}
		final ArrayList<String> args=new ArrayList<String>();
		args.add("hidden="+(hidden==null ? "tanh" : hidden.name().toLowerCase(Locale.ROOT)));
		args.add("final="+(name.equals("sig") ? "sigmoid" : name));
		return args;
	}

	/*--------------------------------------------------------------*/
	/*----------------     Data and evaluation      ----------------*/
	/*--------------------------------------------------------------*/

	/** Reads strict, unweighted native TSV vectors; invalid rows are never skipped. */
	private static Data readData(final String path, final int inputs, final int outputs){
		final ArrayList<float[]> x=new ArrayList<float[]>(), y=new ArrayList<float[]>();
		final LineParser1 parser=new LineParser1('\t');
		final ByteFile reader=ByteFile.makeByteFile(FileFormat.testInput(path, FileFormat.TXT, null, true, false));
		final boolean oldExact=Tools.FORCE_JAVA_PARSE_DOUBLE;
		Tools.FORCE_JAVA_PARSE_DOUBLE=true;
		try{
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				if(line.length==0){continue;}
				if(line[0]=='#'){
					if(Tools.startsWith(line, "#dims")){
						final String[] dims=new String(line).trim().split("\\s+");
						final boolean unweighted=dims.length==3 || (dims.length==4 && dims[3].equals("0"));
						require(unweighted && dims[0].equals("#dims")
							&& Integer.parseInt(dims[1])==inputs && Integer.parseInt(dims[2])==outputs,
							"Unweighted #dims header must match network: "+path);
					}
					continue;
				}
				parser.set(line);
				require(parser.terms()==inputs+outputs, "Wrong vector width in "+path+" at data row "+(x.size()+1));
				final float[] in=new float[inputs], out=new float[outputs];
				for(int i=0; i<inputs+outputs; i++){
					final float value=parser.parseFloat(i);
					require(Float.isFinite(value), "Nonfinite vector value in "+path);
					if(i<inputs){in[i]=value;}else{out[i-inputs]=value;}
				}
				x.add(in);
				y.add(out);
			}
		}finally{
			Tools.FORCE_JAVA_PARSE_DOUBLE=oldExact;
			if(reader.close()){throw new IllegalStateException("Failed reading "+path);}
		}
		require(!x.isEmpty(), "Empty vectors: "+path);
		return new Data(x.toArray(new float[x.size()][]), y.toArray(new float[y.size()][]));
	}

	/** Scores all validation rows with native inference; MSE sums outputs per sample. */
	private static double loss(final CellNet net, final Data data, final String metric, final double cutoff, final double fpCost){
		final boolean cost=metric.equals("cost");
		require(!cost || net.numOutputs()==1, "Classification cost requires one output");
		double sum=0;
		for(int r=0; r<data.inputs.length; r++){
			forward(net, data.inputs[r]);
			for(int i=0; i<net.numOutputs(); i++){
				final double value=net.getOutput(i), target=data.outputs[r][i];
				require(Double.isFinite(value), "Nonfinite prediction during validation");
				if(cost){
					require(target==0 || target==1, "Classification cost requires binary labels");
					if(value>=cutoff && target==0){sum+=fpCost;}
					else if(value<cutoff && target==1){sum++;}
				}else{sum+=(value-target)*(value-target);}
			}
		}
		require(Double.isFinite(sum), "Validation loss overflow");
		return sum/data.inputs.length;
	}

	/** Fixed seeded TRAIN sample without replacement, reused for every generation. */
	private static double[][] meanActivations(final CellNet net, final Data data, final int limit, final long seed){
		final int[] order=new int[data.inputs.length];
		for(int i=0; i<order.length; i++){order[i]=i;}
		final Random random=new Random(seed);
		final int count=Math.min(limit, order.length);
		final double[][] means=new double[net.layers][];
		for(int l=0; l<means.length; l++){means[l]=new double[net.dims[l]];}
		for(int i=0; i<count; i++){
			final int j=i+random.nextInt(order.length-i), swap=order[i];
			order[i]=order[j];
			order[j]=swap;
			forward(net, data.inputs[order[i]]);
			for(int l=0; l<net.layers; l++){
				for(int c=0; c<net.dims[l]; c++){
					final double a=net.values[l][c];
					require(Double.isFinite(a), "Nonfinite activation during flow ranking");
					means[l][c]+=Math.abs(a)/count;
				}
			}
		}
		return means;
	}

	/** Dispatches by the network's fixed representation, independent of other loads. */
	private static void forward(final CellNet net, final float[] input){
		net.applyInput(input);
		if(net.dense){net.feedForwardDense();}else{net.feedForwardSparse();}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Output             ----------------*/
	/*--------------------------------------------------------------*/

	/** Expands an exponent without rounding away a small loss or changing the NaN sentinel. */
	private static String plainLoss(final double loss){
		final String value=Double.toString(loss);
		return value.indexOf('E')<0 ? value : new BigDecimal(value).toPlainString();
	}

	/** Writes exact FP32 weights with explicit absent-edge semantics. */
	public static void writeNetwork(final CellNet net, final String path, final boolean dense){
		final boolean wasOutDense=CellNet.OUT_DENSE, wasOutSparse=CellNet.OUT_SPARSE;
		final boolean wasA48=CellNet.codingA48Out;
		try{
			CellNet.OUT_DENSE=dense;
			CellNet.OUT_SPARSE=!dense;
			CellNet.codingA48Out=true;
			net.setWeightBits(32);
			final ByteBuilder bytes=net.toBytes();
			final ByteStreamWriter writer=writer(path);
			writer.print(bytes);
			if(writer.poisonAndWait()){throw new IllegalStateException("Failed writing "+path);}
		}finally{
			CellNet.OUT_DENSE=wasOutDense;
			CellNet.OUT_SPARSE=wasOutSparse;
			CellNet.codingA48Out=wasA48;
		}
	}

	/** Retains the exact process argv one argument per line, not an executable shell string. */
	private static void writeCommand(final ArrayList<String> args, final Path path){
		final ByteStreamWriter writer=writer(path.toString());
		for(String arg:args){writer.println(arg);}
		if(writer.poisonAndWait()){throw new IllegalStateException("Failed writing trainer argv");}
	}

	/** Starts a checked BBTools writer with overwrite disabled. */
	private static ByteStreamWriter writer(final String path){
		final ByteStreamWriter writer=new ByteStreamWriter(FileFormat.testOutput(path, FileFormat.TXT, null, true, false, false, false));
		writer.start();
		return writer;
	}

	/** Canonicalizes existing aliases and relative output paths before checking collisions. */
	private static String absolute(final String path){
		try{return new File(path).getCanonicalPath();}
		catch(IOException e){throw new IllegalArgumentException("Cannot resolve path "+path, e);}
	}

	/** Runtime preconditions must remain effective with assertions disabled. */
	private static void require(final boolean condition, final String message){
		ShrinkNNPruner.require(condition, message);
	}

	/** Immutable vector buffers shared by successive native evaluations. */
	private static final class Data{
		Data(final float[][] inputs_, final float[][] outputs_){
			assert(inputs_.length==outputs_.length) : "Each validation row must have both inputs and targets";
			inputs=inputs_;
			outputs=outputs_;
		}
		final float[][] inputs, outputs;
	}

	private final PrintStream outstream;
	private String in, out, train, validate, work, bbtools, trainerConfig;
	private String trainer="regressiontrainer", trainerHeap="2g", metric="mse", ranking="four";
	private int epochs=20, rounds=100, threads=1, minEdges=5, flowSamples=400000, retainBack=1;
	private long seed=101;
	private double rate=0.125, denseRegression=0.005, bestRegression=0.01;
	private double minFraction=0.005, maxNodeLoss=0.5, cutoff=0.5, fpCost=1;
}
