package ml;

import java.io.File;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.Locale;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Tools;
import structures.ByteBuilder;

/** Measures a complete fixed monitor set and emits one untrained node-fold proposal.
 * Selection and algebraic parity are separate from scientific acceptance.
 * @author Ganyu
 */
public final class FoldNetworkNodes{

	public static void main(final String[] args){
		final boolean oldExact=Tools.FORCE_JAVA_PARSE_DOUBLE;
		final PreParser pp=new PreParser(args, FoldNetworkNodes.class, false);
		try{
			new FoldNetworkNodes(pp.args).process();
		}finally{
			Tools.FORCE_JAVA_PARSE_DOUBLE=oldExact;
			Shared.closeStream(pp.outstream);
		}
	}

	private FoldNetworkNodes(final String[] args){
		final Parser parser=new Parser();
		parser.overwrite=false;
		Tools.FORCE_JAVA_PARSE_DOUBLE=false;
		for(String arg:args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			final String a=pair[0].toLowerCase(Locale.ROOT);
			final String b=pair.length>1 ? pair[1] : null;
			if(a.equals("valin")){data=b;}
			else if(a.equals("mode")){mode=b;}
			else if(a.equals("fraction")){fraction=Double.parseDouble(b);}
			else if(a.equals("nodes")){nodeCount=Integer.parseInt(b);}
			else if(!parser.parse(arg,a,b)){throw new IllegalArgumentException("Unknown node-fold option: "+arg);}
		}
		model=parser.in1;
		require(model!=null && data!=null && parser.out1!=null && parser.in2==null && parser.out2==null
			&& !parser.overwrite && !parser.append && parser.maxReads<0 && parser.samplerate==1,
			"Use in=network valin=complete_monitor.tsv out=fresh_directory ow=f, without sampling");
		require(mode!=null && (mode.equals("stuck") || mode.equals("variance") || mode.equals("measure")),
			"mode must be stuck, variance or measure");
		require(Double.isFinite(fraction) && fraction>0 && fraction<1, "fraction must be finite and between zero and one");
		require(nodeCount>=0 && (nodeCount==0 || mode.equals("variance")),"nodes must be nonnegative; an exact count applies only to variance mode");
		require(Tools.testInputFiles(false,true,model,data) && Tools.testForDuplicateFiles(true,model,data),
			"Network and monitoring data must be readable, distinct inputs");
		final String outputPath=parser.out1.trim().replace('\\', '/');
		require(!outputPath.isEmpty() && outputPath.indexOf('|')<0,
			"Proposal output must use an ordinary nonempty path without pipe-name aliases");
		out=new File(outputPath);
		require(!out.exists(), "Proposal output directory must be fresh");
		Shared.setThreads(1);
	}

	private void process(){
		final CellNet parent=CellNetParser.load(model,false);
		final NodeFolder.Census census=new NodeFolder.Census(parent);
		final boolean measureOnly=mode.equals("measure");
		if(!measureOnly){
			for(int l=1; l<parent.layers; l++){
				for(Cell cell:parent.net[l]){
					final int type=cell.function.type();
					require(type==Function.SIG || type==Function.TANH || type==Function.RSLOG || type==Function.LINEAR,
						"Node-fold proposals require FP64 diagnostics for sigmoid, tanh, rslog or linear functions; native measure mode accepts other saved functions");
				}
			}
		}
		double parentLoss=0;
		try(Vectors vectors=new Vectors(data,parent.dims[0],parent.numOutputs())){
			while(vectors.next()){
				census.add(vectors.input);
				if(measureOnly){
					for(int i=0; i<parent.numOutputs(); i++){
						final double error=parent.getOutput(i)-(double)vectors.target[i];
						require(Double.isFinite(error),"Nonfinite monitoring prediction");
						parentLoss+=error*error;
					}
				}
			}
			require(vectors.rows>0 && vectors.rows==census.rows(), "Census must consume every nonempty monitoring row");
		}
		final boolean[][] removed=select(parent,census);
		final float[][] means=census.means();
		require(out.mkdir(), "Could not create fresh node-fold proposal directory: "+out);
		writeCensus(parent,census,removed,means);
		if(measureOnly){
			try(Text output=new Text(path("summary.tsv"))){
				output.writer.println("metric\tvalue");
				output.writer.println("status\tMONITOR_MEASUREMENT_ONLY");
				writeNumericMode(output,parent);
				metric(output,"rows",census.rows());
				metric(output,"parent_mse_sum_outputs_per_row",parentLoss/census.rows());
			}
			try(Text output=new Text(path("complete.txt"))){output.writer.println("NODE_MONITOR_MEASUREMENT_COMPLETE");}
			return;
		}
		final CellNet child=NodeFolder.fold(parent,removed,means);
		final Measures measured=measure(parent,child,removed,means,census.rows());
		writeSummary(parent,child,census,measured);
		require(measured.parityFailures==0,
			"FP32 compact/clamped parity failed; inspect parity_failures.tsv and FP64 diagnostics. No proposal network was exported");
		final File pending=new File(path("proposal.pending.bbnet"));
		ShrinkNN.writeNetwork(child,pending.getPath(),child.dense);
		verifyRoundTrip(child,CellNetParser.load(pending.getPath(),false));
		try{
			Files.move(pending.toPath(),new File(path("proposal.bbnet")).toPath());
		}catch(IOException e){
			throw new IllegalStateException("Could not publish the verified node-fold proposal",e);
		}
		try(Text output=new Text(path("complete.txt"))){
			output.writer.println("NODE_FOLD_PROPOSAL_COMPLETE_NOT_SCIENTIFICALLY_ACCEPTED");
		}
	}

	/** Stable global variance ordering, with one highest-variance survivor per layer.
	 * Highest original index wins a survival tie, so lower indices are cut first.
	 * The variance request is max(1, floor(fraction * all_hidden_nodes)), capped by the
	 * number removable under the one-node layer floor. No eight-node padding.
	 */
	private boolean[][] select(final CellNet net, final NodeFolder.Census census){
		final boolean[][] removed=new boolean[net.layers][];
		final int[] protectedNode=new int[net.layers];
		int candidates=0;
		int hidden=0;
		for(int l=0; l<net.layers; l++){removed[l]=new boolean[net.dims[l]];}
		if(mode.equals("measure")){return removed;}
		for(int l=1; l<net.layers-1; l++){
			hidden=Math.addExact(hidden,net.dims[l]);
			int highest=0;
			int stuck=0;
			for(int c=0; c<net.dims[l]; c++){
				if(census.variance(l,c)>=census.variance(l,highest)){highest=c;}
				if(census.stuck(l,c)){stuck++;}
			}
			protectedNode[l]=highest;
			if(mode.equals("stuck")){
				requested+=stuck;
				for(int c=0; c<net.dims[l]; c++){
					removed[l][c]=census.stuck(l,c) && (stuck<net.dims[l] || c!=highest);
					if(removed[l][c]){selected++;}
				}
			}else{candidates=Math.addExact(candidates,net.dims[l]-1);}
		}
		if(mode.equals("stuck")){return removed;}
		requested=nodeCount>0 ? nodeCount : Math.max(1,(int)Math.floor(fraction*hidden));
		final int target=Math.min(requested,candidates);
		if(target==0){return removed;}
		final double[] variances=new double[candidates];
		int at=0;
		for(int l=1; l<net.layers-1; l++){
			for(int c=0; c<net.dims[l]; c++){
				if(c!=protectedNode[l]){variances[at++]=census.variance(l,c);}
			}
		}
		assert(at==candidates) : "One retained node per layer defines the complete removable candidate set";
		Arrays.sort(variances);
		final double cutoff=variances[target-1];
		int less=0;
		while(less<target && variances[less]<cutoff){less++;}
		int ties=target-less;
		for(int l=1; l<net.layers-1; l++){
			for(int c=0; c<net.dims[l]; c++){
				if(c==protectedNode[l]){continue;}
				final double variance=census.variance(l,c);
				if(variance<cutoff || variance==cutoff && ties>0){
					removed[l][c]=true;
					selected++;
					if(variance==cutoff){ties--;}
				}
			}
		}
		require(selected==target, "Variance selection must fulfill the exact rounded request within layer floors");
		return removed;
	}

	/** Second streaming pass separates label loss, prediction drift and algebraic parity. */
	private Measures measure(final CellNet parent, final CellNet child, final boolean[][] removed,
			final float[][] means, final long expectedRows){
		final NodeFolder.Clamped clamped=new NodeFolder.Clamped(parent,removed,means);
		NodeFolder.Clamped doubleChild=null;
		final Measures result=new Measures();
		final ByteBuilder row=new ByteBuilder();
		try(Vectors vectors=new Vectors(data,parent.dims[0],parent.numOutputs());
			Text failures=new Text(path("parity_failures.tsv"))){
			failures.writer.println("row0\toutput0\tclamped_fp32\tchild_fp32\tclamped_fp64\tchild_fp64");
			while(vectors.next()){
				parent.applyInput(vectors.input).feedForward();
				child.applyInput(vectors.input).feedForward();
				final float[] reference=clamped.forward(vectors.input);
				double[] reference64=null;
				double[] child64=null;
				for(int i=0; i<reference.length; i++){
					final double before=parent.getOutput(i);
					final double after=child.getOutput(i);
					require(Double.isFinite(before) && Double.isFinite(after), "Nonfinite monitoring prediction");
					final double e0=before-vectors.target[i];
					final double e1=after-vectors.target[i];
					result.parentSquared+=e0*e0;
					result.childSquared+=e1*e1;
					result.maxPredictionDrift=Math.max(result.maxPredictionDrift,Math.abs(after-before));
					final double error=Math.abs(after-reference[i]);
					result.maxParityError=Math.max(result.maxParityError,error);
					if(error>ATOL+RTOL*Math.abs(reference[i])){
						if(reference64==null){
							if(doubleChild==null){
								final boolean[][] none=new boolean[child.layers][];
								final float[][] zeros=new float[child.layers][];
								for(int l=0; l<child.layers; l++){
									none[l]=new boolean[child.dims[l]];
									zeros[l]=new float[child.dims[l]];
								}
								doubleChild=new NodeFolder.Clamped(child,none,zeros);
							}
							reference64=clamped.forward64(vectors.input);
							child64=doubleChild.forward64(vectors.input);
						}
						row.clear().append(vectors.rows-1).tab().append(i);
						decimal(row.tab(),reference[i]);
						decimal(row.tab(),after);
						decimal(row.tab(),reference64[i]);
						decimal(row.tab(),child64[i]);
						failures.writer.print(row.nl());
						result.parityFailures++;
					}
				}
			}
			require(vectors.rows==expectedRows, "The two complete monitor passes must have identical row counts");
		}
		require(Double.isFinite(result.parentSquared) && Double.isFinite(result.childSquared), "Monitoring loss overflow");
		return result;
	}

	private void writeCensus(final CellNet net, final NodeFolder.Census census,
			final boolean[][] removed, final float[][] means){
		final ByteBuilder row=new ByteBuilder();
		try(Text output=new Text(path("census.tsv"))){
			output.writer.println("layer\tparent_node0\tchild_node0\tactivation\tmean\tpopulation_variance\tstuck\tremoved");
			for(int l=1; l<net.layers-1; l++){
				int child=0;
				for(int c=0; c<net.dims[l]; c++){
					row.clear().append(l).tab().append(c).tab().append(removed[l][c] ? -1 : child++);
					row.tab().append(net.net[l][c].function.name()).tab();
					decimal(row,means[l][c]);
					decimal(row.tab(),census.variance(l,c));
					output.writer.print(row.tab().append(census.stuck(l,c)).tab().append(removed[l][c]).nl());
				}
			}
		}
	}

	private void writeSummary(final CellNet parent, final CellNet child, final NodeFolder.Census census, final Measures measures){
		try(Text output=new Text(path("summary.tsv"))){
			output.writer.println("metric\tvalue");
			output.writer.println("status\tPROPOSAL_NOT_SCIENTIFICALLY_ACCEPTED");
			output.writer.println("selection\t"+mode);
			output.writer.println("parent_dims\t"+Arrays.toString(parent.dims));
			output.writer.println("child_dims\t"+Arrays.toString(child.dims));
			writeNumericMode(output,parent);
			metric(output,"rows",census.rows());
			metric(output,"requested_nodes",requested);
			metric(output,"removed_nodes",selected);
			metric(output,"fraction",fraction);
			if(nodeCount>0){metric(output,"node_count_override",nodeCount);}
			metric(output,"parent_mse_sum_outputs_per_row",measures.parentSquared/census.rows());
			metric(output,"child_mse_sum_outputs_per_row",measures.childSquared/census.rows());
			metric(output,"maximum_prediction_drift",measures.maxPredictionDrift);
			metric(output,"maximum_parity_error",measures.maxParityError);
			metric(output,"parity_failures",measures.parityFailures);
			metric(output,"parity_atol",ATOL);
			metric(output,"parity_rtol",RTOL);
		}
	}

	/** Records global gates and the per-network gate; short rows may still use scalar kernels. */
	private static void writeNumericMode(final Text output, final CellNet net){
		output.writer.println("numeric_path\tnative_fp32");
		output.writer.println("representation\t"+(net.dense ? "dense" : "sparse"));
		output.writer.println("exact_decimal_parser\t"+Tools.FORCE_JAVA_PARSE_DOUBLE);
		output.writer.println("simd_enabled\t"+Shared.SIMD);
		output.writer.println("global_batched_simd\t"+Shared.SIMD_FEED_FORWARD);
		output.writer.println("global_dot_simd\t"+Shared.SIMD_FMA);
		output.writer.println("network_batched_simd\t"+net.simdFF);
	}

	/** Compare all numerical inference state instead of rereading the monitor a third time. */
	private static void verifyRoundTrip(final CellNet expected, final CellNet actual){
		require(actual!=null && actual.dense==expected.dense && Arrays.equals(expected.dims,actual.dims)
			&& (!expected.dense || expected.zeroAbsent()==actual.zeroAbsent())
			&& Arrays.equals(expected.inputMeanCopy(),actual.inputMeanCopy())
			&& Arrays.equals(expected.inputInverseStdCopy(),actual.inputInverseStdCopy())
			&& Float.floatToIntBits(expected.inputClip())==Float.floatToIntBits(actual.inputClip()),
			"FP32 proposal reload must preserve dimensions, preprocessing and edge-zero semantics");
		for(int l=1; l<expected.layers; l++){
			for(int c=0; c<expected.dims[l]; c++){
				final Cell a=expected.net[l][c];
				final Cell b=actual.net[l][c];
				require(a.function.type()==b.function.type() && Arrays.equals(a.weights,b.weights)
					&& Arrays.equals(a.inputs,b.inputs)
					&& Float.floatToIntBits(a.bias())==Float.floatToIntBits(b.bias()),
					"FP32 proposal reload changed a parameter at layer "+l+", node "+c);
			}
		}
	}

	private static void metric(final Text output, final String name, final double value){
		output.writer.print(decimal(new ByteBuilder().append(name).tab(),value).nl());
	}

	private static void metric(final Text output, final String name, final long value){
		output.writer.print(new ByteBuilder().append(name).tab().append(value).nl());
	}

	/** Exact sparse metadata, with no exponent notation or rounding away small variances. */
	private static ByteBuilder decimal(final ByteBuilder row, final double value){
		require(Double.isFinite(value), "Output metadata must be finite");
		return row.append(BigDecimal.valueOf(value).toPlainString());
	}

	private String path(final String name){return new File(out,name).getPath();}
	private static void require(final boolean valid, final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	/** One reusable input/target pair; unweighted complete native vector files only. */
	private static final class Vectors implements AutoCloseable{
		Vectors(final String path_, final int inputs, final int outputs){
			path=path_;
			input=new float[inputs];
			target=new float[outputs];
			reader=ByteFile.makeByteFile(path,false);
		}
		boolean next(){
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				if(line.length==0){continue;}
				if(line[0]=='#'){
					if(Tools.startsWith(line,"#dims")){
						final String[] dims=new String(line,StandardCharsets.US_ASCII).trim().split("\\s+");
						final boolean unweighted=dims.length==3 || dims.length==4 && dims[3].equals("0");
						require(!header && rows==0 && unweighted && dims[0].equals("#dims") && Integer.parseInt(dims[1])==input.length
							&& Integer.parseInt(dims[2])==target.length, "Expected one matching unweighted #dims header in "+path);
						header=true;
					}
					continue;
				}
				if(!header){throw new IllegalArgumentException("Vector dimensions must precede monitoring rows in "+path);}
				parser.set(line);
				if(parser.terms()!=input.length+target.length){
					throw new IllegalArgumentException("Wrong vector width in "+path+" at row "+rows);
				}
				for(int i=0; i<parser.terms(); i++){
					final float value=parser.parseFloat(i);
					if(!Float.isFinite(value)){
						throw new IllegalArgumentException("Nonfinite monitoring value in "+path+" at row "+rows);
					}
					if(i<input.length){input[i]=value;}
					else{target[i-input.length]=value;}
				}
				rows++;
				return true;
			}
			require(header && rows>0,"Empty or headerless monitoring vectors: "+path);
			return false;
		}
		@Override public void close(){
			if(reader.close()){throw new IllegalStateException("Could not finish reading "+path);}
		}
		final String path;
		final ByteFile reader;
		final LineParser1 parser=new LineParser1('\t');
		final float[] input, target;
		long rows;
		boolean header;
	}

	private static final class Text implements AutoCloseable{
		Text(final String path_){
			path=path_;
			writer=new ByteStreamWriter(FileFormat.testOutput(path,FileFormat.TXT,null,true,false,false,false));
			writer.start();
		}
		@Override public void close(){
			if(writer.poisonAndWait()){throw new IllegalStateException("Could not finish writing "+path);}
		}
		final String path;
		final ByteStreamWriter writer;
	}

	private static final class Measures{
		double parentSquared, childSquared, maxPredictionDrift, maxParityError;
		long parityFailures;
	}
	private String model, data;
	private final File out;
	private String mode="stuck";
	private double fraction=.15;
	private int requested, selected, nodeCount;
	private static final double RTOL=2e-5, ATOL=1e-5;
}
