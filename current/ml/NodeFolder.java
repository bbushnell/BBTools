package ml;

import java.util.ArrayList;
import java.util.Map;

/** Hidden-node mean folding, separate from selection and recovery training.
 * The caller supplies a fixed census and an explicit removal mask. This class
 * makes no scientific acceptance decision and never changes parent parameters.
 * @author Ganyu
 */
public final class NodeFolder{

	private NodeFolder(){}

	/**
	 * Removes hidden nodes simultaneously, retaining original order within layers.
	 * Each surviving sink receives original_weight * removed_mean in its bias.
	 * Means are FP32, exactly the constants used by the clamped-parent evaluator.
	 * Input/output widths, functions, input preprocessing and edge-zero semantics
	 * are preserved. Training counters and optimizer state start fresh.
	 */
	public static CellNet fold(final CellNet parent, final boolean[][] removed, final float[][] means){
		validate(parent, removed, means);
		final int[] dims=parent.dims.clone();
		for(int l=1; l<parent.layers-1; l++){
			for(boolean cut:removed[l]){if(cut){dims[l]--;}}
			require(dims[l]>0, "Cannot remove a whole hidden layer: "+l);
		}
		final int[][] childIndex=parent.dense ? null : new int[parent.layers][];
		if(childIndex!=null){
			for(int l=0; l<parent.layers; l++){
				childIndex[l]=new int[parent.dims[l]];
				int kept=0;
				for(int c=0; c<parent.dims[l]; c++){childIndex[l][c]=removed[l][c] ? -1 : kept++;}
				assert(kept==dims[l]) : "The survivor map must account for every compacted layer position";
			}
		}
		final CellNet child=new CellNet(dims, parent.seed, parent.density, parent.density1,
			1, parent.commands==null ? new ArrayList<String>() : new ArrayList<String>(parent.commands), parent.dense);
		for(Map.Entry<String,String> entry:parent.tags.entrySet()){child.setTag(entry.getKey(), entry.getValue());}
		child.commands.add("#CL nodefolder: simultaneous hidden-node mean fold; recovery counters reset");
		child.setCutoff(parent.cutoff);
		child.setWeightBits(32);
		child.setZeroAbsent(parent.zeroAbsent());
		child.simdFF=parent.simdFF;
		for(int l=0; l<parent.layers; l++){
			int dest=0;
			for(int r=0; r<parent.dims[l]; r++){
				if(removed[l][r]){continue;}
				final Cell before=parent.net[l][r];
				final Cell after=child.net[l][dest++];
				after.function=before.function;
				if(l==0){continue;}
				if(!parent.dense){
					foldSparseRow(before, after, childIndex[l-1], means[l-1], l, r);
					continue;
				}
				after.weights=new float[dims[l-1]];
				after.deltas=new float[dims[l-1]];
				double bias=before.bias();
				int column=0;
				for(int c=0; c<parent.dims[l-1]; c++){
					if(removed[l-1][c]){bias+=(double)before.weights[c]*means[l-1][c];}
					else{after.weights[column++]=before.weights[c];}
				}
				after.bias=(float)bias;
				require(Float.isFinite(after.bias), "Folded bias overflow at layer "+l+", row "+r);
				assert(column==after.weights.length) : "Compacted columns must match the preceding retained layer";
			}
			assert(dest==dims[l]) : "Every surviving row must occur exactly once in original order";
		}
		child.setInputNormalization(parent.inputMeanCopy(), parent.inputInverseStdCopy(), parent.inputClip());
		if(!child.dense){CellNet.makeOutputSets(child.net);}
		child.makeWeightMatrices();
		return child;
	}

	/** Retain explicit source slots, including zero weights; omitted slots stay absent. */
	private static void foldSparseRow(final Cell before, final Cell after, final int[] childIndex,
			final float[] means, final int layer, final int row){
		int count=0;
		for(final int source:before.inputs){if(childIndex[source]>=0){count++;}}
		after.inputs=new int[count];
		after.weights=new float[count];
		after.deltas=new float[count];
		double bias=before.bias();
		int kept=0;
		for(int edge=0; edge<before.inputs.length; edge++){
			final int source=before.inputs[edge];
			final int destination=childIndex[source];
			if(destination<0){bias+=(double)before.weights[edge]*means[source];}
			else{
				after.inputs[kept]=destination;
				after.weights[kept]=before.weights[edge];
				kept++;
			}
		}
		after.bias=(float)bias;
		require(Float.isFinite(after.bias), "Folded sparse bias overflow at layer "+layer+", row "+row);
		assert(kept==count) : "Each surviving sparse source index must be copied exactly once";
	}

	/** Unpartitioned block-size-one networks; unsupported topology is never approximated. */
	public static void validate(final CellNet parent, final boolean[][] removed, final float[][] means){
		ShrinkNNPruner.validate(parent);
		require(parent.layers>=3, "Node folding requires at least one hidden layer");
		require(removed!=null && means!=null && removed.length==parent.layers && means.length==parent.layers,
			"Removal masks and means must include every parent layer");
		for(int l=0; l<parent.layers; l++){
			require(removed[l]!=null && means[l]!=null && removed[l].length==parent.dims[l] && means[l].length==parent.dims[l],
				"Removal/mean width mismatch at layer "+l);
			int kept=0;
			for(int c=0; c<parent.dims[l]; c++){
				if(!removed[l][c]){kept++;}
				else{
					require(l>0 && l<parent.layers-1, "Input and output nodes cannot be folded");
					require(Float.isFinite(means[l][c]), "Removed node needs a finite mean at layer "+l+", row "+c);
				}
			}
			require(kept>0, "Cannot remove a whole layer: "+l);
		}
	}

	/** Reusable full-population census; feed every fixed row once, without subsampling.
	 * Consumes the supplied network's activation scratch. The caller must not use
	 * that network concurrently or change its parameters during the census. */
	public static final class Census{
		public Census(final CellNet network){
			ShrinkNNPruner.validate(network);
			require(network.layers>=3, "Census requires a network with hidden nodes");
			net=network;
			mean=matrix(network.dims);
			m2=matrix(network.dims);
			nearLow=counts(network.dims);
			nearHigh=counts(network.dims);
			farLow=counts(network.dims);
			farHigh=counts(network.dims);
		}

		/** Native inference and Welford updates, with no per-row heap allocation. */
		public void add(final float[] input){
			require(input!=null && input.length==net.dims[0], "Census input width differs from network");
			for(float value:input){require(Float.isFinite(value), "Nonfinite census input");}
			net.applyInput(input);
			net.feedForward();
			rows++;
			require(rows>0, "Census row counter overflow");
			for(int l=1; l<net.layers-1; l++){
				for(int c=0; c<net.dims[l]; c++){
					final double value=net.values[l][c];
					require(Double.isFinite(value), "Nonfinite hidden activation during census");
					final double delta=value-mean[l][c];
					mean[l][c]+=delta/rows;
					m2[l][c]+=delta*(value-mean[l][c]);
					final int type=net.net[l][c].function.type();
					if(type!=Function.SIG && type!=Function.TANH){continue;}
					final double low=type==Function.SIG ? 0 : -1;
					final double span=1-low;
					if(Math.abs(value-low)<=.01*span){nearLow[l][c]++;}
					if(Math.abs(value-1)<=.01*span){nearHigh[l][c]++;}
					if(Math.abs(value-low)>.10*span){farLow[l][c]++;}
					if(Math.abs(value-1)>.10*span){farHigh[l][c]++;}
				}
			}
		}

		/** Population variance, not an unbiased sample estimate. */
		public double variance(final int layer, final int node){
			checkNode(layer, node);
			final double value=m2[layer][node]/rows;
			require(Double.isFinite(value) && value>=0, "Invalid activation variance");
			return value;
		}

		/** Same-rail 99.9%/1% and all-row/10% rule; deliberately no variance veto. */
		public boolean stuck(final int layer, final int node){
			checkNode(layer, node);
			final int type=net.net[layer][node].function.type();
			if(type!=Function.SIG && type!=Function.TANH){return false;}
			final long allowed=rows/1000;
			return (rows-nearLow[layer][node]<=allowed && farLow[layer][node]==0) ||
				(rows-nearHigh[layer][node]<=allowed && farHigh[layer][node]==0);
		}

		/** FP32 constants for both folding and clamping; callers retain these exact values. */
		public float[][] means(){
			require(rows>0, "Cannot fold from an empty census");
			final float[][] result=new float[net.layers][];
			for(int l=0; l<net.layers; l++){
				result[l]=new float[net.dims[l]];
				for(int c=0; c<result[l].length; c++){result[l][c]=(float)mean[l][c];}
			}
			return result;
		}

		public long rows(){return rows;}

		private void checkNode(final int l, final int c){
			require(rows>0 && l>0 && l<net.layers-1 && c>=0 && c<net.dims[l],
				"Census statistic requires a hidden node and at least one row");
		}

		private final CellNet net;
		private final double[][] mean, m2;
		private final long[][] nearLow, nearHigh, farLow, farHigh;
		private long rows;
	}

	/**
	 * Private parameter/scratch copy for a simultaneously clamped parent. Removed
	 * nodes use constant activation functions; all other nodes use native inference
	 * kernels, including their float rounding and SIMD policy. Parent preprocessing
	 * runs on private scratch; the caller's parent is never used as a work buffer.
	 * The FP64 path diagnoses a failed FP32 check; it never relaxes acceptance.
	 */
	public static final class Clamped{
		public Clamped(final CellNet network, final boolean[][] mask, final float[][] constants){
			validate(network, mask, constants);
			parent=network.copy(false);
			parent.simdFF=network.simdFF;
			removed=new boolean[network.layers][];
			means=new float[network.layers][];
			functions=new Function[network.layers][];
			values64=matrix(network.dims);
			for(int l=0; l<network.layers; l++){
				removed[l]=mask[l].clone();
				means[l]=constants[l].clone();
				functions[l]=new Function[network.dims[l]];
				for(int c=0; c<network.dims[l]; c++){
					functions[l][c]=parent.net[l][c].function;
					if(removed[l][c]){parent.net[l][c].function=new Constant(means[l][c]);}
				}
			}
		}

		/** Returns borrowed output scratch, valid until the next call. */
		public float[] forward(final float[] input){
			parent.applyInput(input);
			parent.feedForward();
			for(float value:parent.values[parent.layers-1]){
				require(Float.isFinite(value), "Nonfinite clamped-parent output");
			}
			return parent.values[parent.layers-1];
		}

		/** Double arithmetic after unchanged FP32 input preprocessing. Only ordinary
		 * tanh, sigmoid, rslog and linear functions have audited double diagnostics. */
		public double[] forward64(final float[] input){
			parent.applyInput(input);
			for(int c=0; c<parent.dims[0]; c++){values64[0][c]=parent.values[0][c];}
			for(int l=1; l<parent.layers; l++){
				for(int c=0; c<parent.dims[l]; c++){
					final Cell cell=parent.net[l][c];
					double sum=cell.bias();
					if(!removed[l][c]){
						for(int i=0; i<cell.weights.length; i++){
							final int source=cell.inputs==null ? i : cell.inputs[i];
							sum+=cell.weights[i]*values64[l-1][source];
						}
					}
					values64[l][c]=removed[l][c] ? means[l][c] : activate64(functions[l][c], sum);
					require(Double.isFinite(values64[l][c]), "Nonfinite FP64 clamped-parent activation");
				}
			}
			return values64[parent.layers-1];
		}

		private final CellNet parent;
		private final boolean[][] removed;
		private final float[][] means;
		private final Function[][] functions;
		private final double[][] values64;
	}

	/** Audited double functions; native Tanh.activate intentionally rounds to float. */
	private static double activate64(final Function function, final double sum){
		switch(function.type()){
			case Function.TANH: return Math.tanh(sum);
			case Function.SIG: return Functions.sigmoid(sum);
			case Function.RSLOG: return Functions.rslog(sum);
			case Function.LINEAR: return sum;
			default: throw new IllegalArgumentException("No FP64 diagnostic for activation "+function.name());
		}
	}

	/** Inference-only clamp used only inside Clamped's private, unexported copy. */
	private static final class Constant extends Function{
		Constant(final float value_){
			require(Float.isFinite(value_), "Clamped activations must be finite");
			value=value_;
		}
		@Override public double activate(final double x){return value;}
		@Override public double derivativeX(final double x){throw new UnsupportedOperationException("Clamped evaluator cannot train");}
		@Override public double derivativeFX(final double x){throw new UnsupportedOperationException("Clamped evaluator cannot train");}
		@Override public double derivativeXFX(final double x, final double y){throw new UnsupportedOperationException("Clamped evaluator cannot train");}
		@Override public int type(){return -1;}
		@Override public String name(){return "CLAMPED";}
		private final float value;
	}

	private static double[][] matrix(final int[] dims){
		assert(dims!=null && dims.length>0) : "Layer scratch must follow the validated network widths";
		final double[][] result=new double[dims.length][];
		for(int l=0; l<dims.length; l++){result[l]=new double[dims[l]];}
		return result;
	}

	private static long[][] counts(final int[] dims){
		assert(dims!=null && dims.length>0) : "Rail counts must follow the validated network widths";
		final long[][] result=new long[dims.length][];
		for(int l=0; l<dims.length; l++){result[l]=new long[dims[l]];}
		return result;
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}
}
