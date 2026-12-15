package ml;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;

/**
 * Fractional edge pruning with immutable initial degree floors.
 * Uses primitive ranking arrays; biases and surviving weights are unchanged.
 * Copies use explicit sparse storage without changing the parent representation.
 * @author Brian Bushnell, Fischl
 */
public final class ShrinkNNPruner {

	private ShrinkNNPruner(){}

	/*--------------------------------------------------------------*/
	/*----------------         Public API           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Removes up to floor(liveEdges*rate) edges, weakest first globally.
	 * Four-evidence ranks are calculated separately within each layer:
	 * half magnitude, one sixth each source share, sink share, and absolute flow.
	 * The original network fixes degree floors; the parent fixes per-round budgets.
	 * @param means Mean absolute source activations by layer, or null for magnitude-only
	 */
	public static Result prune(final CellNet parent, final CellNet original,
			final double[][] means, final double rate, final int minEdges,
			final double minFraction, final double maxNodeLoss){
		require(rate>0 && rate<=0.5, "rate must be in (0,0.5]");
		require(minEdges>=1 && minFraction>=0 && minFraction<=1,
			"Degree floors require minedges>=1 and minedgefraction in [0,1]");
		require(maxNodeLoss>0 && maxNodeLoss<=0.5, "maxnodeloss must be in (0,0.5]");
		validate(parent);
		validate(original);
		checkSubset(parent, original, false);
		final Edges edges=new Edges(parent);
		final Degrees current=new Degrees(parent), initial=new Degrees(original);
		final int[][] inBudget=budgets(current.in, initial.in, minEdges, minFraction, maxNodeLoss);
		final int[][] outBudget=budgets(current.out, initial.out, minEdges, minFraction, maxNodeLoss);
		final double[] scores=score(edges, parent.dims, means);
		final int[] order=sort(scores);
		final boolean[] removed=new boolean[edges.size];
		final int requested=(int)Math.floor(edges.size*rate);
		int deleted=0;
		for(int index:order){
			if(deleted==requested){break;}
			final int layer=edges.layer[index], sink=edges.sink[index], source=edges.source[index];
			if(inBudget[layer][sink]<1 || outBudget[layer-1][source]<1){continue;}
			inBudget[layer][sink]--;
			outBudget[layer-1][source]--;
			removed[index]=true;
			deleted++;
		}
		final CellNet child=copyRetained(parent, edges, removed);
		assert(countEdges(child)==edges.size-deleted) : "Pruning must conserve retained plus removed edges";
		checkSubset(child, parent, false);
		return new Result(child, edges.size, requested, deleted);
	}

	/** Guide-mode cut: raw global magnitude, protected output edges, fixed degree floors.
	 * The denominator includes every active edge. The reference is the last accepted
	 * compact node model and must not change within the edge phase. No additional
	 * per-round node-loss budget is imposed; only the immutable directional floors.
	 * Ties follow original layer, sink and source order. Legacy prune is unchanged. */
	public static Result pruneHiddenMagnitude(final CellNet parent, final CellNet degreeReference,
			final double rate, final int minEdges, final double minFraction){
		require(Double.isFinite(rate) && rate>0 && rate<=.25, "Guide edge cuts must be at most 25 percent");
		require(minEdges>=1 && Double.isFinite(minFraction) && minFraction>=0 && minFraction<=1,
			"Invalid fixed degree floor");
		validate(parent);
		validate(degreeReference);
		checkSubset(parent, degreeReference, false);
		final Edges edges=new Edges(parent);
		final Degrees current=new Degrees(parent);
		final Degrees origin=new Degrees(degreeReference);
		final int[][] inBudget=budgets(current.in, origin.in, minEdges, minFraction, 1);
		final int[][] outBudget=budgets(current.out, origin.out, minEdges, minFraction, 1);
		final double[] magnitude=new double[edges.size];
		for(int edge=0; edge<edges.size; edge++){magnitude[edge]=Math.abs(edges.weight[edge]);}
		final int[] order=sort(magnitude);
		final boolean[] removed=new boolean[edges.size];
		final int requested=(int)Math.floor(edges.size*rate);
		int deleted=0;
		for(final int edge:order){
			if(deleted==requested){break;}
			final int layer=edges.layer[edge];
			if(layer==parent.layers-1){continue;}
			final int sink=edges.sink[edge];
			final int source=edges.source[edge];
			if(inBudget[layer][sink]<1 || outBudget[layer-1][source]<1){continue;}
			inBudget[layer][sink]--;
			outBudget[layer-1][source]--;
			removed[edge]=true;
			deleted++;
		}
		final CellNet child=copyRetained(parent, edges, removed);
		require(countEdges(child)==edges.size-deleted, "Guide cut must conserve live edges");
		checkSubset(child, parent, false);
		return new Result(child, edges.size, requested, deleted);
	}

	/** Checks architecture, activations, normalization and structural edge containment. */
	public static void checkSubset(final CellNet child, final CellNet parent, final boolean exact){
		require(Arrays.equals(child.dims, parent.dims), "Recovery changed network dimensions");
		require(Arrays.equals(child.inputMeanCopy(), parent.inputMeanCopy()) &&
			Arrays.equals(child.inputInverseStdCopy(), parent.inputInverseStdCopy()) && child.inputClip()==parent.inputClip(),
			"Recovery changed input normalization");
		for(int l=1; l<child.layers; l++){
			for(int r=0; r<child.dims[l]; r++){
				final Cell a=child.net[l][r], b=parent.net[l][r];
				require(a.function.name().equals(b.function.name()), "Recovery changed activation at layer "+l+", cell "+r);
				for(int c=0; c<child.dims[l-1]; c++){
					final boolean ca=active(child, a, c), cb=active(parent, b, c);
					require(exact ? ca==cb : !ca || cb,
						"Recovery changed fixed mask at layer "+l+", sink "+r+", source "+c);
				}
			}
		}
	}

	/** Counts structural live edges, including explicit live zero weights. */
	public static int countEdges(final CellNet net){
		long count=0;
		for(int l=1; l<net.layers; l++){
			for(Cell cell:net.net[l]){
				for(int i=0; i<cell.weights.length; i++){
					if(cell.inputs!=null || !net.zeroAbsent() || cell.weights[i]!=0){count++;}
				}
			}
		}
		require(count<=Integer.MAX_VALUE-8, "Pruner active edge count exceeds primitive-array capacity");
		return (int)count;
	}

	/** Rejects unsupported layouts and malformed values before any output is written. */
	public static void validate(final CellNet net){
		require(net!=null && net.layers>=2, "Expected a feed-forward network with at least two layers");
		require(net.edgeBlockSize==1, "ShrinkNN currently requires edgeblocksize=1");
		require(net.getTag("output_partition")==null,
			"Partitioned networks require partition-aware degree rules; ShrinkNN does not yet support them");
		final boolean dense=net.dense;
		for(int l=1; l<net.layers; l++){
			for(Cell cell:net.net[l]){
				require(cell.function!=null && Float.isFinite(cell.bias()), "Missing activation or nonfinite bias");
				require(cell.weights!=null && (dense ? cell.inputs==null && cell.weights.length==net.dims[l-1]
					: cell.inputs!=null && cell.inputs.length==cell.weights.length), "Malformed weight row");
				int prev=-1;
				for(int i=0; i<cell.weights.length; i++){
					require(Float.isFinite(cell.weights[i]), "Nonfinite weight");
					if(!dense){
						final int src=cell.inputs[i];
						require(src>prev && src<net.dims[l-1], "Sparse indices must be sorted and in range");
						prev=src;
					}
				}
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------          Ranking             ----------------*/
	/*--------------------------------------------------------------*/

	/** Computes layer-relative midranks; index order breaks ties deterministically. */
	private static double[] score(final Edges e, final int[] dims, final double[][] means){
		final double[] result=new double[e.size];
		for(int layer=1; layer<dims.length; layer++){
			final int start=e.starts[layer], end=e.starts[layer+1], n=end-start;
			final double[] evidence=new double[n];
			final double[] inSum=new double[dims[layer]], outSum=new double[dims[layer-1]];
			for(int i=start; i<end; i++){
				inSum[e.sink[i]]+=Math.abs(e.weight[i]);
				outSum[e.source[i]]+=Math.abs(e.weight[i]);
			}
			if(means!=null){
				require(means.length==dims.length && means[layer-1].length==dims[layer-1], "Flow shape mismatch");
			}
			for(int term=0; term<(means==null ? 1 : 4); term++){
				for(int i=start; i<end; i++){
					final double w=Math.abs(e.weight[i]);
					if(term==0){evidence[i-start]=w;}
					else if(term==1){evidence[i-start]=outSum[e.source[i]]==0 ? 0 : w/outSum[e.source[i]];}
					else if(term==2){evidence[i-start]=inSum[e.sink[i]]==0 ? 0 : w/inSum[e.sink[i]];}
					else{
						final double a=means[layer-1][e.source[i]];
						require(Double.isFinite(a) && a>=0, "Invalid mean absolute activation");
						evidence[i-start]=w*a;
					}
				}
				final double[] ranks=midranks(evidence);
				final double fraction=means==null ? 1 : term==0 ? 0.5 : 1.0/6;
				for(int i=0; i<n; i++){result[start+i]+=ranks[i]*fraction;}
			}
		}
		return result;
	}

	/** Ascending midrank percentiles, including equal scores and singleton layers. */
	public static double[] midranks(final double[] values){
		final int[] order=sort(values);
		final double[] ranks=new double[values.length];
		for(int start=0; start<order.length; ){
			int end=start+1;
			while(end<order.length && values[order[end]]==values[order[start]]){end++;}
			final double rank=(start+end-1)/(2.0*Math.max(1, order.length-1));
			for(int j=start; j<end; j++){ranks[order[j]]=rank;}
			start=end;
		}
		return ranks;
	}

	/** Stable primitive index mergesort avoids one boxed object per edge. */
	private static int[] sort(final double[] values){
		final int[] a=new int[values.length], scratch=new int[values.length];
		for(int i=0; i<a.length; i++){
			require(Double.isFinite(values[i]), "Nonfinite ranking evidence");
			a[i]=i;
		}
		sort(values, a, scratch, 0, a.length);
		return a;
	}

	/** Sorts one half-open range, preserving input order for equal scores. */
	private static void sort(final double[] v, final int[] a, final int[] scratch, final int lo, final int hi){
		assert(lo>=0 && hi<=a.length) : "Ranking mergesort range must remain inside the edge array";
		if(hi-lo<2){return;}
		final int mid=lo+(hi-lo)/2;
		sort(v, a, scratch, lo, mid);
		sort(v, a, scratch, mid, hi);
		int left=lo, right=mid;
		for(int i=lo; i<hi; i++){
			scratch[i]=(right==hi || left<mid && v[a[left]]<=v[a[right]]) ? a[left++] : a[right++];
		}
		System.arraycopy(scratch, lo, a, lo, hi-lo);
	}

	/*--------------------------------------------------------------*/
	/*----------------       Topology copies        ----------------*/
	/*--------------------------------------------------------------*/

	/** Calculates direction-specific removal budgets against immutable initial degrees. */
	private static int[][] budgets(final int[][] current, final int[][] initial,
			final int minimum, final double fraction, final double maxLoss){
		final int[][] result=new int[current.length][];
		for(int l=0; l<current.length; l++){
			result[l]=new int[current[l].length];
			for(int i=0; i<current[l].length; i++){
				final int floor=Math.min(initial[l][i], Math.max(minimum, (int)Math.ceil(initial[l][i]*fraction)));
				require(current[l][i]>=floor && current[l][i]<=initial[l][i], "Parent violates initial degree floor");
				result[l][i]=Math.min((int)Math.floor(current[l][i]*maxLoss), current[l][i]-floor);
			}
		}
		return result;
	}

	/** Copies retained edges into sorted explicit sparse rows without changing weights. */
	private static CellNet copyRetained(final CellNet parent, final Edges e, final boolean[] removed){
		final CellNet child=new CellNet(parent.dims, parent.seed, parent.density, parent.density1,
			1, new ArrayList<String>(parent.commands), false);
		child.tags=new LinkedHashMap<String,String>(parent.tags);
		child.setCutoff(parent.cutoff);
		child.setWeightBits(32);
		child.commands.add("#CL shrinknn: structural pruning; epoch counters reset for recovery");
		int index=0;
		for(int l=1; l<child.layers; l++){
			for(int r=0; r<child.dims[l]; r++){
				final Cell before=parent.net[l][r], after=child.net[l][r];
				final int begin=index;
				int count=0;
				while(index<e.size && e.layer[index]==l && e.sink[index]==r){
					if(!removed[index]){count++;}
					index++;
				}
				after.function=before.function;
				after.bias=before.bias;
				after.inputs=new int[count];
				after.weights=new float[count];
				after.deltas=new float[count];
				for(int i=begin, j=0; i<index; i++){
					if(!removed[i]){
						after.inputs[j]=e.source[i];
						after.weights[j++]=e.weight[i];
					}
				}
			}
		}
		assert(index==e.size) : "Sparse copy must consume every parent edge exactly once";
		child.setInputNormalization(parent.inputMeanCopy(), parent.inputInverseStdCopy(), parent.inputClip());
		CellNet.makeOutputSets(child.net);
		child.makeWeightMatrices();
		return child;
	}

	/** Tests structural membership, not numerical nonzero for explicit sparse rows. */
	private static boolean active(final CellNet net, final Cell cell, final int source){
		return cell.inputs==null ? !net.zeroAbsent() || cell.weights[source]!=0
			: Arrays.binarySearch(cell.inputs, source)>=0;
	}

	/** Throws on unsupported input even when assertions are disabled. */
	static void require(final boolean valid, final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	/** Immutable pruning result and exact edge accounting. */
	public static final class Result{
		private Result(final CellNet network_, final int before_, final int requested_, final int removed_){
			network=network_;
			before=before_;
			requested=requested_;
			removed=removed_;
		}
		public final CellNet network;
		public final int before, requested, removed;
	}

	/** Per-direction structural degrees, including zero-degree input/output sides. */
	private static final class Degrees{
		Degrees(final CellNet net){
			in=new int[net.layers][];
			out=new int[net.layers][];
			for(int l=0; l<net.layers; l++){
				in[l]=new int[net.dims[l]];
				out[l]=new int[net.dims[l]];
			}
			final Edges edges=new Edges(net);
			for(int i=0; i<edges.size; i++){
				in[edges.layer[i]][edges.sink[i]]++;
				out[edges.layer[i]-1][edges.source[i]]++;
			}
		}
		final int[][] in, out;
	}

	/** Primitive edge inventory in deterministic layer, sink, source order. */
	private static final class Edges{
		Edges(final CellNet net){
			size=countEdges(net);
			layer=new int[size];
			sink=new int[size];
			source=new int[size];
			weight=new float[size];
			starts=new int[net.layers+1];
			int index=0;
			for(int l=1; l<net.layers; l++){
				starts[l]=index;
				for(int r=0; r<net.dims[l]; r++){
					final Cell cell=net.net[l][r];
					for(int j=0; j<cell.weights.length; j++){
						if(cell.inputs==null && net.zeroAbsent() && cell.weights[j]==0){continue;}
						layer[index]=l;
						sink[index]=r;
						source[index]=cell.inputs==null ? j : cell.inputs[j];
						weight[index++]=cell.weights[j];
					}
				}
			}
			starts[net.layers]=index;
			assert(index==size) : "Edge inventory count must match the structural count used for allocation";
		}
		final int size;
		final int[] layer, sink, source, starts;
		final float[] weight;
	}
}
