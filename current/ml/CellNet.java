package ml;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import shared.Random;

import shared.KillSwitch;
import shared.Shared;
import shared.Tools;
import simd.Vector;
import structures.ByteBuilder;
import structures.FloatList;
import structures.IntList;

/**
 * Multi-layer feedforward neural network.
 * Supports dense and sparse connectivity, backpropagation training,
 * and configurable activation functions.
 * 
 * @author Brian Bushnell
 * @date October 25, 2013
 * @documentation Eru
 */
public class CellNet implements Cloneable, Comparable<CellNet>{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Creates an uninitialized placeholder with null topology and scratch arrays.
	 * Normal inference, training and serialization require a constructed network.
	 */
	public CellNet(){
		dense=true;
		seed=0;
		dims=null;
		density=1;
		density1=0;
		edgeBlockSize=1;
		layers=0;
		values=null;
		weightsIn=weightsOut=null;
		eOverNet=null;
		list=null;
		net=null;
		finalLayer=null;
		transposeCounter=null;
		layerStart=null;
	}
	
	/**
	 * Creates dense node and scratch arrays; weights and connectivity are initialized
	 * separately by randomization or loading. Dimension values are copied, while
	 * creation-command metadata is borrowed.
	 * @param dims_ Neurons per layer, including input and output layers
	 * @param seed_ Initialization seed; negative requests a generated nonnegative seed
	 * @param density_ Hidden-layer connection density
	 * @param density1_ First hidden-layer density override; nonpositive uses density_
	 * @param edgeBlockSize_ Number of adjacent inputs selected together
	 * @param commands_ Borrowed creation-command metadata
	 */
	public CellNet(int[] dims_, long seed_, float density_, float density1_, 
			int edgeBlockSize_, ArrayList<String> commands_){
		this(dims_, seed_, density_, density1_, edgeBlockSize_, commands_, true);
	}

	/**
	 * Creates a network whose dense/sparse representation is fixed at construction.
	 * Later model loads cannot change its allocation, inference or training mode.
	 * @param dims_ Neurons per layer.
	 * @param seed_ Initialization seed; a negative value chooses a random seed.
	 * @param density_ Hidden-layer connection density.
	 * @param density1_ First hidden-layer density override; zero uses density_.
	 * @param edgeBlockSize_ Edge selection block size.
	 * @param commands_ Creation command metadata.
	 * @param dense_ True for dense weight arrays, false for indexed sparse arrays.
	 */
	public CellNet(int[] dims_, long seed_, float density_, float density1_,
			int edgeBlockSize_, ArrayList<String> commands_, boolean dense_){
		dense=dense_;
		seed=(seed_>=0 ? seed_ : shared.Shared.random().nextLong()&Long.MAX_VALUE);
		commands=commands_; //Store creation parameters for reproducibility
		dims=dims_.clone(); //Deep copy to prevent external modification
		density=density_;
		density1=density1_;
		edgeBlockSize=edgeBlockSize_;
		layers=dims.length;
		values=makeFloatMatrix(dims); //Activation values per layer
		eOverNet=makeFloatMatrix(dims); //Error gradients per layer
		
		int cells=(int) simd.Vector.sum(dims); //Total neurons across all layers
		list=new ArrayList<Cell>(cells+1); //Global cell list (index 0 unused)
		transposeCounter=new int[cells+1]; //Sparse matrix transpose tracking
		net=makeNodes(dims, list, values, eOverNet, dense); //Create network topology
		finalLayer=net[layers-1]; //Cache output layer for efficiency
		layerStart=new int[dims.length]; //Global cell ID offset per layer
		layerStart[0]=1; //Skip index 0 (reserved)
		for(int i=1; i<layerStart.length; i++){
			layerStart[i]=layerStart[i-1]+dims[i-1]; //Cumulative cell count
		}

//		weights=makeWeightsMatrix();
//		weightsOut=makeWeightsOutMatrix();
	}
	
	/**
	 * Builds training matrices once after row weights and connectivity are installed.
	 * Incoming arrays are shared with cells; outgoing weight arrays are newly allocated
	 * and require transpose() before hidden-layer backpropagation. Also caches output
	 * row indexing mode. Sparse outgoing connectivity must already be available.
	 */
	public void makeWeightMatrices(){
//		assert(check());
		assert(weightsIn==null); //Ensure not already initialized
		for(Cell cell : finalLayer){cell.prepareOutputGradient(dims[layers-2]);}
		weightsIn=makeWeightsInMatrix(); //Input weight matrix for forward pass
		weightsOut=makeWeightsOutMatrix(); //Output weight matrix for backprop
		edgesIn=makeEdgesInMatrix(); //Input connectivity for sparse networks
		edgesOut=makeEdgesOutMatrix(); //Output connectivity for transpose
//		assert(check());
	}
	
	/**
	 * Creates input weight matrix structure for forward propagation.
	 * Returns 3D array [layer][neuron][weight] with direct references
	 * to cell weight arrays for memory efficiency during training.
	 * @return Input weight matrix with shared references to cell weights
	 */
	private float[][][] makeWeightsInMatrix(){
		float[][][] x=new float[dims.length][][]; //[layer][neuron][weight]
		for(int layer=1; layer<x.length; layer++){ //Skip input layer
			Cell[] currentLayer=net[layer];
			float[][] y=x[layer]=new float[currentLayer.length][];
			for(int i=0; i<y.length; i++){
				y[i]=currentLayer[i].weights; //Direct reference for efficiency
			}
		}
		return x;
	}
	
	/**
	 * Creates input edge connectivity matrix for sparse networks.
	 * Structure: edgesIn[layer][neuron][input_index]
	 * Maps which neurons in previous layer connect to each neuron.
	 * 
	 * @return 3D array with direct references to cell input arrays
	 */
	private int[][][] makeEdgesInMatrix(){
		int[][][] x=new int[dims.length][][]; //[layer][neuron][input_id]
		for(int layer=1; layer<x.length; layer++){ //Skip input layer
			Cell[] currentLayer=net[layer];
			int[][] y=x[layer]=new int[currentLayer.length][];
			for(int i=0; i<y.length; i++){
				y[i]=currentLayer[i].inputs; //Sparse connectivity indices
			}
		}
		return x;
	}
	
	/**
	 * Creates output weight matrix structure for backpropagation.
	 * Allocates memory for transpose weight matrices used during
	 * gradient computation in the backward pass. Size depends on
	 * network density (full matrices for dense, sparse for sparse).
	 * @return Output weight matrix for gradient propagation
	 */
	private float[][][] makeWeightsOutMatrix(){
		float[][][] x=new float[dims.length][][]; //[layer][neuron][output_weight]
		for(int layer=0; layer<x.length-1; layer++){ //All except final layer
			Cell[] current=net[layer];
			Cell[] next=net[layer+1];
			float[][] y=x[layer]=new float[current.length][];
			if(dense){
				for(int i=0; i<y.length; i++){
					y[i]=new float[next.length]; //Full connectivity
				}
			}else{
				for(int i=0; i<y.length; i++){
					assert(current[i].outputs!=null) : layer+", "+i+", "+current[i].id();
					y[i]=new float[current[i].outputs.length]; //Sparse connectivity
				}
			}
		}
		return x;
	}
	
	/**
	 * Creates output edge connectivity matrix for sparse networks.
	 * Structure: edgesOut[layer][neuron][output_index]
	 * Maps which neurons in next layer each neuron connects to.
	 * 
	 * @return 3D array with direct references to cell output arrays
	 */
	private int[][][] makeEdgesOutMatrix(){
		int[][][] x=new int[dims.length][][]; //[layer][neuron][output_id]
		for(int layer=0; layer<x.length-1; layer++){ //All except final layer
			Cell[] currentLayer=net[layer];
			int[][] y=x[layer]=new int[currentLayer.length][];
			for(int i=0; i<y.length; i++){
				y[i]=currentLayer[i].outputs; //Output connectivity indices
			}
		}
		return x;
	}
	
	/**
	 * Initializes network weights and connectivity patterns using random generation.
	 * Creates edge topology based on density parameters, initializes weights with
	 * mixed probability distributions, and optionally randomizes activation functions.
	 * Uses seeded random number generation for reproducible network initialization.
	 */
	public void randomize(){
		randomizeEdgesAndWeights();
		assert((Function.TYPE_RATES_CUM!=null)==(simd.Vector.sum(Function.TYPE_RATES)>0)) : Arrays.toString(Function.TYPE_RATES);
		if(Function.TYPE_RATES_CUM!=null || Cell.randomTypeRate>0){
			Random randy=Shared.threadLocalRandom(seed); //Same RNG for consistency
			if(Function.TYPE_RATES_CUM!=null){
				randomizeActivationA(net, list, randy, Function.TYPE_RATES_CUM); //Weighted selection
			}else{
				randomizeActivationB(net, list, randy, Cell.randomTypeRate); //Uniform random
			}
		}
	}

	/**
	 * Initializes seeded edge topology, weights and training matrices without
	 * consulting activation-selection rates. Existing cell functions are retained;
	 * exporters can assign their explicit functions after this initialization.
	 */
	void randomizeEdgesAndWeights(){
		{
			Random randy=Shared.threadLocalRandom(seed); //Thread-safe RNG
			if(dense){
				makeEdgesDense(net, randy, density, density1, edgeBlockSize); //Full topology
//				check();
			}else{
				makeEdgesSparse(net, randy, density, density1, edgeBlockSize); //Sparse topology
//				check();
			}
			makeWeightMatrices(); //Optimize for training
//			check();
		}
	}
	
	/**
	 * Replaces hidden-row functions using Function's global cumulative rates.
	 * Input and output functions remain unchanged. The supplied cumRate is checked
	 * by assertions, but selection uses Function.TYPE_RATES_CUM.
	 * @param net Network layers
	 * @param list Unused legacy parameter
	 * @param randy Random source
	 * @param cumRate Distribution checked for a final cumulative probability of one
	 */
	static void randomizeActivationA(Cell[][] net, ArrayList<Cell> list, Random randy, float[] cumRate){
		assert(cumRate!=null && cumRate[cumRate.length-1]==1) : Arrays.toString(cumRate);
		
		for(int layerNum=1; layerNum<net.length-1; layerNum++){ //Only middle layers
			Cell[] layer=net[layerNum];
			for(Cell c : layer){
//				c.type=randomType(randy, cumRate);
				c.function=Function.randomFunction(randy); //Weighted random selection
			}
		}
	}
	
	/**
	 * Randomizes activation functions using uniform probability distribution.
	 * Each hidden layer neuron has 'rate' probability of changing its function.
	 * Ensures the new function differs from the current one to guarantee change.
	 * 
	 * @param net Network layer structure
	 * @param list Global cell list (unused but kept for signature compatibility)
	 * @param randy Random number generator (seeded for reproducibility)
	 * @param rate Probability (0.0-1.0) that each neuron changes function
	 */
	static void randomizeActivationB(Cell[][] net, ArrayList<Cell> list, Random randy, float rate){
		assert(rate>0); //Must have positive change probability
//		final int types=Cell.TYPES.length;
		final int types=Tools.min(Cell.MAX_TYPE+1, Function.TYPES.length); //Available function types
//		assert(false) : types;
//		System.err.println("types="+types);
		for(int layerNum=1; layerNum<net.length-1; layerNum++){ //Only middle layers
			Cell[] layer=net[layerNum];
			for(Cell c : layer){
				if(randy.nextFloat()<rate){ //Probabilistic change
//					int t=c.type;
//					while(t==c.type) {t=randy.nextInt(types);}
//					c.type=t;
					Function f=c.function;
					while(f==c.function){f=Function.getFunction(randy.nextInt(types));} //Ensure change
					c.function=f;
				}
			}
		}
	}
	
	/**
	 * Allocates 2D matrix for layer-wise neural network data storage.
	 * Creates one array per layer with size matching neuron count.
	 * Used for both activation values and error gradients.
	 * 
	 * @param dims Array containing neuron count per layer
	 * @return 2D matrix [layer][neuron] initialized to zero
	 */
	private static float[][] makeFloatMatrix(int[] dims){
		//TODO: Note - these can be made 1 longer with a constant of 1 to include bias
		float[][] matrix=new float[dims.length][]; //One array per layer
		for(int i=0; i<dims.length; i++){
			matrix[i]=new float[dims[i]]; //Size matches neuron count
		}
		return matrix;
	}
	
	/**
	 * Creates network topology with properly configured neurons.
	 * Instantiates Cell objects for each layer, sets up global indexing,
	 * and links neurons to shared activation and gradient arrays.
	 * Assigns default activation functions based on layer type.
	 * @param dims Layer dimensions specifying neuron counts
	 * @param list Global cell list for neuron storage
	 * @param values Shared activation value arrays per layer
	 * @param eOverNext Shared error gradient arrays per layer
	 * @param dense Network representation shared by every created cell.
	 * @return 2D network structure [layer][neuron]
	 */
	private static Cell[][] makeNodes(int[] dims, ArrayList<Cell> list, float[][] values, float[][] eOverNext, boolean dense){
		final Cell[][] net=new Cell[dims.length][];
		assert(list.isEmpty()); //Must start with empty list
		list.add(null); //Reserve index 0
//		int prevWidth=-1, width=dims[0], nextWidth;
		int[] layerStart=new int[dims.length]; //Global ID offset per layer
		for(int i=0, sum=1; i<dims.length; i++){
			layerStart[i]=sum; //Cumulative neuron count
			sum+=dims[i];
		}
		for(int layerNum=0; layerNum<dims.length; layerNum++){
			final int prevLayerStart=(layerNum==0 ? -1 : layerStart[layerNum-1]);
			final int nextLayerStart=(layerNum>=dims.length-1 ? -1 : layerStart[layerNum+1]);
			final int width=dims[layerNum];
			final int type=(layerNum<dims.length-1) ? Cell.defaultActivationType : Cell.finalLayerType; //Hidden vs output
			Cell[] layer=net[layerNum]=new Cell[width];
			float[] lvals=values[layerNum]; //Shared activation array
			float[] eons=eOverNext[layerNum]; //Shared gradient array
			assert(lvals.length==width) : layerNum+", "+lvals.length+", "+width;
			for(int i=0; i<width; i++){
				Cell c=new Cell(list.size(), type, i, layerNum, dims.length-1, 
						prevLayerStart, nextLayerStart, width, lvals, eons, dense); //Complete initialization
				layer[i]=c;
				list.add(c); //Add to global list
			}
		}
		return net;
	}
	
	/**
	 * Returns full output-layer density, first-hidden-layer override, or the
	 * configured hidden-layer density.
	 * @param density Default hidden-layer density
	 * @param density1 Positive first-layer override
	 * @param layer Destination layer index
	 * @param layers Total number of layers
	 * @return Selected density
	 */
	private static final float layerDensity(float density, float density1, int layer, int layers){
		return layer>=layers-1 ? 1f : (layer==1 && density1>0) ? density1 : density; //Output always dense
	}
	
	/**
	 * Creates dense network connectivity with probabilistic edge pruning.
	 * Allocates full weight matrices but randomly zeros edges based on density.
	 * Output layer remains fully connected regardless of density parameters.
	 * Uses structured sparsity via edgeBlockSize for memory locality.
	 * 
	 * @param net Network layer structure to initialize
	 * @param randy Random number generator for edge selection
	 * @param density Base connection probability for hidden layers
	 * @param density1 Special density for first hidden layer
	 * @param edgeBlockSize Block size for structured connectivity patterns
	 * @return Total number of non-zero edges created
	 */
	private static long makeEdgesDense(Cell[][] net, Random randy, 
			float density, float density1, int edgeBlockSize){
		long numEdges=0;
		for(int layerNum=1; layerNum<net.length; layerNum++){
			final float layerDensity=layerDensity(density, density1, layerNum, net.length);
			Cell[] layer=net[layerNum], prev=net[layerNum-1];
			final boolean finalLayer=(layerNum==net.length-1);
//			final int minLen=Tools.mid(1, 5, prev.length/3);
			for(Cell c : layer){
				assert(c.weights==null); //Ensure uninitialized
				c.weights=new float[prev.length]; //Full connectivity matrix
				c.deltas=new float[prev.length]; //Gradient accumulation
				c.setBias(randomBias(randy, 0.8f), true); //TODO: 0.8f should be a parameter
				final float[] weights=c.weights;
//				int nonzero=0;
//				for(int attempt=0; attempt<10 && nonzero<minLen; attempt++) {
//					nonzero=0;
//					for(int i=0; i<weights.length; i++) {
//						float w=randomWeight(randy, 0.5f);
//						w=(finalLayer || randy.nextFloat()<=density ? w : 0);
//						weights[i]=w;
//						numEdges+=(w==0 ? 0 : 1);
//						nonzero+=(w==0 ? 0 : 1);
//					}
//				}
				if(finalLayer){ //Output layer always fully connected
					for(int i=0; i<weights.length; i++){
						weights[i]=randomWeight(randy);
						numEdges++;
					}
				}else{ //Hidden layer uses density pruning
					BitSet bs=pickEdges(weights.length, edgeBlockSize, layerDensity, randy); //Structured sparsity
//					System.err.println(bs);
					for(int i=bs.nextSetBit(0); i>=0; i=bs.nextSetBit(i+1)){
						weights[i]=randomWeight(randy); //Initialize selected edges
						numEdges++;
					}
				}
//				assert(false) : Arrays.toString(c.weights);
			}
		}
		return numEdges;
	}
	
	/**
	 * Initializes indexed incoming edges, weights and deltas, then builds outgoing
	 * connectivity with makeOutputSets(). Hidden layers select blocks by density;
	 * the final layer receives every preceding input.
	 * @param net Network layers with uninitialized weights
	 * @param randy Random source
	 * @param density Hidden-layer connection density
	 * @param density1 Positive first-layer override
	 * @param edgeBlockSize Adjacent input block size
	 * @return Number of selected connections
	 */
	private static long makeEdgesSparse(Cell[][] net, Random randy, 
			float density, float density1, int edgeBlockSize){
		long numEdges=0;
		for(int layerNum=1; layerNum<net.length; layerNum++){
			final float layerDensity=layerDensity(density, density1, layerNum, net.length);
			Cell[] layer=net[layerNum], prev=net[layerNum-1];
			final boolean finalLayer=(layerNum==net.length-1);
//			final int minLen=Tools.mid(1, 5, prev.length/3);
			for(Cell c : layer){
				assert(c.weights==null); //Ensure uninitialized
				c.setBias(randomBias(randy, 0.8f), true); //TODO: 0.8f should be a parameter
				if(finalLayer){ //Output layer fully connected
					c.inputs=new int[prev.length]; //All previous neurons
					for(int i=0; i<c.inputs.length; i++){c.inputs[i]=i;} //Sequential indices
				}else{ //Hidden layer uses sparse connectivity
					BitSet bs=pickEdges(prev.length, edgeBlockSize, layerDensity, randy); //Select edges
//					System.err.println(bs);
					c.inputs=toArray(bs); //Convert to index array
				}
				c.weights=new float[c.inputs.length]; //Only store non-zero weights
				c.deltas=new float[c.inputs.length]; //Matching gradient array
				for(int i=0; i<c.weights.length; i++){
					c.weights[i]=randomWeight(randy); //Initialize all selected edges
				}
				numEdges+=(c.weights.length); //Count actual connections
			}
		}
		makeOutputSets(net); //Build reverse connectivity for backprop
		return numEdges;
	}
	
	/**
	 * Selects network edges using structured sparsity patterns.
	 * First determines target edge count based on density, then uses
	 * block-aligned selection for better memory locality. Ensures minimum
	 * connectivity to prevent disconnected neurons.
	 * 
	 * @param width Number of potential connections (previous layer size)
	 * @param edgeBlockSize Block alignment for structured sparsity
	 * @param density Connection probability (0.0-1.0)
	 * @param randy Random number generator for edge selection
	 * @return BitSet marking selected edge positions
	 */
	private static BitSet pickEdges(int width, int edgeBlockSize, float density, Random randy){
		int toMake=0;
		int min=Tools.mid(1, 5, width/3); //Minimum connectivity guarantee
		for(int i=0; i<width; i++){
			if(randy.nextFloat()<=density){toMake++;} //Probabilistic selection
		}
		toMake=Tools.max(toMake, min); //Enforce minimum
		int mod=toMake%edgeBlockSize;
		if(mod!=0){toMake=Tools.min(width, toMake-mod+edgeBlockSize);} //Block alignment
		BitSet bs=new BitSet(width);
		int range=(width-1)/edgeBlockSize; //Block range
		for(int made=0; made<toMake;){
			final int rand=randy.nextInt(range+1);
			assert(rand>=0 && rand<=range) : rand+", "+range+", "+edgeBlockSize+", "+made+", "+width;
			final int start=rand*edgeBlockSize; //Block start position
			assert(start>=0) : rand+", "+range+", "+edgeBlockSize+", "+made+", "+width+", "+start;
			if(start<width && !bs.get(start)){ //Valid unused block
				for(int i=0; i<edgeBlockSize && i+start<width; i++){
					int loc=i+start;
					assert(loc>=0) : rand+", "+range+", "+edgeBlockSize+", "+made+", "+width+", "+start+", "+loc+", "+i;
					bs.set(loc); //Mark edge as selected
					made++; //Count created edges
				}
			}
		}
//		System.err.println(bs);
		return bs;
	}
	
	/**
	 * Converts BitSet to integer array of set bit positions.
	 * Extracts indices of all set bits in ascending order.
	 * @param bs BitSet to convert
	 * @return Array containing positions of set bits
	 */
	static int[] toArray(BitSet bs){
		int[] array=new int[bs.cardinality()]; //Size equals number of set bits
		for(int i=bs.nextSetBit(0), j=0; i>=0; i=bs.nextSetBit(i+1), j++){
			array[j]=i; //Store bit position
		}
		return array;
	}
	
	/**
	 * Builds reverse connectivity mapping for sparse networks.
	 * Creates output connection lists by inverting input connections.
	 * Essential for backpropagation gradient computation in sparse networks.
	 * @param net Network structure to process
	 */
	public static void makeOutputSets(Cell[][] net){
		final int cells; //Total neuron count
		{
			Cell[] lastLayer=net[net.length-1];
			Cell c=lastLayer[lastLayer.length-1];
			cells=c.id(); //Highest global ID
		}
		IntList[] map=new IntList[cells+1]; //Temporary output lists
		for(int lnum=0; lnum<net.length-1; lnum++){ //All except final layer
			for(Cell c : net[lnum]){
				assert((c.inputs!=null || c.layer==0) && c.outputs==null); //Valid state
				map[c.id()]=new IntList(); //Initialize output list
			}
		}
		for(int lnum=1; lnum<net.length; lnum++){ //All except input layer
			for(Cell c : net[lnum]){
				for(int i : c.inputs){ //Each input connection
					map[i+c.prevLayerStart].add(c.lpos); //Map reverse connection
				}
			}
		}
		for(int lnum=0; lnum<net.length-1; lnum++){ //All except final layer
			for(Cell c : net[lnum]){
				c.outputs=map[c.id()].toArray(); //Convert to final array
//				System.err.println("c"+c.id()+" outputs="+c.outputs.length);
			}
		}
	}
	
	/**
	 * Generates random bias value using mixed probability distributions.
	 * Combines uniform and cubic distributions to create diverse bias initialization.
	 * Ensures non-zero values to avoid degenerate neuron states.
	 * @param randy Random number generator
	 * @param probFlat Probability of uniform distribution (vs cubic)
	 * @return Random bias value
	 */
	private static float randomBias(Random randy, float probFlat){
		float weight=0;
		while(Math.abs(weight)<=Float.MIN_NORMAL){ //Ensure non-zero
			if(randy.nextFloat()<=probFlat){
				weight=(1-2*randy.nextFloat())*.25f; //Uniform distribution
			}else{
				weight=randy.nextFloat()*randy.nextFloat()*randy.nextFloat()*2*(randy.nextBoolean() ? 1 : -1); //Cubic distribution
			}
		}
		return weight;
	}
	
	/**
	 * Generates random weight using three-component probability distribution.
	 * Combines uniform, exponential, and cubic distributions for diverse
	 * weight initialization. Clamps extreme values to prevent training instability.
	 * @param randy Random number generator
	 * @return Random weight value within safe bounds
	 */
	private static float randomWeight(Random randy){
		float weight=0;
		while(Math.abs(weight)<=Float.MIN_NORMAL){ //Ensure non-zero
			final float f=randy.nextFloat();
			if(f<=PROB_FLAT){
				weight=(1-2*randy.nextFloat())*.25f; //Uniform component
			}else if(f<=PROB_FLAT+PROB_EXP){
				weight=(float)(Tools.exponential(randy, EXP_LAMDA)*(randy.nextBoolean() ? 1f : -1f)); //Exponential component
			}else{
				weight=randy.nextFloat()*randy.nextFloat()*randy.nextFloat()*2*(randy.nextBoolean() ? 1f : -1f); //Cubic component
			}
		}
		weight=Tools.mid(-RAND_WEIGHT_CAP, weight, RAND_WEIGHT_CAP); //Clamp extreme values
		return weight;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/
	
	
	/**
	 * Applies simulated annealing to all network weights.
	 * Adds controlled random noise to weights to escape local minima
	 * and improve generalization. Strength controls noise magnitude.
	 * 
	 * @param strength Annealing intensity (higher = more noise)
	 * @param randy Random number generator for noise generation
	 */
	void anneal(float strength, Random randy){
		//assert(check());
		for(Cell c : list){
			if(c!=null){c.anneal(strength, randy);} //Apply to each neuron
		}
		
		//assert(check());
	}
	
	/**
	 * Copies and optionally normalizes input, computes predictions and reporting
	 * errors, then optionally accumulates backpropagation deltas. Dense backpropagation
	 * can also apply the separately enabled normalization policy. The sample result
	 * and error fields are overwritten; its input array is retained unchanged.
	 * @param s Sample containing input, target, weight and mutable result fields
	 * @param backProp Whether to accumulate gradients and apply training-only input noise
	 * @param weightMult Error-weighting factor multiplied by the sample weight
	 */
	public void processSample(Sample s, boolean backProp, float weightMult){
		processSample(s, backProp, weightMult, 0);
	}

	/** Optional bungee strength is owned by the caller, never the Function singleton.
	 * Weighted training callers use applyChanges(samples,alpha,weightMass). */
	public void processSample(Sample s, boolean backProp, float weightMult, final double bungeeLambda){
		//assert(check());
		weightMult*=s.weight; //Apply sample-specific weighting
		
		applyInput(s.in); //Load input values
		if(inputNoise>0 && backProp && noiseRandy!=null){ //Input-noise augmentation (training only): noise*(rand()-rand()) per input dim, after copy, before forward prop
			final float[] v=values[0];
			for(int i=0; i<v.length; i++){v[i]+=inputNoise*(noiseRandy.nextFloat()-noiseRandy.nextFloat());}
		}
		if(dense){
			feedForwardDense(); //Dense forward pass
		}else{
			feedForwardSparse(); //Sparse forward pass
		}

//		s.errorValue=0;
		for(int i=0; i<finalLayer.length; i++){
			s.result[i]=finalLayer[i].value(); //Extract output values
//			s.errorValue+=(s.result[i]-s.goal[i]);
		}
		
		s.calcError(weightMult); //Calculate prediction error
		
		if(!backProp){return;} //Skip training if inference only
		
//		double error=calcError(s.goal);
//		assert(error==s.errorMagnitude) : "\n"+s.result[0]+", "+s.goal[0]+", "+s.errorMagnitude+"\n"
//				+ finalLayer[0].value()+", "+s.goal[0]+", "+error+"\n";
		
//		s.errorMagnitude=(float)error;
//		s.weightedErrorMagnitude=(float)error*Cell.getWeightMultiplier(s.result[0], s.goal[0]);
		
//		errorSum+=s.errorMagnitude;
//		weightedErrorSum+=s.weightedErrorMagnitude;
		if(dense){
			backPropDense(s.goal, weightMult, bungeeLambda); //Dense backpropagation
		}else{
			backPropSparse(s.goal, weightMult, bungeeLambda); //Sparse backpropagation
		}
		//assert(check());
	}
	
	/**
	 * Copies the logical input prefix and applies configured standardization in private
	 * scratch. The assertion checks logical size against the input width.
	 * @param valuesIn Input list whose logical size matches the input layer
	 * @return This network
	 */
	public CellNet applyInput(FloatList valuesIn){
		//assert(check());
		assert(valuesIn.size==dims[0]) : KillSwitch.assertDie(inputMismatch(valuesIn.size));
		Vector.copy(values[0], valuesIn.array); // Copy to input layer
		normalizeInput();
		return this;
	}
	
	/**
	 * Copies input into private scratch and applies configured standardization.
	 * The assertion checks array length against the input width.
	 * @param valuesIn Input array; not modified
	 * @return This network
	 */
	public CellNet applyInput(float[] valuesIn){
		//assert(check());
		assert(valuesIn.length==dims[0]) : KillSwitch.assertDie(inputMismatch(valuesIn.length));
		Vector.copy(values[0], valuesIn); // Copy to input layer
		normalizeInput();
		return this;
	}

	/**
	 * Installs optional input standardization without folding it into weights.
	 * The two float operations preserve the trainer's subtract-then-scale order,
	 * including constant columns whose inverse standard deviation is very large.
	 * Both arrays are copied; two null arrays restore identity preprocessing.
	 * @param mean Per-input float32 means, or null with inverseStd
	 * @param inverseStd Per-input positive finite float32 inverse deviations
	 */
	public void setInputNormalization(float[] mean, float[] inverseStd){
		setInputNormalization(mean, inverseStd, 0);
	}

	/** Installs explicit preprocessing after layer functions are populated; zero disables clipping. */
	public void setInputNormalization(float[] mean, float[] inverseStd, final float clip){
		assert(dims!=null && dims.length>=2) : "Input normalization requires the constructed input width";
		if(!Float.isFinite(clip) || clip<0){throw new IllegalArgumentException("Input clip must be finite and nonnegative");}
		if(clip>0){validateInputClip();}
		if(mean==null && inverseStd==null){
			if(clip>0){throw new IllegalArgumentException("Input clipping requires explicit means and inverse deviations");}
			inputMean=null; inputInverseStd=null; inputClip=0; return;
		}
		if(mean==null || inverseStd==null || mean.length!=dims[0] || inverseStd.length!=dims[0]){
			throw new IllegalArgumentException("Input normalization requires two arrays of width "+dims[0]);
		}
		for(int i=0; i<mean.length; i++){
			if(!Float.isFinite(mean[i]) || !Float.isFinite(inverseStd[i]) || inverseStd[i]<=0){
				throw new IllegalArgumentException("Nonfinite mean or nonpositive inverse deviation at input "+i);
			}
		}
		inputMean=mean.clone(); inputInverseStd=inverseStd.clone(); inputClip=clip==0 ? 0 : clip;
		if(clip>0){setTag("normalization", "explicit-input");}
	}

	/** Clipping is explicit preprocessing, also shared by standard-activation comparisons. */
	private void validateInputClip(){
		if(layers<3 || net[1].length==0){throw new IllegalArgumentException("Input clipping requires a hidden layer");}
		for(Cell cell:net[1]){
			final int type=cell.function.type();
			if(type!=Function.TANH && type!=Function.SIG && type!=Function.BTANH && type!=Function.BSIG &&
				type!=Function.SWISH && !(type>=Function.RELU && type<=Function.SOFTPLUS)){
				throw new IllegalArgumentException("Input clipping is unsupported for activation "+cell.function.name());
			}
		}
	}

	/** Per-network normalized-input bound; positive zero means legacy unclipped arithmetic. */
	public float inputClip(){return inputClip;}

	/** True only when an actual validated preprocessing pair is installed. */
	public boolean hasInputNormalization(){return inputMean!=null;}

	/** Returns a defensive copy of explicit input means, or null for identity preprocessing. */
	public float[] inputMeanCopy(){return inputMean==null ? null : inputMean.clone();}

	/** Returns a defensive copy of explicit inverse standard deviations, or null for identity preprocessing. */
	public float[] inputInverseStdCopy(){return inputInverseStd==null ? null : inputInverseStd.clone();}

	/** Standardizes private input scratch in place; never changes the caller's row. */
	private void normalizeInput(){
		if(inputMean==null){return;}
		final float[] input=values[0];
		assert(input.length==inputMean.length && input.length==inputInverseStd.length) :
			"Serialized normalization must match the input scratch copied by applyInput";
		for(int i=0; i<input.length; i++){
			input[i]-=inputMean[i];
			input[i]*=inputInverseStd[i];
		}
		if(inputClip>0){
			for(int i=0; i<input.length; i++){
				final float value=input[i];
				if(!Float.isFinite(value)){throw new IllegalArgumentException("Nonfinite normalized input before clipping at "+i);}
				input[i]=value>inputClip ? inputClip : value< -inputClip ? -inputClip : value;
			}
		}
	}

	/**
	 * Explains an input-width mismatch, then halts the VM via KillSwitch.assertDie at the call site.
	 *
	 * applyInput is called from SEVEN packages -- ml (Trainer via processSample, Calibrate,
	 * RegressionTrainer, NetFilter, ScoreSequence, SequenceToVector), bin/Oracle, clade/CladeConfidence,
	 * jgi/BBMerge, and var2 (Var, GradeVCF) -- several of them multithreaded, so this halt is deliberately
	 * process-wide rather than trainer-specific.
	 *
	 * Halting is the correct response everywhere it is reached: values[0] is allocated as
	 * new float[dims[0]] at construction, so a width mismatch cannot be absorbed, and a net fed the wrong
	 * feature layout returns confident nonsense rather than degraded output -- the one failure BBTools
	 * does not tolerate. In ml.Trainer specifically a plain AssertionError is also unrecoverable in a
	 * second way: it kills only the worker and leaves the consumer parked in Trainer.fetchFromQueue
	 * forever, observed as a job RUNNING at ~0.6% CPU indefinitely, holding a cluster node until someone
	 * notices. Under -da the assertion is skipped entirely and this method never runs, so behavior for
	 * anyone running without assertions is unchanged; under -ea the message costs nothing on the happy
	 * path, being built only once the assertion has already failed.
	 *
	 * The usual cause is a data file whose column count disagrees with the network: an unheadered vector
	 * file infers its width from the column count, so a weight column read as an input widens every row
	 * by one and lands here.
	 * @param given Number of input values supplied
	 * @return Diagnostic string; the caller passes it to KillSwitch.assertDie on assertion failure
	 */
	private String inputMismatch(int given){
		return "Network input width mismatch: got "+given+" values, but this network takes "+dims[0]
			+" (dims="+Arrays.toString(dims)+").\n"
			+"If the data file has no '#dims' header its width is inferred from the column count, so a "
			//'given' is the INPUT count, not the column count: on the unweighted inference path
			//DataLoader sets numInputs=terms-1, so the row has given+1 columns.  Quoting 'given' here
			//would understate it by one and send the reader looking for a different file.
			+"weight column is counted as an input.  Add a header, e.g. '#dims "+(given-1)+" 1 1' for "
			+(given+1)+" columns with one weight, or state it with vectorutils.sh dims=.";
	}
	
	/**
	 * Dispatches using this network's fixed dense/sparse representation.
	 * All output activations are updated; the return value is the first output.
	 * @return First output activation
	 */
	public float feedForward(){
		return (dense ? feedForwardDense() : feedForwardSparse()); // Delegate to appropriate implementation
	}
	
	/**
	 * Computes all output activations using indexed sparse rows.
	 * Requires initialized sparse weights and input indices.
	 * @return First output activation
	 */
	public float feedForwardSparse(){
		//assert(check());
		for(int lnum=1; lnum<layers; lnum++){ // Process each layer
			final float[] valuesIn=values[lnum-1]; // Previous layer outputs
			Cell[] layer=net[lnum]; // Current layer cells
			for(int cnum=0; cnum<layer.length; cnum++){
				Cell c=layer[cnum];
				//				//assert(c.check());
				c.summateSparse(valuesIn, edgeBlockSize); // Sparse summation
				//				//assert(c.check());
			}
		}
		return finalLayer[0].value(); // Return final output
	}
	
	/**
	 * Computes all output activations using dense rows. SPECIAL_FMA selects the
	 * batched kernel; its simdFF argument controls per-network SIMD eligibility.
	 * @return First output activation
	 */
	public float feedForwardDense(){
		//assert(check());
		for(int lnum=1; lnum<layers; lnum++){ // Process each layer
			final float[] valuesIn=values[lnum-1]; // Previous layer outputs
			Cell[] layer=net[lnum]; // Current layer cells
			if(SPECIAL_FMA){ // Use fused multiply-add optimization
				Vector.feedForwardDense(layer, valuesIn, simdFF); //Per-job SIMD-FF flag (worker-set; false for inference)
			}else{
				for(int cnum=0; cnum<layer.length; cnum++){
					Cell c=layer[cnum];
					//				//assert(c.check());
					c.summateDense(valuesIn); // Standard dense summation
					//				//assert(c.check());
				}
			}
		}
		return finalLayer[0].value(); // Return final output
	}
	
	/**
	 * Accumulates output and hidden-row deltas using sparse connectivity.
	 * Requires current activations and transposed outgoing weights. Output rows use
	 * indexed or positional source access according to their cached topology.
	 * @param truth Target values in output order
	 * @param weightMult Configured error-weighting factor
	 */
	public void backPropSparse(float[] truth, float weightMult){
		backPropSparse(truth, weightMult, 0);
	}

	/** Explicit bungee backward pass; caller later divides by its row-weight mass. */
	public void backPropSparse(float[] truth, float weightMult, final double bungeeLambda){
		final double restoringScale=restoringScale(bungeeLambda, weightMult);
		//assert(check());
		{ //Output layer processing
			final float[] valuesIn=values[values.length-2]; //Previous layer activations
			for(int i=0; i<finalLayer.length; i++){
				final Cell c=finalLayer[i];
				if(c.needsIndexedOutputGradient()){
					c.updateEdgesFinalLayerSparse(truth[i], valuesIn, weightMult);
				}else{
					c.updateEdgesFinalLayerDense(truth[i], valuesIn, weightMult);
				}
			}
		}
		
		for(int lnum=layers-2; lnum>0; lnum--){ //Hidden layers (backwards)
			final float[] valuesIn=values[lnum-1]; //Input activations
			final float[] eOverNetNext=eOverNet[lnum+1]; //Next layer gradients
			Cell[] layer=net[lnum];
			float[][] weightsOutLnum=weightsOut[lnum]; //Forward weights for gradient propagation
			
			for(int i=0; i<layer.length; i++){
				Cell c=layer[i];
				//assert(c.check());
				c.updateEdgesHiddenLayerSparse(valuesIn, eOverNetNext, weightsOutLnum[i], edgeBlockSize, restoringScale); //Hidden layer gradients
				//assert(c.check());
			}
		}
		//assert(check());
	}
	
	/**
	 * Accumulates output and hidden-row deltas using current activations and
	 * transposed outgoing weights. The optional normalization policy directly changes
	 * biases or weights, then decays its shared normalization factor per call.
	 * @param truth Target values in output order
	 * @param weightMult Configured error-weighting factor
	 */
	public void backPropDense(float[] truth, float weightMult){
		backPropDense(truth, weightMult, 0);
	}

	/** Dense equivalent; SPECIAL_FMA supplies only the upstream task/descendant gradient. */
	public void backPropDense(float[] truth, float weightMult, final double bungeeLambda){
		final double restoringScale=restoringScale(bungeeLambda, weightMult);
		//assert(check());
		{ //Output layer processing
			final float[] valuesIn=values[values.length-2]; //Previous layer activations
			for(int i=0; i<finalLayer.length; i++){
				final Cell c=finalLayer[i];
				//assert(c.check());
				c.updateEdgesFinalLayerDense(truth[i], valuesIn, weightMult); //Output layer gradients
				//assert(c.check());
			}
		}
		
		for(int lnum=layers-2; lnum>0; lnum--){ //Hidden layers (backwards)
			final float[] valuesIn=values[lnum-1]; //Input activations
			final float[] eOverNetNext=eOverNet[lnum+1]; //Next layer gradients
			Cell[] layer=net[lnum];
			float[][] weightsOutLnum=weightsOut[lnum]; //Forward weights for gradient propagation
			
			if(SPECIAL_FMA){Vector.backPropFma(layer, eOverNetNext, weightsOutLnum);} //Vectorized optimization
			for(int i=0; i<layer.length; i++){
				Cell c=layer[i];
				//assert(c.check());
				c.updateEdgesHiddenLayerDense(valuesIn, eOverNetNext, weightsOutLnum[i], restoringScale); //Hidden layer gradients
				//assert(c.check());
			}
		}
		//assert(check());
		if(normalization_factor>0.0001f){ //Apply normalization if enabled
			if(NORMALIZE_BIAS){normalizeBiasDense();} //Standardize bias values
			if(NORMALIZE_WEIGHTS){normalizeWeightsDense();} //Standardize weight values
			normalization_factor*=normalization_shrink_rate; //Decay normalization strength
		}
	}
	
	/** Derives one scale across the actual current hidden map, not per layer.
	 * Positive-force training counts without allocation so public function-map
	 * mutation cannot leave a stale cached denominator. The legacy path skips it. */
	private double restoringScale(final double lambda, final float rowWeight){
		if(!Double.isFinite(lambda) || lambda<0){throw new IllegalArgumentException("Bungee strength must be finite and nonnegative");}
		if(lambda==0){return 0;}
		if(!Float.isFinite(rowWeight) || rowWeight<0){throw new IllegalArgumentException("Restoring force requires a finite nonnegative row weight");}
		long count=0;
		for(int l=1; l<layers-1; l++){
			for(Cell cell : net[l]){
				final int type=cell.function.type();
				if(type==Function.BSIG || type==Function.BTANH){count++;}
			}
		}
		if(count==0){throw new IllegalArgumentException("Positive bungee strength requires bungee hidden neurons");}
		final double scale=(lambda/count)*rowWeight;
		if(!Double.isFinite(scale)){throw new IllegalArgumentException("Bungee strength and row weight overflowed the restoring scale");}
		assert(count<list.size()) : "The hidden bungee count must fit CellNet's complete input/hidden/output cell list";
		return scale;
	}

	/**
	 * Normalizes bias values across hidden layers using z-score standardization.
	 * Computes mean and standard deviation for each layer, then applies
	 * weighted normalization to prevent extreme bias values that can
	 * destabilize training. Uses gradual adjustment to maintain stability.
	 */
	public void normalizeBiasDense(){
		FloatList list=new FloatList(); //Temporary storage for statistics
		for(int lnum=layers-2; lnum>0; lnum--){ //Hidden layers only
			list.clear();
			Cell[] layer=net[lnum];
			for(int i=0; i<layer.length; i++){
				Cell c=layer[i];
				list.add(c.bias); //Collect all bias values
			}
			float mean=(float)list.mean(); //Layer bias mean
			float stdev=list.stdev(); //Layer bias standard deviation
			if(stdev<0.001f){stdev=0.001f;} //Avoid division by zero
			float invStdev=1f/stdev; //Normalization factor
			for(int i=0; i<layer.length; i++){
				Cell c=layer[i];
				float f=c.bias;
				float target=(f-mean)*invStdev; //Z-score normalization
				f=(1f-normalization_factor)*f+normalization_factor*target; //Weighted update
				c.bias=f; //Apply normalized bias
			}
		}
	}
	
	/**
	 * Normalizes all network weights using layer-wise standardization.
	 * Applies z-score normalization to prevent gradient explosion and
	 * improve training convergence. Updates weight matrices and rebuilds
	 * transpose matrices for backpropagation consistency.
	 */
	public void normalizeWeightsDense(){
		FloatList list=new FloatList(); //Reusable statistics collector
		for(int layer=0; layer<weightsIn.length-1; layer++){
			float[][] weightsInL=weightsIn[layer+1]; //Current layer weights
			normalizeDense(weightsInL, list); //Apply normalization
		}
		transposeDense(); //Rebuild transpose matrices
	}
	
	/**
	 * Normalizes weight matrix using z-score standardization on non-zero values.
	 * Computes statistics over all non-zero weights to preserve sparsity,
	 * then applies weighted normalization to prevent extreme values.
	 * Ensures minimum weight magnitude to avoid underflow issues.
	 * 
	 * @param weights 2D weight matrix to normalize
	 * @param list Reusable FloatList for statistics computation
	 */
	public void normalizeDense(float[][] weights, FloatList list){
		if(weights==null){return;} //Skip null matrices
		list.clear();
		for(float[] array : weights){
			for(float f : array){
				if(f!=0){ //Only collect non-zero weights
					list.add(f);
				}
			}
		}
		float mean=(float)list.mean(); //Weight mean
		float stdev=list.stdev(); //Weight standard deviation
		if(stdev<0.001f){stdev=0.001f;} //Avoid division by zero
		float invStdev=1f/stdev; //Normalization factor
		for(float[] array : weights){
			for(int i=0; i<array.length; i++){
				float f=array[i];
				if(f!=0){ //Only normalize non-zero weights
					float target=(f-mean)*invStdev; //Z-score normalization
					f=(1f-normalization_factor)*f+normalization_factor*target; //Weighted update
					array[i]=(Math.abs(f)<1e-12f) ? 1e-12f : f; //Prevent underflow
				}
			}
		}
	}
	
	/**
	 * Updates transpose weight matrices for backpropagation.
	 * Synchronizes weightsOut matrices with current weightsIn values
	 * to ensure gradient computation uses latest weights. Required
	 * after weight updates or normalization.
	 */
	public void transpose(){
		if(dense){transposeDense();} //Dense matrix transpose
		else{transposeSparse();} //Sparse matrix transpose
	}
	
	/**
	 * Transposes dense weight matrices for backward pass computation.
	 * Copies weights from input-oriented (weightsIn) to output-oriented
	 * (weightsOut) format needed for gradient propagation. Uses direct
	 * matrix indexing for full connectivity.
	 */
	void transposeDense(){
		for(int layer=0; layer<weightsIn.length-1; layer++){
			float[][] weightsInL=weightsIn[layer+1], weightsOutL=weightsOut[layer]; //Source and destination matrices
			for(int lnum=0; lnum<weightsOutL.length; lnum++){
				float[] weightsOutC=weightsOutL[lnum]; //Output neuron's weights
				for(int lnumOut=0; lnumOut<weightsInL.length; lnumOut++){
					weightsOutC[lnumOut]=weightsInL[lnumOut][lnum]; //Transpose weight value
				}
			}
		}
	}
	
	/**
	 * Transposes sparse weight matrices using connectivity mapping.
	 * Uses edge connectivity information to map weights from input-oriented
	 * to output-oriented format. Requires careful indexing due to sparse
	 * structure. Uses transposeCounter to track mapping progress.
	 */
	void transposeSparse(){
		Arrays.fill(transposeCounter, 0); //Reset mapping counters
		for(int layer=0; layer<weightsIn.length-1; layer++){
			float[][] weightsInL=weightsIn[layer+1], weightsOutL=weightsOut[layer]; //Source and destination
			int[][] edgesOutL=edgesOut[layer]; //Output connectivity map
			for(int lnum=0; lnum<weightsOutL.length; lnum++){
				float[] weightsOutC=weightsOutL[lnum]; //Output neuron's weights
				int[] outputs=edgesOutL[lnum]; //Connected output neurons
				assert(outputs.length==weightsOutC.length); //Consistency check
				for(int i=0; i<outputs.length; i++){
					int lnumOut=outputs[i]; //Output neuron local position
					int cidOut=lnumOut+layerStart[layer+1]; //Output neuron global ID
//					assert(false) : Arrays.toString(layerStart)+", "+layer+", "+lnumOut+", "+cidOut;
					int inputNum=transposeCounter[cidOut]; //Input index for this connection
					transposeCounter[cidOut]++; //Advance counter
					weightsOutC[i]=weightsInL[lnumOut][inputNum]; //Copy weight value
				}
			}
		}
		for(Cell c : list){ //Verify transpose correctness
			assert(c==null || c.inputs==null || transposeCounter[c.id()]==c.inputs.length);
		}
	}
	
	/**
	 * Applies and clears accumulated cell deltas using alpha divided by samples,
	 * then advances epochsTrained and samplesTrained. Does not refresh outgoing
	 * transpose weights; training callers must do so before the next backward pass.
	 * @param samples Positive sample count used to average deltas
	 * @param alpha Learning rate
	 */
	public void applyChanges(int samples, float alpha){
		//assert(check());
		float invSamples=1f/samples; // Average gradients over batch
		assert(invSamples<=1) : samples+", "+invSamples;
		applyChangesAveraged(samples, alpha, invSamples);
	}

	/** Weighted counterpart: samples tracks actual rows, weightMass normalizes
	 * both task and restoring gradients. Existing unweighted callers are unchanged. */
	public void applyChanges(final int samples, final float alpha, final double weightMass){
		if(samples<1 || !Double.isFinite(weightMass) || weightMass<=0){
			throw new IllegalArgumentException("Weighted update requires positive row count and finite positive weight mass");
		}
		final float inverse=(float)(1.0/weightMass);
		if(!Float.isFinite(inverse) || inverse<=0){throw new IllegalArgumentException("Weight mass cannot be represented by the FP32 update scale");}
		applyChangesAveraged(samples, alpha, inverse);
	}

	private void applyChangesAveraged(final int samples, final float alpha, final float inverse){
		assert(samples>0 && Float.isFinite(inverse) && inverse>0) : "Accumulated cell deltas require a valid batch-normalization scale";
		for(Cell c : list){
			if(c!=null){
				c.applyUpdates(inverse, alpha); // Update weights and biases
			}
		}
		//assert(check());
		epochsTrained++; // Track training progress
		samplesTrained+=samples;
	}
	
	/**
	 * Get output value from a specific neuron in the final layer.
	 * 
	 * @param outnum Index of output neuron (0-based)
	 * @return Activation value of the specified output neuron
	 */
	public float getOutput(int outnum){
		return net[layers-1][outnum].value(); // Access final layer directly
	}
	
	/**
	 * Copies current final-layer activations into a new array.
	 * @return Independent array in output-neuron order
	 */
	public float[] getOutput(){
		Cell[] outLayer=net[layers-1]; // Final layer reference
		float[] out=new float[outLayer.length];
		for(int i=0; i<outLayer.length; i++){
			out[i]=outLayer[i].value(); // Copy each output value
		}
		return out;
	}
	
	/**
	 * Sums half squared error across output neurons using their current activations.
	 * @param truth Target values in output order
	 * @return Sum of 0.5*(target-output)^2
	 * @deprecated Use Sample.calcError() for sample reporting and configured weighting
	 */
	@Deprecated
	public double calcError(float[] truth){
		double error=0;
		for(int i=0; i<finalLayer.length; i++){
			Cell c=finalLayer[i];
			float t=truth[i]; //Target value
			float e=c.calcError(t); //Cell-specific error
			error+=e; //Accumulate total error
		}
		return error;
	}

	
	/*--------------------------------------------------------------*/
	/*----------------            X            ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Generates detailed string representation of network structure.
	 * Shows layer-by-layer breakdown with neuron details for debugging.
	 * Includes activation values, weights, and connectivity information.
	 * 
	 * @return Multi-line string describing entire network state
	 */
	public String toString(){
		StringBuilder sb=new StringBuilder();
		for(int layernum=0; layernum<layers; layernum++){
			Cell[] layer=net[layernum];
			sb.append("\n* Layer "+layernum+", nodes="+layer.length+" *"); //Layer header
			for(Cell c : layer){
				sb.append("\n"+c.toString()); //Individual neuron details
			}
		}
		return sb.toString();
	}
	
	/**
	 * Generates network metadata header for serialization.
	 * Creates structured header with network parameters, training statistics,
	 * and performance metrics. Used for network file format output.
	 * 
	 * @return ByteBuilder containing formatted network header
	 */
	public ByteBuilder header(){
		return header(false);
	}

	/** Node rows are explicit sparse records; legacy callers retain their selected layout. */
	private ByteBuilder header(final boolean nodeRows){
		if(inputClip>0){validateInputClip();}
		if(weightBits<32 && !codingA48Out){throw new IllegalStateException("Reduced-precision edge output requires A48 coding");}
		if(nodeRows && (OUT_DENSE || OUT_HEX || !CONCISE || !codingA48Out)){
			throw new IllegalStateException("Node rows require concise A48 sparse output without dense/hex overrides");
		}
		final boolean outputDense=!nodeRows && (OUT_DENSE || (dense && !OUT_SPARSE));
		if(OUT_DELTA_A48 && !outputDense && OUT_HEX){
			throw new IllegalStateException("Sparse delta-A48 input encoding is mutually exclusive with H-line bitset encoding");
		}
		ByteBuilder bb=new ByteBuilder();
		bb.append("##bbnet").nl(); //File format identifier
		bb.append("#version ").append(version).nl();
		bb.append("##java ").append(System.getProperty("java.version")).nl(); //Numeric-regime provenance (WRITE-time: == training regime for a net trained+saved in one run; re-saving an OLD net stamps the CURRENT regime, not its original)
		bb.append("##simd ").append(Shared.SIMD).nl();
		bb.append("##simd_ff ").append(Shared.SIMD && Shared.SIMD_FEED_FORWARD).nl();
		bb.append("##simd_bp ").append(Shared.SIMD && Shared.SIMD_BACKPROP).nl();
		if(CONCISE){bb.append("#concise").nl();} //Format options
		bb.append(outputDense ? "#dense" : "#sparse").nl();
		if(nodeRows){bb.append("#noderows biasfirst").nl();}
		bb.append("#density ").append(density, 8, true).nl(); //Network parameters
		if(density1>0 && density1!=density){bb.append("#density1 ").append(density1, 8, true).nl();}
		bb.append("#blocksize ").append(edgeBlockSize).nl();
		bb.append("#seed ").append(seed).nl();
//		if(annealSeed!=seed) {bb.append("#annealseed ").append(annealSeed).nl();}
		bb.append("#layers ").append(layers).nl();
		if(epochsTrained>0){bb.append("#epochs ").append(epochsTrained).nl();} //Training history
		if(samplesTrained>0){bb.append("#samples ").append(samplesTrained).nl();}
		
		bb.append("#dims"); //Network architecture
		for(int d : dims){bb.space().append(d);}
		bb.nl();
		if(inputMean!=null){
			// Critical headers: older readers reject these under BBTools' required -ea.
			// A48 preserves exact float32 bits without exponent parsing or field Strings.
			bb.append("#inputmean_a48");
			for(float value : inputMean){bb.space().appendFloatA48(value);}
			if(inputClip>0){
				bb.nl().append("#inputinversestd_clipped_a48").space().appendFloatA48(inputClip);
			}else{bb.nl().append("#inputinversestd_a48");}
			for(float value : inputInverseStd){bb.space().appendFloatA48(value);}
			bb.nl();
			// Older explicit-input readers must reject a missing inverse header even under -da.
			if(inputClip>0){bb.append("##normalization explicit-input").nl();}
		}
		for(String s : commands){bb.append(s).nl();} //Creation commands
		if(lastStats!=null){bb.append("##stats ").append(lastStats).nl();}
		bb.append("##fpr ").append(fpRate, 6).nl(); //Performance metrics
		bb.append("##fnr ").append(fnRate, 6).nl();
		bb.append("##err ").append(errorRate, 6).nl();
		bb.append("##wer ").append(weightedErrorRate, 6).nl();
		bb.append("##ctf ").append(cutoff, 6).nl();
		canonicalizeTags();
		for(Map.Entry<String,String> e : tags.entrySet()){ //Custom tags; one canonical value with the latest requested spelling
			final String canonical=e.getKey();
			if(inputClip>0 && canonical.equals("normalization")){continue;}
			// Quantizer provenance describes this write, not a previously read file.
			if(canonical.equals("weight_rounding")){continue;}
			final String name=tagNames.get(canonical);
			bb.append("##").append(name==null ? canonical : name).space().append(e.getValue()).nl();
		}
		if(OUT_DELTA_A48 && !outputDense){bb.append("#indexencoding deltaa48").nl();}
		bb.append(codingA48Out ? "#coding A48" : "#coding decimal").nl();
		if(weightBits==18){bb.append("##weight_rounding nearest_even").nl();}
		if(weightBits<32){bb.append("#weightbits ").append(weightBits).nl();}
		return bb;
	}

	/** Sets edge serialization precision only; changing this does not mutate the in-memory weights. */
	public void setWeightBits(final int bits){
		if(bits!=18 && bits!=24 && bits!=32){throw new IllegalArgumentException("Edge weight precision must be18,24 or32 bits");}
		weightBits=bits;
	}

	/** Returns the edge encoding precision retained from a critical header or explicit output choice. */
	public int weightBits(){return weightBits;}

	/** Returns true when dense zero weights encode absent edges rather than legacy active zero edges. */
	public boolean zeroAbsent(){return zeroAbsent;}

	/** Sets the dense zero-mask contract for serialization and structural edge accounting. */
	public void setZeroAbsent(final boolean zeroAbsent_){zeroAbsent=zeroAbsent_;}

	/** Writes one edge: nearest-even18-bit rounding or the historical24-bit truncation. */
	private void appendWeight(final ByteBuilder bb, final float weight){
		bb.space();
		if(weightBits<32){
			if(!Float.isFinite(weight)){throw new IllegalArgumentException("Cannot encode a nonfinite reduced-precision edge weight");}
			bb.appendA48(reducedA48Bits(weight));
		}else if(codingA48Out){bb.appendFloatA48(weight);}
		else{bb.append(decimalEdgeWeight(weight), 6, true);}
	}

	/** Returns reduced A48 edge bits. New18-bit writes round to nearest, ties even;
	 * nonzero underflows still retain the least same-sign live edge. The reader
	 * and existing files are unchanged;24-bit output retains its old truncation. */
	private int reducedA48Bits(final float weight){
		final int raw=Float.floatToRawIntBits(weight);
		int bits=raw>>>(32-weightBits);
		if(weightBits==18){
			// One less than half a discarded unit plus the retained low bit gives
			// nearest-even rounding, including mantissa carry into the exponent.
			bits=(raw+0x1fff+((raw>>>14)&1))>>>14;
			if((bits&0x1ffff)>=0x1fe00){
				throw new IllegalArgumentException("18-bit rounding overflows a finite edge weight: "+weight);
			}
		}
		final int signless=bits&((1<<(weightBits-1))-1);
		if(weight!=0 && signless==0){bits=(bits&(1<<(weightBits-1)))|1;}
		assert(weight==0 || (bits&((1<<(weightBits-1))-1))!=0) :
			"Reduced edge export must not erase a live edge under zero=absent: weight="+weight+" precision="+weightBits;
		return bits;
	}

	/** Returns a decimal edge that will not round a nonzero stored edge to textual zero. */
	private static float decimalEdgeWeight(final float weight){
		final float encoded=weight!=0 && Math.abs((double)weight)<DECIMAL_WEIGHT_HALF_QUANTUM ?
			(weight<0 ? -DECIMAL_WEIGHT_QUANTUM : DECIMAL_WEIGHT_QUANTUM) : weight;
		assert(!Float.isFinite(weight) || weight==0 || Math.abs((double)encoded)>=DECIMAL_WEIGHT_HALF_QUANTUM) :
			"Six-decimal export must keep finite live edges above its zero-rounding interval: weight="+weight;
		return encoded;
	}

	/** Counts live edges in the serialized representation selected by dense/OUT_DENSE/OUT_SPARSE. */
	private long outputLiveEdges(final boolean outputDense, final boolean outputZeroAbsent){
		long sum=0;
		for(int layer=1; layer<net.length; layer++){
			for(Cell c : net[layer]){
				if(c.inputs==null){
					sum+=zeroAbsent ? countNonzero(c.weights) : c.weights.length;
				}else if(outputDense){
					sum+=outputZeroAbsent ? countNonzero(c.weights) : dims[layer-1];
				}else{
					sum+=c.inputs.length;
				}
			}
		}
		return sum;
	}

	/** Returns true if sparse-to-dense output must encode absent sparse inputs as zeroes. */
	private boolean hasAbsentSparseInputs(){
		for(int layer=1; layer<net.length; layer++){
			for(Cell c : net[layer]){
				if(c.inputs.length<dims[layer-1]){return true;}
			}
		}
		return false;
	}

	/** Returns true if a sparse row has an explicit active zero. */
	private static boolean hasExplicitSparseZeros(final Cell c){
		for(float w : c.weights){
			if(w==0){return true;}
		}
		return false;
	}

	/** Counts nonzero weights. */
	private static int countNonzero(final float[] weights){
		int sum=0;
		for(float w : weights){sum+=(w==0 ? 0 : 1);}
		return sum;
	}

	/** Appends delta-A48 sparse edge input IDs; rows must be strictly ascending by construction. */
	private static int appendInputDeltaA48(final ByteBuilder bb, final int input, final int prev){
		final int delta=input-prev-1;
		if(delta<0){throw new IllegalStateException("Sparse inputs must be strictly ascending for delta-A48 output: prev="+prev+", input="+input);}
		bb.space().appendA48(delta);
		return input;
	}

	/** Stores one value per locale-stable lowercase tag key and the latest output spelling. */
	public void setTag(String key, String value){
		if(key==null){return;}
		final String canonical=canonicalTagKey(key);
		tags.put(canonical, value);
		tagNames.put(canonical, key);
	}
	/** Looks up a tag by its locale-stable lowercase form. */
	public String getTag(String key){
		if(key==null){return null;}
		final String canonical=canonicalTagKey(key);
		return tags.get(canonical);
	}

	/** Canonicalizes the public tag map after direct whole-map replacement or legacy alias copies. */
	private void canonicalizeTags(){
		if(tags==null || tags.isEmpty()){return;}
		boolean canonical=true;
		for(String key : tags.keySet()){
			if(key==null || !key.equals(canonicalTagKey(key))){
				canonical=false;
				break;
			}
		}
		if(canonical){return;}
		copyTagsFromMaps(tags, tagNames);
	}

	/** Copies tags while collapsing any legacy aliases to one value per canonical key. */
	private void copyTagsFrom(CellNet cn){
		copyTagsFromMaps(cn.tags, cn.tagNames);
	}

	/** The arguments retain the original maps during self-copy. Replaces the destination maps,
	 * then copies entries from the originals, including direct writes with lowercase keys. */
	private void copyTagsFromMaps(final LinkedHashMap<String,String> sourceTags,
			final LinkedHashMap<String,String> sourceNames){
		tags=new LinkedHashMap<String,String>();
		tagNames=new LinkedHashMap<String,String>();
		if(sourceTags==null){return;}
		for(Map.Entry<String,String> e : sourceTags.entrySet()){
			final String key=e.getKey();
			if(key==null){continue;}
			final String canonical=canonicalTagKey(key);
			if(!key.equals(canonical) && sourceTags.containsKey(canonical)){continue;}
			tags.put(canonical, e.getValue());
			final String name=(sourceNames==null ? null : sourceNames.get(canonical));
			tagNames.put(canonical, name==null ? key : name);
		}
	}

	/** Returns this tag key's canonical lookup form. */
	private static String canonicalTagKey(final String key){return key.toLowerCase(Locale.ROOT);}
	
	/**
	 * Builds a textual BBTools network image using current global encoding choices.
	 * Includes topology, parameters and metadata, but not transient training scratch.
	 * Updates lastLinesWritten as a legacy estimate rather than an exact line count.
	 * @return New builder containing the serialized network
	 */
	public ByteBuilder toBytes(){
		return toBytes(false);
	}

	/** Opt-in node rows: N{id}, function, indices, weights. Index -1 denotes the bias.
	 * Including the bias in both groups makes their lengths equal and inferable from the row.
	 * Bias remains float32; only ordinary edges use the selected weightBits precision. */
	public ByteBuilder toBytes(final boolean nodeRows){
		
		ByteBuilder bb=header(nodeRows); //Include metadata header
		final boolean outputDense=!nodeRows && (OUT_DENSE || (dense && !OUT_SPARSE));
		final boolean outputZeroAbsent=outputDense && (dense ? zeroAbsent : hasAbsentSparseInputs());
		final long liveEdges=outputLiveEdges(outputDense, outputZeroAbsent);
		if(outputZeroAbsent){
			bb.append("#zeroabsent true").nl();
			bb.append("#liveedges ").append(liveEdges).nl();
		}
		bb.append("#edges ").append(liveEdges).nl(); //Total structural edge count in the serialized representation
		
		lastLinesWritten=18; //Track output size
		long edgeCount=0;
		assert(CONCISE); //Require compact format
		for(int lnum=1; lnum<layers; lnum++){ //Process each layer
			Cell[] layer=net[lnum];
			Cell[] prev=net[lnum-1];
			bb.append("##layer ").append(lnum).nl(); //Layer header
			for(Cell c : layer){ //Each neuron in layer
				if(weightBits<32 && !Float.isFinite(c.bias())){throw new IllegalArgumentException("Cannot encode nonfinite bias in a reduced-precision network");}
				if(nodeRows){
					appendNodeRow(bb, c);
					lastLinesWritten++;
					continue;
				}
				if(dense){ //Dense network format
					if(OUT_SPARSE){ //Force sparse output
						lastLinesWritten+=2;
						
						if(OUT_HEX){ //Hexadecimal connectivity
							bb.append('H').append(c.id()).space();
							BitSet bs=new BitSet(c.weights.length);
							for(int i=0; i<c.weights.length; i++){
								if(c.weights[i]!=0 || !zeroAbsent){bs.set(i);} //Mark active weights
							}
							toHex(bs, bb); //Encode as hex
						}else{ //Text connectivity
							bb.append('I').append(c.id()); //Input line
							int prevInput=-1;
							for(int i=0; i<c.weights.length; i++){
								if(c.weights[i]!=0 || !zeroAbsent){
									if(OUT_DELTA_A48){prevInput=appendInputDeltaA48(bb, i, prevInput);}
									else{bb.space().append(i);} //Active indices
								}
							}
						}
						bb.nl();

						bb.append('W').append(c.id()).space().append(c.typeString()); //Weight line
						if(codingA48Out){bb.space().appendFloatA48(c.bias());}else{bb.space().append(c.bias(), 6, true);} //Bias value
						for(int i=0; i<c.weights.length; i++){
							if(c.weights[i]!=0 || !zeroAbsent){
								appendWeight(bb, c.weights[i]); //Weight values
								edgeCount++;
							}
						}
						bb.nl();
					}else{ //Dense output format
						lastLinesWritten++;
						bb.append('C').append(c.id()).space().append(c.typeString()); //Complete line
						if(codingA48Out){bb.space().appendFloatA48(c.bias());}else{bb.space().append(c.bias(), 6, true);} //Bias
						for(int i=0; i<c.weights.length; i++){
							appendWeight(bb, c.weights[i]);
						} //All weights
						bb.nl();
						edgeCount+=c.weights.length;
					}
				}else{ //Sparse network format
					if(OUT_DENSE){ //Force dense output
						if(outputZeroAbsent && hasExplicitSparseZeros(c)){
							throw new IllegalStateException("Cannot force dense output for a sparse row containing both absent inputs and explicit zero weights");
						}
						lastLinesWritten++;
						bb.append('C').append(c.id()).space().append(c.typeString());
						if(codingA48Out){bb.space().appendFloatA48(c.bias());}else{bb.space().append(c.bias(), 6, true);}
//						for(int idx=0, nextInput=0; idx<c.inputs.length; idx++) {
//							for(int inum=c.inputs[idx]; nextInput<inum; nextInput++) {
//								bb.space().append(0);
//							}
//							bb.space().append(c.weights[idx], 6, true);
//							nextInput++;
//						}
						int inum=0;
						for(int idx=0; idx<c.inputs.length; inum++){ //Expand sparse to dense
							if(inum==c.inputs[idx]){
								appendWeight(bb, c.weights[idx]); //Weight value
								idx++;
							}else{
								bb.space().append(0); //Zero for missing connection
							}
						}
						for(; inum<dims[c.layer-1]; inum++){bb.space().append(0);} //Fill remaining
						bb.nl();
						edgeCount+=c.weights.length;
					}else{ //Native sparse output
						lastLinesWritten+=2;
						if(OUT_HEX){ //Hex connectivity
							bb.append('H').append(c.id()).space();
							toHex(c.inputs, bb); //Encode input indices
						}else{ //Text connectivity
							bb.append('I').append(c.id()); //Input line
							int prevInput=-1;
							for(int i=0; i<c.inputs.length; i++){ //Input indices
								if(OUT_DELTA_A48){prevInput=appendInputDeltaA48(bb, c.inputs[i], prevInput);}
								else{bb.space().append(c.inputs[i]);}
							}
						}
						bb.nl();

						bb.append('W').append(c.id()).space().append(c.typeString()); //Weight line
						if(codingA48Out){bb.space().appendFloatA48(c.bias());}else{bb.space().append(c.bias(), 6, true);} //Bias
						for(int i=0; i<c.weights.length; i++){
							appendWeight(bb, c.weights[i]);
						} //Weights
						bb.nl();
						edgeCount+=c.weights.length;
					}
				}
			}
		}
		return bb;
	}

	/** Writes equal index/value groups in source order, preserving explicit active zero edges. */
	private void appendNodeRow(final ByteBuilder bb, final Cell c){
		if(c.function==null || c.weights==null || !Float.isFinite(c.bias())){
			throw new IllegalArgumentException("Node record requires initialized finite parameters for cell "+c.id());
		}
		if(c.inputs!=null && c.inputs.length!=c.weights.length){throw new IllegalStateException("Mismatched node edge arrays");}
		bb.append('N').append(c.id()).space().append(c.typeString()).append(" -1");
		int previous=-1;
		for(int i=0; i<c.weights.length; i++){
			if(c.inputs==null && zeroAbsent && c.weights[i]==0){continue;}
			final int input=c.inputs==null ? i : c.inputs[i];
			if(input<=previous || input>=dims[c.layer-1]){throw new IllegalArgumentException("Node inputs must be ordered within previous layer");}
			if(OUT_DELTA_A48){appendInputDeltaA48(bb, input, previous);}else{bb.space().append(input);}
			previous=input;
		}
		bb.space().appendFloatA48(c.bias());
		for(int i=0; i<c.weights.length; i++){
			if(c.inputs==null && zeroAbsent && c.weights[i]==0){continue;}
			if(!Float.isFinite(c.weights[i])){throw new IllegalArgumentException("Node weights must be finite for cell "+c.id());}
			appendWeight(bb, c.weights[i]);
		}
		bb.nl();
	}
	
	/**
	 * Converts integer array to hexadecimal BitSet representation.
	 * Creates BitSet from integer indices then encodes as hex string.
	 * Used for compact sparse connectivity serialization.
	 * 
	 * @param set Array of integer indices to encode
	 * @param bb ByteBuilder to append hex encoding to
	 * @return ByteBuilder with appended hex representation
	 */
	static ByteBuilder toHex(int[] set, ByteBuilder bb){
		if(set==null || set.length==0){return bb.append(0);} //Empty set
		final int max=set[set.length-1]; //Highest index
		BitSet bs=new BitSet(max);
		for(int e : set){bs.set(e);} //Set bits for each index
		return toHex(bs, bb); //Convert to hex
	}
	
	/**
	 * Appends the historical H-line byte encoding, low nibble first. Nibbles use
	 * characters '0' through '?', not standard hexadecimal A-F; an empty BitSet
	 * appends nothing. Preserve compatibility with fromHex().
	 * @param bs Bits to encode
	 * @param bb Destination builder
	 * @return The supplied builder
	 */
	static ByteBuilder toHex(BitSet bs, ByteBuilder bb){
		byte[] bytes=bs.toByteArray(); //Convert BitSet to bytes
		for(byte b : bytes){
			//NOT standard hex (despite the name): each 4-bit nibble n is encoded as (char)('0'+n),
			//yielding '0'-'9' then ':;<=>?' for n=10..15. This is a private, self-consistent encoding
			//that fromHex() reverses exactly via (char-'0')&15. Do NOT "fix" it to real hex A-F:
			//that would break fromHex() and every existing .bbnet H-line. (Reviewed: round-trip verified.)
			bb.append((byte)('0'+(b&15))); //Low nibble
			bb.append((byte)('0'+((b>>4)&15))); //High nibble
		}
		return bb;
	}
	
	/**
	 * Converts hexadecimal string back to integer array.
	 * Decodes hex-encoded BitSet back to original integer indices.
	 * Used for deserializing sparse connectivity patterns.
	 * 
	 * @param line Byte array containing hex-encoded data
	 * @param start Starting position in byte array
	 * @return Integer array of decoded indices
	 */
	static int[] fromHex(byte[] line, int start){
		byte[] bytes=new byte[(line.length-start)/2]; //Decode pairs
		for(int i=start, j=0; i<line.length; i+=2, j++){
			byte a=line[i], b=line[i+1]; //Encoded nibble pair (low, high) written by toHex()
			//Reverses toHex()'s (char)('0'+nibble) encoding; BBTools trusts the .bbnet it wrote, so there
			//is no char validation by design (a corrupted byte is garbage-in/garbage-out, not a silent miscompute).
			int x=((a-'0')&15)|(((b-'0')&15)<<4); //Reconstruct byte: low nibble | (high nibble<<4)
			bytes[j]=(byte)x;
		}
		BitSet bs=BitSet.valueOf(bytes); //Convert to BitSet
		return toArray(bs); //Extract indices
	}
	
	/**
	 * Creates a same-representation network with copied row parameters, selected
	 * training metadata, tags and normalization arrays. Command metadata remains
	 * shared. Activation/gradient scratch and outgoing transpose weights are freshly
	 * allocated, not a snapshot of a running forward/backward pass. Synchronizing
	 * on this object does not protect it from unsynchronized mutation.
	 * @param copyDelta Whether to copy accumulated bias and weight deltas
	 * @return New network; transpose before hidden-layer backpropagation
	 */
	public synchronized CellNet copy(boolean copyDelta){
//		assert(check());
		CellNet copy=new CellNet(dims, seed, density, density1, edgeBlockSize, commands, dense); //Preserve source representation
		ArrayList<Cell> list2=copy.list;
		for(int i=1; i<list.size(); i++){ //Copy all neurons
			Cell c=list.get(i);
//			assert(c.check());
			Cell c2=list2.get(i);
			c2.setFrom(c, copyDelta); //Copy cell state
//			System.err.println("Checking "+c.id()+": copyDelta="+copyDelta+", "+c.weights+", "+c.outputs
//					+", "+c2.weights+", "+c2.outputs);
//			assert(c2.check());
		}
		copy.makeWeightMatrices(); //Build weight matrices
//		assert(copy.check());
		copy.commands=commands; //Copy metadata
		copy.errorRate=errorRate; //Copy performance metrics
		copy.weightedErrorRate=weightedErrorRate;
		copy.fpRate=fpRate;
		copy.fnRate=fnRate;
		copy.tpRate=tpRate;
		copy.tnRate=tnRate;
		copy.cutoff=cutoff; //Copy configuration
		copy.copyTagsFrom(this); //Copy custom tags
		copy.fname=fname; //Preserve source-file metadata
		copy.setInputNormalization(inputMean, inputInverseStd, inputClip);
		copy.weightBits=weightBits;
		copy.zeroAbsent=zeroAbsent;
		copy.alpha=alpha;
		copy.annealStrength=annealStrength;
//		copy.annealSeed=annealSeed;
		copy.epoch=epoch; //Copy training progress
		copy.epochsTrained=epochsTrained;
		copy.lastStats=lastStats;
		copy.samplesTrained=samplesTrained;
		
//		assert(copy.check());
		return copy;
	}

	/**
	 * Copies a stable block-size-one network into explicit sparse training rows.
	 * Every indexed source edge remains live, including either signed zero.
	 * Dense zeros are omitted only when this network declares zeroAbsent=true.
	 * Functions, preprocessing and header metadata are preserved; mutable arrays
	 * and command history are independent. Training scratch starts empty, and
	 * transpose() is required before native hidden-layer backpropagation.
	 * This is a representation change, not a promise of identical FP32 reduction
	 * order. Use the caller's prediction-parity check before recovery updates.
	 */
	public CellNet copySparseForTraining(){
		if(edgeBlockSize!=1){throw new IllegalArgumentException("Explicit training copy requires edgeblocksize=1");}
		final CellNet copy=new CellNet(dims, seed, density, density1, 1,
			commands==null ? new ArrayList<String>() : new ArrayList<String>(commands), false);
		for(int layer=0; layer<layers; layer++){
			for(int row=0; row<dims[layer]; row++){
				final Cell source=net[layer][row];
				final Cell target=copy.net[layer][row];
				target.function=source.function;
				if(layer==0){continue;}
				if(source.function==null || source.weights==null || !Float.isFinite(source.bias())
					|| (dense ? source.inputs!=null || source.weights.length!=dims[layer-1]
						: source.inputs==null || source.inputs.length!=source.weights.length)){
					throw new IllegalArgumentException("Malformed native row at layer "+layer+", row "+row);
				}
				int count=0;
				int previous=-1;
				for(int edge=0; edge<source.weights.length; edge++){
					final int column=dense ? edge : source.inputs[edge];
					final float weight=source.weights[edge];
					if(column<=previous || column>=dims[layer-1] || !Float.isFinite(weight)){
						throw new IllegalArgumentException("Invalid source index or weight at layer "+layer+", row "+row);
					}
					previous=column;
					if(!dense || !zeroAbsent || weight!=0){count++;}
				}
				target.bias=source.bias();
				target.inputs=new int[count];
				target.weights=new float[count];
				target.deltas=new float[count];
				int retained=0;
				for(int edge=0; edge<source.weights.length; edge++){
					if(dense && zeroAbsent && source.weights[edge]==0){continue;}
					target.inputs[retained]=dense ? edge : source.inputs[edge];
					target.weights[retained]=source.weights[edge];
					retained++;
				}
				assert(retained==count) : "Sparse training copy must retain every structural source edge exactly once";
			}
		}
		makeOutputSets(copy.net);
		copy.makeWeightMatrices();
		copy.errorRate=errorRate;
		copy.weightedErrorRate=weightedErrorRate;
		copy.fpRate=fpRate;
		copy.fnRate=fnRate;
		copy.tpRate=tpRate;
		copy.tnRate=tnRate;
		copy.cutoff=cutoff;
		copy.copyTagsFrom(this);
		copy.fname=fname;
		copy.setInputNormalization(inputMean, inputInverseStd, inputClip);
		copy.weightBits=32; //Recovery handoffs retain all decoded FP32 parameter bits.
		copy.zeroAbsent=false; //Sparse indices, not numeric values, declare connectivity.
		copy.alpha=alpha;
		copy.annealStrength=annealStrength;
		copy.epoch=epoch;
		copy.epochsTrained=epochsTrained;
		copy.lastStats=lastStats;
		copy.samplesTrained=samplesTrained;
		copy.simdFF=simdFF;
		return copy;
	}

	/**
	 * Copies only inference state into a new dense network without changing the source mode.
	 * Sparse serialized edges are placed at their original input indices; absent
	 * edges receive zero weight. Biases and activation functions are unchanged.
	 * The returned network owns all mutable arrays and always uses dense inference,
	 * independently of other networks or model loads.
	 * Create this copy once inside the owning worker's run method and reuse it.
	 * This representation can change floating-point reduction order; it is not a
	 * promise of bit-identical sparse arithmetic. It is not a training copy.
	 * @return A private, inference-only dense network.
	 */
	public CellNet copyDenseForInference(){
		assert(dims!=null && dims.length>=2) : "Dense inference requires a constructed network topology";
		final CellNet copy=new DenseInferenceNet(dims, seed, density, density1, edgeBlockSize);
		for(int layer=1; layer<layers; layer++){
			final int width=dims[layer-1];
			for(int i=0; i<net[layer].length; i++){
				final Cell source=net[layer][i], dest=copy.net[layer][i];
				if(source.weights==null || source.function==null){
					throw new IllegalStateException("Missing inference state at layer "+layer+", cell "+i);
				}
				dest.bias=source.bias;
				dest.function=source.function;
				dest.weights=new float[width];
				if(source.inputs==null){
					if(source.weights.length!=width){throw new IllegalStateException("Dense input width mismatch at layer "+layer);}
					System.arraycopy(source.weights, 0, dest.weights, 0, width);
				}else{
					if(source.inputs.length!=source.weights.length){throw new IllegalStateException("Sparse weight/index count mismatch");}
					final boolean[] seen=new boolean[width];
					for(int edge=0; edge<source.inputs.length; edge++){
						final int index=source.inputs[edge];
						if(index<0 || index>=width || seen[index]){throw new IllegalStateException("Invalid or duplicate sparse input index: "+index);}
						seen[index]=true;
						dest.weights[index]=source.weights[edge];
					}
				}
			}
		}
		copy.setInputNormalization(inputMean, inputInverseStd, inputClip);
		return copy;
	}

	/** Dense inference dispatch is fixed for this inference-only copy. */
	private static final class DenseInferenceNet extends CellNet{
		private DenseInferenceNet(int[] dims, long seed, float density, float density1, int blockSize){
			super(dims, seed, density, density1, blockSize, new ArrayList<String>(), true);
		}
		@Override public float feedForward(){return feedForwardDense();}
	}
	
	/**
	 * Copies row parameters and selected metadata into an existing compatible network.
	 * Architecture and indexed topology must match because matrices are reused.
	 * Command metadata is shared; tags and normalization arrays are copied. Shared
	 * activation/gradient scratch and transpose weights are not refreshed.
	 * @param cn Stable source network with the same representation and layout
	 * @param copyWeight2 Whether to copy accumulated deltas; otherwise clear them
	 * @return This network
	 */
	public CellNet setFrom(CellNet cn, boolean copyWeight2){
		assert(dense==cn.dense) : KillSwitch.assertDie(
			"CellNet.setFrom reuses weight/index matrices and requires the same representation: destination dense="+
			dense+", source dense="+cn.dense);
		//assert(cn.check());
		//assert(check());
		ArrayList<Cell> list2=cn.list;
		for(int i=1; i<list.size(); i++){ //Copy all neurons
			Cell c=list.get(i);
			//assert(c.check());
			Cell c2=list2.get(i);
			c.setFrom(c2, copyWeight2); //Copy cell state
		}
		//assert(cn.check());
		//assert(check());
		commands=cn.commands; //Copy creation parameters
		errorRate=cn.errorRate; //Copy performance metrics
		weightedErrorRate=cn.weightedErrorRate;
		fpRate=cn.fpRate;
		fnRate=cn.fnRate;
		tpRate=cn.tpRate;
		tnRate=cn.tnRate;
		cutoff=cn.cutoff; //Copy classification threshold
		copyTagsFrom(cn); //Copy custom tags
		fname=cn.fname; //Copy source-file metadata
		setInputNormalization(cn.inputMean, cn.inputInverseStd, cn.inputClip);
		weightBits=cn.weightBits;
		zeroAbsent=cn.zeroAbsent;
		alpha=cn.alpha; //Copy learning parameters
		annealStrength=cn.annealStrength;
//		annealSeed=cn.annealSeed;
		epoch=cn.epoch; //Copy training progress
		epochsTrained=cn.epochsTrained;
		lastStats=cn.lastStats;
		samplesTrained=cn.samplesTrained;
		return this;
	}
	
	/**
	 * Runs each cell's assertion-backed structural check, returning false for a
	 * reported mismatch. This is a diagnostic check, not comprehensive validation.
	 * @return Whether all cell checks returned true
	 */
	public boolean check(){
		for(int i=1; i<list.size(); i++){ //Check all neurons
			Cell c=list.get(i);
			boolean b=c.check(); //Individual cell validation
			if(!b){return false;} //Fail on first error
		}
		return true; //All checks passed
	}
	
	/**
	 * Adds per-cell accumulated reporting errors from a matching network.
	 * Does not accumulate bias or weight deltas.
	 * @param net2 Source network with matching cell order
	 */
	public void addError(CellNet net2){
//		errorSum+=net2.errorSum;
//		weightedErrorSum+=net2.weightedErrorSum;
		for(int i=1; i<list.size(); i++){ //Add all neuron errors
			Cell c=list.get(i);
			Cell c2=net2.list.get(i);
			c.addError(c2); //Accumulate gradient
		}
	}
	
	/**
	 * Adds reporting errors and bias/weight deltas from a matching network while
	 * locking destination then source. Callers must avoid opposite lock ordering and
	 * unsynchronized concurrent mutation of either network.
	 * @param net2 Stable source network with matching cell and edge layout
	 */
	public void accumulate(CellNet net2){
		synchronized(this){ //Lock this network
			synchronized(net2){ //Lock source network
				for(int i=1; i<list.size(); i++){ //Accumulate all neurons
					Cell c=list.get(i);
					Cell c2=net2.list.get(i);
//					synchronized(c) {
						c.accumulate(c2); //Thread-safe accumulation
//					}
				}
			}
		}
	}
	
	/**
	 * Clears accumulated cell errors and bias/weight deltas while holding this
	 * network's monitor. Parameters, activations and gradient scratch remain; callers
	 * must coordinate any other access that does not acquire this monitor.
	 */
	synchronized public void clear(){
//		errorSum=0;
//		weightedErrorSum=0;
		for(Cell c : list){ //Clear all neurons
			if(c!=null){c.clearTemp();} //Reset temporary data
		}
	}
	
	/**
	 * Counts total structural connections in the network.
	 * Sparse entries are always explicit connections; dense zero weights are
	 * absent only under the flagged zero-mask contract.
	 *
	 * @return Number of active structural connections
	 */
	public long countEdges(){
		long sum=0;
		for(int layer=1; layer<net.length; layer++){
			for(Cell c : net[layer]){
				if(c.inputs==null){
					sum+=zeroAbsent ? countNonzero(c.weights) : c.weights.length;
				}else{
					sum+=c.inputs.length;
				}
			}
		}
		return sum;
	}
	
	/**
	 * Compares networks based on performance metrics for ranking.
	 * Uses configurable comparison criteria (error rate, FPR, FNR, etc.)
	 * with fallback hierarchy for model selection and population sorting.
	 * Lower error rates are considered better (return 1). NaN metrics rank below
	 * all non-NaN values; two NaNs or signed zeros tie at that metric. Ties use
	 * weighted error, error, false-negative rate, then false-positive rate.
	 * 
	 * @param b Network to compare against
	 * @return 1 if this network is better, -1 if worse, 0 if equal
	 */
	@Override
	public int compareTo(CellNet b){
		if(b==null){return 1;}//Non-null is better than null
		int comparison=0;
		if(compareCode==compareWER){
			comparison=compareMetric(weightedErrorRate, b.weightedErrorRate);
		}else if(compareCode==compareERR){
			comparison=compareMetric(errorRate, b.errorRate);
		}else if(compareCode==compareFNR){
			comparison=compareMetric(fnRate, b.fnRate);
		}else if(compareCode==compareFPR){
			comparison=compareMetric(fpRate, b.fpRate);
		}
		if(comparison!=0){return comparison;}
		
		//Fallback hierarchy for tie-breaking
		comparison=compareMetric(weightedErrorRate, b.weightedErrorRate);
		if(comparison!=0){return comparison;}
		comparison=compareMetric(errorRate, b.errorRate);
		if(comparison!=0){return comparison;}
		comparison=compareMetric(fnRate, b.fnRate);
		if(comparison!=0){return comparison;}
		return compareMetric(fpRate, b.fpRate);
	}

	/** Ranks lower values higher, ties signed zeros, and ranks NaNs last. */
	private static int compareMetric(final float a, final float b){
		return a==b ? 0 : Float.compare(b, a);
	}
	
	/**
	 * Gets the primary comparison metric value for this network.
	 * Returns the error metric currently used for network ranking.
	 * Used for quick access to sorting criterion without full comparison.
	 * 
	 * @return Current primary error metric value
	 */
	final float pivot(){
		return compareCode==compareWER ? weightedErrorRate : 
			compareCode==compareERR ? errorRate : 
			compareCode==compareFNR ? fnRate :
			compareCode==compareFPR ? fpRate : weightedErrorRate; //Default to WER
	}
	
	/*--------------------------------------------------------------*/
	
	/**
	 * Get the number of layers in this network.
	 * 
	 * @return Total number of layers including input and output
	 */
	public int numLayers(){
		return dims.length;
	}
	
	/**
	 * Get the number of input neurons.
	 * 
	 * @return Size of the input layer
	 */
	public int numInputs(){
		return dims[0];
	}
	
	/**
	 * Get the number of output neurons.
	 * 
	 * @return Size of the output layer
	 */
	public int numOutputs(){
		return dims[dims.length-1];
	}
	
	/**
	 * Stores the classification cutoff metadata without validating or applying it.
	 * Consumers decide how equality and threshold comparisons are handled.
	 * @param f Cutoff value
	 */
	public void setCutoff(float f){
//		System.err.println("Set cutoff from "+cutoff+" to "+f);
		cutoff=f;
	}
	
	/*--------------------------------------------------------------*/
	
	/**
	 * Checks equality based on training epoch number.
	 * Networks are considered equal if trained for the same number of epochs.
	 * This is intentional: Trainer.networkMap / networkMap2 use CellNet as a HashMap key to
	 * GROUP networks by epoch for print-mode management, so equals/hashCode are keyed on epoch
	 * by design. Do NOT change to identity/content equality without updating those maps.
	 * Note: equals(null) throws NPE (a Comparable/equals-contract violation), but HashMap never
	 * passes null here so it is unreached; hardening deferred to avoid touching a live hash-key method.
	 *
	 * @param b Object to compare with (assumed non-null CellNet)
	 * @return true if both networks have same epoch count
	 */
	@Override
	public boolean equals(Object b){
		return epoch==((CellNet)b).epoch;
	}

	/**
	 * Generates hash code based on training epoch.
	 * Consistent with equals() method for proper hash table behavior.
	 * 
	 * @return Hash code derived from epoch number
	 */
	@Override
	public int hashCode(){return epoch;}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Stored reporting error metric; initialized to the unset sentinel 999. */
	public float errorRate=999;
	/** Stored weighted reporting error metric; initialized to the unset sentinel 999. */
	public float weightedErrorRate=999;
	/** False positive rate - incorrectly classified as positive */
	public float fpRate=999;
	/** False negative rate - incorrectly classified as negative */
	public float fnRate=999;
	/** True positive rate - correctly classified as positive */
	float tpRate=-999;
	/** True negative rate - correctly classified as negative */
	float tnRate=-999;
	/** Learning rate for weight updates */
	float alpha=-1;
	/** Simulated annealing strength for noise injection */
	float annealStrength=-1;
	/** Classification threshold for binary decisions */
	public float cutoff=-1;
	/**
	 * Insertion-ordered custom metadata for {@code ##key value} header lines.
	 * These tags carry per-network metadata such as platform and feature-format version.
	 * Direct map writes must use lowercase keys.
	 */
	public LinkedHashMap<String,String> tags=new LinkedHashMap<String,String>();
	/** Canonical tag key to latest caller-supplied output spelling. */
	private LinkedHashMap<String,String> tagNames=new LinkedHashMap<String,String>();
	/** Current training epoch number */
	int epoch=-1;
	/** Display counter for printing progress */
	int count=1; //for printing
	
	/** Total epochs completed during training */
	public long epochsTrained=0;
	/** Total samples processed during training */
	long samplesTrained=0;
	/** Last recorded training statistics string */
	String lastStats=null;
	/** Source file this network was loaded from (null if built in memory).
	 *  Transient metadata only; never written to the bbnet file by header()/toBytes(). */
	public String fname=null;
	
	/*--------------------------------------------------------------*/
	
	/** Immutable weight representation: dense arrays or indexed sparse arrays. */
	public final boolean dense;
	/** Random seed for reproducible weight initialization */
	final long seed;
	/** Number of layers in network (including input and output) */
	public final int layers;
	/** Neuron count per layer [input, hidden1, hidden2, ..., output] */
	public final int[] dims; //Stores widths of layers
	/** Connection density for hidden layers (0.0-1.0) */
	public final float density;
	/** Special connection density for first hidden layer */
	public final float density1;
	/** Block size for structured sparsity patterns */
	public final int edgeBlockSize;
	/** 2D network structure [layer][neuron] */
	public final Cell[][] net;
	/** Direct reference to output layer for efficiency */
	public final Cell[] finalLayer;
	/** Global list of all neurons (index 0 reserved) */
	final ArrayList<Cell> list;
	
	/** Activation values per layer [layer][neuron] */
	public final float[][] values;
	/** Optional private float32 standardization; absent for historical networks. */
	private float[] inputMean, inputInverseStd;
	private float inputClip;
	/** Error gradients per layer [layer][neuron] */
	final float[][] eOverNet;
	/** Input weight matrices [layer][neuron][input_weight] */
	float[][][] weightsIn;
	/** Output weight matrices for backpropagation [layer][neuron][output_weight] */
	float[][][] weightsOut;
	/** Input connectivity indices for sparse networks [layer][neuron][input_id] */
	int[][][] edgesIn;
	/** Output connectivity indices for sparse networks [layer][neuron][output_id] */
	int[][][] edgesOut;
	/** Temporary counters for sparse matrix transpose operations */
	final int[] transposeCounter; //??
	/** Starting global ID for each layer in the cell list */
	final int[] layerStart; //??
	
	/** 
	 * Command line arguments used to create this network.
	 * Enables network reproduction with identical parameters.
	 * Contains original training configuration and hyperparameters.
	 */
	public ArrayList<String> commands;
	
	/** Legacy serialization line estimate; does not count the actual variable-length header. */
	public long lastLinesWritten=0;

	/** Per-job SIMD feed-forward flag for THIS net; consulted by feedForwardDense. Defaults TRUE so inference
	 * uses batched SIMD feed-forward when Shared.SIMD_FEED_FORWARD is on; the training worker overrides it
	 * per-job (job.simdFF) to support the per-batch on/off/random training mode. */
	public boolean simdFF=true;
	/** Per-worker RNG for input-noise augmentation; the worker sets it before processing. */
	public shared.Random noiseRandy=null;
	
	/*--------------------------------------------------------------*/
	
	/** Selects batched dense forward/backward kernels; the inline timing note is historical. */
	public static final boolean SPECIAL_FMA=true; //~20% faster when true, but needs ml.Cell class
	/** Input-noise augmentation magnitude (command-line "noise="); when >0, training adds
	 * noise*(rand()-rand()) to each input dimension before forward prop. Default 0 (off). */
	public static float inputNoise=0f;
	/** Whether to apply bias normalization during training */
	public static boolean NORMALIZE_BIAS=false;
	/** Whether to apply weight normalization during training */
	public static boolean NORMALIZE_WEIGHTS=false;
	/** Strength of normalization applied (0.0-1.0) */
	public static float normalization_factor=0.125f;
	/** Factor applied after each dense backward pass while normalization_factor exceeds its cutoff. */
	public static float normalization_shrink_rate=0.999f;
	/** Use compact serialization format */
	public static boolean CONCISE=true;
	/** Read coding default when a .bbnet has no #coding header (false=decimal); the #coding header overrides this */
	public static boolean codingA48In=false;
	/** Write weights/biases in A48 by default (smaller + lossless); the #coding header records it for the reader */
	public static boolean codingA48Out=true;
	/** Smallest nonzero decimal edge emitted by the 6-decimal legacy path. */
	private static final float DECIMAL_WEIGHT_QUANTUM=0.000001f;
	/** Half quantum where ByteBuilder.append(double, 6, true) starts rounding away from zero. */
	private static final double DECIMAL_WEIGHT_HALF_QUANTUM=0.0000005;
	/** Critical edge precision for serialization; biases/input normalization are always32-bit. */
	private int weightBits=32;
	/** Dense zero weights encode absent edges, guarded by #zeroabsent and #liveedges on disk. */
	private boolean zeroAbsent=true;
	/** Output format: use hexadecimal encoding */
	public static boolean OUT_HEX=false;
	/** Output format: encode sparse I-line input IDs as A48 deltas. */
	public static boolean OUT_DELTA_A48=false;
	/** Output format: force dense representation */
	public static boolean OUT_DENSE=false;
	/** Output format: force sparse representation */
	public static boolean OUT_SPARSE=false;
	/** Enable verbose debug output */
	public static boolean verbose=false;
	/** Network file format version number */
	public static final int version=1;

	/** Probability of uniform distribution in weight initialization */
	public static float PROB_FLAT=0.3f;
	/** Probability of exponential distribution in weight initialization */
	public static float PROB_EXP=0.4f;
	/** Lambda parameter for exponential distribution */
	public static float EXP_LAMDA=5f;
	/** Maximum absolute weight value to prevent training instability */
	public static float RAND_WEIGHT_CAP=2.0f;
	
	/** Current comparison metric for network sorting (0=WER, 1=ERR, 2=FNR, 3=FPR) */
	public static int compareCode=0;
	/** Comparison codes for different error metrics */
	public final static int compareWER=0, compareERR=1, compareFNR=2, compareFPR=3;
	
	/*--------------------------------------------------------------*/
	
}
