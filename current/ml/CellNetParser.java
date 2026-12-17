package ml;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;

import fileIO.ByteFile;
import parse.LineParser2;
import parse.Parse;
import shared.Tools;
import structures.FloatList;
import structures.IntList;

/**
 * Stateful parser for text {@link CellNet} images. Header rows are parsed first,
 * then exactly one edge representation is loaded into a newly allocated network:
 * dense C/W rows, sparse I/H plus C/W rows, or A48 N rows. Several newer
 * headers and row formats use exceptions; some legacy parse paths still keep
 * their original assertion-backed or last-setting behavior.
 * @author Brian Bushnell
 */
public class CellNetParser{

	/**
	 * Loads a training-capable network from a file path. The returned network has
	 * transpose arrays allocated for callers to populate before backpropagation.
	 * @param fname Path to the text network image
	 * @param nullOnFailure If true, return null when the file path is absent
	 * @return Parsed network, or null for an absent file when requested
	 */
	static CellNet parse(String fname, boolean nullOnFailure){
		if(nullOnFailure && !new File(fname).exists()){return null;}
		CellNetParser cnp=new CellNetParser(fname);
		return cnp.net;
	}

	/**
	 * Loads a training-capable network from borrowed text rows that must remain
	 * stable for the duration of parsing.
	 */
	public static CellNet loadFromLines(ArrayList<byte[]> lines){
		return new CellNetParser(lines).net;
	}

	/**
	 * Parses inference state with the instance-owned representation declared in
	 * the header. The returned network dispatches by that header mode and has no
	 * training matrices. Use for lazy loads that may overlap unrelated inference;
	 * do not train, serialize, or use the generic copy() method on this instance.
	 */
	public static CellNet loadInferenceFromLines(ArrayList<byte[]> lines){
		return new CellNetParser(lines, true).net;
	}

	/**
	 * Loads a network from the specified file, returning null when absent.
	 * @param fname Path to the text network image
	 * @return Loaded network, or null for an absent file
	 */
	public static CellNet load(String fname){return load(fname, true);}
	/**
	 * Loads a network from the specified file with optional absent-file null handling.
	 * @param fname Path to the text network image
	 * @param nullOnFailure If true, return null when the file path is absent
	 * @return Loaded network, or null for an absent file when requested
	 */
	public static CellNet load(String fname, boolean nullOnFailure){
		return parse(fname, nullOnFailure);
	}

	/** Reads all rows from a file and tags the parsed net with this path as transient metadata. */
	private CellNetParser(String fname_){
		this(ByteFile.toLines(fname_));
		fname=fname_;
		net.fname=fname_; //Tag the loaded net with its source path (in-memory only)
	}

	/**
	 * Loads pre-read rows as an ordinary training-capable network, then allocates
	 * transpose arrays for callers to populate before backpropagation.
	 */
	private CellNetParser(ArrayList<byte[]> lines_){this(lines_, false);}

	/**
	 * Owns one parse pass: parse headers, validate cross-header contracts, allocate
	 * a matching network, populate metadata, load edge rows and then build training
	 * matrices unless the caller requested an isolated inference net.
	 */
	private CellNetParser(ArrayList<byte[]> lines_, boolean inferenceOnly_){
		lines=lines_; inferenceOnly=inferenceOnly_;

		parseHeader();
		if(nodeRows && (dense || !concise || !a48 || codingHeaders!=1 || !codingKeyValid)){
			throw new IllegalArgumentException("Node rows require concise sparse data and exactly one A48 coding header");
		}
		if(nodeRows && (edgeHeaderCount!=1 || edgeHeader.length<8 || edgeHeader[6]!=' ')){
			throw new IllegalArgumentException("Node rows require exactly one explicit #edges count");
		}
		if(weightBits<32 && (codingHeaders!=1 || !codingKeyValid || !a48)){
			throw new IllegalArgumentException("Reduced #weightbits requires exactly one explicit #coding A48 header");
		}
		if(!dense && zeroAbsentSeen){throw new IllegalArgumentException("#zeroabsent applies only to dense networks");}
		if(dense && sparseEncoding!=SPARSE_LITERAL){throw new IllegalArgumentException("#indexencoding applies only to sparse networks");}
		if(!zeroAbsent && liveEdgesSeen){throw new IllegalArgumentException("#liveedges requires #zeroabsent true");}
		if(zeroAbsent && !liveEdgesSeen){throw new IllegalArgumentException("#zeroabsent true requires #liveedges");}
		if("explicit-input".equals(tags.get("normalization")) && (inputMean==null || inputInverseStd==null)){
			throw new IllegalArgumentException("explicit-input normalization requires both critical input headers");
		}
		if(inputClip>0 && (normalizationDeclarations!=1 || !"explicit-input".equals(tags.get("normalization")))){
			throw new IllegalArgumentException("Clipped normalization requires exactly one explicit-input declaration");
		}
		net=inferenceOnly ? new ParsedInferenceNet(dims, seed, density, density1, edgeBlockSize, commands, dense) :
			new CellNet(dims, seed, density, density1, edgeBlockSize, commands, dense);
		net.setInputNormalization(inputMean, inputInverseStd);
		net.setWeightBits(weightBits);
		net.setZeroAbsent(zeroAbsent);
		net.epochsTrained=epochs;
		net.samplesTrained=samples;
//		net.annealSeed=annealSeed;
		net.setCutoff(cutoff);
		for(Map.Entry<String,String> e:tags.entrySet()){net.setTag(e.getKey(), e.getValue());} //Round-trip custom tags
		net.fpRate=fpr; net.fnRate=fnr; net.errorRate=err; net.weightedErrorRate=wer; net.lastStats=stats; //Round-trip the stored stats
		assert(layers==net.layers);
		posFirstEdge=pos;
		if(nodeRows){
			parseNodeRows();
		}else if(dense){
			parseEdgesDense();
		}else{
			parseEdgesSparse();
		}
		// Activation validation must follow node loading, not the constructor's default functions.
		if(inputClip>0){net.setInputNormalization(inputMean, inputInverseStd, inputClip);}
		if(!inferenceOnly){net.makeWeightMatrices();}
	}

	/** Parameters are shared only within this loaded model; Function objects are
	 * immutable so CellNet copies may retain the same reference safely. */
	private Function parseFunction(final String token){
		assert(token!=null) : "Node activation token is required before binding a parsed cell";
		Function function=parsedFunctions.get(token);
		if(function==null){
			function=Function.parse(token);
			parsedFunctions.put(token, function);
		}
		return function;
	}

	/** Consumes configuration headers and custom tags until the first edge row.
	 * Newer critical headers reject malformed input independently of assertions. */
	public void parseHeader(){

		//TODO: This should really use LineParser instead.
		while(pos<lines.size()){
			byte[] line=lines.get(pos);

			if(line.length<1){
				//ignore
			}else if(Tools.startsWith(line, "#")){//header
				if(Tools.startsWith(line, "##ctf") || Tools.startsWith(line, "#ctf")){
					cutoff=parseFloat(line);
				}else if(Tools.startsWith(line, "##stats")){
					stats=parseString(line);
				}else if(Tools.startsWith(line, "##fpr")){
					fpr=parseFloat(line);
				}else if(Tools.startsWith(line, "##fnr")){
					fnr=parseFloat(line);
				}else if(Tools.startsWith(line, "##err")){
					err=parseFloat(line);
				}else if(Tools.startsWith(line, "##wer")){
					wer=parseFloat(line);
				}else if(Tools.startsWith(line, "##")){
					//Unrecognized ##key value -> custom tag (applied to the net after construction, since
					//the net does not exist yet here). A bare "##" with no value is ignored as a comment.
					int sp=Tools.indexOf(line, delimiter);
					if(sp>2){
						final String key=new String(line, 2, sp-2);
						if(key.equalsIgnoreCase("normalization")){normalizationDeclarations++;}
						tags.remove(key); //Preserve final-occurrence order for repeated exact spellings
						tags.put(key, new String(line, sp+1, line.length-sp-1));
					}
				}else if(Tools.startsWith(line, "#version")){
					version=parseInt(line);
				}else if(Tools.startsWith(line, "#layers")){
					layers=parseInt(line);
				}else if(Tools.startsWith(line, "#seed")){
					seed=parseLong(line);
				}else if(Tools.startsWith(line, "#annealseed")){
//					annealSeed=parseLong(line);
				}else if(Tools.startsWith(line, "#density1")){
					density1=parseFloat(line);
				}else if(Tools.startsWith(line, "#density")){
					density=parseFloat(line);
				}else if(Tools.startsWith(line, "#blocksize")){
					edgeBlockSize=parseInt(line);
//				}else if(Tools.startsWith(line, "#edgecount")){
//					edges=parseInt(line);
				}else if(Tools.startsWith(line, "#epochs")){
					epochs=parseLong(line);
				}else if(Tools.startsWith(line, "#samples")){
					samples=parseLong(line);
				}else if(Tools.startsWith(line, "#concise")){
					concise=true;
				}else if(Tools.startsWith(line, "#noderows")){
					if(nodeRows || line.length<11 || line[9]!=' ' || !parseString(line).equals("biasfirst")){
						throw new IllegalArgumentException("Duplicate or malformed #noderows header");
					}
					nodeRows=true;
				}else if(Tools.startsWith(line, "#dense")){
					dense=true;
				}else if(Tools.startsWith(line, "#indexencoding")){
					if(sparseEncoding!=SPARSE_LITERAL || line.length<16 || line[14]!=' '){
						throw new IllegalArgumentException("Duplicate or malformed #indexencoding header");
					}
					final String value=parseString(line).trim();
					if(value.equalsIgnoreCase("deltaa48")){sparseEncoding=SPARSE_DELTA_A48;}
					else{throw new IllegalArgumentException("Unknown #indexencoding value: "+value);}
				}else if(Tools.startsWith(line, "#sparseencoding")){
					throw new IllegalArgumentException("Unsafe obsolete #sparseencoding marker; use #indexencoding");
				}else if(Tools.startsWith(line, "#sparse")){
					dense=false;
				}else if(Tools.startsWith(line, "#inputmean_a48")){
					if(line.length<=14 || line[14]!=' '){throw new IllegalArgumentException("Malformed #inputmean_a48 header");}
					if(inputMean!=null){throw new IllegalArgumentException("Duplicate #inputmean header");}
					inputMean=parseNormalization(line);
				}else if(Tools.startsWith(line, "#inputinversestd_clipped_a48")){
					if(inputInverseStd!=null){throw new IllegalArgumentException("Duplicate input inverse deviation policy");}
					parseClippedNormalization(line);
				}else if(Tools.startsWith(line, "#inputinversestd_a48")){
					if(line.length<=20 || line[20]!=' '){throw new IllegalArgumentException("Malformed #inputinversestd_a48 header");}
					if(inputInverseStd!=null){throw new IllegalArgumentException("Duplicate #inputinversestd header");}
					inputInverseStd=parseNormalization(line);
				}else if(Tools.startsWith(line, "#inputinversestd")){
					throw new IllegalArgumentException("Unknown input inverse deviation policy header");
				}else if(Tools.startsWith(line, "#dims")){
					dims=parseIntArray(line, delimiter, true);
					assert(layers==dims.length) : layers+", "+Arrays.toString(dims);
				}else if(Tools.startsWith(line, "#CL")){
					commands.add(new String(line));
				}else if(Tools.startsWith(line, "#edges")){
					edgeHeader=line; edgeHeaderCount++;
					if(line.length>7){edges=parseInt(line);}
				}else if(Tools.startsWith(line, "#zeroabsent")){
					if(zeroAbsentSeen || line.length<12 || line[11]!=' '){
						throw new IllegalArgumentException("Duplicate or malformed #zeroabsent header");
					}
					zeroAbsent=parseZeroAbsent(line);
					zeroAbsentSeen=true;
				}else if(Tools.startsWith(line, "#liveedges")){
					if(liveEdgesSeen || line.length<11 || line[10]!=' '){
						throw new IllegalArgumentException("Duplicate or malformed #liveedges header");
					}
					liveEdges=parseLiveEdges(line);
					liveEdgesSeen=true;
				}else if(Tools.startsWith(line, "#coding")){
					codingHeaders++;
					codingKeyValid&=line.length>8 && line[7]==' ';
					String coding=parseString(line).trim();
					a48=coding.equalsIgnoreCase("A48");
				}else if(Tools.startsWith(line, "#weightbits")){
					if(weightBitsSeen || line.length<12 || line[11]!=' '){
						throw new IllegalArgumentException("Duplicate or malformed #weightbits header");
					}
					final String bits=parseString(line).trim();
					if(!bits.equals("18") && !bits.equals("24") && !bits.equals("32")){throw new IllegalArgumentException("Supported #weightbits values are18,24 and32");}
					weightBitsSeen=true; weightBits=Integer.parseInt(bits);
				}else if(Tools.startsWith(line, "#")){
					//Assertion-only validation: unsupported single-# headers reach this check.
					assert(false) : "\nUnexpected header line: '"+new String(line)+"'"
							+ "\nComments should start with ##\n";
				}
			}else{
				break; //A cell or edge
			}
			pos++;
		}
//		assert(false) : pos+", "+new String(lines.get(pos));
	}

	/**
	 * Reads one dense C/W row per non-input cell. Each row owns the destination
	 * cell's activation type, bias, complete previous-layer weight array and
	 * freshly allocated deltas.
	 */
	private void parseEdgesDense(){
		assert(concise);
		pos=posFirstEdge;
		long numEdges=0;

		int numCells=(int) simd.Vector.sum(dims);
		LineParser2 lp=new LineParser2(delimiter);
		FloatList weights=new FloatList();

		while(pos<lines.size()){
			byte[] line=lines.get(pos);

			if(line.length<1){
				//ignore
			}else if(Tools.startsWith(line, "##")){
				//ignore
			}else if(Tools.startsWith(line, 'C') || Tools.startsWith(line, 'W')){

				lp.set(line);
				lp.setBounds(0, 0);
				int cid=lp.parseInt();
//				assert(false) : cid;
				String s=lp.parseString();
				final Function function=parseFunction(s);
				Cell c=net.list.get(cid);
				if(c.weights!=null){throw new IllegalArgumentException("Duplicate dense row for cell "+cid);}
				c.function=function;

				final float bias=a48 ? lp.parseFloatA48() : lp.parseFloat();
				if(weightBits<32 && !Float.isFinite(bias)){throw new IllegalArgumentException("Nonfinite bias in a reduced-precision network");}
				c.setBias(bias, true);
				weights.clear();
				while(lp.hasMore()){
					weights.add(weightBits<32 ? lp.parseFloatA48Truncated(weightBits) : a48 ? lp.parseFloatA48() : lp.parseFloat());
				}
				c.weights=weights.toArray();
				c.deltas=new float[c.weights.length];
				if(zeroAbsent){numEdges+=countNonzero(c.weights);}
				assert(c.weights.length==c.id()-c.lpos-c.prevLayerStart) : new String(line)+"\n"+
						c.weights.length+", "+c.layer+", "+c.id()+", "+c.lpos+", "+c.prevLayerStart+", "+
						(c.id()-c.lpos-c.prevLayerStart);
			}else{
				if(line[0]=='N'){throw new IllegalArgumentException("N records require #noderows biasfirst");}
				//Assertion-only validation: unsupported dense edge rows reach this check.
				assert(false) : new String(line);
			}
			pos++;
		}
		if(zeroAbsent && liveEdges!=numEdges){
			throw new IllegalArgumentException("#liveedges "+liveEdges+" != observed dense nonzero edge count "+numEdges);
		}
		assert(!inferenceOnly || checkInference()) : "Parsed inference cells must match their local dense/sparse header";
	}

	/**
	 * Reads sparse C/W weight rows plus I literal or delta-A48 index rows, or H
	 * historical nibble bitsets. Weight rows own activation type, bias, weight
	 * arrays and deltas; input rows own indexed connectivity. Reverse output sets
	 * are rebuilt after all rows.
	 */
	private void parseEdgesSparse(){
		assert(concise);
		pos=posFirstEdge;
		long numEdges=0;

		int numCells=(int) simd.Vector.sum(dims);
		LineParser2 lp=new LineParser2(delimiter);
		FloatList weights=new FloatList();
		IntList inputs=new IntList();

		while(pos<lines.size()){
			byte[] line=lines.get(pos);

			if(line.length<1){
				//ignore
			}else if(Tools.startsWith(line, "##")){
				//ignore
			}else if(Tools.startsWith(line, 'C') || Tools.startsWith(line, 'W')){

				lp.set(line);
				lp.setBounds(0, 0);
				int cid=lp.parseInt();
//				assert(false) : cid;
				String s=lp.parseString();
				final Function function=parseFunction(s);
				Cell c=net.list.get(cid);
				//Assertion-only validation: duplicate sparse weight rows reach this check.
				assert(c.weights==null);
				c.function=function;

				final float bias=a48 ? lp.parseFloatA48() : lp.parseFloat();
				if(weightBits<32 && !Float.isFinite(bias)){throw new IllegalArgumentException("Nonfinite bias in a reduced-precision network");}
				c.setBias(bias, true);
				weights.clear();
				while(lp.hasMore()){
					weights.add(weightBits<32 ? lp.parseFloatA48Truncated(weightBits) : a48 ? lp.parseFloatA48() : lp.parseFloat());
				}
				c.weights=weights.toArray();
				c.deltas=new float[c.weights.length];
				assert(c.inputs==null || c.inputs.length==c.weights.length) :
					c.layer+", "+c.lpos+", "+c.inputs.length+", "+c.weights.length+"\n"+Arrays.toString(c.inputs);
			}else if(Tools.startsWith(line, 'I')){
				lp.set(line);
				lp.setBounds(0, 0);
				int cid=lp.parseInt();
				Cell c=net.list.get(cid);
				//Assertion-only validation: duplicate sparse input rows reach this check.
				assert(c.inputs==null);
				inputs.clear();
				if(sparseEncoding==SPARSE_DELTA_A48){
					int prev=-1;
					while(lp.hasMore()){
						prev=parseInputDelta(lp, c, prev);
						inputs.add(prev);
					}
				}else{
					if(c.layer<1){throw new IllegalArgumentException("Sparse inputs cannot target input-layer cell "+cid);}
					final int width=dims[c.layer-1];
					int previous=-1;
					while(lp.hasMore()){
						final int input=lp.parseInt();
						// Ordered unique inputs keep transposeSparse aligned and make full rows identity maps.
						if(input<=previous || input>=width){
							throw new IllegalArgumentException("Legacy sparse inputs must be strictly increasing within previous layer: cell="+
									cid+", input="+input+", previous="+previous+", width="+width);
						}
						inputs.add(input);
						previous=input;
					}
				}
				c.inputs=inputs.toArray();
//				for(int i=0; i<c.inputs.length; i++) {c.inputs[i]-=c.prevLayerStart;}
				assert(c.weights==null || c.inputs.length==c.weights.length);
			}else if(Tools.startsWith(line, 'H')){

				lp.set(line);
				lp.setBounds(0, 0);
				int cid=lp.parseInt();
				Cell c=net.list.get(cid);
				//Assertion-only validation: duplicate sparse hex input rows reach this check.
				assert(c.inputs==null);
				lp.advance();
				c.inputs=CellNet.fromHex(line, lp.a());
				assert(c.weights==null || c.inputs.length==c.weights.length);
			}else{
				if(line[0]=='N'){throw new IllegalArgumentException("N records require #noderows biasfirst");}
				//Assertion-only validation: unsupported sparse edge rows reach this check.
				assert(false) : new String(line);
			}
			pos++;
		}
		CellNet.makeOutputSets(net.net);
		assert(inferenceOnly ? checkInference() : net.check()) : "Parsed cells must match their network representation";
	}

	/**
	 * Reads A48 node rows containing one bias sentinel, sorted input indices and
	 * paired weights. These rows deliberately use exceptions for malformed fields
	 * so a bad reduced-precision model cannot depend on assertions being enabled.
	 */
	private void parseNodeRows(){
		final LineParser2 lp=new LineParser2(delimiter);
		long observedEdges=0;
		for(pos=posFirstEdge; pos<lines.size(); pos++){
			final byte[] line=lines.get(pos);
			if(line.length==0 || Tools.startsWith(line, "##")){continue;}
			if(line[0]!='N'){throw new IllegalArgumentException("Expected N record under #noderows");}
			int terms=1;
			for(int i=0; i<line.length; i++){
				if(line[i]==' '){
					if(i==0 || i==line.length-1 || line[i-1]==' '){throw new IllegalArgumentException("Empty node field");}
					terms++;
				}
			}
			if(terms<4 || (terms&1)!=0){throw new IllegalArgumentException("Node index and weight groups must be equal length");}
			final int count=(terms-4)/2;
			lp.set(line); lp.setBounds(0, 0);
			final int cid=parseNodeInteger(lp);
			if(cid<1 || cid>=net.list.size()){throw new IllegalArgumentException("Node ID outside network: "+cid);}
			final Cell cell=net.list.get(cid);
			if(cell.layer<1 || cell.weights!=null || cell.inputs!=null){throw new IllegalArgumentException("Duplicate or input-layer node: "+cid);}
			final Function function=parseFunction(lp.parseString());
			lp.advance();
			if(lp.currentFieldLength()!=2 || line[lp.a()]!='-' || line[lp.a()+1]!='1'){
				throw new IllegalArgumentException("First node index must be the -1 bias sentinel");
			}
			final int width=dims[cell.layer-1];
			if(count>width){throw new IllegalArgumentException("Too many node inputs for previous layer");}
			final int[] inputs=new int[count];
			int previous=-1;
			for(int i=0; i<count; i++){
				final int input=sparseEncoding==SPARSE_DELTA_A48 ? parseInputDelta(lp, cell, previous) : parseNodeInteger(lp);
				if(input<=previous || input>=width){throw new IllegalArgumentException("Node inputs must be ordered within previous layer");}
				inputs[i]=previous=input;
			}
			final float bias=parseNodeFloat(lp, 32);
			final float[] weights=new float[count];
			for(int i=0; i<count; i++){weights[i]=parseNodeFloat(lp, weightBits);}
			if(lp.hasMore()){throw new IllegalArgumentException("Extra node fields after weights");}
			cell.function=function; cell.setBias(bias, true);
			cell.inputs=inputs; cell.weights=weights; cell.deltas=new float[count];
			observedEdges+=count;
		}
		for(int layer=1; layer<net.layers; layer++){
			for(Cell cell:net.net[layer]){
				if(cell.weights==null){throw new IllegalArgumentException("Missing node record for cell "+cell.id());}
			}
		}
		if(observedEdges!=parseLiveEdges(edgeHeader)){throw new IllegalArgumentException("Node edge count differs from #edges");}
		CellNet.makeOutputSets(net.net);
		assert(checkInference()) : "Complete node records must satisfy sparse layer geometry";
	}

	/** Parses nonnegative decimal node IDs/inputs with digit and overflow exceptions. */
	private static int parseNodeInteger(final LineParser2 lp){
		lp.advance();
		if(lp.currentFieldLength()<1){throw new IllegalArgumentException("Empty node integer");}
		int value=0;
		for(int i=lp.a(); i<lp.b(); i++){
			final int digit=lp.line()[i]-'0';
			if(digit<0 || digit>9 || value>(Integer.MAX_VALUE-digit)/10){throw new IllegalArgumentException("Invalid or overflowing node integer");}
			value=value*10+digit;
		}
		return value;
	}

	/** Parses finite A48 node weights/biases with bounded unsigned payloads, including exact signed zero. */
	private static float parseNodeFloat(final LineParser2 lp, final int precision){
		lp.advance();
		final int length=lp.currentFieldLength();
		if(length<1 || length>(precision+5)/6){throw new IllegalArgumentException("Invalid node A48 field length");}
		long bits=0;
		for(int i=lp.a(); i<lp.b(); i++){
			final int digit=lp.line()[i]-48;
			if(digit<0 || digit>63){throw new IllegalArgumentException("Invalid node A48 symbol");}
			bits=(bits<<6)|digit;
		}
		if((bits>>>precision)!=0){throw new IllegalArgumentException("Overflowing node A48 value");}
		final float value=Float.intBitsToFloat((int)(bits<<(32-precision)));
		if(!Float.isFinite(value)){throw new IllegalArgumentException("Nonfinite node parameter");}
		return value;
	}

	/**
	 * Asserts that every parsed row matches this parser's header mode and local
	 * geometry for isolated inference or complete node-row loads.
	 */
	private boolean checkInference(){
		for(int layer=1; layer<net.layers; layer++){
			for(Cell cell:net.net[layer]){
				assert(cell.weights!=null && cell.function!=null && (dense==(cell.inputs==null))) :
					"Inference weights/function/index representation differs from parsed header at layer "+layer;
				assert(cell.deltas==null || cell.deltas.length==cell.weights.length) : "Parsed gradient width differs from weights";
				assert(dense ? cell.weights.length==dims[layer-1] : cell.inputs.length==cell.weights.length) :
					"Inference input width differs from parsed edge count at layer "+layer;
			}
		}
		return true;
	}

	/** Instance dispatch preserves this net's dense/sparse header mode. */
	private static final class ParsedInferenceNet extends CellNet{
		ParsedInferenceNet(int[] dims, long seed, float density, float density1, int blockSize,
				ArrayList<String> commands, boolean dense_){
			super(dims, seed, density, density1, blockSize, commands, dense_);
		}
		@Override public float feedForward(){return dense ? feedForwardDense() : feedForwardSparse();}
	}

	/** Checks whether another input row remains at the current parser position. */
	boolean hasMore(){
		return pos<lines.size();
	}

	/** Returns the next input row and advances, or null at EOF. */
	byte[] nextLine(){
		if(pos>=lines.size()){return null;}
		byte[] line=lines.get(pos);
		pos++;
		return line;
	}

	/** Source filename for the parsed CellNet */
	String fname;
	/** Lines from the CellNet configuration file */
	final ArrayList<byte[]> lines;
	/** The parsed CellNet neural network */
	private final CellNet net;
	/** Inference construction never writes or depends on global network representation. */
	private final boolean inferenceOnly;
	/** Random seed used for network initialization */
	long seed;
//	long annealSeed=-1;
	/** Network connection density (1.0 = fully connected) */
	float density=1f;
	/** First layer connection density */
	float density1=0f;
	/** Block size for edge processing */
	int edgeBlockSize=1;
	/** Total edge count (unused) */
	int edges=0;//unused
	/** Live edge count required when dense zeroes are absent. */
	long liveEdges=-1;
	/** Number of training epochs completed */
	long epochs=0;
	/** Number of training samples processed */
	long samples=0;
	/** File format version number */
	int version;
	/** Number of network layers */
	int layers=-1;
	/** Whether the format uses concise representation */
	boolean concise=false;
	/** Whether to use dense weight storage (true) or sparse (false) */
	boolean dense=true;
	/** Read coding: initialized from CellNet.codingA48In (the default when a .bbnet has no #coding header); a #coding header overrides this */
	boolean a48=CellNet.codingA48In;
	/** Explicit reduced edge precision; biases and normalization keep their32-bit format. */
	private int weightBits=32, codingHeaders=0;
	private boolean weightBitsSeen=false, codingKeyValid=true;
	private boolean zeroAbsentSeen=false, zeroAbsent=false, liveEdgesSeen=false;
	private int sparseEncoding=SPARSE_LITERAL;
	private boolean nodeRows=false;
	private byte[] edgeHeader;
	private int edgeHeaderCount=0;
	/** Dimensions (neuron counts) for each layer */
	int[] dims;
	/** Exact A48 input preprocessing, independent of edge-weight coding. */
	private float[] inputMean, inputInverseStd;
	private float inputClip;
	private int normalizationDeclarations;
	/** Current parsing position in the line list */
	int pos=0;
	/** Classification threshold cutoff value */
	float cutoff=0.5f;
	/** Unrecognized ##key value header lines, accumulated during parseHeader() then applied to the net via
	 *  setTag() once it is constructed. */
	LinkedHashMap<String,String> tags=new LinkedHashMap<String,String>();
	private final LinkedHashMap<String,Function> parsedFunctions=new LinkedHashMap<String,Function>();
	/** Stored performance metrics read from the header (defaults match CellNet's, so an absent line is a no-op). */
	float fpr=999, fnr=999, err=999, wer=999;
	/** Stored training-stats line (##stats content), or null if absent. */
	String stats=null;
	/** Position of the first edge/weight line in the file */
	final int posFirstEdge;
	/** Command lines used to generate this network */
	ArrayList<String> commands=new ArrayList<String>();

	/** Delimiter character used for parsing (space) */
	public static final byte delimiter=' ';
	private static final int SPARSE_LITERAL=0, SPARSE_DELTA_A48=1;

	/*--------------------------------------------------------------*/
	/*----------------           Parsing            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Extracts string value after the first delimiter in a line.
	 * @param line Line to parse
	 * @return String portion after delimiter
	 */
	private static String parseString(byte[] line){
		int idx=Tools.indexOf(line, delimiter);
		String s=new String(line, idx+1, line.length-idx-1);
		return s;
	}

	/** Reads a critical normalization array without allocating a String per field. */
	private void parseClippedNormalization(final byte[] line){
		final String key="#inputinversestd_clipped_a48";
		if(line.length<=key.length() || line[key.length()]!=' '){
			throw new IllegalArgumentException("Malformed clipped inverse deviation header");
		}
		final LineParser2 parser=new LineParser2(delimiter);
		parser.set(line); parser.advance();
		inputClip=parseNormalizationFloat(parser);
		if(!Float.isFinite(inputClip) || inputClip<=0){throw new IllegalArgumentException("Clipped input bound must be finite and positive");}
		final FloatList values=new FloatList();
		while(parser.hasMore()){values.add(parseNormalizationFloat(parser));}
		if(values.size==0){throw new IllegalArgumentException("Missing clipped input inverse deviations");}
		inputInverseStd=values.toArray();
	}

	/** Checks the full unsigned32-bit A48 payload before converting it to float bits. */
	private static float parseNormalizationFloat(final LineParser2 parser){
		if(!parser.hasMore()){throw new IllegalArgumentException("Missing clipped normalization value");}
		parser.advance();
		final int length=parser.currentFieldLength();
		if(length<1 || length>6){throw new IllegalArgumentException("Clipped normalization requires one to six A48 symbols");}
		long bits=0;
		for(int i=parser.a(); i<parser.b(); i++){
			final int symbol=parser.line()[i]-48;
			if(symbol<0 || symbol>63){throw new IllegalArgumentException("Invalid clipped normalization A48 symbol");}
			bits=(bits<<6)|symbol;
		}
		if(bits>0xffffffffL){throw new IllegalArgumentException("Clipped normalization A48 value exceeds32 bits");}
		return Float.intBitsToFloat((int)bits);
	}

	/** Reads a legacy critical normalization array without changing its parsing contract. */
	private static float[] parseNormalization(byte[] line){
		assert(line!=null && line.length>0) : "Normalization parser requires a nonempty header line";
		final LineParser2 parser=new LineParser2(delimiter);
		parser.set(line);
		parser.advance(); //Skip the critical header name.
		final FloatList values=new FloatList();
		while(parser.hasMore()){values.add(parser.parseFloatA48());}
		if(values.size==0){throw new IllegalArgumentException("Empty input normalization header");}
		return values.toArray();
	}

	/**
	 * Extracts float value after the first delimiter in a line.
	 * @param line Line to parse
	 * @return Float value after delimiter
	 */
	private static float parseFloat(byte[] line){
		int idx=Tools.indexOf(line, delimiter);
		return Parse.parseFloat(line, idx+1, line.length);
	}

	/** Counts nonzero edge weights for #zeroabsent/#liveedges validation. */
	private static int countNonzero(final float[] weights){
		int sum=0;
		for(float w:weights){sum+=(w==0 ? 0 : 1);}
		return sum;
	}

	/** Reads the critical dense-zero contract without treating an empty value as true. */
	private static boolean parseZeroAbsent(final byte[] line){
		final String s=parseString(line).trim();
		if(s.equals("1") || s.equalsIgnoreCase("t") || s.equalsIgnoreCase("true")){return true;}
		if(s.equals("0") || s.equalsIgnoreCase("f") || s.equalsIgnoreCase("false")){return false;}
		throw new IllegalArgumentException("Malformed #zeroabsent value: "+s);
	}

	/** Reads a nonnegative critical live-edge count with digit and overflow checks. */
	private static long parseLiveEdges(final byte[] line){
		final String s=parseString(line).trim();
		if(s.length()<1){throw new IllegalArgumentException("Malformed empty #liveedges header");}
		long value=0;
		for(int i=0; i<s.length(); i++){
			final char c=s.charAt(i);
			if(c<'0' || c>'9'){throw new IllegalArgumentException("Malformed #liveedges value: "+s);}
			final int digit=c-'0';
			if(value>(Long.MAX_VALUE-digit)/10){
				throw new IllegalArgumentException("Overflowing #liveedges value: "+s);
			}
			value=value*10+digit;
		}
		return value;
	}

	/** Reads one space-delimited delta-A48 sparse input and returns the decoded absolute input ID. */
	private static int parseInputDelta(final LineParser2 lp, final Cell c, final int prev){
		lp.advance();
		final int length=lp.currentFieldLength();
		if(length<1 || length>6){
			throw new IllegalArgumentException("Malformed delta-A48 input length for cell "+c.id()+": "+length);
		}
		if(length>1 && lp.line()[lp.a()]=='0'){
			throw new IllegalArgumentException("Nonminimal delta-A48 input for cell "+c.id());
		}
		long delta=0;
		for(int i=lp.a(), lim=lp.b(); i<lim; i++){
			final int x=lp.line()[i]-48;
			if(x<0 || x>63){
				throw new IllegalArgumentException("Malformed delta-A48 byte "+lp.line()[i]+" for cell "+c.id());
			}
			delta=(delta<<6)|x;
			if(delta>Integer.MAX_VALUE){
				throw new IllegalArgumentException("Overflowing delta-A48 input for cell "+c.id());
			}
		}
		final long input=((long)prev)+delta+1;
		final int width=c.id()-c.lpos-c.prevLayerStart;
		if(input>Integer.MAX_VALUE || input>=width){
			throw new IllegalArgumentException("Delta-A48 input "+input+" outside width "+width+" for cell "+c.id());
		}
		return (int)input;
	}

	/**
	 * Extracts integer value after the first delimiter in a line.
	 * @param line Line to parse
	 * @return Integer value after delimiter
	 */
	private static int parseInt(byte[] line){
		int idx=Tools.indexOf(line, delimiter);
		return Parse.parseInt(line, idx+1, line.length);
	}

	/**
	 * Extracts long value after the first delimiter in a line.
	 * @param line Line to parse
	 * @return Long value after delimiter
	 */
	private static long parseLong(byte[] line){
		int idx=Tools.indexOf(line, delimiter);
		return Parse.parseLong(line, idx+1, line.length);
	}

	/**
	 * Parses a delimited line into an array of integers.
	 *
	 * @param line Line containing delimited integer values
	 * @param delimiter Character separating values
	 * @param parseTitle If true, skips the first field as a title
	 * @return Array of parsed integer values
	 */
	public static int[] parseIntArray(final byte[] line, final byte delimiter, boolean parseTitle){
		int a=0, b=0;
		IntList list=new IntList(3);

		if(parseTitle){
			while(b<line.length && line[b]!=delimiter){b++;}
			assert(b>a) : "Missing Title: "+new String(line);
			b++;
			a=b;
		}

		while(a<line.length){
			while(b<line.length && line[b]!=delimiter){b++;}
			assert(b>a) : "Missing element "+list.size+": '"+new String(line)+"'";
			int x=Parse.parseInt(line, a, b);
//			assert(x>0) : new String(line);
			list.add(x);
			b++;
			a=b;
		}
		return list.toArray();
	}


}
