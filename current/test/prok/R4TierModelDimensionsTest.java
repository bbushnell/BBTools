package test.prok;

import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.TimeUnit;

import fileIO.ByteFile;
import ml.Cell;
import ml.CellNet;
import ml.CellNetParser;
import prok.R4LogTierFeatures;
import prok.R4PortableTierManifest;
import prok.R4StartChooser;
import shared.Tools;
import structures.ByteBuilder;

/**
 * Checks original, physically narrowed and wrong-input models through both tier loaders.
 * The K4 parent and child are actual exported artifacts; other tiers are sparse fixtures.
 * Both chooser manifest formats are exercised; the exported child has narrower hidden layers.
 * Malformed inputs check dimension and BBNet header rejection.
 *
 * @author Brian Bushnell, Fischl
 */
public final class R4TierModelDimensionsTest {

	/**
	 * The childdims argument is bound to the completed native fold receipt by the run recipe.
	 * Loads the K4 parent and folded child and runs the manifest cases.
	 * @param args {@code original}, {@code child}, {@code childdims} from the fold receipt,
	 *     and a new {@code out} directory. Optional {@code logmoments} enables the package checks.
	 * @throws Exception if a model cannot be loaded or a fixture cannot be built
	 */
	public static void main(final String[] args) throws Exception{
		String original=null, child=null, output=null, childDims=null, moments=null;
		for(String arg:args){
			final int equals=arg.indexOf('=');
			check(equals>0 && equals<arg.length()-1, "Expected flag=value: "+arg);
			final String a=arg.substring(0, equals), b=arg.substring(equals+1);
			if(a.equalsIgnoreCase("original")){
				check(original==null, "Repeated original");
				original=b;
			}else if(a.equalsIgnoreCase("child")){
				check(child==null, "Repeated child");
				child=b;
			}else if(a.equalsIgnoreCase("out")){
				check(output==null, "Repeated out");
				output=b;
			}else if(a.equalsIgnoreCase("childdims")){
				check(childDims==null, "Repeated childdims");
				childDims=b;
			}else if(a.equalsIgnoreCase("logmoments")){
				check(moments==null, "Repeated logmoments");
				moments=b;
			}else{throw new IllegalArgumentException("Unknown flag: "+a);}
		}
		check(original!=null && child!=null && output!=null && childDims!=null,
			"Require original=<K4.bbnet> child=<folded.bbnet> childdims=<sealed dimensions> out=<new directory>");
		final Path parent=Paths.get(original).toRealPath(), narrowed=Paths.get(child).toRealPath();
		final int[] expected=parseDimensions(childDims);
		check(expected.length==6 && expected[0]==429 && expected[5]==4, "The released child must retain K4 input/output");
		final int[] parentDims={429,768,384,192,96,4};
		for(int i=1; i<5; i++){
			check(expected[i]>0 && expected[i]<=parentDims[i], "A folded layer retains between one and its original node count");
		}
		check(!Arrays.equals(expected, parentDims), "The narrowed fixture must actually remove nodes");
		final CellNet parentNet=CellNetParser.load(parent.toString(), false);
		final CellNet childNet=CellNetParser.load(narrowed.toString(), false);
		check(Arrays.equals(parentNet.dims, parentDims), "Original parent geometry changed");
		check(Arrays.equals(childNet.dims, expected), "Exported child differs from the sealed native dimensions");
		strictParent(parentNet, 4, parent);
		reject("Original tier dimensions: expected", ()->strictParent(childNet, 4, narrowed));
		final Path root=Files.createDirectory(Paths.get(output).toAbsolutePath());
		checkCase(root.resolve("original"), parent, parentDims, false, moments);
		checkCase(root.resolve("narrowed"), narrowed, expected, false, moments);
		checkCase(root.resolve("wrong-input"), narrowed, expected, true, moments);
		if(moments!=null){System.out.println("R4_STANDARD_LOG_PACKAGES_PASS packages=4");}
		System.out.println("R4_TIER_MODEL_DIMENSIONS_PASS checks="+checks+" child="+Arrays.toString(expected));
	}

	/*--------------------------------------------------------------*/
	/*----------------         Loader cases        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Exercise actual v1 loading, v2 export/reload and v2 rejection with the same model inputs.
	 * The malformed case advertises the valid K4 width and checks that both
	 * loaders reject the model's smaller input layer.
	 */
	private static void checkCase(final Path root, final Path k4, final int[] expected,
			final boolean wrongInput, final String moments) throws Exception{
		Files.createDirectory(root);
		final Path[] models=new Path[TIERS.length];
		for(int i=0; i<TIERS.length; i++){
			final int tier=TIERS[i];
			models[i]=root.resolve("slot"+tier+".bbnet");
			if(i==0 && !wrongInput){Files.copy(k4, models[i], StandardCopyOption.COPY_ATTRIBUTES);}
			else{
				final int[] dims=i==0 ? expected.clone() : new int[]{107*tier+1,768,384,192,96,tier};
				if(i==0){dims[0]--;}
				writeSparseModel(models[i], dims, "Dimensions:log:"+tier+":fixture");
			}
		}
		final Path direct=manifest(root, models, false);
		if(wrongInput){
			reject("expected [429, positive, positive, positive, positive, 4], found [428,",
				()->load(direct));
			final Path portable=manifest(root, models, true);
			reject("expected [429, positive, positive, positive, positive, 4], found [428,",
				()->load(portable));
			return;
		}
		final CellNet[] directNets=load(direct);
		final Path destination=root.resolve("portable");
		final List<String> args=new ArrayList<String>();
		args.add("out="+destination); args.add("modelset=Dimensions"); args.add("revision=fixture");
		for(int i=0; i<TIERS.length; i++){
			args.add("slot"+(TIERS[i]<10 ? "0" : "")+TIERS[i]+"="+models[i]);
		}
		R4PortableTierManifest.main(args.toArray(new String[0]));
		final CellNet[] portableNets=load(destination.resolve("MODELS.tsv"));
		check(directNets.length==TIERS.length && portableNets.length==TIERS.length, "Both loaders must retain all six tiers");
		for(int i=0; i<TIERS.length; i++){
			final CellNet source=CellNetParser.load(models[i].toString(), false);
			compare(source, directNets[i]); compare(source, portableNets[i]);
			if(i>0 || Arrays.equals(expected, new int[]{429,768,384,192,96,4})){
				strictParent(directNets[i], TIERS[i], models[i]);
			}
		}
		check(Arrays.equals(directNets[0].dims, expected) && Arrays.equals(portableNets[0].dims, expected),
			"Both loaded K4 models must keep the sealed dimensions");
		checkUnsupportedVersions(root, destination.resolve("models/slot04/model.bbnet"));
		if(moments!=null){checkStandardPackages(root, models, directNets, args, moments);}
	}

	/**
	 * The actual portable loader must reject unsupported versions before invoking CellNetParser.
	 * Checks unsupported BBNet versions and metadata headers before parsing.
	 */
	private static void checkUnsupportedVersions(final Path root, final Path accepted) throws Exception{
		final ArrayList<byte[]> rows=ByteFile.toLines(accepted.toString());
		final Method method=R4PortableTierManifest.class.getDeclaredMethod("loadModel",
			Path.class, BasicFileAttributes.class, String.class, int.class);
		for(final String version:new String[]{"0", "2", "99", "metadata-v1"}){
			final boolean metadata=version.equals("metadata-v1");
			final ByteBuilder text=new ByteBuilder();
			int versions=0;
			for(final byte[] row:rows){
				if(Tools.startsWith(row, "#version ")){
					versions++;
					text.append("#version ").append(metadata ? "1" : version).nl();
					if(metadata){text.append("#a48metadata 0 0 0 0 0 0 0\n");}
				}else{text.append(row).nl();}
			}
			check(versions==1, "Negative version cases must mutate one validated v1 declaration");
			final Path invalid=root.resolve("unsupported-"+version+".bbnet");
			Files.write(invalid, text.toBytes(), StandardOpenOption.CREATE_NEW);
			final BasicFileAttributes attributes=Files.readAttributes(invalid, BasicFileAttributes.class);
			reject("Portable tier ID or model schema differs", ()->
				invoke(method, invalid, attributes, "Dimensions:log:4:fixture", 4));
		}
		System.out.println("R4_STANDARD_V1_VERSION_GUARD_PASS rejected=4");
	}

	/**
	 * Exercise unchanged-row and explicit float32 exports with the same accepted LOG moments.
	 */
	private static void checkStandardPackages(final Path root, final Path[] sources, final CellNet[] sourceNets,
			final List<String> originalArgs, final String moments) throws Exception{
		check(sources.length==TIERS.length && sourceNets.length==TIERS.length,
			"Standard package comparison needs every source tier in manifest order");
		final R4LogTierFeatures.Normalizer expected=R4LogTierFeatures.readNormalizer(moments, 100);
		for(int precision : new int[]{0,32}){
			final Path destination=root.resolve("standard-moments-"+precision);
			final List<String> args=new ArrayList<String>(originalArgs);
			args.set(0, "out="+destination);
			args.add("logmoments="+moments);
			if(precision!=0){args.add("a48weightbits="+precision);}
			R4PortableTierManifest.main(args.toArray(new String[0]));
			final CellNet[] loaded=load(destination.resolve("MODELS.tsv"));
			check(loaded.length==TIERS.length, "Standard package dropped a tier");
			for(int i=0; i<TIERS.length; i++){
				final String slot="slot"+(TIERS[i]<10 ? "0" : "")+TIERS[i];
				final Path model=destination.resolve("models/"+slot+"/model.bbnet"+(precision==0 ? "" : ".gz"));
				checkStandardRows(sources[i], model, precision==0);
				compare(sourceNets[i], loaded[i]);
			}
			final R4LogTierFeatures.Normalizer actual=R4LogTierFeatures.readNormalizer(
				destination.resolve("log.moments.tsv.gz").toString(), 100);
			for(int i=0; i<R4LogTierFeatures.WIDTH; i++){
				// The existing reader restores the exact all-missing SD floor after float32 decoding.
				final double sd=expected.count(i)==0 && expected.sd(i)==.001 ? .001 : (double)(float)expected.sd(i);
				check(actual.count(i)==expected.count(i)
					&& Double.doubleToRawLongBits(actual.mean(i))==Double.doubleToRawLongBits((double)(float)expected.mean(i))
					&& Double.doubleToRawLongBits(actual.sd(i))==Double.doubleToRawLongBits(sd),
					"Packaging changed the existing LOG moment conversion at column "+i);
			}
		}
		// Version rejection precedes payload parsing; no private-format model needs to be assembled.
		int rejected=0;
		for(final boolean metadata:new boolean[]{false,true}){
			final String variant=metadata ? "metadata-v1" : "version2";
			final Path privateModel=root.resolve("private-"+variant+".bbnet");
			final String header=metadata ? "##bbnet\n#version 1\n#a48metadata 0 0 0 0 0 0 0\n" :
				"##bbnet\n#version 2\n";
			Files.write(privateModel, header.getBytes(StandardCharsets.US_ASCII), StandardOpenOption.CREATE_NEW);
			for(final int precision:new int[]{0,32}){
				final List<String> invalid=new ArrayList<String>(originalArgs);
				invalid.set(0, "out="+root.resolve("reject-export-"+variant+"-"+precision));
				invalid.set(3, "slot04="+privateModel);
				invalid.add("logmoments="+moments);
				if(precision!=0){invalid.add("a48weightbits="+precision);}
				reject("Unchanged tier export requires standard BBNet v1 input",
					()->R4PortableTierManifest.main(invalid.toArray(new String[0])));
				rejected++;
			}
		}
		check(rejected==4, "Both unsupported headers must be rejected by row-copy and float32 export");
		System.out.println("R4_STANDARD_V1_EXPORT_GUARD_PASS rejected="+rejected);
	}

	/** Require standard headers; row-copy packaging must preserve every body and affine byte. */
	private static void checkStandardRows(final Path source, final Path output, final boolean exactRows){
		final ArrayList<byte[]> rows=ByteFile.toLines(output.toString());
		int versions=0;
		for(byte[] row : rows){
			if(Tools.startsWith(row, "#version ")){
				versions++;
				check(Arrays.equals(row, "#version 1".getBytes(StandardCharsets.US_ASCII)),
					"Portable network must use the ordinary CellNet v1 schema");
			}
			check(!Tools.startsWith(row, "#a48metadata"), "Portable network must not carry private A48 metadata");
		}
		check(versions==1, "Portable network needs exactly one version declaration");
		if(exactRows){
			final List<byte[]> before=parameterRows(ByteFile.toLines(source.toString())), after=parameterRows(rows);
			check(before.size()==after.size(), "Row-copy export changed the number of parameter rows");
			for(int i=0; i<before.size(); i++){
				check(Arrays.equals(before.get(i), after.get(i)), "Row-copy export changed parameter/affine row "+i);
			}
		}
	}

	/** Keep ordered model body and input affine declarations, excluding descriptive metadata. */
	private static List<byte[]> parameterRows(final List<byte[]> rows){
		final List<byte[]> selected=new ArrayList<byte[]>();
		for(byte[] row : rows){
			if(row.length>0 && (row[0]!='#' || Tools.startsWith(row, "#inputmean_a48 ") ||
					Tools.startsWith(row, "#inputinversestd_a48 "))){selected.add(row);}
		}
		check(!selected.isEmpty(), "Exact-row comparison needs actual model parameters");
		return selected;
	}

	/** Read through the same private dispatcher used by the chooser constructor. */
	private static CellNet[] load(final Path manifest) throws Exception{
		final Method method=R4StartChooser.class.getDeclaredMethod("readTierModels",
			R4StartChooser.Arm.class, String.class, String[].class);
		return (CellNet[])invoke(method, R4StartChooser.Arm.LOG_TIERS, manifest.toString(), null);
	}

	/** Original-parent checks must not silently become narrowed-model acceptance checks. */
	private static void strictParent(final CellNet net, final int tier, final Path path) throws Exception{
		final Method method=R4StartChooser.class.getDeclaredMethod("validateOriginalTierModel",
			CellNet.class, int.class, int.class, Path.class);
		invoke(method, net, tier, 107*tier+1, path);
	}

	/** Unwrap the real loader failure so negative fixtures verify its diagnostic. */
	private static Object invoke(final Method method, final Object... args) throws Exception{
		method.setAccessible(true);
		try{return method.invoke(null, args);}
		catch(InvocationTargetException e){
			if(e.getCause() instanceof Exception){throw (Exception)e.getCause();}
			throw e;
		}
	}

	/**
	 * Compare topology, every affine/parameter/activation word, then exercise inference scratch.
	 * Activation words are function-type identifiers, not transient inference activations.
	 * Also checks for finite inference output.
	 */
	private static void compare(final CellNet source, final CellNet loaded){
		check(source.dense==loaded.dense && Arrays.equals(source.dims, loaded.dims)
			&& source.countEdges()==loaded.countEdges(), "Tier loading changed shape or connectivity");
		check(Arrays.equals(source.inputMeanCopy(), loaded.inputMeanCopy())
			&& Arrays.equals(source.inputInverseStdCopy(), loaded.inputInverseStdCopy())
			&& source.inputClip()==loaded.inputClip(), "Tier loading changed explicit affine");
		for(int layer=1; layer<source.layers; layer++){
			for(int row=0; row<source.dims[layer]; row++){
				final Cell a=source.net[layer][row], b=loaded.net[layer][row];
				check(a.function.type()==b.function.type() && Arrays.equals(a.inputs, b.inputs)
					&& Arrays.equals(a.weights, b.weights)
					&& Float.floatToRawIntBits(a.bias())==Float.floatToRawIntBits(b.bias()),
					"Tier loading changed ordered node parameters at "+layer+"/"+row);
			}
		}
		final CellNet inference=loaded.copyDenseForInference();
		inference.applyInput(new float[inference.numInputs()]); inference.feedForward();
		for(int i=0; i<inference.numOutputs(); i++){
			check(Float.isFinite(inference.getOutput(i)), "Loaded tier must produce finite outputs");
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------          Fixtures           ----------------*/
	/*--------------------------------------------------------------*/

	/** Write a valid sparse model; its one edge per node keeps these shape fixtures small. */
	private static void writeSparseModel(final Path path, final int[] dims, final String id) throws IOException{
		check(dims.length==6 && dims[0]>0, "Fixture requires six positive model widths");
		final ByteBuilder text=new ByteBuilder("##bbnet\n#version 1\n#concise\n#sparse\n#layers 6\n#dims");
		int edges=0;
		for(int i=0; i<dims.length; i++){
			check(dims[i]>0, "Fixture layer cannot be empty"); text.space().append(dims[i]);
			if(i>0){edges+=dims[i];}
		}
		text.nl().append("#seed 1\n#blocksize 1\n#edges ").append(edges).nl();
		text.append("##normalization explicit-input\n##mean_sd_folded false\n##bbgap_model_id ").append(id).nl();
		text.append("#inputmean_a48");
		for(int i=0; i<dims[0]; i++){text.space().appendFloatA48(0);}
		text.nl().append("#inputinversestd_a48");
		for(int i=0; i<dims[0]; i++){text.space().appendFloatA48(1);}
		text.nl();
		int cell=dims[0]+1;
		for(int layer=1; layer<dims.length; layer++){
			for(int i=0; i<dims[layer]; i++, cell++){
				text.append('C').append(cell).space().append(layer==5 ? "RSLOG" : (i&1)==0 ? "SIG" : "TANH")
					.append(" 0 0.125\nI").append(cell).append(" 0\n");
			}
		}
		Files.write(path, text.toBytes());
	}

	/** The manifest advertises the fixed input/head contract even for the malformed K4 fixture. */
	private static Path manifest(final Path root, final Path[] models, final boolean portable) throws IOException{
		final StringBuilder text=new StringBuilder("#r4_tier_models\tversion=").append(portable ? 2 : 1)
			.append("\tgeometry=log\tnormalization=explicit-input");
		if(portable){text.append("\tmodel_set=Dimensions");}
		text.append("\nslots\tinputs\toutputs\tmodel\tmodel_bytes\t").append(portable ? "model_id" : "model_mtime_ns").append('\n');
		for(int i=0; i<TIERS.length; i++){
			final int tier=TIERS[i];
			text.append(tier).append('\t').append(107*tier+1).append('\t').append(tier).append('\t')
				.append(portable ? models[i].getFileName() : models[i]).append('\t').append(Files.size(models[i])).append('\t');
			if(portable){text.append("Dimensions:log:").append(tier).append(":fixture");}
			else{text.append(Files.getLastModifiedTime(models[i]).to(TimeUnit.NANOSECONDS));}
			text.append('\n');
		}
		return Files.write(root.resolve(portable ? "portable.tsv" : "direct.tsv"), text.toString().getBytes(StandardCharsets.US_ASCII));
	}

	/** Parse the actual native receipt's dimensions supplied by the frozen qualification recipe. */
	private static int[] parseDimensions(final String text){
		final String[] fields=text.split(",", -1);
		final int[] dims=new int[fields.length];
		for(int i=0; i<fields.length; i++){dims[i]=Integer.parseInt(fields[i]);}
		return dims;
	}

	/** Verify failure by the loader's own expected/found message, not a generic parser crash. */
	private static void reject(final String expected, final Checked action) throws Exception{
		try{action.run();}
		catch(IOException e){check(e.getMessage().contains(expected), "Wrong rejection: "+e); return;}
		throw new AssertionError("Expected rejection: "+expected);
	}

	private interface Checked {void run() throws Exception;}

	private static void check(final boolean condition, final String message){
		checks++;
		if(!condition){throw new AssertionError(message);}
	}

	private static final int[] TIERS={4,8,12,16,24,36};
	private static int checks;
}
