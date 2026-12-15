package prok;

import java.io.BufferedOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.InvalidPathException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.regex.Pattern;

import fileIO.ByteFile;
import ml.Cell;
import ml.CellNet;
import ml.CellNetParser;
import shared.Tools;

/**
 * Reads and exports the portable six-tier LOG chooser manifest.
 * Each row of the v2 manifest binds a model beneath the chooser directory to
 * its tier, byte length, and model ID. The loader accepts standard BBNet v1
 * model files.
 */
public final class R4PortableTierManifest {

	private R4PortableTierManifest(){}

	static boolean isPortable(final byte[] header){
		return header!=null && Tools.startsWith(header, VERSION);
	}

	/**
	 * Reads ordered v2 tiers, or checks their paths and aliases before outputs open.
	 * Both paths validate all six manifest rows. The preflight leaves the returned
	 * model array unpopulated.
	 */
	static CellNet[] read(final R4StartChooser.Arm arm, final String path, final byte[] header,
			final ByteFile reader, final String[] outputs) throws IOException{
		final String first=new String(header, StandardCharsets.UTF_8);
		if(arm!=R4StartChooser.Arm.LOG_TIERS || !first.startsWith(HEADER)){
			throw new IOException("Expected portable LOG tier manifest header: "+path);
		}
		final String modelSet=first.substring(HEADER.length());
		requireId(modelSet, "model set");
		final byte[] columns=reader.nextLine();
		if(columns==null || !COLUMNS.equals(new String(columns, StandardCharsets.UTF_8))){
			throw new IOException("Wrong portable tier columns: "+path);
		}
		// All model references are inside the chooser directory that owns the manifest.
		final Path root=Paths.get(path).toRealPath().getParent();
		final int[] tiers=R4StartChooser.tierSlots();
		final CellNet[] models=new CellNet[tiers.length];
		final ArrayList<Path> seen=new ArrayList<Path>(tiers.length);
		for(int i=0; i<tiers.length; i++){
			final int slots=tiers[i], width=width(slots);
			final byte[] row=reader.nextLine();
			if(row==null){throw new IOException("Missing portable tier "+slots+": "+path);}
			final String[] fields=new String(row, StandardCharsets.UTF_8).split("\t", -1);
			if(fields.length!=6 || !fields[0].equals(Integer.toString(slots)) ||
					!fields[1].equals(Integer.toString(width)) || !fields[2].equals(fields[0])){
				throw new IOException("Wrong portable tier order/dimensions at tier "+slots+": "+path);
			}
			final Path model=resolveModel(root, fields[3]);
			for(Path earlier : seen){
				if(Files.isSameFile(model, earlier)){throw new IOException("Duplicate tier model: "+model);}
			}
			seen.add(model);
			final long bytes=parseCount(fields[4], "model_bytes", model);
			final String id=fields[5], prefix=idPrefix(modelSet, slots);
			if(!id.startsWith(prefix)){throw new IOException("Wrong tier model ID role: "+id);}
			requireId(id.substring(prefix.length()), "model revision");
			final BasicFileAttributes before=attributes(model);
			if(bytes!=before.size()){throw new IOException("Portable tier size differs from manifest: "+model);}
			if(outputs!=null){R4StartChooser.protectOutputs(model.toString(), null, outputs);}
			else{models[i]=loadModel(model, before, id, slots);}
		}
		if(reader.nextLine()!=null){throw new IOException("Extra portable tier manifest rows: "+path);}
		return models;
	}

	/** Resolves model paths beneath the manifest directory, including after symlink resolution. */
	private static Path resolveModel(final Path root, final String name) throws IOException{
		try{
			final Path relative=Paths.get(name);
			final Path candidate=root.resolve(relative);
			if(name.isEmpty() || name.indexOf('\\')>=0 || name.indexOf(':')>=0 || relative.isAbsolute() ||
					!candidate.normalize().startsWith(root)){
				throw new IOException("Portable tier model must be relative to its chooser directory: "+name);
			}
			final Path real=candidate.toRealPath();
			if(!real.startsWith(root)){throw new IOException("Portable tier model escapes its chooser directory: "+name);}
			return real;
		}catch(InvalidPathException e){throw new IOException("Invalid portable tier path: "+name, e);}
	}

	/**
	 * Checks the raw schema and ID, then validates the parsed network from those same rows.
	 * The raw header must be BBNet v1. The parsed checks cover dimensions,
	 * parameters, and the declared edge count.
	 */
	private static CellNet loadModel(final Path model, final BasicFileAttributes before,
			final String id, final int slots) throws IOException{
		final ArrayList<byte[]> lines=ByteFile.toLines(model.toString());
		final int width=width(slots);
		final String version=headerValue(lines, "#version", false, model);
		if(!id.equals(headerValue(lines, MODEL_ID, true, model)) ||
				!Integer.toString(CellNet.version).equals(version) ||
				headerIndex(lines, "#a48metadata", false, model)>=0 ||
				!"6".equals(headerValue(lines, "#layers", false, model))){
			throw new IOException("Portable tier ID or model schema differs: "+model);
		}
		final int[] dims=dimensions(headerValue(lines, "#dims", false, model), model);
		R4StartChooser.validateTierDimensions(dims, slots, width, model);
		final long edges=parseCount(headerValue(lines, "#edges", false, model), "#edges", model);
		final CellNet net;
		try{net=CellNetParser.loadFromLines(lines);}
		catch(RuntimeException | AssertionError e){throw new IOException("Invalid portable CellNet: "+model, e);}
		if(!id.equals(net.getTag("bbgap_model_id"))){throw new IOException("Missing parsed tier model ID: "+model);}
		for(int layer=1; layer<net.layers; layer++){
			for(Cell cell : net.net[layer]){
				if(cell.weights==null || cell.function==null || (net.dense
						? cell.inputs!=null || cell.weights.length!=net.dims[layer-1]
						: cell.inputs==null || cell.weights.length!=cell.inputs.length)){
					throw new IOException("Incomplete tier model row for cell "+cell.id()+": "+model);
				}
			}
		}
		R4StartChooser.validateTierModel(net, slots, width, model);
		if(edges!=net.countEdges()){throw new IOException("Portable tier edge count differs: "+model);}
		requireStable(model, before);
		return net;
	}

	/** Parse declared widths before CellNet allocates arrays; hidden widths need not be aligned. */
	private static int[] dimensions(final String text, final Path model) throws IOException{
		final String[] fields=text.split(" ", -1);
		final int[] dims=new int[fields.length];
		try{
			for(int i=0; i<fields.length; i++){
				if(!fields[i].matches("[0-9]+")){throw new NumberFormatException(fields[i]);}
				dims[i]=Integer.parseInt(fields[i]);
			}
		}catch(NumberFormatException e){
			throw new IOException("Tier dimensions require decimal integer widths, found '"+text+"': "+model, e);
		}
		return dims;
	}

	/** Reads a required, single-valued declaration before the model data. */
	private static String headerValue(final ArrayList<byte[]> lines, final String key, final boolean ignoreCase,
			final Path model) throws IOException{
		final int row=headerIndex(lines, key, ignoreCase, model);
		if(row<0){throw new IOException("Missing "+key+" in "+model);}
		final byte[] line=lines.get(row);
		if(line.length<=key.length()+1 || line[key.length()]!=' '){
			throw new IOException("Malformed "+key+" in "+model);
		}
		return new String(line, key.length()+1, line.length-key.length()-1, StandardCharsets.UTF_8);
	}

	/** Inspect the same raw rows the parser consumes, before case aliases collapse. */
	private static int headerIndex(final ArrayList<byte[]> lines, final String key, final boolean ignoreCase,
			final Path model) throws IOException{
		int index=-1;
		boolean dataSeen=false;
		for(int i=0; i<lines.size(); i++){
			final byte[] line=lines.get(i);
			if(line.length==0){continue;}
			if(line[0]!='#'){dataSeen=true; continue;}
			if(line.length<key.length()){continue;}
			if(ignoreCase && line.length>key.length() && line[key.length()]!=' ' && line[key.length()]!='\t'){continue;}
			final String token=new String(line, 0, key.length(), StandardCharsets.US_ASCII);
			if(ignoreCase ? key.equalsIgnoreCase(token) : key.equals(token)){
				if(index>=0 || dataSeen){throw new IOException("Repeated or misplaced "+key+" in "+model);}
				index=i;
			}
		}
		return index;
	}

	private static BasicFileAttributes attributes(final Path model) throws IOException{
		final BasicFileAttributes attrs=Files.readAttributes(model, BasicFileAttributes.class);
		if(!attrs.isRegularFile() || attrs.size()==0){throw new IOException("Missing or empty tier model: "+model);}
		return attrs;
	}

	/** Checks that the file was not replaced or modified while its rows were in use.
	 * Compares the size, modification time, and file key with those recorded before reading.
	 */
	private static void requireStable(final Path model, final BasicFileAttributes before) throws IOException{
		final BasicFileAttributes after=attributes(model);
		if(before.size()!=after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime()) ||
				!Objects.equals(before.fileKey(), after.fileKey())){
			throw new IOException("Tier model changed while being read: "+model);
		}
	}

	private static long parseCount(final String text, final String label, final Path path) throws IOException{
		try{
			if(!text.matches("[0-9]+")){throw new NumberFormatException(text);}
			return Long.parseLong(text);
		}catch(NumberFormatException e){throw new IOException("Invalid "+label+" in "+path, e);}
	}

	private static void requireId(final String value, final String label) throws IOException{
		if(!ID.matcher(value).matches()){throw new IOException("Invalid portable "+label+": "+value);}
	}

	private static String idPrefix(final String modelSet, final int slots){return modelSet+":log:"+slots+":";}
	private static int width(final int slots){return 107*slots+1;}
	private static String slotName(final int slots){return "slot"+(slots<10 ? "0" : "")+slots;}

	/** Parses required BBTools-style options while preserving path and ID values verbatim. */
	private static Map<String,String> exportOptions(final String[] args, final int[] tiers){
		final Map<String,String> options=new LinkedHashMap<String,String>();
		options.put("out", null);
		options.put("modelset", null);
		options.put("revision", null);
		options.put("a48weightbits", null);
		options.put("logmoments", null);
		for(int slots : tiers){options.put(slotName(slots), null);}
		if(args.length==0){
			throw new IllegalArgumentException("Usage: prok.R4PortableTierManifest out=<new-chooser-dir> "+
					"modelset=<model-set> revision=<artifact-revision> slot04=<model> slot08=<model> "+
					"slot12=<model> slot16=<model> slot24=<model> slot36=<model> "+
					"[a48weightbits=18|24|32] [logmoments=<accepted-moments>]");
		}
		for(String arg : args){
			final int equals=arg.indexOf('=');
			if(equals<=0 || equals==arg.length()-1){throw new IllegalArgumentException("Expected flag=value: "+arg);}
			final String name=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			if(!options.containsKey(name)){throw new IllegalArgumentException("Unknown export flag: "+name);}
			if(options.put(name, arg.substring(equals+1))!=null){
				throw new IllegalArgumentException("Repeated export flag: "+name);
			}
		}
		for(Map.Entry<String,String> entry : options.entrySet()){
			if(entry.getValue()==null && !entry.getKey().equals("a48weightbits") && !entry.getKey().equals("logmoments")){
				throw new IllegalArgumentException("Missing export flag: "+entry.getKey());
			}
		}
		return options;
	}

	/**
	 * Export standard BBNet v1 models beside optional LOG moments into a new chooser directory.
	 * Without an explicit precision change, preserve model rows rather than reserializing parameters.
	 * Use a new artifact revision when the exported models change.
	 * Exports all six tiers. An explicit {@code a48weightbits} value reserializes
	 * each model at that precision and writes BGZF output.
	 * If supplied, LOG moments are exported in a separate BGZF file.
	 * The manifest is published once all exported models have been reloaded.
	 * @param args Output directory, model set, revision, and six tier paths as
	 *     {@code name=value} arguments, with optional weight precision and LOG moments
	 * @throws IOException if a source, model, or output cannot be read or written
	 */
	public static void main(final String[] args) throws IOException{
		final int[] tiers=R4StartChooser.tierSlots();
		final Map<String,String> options=exportOptions(args, tiers);
		final String modelSet=options.get("modelset"), revision=options.get("revision");
		final String bits=options.get("a48weightbits");
		final String moments=options.get("logmoments");
		if(bits!=null && !bits.equals("18") && !bits.equals("24") && !bits.equals("32")){
			throw new IllegalArgumentException("a48weightbits must be 18, 24 or 32");
		}
		final int precision=bits==null ? 0 : Integer.parseInt(bits);
		requireId(modelSet, "model set");
		requireId(revision, "model revision");
		final Path[] sources=new Path[tiers.length];
		for(int i=0; i<tiers.length; i++){
			sources[i]=Paths.get(options.get(slotName(tiers[i]))).toRealPath();
			attributes(sources[i]);
		}
		final Path root=Files.createDirectory(Paths.get(options.get("out")).toAbsolutePath());
		Files.createDirectory(root.resolve("models"));
		final StringBuilder manifest=new StringBuilder(HEADER).append(modelSet).append('\n').append(COLUMNS).append('\n');
		for(int i=0; i<tiers.length; i++){
			final int slots=tiers[i];
			final String relative="models/"+slotName(slots)+"/model.bbnet"+(bits==null ? "" : ".gz");
			final Path model=root.resolve(relative);
			final String id=idPrefix(modelSet, slots)+revision;
			Files.createDirectory(model.getParent());
			final ArrayList<byte[]> rows=taggedRows(sources[i], id, bits!=null);
			if(bits==null){writePlain(rows, model);}
			else{
				final CellNet net=CellNetParser.loadFromLines(rows);
				if(precision>net.weightBits()){throw new IOException("Cannot recover edge precision from a reduced model");}
				net.setWeightBits(precision);
				writeBgzf(net.toBytes().toBytes(), model);
			}
			final BasicFileAttributes info=attributes(model);
			loadModel(model, info, id, slots);
			manifest.append(slots).append('\t').append(width(slots)).append('\t').append(slots).append('\t')
					.append(relative).append('\t').append(info.size()).append('\t').append(id).append('\n');
		}
		if(moments!=null){
			final Path target=root.resolve("log.moments.tsv.gz");
			writeBgzf(R4LogTierFeatures.a48NormalizerBytes(moments), target);
			R4LogTierFeatures.readNormalizer(target.toString(), 100);
		}
		final Path temporary=root.resolve(".MODELS.tsv.tmp");
		Files.write(temporary, manifest.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
		Files.move(temporary, root.resolve("MODELS.tsv"), StandardCopyOption.ATOMIC_MOVE);
	}

	/**
	 * Leaves training command and checkpoint provenance in the original model.
	 * Adds the portable model ID and removes training-command, exporter, and
	 * checkpoint metadata from the rows copied to the chooser.
	 */
	private static ArrayList<byte[]> taggedRows(final Path source, final String id, final boolean release) throws IOException{
		final BasicFileAttributes before=attributes(source);
		final ArrayList<byte[]> lines=ByteFile.toLines(source.toString());
		requireStable(source, before);
		if(!Integer.toString(CellNet.version).equals(headerValue(lines, "#version", false, source)) ||
				headerIndex(lines, "#a48metadata", false, source)>=0){
			throw new IOException("Unchanged tier export requires standard BBNet v1 input from the shared exporter: "+source);
		}
		final boolean hasMarker=!lines.isEmpty() && "##bbnet".equals(new String(lines.get(0), StandardCharsets.US_ASCII));
		final int oldId=headerIndex(lines, MODEL_ID, true, source);
		final ArrayList<byte[]> rows=new ArrayList<byte[]>(lines.size()+2);
		rows.add("##bbnet".getBytes(StandardCharsets.US_ASCII));
		rows.add((MODEL_ID+" "+id).getBytes(StandardCharsets.US_ASCII));
		for(int i=hasMarker ? 1 : 0; i<lines.size(); i++){
			final byte[] line=lines.get(i);
			if(i==oldId || Tools.startsWith(line, "#CL ") || Tools.startsWith(line, "##exported_by ") ||
					Tools.startsWith(line, "##checkpoint_sha80 ") || Tools.startsWith(line, "##checkpoint_size_mtime ")){continue;}
			if(release && (Tools.startsWith(line, "##stats ") || Tools.startsWith(line, "##java ") ||
					Tools.startsWith(line, "##simd ") || Tools.startsWith(line, "##simd_ff ") ||
					Tools.startsWith(line, "##simd_bp "))){continue;}
			rows.add(line);
		}
		return rows;
	}

	private static void writePlain(final ArrayList<byte[]> rows, final Path target) throws IOException{
		try(OutputStream out=new BufferedOutputStream(Files.newOutputStream(target, StandardOpenOption.CREATE_NEW))){
			for(byte[] line : rows){
				out.write(line);
				out.write('\n');
			}
		}
	}

	/** The native BBTools BGZF fallback caps the level at 5, so require external bgzip for level 9. */
	private static void writeBgzf(final byte[] payload, final Path target) throws IOException{
		Files.createFile(target);
		final Process process=new ProcessBuilder("bgzip", "-l9", "-@1", "-c")
				.redirectOutput(target.toFile()).redirectError(ProcessBuilder.Redirect.INHERIT).start();
		try{
			try(OutputStream in=process.getOutputStream()){in.write(payload);}
			if(process.waitFor()!=0){throw new IOException("bgzip failed for "+target);}
		}catch(InterruptedException e){
			Thread.currentThread().interrupt();
			throw new IOException("bgzip interrupted for "+target, e);
		}finally{
			if(process.isAlive()){process.destroyForcibly();}
		}
	}

	private static final String VERSION="#r4_tier_models\tversion=2\t";
	private static final String HEADER=VERSION+"geometry=log\tnormalization=explicit-input\tmodel_set=";
	private static final String COLUMNS="slots\tinputs\toutputs\tmodel\tmodel_bytes\tmodel_id";
	private static final String MODEL_ID="##bbgap_model_id";
	private static final Pattern ID=Pattern.compile("[A-Za-z0-9][A-Za-z0-9._-]*");
}
