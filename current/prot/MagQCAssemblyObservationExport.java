package prot;

import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.Locale;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import parse.Parse;
import structures.ByteBuilder;

/**
 * Retains the current public assembly pipeline's exact observations for matched-input diagnostics.
 * This captures existing bins, not synthetic realizations or a training corpus.
 *
 * Each job contributes the prepared row captured immediately before native feature
 * encoding and an identity row in batch order.
 *
 * @author Brian Bushnell, Nilou
 */
public final class MagQCAssemblyObservationExport{

	/**
	 * Accepts public ProkCC flags plus outdir=NEW and expected=N; the exporter owns output names.
	 *
	 * The exporter supplies the prediction report path. Optional files hold selected
	 * calls and native serving vectors, with a positive expected input width required
	 * for vectors. The result table records success, row count and digest suffixes.
	 * A failure may leave partial output.
	 *
	 * @param args Public batch arguments and export options, including a fresh
	 *        {@code outdir} and a positive {@code expected} input-bin count
	 * @throws Exception If the batch or the export fails
	 */
	public static void main(final String[] args) throws Exception{
		final ArrayList<String> nativeArgs=new ArrayList<String>();
		String output=null, calls=null, vectors=null;
		int expected=-1, expectedInputs=-1;
		for(String arg:args){
			final int eq=arg.indexOf('=');
			final String key=(eq<0 ? arg : arg.substring(0,eq)).toLowerCase(Locale.ROOT);
			if(key.equals("outdir")){
				if(output!=null || eq<0){throw new IllegalArgumentException("Specify outdir= once");}
				output=arg.substring(eq+1);
			}else if(key.equals("expected")){
				if(expected!=-1 || eq<0){throw new IllegalArgumentException("Specify expected= once");}
				expected=Integer.parseInt(arg.substring(eq+1));
			}else if(key.equals("calls")){
				if(calls!=null || eq<0){throw new IllegalArgumentException("Specify calls= at most once");}
				calls=arg.substring(eq+1);
			}else if(key.equals("vectors")){
				if(vectors!=null || eq<0){throw new IllegalArgumentException("Specify vectors= at most once");}
				vectors=arg.substring(eq+1);
			}else if(key.equals("expectedinputs")){
				if(expectedInputs!=-1 || eq<0){throw new IllegalArgumentException("Specify expectedinputs= at most once");}
				expectedInputs=Parse.parseIntKMG(arg.substring(eq+1));
			}else{nativeArgs.add(arg);}
		}
		if(output==null || output.isEmpty() || expected<1){throw new IllegalArgumentException("Fresh outdir and positive expected row count required");}
		if(calls!=null && calls.isEmpty()){throw new IllegalArgumentException("Selected calls require a named output file");}
		if(vectors!=null && vectors.isEmpty()){throw new IllegalArgumentException("Serving vectors require a named output file");}
		final Path root=Paths.get(output).toAbsolutePath().normalize();
		if(Files.exists(root)){throw new IllegalArgumentException("Capture output already exists: "+root);}
		FileFormat vectorOutput=null;
		if(vectors!=null){
			if(expectedInputs<1){throw new IllegalArgumentException("Serving vectors require expectedinputs=");}
			vectorOutput=FileFormat.testOutput(vectors, FileFormat.TEXT, null, true, false, false, false);
			if(vectorOutput.stdio() || vectorOutput.devnull() || !vectorOutput.canWrite()){
				throw new IllegalArgumentException("Vector output must be a new writable file: "+vectors);
			}
		}
		for(String name:new String[]{"prepared.tsv","ids.tsv","predictions.tsv","result.tsv"}){
			final String owned=root.resolve(name).toString();
			if(calls!=null && samePath(calls,owned) || vectors!=null && samePath(vectors,owned)){
				throw new IllegalArgumentException("Capture outputs must be distinct named files");
			}
		}
		if(calls!=null && vectors!=null && samePath(calls,vectors)){
			throw new IllegalArgumentException("Selected calls and serving vectors must be distinct named files");
		}
		final String[] original=nativeArgs.toArray(new String[nativeArgs.size()]);
		if(MagQCAssemblyBatch.parseOptions(original).containsKey("out")){throw new IllegalArgumentException("Use outdir; capture owns its report path");}
		nativeArgs.add("out="+root.resolve("predictions.tsv"));
		final MagQCAssemblyBatch batch=new MagQCAssemblyBatch(nativeArgs.toArray(new String[nativeArgs.size()]),vectorOutput!=null,true);
		if(batch.jobs.size()!=expected){throw new IllegalArgumentException("Input bin count differs from the frozen partition");}
		Files.createDirectory(root);
		if(calls==null){batch.process();}
		else{
			batch.requireCallCapture();
			try(final MagQCAssemblyVectorExport.CallCapture capture=new MagQCAssemblyVectorExport.CallCapture(calls,batch.jobs)){
				batch.process();
				capture.verifyComplete();
			}
		}
		if(vectorOutput!=null){
			validateVectors(batch,expectedInputs);
			MagQCAssemblyVectorExport.write(vectorOutput,batch,expectedInputs);
		}
		final String schema=write(root,batch,expected);
		System.out.println("ASSEMBLY_OBSERVATION_EXPORT_PASS rows="+expected+" schema="+schema);
	}

	/**
	 * Captured bytes come directly from appendTo during ordinary serving, before feature encoding.
	 *
	 * Writes the paired identity rows and reports digest suffixes for the three captured files.
	 *
	 * @param root Export directory containing the native predictions report
	 * @param batch Completed batch with prepared rows and input identities
	 * @param expected Required number of distinct captured bins
	 * @return Prepared observation schema shared by every row
	 * @throws Exception If the capture is incomplete, invalid or cannot be written
	 */
	private static String write(final Path root,final MagQCAssemblyBatch batch,final int expected) throws Exception{
		final MagQCVectorMaker encoder=batch.capturedFormatter();
		final MagQCPreparedBin bin=new MagQCPreparedBin(encoder.preparedFamilyCount());
		final int preparedTerms=preparedTerms(batch);
		final HashSet<String> seen=new HashSet<String>();
		final ByteBuilder ids=new ByteBuilder("row_index\tbin_id\tinput_sha80\tbin_bp\n"), row=new ByteBuilder();
		final ByteStreamWriter writer=new ByteStreamWriter(root.resolve("prepared.tsv").toString(), false, false, true);
		writer.start();
		try{
			final ByteBuilder header=new ByteBuilder("#schema_version\t").append(schema(preparedTerms)).nl()
				.append("#family_list_sha80\t").append(batch.capturedFamilyListSha80()).nl()
				.append("#columns\t").append(columns(preparedTerms)).nl();
			writer.print(header);
			for(int i=0;i<batch.jobs.size();i++){
				final MagQCAssemblyBatch.Job job=batch.jobs.get(i);
				bin.parse(job.prepared);
				if(!job.path.equals(bin.id) || !seen.add(bin.id)){throw new IllegalArgumentException("Captured identity differs or repeats: "+job.path);}
				// TSV identity cannot be allowed to alter the four-column companion layout.
				for(int k=0;k<bin.id.length();k++){
					if(Character.isISOControl(bin.id.charAt(k))){throw new IllegalArgumentException("Control character in captured bin path");}
				}
				DigestSuffix.requireSuffix(job.inputPin,"captured input");
				ids.append(i).tab();
				MagQCReplayText.appendTerm(ids,bin.id).tab().append(job.inputPin).tab().append(bin.length).nl();
				row.clear().append(job.prepared).nl();
				writer.print(row);
			}
		}finally{
			if(writer.poisonAndWait()){throw new IllegalStateException("Observation output write failed");}
		}
		assert(seen.size()==expected) : "Every successful batch job must contribute one distinct observation and identity row";
		PruningHardcaseTiles.writeText(root.resolve("ids.tsv").toString(),ids);
		final ByteBuilder result=new ByteBuilder("status\tASSEMBLY_OBSERVATION_EXPORT_PASS\nrows\t").append(seen.size()).nl();
		for(String file:new String[]{"prepared.tsv","ids.tsv","predictions.tsv"}){
			result.append(file).append("_sha80\t").append(DigestSuffix.file(root.resolve(file).toString())).nl();
		}
		PruningHardcaseTiles.writeText(root.resolve("result.tsv").toString(),result);
		return schema(preparedTerms);
	}

	/** Requires a common prepared row width of 22 fields for v2 or 23 for v3. */
	private static int preparedTerms(final MagQCAssemblyBatch batch){
		final LineParser1 parser=new LineParser1('\t');
		int terms=-1;
		for(final MagQCAssemblyBatch.Job job:batch.jobs){
			parser.set(job.prepared);
			if(parser.terms()!=22 && parser.terms()!=23){
				throw new IllegalStateException("Prepared observation width must be v2 or v3: "+job.path);
			}
			if(terms<0){terms=parser.terms();}
			else if(parser.terms()!=terms){throw new IllegalStateException("Mixed prepared observation widths");}
		}
		return terms;
	}

	private static String schema(final int terms){
		if(terms==22){return MagQCPreparedBin.SCHEMA_V2;}
		if(terms==23){return MagQCPreparedBin.SCHEMA_V3;}
		throw new IllegalStateException("Unsupported prepared observation width: "+terms);
	}

	private static String columns(final int terms){
		if(terms==22){return MagQCPreparedBin.COLUMNS_V2;}
		if(terms==23){return MagQCPreparedBin.COLUMNS_V3;}
		throw new IllegalStateException("Unsupported prepared observation width: "+terms);
	}

	/** Checks for a complete retained row with the expected feature width and a TSV-safe path. */
	private static void validateVectors(final MagQCAssemblyBatch batch, final int expectedInputs){
		final LineParser1 parser=new LineParser1('\t');
		for(final MagQCAssemblyBatch.Job job:batch.jobs){
			if(job.vector==null || job.vector.length==0 || job.vector[job.vector.length-1]!='\n'){
				throw new IllegalStateException("Native formatter did not retain a complete row: "+job.path);
			}
			if(job.path.indexOf('\t')>=0 || job.path.indexOf('\n')>=0 || job.path.indexOf('\r')>=0){
				throw new IllegalArgumentException("Input path cannot be represented in TSV: "+job.path);
			}
			parser.set(job.vector);
			if(parser.terms()!=expectedInputs){
				throw new IllegalStateException("Serving input width "+parser.terms()+" != "+expectedInputs+": "+job.path);
			}
		}
	}

	/** Compares normalized absolute paths without resolving symbolic links. */
	private static boolean samePath(final String a, final String b){
		assert(a!=null && b!=null) : "Output aliases are checked only after named paths are parsed";
		return Paths.get(a).toAbsolutePath().normalize().equals(Paths.get(b).toAbsolutePath().normalize());
	}
}
