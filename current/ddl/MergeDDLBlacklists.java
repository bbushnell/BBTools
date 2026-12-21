package ddl;

import java.io.Closeable;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;

import cardinality.DynamicDemiLog;
import dna.AminoAcid;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import map.LongHashSet;
import parse.Parse;
import shared.Timer;
import structures.ByteBuilder;

/**
 * Merges multiple DDL blacklist FASTA files into one, deduplicating by kmer.
 * Files are loaded in order; each kmer is output only once with the header
 * from the first file that contained it.
 * All nonempty records must be kmers of the same length (1 to 32 bases).
 * When k is omitted, the first nonempty record supplies the length.
 *
 * Usage: MergeDDLBlacklists in=a.fa,b.fa,c.fa out=merged.fa [k=19]
 *
 * @author Brian Bushnell, Noire
 * @date May 24, 2026
 */
public class MergeDDLBlacklists {

	public static void main(String[] args){
		Timer t=new Timer();

		String[] inFiles=null;
		String out=null;
		final MergeDDLBlacklists merger=new MergeDDLBlacklists();
		boolean overwrite=false;

		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("in") || a.equals("in1")){
				inFiles=b==null ? null : b.split(",", -1);
			}else if(a.equals("out") || a.equals("out1")){
				out=b;
			}else if(a.equals("k")){
				merger.k=Integer.parseInt(b);
				if(merger.k<1 || merger.k>32){throw new IllegalArgumentException("Expected k=1..32, got "+merger.k);}
			}else if(a.equals("ow") || a.equals("overwrite")){
				overwrite=Parse.parseBoolean(b);
			}
		}

		if(inFiles==null || inFiles.length==0){throw new IllegalArgumentException("No input files specified.");}
		if(out==null){throw new IllegalArgumentException("No output file specified.");}

		final FileFormat ffout=FileFormat.testOutput(out, FileFormat.FASTA, null, false, overwrite, false, false);
		final FileFormat[] inputs=checkPaths(inFiles, ffout);
		final ByteStreamWriter bsw=new ByteStreamWriter(ffout);
		bsw.start();

		try(Closeable finish=()->{
			if(bsw.poisonAndWait()){throw new IOException("Error writing merged FASTA: "+ffout.name());}
		}){
			for(FileFormat ff : inputs){merger.mergeFile(ff, bsw);}
		}catch(IOException e){throw new UncheckedIOException(e);}

		t.stop();
		outstream.println("Total: "+merger.totalIn+" in, "+merger.totalOut+" unique, "+(merger.totalIn-merger.totalOut)+" duplicates removed");
		outstream.println("Wrote "+merger.totalOut+" blacklisted kmers to "+out);
		outstream.println("Time: \t"+t);
	}

	private void mergeFile(FileFormat ff, ByteStreamWriter writer) throws IOException{
		final long beforeIn=totalIn, beforeOut=totalOut;
		final ByteFile bf=ByteFile.makeByteFile(ff);
		try(Closeable finish=()->{
			if(bf.close()){throw new IOException("Error reading input FASTA: "+ff.name());}
		}){
			byte[] header=null;
			ByteBuilder sequence=new ByteBuilder(32);
			for(;;){
				byte[] line=bf.nextLine();
				if(line!=null && line.length==0){continue;}
				if(line==null || line[0]=='>'){
					if(sequence.length()>0){
						if(k==0){k=sequence.length();}
						if(sequence.length()!=k){throw new IllegalArgumentException("Expected "+k+" bases per kmer in "+ff.name()+", found "+sequence.length());}
						byte[] bases=sequence.toBytes();
						totalIn++;
						if(seen.add(DynamicDemiLog.packKmer(bases))){
							writer.println(header);
							writer.println(bases);
							totalOut++;
						}
						sequence.clear();
					}
					if(line==null){break;}
					header=line;
				}else{
					if(header==null){throw new IllegalArgumentException("Sequence before first FASTA header in "+ff.name());}
					if(line.length>32-sequence.length()){throw new IllegalArgumentException("Kmer exceeds 32 bases in "+ff.name());}
					for(byte base : line){
						if(!AminoAcid.isFullyDefined(base)){throw new IllegalArgumentException("Undefined base in kmer in "+ff.name());}
					}
					sequence.append(line);
				}
			}
		}
		long fileIn=totalIn-beforeIn, fileNew=totalOut-beforeOut;
		outstream.println(ff.name()+": "+fileIn+" in, "+fileNew+" new, "+(fileIn-fileNew)+" duplicates");
	}

	/** Checks the full input list before opening the output, which may truncate an existing file. */
	private static FileFormat[] checkPaths(String[] paths, FileFormat out){
		final File output=new File(out.name());
		if(!out.canWrite() || (out.file() && output.isDirectory())){
			throw new IllegalArgumentException("Cannot write output "+out.name()+" (overwrite="+out.overwrite()+")");
		}
		final boolean existingOutput=out.file() && output.exists();
		final FileFormat[] inputs=new FileFormat[paths.length];
		for(int i=0; i<paths.length; i++){
			if(paths[i].isEmpty()){throw new IllegalArgumentException("Empty input filename");}
			final FileFormat ff=FileFormat.testInput(paths[i], FileFormat.FASTA, null, false, true);
			inputs[i]=ff;
			if(!ff.file() || ff.name().startsWith("jar:")){continue;}
			final File input=new File(ff.name());
			if(!input.canRead() || input.isDirectory()){throw new IllegalArgumentException("Cannot read input "+input);}
			if(existingOutput){
				try{
					if(Files.isSameFile(input.toPath(), output.toPath())){
						throw new IllegalArgumentException("Input and output refer to the same file: "+input+" and "+output);
					}
				}catch(IOException e){throw new IllegalStateException("Could not compare "+input+" and "+output, e);}
			}
		}
		return inputs;
	}

	private final LongHashSet seen=new LongHashSet(1024);
	private int k;
	private long totalIn, totalOut;
	private static final PrintStream outstream=System.err;
}
