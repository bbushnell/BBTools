package driver;

import java.io.File;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintWriter;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.util.List;
import java.util.function.Consumer;

import dna.Data;
import fileIO.ReadWrite;
import fileIO.TextFile;

/** Validates concatenation paths and publishes a file only after all I/O succeeds. */
final class ConcatenationOutput implements AutoCloseable {

	@FunctionalInterface
	interface WriteAction {
		void write(OutputStream stream) throws IOException;
	}

	static void write(List<String> inputs, String output, boolean overwrite, boolean append,
			boolean allowSubprocess, WriteAction action) throws IOException {
		Path destination=outputPath(output);
		for(String input : inputs){
			Path source=inputPath(input);
			if(source!=null && destination!=null &&
					(source.toFile().getCanonicalFile().toPath().equals(destination)
					|| (Files.exists(destination) && Files.isSameFile(source, destination)))){
				throw new IOException("Input and output refer to the same file: "+input+" and "+output);
			}
		}
		if(destination==null){
			writeStream(output, append, allowSubprocess, action);
			return;
		}
		boolean exists=Files.exists(destination, LinkOption.NOFOLLOW_LINKS);
		if(exists && (!Files.isRegularFile(destination) || !Files.isWritable(destination))){
			throw new IOException("Output is not a writable regular file: "+output);
		}
		if(exists && !overwrite){throw new FileAlreadyExistsException(output);}
		if(append && !appendable(output)){
			throw new IOException("Output format does not support appending: "+output);
		}

		Files.createDirectories(destination.getParent());
		try(ConcatenationOutput work=new ConcatenationOutput(destination,
				Paths.get(output.replace('\\', '/')).getFileName())){
			if(append && exists){Files.copy(destination, work.file);}
			writeStream(work.file.toString(), append, allowSubprocess, action);
			if(overwrite){
				Files.move(work.file, destination, StandardCopyOption.ATOMIC_MOVE,
						StandardCopyOption.REPLACE_EXISTING);
			}else{
				Files.move(work.file, destination);
			}
		}
	}

	static boolean isOutputEntry(File input, String output) throws IOException {
		if(outputPath(output)==null){return false;}
		File destination=new File(output.replace('\\', '/')).getAbsoluteFile();
		File entry=input.getAbsoluteFile();
		return entry.getName().equals(destination.getName()) &&
				entry.getParentFile().getCanonicalFile().equals(destination.getParentFile().getCanonicalFile());
	}

	static void readLines(String input, Consumer<String> consumer) throws IOException {
		TextFile reader=new TextFile(input, false);
		Throwable failure=null;
		try{
			for(String line=reader.nextLine(); line!=null; line=reader.nextLine()){
				consumer.accept(line);
			}
		}catch(RuntimeException | Error e){
			failure=e;
			throw e;
		}finally{
			try{
				if(reader.close()){throw new IOException("Error closing input: "+input);}
			}catch(IOException | RuntimeException | Error e){
				if(failure==null){throw e;}
				if(failure!=e){failure.addSuppressed(e);}
			}
		}
	}

	static void writeText(List<String> inputs, String output, boolean overwrite, boolean append,
			boolean allowSubprocess) throws IOException {
		write(inputs, output, overwrite, append, allowSubprocess, stream -> {
			PrintWriter writer=new PrintWriter(stream);
			for(String input : inputs){readLines(input, writer::println);}
			if(writer.checkError()){throw new IOException("Error writing output: "+output);}
		});
	}

	private static Path inputPath(String name) throws IOException {
		if(name.isEmpty()){throw new IOException("An input filename is required.");}
		if(name.startsWith("jar:")){return null;}
		String normalized=name.replace('\\', '/');
		Path path=Paths.get(normalized);
		if(!Files.exists(path)){
			if(normalized.equalsIgnoreCase("stdin") || normalized.regionMatches(true, 0, "stdin.", 0, 6)){
				return null;
			}
			if(normalized.indexOf('/')<0){path=Paths.get(Data.ROOT_CURRENT, normalized);}
		}
		if(!Files.isRegularFile(path) || !Files.isReadable(path)){
			throw new IOException("Input is not a readable file: "+name);
		}
		return path;
	}

	private static Path outputPath(String name) throws IOException {
		if(name.equals("stdout") || name.startsWith("stdout.") ||
				name.equals("stderr") || name.startsWith("stderr.") ||
				name.equals("/dev/null") || name.equals("/dev/null/")){return null;}
		return new File(name.replace('\\', '/')).getCanonicalFile().toPath();
	}

	private static boolean appendable(String name) {
		String compression=ReadWrite.compressionType(name);
		return compression==null || compression.equals("gz") || compression.equals("zst");
	}

	private static void writeStream(String path, boolean append, boolean allowSubprocess,
			WriteAction action) throws IOException {
		OutputStream stream=ReadWrite.getOutputStream(path, append, true, allowSubprocess);
		Throwable failure=null;
		try{
			action.write(stream);
		}catch(IOException | RuntimeException | Error e){
			failure=e;
			throw e;
		}finally{
			try{
				if(ReadWrite.finishWriting(null, stream, path, allowSubprocess)){
					throw new IOException("Error closing output: "+path);
				}
			}catch(IOException | RuntimeException | Error e){
				if(failure==null){throw e;}
				if(failure!=e){failure.addSuppressed(e);}
			}
		}
	}

	private ConcatenationOutput(Path destination, Path name) throws IOException {
		directory=Files.createTempDirectory(destination.getParent(), ".concat-");
		file=directory.resolve(name);
	}

	@Override
	public void close() throws IOException {
		Files.deleteIfExists(file);
		Files.delete(directory);
	}

	private final Path directory;
	private final Path file;
}
