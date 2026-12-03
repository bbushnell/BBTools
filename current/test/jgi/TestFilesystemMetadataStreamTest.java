package test.jgi;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.lang.management.GarbageCollectorMXBean;
import java.lang.management.ManagementFactory;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Finite TestFilesystem metadata stream ownership check.
 * <p>
 * Expected usage: {@code mode=baseline|fixed}.  Each run requires Epsilon GC,
 * injects three absolute metadata paths, invokes only {@code testMetadata()},
 * and counts deleted file descriptors for those exact generated paths.
 *
 * @author Jean
 */
public final class TestFilesystemMetadataStreamTest{

	/** Runs one finite metadata-stream case. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		if(!assertions){throw new IllegalStateException("Run with -ea.");}
		final Config config=new Config(args);
		final EpsilonObservation epsilon=verifyEpsilon();
		
		final File workDir=new File(".").getCanonicalFile();
		final Path base=Files.createTempDirectory(workDir.toPath(), "jgi338-meta-");
		final Path control=Files.createTempDirectory(workDir.toPath(), "jgi338-control-");
		final String[] metadataPaths=metadataPaths(base.toFile().getCanonicalFile());
		
		final FileScanner scanner=new FileScanner();
		final ControlObservation controls=runControls(control.toFile().getCanonicalFile(), scanner);
		final ScanResult pre=scanner.countDeleted(metadataPaths);
		printScan("metadata-pre", metadataPaths, pre);
		checkArray("preCounts", pre.counts, ZERO);
		
		invoke(metadataPaths);
		final boolean[] deleted=absent(metadataPaths);
		final ScanResult after=scanner.countDeleted(metadataPaths);
		printScan("metadata-after", metadataPaths, after);
		
		final Observation observation=new Observation(epsilon, controls, metadataPaths, pre,
			deleted, after);
		System.out.println(observation);
		observation.check(config.fixed);
		System.out.println("testfilesystem-metadata-stream\t"+config.mode+"\tPASS");
	}
	
	/** Requires actual Epsilon GC in this JVM before TestFilesystem is touched. */
	private static EpsilonObservation verifyEpsilon(){
		final List<String> names=new ArrayList<String>();
		for(final GarbageCollectorMXBean bean : ManagementFactory.getGarbageCollectorMXBeans()){
			names.add(bean.getName());
		}
		final EpsilonObservation observation=new EpsilonObservation(names);
		System.out.println(observation);
		observation.check();
		return observation;
	}
	
	/** Creates three canonical absolute metadata paths under directory. */
	private static String[] metadataPaths(final File dir) throws IOException{
		final String[] paths=new String[3];
		for(int i=0; i<paths.length; i++){
			paths[i]=new File(dir, "metadata-"+i+".txt").getCanonicalPath();
		}
		return paths;
	}
	
	/** Invokes private TestFilesystem.testMetadata once with injected filenames. */
	private static void invoke(final String[] metadataPaths) throws Exception{
		final Class<?> clazz=Class.forName("jgi.TestFilesystem");
		final Field fnames=clazz.getDeclaredField("fnames");
		fnames.setAccessible(true);
		fnames.set(null, metadataPaths);
		
		final Method testMetadata=clazz.getDeclaredMethod("testMetadata");
		testMetadata.setAccessible(true);
		try{
			testMetadata.invoke(null);
		}catch(final InvocationTargetException e){
			final Throwable target=e.getTargetException();
			if(target instanceof RuntimeException){throw (RuntimeException)target;}
			if(target instanceof Error){throw (Error)target;}
			throw new AssertionError("testMetadata threw "+target.getClass().getName()
				+": "+target.getMessage(), target);
		}
	}
	
	/** Checks the descriptor scanner against closed and deliberately held files. */
	private static ControlObservation runControls(final File dir, final FileScanner scanner)
			throws IOException{
		final String closed=new File(dir, "closed.txt").getCanonicalPath();
		Files.write(Paths.get(closed), new byte[] {1});
		FileInputStream stream=new FileInputStream(closed);
		stream.close();
		delete(closed);
		final String[] closedPath=new String[] {closed};
		final ScanResult closedResult=scanner.countDeleted(closedPath);
		printScan("control-closed", closedPath, closedResult);
		
		final String held=new File(dir, "held.txt").getCanonicalPath();
		Files.write(Paths.get(held), new byte[] {1});
		stream=new FileInputStream(held);
		delete(held);
		final String[] heldPath=new String[] {held};
		final ScanResult heldResult=scanner.countDeleted(heldPath);
		printScan("control-held", heldPath, heldResult);
		stream.close();
		final ScanResult heldClosedResult=scanner.countDeleted(heldPath);
		printScan("control-held-closed", heldPath, heldClosedResult);
		
		final ControlObservation observation=new ControlObservation(
			closedResult.counts[0], heldResult.counts[0], heldClosedResult.counts[0]);
		System.out.println(observation);
		observation.check();
		return observation;
	}
	
	/** Deletes path, requiring the delete to succeed. */
	private static void delete(final String path){
		final File file=new File(path);
		if(!file.delete()){throw new AssertionError("Could not delete "+file);}
	}
	
	/** Returns true for paths that do not exist. */
	private static boolean[] absent(final String[] paths){
		final boolean[] absent=new boolean[paths.length];
		for(int i=0; i<paths.length; i++){
			absent[i]=!new File(paths[i]).exists();
		}
		return absent;
	}
	
	/** Parsed fixture arguments. */
	private static final class Config{
		
		/** Parses mode=baseline|fixed. */
		Config(final String[] args){
			if(args.length!=1 || !args[0].startsWith("mode=")){
				throw new IllegalArgumentException("Expected one mode=baseline|fixed argument.");
			}
			final String mode_=args[0].substring("mode=".length());
			if("baseline".equals(mode_)){fixed=false;}
			else if("fixed".equals(mode_)){fixed=true;}
			else{throw new IllegalArgumentException("Unknown mode: "+mode_);}
			mode=mode_;
		}
		
		final String mode;
		final boolean fixed;
	}
	
	/** Exact /proc/self/fd deleted-path scanner. */
	private static final class FileScanner{
		
		/** Counts deleted descriptors matching expected canonical absolute paths. */
		ScanResult countDeleted(final String[] expected) throws IOException{
			final Path fdDir=Paths.get("/proc/self/fd");
			if(!Files.isDirectory(fdDir)){
				throw new AssertionError(fdDir+" is not a readable directory.");
			}
			final int[] counts=new int[expected.length];
			int races=0;
			DirectoryStream<Path> stream=null;
			try{
				stream=Files.newDirectoryStream(fdDir);
				for(final Path fd : stream){
					final String target;
					try{
						target=Files.readSymbolicLink(fd).toString();
					}catch(final NoSuchFileException e){
						races++;
						continue;
					}catch(final IOException e){
						throw new IOException("Could not read "+fd, e);
					}
					if(!target.endsWith(DELETED_SUFFIX)){continue;}
					final String stripped=target.substring(0,
						target.length()-DELETED_SUFFIX.length());
					for(int i=0; i<expected.length; i++){
						if(stripped.equals(expected[i])){counts[i]++;}
					}
				}
			}finally{
				if(stream!=null){stream.close();}
			}
			return new ScanResult(counts, races);
		}
	}
	
	/** Epsilon collector observation. */
	private static final class EpsilonObservation{
		
		/** Records observed collector names. */
		EpsilonObservation(final List<String> names_){
			names=names_;
		}
		
		/** Requires the selected collector to be exactly Epsilon. */
		void check(){
			if(names.size()!=1 || !"Epsilon Heap".equals(names.get(0))){
				throw new AssertionError("Expected [Epsilon Heap], observed "+names);
			}
		}
		
		@Override
		public String toString(){
			return "epsilon\tcollectors="+names;
		}
		
		final List<String> names;
	}
	
	/** Scanner control observation. */
	private static final class ControlObservation{
		
		/** Records closed and held descriptor counts. */
		ControlObservation(final int closed_, final int held_, final int heldAfterClose_){
			closed=closed_;
			held=held_;
			heldAfterClose=heldAfterClose_;
		}
		
		/** Checks closed zero, held one, closed zero. */
		void check(){
			if(closed!=0 || held!=1 || heldAfterClose!=0){
				throw new AssertionError("Bad controls: "+this);
			}
		}
		
		@Override
		public String toString(){
			return "controls\tclosed="+closed+"\theld="+held+
				"\theldAfterClose="+heldAfterClose;
		}
		
		final int closed;
		final int held;
		final int heldAfterClose;
	}
	
	/** Generated metadata fd observation. */
	private static final class Observation{
		
		/** Records all values checked by this fixture. */
		Observation(final EpsilonObservation epsilon_, final ControlObservation controls_,
				final String[] paths_, final ScanResult pre_, final boolean[] deleted_,
				final ScanResult after_){
			epsilon=epsilon_;
			controls=controls_;
			paths=paths_;
			pre=pre_;
			deleted=deleted_;
			after=after_;
		}
		
		/** Checks the expected baseline or fixed vector. */
		void check(final boolean fixed){
			epsilon.check();
			controls.check();
			checkArray("preCounts", pre.counts, ZERO);
			checkArray("deleted", deleted, DELETED);
			checkArray("openDeleted", after.counts, fixed ? ZERO : BASELINE);
		}
		
		@Override
		public String toString(){
			return "metadata\tpreCounts="+formatCounts(paths, pre.counts)+
				"\tpreRaces="+pre.races+
				"\tdeleted="+Arrays.toString(deleted)+
				"\topenDeleted="+formatCounts(paths, after.counts)+
				"\tafterRaces="+after.races;
		}
		
		final EpsilonObservation epsilon;
		final ControlObservation controls;
		final String[] paths;
		final ScanResult pre;
		final boolean[] deleted;
		final ScanResult after;
	}
	
	/** One descriptor scan. */
	private static final class ScanResult{
		
		/** Records exact per-path counts and disappearing unrelated fd races. */
		ScanResult(final int[] counts_, final int races_){
			counts=counts_;
			races=races_;
		}
		
		final int[] counts;
		final int races;
	}
	
	/** Checks one int array. */
	private static void checkArray(final String name, final int[] actual, final int[] expected){
		if(!Arrays.equals(actual, expected)){
			throw new AssertionError(name+" expected "+Arrays.toString(expected)+
				" observed "+Arrays.toString(actual));
		}
	}
	
	/** Checks one boolean array. */
	private static void checkArray(final String name, final boolean[] actual,
			final boolean[] expected){
		if(!Arrays.equals(actual, expected)){
			throw new AssertionError(name+" expected "+Arrays.toString(expected)+
				" observed "+Arrays.toString(actual));
		}
	}
	
	/** Formats exact per-path descriptor counts. */
	private static String formatCounts(final String[] paths, final int[] counts){
		final StringBuilder sb=new StringBuilder();
		sb.append('[');
		for(int i=0; i<paths.length; i++){
			if(i>0){sb.append(", ");}
			sb.append(paths[i]).append('=').append(counts[i]);
		}
		sb.append(']');
		return sb.toString();
	}
	
	/** Prints exact paths, counts and race count for one descriptor scan. */
	private static void printScan(final String label, final String[] paths,
			final ScanResult result){
		System.out.println(label+"\topenDeleted="+formatCounts(paths, result.counts)+
			"\traces="+result.races);
	}
	
	private static final String DELETED_SUFFIX=" (deleted)";
	private static final int[] ZERO=new int[] {0, 0, 0};
	private static final int[] BASELINE=new int[] {1, 1, 1};
	private static final boolean[] DELETED=new boolean[] {true, true, true};
}
