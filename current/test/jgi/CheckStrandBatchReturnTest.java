package test.jgi;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.Arrays;

import dna.Data;
import jgi.CheckStrand;
import prok.CallGenes;
import prok.GeneCaller;
import prok.GeneModel;
import prok.GeneModelParser;
import prok.StatsContainer;
import stream.ConcurrentReadInputStream;
import stream.Read;
import structures.ListNum;

/**
 * Direct CheckStrand CRIS batch-return checks with a finite fake stream.
 * <p>
 * Expected usage: {@code mode=baseline|fixed resourceRoot=<BBTools>}.  Each run
 * starts a fresh JVM, invokes only the package-private
 * {@code CheckStrand.callGenes} helper by reflection, and records finite
 * nextList/returnList traces without a producer pool.
 *
 * @author Jean
 */
public final class CheckStrandBatchReturnTest{

	/** Runs the accepted finite cases for one expected implementation. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		if(!assertions){throw new IllegalStateException("Run with -ea.");}
		final Config config=new Config(args);

		final File resourceRoot=config.resourceRoot();
		final Resource minor=Resource.preflight(resourceRoot, "?minorAlleleCount.txt",
			"resources/minorAlleleCount.txt", 90088L, "6274e3df103430c1e408");
		final Resource model=Resource.preflight(resourceRoot, "?model.pgm",
			"resources/model.pgm.gz", 254483L, "6271ea798d07775025e5");
		assert(minor.file.isFile() && model.file.isFile());

		final GeneModel pgm=GeneModelParser.loadModel(model.path);
		verifyModel(pgm);
		verifyResourceStatics();

		final Method callGenes=CheckStrand.class.getDeclaredMethod("callGenes",
			ConcurrentReadInputStream.class, GeneCaller.class);
		callGenes.setAccessible(true);

		emptyTerminal(config.fixed).run(config.mode, callGenes, pgm);
		nullTerminal(config.fixed).run(config.mode, callGenes, pgm);
		System.out.println("checkstrand-batch-return\t"+config.mode+"\tPASS");
	}

	/** Healthy normal batches followed by an empty terminal batch. */
	private static CaseSpec emptyTerminal(final boolean fixed){
		return new CaseSpec("empty-terminal",
			lists(list(0, readList(0)), list(1, readList(1)), list(2, new ArrayList<Read>(0))),
			expect(fixed,
				new String[]{"2:true"},
				new String[]{"fetch0", "fetch1", "fetch2", "return2"},
				new String[]{"0:false", "1:false", "2:true"},
				new String[]{"fetch0", "return0", "fetch1", "return1", "fetch2", "return2"}));
	}

	/** Healthy normal batch followed by a null terminal result. */
	private static CaseSpec nullTerminal(final boolean fixed){
		return new CaseSpec("null-terminal",
			lists(list(0, readList(0)), terminalNull()),
			expect(fixed,
				NO_RETURNS,
				new String[]{"fetch0", "fetchNull"},
				new String[]{"0:false"},
				new String[]{"fetch0", "return0", "fetchNull"}));
	}

	/** Selects the baseline or fixed oracle. */
	private static Expect expect(final boolean fixed, final String[] baselineReturns,
			final String[] baselineEvents, final String[] fixedReturns,
			final String[] fixedEvents){
		return fixed ? new Expect(fixedReturns, fixedEvents) :
			new Expect(baselineReturns, baselineEvents);
	}

	/** Creates a normal numbered list. */
	private static ListNum<Read> list(final long id, final ArrayList<Read> reads){
		return new ListNum<Read>(reads, id);
	}

	/** Returns null with the right generic type for a null terminal result. */
	private static ListNum<Read> terminalNull(){
		return null;
	}

	/** Wraps a finite sequence of normal, empty-terminal and null-terminal events. */
	@SafeVarargs
	private static ListNum<Read>[] lists(final ListNum<Read>... lists){
		return lists;
	}

	/** Creates one 1 bp synthetic read. */
	private static ArrayList<Read> readList(final long id){
		final ArrayList<Read> reads=new ArrayList<Read>(1);
		reads.add(new Read(new byte[] {'A'}, null, "one_base_"+id, id, false));
		return reads;
	}

	/** Checks exact resource statics that should stay untouched by the public factory. */
	private static void verifyResourceStatics(){
		if(GeneCaller.trnaLibrary!=null){
			throw new AssertionError("GeneCaller.trnaLibrary must be null before reflection: "
				+GeneCaller.trnaLibrary.length);
		}
		if(!GeneCaller.ncrnaFamilies.isEmpty()){
			throw new AssertionError("GeneCaller.ncrnaFamilies must be empty before reflection: "
				+GeneCaller.ncrnaFamilies);
		}
	}

	/** Checks pinned model RNA count, lengthSum and derived window values. */
	private static void verifyModel(final GeneModel pgm){
		checkContainer("tRNA", pgm.statstRNA, 165632L, 12949179L, 78);
		checkContainer("16S", pgm.stats16S, 5102L, 7778917L, 1524);
		checkContainer("23S", pgm.stats23S, 4837L, 14172241L, 2929);
		checkContainer("5S", pgm.stats5S, 7793L, 904807L, 116);
		checkContainer("18S", pgm.stats18S, 1733L, 3149717L, 1817);
	}

	/** Checks one loaded RNA container. */
	private static void checkContainer(final String name, final StatsContainer sc,
			final long lengthCount, final long lengthSum, final int lengthAvg){
		if(sc.lengthCount!=lengthCount || sc.lengthSum!=lengthSum || sc.lengthAvg!=lengthAvg){
			throw new AssertionError(name+" model mismatch: count="+sc.lengthCount+
				" lengthSum="+sc.lengthSum+" lengthAvg="+sc.lengthAvg);
		}
		if(sc.lengthAvg<=2){
			throw new AssertionError(name+" model window must exceed 2: "+sc.lengthAvg);
		}
	}

	/** Converts emitted gene reads to a fixture diagnostic. */
	private static String geneRows(final ArrayList<Read> genes){
		final StringBuilder sb=new StringBuilder();
		for(final Read r : genes){
			if(sb.length()>0){sb.append(';');}
			sb.append(r.id).append('\t').append(r.length()).append('\t');
			if(r.bases==null){sb.append("null");}
			else{sb.append(new String(r.bases, StandardCharsets.US_ASCII));}
		}
		return sb.toString();
	}

	/** Rethrows the original reflective target while recording what failed. */
	private static RuntimeException targetFailure(final Throwable target){
		final StackTraceElement[] trace=target.getStackTrace();
		final String top=trace.length<1 ? "<no-frame>" : trace[0].toString();
		System.err.println("callGenes target exception\t"+target.getClass().getName()
			+'\t'+target.getMessage()+'\t'+top);
		if(target instanceof RuntimeException){throw (RuntimeException)target;}
		if(target instanceof Error){throw (Error)target;}
		throw new AssertionError("callGenes threw "+target.getClass().getName()
			+": "+target.getMessage()+" @ "+top, target);
	}

	/** Prints the actual finite observation before checking its oracles. */
	private static void emitObservation(final String name, final String mode,
			final FiniteCris cris, final int geneCount){
		System.out.println("case\t"+mode+'\t'+name+"\treturns="+cris.returns+
			"\tevents="+cris.events+"\tgenes="+geneCount);
	}

	/** Parsed launcher arguments. */
	private static final class Config{

		/** Parses a mode=baseline|fixed invocation. */
		Config(final String[] args){
			String mode_=null;
			String resourceRoot_=null;
			for(final String arg : args){
				if(arg.startsWith("mode=")){mode_=arg.substring("mode=".length());}
				else if(arg.startsWith("resourceRoot=")){
					resourceRoot_=arg.substring("resourceRoot=".length());
				}
				else{throw new IllegalArgumentException("Unknown argument: "+arg);}
			}
			if("baseline".equals(mode_)){fixed=false;}
			else if("fixed".equals(mode_)){fixed=true;}
			else{throw new IllegalArgumentException("Missing or unknown mode: "+mode_);}
			if(resourceRoot_==null || resourceRoot_.length()<1){
				throw new IllegalArgumentException("Missing resourceRoot.");
			}
			mode=mode_;
			resourceRoot=resourceRoot_;
		}

		/** Returns the designated runtime root for resources. */
		File resourceRoot() throws IOException{
			final File root=new File(resourceRoot).getCanonicalFile();
			if(!root.isDirectory()){throw new AssertionError("resourceRoot is not a directory: "+root);}
			return root;
		}

		final String mode;
		final String resourceRoot;
		final boolean fixed;
	}

	/** One finite case. */
	private static final class CaseSpec{

		/** Constructs a case. */
		CaseSpec(final String name_, final ListNum<Read>[] lists_, final Expect expect_){
			name=name_;
			lists=lists_;
			expect=expect_;
		}

		/** Runs this case through CheckStrand.callGenes and checks all oracles. */
		void run(final String mode, final Method callGenes, final GeneModel pgm) throws Exception{
			verifyResourceStatics();
			final FiniteCris cris=new FiniteCris(name, lists);
			final GeneCaller gCaller=CallGenes.makeGeneCaller(pgm);
			ArrayList<Read> genes=null;
			Throwable target=null;
			try{
				@SuppressWarnings("unchecked")
				final ArrayList<Read> fetched=(ArrayList<Read>)callGenes.invoke(null, cris, gCaller);
				genes=fetched;
			}catch(final InvocationTargetException e){
				target=e.getTargetException();
			}
			emitObservation(name, mode, cris, genes==null ? -1 : genes.size());
			if(target!=null){throw targetFailure(target);}
			if(genes==null){throw new AssertionError(name+" "+mode+" returned null gene list");}
			if(!genes.isEmpty()){
				throw new AssertionError(name+" "+mode+" emitted genes: "+geneRows(genes));
			}
			expect.check(name, mode, cris);
		}

		final String name;
		final ListNum<Read>[] lists;
		final Expect expect;
	}

	/** Exact expected stream observations. */
	private static final class Expect{

		/** Constructs an expected observation. */
		Expect(final String[] returns_, final String[] events_){
			returns=returns_;
			events=events_;
		}

		/** Checks returned IDs and event order. */
		void check(final String name, final String mode, final FiniteCris cris){
			assertEquals(name, mode, "returns", returns, cris.returns);
			assertEquals(name, mode, "events", events, cris.events);
		}

		final String[] returns;
		final String[] events;
	}

	/** Finite stream that records every fetch and return. */
	private static final class FiniteCris extends ConcurrentReadInputStream{

		/** Constructs a finite fake stream. */
		FiniteCris(final String name_, final ListNum<Read>[] lists_){
			super("checkstrand-batch-return-"+name_);
			owner=Thread.currentThread();
			name=name_;
			lists=lists_;
		}

		@Override
		public synchronized void start(){
			throw new AssertionError(name+" must not start the fake stream.");
		}

		@Override
		public synchronized ListNum<Read> nextList(){
			checkOwner();
			assert(next<lists.length) : name+" requested too many batches.";
			final ListNum<Read> ln=lists[next];
			next++;
			events.add(ln==null ? "fetchNull" : "fetch"+ln.id);
			return ln;
		}

		@Override
		public synchronized void returnList(final long id, final boolean poison){
			checkOwner();
			events.add("return"+id);
			returns.add(id+":"+poison);
			assert(id>=0 && id<returned.length) : name+" returned out-of-bounds id "+id;
			assert(!returned[(int)id]) : name+" returned id "+id+" twice.";
			returned[(int)id]=true;
		}

		@Override public void run(){}
		@Override public void shutdown(){}
		@Override public void restart(){throw new UnsupportedOperationException(name);}
		@Override public void close(){}
		@Override public boolean paired(){return false;}
		@Override public Object[] producers(){return new Object[0];}
		@Override public boolean errorState(){return false;}
		@Override public void setSampleRate(final float rate, final long seed){}
		@Override public long basesIn(){return 0;}
		@Override public long readsIn(){return 0;}
		@Override public boolean verbose(){return false;}

		/** Checks that all calls stay on the fixture thread. */
		private void checkOwner(){
			assert(Thread.currentThread()==owner) :
				name+" must not call nextList/returnList from a real worker thread.";
		}

		final Thread owner;
		final String name;
		final ListNum<Read>[] lists;
		final ArrayList<String> returns=new ArrayList<String>();
		final ArrayList<String> events=new ArrayList<String>();
		final boolean[] returned=new boolean[8];
		int next=0;
	}

	/** One exact pinned readable resource. */
	private static final class Resource{

		/** Constructs a preflighted resource. */
		Resource(final String path_, final File file_){
			path=path_;
			file=file_;
		}

		/** Resolves and verifies one canonical readable resource. */
		static Resource preflight(final File resourceRoot, final String query,
				final String relative, final long bytes, final String sha80) throws IOException{
			final String path=Data.findPath(query, true);
			if(path==null){throw new AssertionError(query+" resolved to null");}
			final File file=new File(path).getCanonicalFile();
			if(!file.isFile() || !file.canRead()){
				throw new AssertionError(query+" resolved to unreadable "+file);
			}
			final File expected=new File(resourceRoot, relative).getCanonicalFile();
			if(!file.equals(expected)){
				throw new AssertionError(query+" resolved to "+file+" not "+expected);
			}
			if(file.length()!=bytes){
				throw new AssertionError(query+" length "+file.length()+" not "+bytes);
			}
			final String observed=sha80(file);
			if(!sha80.equals(observed)){
				throw new AssertionError(query+" sha80 "+observed+" not "+sha80);
			}
			return new Resource(path, file);
		}

		final String path;
		final File file;
	}

	/** Checks an ArrayList of strings against an exact array. */
	private static void assertEquals(final String name, final String mode, final String label,
			final String[] expected, final ArrayList<String> observed){
		final String[] array=observed.toArray(new String[observed.size()]);
		if(!Arrays.equals(expected, array)){
			throw new AssertionError(name+" "+mode+" "+label+" expected "
				+Arrays.toString(expected)+" observed "+Arrays.toString(array));
		}
	}

	/** Returns the final 80 bits of a file's SHA-256 digest as lowercase hex. */
	private static String sha80(final File file) throws IOException{
		try{
			final MessageDigest md=MessageDigest.getInstance("SHA-256");
			final byte[] buffer=new byte[8192];
			final FileInputStream fis=new FileInputStream(file);
			try{
				for(int len=fis.read(buffer); len>=0; len=fis.read(buffer)){
					if(len>0){md.update(buffer, 0, len);}
				}
			}finally{
				fis.close();
			}
			final byte[] digest=md.digest();
			final char[] hex=new char[20];
			for(int i=0, d=digest.length-10; i<10; i++, d++){
				final int b=digest[d]&0xFF;
				hex[2*i]=HEX[b>>>4];
				hex[2*i+1]=HEX[b&15];
			}
			return new String(hex);
		}catch(final NoSuchAlgorithmException e){
			throw new AssertionError(e);
		}
	}

	private static final String[] NO_RETURNS=new String[0];
	private static final char[] HEX="0123456789abcdef".toCharArray();
}
