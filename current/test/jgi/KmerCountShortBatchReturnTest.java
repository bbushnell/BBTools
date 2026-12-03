package test.jgi;

import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;

import jgi.KmerCountShort;
import stream.ConcurrentReadInputStream;
import stream.Read;
import structures.ListNum;

/**
 * Direct KmerCountShort worker batch-return checks with a finite fake CRIS.
 * <p>
 * Expected usage: {@code case=<name> expect=baseline|fixed workdir=<dir>}.
 * The fixture invokes {@link KmerCountShort.ProcessThread#run()} directly, so
 * no input-producer thread or worker thread is started.
 *
 * @author Jean
 */
public final class KmerCountShortBatchReturnTest{

	/** Runs one finite worker case for one expected implementation. */
	public static void main(final String[] args){
		boolean assertions=false;
		assert(assertions=true);
		if(!assertions){throw new IllegalStateException("Run with -ea.");}
		final Config config=new Config(args);
		caseFor(config.caseName, config.fixed).run(config.expect);
		System.out.println(config.caseName+'\t'+config.expect+"\tPASS");
	}

	/** Builds the selected fresh case. */
	private static CaseSpec caseFor(final String name, final boolean fixed){
		if("null-element".equals(name)){return nullElement(fixed);}
		if("healthy-normal-empty".equals(name)){return healthyEmptyTerminal(fixed);}
		if("healthy-normal-null".equals(name)){return healthyNullTerminal(fixed);}
		if("initial-empty".equals(name)){return initialEmpty(fixed);}
		if("initial-null".equals(name)){return initialNull(fixed);}
		if("return-only-failure".equals(name)){return returnOnlyFailure(fixed);}
		if("dual-failure-distinct".equals(name)){return dualFailureDistinct(fixed);}
		if("dual-error-distinct".equals(name)){return dualErrorDistinct(fixed);}
		if("dual-failure-same".equals(name)){return dualFailureSame(fixed);}
		throw new IllegalArgumentException("Unknown case: "+name);
	}

	/** Baseline exception before the ordinary normal-list return. */
	private static CaseSpec nullElement(final boolean fixed){
		return new CaseSpec("null-element",
			lists(list(0, nullReadList())),
			null,
			expect(fixed, FailureKind.NULL_ELEMENT, 1,
				fixed ? new String[]{"0:false"} : NO_RETURNS, 0, 0));
	}

	/** Healthy normal batch followed by an empty terminal batch. */
	private static CaseSpec healthyEmptyTerminal(final boolean fixed){
		return new CaseSpec("healthy-normal-empty",
			lists(list(0, readList()), list(1, new ArrayList<Read>())),
			null,
			expect(fixed, FailureKind.NONE, 2, new String[]{"0:false", "1:true"}, 0, 0));
	}

	/** Healthy normal batch followed by a null terminal result. */
	private static CaseSpec healthyNullTerminal(final boolean fixed){
		return new CaseSpec("healthy-normal-null",
			lists(list(0, readList()), terminalNull()),
			null,
			expect(fixed, FailureKind.NONE, 2, new String[]{"0:false"}, 0, 0));
	}

	/** Empty terminal batch before any normal batch. */
	private static CaseSpec initialEmpty(final boolean fixed){
		return new CaseSpec("initial-empty",
			lists(list(1, new ArrayList<Read>())),
			null,
			expect(fixed, FailureKind.NONE, 1, new String[]{"1:true"}, 0, 0));
	}

	/** Null terminal before any normal batch. */
	private static CaseSpec initialNull(final boolean fixed){
		return new CaseSpec("initial-null",
			lists(terminalNull()),
			null,
			expect(fixed, FailureKind.NONE, 1, NO_RETURNS, 0, 0));
	}

	/** Successful processing followed by a returnList failure. */
	private static CaseSpec returnOnlyFailure(final boolean fixed){
		final Throwable returnFailure=new RuntimeSentinel("return-only");
		return new CaseSpec("return-only-failure",
			lists(list(0, readList()), list(1, new ArrayList<Read>())),
			returnFailure,
			expect(fixed, FailureKind.RETURN, 1, new String[]{"0:false"}, 0, 0).
				withReturnFailure(returnFailure));
	}

	/** processList failure plus a distinct returnList failure after the future fix. */
	private static CaseSpec dualFailureDistinct(final boolean fixed){
		final Throwable processingFailure=new RuntimeSentinel("process-distinct");
		final Throwable returnFailure=new RuntimeSentinel("return-distinct");
		return new CaseSpec("dual-failure-distinct",
			lists(throwingList(0, processingFailure)),
			returnFailure,
			expect(fixed, FailureKind.PROCESS, 1,
				fixed ? new String[]{"0:false"} : NO_RETURNS,
				fixed ? 1 : 0, 2).
				withProcessingFailure(processingFailure).
				withReturnFailure(returnFailure));
	}

	/** Error processList failure plus a distinct Error returnList failure after the future fix. */
	private static CaseSpec dualErrorDistinct(final boolean fixed){
		final Throwable processingFailure=new ErrorSentinel("process-error-distinct");
		final Throwable returnFailure=new ErrorSentinel("return-error-distinct");
		return new CaseSpec("dual-error-distinct",
			lists(throwingList(0, processingFailure)),
			returnFailure,
			expect(fixed, FailureKind.PROCESS, 1,
				fixed ? new String[]{"0:false"} : NO_RETURNS,
				fixed ? 1 : 0, 2).
				withProcessingFailure(processingFailure).
				withReturnFailure(returnFailure));
	}

	/** processList failure plus the same returnList failure object after the future fix. */
	private static CaseSpec dualFailureSame(final boolean fixed){
		final Throwable shared=new RuntimeSentinel("process-and-return-same");
		return new CaseSpec("dual-failure-same",
			lists(throwingList(0, shared)),
			shared,
			expect(fixed, FailureKind.PROCESS, 1,
				fixed ? new String[]{"0:false"} : NO_RETURNS, 0, 2).
				withProcessingFailure(shared).
				withReturnFailure(shared));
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

	/** Creates a list that throws exactly failure during processList's first get. */
	private static ListNum<Read> throwingList(final long id, final Throwable failure){
		final ThrowingList list=new ThrowingList(failure);
		list.add(read("ACGT", 0));
		return list(id, list);
	}

	/** Creates one healthy read in a mutable list. */
	private static ArrayList<Read> readList(){
		final ArrayList<Read> reads=new ArrayList<Read>();
		reads.add(read("ACGT", 0));
		return reads;
	}

	/** Creates one literal-null element in a mutable list. */
	private static ArrayList<Read> nullReadList(){
		final ArrayList<Read> reads=new ArrayList<Read>();
		reads.add(null);
		return reads;
	}

	/** Creates one unvalidated read. */
	private static Read read(final String bases, final long id){
		return new Read(bases.getBytes(StandardCharsets.US_ASCII), null, "read_"+id, id, false);
	}

	/** Builds an expected result. */
	private static Expect expect(final boolean fixed, final FailureKind failure,
			final int nextCalls, final String[] returns, final int suppressed,
			final int injectionGetCalls){
		return new Expect(fixed, failure, nextCalls, returns, suppressed, injectionGetCalls);
	}

	/** One fixture case. */
	private static final class CaseSpec{

		/** Constructs a case. */
		CaseSpec(final String name_, final ListNum<Read>[] lists_,
				final Throwable returnFailure_, final Expect expect_){
			name=name_;
			lists=lists_;
			returnFailure=returnFailure_;
			expect=expect_;
		}

		/** Runs and checks this case. */
		void run(final String mode){
			final FiniteCris cris=new FiniteCris(name, returnFailure, lists);
			final DirectWorker worker=new DirectWorker(cris);
			Throwable failure=null;
			try{
				worker.run();
			}catch(final Throwable t){
				failure=t;
			}
			expect.check(name, mode, failure, cris, worker);
		}

		final String name;
		final ListNum<Read>[] lists;
		final Throwable returnFailure;
		final Expect expect;
	}

	/** Parsed launcher arguments. */
	private static final class Config{

		/** Parses a case/expect/workdir invocation. */
		Config(final String[] args){
			String expect_=null;
			String caseName_=null;
			Path workdir_=null;
			for(final String arg : args){
				if(arg.startsWith("case=")){caseName_=arg.substring("case=".length());}
				else if(arg.startsWith("expect=")){expect_=arg.substring("expect=".length());}
				else if(arg.startsWith("workdir=")){
					workdir_=Paths.get(arg.substring("workdir=".length()));
				}else{
					throw new IllegalArgumentException("Unknown argument: "+arg);
				}
			}
			if(caseName_==null){throw new IllegalArgumentException("Missing case.");}
			if(expect_==null){throw new IllegalArgumentException("Missing expect.");}
			if(workdir_==null){throw new IllegalArgumentException("Missing workdir.");}
			if("baseline".equals(expect_)){fixed=false;}
			else if("fixed".equals(expect_)){fixed=true;}
			else{throw new IllegalArgumentException("Unknown expect: "+expect_);}
			caseName=caseName_;
			expect=expect_;
			workdir=workdir_;
		}

		final String caseName;
		final String expect;
		final boolean fixed;
		final Path workdir;
	}

	/** Expected outcome for one case and implementation generation. */
	private static final class Expect{

		/** Constructs expected values. */
		Expect(final boolean fixed_, final FailureKind failure_,
				final int nextCalls_, final String[] returns_, final int suppressed_,
				final int injectionGetCalls_){
			fixed=fixed_;
			failure=failure_;
			nextCalls=nextCalls_;
			returns=returns_;
			suppressed=suppressed_;
			injectionGetCalls=injectionGetCalls_;
		}

		/** Mutates this expectation to require the exact processing failure. */
		Expect withProcessingFailure(final Throwable processingFailure_){
			processingFailure=processingFailure_;
			return this;
		}

		/** Mutates this expectation to require the exact return failure. */
		Expect withReturnFailure(final Throwable returnFailure_){
			returnFailure=returnFailure_;
			return this;
		}

		/** Checks the actual outcome and fake stream boundary. */
		void check(final String name, final String mode, final Throwable actual,
				final FiniteCris cris, final DirectWorker worker){
			System.out.println(observed(name, mode, actual, cris, worker));
			assert(worker.startCalls==0) : name+" must not call worker start().";
			assert(cris.startCalls==0) : name+" must not call fake CRIS start().";
			assert(cris.nextCalls==nextCalls) :
				name+" expected "+nextCalls+" nextList calls but saw "+cris.nextCalls;
			assert(cris.returns.equals(Arrays.asList(returns))) :
				name+" expected returns "+Arrays.toString(returns)+" but saw "+cris.returns;
			assert(cris.injectionGetCalls()==injectionGetCalls) :
				name+" expected "+injectionGetCalls+" injected get calls but saw "+
				cris.injectionGetCalls();
			if(failure==FailureKind.NONE){
				assert(actual==null) : name+" should return normally on "+
					(fixed ? "fixed" : "baseline")+" but threw "+actual;
			}else if(failure==FailureKind.NULL_ELEMENT){
				assert(actual!=null && actual.getClass()==NullPointerException.class) :
					name+" must throw the literal null-element NullPointerException: "+actual;
				final StackTraceElement[] stack=actual.getStackTrace();
				assert(stack.length>0 &&
					KmerCountShort.ProcessThread.class.getName().equals(stack[0].getClassName()) &&
					"processList".equals(stack[0].getMethodName())) :
					name+" NullPointerException must originate at ProcessThread.processList: "+
					Arrays.toString(stack);
			}else if(failure==FailureKind.PROCESS){
				assert(actual==processingFailure) :
					name+" must throw the exact fixture processing failure: "+actual;
			}else if(failure==FailureKind.RETURN){
				assert(actual==returnFailure) :
					name+" must throw the exact fixture return failure: "+actual;
			}else{
				throw new AssertionError("Unhandled failure kind: "+failure);
			}
			final Throwable[] suppressedFailures=(actual==null ? NO_SUPPRESSED : actual.getSuppressed());
			assert(suppressedFailures.length==suppressed) :
				name+" expected "+suppressed+" suppressed failures but saw "+
				suppressedFailures.length;
			if(suppressed>0){
				assert(suppressedFailures[0]==returnFailure) :
					name+" must suppress the exact return failure.";
			}
		}

		/** Formats one stable pre-assert observation row. */
		private String observed(final String name, final String mode, final Throwable actual,
				final FiniteCris cris, final DirectWorker worker){
			return "observed\tcase="+name+
				"\tmode="+mode+
				"\tnext="+cris.nexts+
				"\treturn="+cris.returns+
				"\tfailure="+failureClass(actual)+
				"\ttopFrame="+topFrame(actual)+
				"\torigin="+failureOrigin(actual)+
				"\tprimaryProcessing="+(actual!=null && actual==processingFailure)+
				"\tprimaryReturn="+(actual!=null && actual==returnFailure)+
				"\tsuppressedCount="+suppressedCount(actual)+
				"\tsuppressedReturn="+suppressedContains(actual, returnFailure)+
				"\tcrisStarts="+cris.startCalls+
				"\tworkerStarts="+worker.startCalls+
				"\tinjectionGets="+cris.injectionGetCalls();
		}

		/** Formats the thrown class without identity-dependent text. */
		private String failureClass(final Throwable actual){
			return actual==null ? "none" : actual.getClass().getName();
		}

		/** Classifies the primary failure source. */
		private String failureOrigin(final Throwable actual){
			if(actual==null){return "none";}
			if(actual==processingFailure){return "process-injection";}
			if(actual==returnFailure){return "return-injection";}
			if(processListNullPointer(actual)){return "process-list";}
			return "unexpected";
		}

		/** Formats the actual top stack frame as class/method, or none. */
		private String topFrame(final Throwable actual){
			if(actual==null || actual.getStackTrace().length==0){return "none";}
			final StackTraceElement element=actual.getStackTrace()[0];
			return element.getClassName()+"."+element.getMethodName();
		}

		/** Returns true only for the literal null element failure in processList. */
		private boolean processListNullPointer(final Throwable actual){
			if(actual==null || actual.getClass()!=NullPointerException.class){return false;}
			final StackTraceElement[] stack=actual.getStackTrace();
			return stack.length>0 &&
				KmerCountShort.ProcessThread.class.getName().equals(stack[0].getClassName()) &&
				"processList".equals(stack[0].getMethodName());
		}

		/** Counts suppressed failures without depending on a non-null primary. */
		private int suppressedCount(final Throwable actual){
			return actual==null ? 0 : actual.getSuppressed().length;
		}

		/** Returns true if the exact throwable is present as suppressed. */
		private boolean suppressedContains(final Throwable actual, final Throwable expected){
			if(actual==null || expected==null){return false;}
			for(final Throwable suppressedFailure : actual.getSuppressed()){
				if(suppressedFailure==expected){return true;}
			}
			return false;
		}

		final boolean fixed;
		final FailureKind failure;
		final int nextCalls;
		final String[] returns;
		final int suppressed;
		final int injectionGetCalls;
		Throwable processingFailure;
		Throwable returnFailure;
	}

	/** Failure identity expected from one case. */
	private enum FailureKind{
		NONE,
		NULL_ELEMENT,
		PROCESS,
		RETURN
	}

	/** ProcessThread subclass that rejects real thread starts. */
	private static final class DirectWorker extends KmerCountShort.ProcessThread{

		/** Constructs a directly invoked worker. */
		DirectWorker(final ConcurrentReadInputStream cris){
			super(cris, 0, 2, 1);
		}

		/** Fails if a case accidentally uses a real worker thread. */
		@Override
		public synchronized void start(){
			startCalls++;
			throw new AssertionError("Fixture must invoke run(), not Thread.start().");
		}

		int startCalls=0;
	}

	/** Finite stream that records every return attempt before optional injection. */
	private static final class FiniteCris extends ConcurrentReadInputStream{

		/** Constructs a finite fake stream. */
		FiniteCris(final String name_, final Throwable returnFailure_,
				final ListNum<Read>[] lists_){
			super("kmercountshort-batch-return-"+name_);
			owner=Thread.currentThread();
			name=name_;
			returnFailure=returnFailure_;
			lists=lists_;
		}

		@Override
		public synchronized void start(){
			startCalls++;
			throw new AssertionError(name+" must not start the fake stream.");
		}

		@Override
		public synchronized ListNum<Read> nextList(){
			checkOwner();
			assert(next<lists.length) : name+" requested too many batches.";
			nextCalls++;
			final ListNum<Read> ln=lists[next];
			next++;
			nexts.add(ln==null ? "null" : ln.id+":"+ln.size());
			return ln;
		}

		@Override
		public synchronized void returnList(final long id, final boolean poison){
			checkOwner();
			returns.add(id+":"+poison);
			assert(id>=0 && id<returned.length) : name+" returned an out-of-bounds id "+id;
			assert(!returned[(int)id]) : name+" returned id "+id+" twice.";
			returned[(int)id]=true;
			throwUnchecked(returnFailure);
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

		/** Checks that run() is still executing on the fixture thread. */
		private void checkOwner(){
			assert(Thread.currentThread()==owner) :
				name+" must not call nextList/returnList from a real worker thread.";
		}

		/** Counts processing-injection get calls. */
		private int injectionGetCalls(){
			int calls=0;
			for(final ListNum<Read> ln : lists){
				if(ln!=null && ln.list instanceof ThrowingList){
					calls+=((ThrowingList)ln.list).getCalls;
				}
			}
			return calls;
		}

		final Thread owner;
		final String name;
		final Throwable returnFailure;
		final ListNum<Read>[] lists;
		final ArrayList<String> nexts=new ArrayList<String>();
		final ArrayList<String> returns=new ArrayList<String>();
		final boolean[] returned=new boolean[8];
		int next=0;
		int nextCalls=0;
		int startCalls=0;
	}

	/** ArrayList that injects a fixture-owned Throwable inside processList. */
	private static final class ThrowingList extends ArrayList<Read>{

		/** Constructs a one-shot throwing list. */
		ThrowingList(final Throwable failure_){
			failure=failure_;
		}

		@Override
		public Read get(final int index){
			getCalls++;
			if(getCalls>1){throwUnchecked(failure);}
			return super.get(index);
		}

		private static final long serialVersionUID=1L;

		final Throwable failure;
		int getCalls=0;
	}

	/** Fixture-owned exact RuntimeException sentinel. */
	private static final class RuntimeSentinel extends RuntimeException{

		/** Constructs a sentinel with a case-specific message. */
		RuntimeSentinel(final String message){super(message);}

		private static final long serialVersionUID=1L;
	}

	/** Fixture-owned exact Error sentinel. */
	private static final class ErrorSentinel extends Error{

		/** Constructs a sentinel with a case-specific message. */
		ErrorSentinel(final String message){super(message);}

		private static final long serialVersionUID=1L;
	}

	/** Throws unchecked fixture failures from injected CRIS and list sites. */
	private static void throwUnchecked(final Throwable failure){
		if(failure==null){return;}
		if(failure instanceof RuntimeException){throw (RuntimeException)failure;}
		if(failure instanceof Error){throw (Error)failure;}
		throw new AssertionError(failure);
	}

	private static final String[] NO_RETURNS=new String[0];
	private static final Throwable[] NO_SUPPRESSED=new Throwable[0];
}
