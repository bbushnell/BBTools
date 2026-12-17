package test.jgi;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Locale;

import jgi.GreedyBarCodeFinder;

/**
 * Baseline and fixed controls for GreedyBarCodeFinder k-bound handling.
 * Run with assertions enabled and an explicit {@code mode=baseline|fixed}.
 *
 * @author Jean
 */
public final class GreedyBarCodeFinderBoundsTest{

	/** Runs mode=baseline or mode=fixed. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		require(assertions, "Run with assertions enabled through dev/greedybarcodeboundstest.sh.");
		final String mode=parseMode(args);
		final Method mainOld=packageHelper("mainOld", Integer.TYPE, Integer.TYPE,
			ArrayList.class);
		final Method wrapper=packageHelper("test", Integer.TYPE, Integer.TYPE,
			int[].class, ArrayList.class);
		if(mode.equals("baseline")){runBaseline(mainOld, wrapper);}
		else if(mode.equals("fixed")){runFixed(mainOld, wrapper);}
		else{throw new IllegalArgumentException("mode must be baseline or fixed: "+mode);}
	}

	/** Checks safe current behavior without calling any unbounded invalid search. */
	private static void runBaseline(final Method mainOld, final Method wrapper)
			throws Exception{
		construct("1", "1");
		pass("baseline constructor k=1 accepted");
		construct("15", "1");
		pass("baseline constructor k=15 accepted");
		for(final int k : INVALID_CONSTRUCTORS){
			construct(Integer.toString(k), "1");
			pass("baseline constructor k="+k+" accepted");
		}

		final ArrayList<String> mainList=new ArrayList<String>();
		final int mainCount=invokeMainOld(mainOld, 32, 1, mainList);
		check(mainCount==1, "baseline mainOld k=32 count was "+mainCount);
		check(mainList.equals(Arrays.asList(A32)),
			"baseline mainOld k=32 list was "+mainList);
		pass("baseline mainOld k=32 count=1 list="+A32);

		final ArrayList<String> wrapperList=new ArrayList<String>();
		final int[] callerScratch=new int[] {7, 8};
		final int wrapperCount=invokeWrapper(wrapper, 32, 1, callerScratch, wrapperList);
		check(wrapperCount==1, "baseline wrapper k=32 count was "+wrapperCount);
		check(wrapperList.equals(Arrays.asList(A32)),
			"baseline wrapper k=32 list was "+wrapperList);
		check(Arrays.equals(callerScratch, new int[] {7, 8}),
			"baseline wrapper k=32 caller scratch was "+Arrays.toString(callerScratch));
		pass("baseline wrapper k=32 count=1 list="+A32+" callerScratch=[7, 8]");

		check(construct("1", "1", "0").find(0)==4,
			"baseline find k=1 rounds=0 did not yield 4");
		pass("baseline find k=1 rounds=0 count=4");
		check(construct("1", "1", "-7").find(-7)==4,
			"baseline find k=1 rounds=-7 did not yield 4");
		pass("baseline find k=1 rounds=-7 count=4");
		pass("baseline complete");
	}

	/** Checks fixed early k rejection and valid behavior without unbounded fallback calls. */
	private static void runFixed(final Method mainOld, final Method wrapper)
			throws Exception{
		construct("1", "1");
		pass("fixed constructor k=1 accepted");
		construct("15", "1");
		pass("fixed constructor k=15 accepted");
		for(final int k : INVALID_CONSTRUCTORS){
			expectKException("fixed constructor", k, new Thrower(){
				@Override
				public void run() throws Exception{construct(Integer.toString(k), "1");}
			});
		}

		expectNumberFormat("fixed constructor bad hdist precedence", new Thrower(){
			@Override
			public void run() throws Exception{construct("0", "notAnInt");}
		});
		expectNumberFormat("fixed constructor bad rounds precedence", new Thrower(){
			@Override
			public void run() throws Exception{construct("0", "1", "notAnInt");}
		});

		for(final int k : INVALID_CONSTRUCTORS){
			final TripwireList mainList=tripwireList();
			expectKExceptionWithState("fixed mainOld", k, mainList, null,
				new Thrower(){
					@Override
					public void run() throws Exception{invokeMainOld(mainOld, k, 1, mainList);}
				});
		}

		for(final int k : INVALID_WRAPPERS){
			final int[] scratch=new int[] {7, 8};
			final TripwireList wrapperList=tripwireList();
			expectKExceptionWithState("fixed wrapper", k, wrapperList, scratch,
				new Thrower(){
					@Override
					public void run() throws Exception{invokeWrapper(wrapper, k, 1, scratch, wrapperList);}
				});
		}

		check(construct("1", "1", "0").find(0)==4,
			"fixed find k=1 rounds=0 did not yield 4");
		pass("fixed find k=1 rounds=0 count=4");
		check(construct("1", "1", "-7").find(-7)==4,
			"fixed find k=1 rounds=-7 did not yield 4");
		pass("fixed find k=1 rounds=-7 count=4");
		pass("fixed complete");
	}

	/** Requires an exact k exception before caller-owned state is touched. */
	private static void expectKExceptionWithState(final String label, final int k,
			final TripwireList list, final int[] scratch, final Thrower thrower)
			throws Exception{
		expectKException(label, k, thrower);
		check(list.clearCalls==0, label+" k="+k+" cleared caller list");
		check(list.equals(Arrays.asList(SENTINEL)),
			label+" k="+k+" list was "+list);
		if(scratch!=null){
			check(Arrays.equals(scratch, new int[] {7, 8}),
				label+" k="+k+" scratch was "+Arrays.toString(scratch));
		}
		pass(label+" k="+k+" preserved caller state");
	}

	/** Requires an exact IllegalArgumentException for one invalid k value. */
	private static void expectKException(final String label, final int k,
			final Thrower thrower) throws Exception{
		try{
			thrower.run();
		}catch(final IllegalArgumentException iae){
			check(iae.getClass()==IllegalArgumentException.class,
				label+" k="+k+" exception class was "+iae.getClass().getName());
			final String message=iae.getMessage();
			final String expected="k must be in 1..15: "+k;
			check(expected.equals(message), label+" k="+k+" message was <"+
				message+"> expected <"+expected+">");
			pass(label+" k="+k+" rejected message="+message);
			return;
		}
		throw new AssertionError(label+" k="+k+" did not throw IllegalArgumentException");
	}

	/** Requires bad hdist/rounds parsing to remain earlier than k validation. */
	private static void expectNumberFormat(final String label, final Thrower thrower)
			throws Exception{
		try{
			thrower.run();
		}catch(final NumberFormatException nfe){
			check(nfe.getClass()==NumberFormatException.class,
				label+" exception class was "+nfe.getClass().getName());
			pass(label+" NumberFormatException");
			return;
		}
		throw new AssertionError(label+" did not throw NumberFormatException");
	}

	/** Parses the required key=value fixture mode. */
	private static String parseMode(final String[] args){
		String mode=null;
		for(final String arg : args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected key=value argument: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			final String value=arg.substring(equals+1);
			if(key.equals("mode")){mode=value;}
			else{throw new IllegalArgumentException("Unknown option: "+arg);}
		}
		require(mode!=null, "mode=baseline|fixed is required");
		require(mode.equals("baseline") || mode.equals("fixed"),
			"mode must be baseline or fixed: "+mode);
		return mode;
	}

	/** Resolves a package helper without changing product visibility. */
	private static Method packageHelper(final String name, final Class<?>... params)
			throws NoSuchMethodException{
		final Method method=GreedyBarCodeFinder.class.getDeclaredMethod(name, params);
		method.setAccessible(true);
		return method;
	}

	/** Invokes package GreedyBarCodeFinder.mainOld(k, hdist, list). */
	private static int invokeMainOld(final Method mainOld, final int k, final int hdist,
			final ArrayList<String> list) throws Exception{
		try{
			return ((Integer)mainOld.invoke(null, k, hdist, list)).intValue();
		}catch(final InvocationTargetException e){throw cause(e);}
	}

	/** Invokes package GreedyBarCodeFinder.test(k, hdist, scratch, list). */
	private static int invokeWrapper(final Method wrapper, final int k, final int hdist,
			final int[] scratch, final ArrayList<String> list) throws Exception{
		try{
			return ((Integer)wrapper.invoke(null, k, hdist, scratch, list)).intValue();
		}catch(final InvocationTargetException e){throw cause(e);}
	}

	/** Rethrows a reflected helper cause without hiding assertion failures. */
	private static Exception cause(final InvocationTargetException e){
		final Throwable cause=e.getCause();
		if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
		if(cause instanceof Error){throw (Error)cause;}
		return new Exception(cause);
	}

	/** Constructs a finder from k and hdist strings. */
	private static GreedyBarCodeFinder construct(final String k, final String hdist){
		return new GreedyBarCodeFinder(new String[] {k, hdist});
	}

	/** Constructs a finder from k, hdist and rounds strings. */
	private static GreedyBarCodeFinder construct(final String k, final String hdist,
			final String rounds){
		return new GreedyBarCodeFinder(new String[] {k, hdist, rounds});
	}

	/** Makes a list that makes unguarded helper clearing fail before enumeration. */
	private static TripwireList tripwireList(){
		final TripwireList list=new TripwireList();
		list.add(SENTINEL);
		return list;
	}

	/** Throws an assertion for a failed invariant. */
	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/** Throws an illegal-argument error for a caller configuration problem. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	/** Emits one literal oracle line. */
	private static void pass(final String message){
		System.out.println("PASS "+message);
	}

	/** Caller-list sentinel that prevents unguarded invalid helper enumeration. */
	private static final class TripwireList extends ArrayList<String>{
		@Override
		public void clear(){
			clearCalls++;
			throw new AssertionError("invalid k reached caller list clear");
		}

		private int clearCalls=0;
		private static final long serialVersionUID=1L;
	}

	/** Checked action for exact exception controls. */
	private interface Thrower{
		void run() throws Exception;
	}

	private static final int[] INVALID_CONSTRUCTORS={-1, 0, 16, 32,
		Integer.MIN_VALUE, Integer.MAX_VALUE};
	private static final int[] INVALID_WRAPPERS={-16, 0, 16, 32, Integer.MIN_VALUE};
	private static final String A32="AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
	private static final String SENTINEL="sentinel";
}
