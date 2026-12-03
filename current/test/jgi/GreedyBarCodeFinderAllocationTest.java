package test.jgi;

import java.lang.management.ManagementFactory;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Locale;

import jgi.GreedyBarCodeFinder;
import parse.Parser;
import shared.Random;

/**
 * Baseline and fixed controls for GreedyBarCodeFinder randomized scratch reuse.
 * <p>
 * Baseline mode exercises only the current four-argument wrapper and public
 * find(int) path.  Fixed mode is the only mode that resolves the future
 * five-argument helper, so baseline runs cannot pass because a repaired helper
 * is present or fail because it is still absent.
 *
 * @author Jean
 */
public final class GreedyBarCodeFinderAllocationTest{

	/** Runs mode=baseline, mode=fixed, mode=calibrate or mode=measure. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		require(assertions, "Run with assertions enabled through dev/greedybarcodeallocationtest.sh.");
		final Config config=new Config(args);
		final GreedyBarCodeFinderAllocationTest test=new GreedyBarCodeFinderAllocationTest();
		if(config.mode.equals("baseline")){test.baseline();}
		else if(config.mode.equals("fixed")){test.fixed();}
		else if(config.mode.equals("calibrate")){test.calibrate(config);}
		else if(config.mode.equals("measure")){test.measure(config);}
		else{throw new IllegalArgumentException("Unknown mode: "+config.mode);}
		System.out.println("GREEDY_BARCODE_ALLOCATION_"+config.mode+"\tPASS");
	}

	/** Checks current product wrapper and public find(int) contracts. */
	private void baseline() throws Exception{
		final Method wrapper=GreedyBarCodeFinder.class.getDeclaredMethod("test",
			Integer.TYPE, Integer.TYPE, int[].class, ArrayList.class);
		wrapper.setAccessible(true);
		checkWrapperAllFour(wrapper);
		checkWrapperZero(wrapper);
		checkWrapperNullList(wrapper);
		checkWrapperNullSet(wrapper);
		checkFind(1, 1, 0, 4);
		checkFind(1, 1, 3, 4);
		checkFind(1, 2, 3, 0);
		checkFind(8, 99, 0, 0);
	}

	/** Checks future fixed helper behavior with hand-derived scripted shuffles. */
	private void fixed() throws Exception{
		baseline();
		final Method helper=GreedyBarCodeFinder.class.getDeclaredMethod("test",
			Integer.TYPE, Integer.TYPE, int[].class, ArrayList.class, Random.class);
		helper.setAccessible(true);
		checkScriptedHelper(helper, new int[] {0, 0, 0, 0},
			new int[] {0, 1, 2, 3}, new String[] {"A", "C", "G", "T"});
		final int[] scratch=poisonedScratch();
		checkScriptedHelper(helper, scratch, new int[] {3, 2, 1, 0},
			new int[] {3, 0, 1, 2}, new String[] {"T", "A", "C", "G"});
		checkScriptedHelper(helper, scratch, new int[] {3, 2, 1, 0},
			new int[] {3, 0, 1, 2}, new String[] {"T", "A", "C", "G"});
	}

	/** Calibrates actual public find(rounds) once and emits locked measurement rounds. */
	private void calibrate(final Config config){
		final CounterAccess counters=CounterAccess.make();
		printProvenance(config, counters);
		warmup(config, counters);
		int rounds=config.rounds;
		Measurement calibrated=null;
		System.out.println("calibration	attempt	k	hdist	rounds	result	wallNanos	cpuNanos	allocatedBytes");
		for(int attempt=0; attempt<31; attempt++){
			calibrated=measureFind(config.k, config.hdist, rounds, counters);
			check(calibrated.result==config.expected, "Calibration result "+
				calibrated.result+" expected "+config.expected);
			System.out.println("calibration	"+attempt+'	'+config.k+'	'+config.hdist+
				'	'+rounds+'	'+calibrated.result+'	'+calibrated.wallNanos+
				'	'+calibrated.cpuNanos+'	'+calibrated.allocatedBytes);
			if(calibrated.wallNanos>=config.minNanos &&
				calibrated.cpuNanos>=config.minNanos){
				System.out.println("selectedRounds	"+rounds);
				return;
			}
			rounds=grow(rounds);
		}
		throw new AssertionError("Calibration did not reach "+config.minNanos+
			" ns wall and CPU: "+calibrated);
	}

	/** Measures actual public find(rounds) with caller-supplied locked rounds. */
	private void measure(final Config config){
		final CounterAccess counters=CounterAccess.make();
		printProvenance(config, counters);
		warmup(config, counters);
		System.out.println("phase	repeat	k	hdist	rounds	result	wallNanos	cpuNanos	allocatedBytes");
		for(int i=0; i<config.repeats; i++){
			final Measurement measurement=measureFind(config.k, config.hdist,
				config.rounds, counters);
			check(measurement.result==config.expected, "Measurement result "+
				measurement.result+" expected "+config.expected);
			System.out.println(config.phase+'	'+i+'	'+config.k+'	'+config.hdist+
				'	'+config.rounds+'	'+measurement.result+'	'+
				measurement.wallNanos+'	'+measurement.cpuNanos+'	'+
				measurement.allocatedBytes);
		}
	}

	/** Runs mandatory out-of-clock warmup at the configured locked rounds. */
	private static void warmup(final Config config, final CounterAccess counters){
		for(int i=0; i<config.warmups; i++){
			final Measurement warmup=measureFind(config.k, config.hdist,
				config.rounds, counters);
			check(warmup.result==config.expected, "Warmup result "+warmup.result+
				" expected "+config.expected);
		}
	}

	/** Doubles rounds while failing explicitly before signed integer overflow. */
	private static int grow(final int rounds){
		check(rounds<=Integer.MAX_VALUE/2,
			"Calibration rounds would overflow int when doubled: "+rounds);
		return Math.max(rounds+1, rounds*2);
	}

	/** Emits JVM, heap, fixture and counter provenance for matched measurements. */
	private static void printProvenance(final Config config, final CounterAccess counters){
		final Runtime runtime=Runtime.getRuntime();
		System.out.println("provenance	java.version	"+System.getProperty("java.version"));
		System.out.println("provenance	java.vm.name	"+System.getProperty("java.vm.name"));
		System.out.println("provenance	inputArguments	"+
			ManagementFactory.getRuntimeMXBean().getInputArguments());
		System.out.println("provenance	availableProcessors	"+runtime.availableProcessors());
		System.out.println("provenance	maxMemory	"+runtime.maxMemory());
		System.out.println("provenance	totalMemory	"+runtime.totalMemory());
		System.out.println("provenance	mode	"+config.mode);
		System.out.println("provenance	phase	"+config.phase);
		System.out.println("provenance	k	"+config.k);
		System.out.println("provenance	hdist	"+config.hdist);
		System.out.println("provenance	expected	"+config.expected);
		System.out.println("provenance	rounds	"+config.rounds);
		System.out.println("provenance	warmups	"+config.warmups);
		System.out.println("provenance	repeats	"+config.repeats);
		System.out.println("provenance	minNanos	"+config.minNanos);
		System.out.println("provenance	cpuCounter	"+counters.cpu.getClass().getName());
		System.out.println("provenance	allocationCounter	"+
			counters.allocation.getClass().getName());
	}

	/** Requires wrapper to ignore and preserve caller scratch while accepting all k=1 bases. */
	@SuppressWarnings("unchecked")
	private static void checkWrapperAllFour(final Method wrapper) throws Exception{
		final int[] sentinel=new int[] {77, 66, 55, 44};
		final ArrayList<String> list=new ArrayList<String>();
		list.add("stale");
		final int count=((Integer)wrapper.invoke(null, 1, 1, sentinel, list)).intValue();
		check(count==4, "k=1 hdist=1 wrapper count was "+count);
		check(Arrays.equals(sentinel, new int[] {77, 66, 55, 44}),
			"Wrapper mutated caller sentinel: "+Arrays.toString(sentinel));
		checkAllFour(list, "wrapper all-four list");
	}

	/** Requires hdist>k to select zero barcodes and clear the caller list. */
	private static void checkWrapperZero(final Method wrapper) throws Exception{
		final int[] sentinel=new int[] {4, 3, 2, 1};
		final ArrayList<String> list=new ArrayList<String>();
		list.add("stale");
		final int count=((Integer)wrapper.invoke(null, 1, 2, sentinel, list)).intValue();
		check(count==0, "k=1 hdist=2 wrapper count was "+count);
		check(list.isEmpty(), "k=1 hdist=2 wrapper list was "+list);
		check(Arrays.equals(sentinel, new int[] {4, 3, 2, 1}),
			"Zero-count wrapper mutated caller sentinel: "+Arrays.toString(sentinel));
	}

	/** Requires null list to be owned internally while preserving the returned count. */
	private static void checkWrapperNullList(final Method wrapper) throws Exception{
		final int all=((Integer)wrapper.invoke(null, 1, 1, new int[] {9}, null)).intValue();
		final int zero=((Integer)wrapper.invoke(null, 1, 2, new int[] {8}, null)).intValue();
		check(all==4, "Null-list all-four count was "+all);
		check(zero==0, "Null-list zero count was "+zero);
	}

	/** Requires the current null-set NPE to occur before list allocation or clearing. */
	private static void checkWrapperNullSet(final Method wrapper) throws Exception{
		final ArrayList<String> list=new ArrayList<String>();
		list.add("stale");
		try{
			wrapper.invoke(null, 1, 1, null, list);
			throw new AssertionError("Expected null set to throw NullPointerException");
		}catch(final InvocationTargetException e){
			check(e.getCause() instanceof NullPointerException,
				"Expected NPE cause, observed "+e.getCause());
		}
		check(list.size()==1 && "stale".equals(list.get(0)),
			"Null-set path mutated caller list: "+list);
	}

	/** Requires public find(int) to preserve order-independent selected counts. */
	private static void checkFind(final int k, final int hdist, final int rounds,
			final int expected){
		final GreedyBarCodeFinder finder=new GreedyBarCodeFinder(new String[] {
			String.valueOf(k), String.valueOf(hdist), String.valueOf(rounds)});
		final int observed=finder.find(rounds);
		check(observed==expected, "find("+rounds+") k="+k+" hdist="+hdist+
			" returned "+observed+" expected "+expected);
	}

	/** Invokes one future fixed helper run with a poisoned scratch array. */
	private static void checkScriptedHelper(final Method helper, final int[] draws,
			final int[] expectedScratch, final String[] expectedList) throws Exception{
		checkScriptedHelper(helper, poisonedScratch(), draws, expectedScratch, expectedList);
	}

	/** Invokes one future fixed helper run and verifies draw, scratch and list oracles. */
	@SuppressWarnings("unchecked")
	private static void checkScriptedHelper(final Method helper, final int[] scratch,
			final int[] draws, final int[] expectedScratch, final String[] expectedList)
			throws Exception{
		final ScriptedRandom randy=new ScriptedRandom(new int[] {4, 3, 2, 1}, draws);
		final ArrayList<String> list=new ArrayList<String>();
		list.add("stale");
		final int count=((Integer)helper.invoke(null, 1, 1, scratch, list, randy)).intValue();
		check(count==4, "Fixed helper count was "+count);
		randy.checkComplete();
		check(Arrays.equals(scratch, expectedScratch), "Scratch "+Arrays.toString(scratch)+
			" expected "+Arrays.toString(expectedScratch));
		checkList(list, expectedList, "fixed helper selected list");
	}

	/** Measures one actual public find(rounds) call. */
	private static Measurement measureFind(final int k, final int hdist, final int rounds,
			final CounterAccess counters){
		final GreedyBarCodeFinder finder=new GreedyBarCodeFinder(new String[] {
			String.valueOf(k), String.valueOf(hdist), String.valueOf(rounds)});
		final long allocatedBefore=counters.allocatedBytes();
		final long cpuBefore=counters.cpuTime();
		final long wallBefore=System.nanoTime();
		final int result=finder.find(rounds);
		final long wallAfter=System.nanoTime();
		final long cpuAfter=counters.cpuTime();
		final long allocatedAfter=counters.allocatedBytes();
		final long cpuDelta=cpuAfter-cpuBefore;
		final long allocatedDelta=allocatedAfter-allocatedBefore;
		if(cpuDelta<0){throw new AssertionError("Current-thread CPU delta was "+cpuDelta);}
		if(allocatedDelta<0){throw new AssertionError("Allocated-byte delta was "+allocatedDelta);}
		return new Measurement(result, wallAfter-wallBefore, cpuDelta, allocatedDelta);
	}

	/** Makes a scratch array whose contents must be replaced by the fixed helper. */
	private static int[] poisonedScratch(){return new int[] {99, 98, 97, 96};}

	/** Requires A,C,G,T exactly once, in any order. */
	private static void checkAllFour(final ArrayList<String> list, final String name){
		check(list.size()==4, name+" size was "+list.size()+": "+list);
		final HashSet<String> bases=new HashSet<String>(list);
		check(bases.size()==4 && bases.contains("A") && bases.contains("C") &&
			bases.contains("G") && bases.contains("T"), name+" was "+list);
	}

	/** Requires exact selected-list order. */
	private static void checkList(final ArrayList<String> observed, final String[] expected,
			final String name){
		check(observed.size()==expected.length,
			name+" size was "+observed.size()+" expected "+expected.length+": "+observed);
		for(int i=0; i<expected.length; i++){
			check(expected[i].equals(observed.get(i)), name+'['+i+"] was "+observed.get(i)+
				" expected "+expected[i]+"; full list "+observed);
		}
	}

	/** Throws an assertion for a failed invariant. */
	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/** Throws an illegal-argument error for a caller configuration problem. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	/** Scripted provider for exact Fisher-Yates draw transcripts. */
	private static final class ScriptedRandom implements Random{
		ScriptedRandom(final int[] expectedBounds_, final int[] draws_){
			expectedBounds=expectedBounds_.clone();
			draws=draws_.clone();
			observedBounds=new int[draws.length];
			observedDraws=new int[draws.length];
		}

		@Override
		public int nextInt(final int bound){
			check(calls<draws.length, "Unexpected nextInt("+bound+") after "+calls+" calls");
			observedBounds[calls]=bound;
			observedDraws[calls]=draws[calls];
			check(draws[calls]>=0 && draws[calls]<bound,
				"Scripted draw "+draws[calls]+" outside bound "+bound);
			return draws[calls++];
		}

		@Override
		public long nextLong(){throw new AssertionError("Unexpected unbounded nextLong");}

		@Override
		public void setSeed(final long seed){throw new AssertionError("Unexpected setSeed");}

		@Override
		public long nextLong(final long bound){throw new AssertionError("Unexpected nextLong("+bound+")");}

		@Override
		public double nextGaussian(){throw new AssertionError("Unexpected nextGaussian");}

		void checkComplete(){
			check(calls==draws.length, "Expected "+draws.length+" draws, observed "+calls);
			check(Arrays.equals(observedBounds, expectedBounds),
				"Bounds "+Arrays.toString(observedBounds)+" expected "+
				Arrays.toString(expectedBounds));
			check(Arrays.equals(observedDraws, draws),
				"Draws "+Arrays.toString(observedDraws)+" expected "+
				Arrays.toString(draws));
		}

		private final int[] expectedBounds;
		private final int[] draws;
		private final int[] observedBounds;
		private final int[] observedDraws;
		private int calls=0;
	}

	/** Accessors for required current-thread timing and allocation counters. */
	private static final class CounterAccess{
		static CounterAccess make(){
			final java.lang.management.ThreadMXBean cpu=
				ManagementFactory.getThreadMXBean();
			check(cpu.isCurrentThreadCpuTimeSupported(),
				"Current-thread CPU timing is unsupported");
			if(!cpu.isThreadCpuTimeEnabled()){cpu.setThreadCpuTimeEnabled(true);}
			check(cpu.isThreadCpuTimeEnabled(), "Current-thread CPU timing is disabled");
			check(cpu instanceof com.sun.management.ThreadMXBean,
				"Thread allocation counters require com.sun.management.ThreadMXBean");
			final com.sun.management.ThreadMXBean allocation=
				(com.sun.management.ThreadMXBean)cpu;
			check(allocation.isThreadAllocatedMemorySupported(),
				"Thread allocation counters are unsupported");
			if(!allocation.isThreadAllocatedMemoryEnabled()){
				allocation.setThreadAllocatedMemoryEnabled(true);
			}
			check(allocation.isThreadAllocatedMemoryEnabled(),
				"Thread allocation counters are disabled");
			return new CounterAccess(cpu, allocation);
		}

		CounterAccess(final java.lang.management.ThreadMXBean cpu_,
				final com.sun.management.ThreadMXBean allocation_){
			cpu=cpu_;
			allocation=allocation_;
		}

		long cpuTime(){
			final long nanos=cpu.getCurrentThreadCpuTime();
			if(nanos<0){throw new AssertionError("Current-thread CPU time was "+nanos);}
			return nanos;
		}

		long allocatedBytes(){
			final long bytes=allocation.getThreadAllocatedBytes(Thread.currentThread().getId());
			if(bytes<0){throw new AssertionError("Current-thread allocated bytes was "+bytes);}
			return bytes;
		}

		private final java.lang.management.ThreadMXBean cpu;
		private final com.sun.management.ThreadMXBean allocation;
	}

	/** One timed and allocated public find(rounds) observation. */
	private static final class Measurement{
		Measurement(final int result_, final long wallNanos_, final long cpuNanos_,
				final long allocatedBytes_){
			result=result_;
			wallNanos=wallNanos_;
			cpuNanos=cpuNanos_;
			allocatedBytes=allocatedBytes_;
		}

		@Override
		public String toString(){
			return "result="+result+", wallNanos="+wallNanos+", cpuNanos="+
				cpuNanos+", allocatedBytes="+allocatedBytes;
		}

		final int result;
		final long wallNanos;
		final long cpuNanos;
		final long allocatedBytes;
	}

	/** Parsed fixture configuration. */
	private static final class Config{
		Config(final String[] args){
			for(final String arg : args){
				if(Parser.isJavaFlag(arg) || isSimdFlag(arg)){continue;}
				final int equals=arg.indexOf('=');
				require(equals>0, "Expected key=value argument: "+arg);
				final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
				final String value=arg.substring(equals+1);
				if(key.equals("mode")){mode=value;}
				else if(key.equals("phase")){phase=value;}
				else if(key.equals("k")){k=Integer.parseInt(value);}
				else if(key.equals("hdist")){hdist=Integer.parseInt(value);}
				else if(key.equals("expected")){expected=Integer.parseInt(value);}
				else if(key.equals("rounds")){
					rounds=Integer.parseInt(value);
					roundsSet=true;
				}
				else if(key.equals("warmups")){warmups=Integer.parseInt(value);}
				else if(key.equals("repeats")){repeats=Integer.parseInt(value);}
				else if(key.equals("seconds")){
					final double seconds=Double.parseDouble(value);
					require(Double.isFinite(seconds) && seconds>=10,
						"seconds must be finite and at least 10: "+value);
					minNanos=(long)(seconds*1000000000.0);
				}else{throw new IllegalArgumentException("Unknown option: "+arg);}
			}
			require(mode.equals("baseline") || mode.equals("fixed") ||
				mode.equals("calibrate") || mode.equals("measure"),
				"mode must be baseline, fixed, calibrate or measure: "+mode);
			require(rounds>0, "rounds must be positive: "+rounds);
			require(!mode.equals("measure") || roundsSet,
				"mode=measure requires explicit locked rounds=<positive>.");
			require(warmups>0, "warmups must be positive: "+warmups);
			require(repeats>0, "repeats must be positive: "+repeats);
			require(k>=0 && k<16, "fixture k out of range: "+k);
		}

		private static boolean isSimdFlag(final String arg){
			return arg!=null && arg.toLowerCase(Locale.ROOT).startsWith("simd=");
		}

		String mode="baseline";
		String phase="baseline";
		int k=8;
		int hdist=99;
		int expected=0;
		int rounds=1;
		int warmups=2;
		int repeats=3;
		long minNanos=10000000000L;
		boolean roundsSet=false;
	}
}
