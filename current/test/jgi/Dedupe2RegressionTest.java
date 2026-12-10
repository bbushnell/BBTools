package test.jgi;

import java.lang.invoke.MethodHandle;
import java.lang.invoke.MethodHandles;
import java.lang.invoke.MethodType;
import java.lang.management.ManagementFactory;
import java.lang.management.ThreadMXBean;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Map;

import align2.BandedAligner;
import align2.BandedAlignerConcrete;
import dna.AminoAcid;
import jgi.Dedupe2;
import parse.Parse;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import stream.Read;

/** Saved-overlap, equality-argument and real HashThread failure regression controls.
 * Reflection supplies finite internal states without a production fault-injection flag.
 * Run workerfail in a separate JVM: successful failure propagation halts that JVM.
 * Equality mode reports Unit argument outcomes for an external literal oracle and checks valid controls.
 * Overlapequality observes Object-entry arguments on valid overlaps; typed null is outside its scope.
 * Overlapequalitybench times prebuilt valid Overlap pairs after a separate warmup.
 * Equalitybench measures a fixed mix of valid comparisons after a separate warmup.
 * Offsets mode probes internal arithmetic with explicit coordinates on a valid short overlap;
 * it neither starts a worker nor establishes that ordinary input reaches those coordinates.
 * Clusterfail/clustercontrol run a real cluster worker with retained/repaired duplicate edges.
 * Run clusterfail in a separate JVM: corrected failure propagation may halt that JVM.
 * Normalization mode observes the extracted cleanup/shift helper on finite stored coordinates.
 * Contradictions mode checks stored offsets against implied positions, including wrapped agreement.
 * Offsetbench times valid arithmetic and ordering through prebound, allocation-free calls.
 * Threads mode observes constructor parsing in a fresh JVM with two visible processors.
 * @author Brian Bushnell, Raiden, Shinobu
 */
public final class Dedupe2RegressionTest{

	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args, Dedupe2RegressionTest.class, false);
		String mode="bounds", input=null, output=null, threadArg=null;
		long comparisons=100000000, warmup=10000000;
		for(String arg:pp.args){
			final String[] split=Parse.splitOnFirst(arg, '=');
			final String a=split[0], b=split.length>1 ? split[1] : null;
			if(a.equals("mode")){mode=b;}
			else if(a.equals("in")){input=b;}
			else if(a.equals("out")){output=b;}
			else if(a.equals("threadarg")){threadArg=b;}
			else if(a.equals("comparisons")){comparisons=Parse.parseKMG(b);}
			else if(a.equals("warmup")){warmup=Parse.parseKMG(b);}
			else{throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		check(Shared.EA(), "Regression checks require assertions enabled");
		check(input!=null && output!=null, "Supply an input fixture and fresh output path");
		if(mode.equals("threads")){
			threadCount(input, output, threadArg);
			Shared.closeStream(pp.outstream);
			return;
		}
		final Dedupe2 tool=new Dedupe2(new String[]{"in="+input, "out="+output,
			"k=13", "nam=3", "t=1", "e=3", "bandwidth=9", "minidentity=99",
			"am=f", "ac=f", "fo=t", "cluster=t", "mo=1", "mop=95", "pc=f", "pto=f", "ow=f"});
		if(mode.equals("workerfail")){
			workerFailure(tool);
		}else if(mode.equals("equality")){
			equality(tool);
		}else if(mode.equals("overlapequality")){
			overlapEquality(tool);
		}else if(mode.equals("overlapequalitybench")){
			overlapEqualityBenchmark(tool, comparisons, warmup);
		}else if(mode.equals("equalitybench")){
			equalityBenchmark(tool, comparisons, warmup);
		}else if(mode.equals("offsets")){
			offsets(tool);
		}else if(mode.equals("normalization")){
			normalization(tool);
		}else if(mode.equals("contradictions")){
			offsetContradictions(tool);
		}else if(mode.equals("offsetbench")){
			offsetBenchmark(tool, comparisons, warmup);
		}else if(mode.equals("clusterfail") || mode.equals("clustercontrol")){
			clusterFailure(tool, mode.equals("clustercontrol"));
		}else if(mode.equals("bounds")){
			check((Integer)field(Dedupe2.class, "bandwidth").get(tool)==7,
				"The ordinary edit-three band remains seven columns");
			pair(tool, FIRST_A, FIRST_B, 111, 108);
			pair(tool, SECOND_A, SECOND_B, 101, 98);
			boundedApi(FIRST_A, FIRST_B, 111, 108);
			boundedApi(SECOND_A, SECOND_B, 101, 98);
			fixedEndControls();
			System.err.println("DEDUPE2_BOUNDED_OVERLAP_TEST_PASS");
		}else{throw new IllegalArgumentException("Unknown mode: "+mode);}
		Shared.closeStream(pp.outstream);
	}

	/*--------------------------------------------------------------*/
	/*----------------             Tests            ----------------*/
	/*--------------------------------------------------------------*/

	/** Reports flag, shared count, legacy count, literal expectation and prior legacy sentinel.
	 * A separate JVM per flag isolates class initialization and common-parser global state. */
	private static void threadCount(final String input, final String output, final String threadArg){
		check(Runtime.getRuntime().availableProcessors()==2,
			"The auto/zero/fractional thread-count oracles require -XX:ActiveProcessorCount=2");
		final int expected;
		if("t=1".equals(threadArg) || "threads=0.5".equals(threadArg)){expected=1;}
		else if("threads=2".equals(threadArg) || "threads=0".equals(threadArg) || "threads=auto".equals(threadArg)){expected=2;}
		else{throw new IllegalArgumentException("Select a literal thread control: t=1, threads=2, threads=0, threads=auto, or threads=0.5");}
		final int sentinel=(expected==1 ? 2 : 1);
		Dedupe2.THREADS=sentinel;
		final Dedupe2 tool=new Dedupe2(new String[]{"in="+input, "out="+output,
			"k=13", "nam=3", threadArg, "e=3", "bandwidth=9", "minidentity=99",
			"am=f", "ac=f", "fo=t", "cluster=t", "mo=1", "mop=95", "pc=f", "pto=f", "ow=f"});
		check(!tool.errorState && Shared.threads()==expected,
			"The real common parser must produce the literal count for "+threadArg+"; shared="+Shared.threads()+" expected="+expected);
		System.out.println(threadArg+"\t"+Shared.threads()+"\t"+Dedupe2.THREADS+"\t"+expected+"\t"+sentinel);
		System.err.println("DEDUPE2_THREAD_PROBE_COMPLETE processors=2");
	}

	/** Observes worker failure handling with one completed singleton and one duplicate-edge cluster.
	 * The control repairs duplicate edges; the failure case retains them and reaches the existing cleanup assertion. */
	private static void clusterFailure(final Dedupe2 tool, final boolean repairMultiJoins) throws Exception{
		check(Thread.getDefaultUncaughtExceptionHandler()==null,
			"The cluster probe requires the ordinary JVM uncaught-worker behavior, not an installed process-wide handler");
		final Object[] graph=offsetGraph(tool);
		final Class<?> unit=graph[0].getClass();
		final Constructor<?> constructor=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		constructor.setAccessible(true);
		final Read read=new Read(bytes("ACGTACGTACGTACGT"), null, "healthy_singleton", 2);
		final Object singleton=constructor.newInstance(tool, read);
		read.obj=singleton;
		final ArrayList<Object> cluster=new ArrayList<Object>();
		for(int i=0; i<2; i++){
			final Object value=graph[i];
			((Read)field(unit, "r").get(value)).obj=value;
			final ArrayList<Object> edges=new ArrayList<Object>();
			edges.add(graph[2]);
			edges.add(graph[2]);
			field(unit, "overlapList").set(value, edges);
			cluster.add(value);
		}
		final ArrayDeque<ArrayList<Object>> pending=new ArrayDeque<ArrayList<Object>>();
		pending.add(cluster);
		final ArrayList<Object> completedSingleton=new ArrayList<Object>();
		completedSingleton.add(singleton);
		final ArrayList<ArrayList<Object>> completed=new ArrayList<ArrayList<Object>>();
		completed.add(completedSingleton);
		field(Dedupe2.class, "clusterQueue").set(tool, pending);
		field(Dedupe2.class, "processedClusters").set(tool, completed);
		field(Dedupe2.class, "affixMaps").set(tool, null);
		field(Dedupe2.class, "codeMap").set(tool, null);
		field(Dedupe2.class, "addedToMain").setLong(tool, 3);
		field(Dedupe2.class, "fixMultiJoins").setBoolean(tool, repairMultiJoins);
		field(Dedupe2.class, "canonicizeClusters").setBoolean(tool, false);
		field(Dedupe2.class, "fixOffsetContradictions").setBoolean(tool, false);
		// Isolate worker-error handling from the separate thread-flag parsing defect (JGI-356).
		System.err.println("CLUSTER_PROBE_THREAD_SETUP shared="+Shared.threads()+" initialWorkers="+Dedupe2.THREADS);
		Dedupe2.THREADS=1;
		check(Dedupe2.THREADS==1 && !tool.errorState,
			"The finite cluster probe needs one worker and no earlier error; workers="+Dedupe2.THREADS+" errorState="+tool.errorState);
		System.err.println(repairMultiJoins ? "CLUSTER_DUPLICATE_CONTROL" : "INTENTIONAL_CLUSTER_DUPLICATE_NEIGHBOR");
		method(Dedupe2.class, "processClusters", Timer.class, boolean.class).invoke(tool, new Timer(), false);
		int retained=0;
		for(ArrayList<Object> group:completed){retained+=group.size();}
		System.out.println("repair_multijoins\t"+repairMultiJoins);
		System.out.println("retained_units\t"+retained);
		System.out.println("error_state\t"+tool.errorState);
		method(Dedupe2.class, "writeOutput", String.class, Timer.class).invoke(tool, null, new Timer());
		System.err.println("DEDUPE2_CLUSTER_PROBE_RETURNED");
	}

	/** Reports six propagation and six ordering cases against literal mathematical expectations.
	 * Calls the real helpers on finite internal states; normalization is not executed. */
	private static void offsets(final Dedupe2 tool) throws Exception{
		final Object[] graph=offsetGraph(tool);
		final Class<?> workerClass=Class.forName("jgi.Dedupe2$ClusterThread");
		final Constructor<?> constructor=workerClass.getDeclaredConstructor(Dedupe2.class,
			boolean.class, boolean.class, boolean.class, boolean.class,
			boolean.class, boolean.class, boolean.class, boolean.class);
		constructor.setAccessible(true);
		final Object worker=constructor.newInstance(tool, false, false, false, false, false, false, false, false);
		check(((Thread)worker).getState()==Thread.State.NEW, "The arithmetic probe must not start a worker");
		offsetCalculation(worker, graph, "forward-zero", 0, false, 5L);
		offsetCalculation(worker, graph, "forward-max", 2147483642, false, 2147483647L);
		offsetCalculation(worker, graph, "forward-overflow", 2147483645, false, 2147483650L);
		offsetCalculation(worker, graph, "reverse-zero", 0, true, -5L);
		offsetCalculation(worker, graph, "reverse-min", -2147483643, true, -2147483648L);
		offsetCalculation(worker, graph, "reverse-overflow", -2147483646, true, -2147483651L);
		offsetComparison(graph, "order-zero-max", 0, Integer.MAX_VALUE, -1);
		offsetComparison(graph, "order-max-zero", Integer.MAX_VALUE, 0, 1);
		offsetComparison(graph, "order-near-min", Integer.MIN_VALUE, -2147483643, -1);
		offsetComparison(graph, "order-near-min-reverse", -2147483643, Integer.MIN_VALUE, 1);
		offsetComparison(graph, "order-min-max", Integer.MIN_VALUE, Integer.MAX_VALUE, -1);
		offsetComparison(graph, "order-max-min", Integer.MAX_VALUE, Integer.MIN_VALUE, 1);
		check(((Thread)worker).getState()==Thread.State.NEW, "Direct helper calls must leave the worker unstarted");
		System.err.println("DEDUPE2_OFFSET_PROBE_COMPLETE propagation=6 comparator=6");
	}

	/** Observes normalization arithmetic while checking offset flags and traversal cleanup. */
	private static void normalization(final Dedupe2 tool) throws Exception{
		final Class<?> workerClass=Class.forName("jgi.Dedupe2$ClusterThread");
		final Constructor<?> constructor=workerClass.getDeclaredConstructor(Dedupe2.class,
			boolean.class, boolean.class, boolean.class, boolean.class,
			boolean.class, boolean.class, boolean.class, boolean.class);
		constructor.setAccessible(true);
		final Object worker=constructor.newInstance(tool, false, false, false, false, false, false, false, false);
		check(((Thread)worker).getState()==Thread.State.NEW, "Normalization must be observed without starting a worker");
		normalizationCase(tool, worker, "zero", 0, 5, true, false, 0, 5, 0);
		normalizationCase(tool, worker, "negative-min", -5, 0, true, false, 0, 5, 5);
		normalizationCase(tool, worker, "max-span", -5, 2147483642, true, false, 0, 2147483647L, 5);
		normalizationCase(tool, worker, "span-overflow", -5, 2147483643, true, false, 0, 2147483648L, 5);
		normalizationCase(tool, worker, "min-overflow", Integer.MIN_VALUE, 0, true, false, 0, 2147483648L, 2147483648L);
		normalizationCase(tool, worker, "contradictory-negative", -10, -5, true, true, -5, 0, 5);
		normalizationCase(tool, worker, "contradictory-min", Integer.MIN_VALUE, 0, true, true, Integer.MIN_VALUE, 0, 0);
		normalizationCase(tool, worker, "contradictory-overflow", Integer.MAX_VALUE, -1, true, true, 2147483648L, 0, 1);
		normalizationCase(tool, worker, "invalid-offset", Integer.MIN_VALUE, -5, false, false, Integer.MIN_VALUE, 0, 5);
		check(((Thread)worker).getState()==Thread.State.NEW, "Direct normalization must leave the worker unstarted");
		System.err.println("DEDUPE2_NORMALIZATION_PROBE_COMPLETE cases=9");
	}

	/** Supplies explicit coordinates to the real helper; mathematical expectations are literal inputs.
	 * The first graph unit can have an unset or contradictory offset; the second and root remain valid.
	 * Reports ArithmeticException separately so the same fixture can verify a later checked-arithmetic repair. */
	private static void normalizationCase(final Dedupe2 tool, final Object worker, final String label,
		final int a, final int b, final boolean validA, final boolean contradictoryA,
		final long expectedA, final long expectedB, final long expectedRoot) throws Exception{
		check(validA || !contradictoryA, "An offset contradiction requires a valid stored coordinate");
		final Object[] graph=offsetGraph(tool);
		final Class<?> unit=graph[0].getClass();
		final Constructor<?> constructor=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		constructor.setAccessible(true);
		final Object root=constructor.newInstance(tool, new Read(bytes(FIRST_A+"AAAAAA"), null, "normalization-root", 2));
		final Method set=method(unit, "setOffset", int.class), visit=method(unit, "setVisited", boolean.class);
		set.invoke(root, 0);
		if(validA){set.invoke(graph[0], a);}
		else{field(unit, "offset").setInt(graph[0], a);}
		set.invoke(graph[1], b);
		if(contradictoryA){method(unit, "setOffsetContradiction", boolean.class).invoke(graph[0], true);}
		for(int i=0; i<2; i++){
			final ArrayList<Object> edges=new ArrayList<Object>();
			edges.add(graph[2]);
			field(unit, "overlapList").set(graph[i], edges);
			visit.invoke(graph[i], true);
		}
		visit.invoke(root, true);
		method(graph[2].getClass(), "setVisited", boolean.class).invoke(graph[2], true);
		final ArrayList<Object> units=new ArrayList<Object>();
		units.add(root); units.add(graph[0]); units.add(graph[1]);
		final String expected=expectedA+","+expectedB+","+expectedRoot;
		try{
			method(worker.getClass(), "normalizeClusterOffsets", ArrayList.class).invoke(worker, units);
		}catch(InvocationTargetException e){
			if(!(e.getCause() instanceof ArithmeticException)){throw e;}
			check(expectedA<Integer.MIN_VALUE || expectedA>Integer.MAX_VALUE
				|| expectedB<Integer.MIN_VALUE || expectedB>Integer.MAX_VALUE
				|| expectedRoot<Integer.MIN_VALUE || expectedRoot>Integer.MAX_VALUE,
				"In-range normalization case "+label+" must not reject its coordinates");
			System.out.println(label+"\tthrows:ArithmeticException\t"+expected);
			return;
		}
		for(Object value:units){
			check(!(Boolean)method(unit, "visited").invoke(value), "Normalization must clear unit visits in "+label);
			check((Boolean)method(unit, "offsetValid").invoke(value)==(value!=graph[0] || validA),
				"Normalization must preserve offset validity in "+label);
			check((Boolean)method(unit, "offsetContradiction").invoke(value)==(value==graph[0] && contradictoryA),
				"Normalization must preserve contradiction flags in "+label);
		}
		check(!(Boolean)method(graph[2].getClass(), "visited").invoke(graph[2]),
			"Normalization must clear overlap visits in "+label);
		final Field offset=field(unit, "offset");
		System.out.println(label+"\t"+offset.getInt(graph[0])+","+offset.getInt(graph[1])+","+offset.getInt(root)+"\t"+expected);
	}

	/** Constructs two short units and their validated forward overlap, with a five-base start difference. */
	private static Object[] offsetGraph(final Dedupe2 tool) throws Exception{
		final Class<?> unit=Class.forName("jgi.Dedupe2$Unit"), overlap=Class.forName("jgi.Dedupe2$Overlap");
		final Constructor<?> uc=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		uc.setAccessible(true);
		final Object a=uc.newInstance(tool, new Read(bytes("AAAAA"+FIRST_A), null, "offset-a", 0));
		final Object b=uc.newInstance(tool, new Read(bytes(FIRST_A+"CCC"), null, "offset-b", 1));
		final Constructor<?> oc=overlap.getDeclaredConstructor(Dedupe2.class, unit, unit,
			int.class, int.class, int.class, int.class, int.class, int.class, int.class, int.class, BandedAligner.class);
		oc.setAccessible(true);
		final BandedAligner band=BandedAligner.makeBandedAligner(7);
		final Object edge=oc.newInstance(tool, a, b, Dedupe2.FORWARD,
			5, 0, FIRST_A.length()+4, FIRST_A.length()-1, FIRST_A.length(), 0, 0, band);
		check(field(overlap, "u1").get(edge)==a && field(overlap, "u2").get(edge)==b
			&& field(overlap, "type").getInt(edge)==Dedupe2.FORWARD
			&& field(overlap, "start1").getInt(edge)==5 && field(overlap, "start2").getInt(edge)==0,
			"The constructor must retain the forward edge and its literal five-base start difference");
		check((Boolean)method(overlap, "test", BandedAligner.class, int.class).invoke(edge, band, 0),
			"The offset probe needs a real exact overlap within the short read arrays");
		return new Object[]{a, b, edge};
	}

	/** Assigns explicit valid coordinates after clearing the two units' prior volatile flags. */
	private static void positionOffsetGraph(final Object[] graph, final int a, final int b) throws Exception{
		check(graph.length==3 && graph[0]!=graph[1], "Offset graph must contain two distinct units and their edge");
		final Class<?> unit=graph[0].getClass();
		final Method clear=method(unit, "clearVolatileFlags"), set=method(unit, "setOffset", int.class);
		for(int i=0; i<2; i++){
			clear.invoke(graph[i]);
			set.invoke(graph[i], i==0 ? a : b);
		}
	}

	/** Calls real cumulative-offset arithmetic; expected is a literal unbounded integer result. */
	private static void offsetCalculation(final Object worker, final Object[] graph, final String label,
		final int rootOffset, final boolean reverse, final long expected) throws Exception{
		positionOffsetGraph(graph, reverse ? 0 : rootOffset, reverse ? rootOffset : 0);
		final Object root=graph[reverse ? 1 : 0], neighbor=graph[reverse ? 0 : 1];
		final Class<?> unit=root.getClass();
		final int actual;
		try{
			actual=(Integer)method(worker.getClass(), "calcOffset", unit, unit,
				graph[2].getClass()).invoke(worker, root, neighbor, graph[2]);
		}catch(InvocationTargetException e){
			if(!(e.getCause() instanceof ArithmeticException)){throw e;}
			check(expected<Integer.MIN_VALUE || expected>Integer.MAX_VALUE,
				"In-range propagation case "+label+" must not reject its coordinate");
			System.out.println(label+"\tthrows:ArithmeticException\t"+expected);
			return;
		}
		check(expected<Integer.MIN_VALUE || expected>Integer.MAX_VALUE || actual==expected,
			"In-range propagation control "+label+" expected "+expected+" but observed "+actual);
		System.out.println(label+"\t"+actual+"\t"+expected);
	}

	/** Reports the real comparator's sign against a literal ordering of distinct signed coordinates. */
	@SuppressWarnings("unchecked")
	private static void offsetComparison(final Object[] graph, final String label,
		final int a, final int b, final int expected) throws Exception{
		check(a!=b && (expected==-1 || expected==1), "Offset ordering cases use distinct coordinates and a nonzero sign");
		positionOffsetGraph(graph, a, b);
		final Comparator<Object> comparator=(Comparator<Object>)field(Dedupe2.class, "UNIT_OFFSET_COMPARATOR").get(null);
		final int actual=Integer.signum(comparator.compare(graph[0], graph[1]));
		System.out.println(label+"\t"+actual+"\t"+expected);
	}

	/** Creates a worker for direct helper calls; no thread is started. */
	private static Object offsetWorker(final Dedupe2 tool) throws Exception{
		check(tool!=null, "Offset probes require the configured Dedupe2 instance");
		final Class<?> workerClass=Class.forName("jgi.Dedupe2$ClusterThread");
		final Constructor<?> constructor=workerClass.getDeclaredConstructor(Dedupe2.class,
			boolean.class, boolean.class, boolean.class, boolean.class,
			boolean.class, boolean.class, boolean.class, boolean.class);
		constructor.setAccessible(true);
		return constructor.newInstance(tool, false, false, false, false, false, false, false, false);
	}

	/** Reports four in-range controls and two overflow cases that formerly appeared consistent. */
	private static void offsetContradictions(final Dedupe2 tool) throws Exception{
		final Object worker=offsetWorker(tool);
		contradictionCase(tool, worker, "forward-agrees", 0, 5, false, 5L, false);
		contradictionCase(tool, worker, "forward-disagrees", 0, 4, false, 5L, true);
		contradictionCase(tool, worker, "reverse-agrees", 0, -5, true, -5L, false);
		contradictionCase(tool, worker, "reverse-disagrees", 0, -4, true, -5L, true);
		contradictionCase(tool, worker, "forward-wrapped-agreement", 2147483645, -2147483646, false, 2147483650L, true);
		contradictionCase(tool, worker, "reverse-wrapped-agreement", -2147483646, 2147483645, true, -2147483651L, true);
		check(((Thread)worker).getState()==Thread.State.NEW, "Contradiction probes must not start the cluster worker");
		System.err.println("DEDUPE2_CONTRADICTION_PROBE_COMPLETE cases=6");
	}

	/** Uses a new valid edge per case so previous contradiction flags cannot affect the observation. */
	private static void contradictionCase(final Dedupe2 tool, final Object worker, final String label,
		final int rootOffset, final int neighborOffset, final boolean reverse,
		final long implied, final boolean expectedContradiction) throws Exception{
		check((neighborOffset!=implied)==expectedContradiction,
			"The literal contradiction oracle must compare the stored and mathematical coordinates");
		final Object[] graph=offsetGraph(tool);
		positionOffsetGraph(graph, reverse ? neighborOffset : rootOffset, reverse ? rootOffset : neighborOffset);
		final Object root=graph[reverse ? 1 : 0], neighbor=graph[reverse ? 0 : 1];
		final Class<?> unit=root.getClass();
		for(int i=0; i<2; i++){
			final ArrayList<Object> edges=new ArrayList<Object>();
			edges.add(graph[2]);
			field(unit, "overlapList").set(graph[i], edges);
		}
		method(unit, "setVisited", boolean.class).invoke(root, true);
		final int count;
		try{
			count=(Integer)method(worker.getClass(), "countOffsetContradictions", unit, boolean.class).invoke(worker, root, false);
		}catch(InvocationTargetException e){
			if(!(e.getCause() instanceof ArithmeticException)){throw e;}
			check(implied<Integer.MIN_VALUE || implied>Integer.MAX_VALUE,
				"In-range contradiction case "+label+" must not reject its implied coordinate");
			System.out.println(label+"\tthrows:ArithmeticException\t"+implied);
			return;
		}
		check(count==0 || count==1, "A single-edge contradiction probe can report only zero or one disagreement");
		check((Boolean)method(unit, "offsetContradiction").invoke(root)==(count==1)
			&& (Boolean)method(unit, "offsetContradiction").invoke(neighbor)==(count==1)
			&& (Boolean)method(graph[2].getClass(), "offsetContradiction").invoke(graph[2])==(count==1),
			"Both endpoints and their edge must carry the reported contradiction flag in "+label);
		if(implied>=Integer.MIN_VALUE && implied<=Integer.MAX_VALUE){
			check((count==1)==expectedContradiction, "In-range contradiction control failed: "+label);
		}
		System.out.println(label+"\t"+count+"\t"+implied);
	}

	/** Measures valid propagation and ordering; reflection, graph construction and handle binding finish before warmup. */
	@SuppressWarnings("unchecked")
	private static void offsetBenchmark(final Dedupe2 tool, final long comparisons, final long warmup) throws Exception{
		check(comparisons>0 && warmup>=0 && (comparisons&7)==0 && (warmup&7)==0,
			"The eight-case offset workload requires complete cycles and a positive measured count");
		final int[] rootOffsets={0, 0, 2147483642, -2147483643, -1000, 1000, 1000000000, -1000000000};
		final int[] expected={5, -5, Integer.MAX_VALUE, Integer.MIN_VALUE, -995, 995, 1000000005, -1000000005};
		final Object[] roots=new Object[8], neighbors=new Object[8], edges=new Object[8];
		final Object worker=offsetWorker(tool);
		for(int i=0; i<8; i++){
			final Object[] graph=offsetGraph(tool);
			final boolean reverse=(i&1)==1;
			positionOffsetGraph(graph, reverse ? expected[i] : rootOffsets[i], reverse ? rootOffsets[i] : expected[i]);
			roots[i]=graph[reverse ? 1 : 0]; neighbors[i]=graph[reverse ? 0 : 1]; edges[i]=graph[2];
		}
		final Class<?> unit=roots[0].getClass();
		final Method calculation=method(worker.getClass(), "calcOffset", unit, unit, edges[0].getClass());
		final MethodHandle calculate=MethodHandles.lookup().unreflect(calculation).bindTo(worker)
			.asType(MethodType.methodType(int.class, Object.class, Object.class, Object.class));
		final Comparator<Object> comparator=(Comparator<Object>)field(Dedupe2.class, "UNIT_OFFSET_COMPARATOR").get(null);
		for(int i=0; i<8; i++){
			check((Integer)calculation.invoke(worker, roots[i], neighbors[i], edges[i])==expected[i],
				"The literal in-range offset workload case must pass before timing: "+i);
			check(Integer.signum(comparator.compare(roots[i], neighbors[i]))==((i&1)==0 ? -1 : 1),
				"The offset ordering workload requires the literal direction sign: "+i);
		}
		final ThreadMXBean cpu=ManagementFactory.getThreadMXBean();
		check(cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
			"Offset timing requires current-thread CPU time so waiting is not mistaken for computation");
		check(offsetLoop(calculate, comparator, roots, neighbors, edges, warmup)==-warmup/8,
			"Every complete eight-case cycle must contribute minus one to the warmup checksum");
		final long cpuStart=cpu.getCurrentThreadCpuTime(), wallStart=System.nanoTime();
		final long checksum=offsetLoop(calculate, comparator, roots, neighbors, edges, comparisons);
		final long wallNanos=System.nanoTime()-wallStart, cpuNanos=cpu.getCurrentThreadCpuTime()-cpuStart;
		check(checksum==-comparisons/8, "Every complete timed cycle must preserve the literal coordinate and ordering checksum");
		check(wallNanos>0 && cpuNanos>0, "Offset timing requires positive measured wall and CPU time");
		check(((Thread)worker).getState()==Thread.State.NEW, "Offset timing must leave the worker unstarted");
		System.out.println("comparisons\t"+comparisons);
		System.out.println("warmup\t"+warmup);
		System.out.println("checksum\t"+checksum);
		System.out.println("loop_wall_ns\t"+wallNanos);
		System.out.println("loop_cpu_ns\t"+cpuNanos);
		System.err.println("DEDUPE2_OFFSET_BENCH_COMPLETE");
	}

	/** One real arithmetic and comparator call per operation, without reflective invocation or allocation. */
	private static long offsetLoop(final MethodHandle calculate, final Comparator<Object> comparator,
		final Object[] roots, final Object[] neighbors, final Object[] edges, final long comparisons){
		assert(roots.length==8 && neighbors.length==8 && edges.length==8 && comparisons>=0 && (comparisons&7)==0) :
			"The mask-based offset workload and minus-one checksum require complete eight-case cycles";
		long sum=0;
		try{
			for(long i=0; i<comparisons; i++){
				final int index=(int)(i&7);
				sum+=(int)calculate.invokeExact(roots[index], neighbors[index], edges[index]);
				sum+=Integer.signum(comparator.compare(roots[index], neighbors[index]));
			}
		}catch(Throwable failure){throw new AssertionError("The validated in-range offset workload must not fail", failure);}
		return sum;
	}

	/** Constructs valid overlaps without altering their constructor-produced values.
	 * @return Original, equivalent copy, changed start, changed stop, changed endpoint and changed type
	 */
	private static Object[] overlapEqualityEdges(final Dedupe2 tool) throws Exception{
		check(tool!=null, "Overlap argument controls require the configured Dedupe2 instance");
		final String core="ACGTACGTACGTACGTACGTACGTACGTACGT";
		final byte[] reverse=bytes(core);
		AminoAcid.reverseComplementBasesInPlace(reverse);
		check(core.length()==32 && Arrays.equals(bytes(core), reverse),
			"The forward and reverse-complement type controls require the same 32-base palindromic core");
		final Read ar=new Read(bytes("AAAAA"+core), null, "overlap-a", 0);
		final Read br=new Read(bytes(core+"CCC"), null, "overlap-b", 1);
		final Read cr=new Read(bytes(core+"GG"), null, "overlap-c", 2);
		check(ar.length()==37 && br.length()==35 && cr.length()==34,
			"Literal overlap coordinates require these lengths; unequal lengths avoid the duplicate-unit assertion");
		final Class<?> unit=Class.forName("jgi.Dedupe2$Unit"), overlap=Class.forName("jgi.Dedupe2$Overlap");
		final Constructor<?> uc=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		uc.setAccessible(true);
		final Object a=uc.newInstance(tool, ar), b=uc.newInstance(tool, br), c=uc.newInstance(tool, cr);
		final Constructor<?> oc=overlap.getDeclaredConstructor(Dedupe2.class, unit, unit,
			int.class, int.class, int.class, int.class, int.class, int.class, int.class, int.class, BandedAligner.class);
		oc.setAccessible(true);
		final Object original=oc.newInstance(tool, a, b, Dedupe2.FORWARD, 5, 0, 36, 31, 32, 0, 0, null);
		final Object copy=oc.newInstance(tool, a, b, Dedupe2.FORWARD, 5, 0, 36, 31, 32, 0, 0, null);
		final Object start=oc.newInstance(tool, a, b, Dedupe2.FORWARD, 6, 1, 36, 31, 31, 0, 0, null);
		final Object stop=oc.newInstance(tool, a, b, Dedupe2.FORWARD, 5, 0, 35, 30, 31, 0, 0, null);
		final Object endpoint=oc.newInstance(tool, a, c, Dedupe2.FORWARD, 5, 0, 36, 31, 32, 0, 0, null);
		final Object type=oc.newInstance(tool, a, b, Dedupe2.FORWARDRC, 5, 31, 36, 0, 32, 0, 0, null);
		final Object[] edges={original, copy, start, stop, endpoint, type};
		final Method test=method(overlap, "test", BandedAligner.class, int.class);
		final Field first=field(overlap, "u1"), second=field(overlap, "u2");
		for(int i=0; i<edges.length; i++){
			check(first.get(edges[i])==a && second.get(edges[i])==(i==4 ? c : b),
				"Overlap construction must retain the longer first endpoint and the intended second endpoint, case="+i);
			check((Boolean)test.invoke(edges[i], null, 0),
				"Each equality control must represent a valid exact overlap without alignment fallback, case="+i);
		}
		return edges;
	}

	/** Observes Object-entry arguments after checking all eight valid Overlap controls. */
	private static void overlapEquality(final Dedupe2 tool) throws Exception{
		final Object[] edges=overlapEqualityEdges(tool);
		check(edges.length==6, "The equality rows require all six ordered overlapEqualityEdges results");
		final Object original=edges[0], copy=edges[1], start=edges[2], stop=edges[3];
		final Object endpoint=edges[4], type=edges[5];
		final Class<?> overlap=original.getClass();
		final Method typed=method(overlap, "equals", overlap);
		overlapEqualityControl("self", original.equals(original), true);
		overlapEqualityControl("equivalent-object", original.equals(copy) && copy.equals(original), true);
		overlapEqualityControl("equivalent-typed", (Boolean)typed.invoke(original, copy), true);
		overlapEqualityControl("different-start", original.equals(start), false);
		overlapEqualityControl("different-stop", original.equals(stop), false);
		overlapEqualityControl("different-endpoint", original.equals(endpoint), false);
		overlapEqualityControl("different-type", original.equals(type), false);
		overlapEqualityControl("equivalent-hash", original.hashCode()==copy.hashCode(), true);
		reportOverlapArgument("object-null", original, null);
		reportOverlapArgument("foreign-object", original, new Object());
		System.err.println("DEDUPE2_OVERLAP_EQUALITY_PROBE_COMPLETE arguments=2 controls=8");
	}

	/** Times valid Object dispatch on distinct Overlap objects; setup finishes before warmup. */
	private static void overlapEqualityBenchmark(final Dedupe2 tool, final long comparisons,
		final long warmup) throws Exception{
		check(comparisons>0 && warmup>=0 && (comparisons&7)==0 && (warmup&7)==0,
			"The eight-case Overlap workload requires positive comparisons and nonnegative warmup, both divisible by eight");
		final Object[] edges=overlapEqualityEdges(tool);
		check(edges.length==6, "The timing pairs require all six ordered overlapEqualityEdges results");
		final Object[] receivers={edges[0], edges[1], edges[0], edges[1], edges[0], edges[1], edges[0], edges[1]};
		final Object[] arguments={edges[1], edges[0], edges[1], edges[0], edges[2], edges[3], edges[4], edges[5]};
		for(int i=0; i<8; i++){
			check(receivers[i]!=arguments[i], "Timing must exercise distinct Overlap objects rather than the identity shortcut");
			check(receivers[i].equals(arguments[i])==(i<4), "Literal Overlap timing case "+i+" failed");
		}
		final ThreadMXBean cpu=ManagementFactory.getThreadMXBean();
		check(cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
			"Overlap timing requires enabled current-thread CPU time so waiting is not mistaken for computation");
		check(equalityLoop(receivers, arguments, warmup)==warmup/2,
			"Every complete eight-case warmup cycle must contain exactly four matches");
		final long cpuStart=cpu.getCurrentThreadCpuTime(), wallStart=System.nanoTime();
		final long matches=equalityLoop(receivers, arguments, comparisons);
		final long wallNanos=System.nanoTime()-wallStart, cpuNanos=cpu.getCurrentThreadCpuTime()-cpuStart;
		check(matches==comparisons/2, "Every complete timed cycle must preserve the four-of-eight match count");
		check(wallNanos>0 && cpuNanos>0, "Overlap timing requires positive measured wall and thread CPU time");
		System.out.println("comparisons\t"+comparisons);
		System.out.println("warmup\t"+warmup);
		System.out.println("matches\t"+matches);
		System.out.println("loop_wall_ns\t"+wallNanos);
		System.out.println("loop_cpu_ns\t"+cpuNanos);
		System.err.println("DEDUPE2_OVERLAP_EQUALITY_BENCH_COMPLETE");
	}

	/** Reports the two Object-entry observations; constructor failures never enter this handler. */
	private static void reportOverlapArgument(final String label, final Object receiver, final Object argument){
		check(receiver!=null, "The argument probe must call equals on an already validated, nonnull overlap");
		try{
			System.out.println(label+"\t"+receiver.equals(argument));
		}catch(AssertionError | ClassCastException failure){
			System.out.println(label+"\tthrows:"+failure.getClass().getSimpleName());
			System.err.println("OVERLAP_EQUALITY_ARGUMENT_CASE "+label);
			failure.printStackTrace(System.err);
		}
	}

	/** Checks a literal valid-overlap equality expectation before reporting its observed value. */
	private static void overlapEqualityControl(final String label, final boolean actual, final boolean expected){
		check(actual==expected, "Literal Overlap equality control "+label+" expected "+expected+" but observed "+actual);
		System.out.println(label+"\t"+actual);
	}

	/** Reports null/type behavior without prescribing the observed baseline failures. */
	private static void equality(final Dedupe2 tool) throws Exception{
		final Object[] units=equalityUnits(tool);
		final Object a=units[0], copy=units[1], rc=units[2], changed=units[3];
		final Method typed=method(a.getClass(), "equals", a.getClass());
		reportArgument("object-null", null, a, null);
		reportArgument("typed-null", typed, a, null);
		reportArgument("foreign-object", null, a, "not a Unit");
		equalityControl("self", a.equals(a), true);
		equalityControl("identical-object", a.equals(copy) && copy.equals(a), true);
		equalityControl("identical-typed", (Boolean)typed.invoke(a, copy), true);
		equalityControl("reverse-complement", a.equals(rc) && rc.equals(a), true);
		equalityControl("different-object", a.equals(changed), false);
		equalityControl("different-typed", (Boolean)typed.invoke(a, changed), false);
		equalityControl("identical-hash", a.hashCode()==copy.hashCode(), true);
		equalityControl("reverse-hash", a.hashCode()==rc.hashCode(), true);
		System.err.println("DEDUPE2_EQUALITY_PROBE_COMPLETE arguments=3 controls=8");
	}

	/** Constructs an original, duplicate, reverse complement and one-base-different unit. */
	private static Object[] equalityUnits(final Dedupe2 tool) throws Exception{
		check(!Dedupe2.ignoreReverseComplement,
			"The reverse-complement equality control requires reverse-complement matching enabled");
		final Class<?> unit=Class.forName("jgi.Dedupe2$Unit");
		final Constructor<?> constructor=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		constructor.setAccessible(true);
		final byte[] original=bytes(FIRST_A), reverse=original.clone(), different=original.clone();
		AminoAcid.reverseComplementBasesInPlace(reverse);
		check(!Arrays.equals(original, reverse), "The reverse-complement control must not be a palindrome");
		different[0]=(byte)(different[0]=='A' ? 'C' : 'A');
		final Object a=constructor.newInstance(tool, new Read(original, null, "same", 0));
		final Object copy=constructor.newInstance(tool, new Read(original.clone(), null, "same", 1));
		final Object rc=constructor.newInstance(tool, new Read(reverse, null, "same", 2));
		final Object changed=constructor.newInstance(tool, new Read(different, null, "same", 3));
		return new Object[]{a, copy, rc, changed};
	}

	/** Times only valid Object.equals dispatch; reflection and allocation finish before warmup. */
	private static void equalityBenchmark(final Dedupe2 tool, final long comparisons,
		final long warmup) throws Exception{
		check(comparisons>0 && warmup>=0 && (comparisons&7)==0 && (warmup&7)==0,
			"The eight-case benchmark needs positive comparisons and nonnegative warmup, both divisible by eight");
		final Object[] u=equalityUnits(tool);
		final Object[] receivers={u[0], u[1], u[2], u[3], u[0], u[1], u[2], u[3]};
		final Object[] arguments={u[1], u[0], u[0], u[3], u[3], u[3], u[3], u[0]};
		for(int i=0; i<8; i++){
			check(receivers[i].equals(arguments[i])==(i<4), "Literal benchmark equality case "+i+" failed");
		}
		final ThreadMXBean cpu=ManagementFactory.getThreadMXBean();
		check(cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
			"This benchmark requires enabled current-thread CPU timing to distinguish compute from waiting");
		check(equalityLoop(receivers, arguments, warmup)==warmup/2, "Warmup must preserve the four-of-eight match count");
		final long cpuStart=cpu.getCurrentThreadCpuTime(), wallStart=System.nanoTime();
		final long matches=equalityLoop(receivers, arguments, comparisons);
		final long wallNanos=System.nanoTime()-wallStart, cpuNanos=cpu.getCurrentThreadCpuTime()-cpuStart;
		check(matches==comparisons/2, "Timed comparison count must preserve the four-of-eight literal matches");
		check(wallNanos>0 && cpuNanos>0, "A timed benchmark must report positive elapsed wall and thread CPU time");
		System.out.println("comparisons\t"+comparisons);
		System.out.println("warmup\t"+warmup);
		System.out.println("matches\t"+matches);
		System.out.println("loop_wall_ns\t"+wallNanos);
		System.out.println("loop_cpu_ns\t"+cpuNanos);
		System.err.println("DEDUPE2_EQUALITY_BENCH_COMPLETE");
	}

	/** Cycles eight runtime-supplied pairs and returns consumed matches; allocates no objects. */
	private static long equalityLoop(final Object[] receivers, final Object[] arguments, final long comparisons){
		assert(receivers.length==8 && arguments.length==8 && comparisons>=0 && (comparisons&7)==0) :
			"Mask-based traversal requires eight pairs and complete cycles for the four-of-eight count oracle";
		long matches=0;
		for(long i=0; i<comparisons; i++){
			final int index=(int)(i&7);
			if(receivers[index].equals(arguments[index])){matches++;}
		}
		return matches;
	}

	/** Only the anticipated argument exceptions become observations; other failures escape. */
	private static void reportArgument(final String label, final Method typed,
		final Object receiver, final Object argument) throws Exception{
		check(receiver!=null, "Equality probe needs a nonnull receiver to test the argument contract");
		final String outcome;
		try{
			final boolean result=(typed==null ? receiver.equals(argument) : (Boolean)typed.invoke(receiver, argument));
			outcome=Boolean.toString(result);
		}catch(InvocationTargetException e){
			System.out.println(label+"\t"+argumentFailure(label, e.getCause()));
			return;
		}catch(NullPointerException | ClassCastException e){
			System.out.println(label+"\t"+argumentFailure(label, e));
			return;
		}
		System.out.println(label+"\t"+outcome);
	}

	private static String argumentFailure(final String label, final Throwable failure){
		if(!(failure instanceof NullPointerException) && !(failure instanceof ClassCastException)){
			throw new AssertionError("Unexpected exception from equality argument case "+label, failure);
		}
		System.err.println("EQUALITY_ARGUMENT_CASE "+label);
		failure.printStackTrace(System.err);
		return "throws:"+failure.getClass().getSimpleName();
	}

	private static void equalityControl(final String label, final boolean actual, final boolean expected){
		check(actual==expected, "Literal Unit equality control "+label+" expected "+expected+" but observed "+actual);
		System.out.println(label+"\t"+actual);
	}

	private static void pair(final Dedupe2 tool, final String a, final String b,
		final int astop, final int bstop) throws Exception{
		final Class<?> unit=Class.forName("jgi.Dedupe2$Unit");
		final Class<?> overlap=Class.forName("jgi.Dedupe2$Overlap");
		final Constructor<?> uc=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		uc.setAccessible(true);
		final Read ar=new Read(bytes(a), null, "a", 0);
		final Read br=new Read(bytes(b), null, "b", 1);
		final Object ua=uc.newInstance(tool, ar), ub=uc.newInstance(tool, br);
		final Constructor<?> oc=overlap.getDeclaredConstructor(Dedupe2.class, unit, unit,
			int.class, int.class, int.class, int.class, int.class, int.class, int.class, int.class, BandedAligner.class);
		oc.setAccessible(true);
		final BandedAligner band=BandedAligner.makeBandedAligner(7);
		final Object o=oc.newInstance(tool, ua, ub, Dedupe2.FORWARD, 0, 0, astop, bstop, astop+1, 3, 3, band);
		final Method test=method(overlap, "test", BandedAligner.class, int.class);
		final Method swap=method(overlap, "swap"), reverse=method(overlap, "reverseDirection");
		for(int strand=0; strand<2; strand++){
			for(int direction=0; direction<2; direction++){
				for(int order=0; order<2; order++){
					check((Boolean)test.invoke(o, band, 6), "Saved overlap must validate in every order and orientation");
					swap.invoke(o);
				}
				reverse.invoke(o);
			}
			if(strand==0){
				final Object changed=field(overlap, "u2").get(o);
				method(unit, "reverseComplement").invoke(changed);
				method(overlap, "flip", unit, BandedAligner.class).invoke(o, changed, band);
			}
		}
		// Corrupt the saved span, not its outside tail: the validator must reject it.
		Arrays.fill(ar.bases, (byte)'A');
		check(!(Boolean)test.invoke(o, band, 6), "Bounded validation must still detect a corrupted accepted span");
	}

	private static void boundedApi(final String a, final String b, final int astop, final int bstop){
		assert(astop<a.length() && bstop<b.length()) : "Fixture stops must leave the documented unaligned tail";
		for(int direction=0; direction<4; direction++){
			final boolean qforward=(direction==0 || direction==3), rforward=(direction<2);
			byte[] query=bytes(b), ref=bytes(a);
			if(!qforward){AminoAcid.reverseComplementBasesInPlace(query);}
			if(!rforward){AminoAcid.reverseComplementBasesInPlace(ref);}
			final int qs=qforward ? 0 : query.length-1;
			final int rs=rforward ? 0 : ref.length-1;
			final int qe=qforward ? bstop : query.length-1-bstop;
			final int re=rforward ? astop : ref.length-1-astop;
			final Probe actual=new Probe(7);
			final int distance=align(actual, direction, query, ref, qs, rs, qe, re);
			check(distance==3 && actual.lastQueryLoc==qe && actual.lastRefLoc==re,
				"The real pair must consume its saved endpoints at three edits, direction="+direction);
			final int qoffset=qforward ? 0 : qe, roffset=rforward ? 0 : re;
			final byte[] qc=Arrays.copyOfRange(query, qoffset, qforward ? qe+1 : query.length);
			final byte[] rc=Arrays.copyOfRange(ref, roffset, rforward ? re+1 : ref.length);
			final Probe cropped=new Probe(7);
			final int expected=align(cropped, direction, qc, rc, qs-qoffset, rs-roffset,
				qforward ? qc.length-1 : 0, rforward ? rc.length-1 : 0);
			check(distance==expected && actual.lastRow==cropped.lastRow && actual.lastEdits==cropped.lastEdits
				&& actual.offset()==cropped.offset() && actual.lastQueryLoc==cropped.lastQueryLoc+qoffset
				&& actual.lastRefLoc==cropped.lastRefLoc+roffset,
				"Bounded results must equal a physically cropped terminal tail, direction="+direction);
			if(qforward){Arrays.fill(query, qe+1, query.length, (byte)'N');}
			else{Arrays.fill(query, 0, qe, (byte)'N');}
			check(align(actual, direction, query, ref, qs, rs, qe, re)==expected,
				"Bases beyond the saved stop must not change revalidation");
		}
	}

	private static int align(final BandedAligner b, final int direction, final byte[] q, final byte[] r,
		final int qs, final int rs, final int qe, final int re){
		assert(direction>=0 && direction<4) : "Fixture must select a defined traversal";
		return b.alignFixed(q, r, qs, rs, qe, re, 6, true, direction==1 || direction==3);
	}

	/** Literal terminal-gap oracle: four substitutions plus three extra bases cost seven. */
	private static void fixedEndControls(){
		final byte[] query=new byte[100], ref=new byte[103];
		Arrays.fill(query, (byte)'A');
		Arrays.fill(ref, (byte)'A');
		Arrays.fill(ref, 100, 103, (byte)'G');
		for(int i=10; i<90; i+=20){query[i]='C';}
		final BandedAligner band=BandedAligner.makeBandedAligner(7);
		check(band.alignFixed(query, ref, 0, 0, 99, 102, 6, true, false)>6,
			"A four-edit prefix must not validate the seven-edit complete saved spans");
		check(band.alignFixed(query, ref, 0, 0, 99, 102, 7, true, false)==7,
			"Four substitutions and three terminal gaps must cost seven");
		Arrays.fill(query, (byte)'A');
		check(band.alignFixed(query, ref, 0, 0, 99, 102, 3, true, false)==3,
			"Valid terminal gaps must survive an extension tie favoring a shorter endpoint");
		check(band.lastQueryLoc==99 && band.lastRefLoc==102,
			"Successful fixed validation must consume both saved stops");
		// Exhaustive short binary strings use an independent unrestricted matrix.
		// A 15-column band contains every cell for these lengths.
		final BandedAligner wide=BandedAligner.makeBandedAligner(15);
		for(int n=1; n<=4; n++){
			for(int m=1; m<=4; m++){
				for(int a=0; a<(1<<n); a++){
					for(int b=0; b<(1<<m); b++){
						final byte[] q=binary(n, a), r=binary(m, b);
						final int expected=globalDistance(q, r);
						for(int direction=0; direction<4; direction++){
							final boolean qf=direction==0 || direction==3, rf=direction<2;
							final byte[] qt=q.clone(), rt=r.clone();
							if(!qf){AminoAcid.reverseComplementBasesInPlace(qt);}
							if(!rf){AminoAcid.reverseComplementBasesInPlace(rt);}
							final int actual=align(wide, direction, qt, rt, qf ? 0 : n-1,
								rf ? 0 : m-1, qf ? n-1 : 0, rf ? m-1 : 0);
							check(actual==expected, "Fixed spans must match the independent full-matrix oracle");
						}
					}
				}
			}
		}
	}

	private static byte[] binary(final int length, final int value){
		assert(length>0 && length<=4) : "Finite oracle enumerates one- to four-base strings";
		final byte[] bases=new byte[length];
		for(int i=0; i<length; i++){bases[i]=(byte)((value&(1<<i))==0 ? 'A' : 'C');}
		return bases;
	}

	/** Test-only unrestricted matrix; deliberately separate from the rolling-band implementation. */
	private static int globalDistance(final byte[] q, final byte[] r){
		assert(q.length>0 && r.length>0) : "Oracle inputs are nonempty finite strings";
		final int[][] matrix=new int[q.length+1][r.length+1];
		for(int i=0; i<=q.length; i++){matrix[i][0]=i;}
		for(int j=0; j<=r.length; j++){matrix[0][j]=j;}
		for(int i=1; i<=q.length; i++){
			for(int j=1; j<=r.length; j++){
				matrix[i][j]=Math.min(matrix[i-1][j-1]+(q[i-1]==r[j-1] ? 0 : 1),
					Math.min(matrix[i-1][j]+1, matrix[i][j-1]+1));
			}
		}
		return matrix[q.length][r.length];
	}

	@SuppressWarnings("unchecked")
	private static void workerFailure(final Dedupe2 tool) throws Exception{
		final Read read=new Read(bytes(FIRST_A), null, "intentional_worker_failure", 0);
		final Class<?> unit=Class.forName("jgi.Dedupe2$Unit");
		final Constructor<?> constructor=unit.getDeclaredConstructor(Dedupe2.class, Read.class);
		constructor.setAccessible(true);
		final Object value=constructor.newInstance(tool, read);
		read.obj=value;
		// HashThread.findOverlaps asserts that an allocated overlap list is nonempty.
		// Supply that invalid state deliberately; no production injection flag is needed.
		field(unit, "overlapList").set(value, new ArrayList<Object>());
		final Map<Long, ArrayList<Object>> map=(Map<Long, ArrayList<Object>>)field(Dedupe2.class, "codeMap").get(tool);
		final ArrayList<Object> list=new ArrayList<Object>();
		list.add(value);
		map.put((Long)field(unit, "code1").get(value), list);
		field(Dedupe2.class, "addedToMain").setLong(tool, 1);
		System.err.println("INTENTIONAL_EMPTY_OVERLAP_LIST_IN_HASH_THREAD");
		method(Dedupe2.class, "findOverlaps", Timer.class).invoke(tool, new Timer());
		// This is the old bad path: worker died but main still writes success output.
		method(Dedupe2.class, "writeOutput", String.class, Timer.class).invoke(tool, null, new Timer());
		System.err.println("WORKER_FAILURE_WAS_SILENTLY_ACCEPTED");
	}

	private static Field field(final Class<?> owner, final String name) throws Exception{
		final Field f=owner.getDeclaredField(name);
		f.setAccessible(true);
		return f;
	}
	private static Method method(final Class<?> owner, final String name, final Class<?>... types) throws Exception{
		final Method m=owner.getDeclaredMethod(name, types);
		m.setAccessible(true);
		return m;
	}
	private static byte[] bytes(final String sequence){return sequence.getBytes(StandardCharsets.US_ASCII);}
	private static void check(final boolean valid, final String message){
		if(!valid){throw new AssertionError(message);}
	}

	private static final class Probe extends BandedAlignerConcrete{
		Probe(final int width){super(width);}
		int offset(){return lastOffset;}
	}
	private static final String FIRST_A="GCCTATTGCTGGGGGTCTCTTAATCCTTTATCTAATCAGGGTTATAGAGTGAGAGTTACCCTTTGAACCTGACGCGGATAATCCCGCCGTAGGGAAGCCACTGATAAGCCTC";
	private static final String FIRST_B="GCCTATTGCTGGGGGTCTCTTAATCCTTTATCTAATCAGGGTTATAGAGTGAGAGTTACCCTTTGAACCTGACGCGGATAATCCCGCCGTAGGGAAGCCGATAAGCCTCACA";
	private static final String SECOND_A="TGGATGAAACAGGGGTGCCGTACGGATGGGCCGTGCGGCTGAGAGAGTCCCTTCGCACCCGATCCGGTTCGTACCGGCGTGGGAAGTTTCTACAGAACACCG";
	private static final String SECOND_B="TGGATGAAACAGGGGTGCCGTACGGATGGGCCGTGCGGCTGAGAGAGTCCCTTCGCACCCGATCCGGTTCGTACCGGCGTGGGAAGTTTCAGAACACCGCGT";
}
