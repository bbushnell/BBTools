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
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Locale;

import align2.BandedAligner;
import parse.Parse;
import parse.PreParser;
import shared.Shared;
import stream.Read;

/** Finite duplicate-neighbor cleanup probes for Dedupe2 and DedupeProtein.
 * Each invocation selects one program in a fresh JVM and calls its actual helper
 * on an unstarted worker. One-sided adjacency lists isolate this local helper;
 * they do not establish ordinary input reachability or full graph traversal.
 * Duplicate/repair-disabled calls report the old assertion for an external oracle.
 * Other controls must return their literal counts and preserve graph/visit state.
 * Bench mode times repeated valid unique-neighbor calls after a separate warmup;
 * construction and reflective binding are outside the timed loop.
 * @author Brian Bushnell, Shinobu
 */
public final class DedupeMultiJoinTest{

	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args, DedupeMultiJoinTest.class, false);
		String target=null, input=null, output=null, mode="checks";
		long iterations=10000000, warmup=1000000;
		for(String arg:pp.args){
			final String[] split=Parse.splitOnFirst(arg, '=');
			final String a=split[0].toLowerCase(Locale.ROOT), b=split.length>1 ? split[1] : null;
			if(a.equals("target")){target=b;}
			else if(a.equals("mode")){mode=b;}
			else if(a.equals("iterations")){iterations=Parse.parseKMG(b);}
			else if(a.equals("warmup")){warmup=Parse.parseKMG(b);}
			else if(a.equals("in")){input=b;}
			else if(a.equals("out")){output=b;}
			else{throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		check(Shared.EA(), "The cleanup baseline requires assertions enabled");
		check(input!=null && output!=null, "Supply an input fixture and a fresh unused output path");
		final boolean protein="protein".equalsIgnoreCase(target);
		check(protein || "nucleotide".equalsIgnoreCase(target), "Select target=protein or target=nucleotide");
		final Probe probe=new Probe(protein, input, output);
		try{
			if("bench".equalsIgnoreCase(mode)){
				benchmark(probe, iterations, warmup);
				return;
			}
			check("checks".equalsIgnoreCase(mode), "Select mode=checks or mode=bench; received "+mode);
			System.out.println("case\trepair\tpass\toutcome\tduplicates\tentries\tmarked\tvisits");
			exercise(probe, true, false, 1, 1);
			exercise(probe, true, true, 1, 0);
			exercise(probe, false, false, 0, 0);
			exercise(probe, false, true, 0, 0);
			System.err.println("DEDUPE_MULTIJOIN_PROBE_COMPLETE target="+(protein ? "protein" : "nucleotide")+" rows=8");
		}finally{
			Shared.closeStream((java.io.PrintStream)field(probe.owner, "outstream").get(probe.tool));
			Shared.closeStream(pp.outstream);
		}
	}

	/** Reuses the same graph for a second call without manually resetting visit bits. */
	private static void exercise(final Probe probe, final boolean duplicates, final boolean repair,
		final int firstCount, final int secondCount) throws Exception{
		check(firstCount>=0 && secondCount>=0, "Literal duplicate counts cannot be negative");
		final Graph graph=probe.graph(duplicates);
		for(int pass=1; pass<=2; pass++){
			final Object worker=probe.worker();
			check(((Thread)worker).getState()==Thread.State.NEW, "Direct cleanup probes must not start a worker");
			String outcome="returned";
			int count=-1;
			try{
				count=(Integer)probe.cleanup.invoke(worker, graph.units, repair);
				check(count==(pass==1 ? firstCount : secondCount), "The finite adjacency lists determine the duplicate count");
			}catch(InvocationTargetException e){
				if(!(e.getCause() instanceof AssertionError) || !duplicates || repair){throw e;}
				outcome="AssertionError";
			}
			final int expectedEntries=(duplicates && repair ? 1 : 2);
			check(graph.adjacency.size()==expectedEntries, "Only repair-enabled duplicate cleanup may remove one entry");
			check(graph.adjacency.contains(graph.best), "Cleanup must retain the original A-B edge");
			check(duplicates ? !repair || !graph.adjacency.contains(graph.other) : graph.adjacency.contains(graph.other),
				"The second edge is removed only when it duplicates the same neighbor and repair is enabled");
			int marked=0, visits=0;
			for(Object edge:graph.edges){if((Boolean)probe.multiJoin.invoke(edge)){marked++;}}
			for(Object unit:graph.units){if((Boolean)probe.visited.invoke(unit)){visits++;}}
			check(marked==(duplicates ? 1 : 0), "Only the shorter duplicate edge may be marked as a multi-join");
			check(!(Boolean)probe.multiJoin.invoke(graph.best), "The retained best edge must remain unmarked");
			check(visits==0, "Cleanup must leave no Unit visit bits set, including before the repeated call");
			check(((Thread)worker).getState()==Thread.State.NEW, "The helper must leave its worker unstarted");
			System.out.println((duplicates ? "duplicate" : "unique")+"\t"+repair+"\t"+pass+"\t"+outcome+
				"\t"+count+"\t"+graph.adjacency.size()+"\t"+marked+"\t"+visits);
		}
	}

	/** Measures both repair settings on a reused graph with no duplicate neighbors. */
	private static void benchmark(final Probe probe, final long iterations, final long warmup) throws Exception{
		check(iterations>0 && warmup>=0 && (iterations&1)==0 && (warmup&1)==0,
			"Alternating repair settings require even call counts; iterations="+iterations+" warmup="+warmup);
		final Graph graph=probe.graph(false);
		final Object worker=probe.worker();
		check(((Thread)worker).getState()==Thread.State.NEW, "Timing calls the helper directly without starting a worker");
		final MethodHandle cleanup=MethodHandles.lookup().unreflect(probe.cleanup).bindTo(worker)
			.asType(MethodType.methodType(int.class, ArrayList.class, boolean.class));
		check((Integer)probe.cleanup.invoke(worker, graph.units, false)==0,
			"The literal unique-neighbor workload must return zero before timing");
		final ThreadMXBean cpu=ManagementFactory.getThreadMXBean();
		check(cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
			"Timing requires enabled current-thread CPU accounting so waits are not reported as compute");
		final long warmupCount=cleanupLoop(cleanup, graph.units, warmup);
		check(warmupCount==0, "No duplicate neighbors exist in the warmup graph; observed count="+warmupCount);
		final long cpuStart=cpu.getCurrentThreadCpuTime(), wallStart=System.nanoTime();
		final long count=cleanupLoop(cleanup, graph.units, iterations);
		final long wallNanos=System.nanoTime()-wallStart, cpuNanos=cpu.getCurrentThreadCpuTime()-cpuStart;
		check(count==0, "No duplicate neighbors exist in the timed graph; observed count="+count);
		check(wallNanos>0 && cpuNanos>0, "Timing requires positive measured durations; wall="+wallNanos+" cpu="+cpuNanos);
		check(graph.adjacency.size()==2 && graph.adjacency.contains(graph.best) && graph.adjacency.contains(graph.other),
			"Timing must preserve both distinct-neighbor edges; entries="+graph.adjacency.size());
		for(Object unit:graph.units){check(!(Boolean)probe.visited.invoke(unit), "Timing must leave every Unit visit bit clear");}
		for(Object edge:graph.edges){check(!(Boolean)probe.multiJoin.invoke(edge), "Distinct-neighbor timing edges must not be marked duplicate");}
		check(((Thread)worker).getState()==Thread.State.NEW, "Timing must leave the worker unstarted");
		System.out.println("iterations\t"+iterations);
		System.out.println("warmup\t"+warmup);
		System.out.println("duplicate_count\t"+count);
		System.out.println("loop_wall_ns\t"+wallNanos);
		System.out.println("loop_cpu_ns\t"+cpuNanos);
		System.err.println("DEDUPE_MULTIJOIN_BENCH_COMPLETE target="+(probe.protein ? "protein" : "nucleotide"));
	}

	/** Calls the prebound production helper; harness allocation and reflection stay outside the loop. */
	private static long cleanupLoop(final MethodHandle cleanup, final ArrayList<Object> units, final long iterations){
		assert(units.size()==3 && iterations>=0 && (iterations&1)==0) :
			"The unique-neighbor workload has three units and alternates repair settings in complete pairs";
		long count=0;
		try{
			for(long i=0; i<iterations; i++){
				count+=(int)cleanup.invokeExact(units, (i&1)==0);
			}
		}catch(Throwable failure){throw new AssertionError("The valid unique-neighbor workload must not fail", failure);}
		return count;
	}

	/** Binds the selected program's existing private constructors and helper. */
	private static final class Probe{
		Probe(final boolean protein_, final String input, final String output) throws Exception{
			protein=protein_;
			owner=Class.forName(protein ? "jgi.DedupeProtein" : "jgi.Dedupe2");
			tool=owner.getConstructor(String[].class).newInstance((Object)new String[]{"in="+input, "out="+output,
				"k=5", "nam=1", "t=1", "e=0", "minidentity=100", "am=f", "ac=f", "fo=t",
				"cluster=t", "mo=1", "mop=0", "pc=f", "pto=f", "ow=f"});
			unit=Class.forName(owner.getName()+"$Unit");
			edge=Class.forName(owner.getName()+"$Overlap");
			final Class<?> workerClass=Class.forName(owner.getName()+"$ClusterThread");
			unitConstructor=unit.getDeclaredConstructor(owner, Read.class);
			unitConstructor.setAccessible(true);
			edgeConstructor=edge.getDeclaredConstructor(owner, unit, unit, int.class, int.class, int.class,
				int.class, int.class, int.class, int.class, int.class, BandedAligner.class);
			edgeConstructor.setAccessible(true);
			final Class<?>[] types=new Class<?>[protein ? 7 : 9];
			Arrays.fill(types, boolean.class); types[0]=owner;
			workerConstructor=workerClass.getDeclaredConstructor(types);
			workerConstructor.setAccessible(true);
			cleanup=method(workerClass, "findMultiJoinsInCluster", ArrayList.class, boolean.class);
			visited=method(unit, "visited");
			multiJoin=method(edge, "multiJoin");
			check(!field(owner, "errorState").getBoolean(tool), "Constructor setup must not carry an earlier error");
		}

		Object worker() throws Exception{
			final Object[] args=new Object[protein ? 7 : 9];
			Arrays.fill(args, Boolean.FALSE); args[0]=tool;
			final Object worker=workerConstructor.newInstance(args);
			check(worker instanceof Thread, "The selected cleanup owner must be the real ClusterThread");
			return worker;
		}

		Graph graph(final boolean duplicate) throws Exception{
			final String a=protein ? "ACDEFGHIKLMNPQRS" : "ACGTACGTACGTACGT";
			final String b=protein ? "FGHIKLMNPQRS" : "ACGTACGTACGT";
			final String c=protein ? "CDEFGHIKLMNPQ" : "CGTACGTACGTAC";
			check(a.length()==16 && b.length()==12 && c.length()==13 && a.substring(4).equals(b)
				&& a.substring(1, 14).equals(c), "Literal graph sequences must match their inclusive overlap coordinates");
			final Object ua=unit(a, "a", 0), ub=unit(b, "b", 1), uc=unit(c, "c", 2);
			final Object best=overlap(ua, ub, 4, 12);
			final Object other=duplicate ? overlap(ua, ub, 4, 11) : overlap(ua, uc, 1, 13);
			final Graph graph=new Graph(best, other);
			graph.units.add(ua); graph.units.add(ub);
			if(!duplicate){graph.units.add(uc);}
			graph.adjacency.add(other); graph.adjacency.add(best);
			field(unit, "overlapList").set(ua, graph.adjacency);
			return graph;
		}

		private Object unit(final String sequence, final String name, final long id) throws Exception{
			final byte[] bases=sequence.getBytes(StandardCharsets.US_ASCII);
			final Read read=new Read(bases, null, name, id, protein ? Read.AAMASK : 0, true);
			check(sequence.equals(new String(read.bases, StandardCharsets.US_ASCII)),
				"Read validation must preserve the literal sequence in its declared alphabet");
			final Object value=unitConstructor.newInstance(tool, read);
			read.obj=value;
			field(unit, "overlapList").set(value, new ArrayList<Object>());
			check(!(Boolean)visited.invoke(value), "New graph units must start with visit bits clear");
			return value;
		}

		private Object overlap(final Object a, final Object b, final int start, final int length) throws Exception{
			final Object value=edgeConstructor.newInstance(tool, a, b, 0, start, 0, start+length-1, length-1,
				length, 0, 0, null);
			check(field(edge, "u1").get(value)==a && field(edge, "u2").get(value)==b
				&& field(edge, "type").getInt(value)==0 && field(edge, "overlapLen").getInt(value)==length,
				"The exact forward graph must retain its intended endpoints and length");
			check((Boolean)method(edge, "test", BandedAligner.class, int.class).invoke(value, null, 0),
				"Each constructed edge must pass the program's real exact-overlap check");
			return value;
		}

		final boolean protein;
		final Class<?> owner, unit, edge;
		final Object tool;
		final Constructor<?> unitConstructor, edgeConstructor, workerConstructor;
		final Method cleanup, visited, multiJoin;
	}

	/** Holds the actual objects between repeated calls; no manual cleanup is performed. */
	private static final class Graph{
		Graph(final Object best_, final Object other_){
			check(best_!=other_, "Each graph uses distinct edge objects");
			best=best_; other=other_; edges=new Object[]{best, other};
		}
		final Object best, other;
		final Object[] edges;
		final ArrayList<Object> units=new ArrayList<Object>();
		final ArrayList<Object> adjacency=new ArrayList<Object>();
	}

	private static Method method(final Class<?> type, final String name, final Class<?>... parameters) throws Exception{
		final Method method=type.getDeclaredMethod(name, parameters);
		method.setAccessible(true);
		return method;
	}

	private static Field field(final Class<?> type, final String name) throws Exception{
		final Field field=type.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}
}
