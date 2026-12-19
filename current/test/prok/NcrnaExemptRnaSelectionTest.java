package test.prok;

import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.EnumSet;
import java.util.List;
import java.util.Map;

import prok.GeneCaller;
import prok.GeneModel;
import prok.NcrnaCdsOverlapPolicy;
import prok.NcrnaCdsOverlapPolicy.CdsEnd;
import prok.NcrnaCdsOverlapPolicy.Containment;
import prok.NcrnaCdsOverlapPolicy.Strand;
import prok.NcrnaPathSnapshot;
import prok.NcrnaReportedOrf;
import prok.Orf;
import prok.ProkObject;
import structures.ByteBuilder;

/** Finite fixtures for greedy insertion and already-admitted start geometry.
 * @author Brian, Raiden
 */
public final class NcrnaExemptRnaSelectionTest {

	public static void main(final String[] args) throws ReflectiveOperationException {
		check(args.length==0, "The synthetic insertion fixture takes no arguments");
		for(int strand=0; strand<2; strand++){
			checkAtomicInsertion(strand);
			checkAlternatives(strand);
			checkDeferredConflict(strand);
		}
		checkRankAndReuse();
		checkGeometryEvidence();
		checkSnapshotGuard();
		System.out.println("NCRNA_EXEMPT_RNA_SELECTION_TEST_PASS");
	}

	private static void checkAtomicInsertion(final int strand) throws ReflectiveOperationException {
		final Orf compatible=cds(10, 30, strand), incompatible=cds(34, 54, strand);
		final Orf candidate=grant(rna(25, 35, strand), "model_a", stopOverlap(), 400);
		final Orf blocker=rna(57, 64, 1-strand);
		final ArrayList<Orf> path=list(compatible, incompatible, blocker);
		Collections.sort(path);
		final ArrayList<Orf> original=new ArrayList<>(path);
		final Object rejected=insert(path, candidate);
		check(evictions(rejected).isEmpty() && path.equals(original),
			"An RNA at the shared endpoint cancels all CDS evictions");
		path.remove(blocker);
		incompatible.orfScore=500;
		compatible.orfScore=200;
		incompatible.prevPlus=compatible;
		final Object accepted=insert(path, candidate);
		final ArrayList<Orf> expected=list(compatible, candidate);
		Collections.sort(expected);
		check(path.equals(expected) && evictions(accepted).size()==1 && evictions(accepted).containsKey(incompatible),
			"Insertion keeps the congruent CDS and evicts the incongruent CDS even at a higher score");
		check(compatible.orfScore==200 && incompatible.prevPlus==compatible && candidate.prev()==null,
			"Insertion preserves intrinsic scores and historical traceback links");
	}

	private static void checkAlternatives(final int strand) throws ReflectiveOperationException {
		final Orf original=cds(34, 54, strand);
		final Orf bothCompatible=cds(41, 54, strand), triggerOnly=cds(38, 54, strand), pruned=cds(42, 54, strand);
		final Orf otherFrame=orf(43, 54, strand, 1, ProkObject.CDS, false, false);
		final Orf otherStop=orf(43, 53, strand, 0, ProkObject.CDS, false, false);
		final Orf stopTruncated=orf(45, 54, strand, 0, ProkObject.CDS, false, true);
		final Orf startAlias=orf(41, 54, strand, 0, ProkObject.CDS, true, false);
		final Orf trigger=grant(rna(25, 35, strand), "model_a", stopOverlap(), 400);
		final Orf second=grant(rna(37, 40, strand), "model_b", stopOverlap(), 350);
		final ArrayList<Orf> path=list(original);
		final Object selection=insert(path, second, trigger);
		check(path.contains(trigger) && path.contains(second) && evictions(selection).containsKey(original),
			"The two disjoint exempt RNAs survive and the first evicts the original CDS");
		final Class<?> type=Class.forName("prok.NcrnaExemptCdsStarts");
		final Object starts=constructor(type).newInstance();
		for(Orf orf : list(original, bothCompatible, triggerOnly, pruned, otherFrame, otherStop, stopTruncated, startAlias)){
			method(type, "admitted", Orf.class).invoke(starts, orf);
		}
		for(Orf orf : list(original, triggerOnly, bothCompatible)){
			method(type, "retainedAfterPruning", Orf.class).invoke(starts, orf);
		}
		for(Orf orf : list(original, bothCompatible)){
			method(type, "retainedForDp", Orf.class).invoke(starts, orf);
		}
		final Object eviction=evictions(selection).get(original);
		final Method alternatives=method(type, "alternatives", eviction.getClass(), List.class);
		check(alternatives.invoke(constructor(type).newInstance(), eviction, path)==null,
			"Absent start observation must remain unavailable");
		final Object result=alternatives.invoke(starts, eviction, path);
		check(count(result, "admitted")==3 && count(result, "triggerCompatible")==3 && count(result, "triggerCompatibleInDp")==1
				&& count(result, "allCompatible")==2 && count(result, "allCompatibleInDp")==1,
			"Same-stop aliases count once and matching the triggering RNA alone misses conflicts with another accepted RNA");
	}

	private static void checkDeferredConflict(final int strand) throws ReflectiveOperationException {
		final Orf raw=rna(60, 69, strand);
		final NcrnaReportedOrf deferred=new NcrnaReportedOrf("synthetic", raw.start, raw.stop, strand, 100,
			strand, 0, 0, false, false, 22, 32);
		grant(deferred, "deferred", stopOverlap(), 400);
		final Orf blocker=rna(32, 40, strand);
		final ArrayList<Orf> path=list(blocker);
		insert(path, deferred);
		check(path.equals(list(blocker)) && deferred.start==raw.start && deferred.stop==raw.stop,
			"Final report movement can introduce a blocking RNA without mutating the candidate's raw bounds");
	}

	private static void checkRankAndReuse() throws ReflectiveOperationException {
		final Orf first=grant(rna(20, 30, 0), "model_a", stopOverlap(), 40);
		final Orf second=grant(rna(20, 30, 0), "model_b", stopOverlap(), 40);
		for(final Orf[] order : new Orf[][]{{second, first, first}, {first, second}}){
			final ArrayList<Orf> path=list();
			final Object result=insert(path, order);
			final List<?> rejected=(List<?>)field(result.getClass(), "rejections").get(result);
			check(path.equals(list(first)) && rejected.size()==1,
				"The model resolves a score and position tie and each object is tried once per invocation");
			check(first.orfScore==40 && first.start==20 && first.stop==30,
				"Repeated insertion must preserve raw geometry and intrinsic scores");
		}
	}

	private static void checkGeometryEvidence() throws ReflectiveOperationException {
		final Orf left=cds(10, 20, 0), evicted=cds(34, 54, 0), right=cds(60, 80, 0);
		evicted.prevPlus=left;
		right.prevPlus=evicted;
		right.prevMinus=left;
		right.pathScorePlus=2;
		right.pathScoreMinus=1;
		final NcrnaCdsOverlapPolicy policy=new NcrnaCdsOverlapPolicy(EnumSet.of(Strand.SAME),
			EnumSet.of(CdsEnd.BOTH_ENDS), EnumSet.of(Containment.CDS_INSIDE_RNA));
		final Orf exempt=grant(rna(50, 90, 0), "model_a", policy, 60);
		final ArrayList<Orf> normal=list(left, evicted, right), finalCalls=new ArrayList<>(normal);
		final Object result=insert(finalCalls, exempt);
		final ByteBuilder output=new ByteBuilder();
		method(Class.forName("prok.NcrnaSelectionTrace"), "renderExempt", ByteBuilder.class, int.class, long.class,
			String.class, String.class, ArrayList.class, ArrayList.class, int.class, int.class, result.getClass(),
			Class.forName("prok.NcrnaExemptCdsStarts"))
			.invoke(null, output, 0, 0L, "synthetic", "fixture", normal, finalCalls, 10, 20, result, null);
		final String rows=output.toString();
		check(rows.contains("P\t0\t0\tsynthetic\t2\t2\t1\t1\t0\t"),
			"Both original predecessor slots and the final index survive in distinct geometry columns");
		check(rows.contains("Q\t0\t0\tsynthetic\t1\t2\t1\t0\t"), "The original edge through an evicted feature is historical only");
		check(rows.contains("Q\t0\t0\tsynthetic\t0\t2\t0\t1\t"), "New adjacency across a deletion carries no normal DP edge");
		check(rows.contains("Q\t0\t0\tsynthetic\t2\t3\t0\t1\t"), "Inserted RNA participates only in final adjacency");
		check(rows.contains("CDS_END_FORBIDDEN\tnot_observed\t.\t.\t.\t.\t."),
			"The eviction row records the policy reason and unavailable start observation");
	}

	private static void checkSnapshotGuard() throws ReflectiveOperationException {
		final GeneCaller caller=new GeneCaller(40, 10, 20, 0, 0, 0, 0, 0, new GeneModel(false));
		field(GeneCaller.class, "hasNcrnaCdsOverlapPolicy").setBoolean(caller, true);
		try{
			caller.setPathObserver(new NcrnaPathSnapshot("fixture", 0, "synthetic"));
			throw new AssertionError("The final-output replay contract requires an ordinary-only selected path");
		}catch(IllegalArgumentException expected){
			check(expected.getMessage().contains("Final-output path snapshots and replay"), "Reject the intended unsupported replay combination");
		}
	}

	private static NcrnaCdsOverlapPolicy stopOverlap(){
		return new NcrnaCdsOverlapPolicy(EnumSet.of(Strand.SAME), EnumSet.of(CdsEnd.STOP_ONLY), EnumSet.of(Containment.CROSSING));
	}
	private static Orf cds(final int start, final int stop, final int strand){
		return orf(start, stop, strand, 0, ProkObject.CDS, false, false);
	}
	private static Orf rna(final int start, final int stop, final int strand){
		return orf(start, stop, strand, 0, ProkObject.RNA, false, false);
	}
	private static Orf orf(final int start, final int stop, final int strand, final int frame, final int type,
			final boolean startTruncated, final boolean stopTruncated){
		return new Orf("synthetic", strand==0 ? start : 99-stop, strand==0 ? stop : 99-start,
			strand, frame, 100, strand, type, 0, 0, startTruncated, stopTruncated);
	}
	private static Orf grant(final Orf rna, final String model, final NcrnaCdsOverlapPolicy policy, final float score)
			throws ReflectiveOperationException {
		rna.ncrnaFamily="fixture";
		rna.orfScore=score;
		final Class<?> type=Class.forName("prok.NcrnaExemptRnaSelection$Grant");
		final Object grant=constructor(type, NcrnaCdsOverlapPolicy.class, String.class).newInstance(policy, model);
		field(Orf.class, "cdsOverlapGrant").set(rna, grant);
		return rna;
	}
	private static Object insert(final ArrayList<Orf> path, final Orf... rnas) throws ReflectiveOperationException {
		Collections.sort(path);
		return method(Class.forName("prok.NcrnaExemptRnaSelection"), "insert", ArrayList.class, ArrayList.class)
			.invoke(null, path, list(rnas));
	}
	private static Map<?, ?> evictions(final Object result) throws ReflectiveOperationException {
		return (Map<?, ?>)field(result.getClass(), "evictions").get(result);
	}
	private static int count(final Object result, final String name) throws ReflectiveOperationException {
		return field(result.getClass(), name).getInt(result);
	}
	private static ArrayList<Orf> list(final Orf... orfs){return new ArrayList<>(Arrays.asList(orfs));}
	private static Constructor<?> constructor(final Class<?> c, final Class<?>... parameters) throws ReflectiveOperationException {
		final Constructor<?> constructor=c.getDeclaredConstructor(parameters);
		constructor.setAccessible(true);
		return constructor;
	}
	private static Method method(final Class<?> c, final String name, final Class<?>... parameters) throws ReflectiveOperationException {
		final Method method=c.getDeclaredMethod(name, parameters);
		method.setAccessible(true);
		return method;
	}
	private static Field field(final Class<?> c, final String name) throws ReflectiveOperationException {
		final Field field=c.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}
	private static void check(final boolean ok, final String why){if(!ok){throw new AssertionError(why);}}
}
