package test.jgi;

import java.lang.invoke.MethodHandle;
import java.lang.invoke.MethodHandles;
import java.lang.invoke.MethodType;
import java.lang.management.ManagementFactory;
import java.lang.management.ThreadMXBean;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;

import jgi.DedupeProtein;
import parse.Parse;
import parse.PreParser;
import shared.Shared;
import stream.Read;
import structures.ByteBuilder;

/** Finite observations of the actual protein n-mer statistics helper.
 * Literal sequences exercise alphabet handling, read boundaries, normalization
 * and reuse of caller scratch. The external recipe supplies exact bin oracles;
 * this fixture reports current behavior without baking in a proposed encoding.
 * It neither starts workers nor establishes ordinary-input reachability.
 * Bench mode times a periodic AAAACCCCGGGGTTTT input with construction and binding outside the loop.
 * A power-of-two window count gives sixteen equally frequent four-mers; the
 * alanine-only bin stays at index zero across the old and proposed encodings.
 * @author Brian Bushnell, Shinobu
 */
public final class DedupeProteinNmerTest{

	public static void main(final String[] args) throws Throwable{
		final PreParser pp=new PreParser(args, DedupeProteinNmerTest.class, false);
		String input=null, output=null, mode="checks";
		int windows=1048576, iterations=10, warmup=2;
		for(String arg:pp.args){
			final String[] split=Parse.splitOnFirst(arg, '=');
			final String key=split[0], value=split.length>1 ? split[1] : null;
			if(key.equalsIgnoreCase("in")){input=value;}
			else if(key.equalsIgnoreCase("out")){output=value;}
			else if(key.equalsIgnoreCase("mode")){mode=value;}
			else if(key.equalsIgnoreCase("windows")){windows=Parse.parseIntKMG(value);}
			else if(key.equalsIgnoreCase("iterations")){iterations=Parse.parseIntKMG(value);}
			else if(key.equalsIgnoreCase("warmup")){warmup=Parse.parseIntKMG(value);}
			else{throw new IllegalArgumentException("Unknown argument: "+arg);}
		}
		check(Shared.EA(), "The finite n-mer probe requires assertions enabled");
		check(input!=null && output!=null, "Supply an input fixture and a fresh unused output path");
		check(DedupeProtein.nmerLength==4 && DedupeProtein.maxNmer==159999,
			"Literal cases target four-residue statistics with a 160000-element vector");
		final Probe probe=new Probe(input, output);
		try{
			if("bench".equalsIgnoreCase(mode)){
				benchmark(probe, windows, iterations, warmup);
				return;
			}
			check("checks".equalsIgnoreCase(mode), "Select mode=checks or mode=bench; received "+mode);
			final long[] scratch=new long[DedupeProtein.maxNmer+1];
			System.out.println("case\tnonzero\tsum\tbins\tscratch_cleared");
			probe.observe("empty-cluster", scratch);
			probe.observe("short-read", scratch, "ACG");
			probe.observe("nucleotide-four", scratch, "ACGT");
			probe.observe("reuse-after-four", scratch, "EEEE");
			probe.observe("nucleotide-five", scratch, "ACGTA");
			probe.observe("alanine", scratch, "AAAA");
			probe.observe("mixed-protein", scratch, "ACDE");
			probe.observe("overlapping-protein", scratch, "ACDEF");
			probe.observe("last-residue", scratch, "VVVV");
			probe.observe("per-read-boundary", scratch, "AC", "GT");
			probe.observe("mixed-reads", scratch, "AAAA", "ACGT");
			probe.observe("stop-boundary", scratch, "ACGT*ACGT");
			probe.observe("allocated-scratch", null, "ACGT");
			System.err.println("DEDUPE_PROTEIN_NMER_PROBE_COMPLETE rows=13");
		}finally{
			probe.close();
			Shared.closeStream(pp.outstream);
		}
	}

	/** Times complete valid profiles, including the helper's result allocation and scratch clearing. */
	private static void benchmark(final Probe probe, final int windows, final int iterations, final int warmup) throws Throwable{
		check(windows>=16 && (windows&(windows-1))==0 && windows<=Integer.MAX_VALUE-3,
			"A power-of-two window count divisible by sixteen gives exact periodic frequencies; windows="+windows);
		check(iterations>0 && warmup>=0, "Supply positive measured calls and nonnegative warmup; iterations="+iterations+" warmup="+warmup);
		final byte[] literal=new byte[windows+3];
		final byte[] period="AAAACCCCGGGGTTTT".getBytes(StandardCharsets.US_ASCII);
		for(int i=0; i<literal.length; i++){literal[i]=period[i&15];}
		final Read read=new Read(literal.clone(), null, "timing-input", 0, Read.AAMASK, true);
		check(Arrays.equals(literal, read.bases), "Amino-acid validation must preserve the periodic timing input");
		final Object unit=probe.unitConstructor.newInstance(probe.tool, read);
		read.obj=unit;
		final ArrayList<Object> units=new ArrayList<Object>(1);
		units.add(unit);
		final long[] scratch=new long[DedupeProtein.maxNmer+1];
		final MethodHandle profile=MethodHandles.lookup().unreflect(probe.profileMethod).bindTo(probe.tool)
			.asType(MethodType.methodType(float[].class, ArrayList.class, long[].class));
		checkTimingProfile((float[])profile.invokeExact(units, scratch), scratch);
		final ThreadMXBean cpu=ManagementFactory.getThreadMXBean();
		check(cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
			"Timing requires enabled current-thread CPU accounting so waits are not counted as compute");
		check(profileLoop(profile, units, scratch, warmup)==warmup/16.0,
			"Every warmup profile must contribute exactly one-sixteenth in the alanine-only bin");
		final long cpuStart=cpu.getCurrentThreadCpuTime(), wallStart=System.nanoTime();
		final double checksum=profileLoop(profile, units, scratch, iterations);
		final long wallNanos=System.nanoTime()-wallStart, cpuNanos=cpu.getCurrentThreadCpuTime()-cpuStart;
		check(checksum==iterations/16.0, "Every timed profile must contribute exactly one-sixteenth in bin zero; checksum="+checksum);
		check(wallNanos>0 && cpuNanos>0, "Timing requires positive measured durations; wall="+wallNanos+" cpu="+cpuNanos);
		checkTimingProfile((float[])profile.invokeExact(units, scratch), scratch);
		check(Arrays.equals(literal, read.bases), "Profiling must not modify the retained timing input");
		System.out.println("iterations\t"+iterations);
		System.out.println("warmup\t"+warmup);
		System.out.println("windows_per_call\t"+windows);
		System.out.println("residues_per_call\t"+literal.length);
		System.out.println("checksum\t"+checksum);
		System.out.println("loop_wall_ns\t"+wallNanos);
		System.out.println("loop_cpu_ns\t"+cpuNanos);
		System.err.println("DEDUPE_PROTEIN_NMER_BENCH_COMPLETE");
	}

	/** The prebound call includes production work, with no per-call reflective argument array. */
	private static double profileLoop(final MethodHandle profile, final ArrayList<?> units, final long[] scratch,
		final int iterations) throws Throwable{
		assert(iterations>=0 && units.size()==1) : "Recorded timing work is one Unit per call and nonnegative calls; units="+
			units.size()+" iterations="+iterations;
		double checksum=0;
		for(int i=0; i<iterations; i++){
			final float[] values=(float[])profile.invokeExact(units, scratch);
			checksum+=values[0];
		}
		return checksum;
	}

	/** The period has sixteen distinct four-mers, each normalized to 1/16, including AAAA at index zero.
	 * The helper must clear reusable scratch. */
	private static void checkTimingProfile(final float[] values, final long[] scratch){
		check(values.length==160000 && values[0]==0.0625f,
			"The periodic input has exactly one AAAA window per sixteen, stored at bin zero");
		int nonzero=0;
		for(int i=0; i<values.length; i++){
			if((values[i]!=0 && values[i]!=0.0625f) || scratch[i]!=0){
				throw new AssertionError("Every populated bin must have frequency1/16 and scratch must be clear; bin="+i+
					" value="+values[i]+" scratch="+scratch[i]);
			}
			if(values[i]!=0){nonzero++;}
		}
		check(nonzero==16, "The sixteen cyclic windows of AAAACCCCGGGGTTTT are distinct; nonzero="+nonzero);
	}

	/** Binds the existing owner, nonstatic Unit constructor and private helper. */
	private static final class Probe{
		Probe(final String input, final String output) throws Exception{
			tool=new DedupeProtein(new String[]{"in="+input, "out="+output, "k=5", "nam=1", "t=1",
				"e=0", "minidentity=100", "am=f", "ac=f", "fo=t", "cluster=t", "mo=1",
				"mop=0", "pc=f", "pto=f", "ow=f"});
			final Class<?> unit=Class.forName("jgi.DedupeProtein$Unit");
			unitConstructor=unit.getDeclaredConstructor(DedupeProtein.class, Read.class);
			unitConstructor.setAccessible(true);
			profileMethod=DedupeProtein.class.getDeclaredMethod("makeNmerProfile", ArrayList.class, long[].class);
			profileMethod.setAccessible(true);
			outstream=DedupeProtein.class.getDeclaredField("outstream");
			outstream.setAccessible(true);
		}

		/** Reports all nonzero bins and checks normalization plus normal-return clearing. */
		void observe(final String label, final long[] scratch, final String... sequences) throws Exception{
			final ArrayList<Object> units=new ArrayList<Object>(sequences.length);
			for(int i=0; i<sequences.length; i++){
				final byte[] literal=sequences[i].getBytes(StandardCharsets.US_ASCII);
				final Read read=new Read(literal.clone(), null, label+"-"+i, i, Read.AAMASK, true);
				check(Arrays.equals(literal, read.bases), "Amino-acid Read validation must preserve "+label+" input "+i);
				final Object unit=unitConstructor.newInstance(tool, read);
				read.obj=unit;
				units.add(unit);
			}
			final float[] profile=(float[])profileMethod.invoke(tool, units, scratch);
			check(profile.length==160000, "The recorded statistics vector has 160000 bins; case="+label);
			final ByteBuilder bins=new ByteBuilder();
			int nonzero=0;
			double sum=0;
			for(int i=0; i<profile.length; i++){
				final float value=profile[i];
				if(!(value>=0 && value<=1)){
					throw new AssertionError("Normalized counts must be finite fractions; case="+label+" bin="+i+" value="+value);
				}
				sum+=value;
				if(value!=0){
					if(nonzero>0){bins.append(',');}
					bins.append(i).append(':').append(Float.toString(value));
					nonzero++;
				}
			}
			check(nonzero==0 ? sum==0 : Math.abs(sum-1)<0.000001,
				"The helper normalizes counted keys, or returns a zero vector; case="+label+" sum="+sum);
			if(scratch!=null){
				for(int i=0; i<scratch.length; i++){
					if(scratch[i]!=0){
						throw new AssertionError("Normal return must clear caller scratch before reuse; case="+label+" bin="+i);
					}
				}
			}
			System.out.println(label+"\t"+nonzero+"\t"+sum+"\t"+(nonzero==0 ? "-" : bins.toString())+
				"\t"+(scratch==null ? "na" : "true"));
		}

		void close() throws IllegalAccessException{Shared.closeStream((java.io.PrintStream)outstream.get(tool));}

		private final DedupeProtein tool;
		private final Constructor<?> unitConstructor;
		private final Method profileMethod;
		private final Field outstream;
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}
}
