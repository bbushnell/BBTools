package test.jgi;

import jgi.Orf;
import shared.Shared;

/**
 * Offline contract test for {@link Orf#equals(Object)} and {@link Orf#equals(Orf)}.
 *
 * <p>Before the repair, null and unrelated right-hand operands threw exceptions.
 * The test expects false for those operands and reports {@code contract=true}
 * when all twelve observations match their expected results.</p>
 *
 * @author Jean
 */
public class OrfEqualsTest{

	public static void main(String[] args){
		if(args.length!=0){throw new IllegalArgumentException("No arguments expected: "+args.length);}
		OrfEqualsTest test=new OrfEqualsTest();
		boolean contract=test.run();
		if(!contract){System.exit(1);}
	}

	/** Runs all equality contract observations and emits a stable TSV stream. */
	private boolean run(){
		Orf base=new Orf("scaf", 1, 3, Shared.PLUS);
		Orf equal=new Orf(new String("scaf"), 1, 3, Shared.PLUS);
		Orf diffName=new Orf("other", 1, 3, Shared.PLUS);
		Orf diffStart=new Orf("scaf", 2, 3, Shared.PLUS);
		Orf diffStop=new Orf("scaf", 1, 4, Shared.PLUS);
		Orf diffStrand=new Orf("scaf", 1, 3, Shared.MINUS);
		check(base.name!=equal.name && base.name.equals(equal.name),
				"equal case must exercise String equality without identity sharing; "+
				"Orf.equals compares names at Orf.java:101");

		Stats stats=new Stats();
		boolean contract=true;
		System.out.println("case\tcall\tobservedResult\tobservedException\tdesiredResult");
		contract&=observe("self_object", "equalsObject(same instance)", true,
				callEqualsObject(base, base), stats);
		contract&=observe("self_typed", "equalsOrf(same instance)", true,
				callEqualsOrf(base, base), stats);
		contract&=observe("equal_object", "equalsObject(equal distinct Orf)", true,
				callEqualsObject(base, equal), stats);
		contract&=observe("equal_typed", "equalsOrf(equal distinct Orf)", true,
				callEqualsOrf(base, equal), stats);
		contract&=observe("diff_name_object", "equalsObject(name differs)", false,
				callEqualsObject(base, diffName), stats);
		contract&=observe("diff_start_object", "equalsObject(start differs)", false,
				callEqualsObject(base, diffStart), stats);
		contract&=observe("diff_stop_object", "equalsObject(stop differs)", false,
				callEqualsObject(base, diffStop), stats);
		contract&=observe("diff_strand_object", "equalsObject(strand differs)", false,
				callEqualsObject(base, diffStrand), stats);
		contract&=observe("object_null", "equalsObject(null)", false,
				callEqualsObject(base, null), stats);
		contract&=observe("typed_null", "equalsOrf(null)", false,
				callEqualsOrf(base, null), stats);
		contract&=observe("unrelated_object", "equalsObject(new Object())", false,
				callEqualsObject(base, new Object()), stats);
		contract&=observe("hash_equal_distinct", "hashCode(equal distinct Orf)", true,
				callHashEqual(base, equal), stats);
		check(stats.cases==12, "OrfEqualsTest must emit the reviewed 12 rows; cases="+stats.cases);
		check(stats.complete(), "Observed counts must partition all 12 rows before summary; "+stats);
		System.out.println(stats.summary(contract));
		return contract;
	}

	private static Observation callEqualsObject(Orf left, Object right){
		check(left!=null, "Object-overload fixture must keep receiver non-null so only "+
				"the intentional RHS object_null case can probe null handling");
		try{return Observation.result(left.equals(right));}catch(Throwable t){return Observation.exception(t);}
	}

	private static Observation callEqualsOrf(Orf left, Orf right){
		check(left!=null, "Orf-overload fixture must keep receiver non-null so only "+
				"the intentional RHS typed_null case can probe null handling");
		try{return Observation.result(left.equals(right));}catch(Throwable t){return Observation.exception(t);}
	}

	private static Observation callHashEqual(Orf left, Orf right){
		check(left!=null && right!=null, "hash control requires two equal non-null Orfs");
		try{return Observation.result(left.hashCode()==right.hashCode());}catch(Throwable t){return Observation.exception(t);}
	}

	private static boolean observe(String name, String call, boolean desired,
			Observation observation, Stats stats){
		check(observation!=null, "Every Orf.equals case must record a result or exception: "+name);
		stats.add(observation);
		System.out.println(name+'\t'+call+'\t'+observation.result()+'\t'+
				observation.exception()+'\t'+desired);
		return observation.exception==null && observation.value==desired;
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static class Observation{
		static Observation result(boolean value){return new Observation(value, null);}
		static Observation exception(Throwable exception){return new Observation(false, exception);}

		Observation(boolean value_, Throwable exception_){
			value=value_;
			exception=exception_;
		}

		String result(){return exception==null ? Boolean.toString(value) : "-";}
		String exception(){return exception==null ? "-" : exception.getClass().getName();}

		final boolean value;
		final Throwable exception;
	}

	private static class Stats{
		void add(Observation observation){
			cases++;
			if(observation.exception==null){
				if(observation.value){trueCount++;}
				else{falseCount++;}
			}else if(observation.exception instanceof NullPointerException){
				npe++;
			}else if(observation.exception instanceof ClassCastException){
				cce++;
			}else{
				other++;
			}
		}

		boolean complete(){return cases==trueCount+falseCount+npe+cce+other;}

		String summary(boolean contract){
			return "ORF_EQUALS_CONTRACT cases="+cases+" true="+trueCount+" false="+
				falseCount+" npe="+npe+" cce="+cce+" other="+other+
				" contract="+contract;
		}

		@Override
		public String toString(){
			return "cases="+cases+" true="+trueCount+" false="+falseCount+
				" npe="+npe+" cce="+cce+" other="+other;
		}

		int cases;
		int trueCount;
		int falseCount;
		int npe;
		int cce;
		int other;
	}
}
