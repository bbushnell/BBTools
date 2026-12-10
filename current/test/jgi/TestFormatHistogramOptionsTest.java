package test.jgi;

import jgi.TestFormat;
import parse.Parse;
import tracker.ReadStats;

/**
 * Constructor-only TestFormat base-histogram option observations.
 * Each case uses a fresh JVM and never calls main or process.
 * @author Jean
 */
public final class TestFormatHistogramOptionsTest{

	/** Observes one literal spelling/value pair and checks the selected expectations. */
	public static void main(final String[] args){
		String testCase=null;
		Expectation expectation=Expectation.BASELINE;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("case")){testCase=pair[1];}
			else if(pair[0].equals("expect")){expectation=Expectation.forName(pair[1]);}
			else{throw new IllegalArgumentException("Unknown TestFormat histogram option: "+arg);}
		}
		require(testCase!=null && !testCase.isEmpty(), "Set case=<option>-<out|f>.");

		final Case c=Case.forName(testCase);
		final String literal=c.option+"="+c.value;
		String observedFile=null, thrown="";
		boolean observedCollect=false, returned=false;
		try{
			new TestFormat(new String[] {"sketch=f", "t=1", literal});
			observedFile=ReadStats.BASE_HIST_FILE;
			observedCollect=ReadStats.COLLECT_BASE_STATS;
			returned=true;
		}catch(final Throwable t){
			thrown=thrownText(t);
		}
		final Result result=new Result(c, expectation, observedFile, observedCollect, returned, thrown);
		System.out.println("case\toption\tvalue\tobservedFile\tcollect\treturned\tthrown");
		System.out.println(result.toTsv());
		checkCase(result);
	}

	/** Checks the selected literal expectations after observing the public fields. */
	private static void checkCase(final Result result){
		check(result.returned, "Constructor should return normally: "+result.thrown);
		check(equals(result.observedFile, result.expectedFile()),
			"BASE_HIST_FILE mismatch for "+result.testCase.name+": expected "+
			literal(result.expectedFile())+", observed "+literal(result.observedFile));
		check(result.observedCollect==result.expectedCollect(),
			"COLLECT_BASE_STATS mismatch for "+result.testCase.name+": expected "+
			result.expectedCollect()+", observed "+result.observedCollect);
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static boolean equals(final String a, final String b){
		return a==null ? b==null : a.equals(b);
	}

	private static String literal(final String s){
		return s==null ? "null" : s;
	}

	private static String thrownText(final Throwable t){
		if(t==null){return "";}
		final String message=t.getMessage();
		return t.getClass().getName()+(message==null ? "" : ": "+message);
	}

	private static String clean(final String s){
		return s.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
	}

	private enum Case{
		BHIST_OUT("bhist-out", "bhist", "out.txt", "out.txt", true, "out.txt", true),
		BHIST_F("bhist-f", "bhist", "f", null, false, null, false),
		BHISTFILE_OUT("bhistfile-out", "bhistfile", "out.txt", "bhist.txt", true, "out.txt", true),
		BHISTFILE_F("bhistfile-f", "bhistfile", "f", "bhist.txt", true, null, false),
		BHIST_FILE_OUT("bhistFile-out", "bhistFile", "out.txt", "bhist.txt", true, "out.txt", true),
		BHIST_FILE_F("bhistFile-f", "bhistFile", "f", "bhist.txt", true, null, false),
		BASEHIST_OUT("basehist-out", "basehist", "out.txt", "bhist.txt", true, "out.txt", true),
		BASEHIST_F("basehist-f", "basehist", "f", "bhist.txt", true, null, false),
		BASEHISTOGRAM_OUT("basehistogram-out", "basehistogram", "out.txt",
			"bhist.txt", true, "out.txt", true),
		BASEHISTOGRAM_F("basehistogram-f", "basehistogram", "f",
			"bhist.txt", true, null, false);

		Case(final String name_, final String option_, final String value_,
				final String baselineFile_, final boolean baselineCollect_,
				final String fixedFile_, final boolean fixedCollect_){
			name=name_;
			option=option_;
			value=value_;
			baselineFile=baselineFile_;
			baselineCollect=baselineCollect_;
			fixedFile=fixedFile_;
			fixedCollect=fixedCollect_;
		}

		static Case forName(final String name){
			for(final Case c : values()){
				if(c.name.equals(name)){return c;}
			}
			throw new IllegalArgumentException("Unknown TestFormat histogram case: "+name);
		}

		final String name;
		final String option;
		final String value;
		final String baselineFile;
		final boolean baselineCollect;
		final String fixedFile;
		final boolean fixedCollect;
	}

	private enum Expectation{
		BASELINE,
		FIXED;

		static Expectation forName(final String name){
			if("baseline".equals(name)){return BASELINE;}
			if("fixed".equals(name)){return FIXED;}
			throw new IllegalArgumentException("Unknown TestFormat histogram expectation: "+
				name);
		}
	}

	private static final class Result{
		Result(final Case testCase_, final Expectation expectation_,
				final String observedFile_, final boolean observedCollect_,
				final boolean returned_, final String thrown_){
			testCase=testCase_;
			expectation=expectation_;
			observedFile=observedFile_;
			observedCollect=observedCollect_;
			returned=returned_;
			thrown=thrown_;
		}

		String expectedFile(){
			return expectation==Expectation.BASELINE ? testCase.baselineFile :
				testCase.fixedFile;
		}

		boolean expectedCollect(){
			return expectation==Expectation.BASELINE ? testCase.baselineCollect :
				testCase.fixedCollect;
		}

		String toTsv(){
			return testCase.name+"\t"+testCase.option+"\t"+testCase.value+"\t"+
				literal(observedFile)+"\t"+observedCollect+"\t"+returned+"\t"+
				clean(thrown);
		}

		final Case testCase;
		final Expectation expectation;
		final String observedFile;
		final boolean observedCollect;
		final boolean returned;
		final String thrown;
	}

}
