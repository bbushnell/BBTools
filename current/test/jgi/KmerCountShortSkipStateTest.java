package test.jgi;

import java.nio.file.Path;
import java.nio.file.Paths;

import jgi.KmerCountShort;

/**
 * Public-main bridge for the KmerCountShort static skip baseline.
 * It records the exact product arguments it is about to invoke, then calls only
 * {@link KmerCountShort#main(String[])} with no private-state access or reset.
 *
 * @author Jean
 */
public final class KmerCountShortSkipStateTest{

	/** Dispatches the selected public-main bridge mode. */
	public static void main(final String[] args){
		final Config config=new Config(args);
		if("default".equals(config.mode)){
			invoke("default", config.in, config.out("fresh-default.tsv"), null);
		}else if("explicit2".equals(config.mode)){
			invoke("explicit2", config.in, config.out("fresh-skip2.tsv"), "skip=2");
		}else if("sequence2omit1".equals(config.mode)){
			invoke("sequence2", config.in, config.out("sequence-skip2.tsv"), "skip=2");
			invoke("sequenceOmit", config.in, config.out("sequence-omit.tsv"), null);
			invoke("sequence1", config.in, config.out("sequence-skip1.tsv"), "skip=1");
		}else{
			throw new IllegalArgumentException("Unknown mode: "+config.mode);
		}
	}

	/** Records a single call boundary and invokes the production public main. */
	private static void invoke(final String label, final String in, final String out,
			final String skipArg){
		final String[] productArgs=productArgs(in, out, skipArg);
		System.err.println("KMERCOUNT_SHORT_SKIP_CALL_BEGIN\t"+label);
		for(int i=0; i<productArgs.length; i++){
			System.err.println("KMERCOUNT_SHORT_SKIP_ARG\t"+label+'\t'+i+'\t'+productArgs[i]);
		}
		KmerCountShort.main(productArgs);
		System.err.println("KMERCOUNT_SHORT_SKIP_CALL_END\t"+label);
	}

	/** Builds the exact public product arguments for one KmerCountShort call. */
	private static String[] productArgs(final String in, final String out,
			final String skipArg){
		final String[] args=new String[skipArg==null ? 13 : 14];
		int i=0;
		args[i++]="in="+in;
		args[i++]="out="+out;
		args[i++]="k=2";
		args[i++]="rcomp=f";
		args[i++]="reverse=f";
		args[i++]="mincount=1";
		args[i++]="threads=1";
		args[i++]="overwrite=t";
		args[i++]="append=f";
		args[i++]="reads=-1";
		args[i++]="interleaved=f";
		args[i++]="fastaminread=1";
		args[i++]="fastareadlen=0";
		if(skipArg!=null){args[i++]=skipArg;}
		assert(i==args.length) : "Complete KmerCountShort public-main argument "+
				"inventory required before invocation; populated="+i+", allocated="+
				args.length;
		return args;
	}

	/** Parsed fixture arguments. */
	private static final class Config{

		/** Parses fixture-level arguments. */
		Config(final String[] args){
			if(args==null){throw new IllegalArgumentException("Arguments may not be null.");}
			for(final String arg : args){
				final int equals=arg.indexOf('=');
				if(equals<1){throw new IllegalArgumentException("Expected key=value: "+arg);}
				final String key=arg.substring(0, equals);
				final String value=arg.substring(equals+1);
				if("mode".equals(key)){
					mode=value;
				}else if("in".equals(key)){
					in=value;
				}else if("outdir".equals(key)){
					outdir=value;
				}else{
					throw new IllegalArgumentException("Unknown fixture option: "+key);
				}
			}
			require(mode!=null, "Missing mode.");
			require(in!=null, "Missing in.");
			require(outdir!=null, "Missing outdir.");
			outputDir=Paths.get(outdir);
		}

		/** Returns a deterministic product output path in the fixture output directory. */
		String out(final String name){
			return outputDir.resolve(name).toString();
		}

		/** Requires a parsed argument. */
		private static void require(final boolean condition, final String message){
			if(!condition){throw new IllegalArgumentException(message);}
		}

		String mode;
		String in;
		String outdir;
		Path outputDir;
	}

}
