package test.idaligner;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Locale;
import java.nio.charset.StandardCharsets;

import idaligner.AlignmentStats;
import idaligner.QuantumAligner;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;

/** Reference-column bounds and directional trace fixtures for a longer query.
 * @author Raiden
 */
public final class QuantumShortReferenceTest {

	public static void main(final String[] args){
		final PreParser pp=new PreParser(args, QuantumShortReferenceTest.class, false);
		try{
			final Parser parser=new Parser();
			for(final String arg:pp.args){
				final String[] split=Parse.splitOnFirst(arg, '=');
				final String a=split[0].toLowerCase(Locale.ROOT), b=split.length>1 ? split[1] : null;
				check(parser.parse(arg, a, b), "Unknown test option: "+arg);
			}
			check(parser.in1==null && parser.out1==null, "This finite suite accepts no input or output files");
			run(pp.outstream);
		}finally{Shared.closeStream(pp.outstream);}
	}

	private static void run(final PrintStream outstream){
		final byte[] homopolymer=new byte[200];
		Arrays.fill(homopolymer, (byte)'A');
		for(int length:new int[]{26, 199, 200, 201}){
			final byte[] ref=new byte[length];
			Arrays.fill(ref, (byte)'A');
			checkAlignment(homopolymer, ref, outstream);
		}
		//NC_001422.1, bases1-200: first record of resources/phix174_ill.ref.fa.gz.
		//Keep the biological prefix literal so the fixture needs no external data.
		final String prefix="GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTT"
			+"GATAAAGCAGGAATTACTACTGCTTGTTTACGAATTAAATCGAAGTGGACTGCTGGCGGAAAATGAGAAA"
			+"ATTCGACCTATCCTTGCGCAGCTCGAGAAGCTCTTACTTTGCGACCTTTCGCCATCAACTAACGATTCTG";
		check(prefix.length()>=200, "The fixed biological prefix must contain all200 declared bases");
		final byte[] query=prefix.substring(0, 200).getBytes(StandardCharsets.US_ASCII);
		checkAlignment(query, Arrays.copyOf(query, 197), outstream);
		final byte[] deleted=new byte[197];
		int next=0;
		for(int i=0; i<query.length; i++){
			if(i!=51 && i!=103 && i!=151){deleted[next++]=query[i];}
		}
		check(next==deleted.length, "The internal-deletion fixture must remove exactly three query bases");
		checkAlignment(query, deleted, outstream);
		outstream.println("QUANTUM_SHORT_REFERENCE_FIXTURES_PASS cases=6");
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	private static void checkAlignment(final byte[] query, final byte[] ref, final PrintStream outstream){
		final int[] pos=new int[7];
		final float identity=QuantumAligner.alignStatic(query, ref, pos);
		check(Float.isFinite(identity) && identity>=0 && identity<=1,
			"Positional identity must be finite and bounded for the original query/reference direction");
		check(pos[0]>=0 && pos[0]<=pos[1] && pos[1]<ref.length,
			"Positional reference coordinates must address the supplied reference: "+Arrays.toString(pos));
		check(pos[5]+pos[6]+pos[4]==query.length,
			"Tracer.postprocess operation counts must consume the entire query: "+Arrays.toString(pos));
		check(pos[5]+pos[6]+pos[3]==pos[1]-pos[0]+1,
			"Tracer.postprocess reference consumption must equal its reported span: "+Arrays.toString(pos));
		final AlignmentStats stats=new AlignmentStats(true);
		final float traced=QuantumAligner.alignAndTraceStatic(query, ref, stats);
		check(Float.isFinite(traced) && traced>=0 && traced<=1 && stats.matchString!=null,
			"A successful trace must return bounded identity and actual operations");
		check(stats.qLen==query.length && stats.rLen==ref.length,
			"Trace must retain the supplied operand lengths without swapping query and reference");
		check(stats.rStart>=0 && stats.rStart<=stats.rStop && stats.rStop<ref.length,
			"Trace reference coordinates must address the supplied reference: "+stats);
		replay(query, ref, stats);
		check(Math.abs(identity-traced)<0.000001f && pos[0]==stats.rStart && pos[1]==stats.rStop,
			"Positional and trace fills must agree on these unambiguous fixtures: "+stats);
		outstream.println("query="+query.length+" reference="+ref.length+" start="+stats.rStart+
			" stop="+stats.rStop+" consumed="+(stats.matches+stats.subs+stats.ins+stats.ns)+" identity="+traced);
	}

	/** Replay against original bases to verify both coordinate axes independently. */
	private static void replay(final byte[] query, final byte[] ref, final AlignmentStats stats){
		int q=0, r=stats.rStart, matches=0, subs=0, ins=0, dels=0;
		for(byte op:stats.matchString){
			if(op=='I'){
				q++;
				ins++;
			}else if(op=='D'){
				r++;
				dels++;
			}else{
				check(q<query.length && r<ref.length,
					"Trace diagonal must remain within both original sequences");
				final boolean equal=query[q++]==ref[r++];
				check(op==(equal ? 'm' : 'S'), "Trace symbol must describe the original bases");
				if(equal){matches++;}else{subs++;}
			}
			check(q<=query.length && r<=ref.length, "Trace gaps must remain inside their corresponding axes");
		}
		check(q==query.length && r==stats.rStop+1,
			"Traceback must consume the complete query and exactly its reported reference span");
		check(matches==stats.matches && subs==stats.subs && ins==stats.ins && dels==stats.dels,
			"Replayed operation counts must agree with the emitted alignment statistics");
	}

	private static void check(final boolean valid, final String why){
		if(!valid){throw new AssertionError(why);}
	}
}
