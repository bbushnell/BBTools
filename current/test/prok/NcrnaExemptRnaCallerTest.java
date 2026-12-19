package test.prok;

import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.Locale;

import dna.GeneticCode;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.CallGenes;
import prok.GeneCaller;
import prok.GeneModel;
import prok.NcrnaCdsOverlapPolicy;
import prok.NcrnaCdsOverlapPolicy.CdsEnd;
import prok.NcrnaCdsOverlapPolicy.Containment;
import prok.NcrnaCdsOverlapPolicy.Strand;
import prok.NcrnaFamily;
import prok.NcrnaScavenger;
import prok.Orf;
import prok.ProkObject;
import prok.StopTailCascadeResources;
import prok.StopTailCascadeSupport;
import prot.FamilyTailCascade.Assignment;
import shared.Shared;
import stream.Read;

/** Enabled GeneCaller integration with a synthetic accepted RNA and real CDS search.
 * @author Brian, Raiden
 */
public final class NcrnaExemptRnaCallerTest {

	public static void main(final String[] args) throws Exception {
		final PreParser pp=new PreParser(args, NcrnaExemptRnaCallerTest.class, false);
		try{
			final Parser parser=new Parser();
			for(String arg : pp.args){
				final String[] words=Parse.splitOnFirst(arg, '=');
				check(parser.parse(arg, words[0].toLowerCase(Locale.ROOT), words[1]), "Use standard fixture output and thread options");
			}
			check(parser.out1!=null && parser.in1==null && parser.in2==null, "Supply a fresh fixture root with out=");
			final Path root=Files.createDirectory(Paths.get(parser.out1));
			Shared.setThreads(1);
			check(GeneCaller.ncrnaFamilies.isEmpty(), "The integration fixture runs in a fresh caller JVM");
			ProkObject.callCDS=true;
			ProkObject.calltRNA=ProkObject.call5S=ProkObject.call16S=ProkObject.call23S=ProkObject.call18S=false;
			final byte[] peptide=peptide();
			final Method encode=StopTailCascadeStructuralTest.class.getDeclaredMethod("dna", byte[].class);
			encode.setAccessible(true);
			final byte[] coding=(byte[])encode.invoke(null, (Object)peptide);
			final byte[] contig=new byte[3*GAP+2*coding.length];
			Arrays.fill(contig, (byte)'N');
			System.arraycopy(coding, 0, contig, GAP, coding.length);
			System.arraycopy(coding, 0, contig, 2*GAP+coding.length, coding.length);
			final Path manifest=StopTailCascadeStructuralTest.writeInformationResources(root.resolve("tail"), peptide, true);
			final StopTailCascadeResources resources=StopTailCascadeResources.readStructural(manifest.toString(), "unmeasured");
			try(StopTailCascadeSupport support=resources.loadSupportWithOverrides(1, 50, 3, 0)){
				integration(contig, coding.length, support);
			}
			pp.outstream.println("NCRNA_EXEMPT_RNA_CALLER_TEST_PASS");
		}finally{Shared.closeStream(pp.outstream);}
	}

	private static byte[] peptide(){
		final String amino="ACDEFGHIKLMNPQRSTVWY";
		final byte[] residues=new byte[100];
		residues[0]='M';
		for(int i=1; i<residues.length; i++){residues[i]=(byte)amino.charAt((i*7+i/20)%20);}
		return residues;
	}

	private static void integration(final byte[] contig, final int codingLength, final StopTailCascadeSupport support) throws Exception {
		final GeneticCode code=GeneticCode.forTable(11);
		final GeneModel model=new GeneModel(true, code);
		final GeneCaller control=caller(model, code, support);
		final ArrayList<Orf> baseline=control.callGenes(read(contig), model, true);
		final Orf first=atStop(baseline, GAP+codingLength-1);
		final Orf second=atStop(baseline, 2*(GAP+codingLength)-1);
		check(first!=null && second!=null && assigned(first),
			"The native control must select both literal coding runs with supported evidence on the evicted stop");
		final KnownRna scavenger=new KnownRna(FAMILY, FORBID_OVERLAP, first.start()+6, first.start()+29);
		try{
			final GeneCaller enabled=caller(model, code, support, scavenger);
			final Read input=read(contig);
			final ArrayList<Orf> finalPath=enabled.callGenes(input, model, true);
			check(Arrays.equals(input.bases, contig), "Caller must restore the borrowed contig orientation");
			verifyOutput(baseline, finalPath, scavenger.rna, input, code);
			verifyCounters(enabled, finalPath, 1);
			check(atStop(finalPath, first.stop())==null && atStop(finalPath, second.stop())!=null,
				"Exactly the targeted supported stop disappears from the selected CDS list");
			check(enabled.tailCascadeStats.retainedStops==control.tailCascadeStats.retainedStops &&
					enabled.tailCascadeStats.selected==control.tailCascadeStats.selected-1 && enabled.tailCascadeStats.evictedStops==1,
				"Tail totals must retain pre-path support and attribute the missing selected stop to eviction");
			verifyVeto(contig, first.stop(), model, code, support);
		}finally{GeneCaller.ncrnaFamilies.clear();}
	}

	private static void verifyVeto(final byte[] contig, final int cdsStop, final GeneModel model, final GeneticCode code,
			final StopTailCascadeSupport support) throws ReflectiveOperationException {
		final KnownRna absent=new KnownRna(FAMILY, FORBID_OVERLAP, -1, -1);
		final KnownRna normal=new KnownRna(BLOCKER, NcrnaCdsOverlapPolicy.NONE, cdsStop+5, cdsStop+29);
		final GeneCaller control=caller(model, code, support, absent, normal);
		final Read input=read(contig);
		final ArrayList<Orf> baseline=control.callGenes(input, model, true);
		final Orf cds=atStop(baseline, cdsStop);
		check(cds!=null && normal.rna!=null && baseline.contains(normal.rna) && cds.stop()<normal.rna.start(),
			"The control must select the supported CDS and the downstream ordinary RNA");
		verifyCounters(control, baseline, 0, 1);

		final KnownRna vetoed=new KnownRna(FAMILY, FORBID_OVERLAP, cdsStop-12, cdsStop+14);
		final KnownRna blocker=new KnownRna(BLOCKER, NcrnaCdsOverlapPolicy.NONE, normal.start, normal.stop);
		final GeneCaller enabled=caller(model, code, support, vetoed, blocker);
		final ArrayList<Orf> selected=enabled.callGenes(input, model, true);
		check(vetoed.rna!=null && cds.start()<=vetoed.rna.stop() && cds.stop()>=vetoed.rna.start() &&
				blocker.rna!=null && blocker.rna.start()<=vetoed.rna.stop() && blocker.rna.stop()>=vetoed.rna.start(),
			"The withheld RNA must intersect the CDS and the downstream ordinary RNA");
		check(!selected.contains(vetoed.rna) && selected.size()==baseline.size(),
			"The ordinary RNA veto must prevent both insertion and CDS eviction");
		for(int i=0; i<baseline.size(); i++){
			final Orf expected=baseline.get(i), actual=selected.get(i);
			check(expected.toGff().equals(actual.toGff()) &&
					Float.floatToIntBits(expected.orfScore)==Float.floatToIntBits(actual.orfScore),
				"The veto must preserve returned feature order, GFF rows and intrinsic scores");
		}
		verifyProteins(selected, baseline, input, code);
		verifyCounters(enabled, selected, 0, 1);
		check(enabled.tailCascadeStats.retainedStops==control.tailCascadeStats.retainedStops &&
				enabled.tailCascadeStats.selected==control.tailCascadeStats.selected && enabled.tailCascadeStats.evictedStops==0,
			"An RNA veto leaves all supported CDS stop totals at the control values");
	}

	private static GeneCaller caller(final GeneModel model, final GeneticCode code, final StopTailCascadeSupport support,
			final KnownRna... scavengers) throws ReflectiveOperationException {
		GeneCaller.ncrnaFamilies.clear();
		final GeneCaller caller=new GeneCaller(80, 20, 20, -999, -999, -999, -999, -999, model, code);
		// Both fixture coding segments must clear the ordinary same-strand transition cost.
		caller.setTailCascadeSupportStructural(support, 40f, true, "unmeasured", false);
		if(scavengers.length>0){
			boolean enabled=false;
			for(KnownRna scavenger : scavengers){
				final NcrnaFamily family=new NcrnaFamily(scavenger.family, null, null, new String[]{MODEL}, null, 17, 24, 0);
				field(NcrnaFamily.class, "cdsOverlapPolicy").set(family, scavenger.policy);
				GeneCaller.ncrnaFamilies.add(family);
				enabled|=scavenger.policy.enabled();
			}
			final int[] slots=new int[scavengers.length];
			Arrays.fill(slots, -1);
			field(GeneCaller.class, "ncrnaScavengers").set(caller, new ArrayList<NcrnaScavenger>(Arrays.asList(scavengers)));
			field(GeneCaller.class, "ncrnaSeedSlots").set(caller, slots);
			field(GeneCaller.class, "hasNcrnaCdsOverlapPolicy").setBoolean(caller, enabled);
		}
		return caller;
	}

	private static Read read(final byte[] contig){return new Read(contig.clone(), null, "synthetic", 0);}

	private static void verifyOutput(final ArrayList<Orf> baseline, final ArrayList<Orf> selected, final Orf rna,
			final Read input, final GeneticCode code){
		check(rna!=null && selected.contains(rna), "The enabled caller must emit the test scavenger's accepted RNA");
		final ArrayList<Orf> expected=new ArrayList<>();
		final ArrayList<String> gffs=new ArrayList<>();
		for(Orf orf : baseline){
			if(orf.stop()<rna.start() || rna.stop()<orf.start()){
				expected.add(orf);
				gffs.add(orf.toGff());
			}
		}
		check(expected.size()==baseline.size()-1, "Only one ordinary feature intersects the fixture RNA");
		final ArrayList<String> actualGffs=new ArrayList<>();
		for(Orf orf : selected){if(orf!=rna){actualGffs.add(orf.toGff());}}
		check(actualGffs.equals(gffs) && rna.toGff().contains(FAMILY),
			"Final GFF rows preserve surviving calls and omit the evicted CDS");
		verifyProteins(selected, expected, input, code);
	}

	private static void verifyProteins(final ArrayList<Orf> selected, final ArrayList<Orf> expected,
			final Read input, final GeneticCode code){
		final ArrayList<Read> actual=CallGenes.translate(input, selected, code);
		final ArrayList<Read> wanted=CallGenes.translate(input, expected, code);
		check(actual!=null && wanted!=null && actual.size()==wanted.size(), "Only surviving CDS calls can emit proteins");
		for(int i=0; i<actual.size(); i++){
			check(actual.get(i).id.equals(wanted.get(i).id) && Arrays.equals(actual.get(i).bases, wanted.get(i).bases),
				"The retained translated protein must match the control bytes");
		}
	}

	private static void verifyCounters(final GeneCaller caller, final ArrayList<Orf> selected, final long... expectedFamilies)
			throws ReflectiveOperationException {
		long cds=0, length=0, rnas=0;
		double starts=0, stops=0, inner=0;
		for(Orf orf : selected){
			if(orf.type==ProkObject.RNA){rnas++;}
			if(orf.type!=ProkObject.CDS){continue;}
			cds++;
			length+=orf.length();
			starts+=orf.startScore;
			stops+=orf.stopScore;
			inner+=orf.averageKmerScore();
		}
		final Object tracker=field(GeneCaller.class, "stCdsPass").get(caller);
		final Class<?> type=tracker.getClass();
		final long[] family=(long[])field(GeneCaller.class, "ncrnaOutByFamily").get(caller);
		check(cds==field(GeneCaller.class, "geneStartsOut").getLong(caller) &&
				field(GeneCaller.class, "rnaOut").getLong(caller)==rnas && Arrays.equals(family, expectedFamilies),
			"Final CDS, RNA and family counters must agree with the emitted list");
		check(field(type, "lengthCount").getLong(tracker)==cds && field(type, "lengthSum").getLong(tracker)==length &&
				field(type, "geneStartScoreCount").getLong(tracker)==cds && field(type, "geneStopScoreCount").getLong(tracker)==cds &&
				field(type, "geneInnerScoreCount").getLong(tracker)==cds &&
				field(type, "geneStartScoreSum").getDouble(tracker)==starts && field(type, "geneStopScoreSum").getDouble(tracker)==stops &&
				field(type, "geneInnerScoreSum").getDouble(tracker)==inner,
			"Selected CDS score and length totals must omit the evicted feature");
	}

	private static Orf atStop(final ArrayList<Orf> path, final int stop){
		for(Orf orf : path){if(orf.type==ProkObject.CDS && orf.strand()==0 && orf.stop()==stop){return orf;}}
		return null;
	}

	private static boolean assigned(final Orf orf) throws ReflectiveOperationException {
		final Assignment assignment=(Assignment)field(Orf.class, "tailCascadeAssignment").get(orf);
		return assignment!=null && assignment.assigned();
	}

	private static final class KnownRna extends NcrnaScavenger {
		KnownRna(final String family_, final NcrnaCdsOverlapPolicy policy_, final int start_, final int stop_){
			super(null, null, null, null, 17, 24, 0, 6, 1, false, 1, 0, 0, 1);
			family=family_;
			policy=policy_;
			start=start_;
			stop=stop_;
		}
		@Override
		public ArrayList<Orf> scavenge(final String name, final byte[] bases, final int strand, final ArrayList<int[]> called){
			final ArrayList<Orf> found=new ArrayList<>();
			if(strand==0 && start>=0){
				rna=new Orf(name, start, stop, strand, 0, bases, false, ProkObject.RNA);
				rna.ncrnaFamily=family;
				rna.trnaModel=MODEL;
				// The ordinary blocker must be selected under the unchanged path scoring.
				rna.orfScore=45;
				if(policy.enabled()){
					try{
						final Class<?> grant=Class.forName("prok.NcrnaExemptRnaSelection$Grant");
						final Constructor<?> ctor=grant.getDeclaredConstructor(NcrnaCdsOverlapPolicy.class, String.class);
						ctor.setAccessible(true);
						field(Orf.class, "cdsOverlapGrant").set(rna, ctor.newInstance(policy, MODEL));
					}catch(ReflectiveOperationException failure){throw new AssertionError(failure);}
				}
				found.add(rna);
			}
			return found;
		}
		final int start, stop;
		final NcrnaCdsOverlapPolicy policy;
		Orf rna;
	}

	private static Field field(final Class<?> type, final String name) throws ReflectiveOperationException {
		final Field field=type.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}
	private static void check(final boolean ok, final String why){if(!ok){throw new AssertionError(why);}}
	private static final int GAP=90;
	private static final String FAMILY="synthetic_fixture", BLOCKER="synthetic_blocker", MODEL="literal";
	private static final NcrnaCdsOverlapPolicy FORBID_OVERLAP=new NcrnaCdsOverlapPolicy(EnumSet.noneOf(Strand.class),
		EnumSet.allOf(CdsEnd.class), EnumSet.allOf(Containment.class));
}
