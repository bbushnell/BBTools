package test.prok;

import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;

import dna.GeneticCode;
import prok.CallGenes;
import prok.FrameStats;
import prok.GeneCaller;
import prok.GeneCallerPathPolicy;
import prok.GeneCallerPathTrace;
import prok.GeneModel;
import prok.LengthE1Policy;
import prok.Orf;
import prok.ProkObject;
import prok.R4StartChooser;

/**
 * Finite coupling checks for the public/private caller merge.
 * The no-argument case runs without biological resources.
 * Run on the complete merged Dori build in a fresh JVM with {@code -ea} and
 * {@code -Dbbtools.diagnostic.minorStartMultiplier=0.5}. Temporary chooser files are synthetic.
 * Separate fresh-JVM frontend checks use {@code fixedpathguard=off} and {@code fixedpathguard=on},
 * with the ordinary {@code model.pgm} resource available. They do not open a model or run calling.
 * This does not establish corpus parity, performance, or release-default adoption.
 *
 * Checks caller path selection, pruning and saved-path replay using synthetic ORFs.
 * The no-argument case writes its own temporary chooser network and normalization data.
 * The frontend cases exercise the caller constructor and replay guards with assertions enabled.
 * @author Brian Bushnell, Fischl
 */
public final class CallGenesMergedPolicyTest {

	/** Restore every changed mutable global even if a finite witness fails. */
	public static void main(final String[] args)throws Exception{
		if(args.length==1 && (args[0].equals("fixedpathguard=off") || args[0].equals("fixedpathguard=on"))){
			checkFrontEndReplay(args[0].endsWith("=on"));
			return;
		}
		check(args.length==0, "Use no arguments, fixedpathguard=off, or fixedpathguard=on");
		check(CallGenesMergedPolicyTest.class.desiredAssertionStatus(), "Run finite caller checks with -ea");
		try(Globals saved=new Globals()){
			setNativeConstants(saved);
			checkBits(0.5f, minorMultiplier(), "Use the documented fresh-JVM nonunit minor-start setting");
			checkCodingPaths(saved);
			checkRnaPaths(saved);
			checkOverlapLimits(saved);
			checkOrdinaryDispatch(saved);
			checkPruning(saved);
			checkSavedReplay(saved);
		}
		System.out.println("CALLGENES_MERGED_POLICY_PASS checks="+checks+" dp_edges="+dpEdges+
			" minor_start_multiplier="+minorMultiplier());
	}

	/** The real CLI parser must reject enabled length-e1 before fixed replay can discard its policy.
	 * Run each control in its own JVM: CallGenes construction deliberately configures process globals. */
	private static void checkFrontEndReplay(final boolean enabled)throws Exception{
		check(CallGenesMergedPolicyTest.class.desiredAssertionStatus(), "Run frontend guard checks with -ea");
		final Path input=Files.createTempFile("merged-policy-guard-", ".fa");
		try{
			Files.write(input, ">guard\nATGAAATAA\n".getBytes(StandardCharsets.US_ASCII));
			final CallGenes owner=new CallGenes(new String[]{"in="+input, "out=null", "cdsonly=t",
				"trnaalign=f", "trnaboundarynet=f", "tax=f", "passes=1", "annotation=off", "t=1",
				"lengthe1="+enabled, "e1short=0.25", "e1long=0.5", "e1l1=99", "e1l2=101"});
			check(owner.lengthE1Policy().enabled==enabled, "The actual constructor must retain the requested length policy");
			if(enabled){
				rejectFrontEndReplay(()->owner.requireFixedPathMode());
				rejectFrontEndReplay(()->owner.newFixedPathReplayCaller());
			}else{owner.requireFixedPathMode();}
			System.out.println("CALLGENES_FIXED_PATH_GUARD_PASS length_e1="+enabled);
		}finally{Files.deleteIfExists(input);}
	}

	/** A missing initialized model or any unrelated failure must not masquerade as policy rejection. */
	private static void rejectFrontEndReplay(final Action action)throws Exception{
		try{action.run();}catch(IllegalArgumentException expected){
			check(expected.getMessage().startsWith("Bound path replay requires ") &&
				expected.getMessage().contains("length-e1"), "Wrong frontend rejection: "+expected);
			return;
		}
		throw new AssertionError("Fixed replay accepted enabled length-e1 before native initialization");
	}

	/** Explicit scalar values isolate edge geometry from accidental JVM configuration. */
	private static void setNativeConstants(final Globals saved)throws Exception{
		saved.set(Orf.class, "e1", 0.35f);
		saved.set(Orf.class, "e2", 0.5f);
		saved.set(Orf.class, "e3", 0.1f);
		saved.set(Orf.class, "f1", 0.08f);
		saved.set(Orf.class, "f2", 0.02f);
		saved.set(Orf.class, "f3", 0.09f);
		saved.set(GeneModel.class, "kInnerCDS", 6);
		for(String name:new String[]{"p0","p1","p2","p3","p4","p5","p6","q1","q2","q3","q4","q5"}){
			saved.set(GeneCaller.class, name, 0f);
		}
		saved.set(GeneCaller.class, "lookbackPlus", 70);
		saved.set(GeneCaller.class, "lookbackMinus", 25);
	}

	/** Real findPath dispatch must propagate CDS geometry through every retained start-score route. */
	private static void checkCodingPaths(final Globals saved)throws Exception{
		for(int route=0; route<3; route++){
			for(int previousStrand=0; previousStrand<2; previousStrand++){
				for(int strand=0; strand<2; strand++){
					for(int overlap:new int[]{37,299}){
						float original=0;
						for(int variant=0; variant<2; variant++){
							final double power=variant==0 ? 2.5 : 2.25;
							final int offset=variant==0 ? 50 : 7;
							final double penalty=variant==0 ? 2 : 1.5;
							pairPolicy(saved, 400, 400, power, offset, penalty);
							final Orf previous=node(0, 398, previousStrand, 0, ProkObject.CDS);
							final Orf next=node(399-overlap, 698-overlap, strand, 1, ProkObject.CDS);
							startPolicy(next, route);
							final float expected=expectedScore(next, overlap, route, power, offset, penalty, 0);
							final EdgeTrace trace=path(previous, next, variant==0);
							checkBits(expected, trace.overlapScore, "Actual DP edge must retain the complete start policy");
							checkBits(PREVIOUS_SCORE+expected, next.pathScore(previousStrand),
								"The selected predecessor state must use the same score as the trace");
							check(next.prev(previousStrand)==previous, "Both predecessor directions must select the tested edge");
							check((expected<0)==(overlap==299), "Witnesses must reach both positive and negative residual branches");
							check(trace.selected==(expected>0 ? 2 : 1), "A negative incoming score must leave the predecessor as the best endpoint");
							if(variant==0){original=trace.overlapScore;}
							else{check(original!=trace.overlapScore, "The nondefault pair geometry must actually affect the CDS edge");}
							// The public predecessor-unspecified API retains its historical geometry.
							next.tailCascadeOppositePenalty=3.5f;
							checkBits(expectedScore(next, overlap, route, 2.5, 50, 2, 3.5f),
								GeneCaller.proteinAwareScore(next, overlap), "Standalone score API must not assume a CDS predecessor");
							checkBits(next.orfScore-3.5f, GeneCaller.proteinAwareScore(next, 0),
								"Zero overlap uses cached root score and subtracts the separate penalty once");
						}
					}
				}
			}
		}
	}

	/** Neither endpoint involving generic or named RNA may acquire CDS-specific limits or arithmetic. */
	private static void checkRnaPaths(final Globals saved)throws Exception{
		for(int previousType:new int[]{ProkObject.CDS,ProkObject.RNA,ProkObject.r5S}){
			for(int type:new int[]{ProkObject.CDS,ProkObject.RNA,ProkObject.r5S}){
				if(previousType==ProkObject.CDS && type==ProkObject.CDS){continue;}
				for(int previousStrand=0; previousStrand<2; previousStrand++){
					for(int strand=0; strand<2; strand++){
						float score=0, proposed=0;
						for(int variant=0; variant<2; variant++){
							pairPolicy(saved, variant==0 ? -1 : 0, variant==0 ? -1 : 0,
								variant==0 ? 2.5 : 1.25, variant==0 ? 50 : 700, variant==0 ? 2 : 3);
							final Orf previous=node(0, 398, previousStrand, 0, previousType);
							final Orf next=node(362, 661, strand, 1, type);
							final int route=type==ProkObject.CDS ? 2 : 0;
							startPolicy(next, route);
							final float expected=type==ProkObject.RNA ? next.orfScore :
								expectedScore(next, 37, route, 2.5, 50, 2, 0);
							final EdgeTrace trace=path(previous, next, false);
							checkBits(expected, trace.overlapScore, "Mixed edges must retain the published incoming-feature score");
							check(trace.selected==(expected>0 ? 2 : 1), "Mixed-edge selection must follow its unchanged score");
							if(variant==0){score=trace.overlapScore; proposed=trace.proposedScore;}
							else{
								checkBits(score, trace.overlapScore, "CDS-only controls must not change any mixed edge score");
								checkBits(proposed, trace.proposedScore, "CDS-only controls must not change a mixed path proposal");
							}
						}
					}
				}
			}
		}
	}

	/** Exercise inclusive limits, both pair overrides, same-frame exclusion and the widened fallback. */
	private static void checkOverlapLimits(final Globals saved)throws Exception{
		for(int previousStrand=0; previousStrand<2; previousStrand++){
			for(int strand=0; strand<2; strand++){
				for(int type:new int[]{ProkObject.CDS,ProkObject.RNA,ProkObject.r5S}){
					pairPolicy(saved, -1, -1, 2.5, 50, 2);
					final Orf previous=node(0, 150, previousStrand, 0, ProkObject.CDS);
					final Orf next=node(100, 400, strand, 1, type);
					check(next.isValidPrev(previous, Integer.MAX_VALUE), "Common overlap addition must widen before it can overflow");
					check(!next.isValidPrev(previous, 50) && next.isValidPrev(previous, 51),
						"Inclusive 51bp overlap must be rejected at50 and admitted at51");
					pairPolicy(saved, previousStrand==strand ? 50 : 0, previousStrand==strand ? 0 : 50, 2.5, 50, 2);
					check(next.isValidPrev(previous, 51)==(type!=ProkObject.CDS), "Only the applicable CDS pair limit overrides common geometry");
					pairPolicy(saved, previousStrand==strand ? 51 : 0, previousStrand==strand ? 0 : 51, 2.5, 50, 2);
					check(next.isValidPrev(previous, 51), "The correct strand-specific inclusive override must admit51");
				}
			}
		}
		pairPolicy(saved, Integer.MAX_VALUE, Integer.MAX_VALUE, 2.5, 50, 2);
		check(!node(100, 400, 0, 0, ProkObject.CDS).isValidPrev(node(0, 150, 0, 0, ProkObject.CDS), 51),
			"Even unlimited CDS overlap must retain same-strand same-frame exclusion");
	}

	/**
	 * Ordinary DP uses effective per-strand caps when the values are installed before construction.
	 * Checks same-strand and opposite-strand overlap limits. A limit equal to the ordinary
	 * same-strand limit keeps the default predecessor loop. Raising that limit changes which
	 * edges are admitted while preserving scores on admitted edges.
	 */
	private static void checkOrdinaryDispatch(final Globals saved)throws Exception{
		for(final int sameLimit:new int[]{80,240}){
			pairPolicy(saved, sameLimit, 110, 2.5, 50, 2);
			final GeneCaller caller=caller(LengthE1Policy.OFF);
			check(field(GeneCaller.class, "customCdsSameStrand").getBoolean(caller)==(sameLimit!=80),
				"An equal same-strand override must leave the default predecessor loop selected");
			check(!field(GeneCaller.class, "customCdsOppositeStrand").getBoolean(caller),
				"An equal opposite-strand override must leave the default predecessor loop selected");
			for(int strand=0; strand<2; strand++){
				for(int previousStrand=0; previousStrand<2; previousStrand++){
					final int limit=previousStrand==strand ? sameLimit : 110;
					for(final int overlap:new int[]{90,111}){
						final Orf previous=node(0, 398, previousStrand, 0, ProkObject.CDS);
						final Orf next=node(399-overlap, 698-overlap, strand, 1, ProkObject.CDS);
						final boolean admitted=overlap<=limit;
						final EdgeTrace trace=path(caller, previous, next, true, admitted);
						if(admitted){
							checkBits(expectedScore(next, overlap, 0, 2.5, 50, 2, 0), trace.overlapScore,
								"Changing the CDS cap must preserve the default score on an admitted CDS edge");
						}
					}
				}
			}
		}
	}

	/** A four-start group distinguishes the original cutoff from its two-start post-choice recalculation. */
	private static void checkPruning(final Globals saved)throws Exception{
		final Path dir=Files.createTempDirectory("merged-policy-");
		final Path model=dir.resolve("constant.bbnet"), normalizer=dir.resolve("identity.tsv");
		try{
			final StringBuilder net=new StringBuilder("##bbnet\n#version 1\n#concise\n#dense\n#coding A48\n#layers 2\n#dims 66 1\n#seed 1\n#edges 66\nC67 RSLOG 0");
			final StringBuilder moments=new StringBuilder();
			for(int i=0; i<66; i++){net.append(" 0"); moments.append(i).append("\tfixture\t0\t1\n");}
			net.append('\n');
			Files.write(model, net.toString().getBytes(StandardCharsets.US_ASCII));
			Files.write(normalizer, moments.toString().getBytes(StandardCharsets.US_ASCII));
			final R4StartChooser chooser=new R4StartChooser(R4StartChooser.Mode.CHOOSE_START_ONLY,
				R4StartChooser.Arm.SCALAR66, model.toString(), normalizer.toString());
			for(int strand=0; strand<2; strand++){
				pruningPolicy(saved, -1, -1, 0);
				final ArrayList<Orf> all=split(strand, null, new ChoiceRows());
				check(all.size()==4 && codingStart(all.get(0))==30, "Synthetic native winner must be the second GTG start");
				pruningPolicy(saved, -1, -1, 3);
				final ArrayList<Orf> ranked=split(strand, null, new ChoiceRows());
				check(ranked.size()==2, "Four starts with floor0/divisor3 retain inclusive ranks0 and1");
				compareSoftPruning(all, ranked, 1);
				pruningPolicy(saved, 0.9f, -1, 0);
				final ArrayList<Orf> relative=split(strand, null, new ChoiceRows());
				check(relative.size()>0 && relative.size()<4, "Relative-score witness must prune a real alternative");
				compareSoftPruning(all, relative, Integer.MAX_VALUE);
				pruningPolicy(saved, -1, 0.1f, 0);
				final ArrayList<Orf> startFiltered=split(strand, null, new ChoiceRows());
				check(startFiltered.size()==1, "Relative-start witness keeps only the high-start-score GTG candidate");
				compareSoftPruning(all, startFiltered, Integer.MAX_VALUE);
				pruningPolicy(saved, -1, -1, 0);
				final ChoiceRows before=new ChoiceRows();
				final ArrayList<Orf> unpruned=split(strand, chooser, before);
				check(before.choice!=null && before.choice.applied && before.choice.groupSize==4 &&
					before.choice.selectedNativeOrdinal==0 && unpruned.size()==2,
					"Actual constant-output chooser must retain its first start beside a distinct native winner");
				pruningPolicy(saved, -1, -1, 3);
				final ChoiceRows after=new ChoiceRows();
				final ArrayList<Orf> collapsed=split(strand, chooser, after);
				check(after.choice!=null && after.choice.applied && after.choice.selectedStartLeft==before.choice.selectedStartLeft,
					"Rank pressure must not alter the chooser decision before collapse");
				check(collapsed.size()==1 && codingStart(collapsed.get(0))==30,
					"Two retained starts require recalculated cutoff0; the old four-start cutoff would leave two");
				compareSoftPruning(unpruned, collapsed, 0);
			}
		}finally{
			Files.deleteIfExists(model); Files.deleteIfExists(normalizer); Files.deleteIfExists(dir);
		}
	}

	/** Saved-node orientation and native replay are valid, while uncaptured score policies must fail loudly. */
	private static void checkSavedReplay(final Globals saved)throws Exception{
		pairPolicy(saved, -1, -1, 2.5, 50, 2);
		final GeneCaller caller=caller(LengthE1Policy.OFF);
		final GeneCallerPathPolicy policy=caller.pathPolicy();
		policy.validate(policy.newCaller());
		pairPolicy(saved, 80, 110, 2.5, 50, 2);
		policy.validate(caller);
		for(int strand=0; strand<2; strand++){
			for(int flipped=0; flipped<2; flipped++){
				final Orf restored=new Orf("merge-fixture", 100, 400, strand, 2, CONTIG_LENGTH,
					flipped, ProkObject.CDS, 30, 48, true, false);
				check(restored.start==100 && restored.stop==400 && restored.strand==strand &&
					restored.frame==2 && restored.flipped()==flipped && restored.startCodon==30 &&
					restored.stopCodon==48 && restored.startTruncated && !restored.stopTruncated,
					"Saved constructor must preserve current-frame coordinates and independent biological codon metadata");
				checkBits(Orf.defaultStartOffset(), restored.nativeStartOffset(), "Saved native nodes initialize length-e1 OFF");
			}
		}
		final String[] names={"maxCdsCdsOverlapSameStrand","maxCdsCdsOverlapOppositeStrand",
			"cdsCdsOverlapLengthPower","cdsCdsOverlapOffset","cdsCdsOverlapPenaltyPower"};
		final Object[] changed={81,111,2.25,0,1.5};
		for(int i=0; i<names.length; i++){
			pairPolicy(saved, 80, 110, 2.5, 50, 2);
			saved.set(Orf.class, names[i], changed[i]);
			final GeneCaller custom=caller(LengthE1Policy.OFF);
			policy.validate(caller);
			rejectReplay(()->custom.pathPolicy(), "overlap limits");
			rejectReplay(()->policy.newCaller(), "overlap limits");
			pairPolicy(saved, 80, 110, 2.5, 50, 2);
			rejectReplay(()->custom.pathPolicy(), "overlap limits");
			policy.validate(policy.newCaller());
		}
		pairPolicy(saved, -1, -1, 2.5, 50, 2);
		final GeneCaller lengthCaller=caller(LengthE1Policy.ramp(.25f, .5f, 99, 101));
		rejectReplay(()->lengthCaller.pathPolicy(), "length-e1");
		final R4StartChooser rank=new R4StartChooser(R4StartChooser.Mode.RANK_ONLY,
			R4StartChooser.Arm.SCALAR66, null, null);
		caller.setR4StartChooser(rank, .5);
		rejectReplay(()->caller.pathPolicy(), "chooser");
		caller.setR4StartChooser(null, .5);
		policy.validate(caller);
	}

	/** Saved metadata eliminates dummy sequence allocation from the actual path API. */
	private static Orf node(final int start, final int stop, final int strand, final int frame, final int type){
		final Orf node=new Orf("merge-fixture", start, stop, strand, frame, CONTIG_LENGTH,
			strand, type, 30, 48, false, false);
		node.startScore=.61f; node.stopScore=.53f; node.kmerScore=node.length()*.73f;
		node.proteinBonus=-7.25f; node.orfScore=7;
		return node;
	}

	/** Bind only the retained primitive start policy; no fabricated family assignment is needed. */
	private static void startPolicy(final Orf node, final int route)throws Exception{
		field(Orf.class, "headStartMultiplier").setDouble(node, route==0 ? 1 : 1.75);
		field(Orf.class, "headStartOffset").setFloat(node, route==2 ? .42f : Orf.defaultStartOffset());
		field(Orf.class, "headStartPower").setDouble(node, route==2 ? .875 : .5);
		field(Orf.class, "headStartScale").setDouble(node, route==2 ? .25 : 1);
	}

	/** Independent expansion uses literal fixture constants, then preserves the float composition boundaries. */
	private static float expectedScore(final Orf node, final int overlap, final int route,
			final double lengthPower, final int overlapOffset, final double penaltyPower,
			final float oppositePenalty)throws Exception{
		final float floor=Math.max(.08f, (route==2 ? .42f : .35f)+node.startScore);
		double start=(route==2 ? Math.pow(floor, .875) : Math.sqrt(floor))*(route==0 ? 1 : 1.75);
		if(route==2){start*=.25;}
		final double stop=Math.sqrt(Math.max(.02f, .5f+.35f*node.stopScore));
		final float mean=node.kmerScore/(node.length()-6-2);
		final double inner=4*Math.pow(Math.max(.09f, .1f+mean), 2.2);
		double raw=.1*start*stop*inner*(Math.pow(node.length()-overlap, lengthPower)-
			Math.pow((double)overlap+overlapOffset, penaltyPower));
		if(raw>0){raw=Math.sqrt(raw);}
		float result=(float)raw;
		if(result>0 && node.type==ProkObject.CDS && !node.startTruncated){result*=minorMultiplier();}
		result+=node.proteinBonus;
		return result-oppositePenalty;
	}

	/** Both sequence and saved-length entrypoints must expose the same evaluated and selected edge. */
	private static EdgeTrace path(final Orf previous, final Orf next, final boolean sequenceApi)throws Exception{
		return path(caller(LengthE1Policy.OFF), previous, next, sequenceApi, true);
	}

	private static EdgeTrace path(final GeneCaller caller, final Orf previous, final Orf next,
			final boolean sequenceApi, final boolean admitted){
		previous.orfScore=PREVIOUS_SCORE;
		final EdgeTrace trace=new EdgeTrace(previous, next);
		caller.setPathObserver(trace);
		@SuppressWarnings("unchecked")
		final ArrayList<Orf>[] frames=new ArrayList[6];
		for(int i=0; i<frames.length; i++){frames[i]=new ArrayList<Orf>();}
		frames[previous.strand*3+previous.frame].add(previous);
		frames[next.strand*3+next.frame].add(next);
		final ArrayList<Orf> selected=sequenceApi ? caller.findPath(frames, new byte[CONTIG_LENGTH]) :
			caller.findPath(frames, CONTIG_LENGTH);
		check(trace.edges==(admitted ? 1 : 0) && selected.size()==trace.selected && selected.get(0)==previous &&
			(selected.size()==1 || selected.size()==2 && selected.get(1)==next),
			"The two-node graph must respect its expected edge admission and selected path");
		if(admitted){
			checkBits(trace.proposedScore, next.pathScore(previous.strand), "Diagnostic proposal must equal the committed predecessor state");
			dpEdges++;
		}else{
			check(selected.size()==1 && next.prev(previous.strand)==null,
				"A rejected edge must leave the predecessor as the sole selected node");
		}
		return trace;
	}

	/** Ordinary model with a stronger G-start; no family resources or learned networks are involved. */
	private static GeneCaller caller(final LengthE1Policy policy){
		final GeneModel model=new GeneModel(false);
		model.statsCDS.setInner(1, 3);
		model.statsCDS.setStart(1, 1, 0);
		model.statsCDS.setStop(1, 1, 0);
		for(FrameStats stats:new FrameStats[]{model.statsCDS.inner,model.statsCDS.start,model.statsCDS.stop}){
			for(float[] row:stats.probs){Arrays.fill(row, 1);}
		}
		model.statsCDS.start.probs[0][2]=4;
		final GeneCaller caller=new GeneCaller(30, 80, 110, -1, -1, -1, -1, -1,
			model, GeneticCode.forTable(11), policy);
		caller.setStartLimit(36);
		return caller;
	}

	/** Execute real admission, optional chooser collapse, reranking and final pruning on both strands. */
	@SuppressWarnings("unchecked")
	private static ArrayList<Orf> split(final int strand, final R4StartChooser chooser, final ChoiceRows rows)throws Exception{
		final byte[] bases=new byte[600];
		Arrays.fill(bases, (byte)'A');
		for(int start:new int[]{0,30,60,90}){
			bases[start]=(byte)(start==30 ? 'G' : 'A'); bases[start+1]='T'; bases[start+2]='G';
		}
		bases[597]='T'; bases[598]='A'; bases[599]='A';
		final GeneCaller caller=caller(LengthE1Policy.OFF);
		caller.setHeadStartCandidateObserver(rows);
		if(chooser!=null){caller.setR4StartChooser(chooser, .5); caller.setR4KeepNativeStart(true);}
		final Orf parent=new Orf("starts", 0, 599, strand, 0, bases, false, ProkObject.CDS, false, false);
		final Method split=method(GeneCaller.class, "breakOrf", Orf.class, byte[].class, Object.class);
		final ArrayList<Orf> result=(ArrayList<Orf>)split.invoke(caller, parent, bases, null);
		check(rows.candidates==4, "The rank fixture must enumerate exactly four starts before filtering");
		return result;
	}

	/**
	 * Diagnostic soft-pruning must identify exactly the candidates removed by the actual caller.
	 * Computes the three group cutoffs from the candidates before pruning, then invokes
	 * the caller's pruning predicate for each rank. Survivors are matched by start,
	 * stop and strand across the two runs.
	 */
	private static void compareSoftPruning(final ArrayList<Orf> before, final ArrayList<Orf> after,
			final int cutoff)throws Exception{
		check(before.size()>after.size(), "Diagnostic comparison requires an actual removed candidate");
		Orf bestStart=before.get(0);
		for(Orf node:before){if(node.startScore>bestStart.startScore){bestStart=node;}}
		final Orf best=before.get(0);
		final Method orfCutoffMethod=method(GeneCaller.class, "relativeOrfCutoff", Orf.class, float.class, float.class);
		final Method startCutoffMethod=method(GeneCaller.class, "relativeStartCutoff", Orf.class, float.class);
		final float orfCutoff=(Float)orfCutoffMethod.invoke(null, best,
			field(GeneCaller.class, "relativeOrfScoreFraction").getFloat(null),
			field(GeneCaller.class, "relativeOrfScoreOffset").getFloat(null));
		final float startCutoff=(Float)startCutoffMethod.invoke(null, bestStart,
			field(GeneCaller.class, "relativeStartScoreMargin").getFloat(null));
		final float codingCutoff=best.kmerScore*field(GeneCaller.class, "relativeStartCodingFactor").getFloat(null);
		final Method soft=method(GeneCaller.class, "softPruned", Orf.class, int.class, int.class, Orf.class,
			float.class, float.class, float.class);
		final GeneCaller caller=caller(LengthE1Policy.OFF);
		for(int rank=0; rank<before.size(); rank++){
			final Orf node=before.get(rank);
			boolean retained=false;
			for(Orf survivor:after){retained|=node.start==survivor.start && node.stop==survivor.stop && node.strand==survivor.strand;}
			final boolean pruned=(Boolean)soft.invoke(caller, node, rank, cutoff, best, orfCutoff, startCutoff, codingCutoff);
			check(pruned!=retained, "Actual pruning and diagnostic predicate disagree at rank "+rank);
		}
	}

	/** Parent-oriented coding start for the synthetic same-stop group. */
	private static int codingStart(final Orf node){return node.strand==0 ? node.start : node.scaflen-node.stop-1;}

	private static void pairPolicy(final Globals saved, final int same, final int opposite,
			final double lengthPower, final int offset, final double penalty)throws Exception{
		saved.set(Orf.class, "maxCdsCdsOverlapSameStrand", same);
		saved.set(Orf.class, "maxCdsCdsOverlapOppositeStrand", opposite);
		saved.set(Orf.class, "cdsCdsOverlapLengthPower", lengthPower);
		saved.set(Orf.class, "cdsCdsOverlapOffset", offset);
		saved.set(Orf.class, "cdsCdsOverlapPenaltyPower", penalty);
	}

	private static void pruningPolicy(final Globals saved, final float fraction, final float margin,
			final int divisor)throws Exception{
		saved.set(GeneCaller.class, "relativeOrfScoreFraction", fraction);
		saved.set(GeneCaller.class, "relativeOrfScoreOffset", 0f);
		saved.set(GeneCaller.class, "relativeStartScoreMargin", margin);
		saved.set(GeneCaller.class, "relativeStartCodingFactor", 100f);
		saved.set(GeneCaller.class, "startRankFloor", 0);
		saved.set(GeneCaller.class, "startRankDivisor", divisor);
	}

	/** A missing guard or an unrelated exception must not count as the expected refusal. */
	private static void rejectReplay(final Action action, final String diagnostic)throws Exception{
		try{action.run();}catch(IllegalStateException expected){
			check(expected.getMessage().contains(diagnostic), "Unexpected replay refusal: "+expected);
			return;
		}
		throw new AssertionError("Replay accepted uncaptured policy: "+diagnostic);
	}

	private interface Action {void run()throws Exception;}

	/** Capture primitive edge observations from the public DP callback without rescoring them. */
	private static final class EdgeTrace implements GeneCallerPathTrace.Observer {
		EdgeTrace(final Orf previous_, final Orf next_){previous=previous_; next=next_;}
		@Override
		public void begin(String contig, int length, int candidates){
			check("merge-fixture".equals(contig) && length==CONTIG_LENGTH && candidates==2, "Trace must bind the exact two-node graph");
		}
		@Override
		public boolean candidate(long id, int start, int stop, int strand, int frame, int type,
				int stopLeft, float score, float bonus, boolean nativeMeasured, float nativeScore){return true;}
		@Override
		public void edge(long node, long predecessor, int predecessorStrand, int overlap, float predecessorScore,
				int predecessorLength, float incoming, float beforeTransitions, float proposed, int proposedLength, boolean replaces){
			check(predecessorStrand==previous.strand && overlap==previous.stop-next.start+1 && predecessorLength==1,
				"Trace must retain the actual direction, overlap and predecessor length");
			check(replaces && proposedLength==(previous.strand==next.strand ? 2 : 1), "The tested edge must replace its initial state");
			checkBits(PREVIOUS_SCORE, predecessorScore, "Predecessor root score changed");
			checkBits(predecessorScore+incoming, beforeTransitions, "Trace must report actual pre-transition arithmetic");
			checkBits(beforeTransitions, proposed, "Zero transition constants isolate overlap composition");
			edges++; overlapScore=incoming; proposedScore=proposed;
		}
		@Override
		public void window(long node, int list, int last, int best, int minimum, int visited){}
		@Override
		public void scored(long node, float plus, float minus, int plusLength, int minusLength, long plusPrev, long minusPrev){}
		@Override
		public void end(long best, float score, int selected_){
			check(selected_==1 || selected_==2, "The finite graph has exactly two possible nonempty paths");
			selected=selected_;
		}
		final Orf previous, next;
		int edges, selected;
		float overlapScore, proposedScore;
	}

	/** Count actual admission and capture the public chooser event before post-choice pruning. */
	private static final class ChoiceRows implements GeneCaller.HeadStartCandidateObserver {
		@Override
		public void candidate(final GeneCaller.HeadStartCandidateEvent event){candidates++;}
		@Override
		public boolean needsR4StartChoiceDiagnostics(){return true;}
		@Override
		public void r4StartChoice(final GeneCaller.R4StartChoiceEvent event){
			check(choice==null, "One synthetic stop must emit only one chooser event");
			choice=event;
		}
		int candidates;
		GeneCaller.R4StartChoiceEvent choice;
	}

	/** Test-only access avoids expanding production APIs for parameter fixtures. */
	private static Field field(final Class<?> owner, final String name)throws Exception{
		final Field field=owner.getDeclaredField(name); field.setAccessible(true); return field;
	}

	private static Method method(final Class<?> owner, final String name, final Class<?>... args)throws Exception{
		final Method method=owner.getDeclaredMethod(name, args); method.setAccessible(true); return method;
	}

	private static float minorMultiplier()throws Exception{return field(GeneCaller.class, "MINOR_START_MULTIPLIER").getFloat(null);}

	private static void checkBits(final float expected, final float observed, final String why){
		check(Float.isFinite(expected) && Float.isFinite(observed) &&
			Float.floatToRawIntBits(expected)==Float.floatToRawIntBits(observed), why+": expected="+expected+" observed="+observed);
	}

	private static void check(final boolean condition, final String why){
		if(!condition){throw new AssertionError(why);}
		checks++;
	}

	/** Reflective writes retain the original object once; close restores it even after assertions fail. */
	private static final class Globals implements AutoCloseable {
		void set(final Class<?> owner, final String name, final Object value)throws Exception{
			final Field field=field(owner, name);
			if(!values.containsKey(field)){values.put(field, field.get(null));}
			field.set(null, value);
		}
		@Override
		public void close()throws Exception{
			for(Map.Entry<Field,Object> entry:values.entrySet()){entry.getKey().set(null, entry.getValue());}
		}
		final LinkedHashMap<Field,Object> values=new LinkedHashMap<Field,Object>();
	}

	private static final int CONTIG_LENGTH=1000;
	private static final float PREVIOUS_SCORE=10000000f;
	private static int checks, dpEdges;
}
