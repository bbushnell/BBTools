package prot;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.Parse;
import shared.Timer;
import simd.Vector;

/**
 * Per-family calibration/evaluation tool for Work Package A of the per-family threshold triage
 * (plans/PER_FAMILY_THRESHOLDS_v1.md, WP-A item A1). Emits, per query, the raw stage 1-4 metrics
 * a percentile-based per-family threshold needs -- ALL filters off in both modes (no minid,
 * mincoverage, minscore, or evalue cutoff), so no distribution is truncated before it reaches
 * the calibration/evaluation statistics (WP-B).
 *
 * <p>{@code mode=own}: exactly ONE alignment per query, against its OWN true family's consensus
 * (from {@code truth=}), plus that family's stage 1-3 metrics. Feeds WP-B's B2 (per-family
 * percentile/histogram calibration over the sampled calibration members).</p>
 *
 * <p>{@code mode=shortlist}: the real production shortlist path (F4 scored against every family,
 * top {@code shortlist} selected, all of them aligned) -- one row per aligned candidate (not just
 * the true family), plus {@code rank_f4} (0-based rank among the shortlisted candidates, already
 * in F4-descending order per {@link Vector#topN}) and {@code is_true}. Feeds WP-B's B3 (threshold
 * evaluation against the 41_ sample and Ady's stratified negatives). {@code truth=} is optional
 * PER QUERY in this mode: a query absent from it (Ady's negatives have no true family by
 * definition) gets {@code is_true=0} on every candidate row rather than a crash. {@code mode=own}
 * still requires a truth entry for every query, since it IS the alignment target.</p>
 *
 * <p>The stage 1-3 scoring (composition cosine s_c, covering-set k-mer count s_k, and the fused
 * F4 ranking score) is computed by {@link ProteinSearcher#scoreFamiliesF4} -- the SAME method
 * {@link ProteinSearcher} calls in production for {@code shortlist>0} queries. There is exactly
 * one implementation of F4 (the design's implementation constraint for A1); a calibration run's
 * numbers are therefore guaranteed consistent with what the real assigner would compute.</p>
 *
 * <p>The aligner is selected by {@code aligner=}: {@code aaaligner} pins {@link
 * AAAligner#align(byte[], byte[])} (BLOSUM62, affine gaps -- the v1 assigner, plans/
 * PER_FAMILY_THRESHOLDS_v1.md sec 0; the original reproduction matched Eru's rows byte-for-byte), and
 * {@code d55} (the default for calibration) pins the D55/D56 canonical detailed aligner
 * {@link GlocalAminoLinear#align(byte[], byte[], boolean)} (query-global/reference-local
 * glocal, LINEAR gap 4/symbol, no gap-open). The {@code d55} path emits the Option-C (D60)
 * calibration schema: the raw BLOSUM score {@code rawA} (the permissive NON-FINAL prefilter
 * signal), the symmetric normalized score {@code R = 2*A/(Sq+St)} and its overlap-weighted arm
 * {@code Rov = R*overlap^0.25} (the two D54 arms), percent identity, and both span coverages --
 * the three biological acceptance cutoffs (R, identity, overlap) plus the raw-A prefilter.
 * {@code Sq}/{@code St} use the D61 convention: sum of {@code max(0, BLOSUM62 diagonal)} over
 * every residue in the inclusive reconstructed span (X's -1 diagonal counts as 0). This increases
 * the same-span self-score by the number of X residues in that span. The unzeroed
 * {@code selfScore} column separately scores the whole query. The F4
 * stage 1-3 scoring is identical across both aligners.</p>
 *
 * Both modes require a nonempty truth file. Rows from different queries can interleave.
 *
 * @author Eru, UMP45
 */
public final class FamilyCalibrationAssay{

	/**
	 * Liveness self-test hook (canonical review blocker 12 REGRESSION ONLY, script 86): when this JVM
	 * system property is set, the first worker to reach a query whose id equals its value throws inside
	 * the worker, exercising the worker-failure → finally-poison → loud-nonzero-exit path so the
	 * "never hang" guarantee is deterministically testable. {@link ProteinSearch#readFasta} validates
	 * every real structural input up front (empty/non-BLOSUM/stop-marker all rejected before the writer
	 * starts), so the explicit hook makes the worker-failure exercise deterministic. It is NOT a
	 * command-line flag (the arg parser never sees it) and is unset in every real run.
	 */
	static final String FAULT_QUERY=System.getProperty("familycalibrationassay.faultquery");

	/**
	 * Liveness self-test hook (canonical review blocker 11 REGRESSION ONLY, script 86): when set to a
	 * non-negative integer {@code k}, the spawn loop throws right AFTER starting worker index {@code k},
	 * simulating a {@link Thread#start()} failure at worker {@code k+1} while workers {@code 0..k} are
	 * already live. This deterministically exercises the {@code finally}'s
	 * join-every-started-worker-BEFORE-poison path so the "a start() failure never poisons the writer with
	 * live workers, and never hangs" guarantee (blocker 11) is testable. Like {@link #FAULT_QUERY} it is a
	 * JVM system property (the arg parser never sees it) and is unset in every real run.
	 */
	static final String FAULT_SPAWN=System.getProperty("familycalibrationassay.faultspawn");

	/**
	 * Program entry point: parses arguments, loads inputs, runs the assay, writes one TSV row
	 * per (query, family) pair per the selected mode.
	 * @param args Command-line arguments (flag=value).
	 */
	public static void main(String[] args){
		final Timer t=new Timer();
		if(args.length==0){printUsageAndExit();}

		String mode=null, queriesFile=null, truthFile=null, dbFile=null, sidecarFile=null,
			kmerSetsFile=null, out=null;
		String aligner="d55";//D60 Option-C default; aligner=aaaligner reproduces Eru's v1 rows
		String screen="none";//screen=simd exercises the ACTUAL GlocalAminoSimd Option-C prefilter + per-row parity (d55 only)
		int shortlistN=50, threads=1;
		boolean overwrite=true;

		for(String arg:args){
			final int eq=arg.indexOf('=');
			final String a=(eq<0 ? arg : arg.substring(0, eq)).toLowerCase();
			final String b=(eq<0 ? null : arg.substring(eq+1));
			if(a.equals("mode")){
				mode=(b==null ? null : b.toLowerCase());
			}else if(a.equals("queries") || a.equals("in") || a.equals("q")){
				queriesFile=b;
			}else if(a.equals("truth")){
				truthFile=b;
			}else if(a.equals("db") || a.equals("consensus") || a.equals("ref")){
				dbFile=b;
			}else if(a.equals("sidecar")){
				sidecarFile=b;
			}else if(a.equals("kmersets")){
				kmerSetsFile=b;
			}else if(a.equals("out") || a.equals("o")){
				out=b;
			}else if(a.equals("shortlist")){
				shortlistN=Integer.parseInt(b);
			}else if(a.equals("threads") || a.equals("t")){
				threads=Integer.parseInt(b);
			}else if(a.equals("overwrite") || a.equals("ow")){
				overwrite=Parse.parseBoolean(b);
			}else if(a.equals("aligner")){
				aligner=(b==null ? "d55" : b.toLowerCase());
			}else if(a.equals("screen")){
				screen=(b==null ? "none" : b.toLowerCase());
			}else if(a.equals("-h") || a.equals("--help") || a.equals("help")){
				printUsageAndExit();
			}else{
				throw new RuntimeException("Unknown argument: "+arg);
			}
		}

		if(!"own".equals(mode) && !"shortlist".equals(mode)){
			throw new RuntimeException("mode= must be 'own' or 'shortlist', got: "+mode);
		}
		if(!"d55".equals(aligner) && !"aaaligner".equals(aligner)){
			throw new RuntimeException("aligner= must be 'd55' or 'aaaligner', got: "+aligner);
		}
		final boolean d55="d55".equals(aligner);
		if(!"none".equals(screen) && !"simd".equals(screen)){
			throw new RuntimeException("screen= must be 'none' or 'simd', got: "+screen);
		}
		if("simd".equals(screen) && !d55){
			throw new RuntimeException("screen=simd requires aligner=d55 (the Option-C prefilter path).");
		}
		final boolean screenSimd="simd".equals(screen);
		// Java-8-safe SIMD enable: without AVX2 / the incubator module, simd256 is false and the screen
		// falls back to scalar for every row (still exercised, still parity-checked) -- BBTools SIMD gate.
		//
		// Enable the SIMD screen when the vector path is available. Score parity is asserted
		// for both the SIMD and scalar paths when assertions are enabled.
		// The BBTools gate keeps the scalar screen and parity check available
		// with Java 8 or when AVX2 or the incubator module is unavailable.
		if(screenSimd && Vector.simd256){shared.Shared.SIMD=true;}
		if(queriesFile==null || truthFile==null || dbFile==null || sidecarFile==null || kmerSetsFile==null || out==null){
			System.err.println("Error: queries=, truth=, db=, sidecar=, kmersets=, and out= are all required.\n");
			printUsageAndExit();
		}
		final boolean modeOwn="own".equals(mode);

		System.err.println("Loading sidecar "+sidecarFile+"...");
		final FamilyShortlistSidecar sidecar=FamilyShortlistSidecar.load(sidecarFile, dbFile, kmerSetsFile);
		System.err.println("Sidecar loaded: "+sidecar.nFamilies+" families, "+sidecar.dims+" composition dims.");

		final List<ProteinSequence> queries=ProteinSearch.readFasta(queriesFile);
		final List<ProteinSequence> targets=ProteinSearch.readFasta(dbFile);
		System.err.println("Loaded "+queries.size()+" queries and "+targets.size()+" database sequences.");
		if(targets.size()!=sidecar.nFamilies){
			throw new RuntimeException("db= has "+targets.size()+" sequences but sidecar expects "+
				sidecar.nFamilies+" -- db= does not match the family list the sidecar was built from.");
		}
		// Same per-index identity check ProteinSearcher.search() runs before shortlist scoring
		// (UMP45's review, 2026-09-03): count equality alone would silently mis-score every family
		// if db= and the sidecar disagree on family ORDER for the same count.
		//
		// Each sidecar row is indexed by database position. Verify the family ID at each
		// position before using the sidecar scores.
		// Equal row counts would also accept a permutation, silently associating
		// scores with the wrong families (UMP45 review, 2026-09-03).
		final HashMap<String, Integer> familyIndex=new HashMap<String, Integer>();
		for(int i=0; i<targets.size(); i++){
			final String tid=targets.get(i).id, sid=sidecar.repIds[i];
			if(!tid.equals(sid)){
				throw new RuntimeException("Target identity mismatch at index "+i+": db has '"+tid+
					"' but sidecar expects '"+sid+"' -- db= does not match the family order the sidecar was built from.");
			}
			familyIndex.put(tid, i);
		}

		// mode=shortlist evaluates the 41_ sample TOGETHER WITH Ady's open-set negatives (B3, plans/
		// PER_FAMILY_THRESHOLDS_v1.md sec 4) -- negatives have no true family by definition, so a
		// missing truth= entry is expected there and must NOT crash (UMP45's review, 2026-09-03: "the
		// 2,000 negatives have no family, so B3 cannot run"). mode=own still requires truth= for
		// every query since it IS the alignment target -- there is no "no true family" case for it.
		//
		// Check the named family for each loaded query with a truth entry. Shortlist
		// evaluation permits queries without truth entries so it can include negatives.
		// This supports B3 in plans/PER_FAMILY_THRESHOLDS_v1.md. In own mode the
		// truth entry supplies the required alignment target.
		final HashMap<String, String> truth=loadTruth(truthFile);
		for(ProteinSequence q:queries){
			final String fam=truth.get(q.id);
			if(fam==null){
				if(modeOwn){throw new RuntimeException("Query '"+q.id+"' has no truth= entry (required for mode=own).");}
				continue;//shortlist mode: absent truth is a real negative, not an error
			}
			if(!familyIndex.containsKey(fam)){
				throw new RuntimeException("Query '"+q.id+"'s truth family '"+fam+"' is not in db=.");
			}
		}

		final FileFormat ff=FileFormat.testOutput(out, FileFormat.TEXT, null, false, overwrite, false, false);
		final ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		final String header;
		if(d55){
			//D60 Option-C schema: rawA (prefilter) + R/Rov (two D54 arms) + pident + span coverages;
			//selfScore is the plain unzeroed metric-4b denominator (differs from R's zeroed Sq/St).
			String h=modeOwn ?
				"#query\tfamily\tLq\tLt\tmedLen\tr\ts_c\ts_k\trawA\tR\tRov\tpident\tcovq\tcovt\toverlap\tidentities\tlength\tselfScore" :
				"#query\tfamily\tLq\tLt\tmedLen\tr\ts_c\ts_k\trawA\tR\tRov\tpident\tcovq\tcovt\toverlap\tidentities\tlength\tselfScore\trank_f4\tis_true\ttrue_absent_from_top50";
			//screen=simd adds the ACTUAL GlocalAminoSimd prefilter score + the deterministic path taken.
			if(screenSimd){h=h+"\tscreen_rawA\tscreen_path";}
			header=h;
		}else{
			header=modeOwn ?
				"#query\tfamily\tLq\tLt\tmedLen\tr\ts_c\ts_k\trawScore\tselfScore\tidentity\tidentities\tlength\tqStart\tqStop\ttStart\ttStop\tbitscore" :
				"#query\tfamily\tLq\tLt\tmedLen\tr\ts_c\ts_k\trawScore\tselfScore\tidentity\tidentities\tlength\tqStart\tqStop\ttStart\ttStop\tbitscore\trank_f4\tis_true";
		}
		bsw.println(header);

		final int nQ=queries.size();
		final int nThreads=Math.max(1, threads);
		final int shortlistCap=Math.min(shortlistN, sidecar.nFamilies);
		final AtomicInteger next=new AtomicInteger(0);
		final Thread[] workers=new Thread[nThreads];
		final Throwable[] errors=new Throwable[nThreads];
		final Object writeLock=new Object();
		// bsw.start() (above) launched a NON-DAEMON writer thread. If ANY throw between here and
		// poisonAndWait escapes WITHOUT poisoning it, the JVM HANGS instead of crashing loud -- the exact
		// class the sampler was hardened against (canonical review blocker 12: a screen-parity assert, an
		// alignment exception, or an interrupted join could rethrow before poison; blocker 11: a Thread.start()
		// failure mid-spawn). So the spawn loop runs inside try; a mid-spawn failure is CAUGHT (not left to skip
		// the join); and the finally ALWAYS joins every already-started worker FIRST and only THEN poisons the
		// writer (never poisoning it while a started worker is still live), after which the first failure is
		// rethrown after that cleanup.
		//
		// Worker creation and execution share one cleanup path. Join workers before
		// stopping the non-daemon writer, then propagate the captured failure.
		// Leaving that thread alive after an exception can hang the JVM.
		// Script 86 covers worker and spawn failures (review blockers 12 and 11).
		Throwable failure=null;
		try{
			for(int w=0; w<nThreads; w++){
				final int wi=w;
				workers[w]=new Thread(){
					@Override
					public void run(){
						try{
							final ProteinSearcher.ShortlistScratch scratch=
								new ProteinSearcher.ShortlistScratch(sidecar.dims, sidecar.nFamilies, shortlistCap);
							final int[] screenOut=(screenSimd ? new int[2] : null);//reused per worker for the SIMD screen {score,end}
							int qi;
							while((qi=next.getAndIncrement())<nQ){
								final ProteinSequence q=queries.get(qi);
								//Liveness self-test hook only (FAULT_QUERY unset in real runs): throws inside the
								//worker so the finally-poison-then-loud-exit path is deterministically exercised.
								if(FAULT_QUERY!=null && FAULT_QUERY.equals(q.id)){
									throw new RuntimeException("fault-injection liveness self-test: worker throwing on query '"+q.id+"'");
								}
								//One striped SIMD profile per query (screen=simd only), scored against each candidate below.
								final GlocalAminoSimd.Profile screenProfile=(screenSimd ? GlocalAminoSimd.profile(q.enc) : null);
								final String trueFamily=truth.get(q.id);
								// -1 (never a real family index) for a negative with no truth entry --
								// is_true below (idx==trueIdx) then naturally evaluates 0 for every
								// candidate, exactly as the design calls for. mode=own always has a
								// non-null trueFamily here (validated above), so this path is unreachable
								// for it in practice.
								//
								// The negative sentinel makes every candidate false for a query without truth.
								final int trueIdx=(trueFamily==null) ? -1 : familyIndex.get(trueFamily);
								ProteinSearcher.scoreFamiliesF4(q, sidecar, scratch);
								final int selfScore=ProteinSearcher.selfScore(q);
								final StringBuilder sb=new StringBuilder();
								if(modeOwn){
									emitRow(sb, q, trueFamily, sidecar, targets, trueIdx, scratch, selfScore, -1, -1, d55, false, screenProfile, screenOut);
									synchronized(writeLock){bsw.println(sb.toString());}
								}else{
									Vector.topN(scratch.f4, scratch.topIdx.length, scratch.topIdx);
									// topN already returns indices sorted by F4 descending (Vector.topN's own
									// contract), so rank = array position -- no re-sort needed here.
									// A positive query whose true family fell out of the shortlist (never aligned)
									// is a silent TP loss; record it on every candidate row (D55/preflight) rather
									// than dropping it. -1 trueIdx (a real negative) is never "absent".
									//
									// Vector.topN orders scores descending and breaks ties by index.
									// The D55 shortlist rows flag a known true family outside the selected candidates.
									// Keeping the flag on each row makes the lost true hit visible downstream.
									final boolean trueAbsent=(trueIdx>=0) && !contains(scratch.topIdx, trueIdx);
									for(int rank=0; rank<scratch.topIdx.length; rank++){
										final int idx=scratch.topIdx[rank];
										final String fam=sidecar.repIds[idx];
										sb.setLength(0);
										emitRow(sb, q, fam, sidecar, targets, idx, scratch, selfScore, rank, idx==trueIdx ? 1 : 0, d55, trueAbsent, screenProfile, screenOut);
										synchronized(writeLock){bsw.println(sb.toString());}
									}
								}
							}
						}catch(Throwable e){errors[wi]=e;}
					}
				};
				workers[w].start();
				//Regression hook only (FAULT_SPAWN unset in real runs, blocker 11): throw AFTER starting
				//worker wi to simulate a Thread.start() failure at the NEXT worker while workers 0..wi are
				//already live -- exercising the finally's join-every-started-worker-BEFORE-poison path.
				if(FAULT_SPAWN!=null && Integer.parseInt(FAULT_SPAWN)==wi){
					throw new RuntimeException("fault-injection start-failure self-test: simulated spawn failure after worker "+wi);
				}
			}
		}catch(Throwable spawnFailure){
			// A Thread construction/start() failure mid-spawn (blocker 11): capture it as the first failure and
			// fall through to finally, which joins every ALREADY-STARTED worker before poisoning the writer, so
			// poisonAndWait never stops the non-daemon writer out from under a still-live worker.
			//
			// Save the spawn failure while the cleanup path joins workers already started.
			failure=spawnFailure;
		}finally{
			// Join every started (non-null) worker BEFORE poisoning, whether the spawn loop finished or threw.
			// A start() failure leaves later slots null (skipped); an assigned-but-never-started slot joins
			// instantly (isAlive()==false). Nested try/finally so poisonAndWait STILL runs even if the join/scan
			// section throws -- the writer is non-daemon and must never be left alive to hang the JVM.
			//
			// Join every populated worker slot before writer shutdown. An unstarted
			// thread returns from join immediately. The nested finally requests writer
			// shutdown even if joining or collecting worker failures throws.
			// An early poison can strand live producers, and skipping poison after
			// failure can leave the non-daemon writer keeping the JVM alive.
			try{
				for(Thread th:workers){
					if(th==null){continue;}
					while(true){
						try{
							th.join();
							break;
						}catch(InterruptedException e){
							if(failure==null){failure=new RuntimeException("Interrupted waiting for assay worker", e);}
						}
					}
				}
				if(failure==null){
					for(Throwable e:errors){
						if(e!=null){failure=new RuntimeException("FamilyCalibrationAssay worker thread failed", e); break;}
					}
				}
			}finally{
				// Flush and stop the non-daemon writer so it cannot keep the JVM alive.
				// TODO JCL-027-WRITESTATUS: Propagate the writer's error status before reporting success.
				bsw.poisonAndWait();
			}
		}
		if(failure!=null){
			if(failure instanceof RuntimeException){throw (RuntimeException)failure;}
			throw new RuntimeException(failure);
		}
		t.stop();
		System.err.println("Wrote calibration rows for "+nQ+" queries ("+mode+") in "+t);
	}

	/**
	 * Aligns {@code q} against family {@code famIdx}'s consensus using the selected
	 * aligner and appends one TSV row to {@code sb}.
	 *
	 * @param sb Destination (caller clears/reuses across calls on the same thread).
	 * @param q The query.
	 * @param family The family id for the output column, matching targets.get(famIdx).id.
	 * @param sidecar The loaded sidecar (for medLen).
	 * @param targets The database sequences, same order as the sidecar.
	 * @param famIdx Index of the family being scored/aligned against.
	 * @param scratch Filled scratch from {@link ProteinSearcher#scoreFamiliesF4} (compScores, sk).
	 * @param selfScore Precomputed {@code selfScore(q)} (same for every family, computed once per query).
	 * @param rank 0-based F4 rank among shortlisted candidates, or -1 in {@code mode=own} (omits the column).
	 * @param isTrue 1 if {@code famIdx} is the query's true family, 0 otherwise; ignored when {@code rank<0}.
	 * @param d55 When true, delegates to {@link #emitRowD55} (Option-C schema); otherwise the v1 AAAligner row.
	 * @param trueAbsent Whether the true family fell out of the F4 top-N, which produces the 1/0 column in D55 shortlist rows.
	 * @param screenProfile The query's GlocalAminoSimd profile for the actual Option-C screen, or null (screen=none).
	 * @param screenOut Reused {@code int[2]} scratch for the screen result, or null (screen=none).
	 */
	private static void emitRow(final StringBuilder sb, final ProteinSequence q, final String family,
			final FamilyShortlistSidecar sidecar, final List<ProteinSequence> targets, final int famIdx,
			final ProteinSearcher.ShortlistScratch scratch, final int selfScore, final int rank, final int isTrue,
			final boolean d55, final boolean trueAbsent, final GlocalAminoSimd.Profile screenProfile, final int[] screenOut){
		if(d55){emitRowD55(sb, q, family, sidecar, targets, famIdx, scratch, selfScore, rank, isTrue, trueAbsent, screenProfile, screenOut); return;}
		final ProteinSequence target=targets.get(famIdx);
		final AAAlignment aln=AAAligner.align(q.enc, target.enc);
		final int Lq=q.length(), Lt=target.length();
		final double medLen=sidecar.medLen[famIdx];
		final double r=Lq/medLen;
		final float sc=scratch.compScores[famIdx];
		final int sk=scratch.sk[famIdx];
		sb.append(q.id).append('\t').append(family).append('\t').append(Lq).append('\t').append(Lt)
			.append('\t').append(medLen).append('\t').append(r).append('\t').append(sc).append('\t').append(sk)
			.append('\t');
		if(aln==null){
			//AAAligner.align can return null (no positive-scoring local alignment) -- record the row
			//rather than silently dropping it; every candidate the design calls for gets exactly one
			//row, with NA alignment fields, so a downstream count of rows always matches expectations.
			sb.append("NA\t").append(selfScore).append("\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA");
		}else{
			sb.append(aln.rawScore).append('\t').append(selfScore).append('\t').append(aln.pident())
				.append('\t').append(aln.identities).append('\t').append(aln.length).append('\t')
				.append(aln.qStart).append('\t').append(aln.qStop).append('\t').append(aln.tStart)
				.append('\t').append(aln.tStop).append('\t').append(aln.bitscore());
		}
		if(rank>=0){sb.append('\t').append(rank).append('\t').append(isTrue);}
	}

	/**
	 * D55/D60 Option-C row for one (query, family): the D55 detailed alignment ({@link
	 * GlocalAminoLinear#align(byte[], byte[], boolean)}, never null for nonempty input) →
	 * raw BLOSUM score {@code rawA} (A), the symmetric normalized {@code R = 2*A/(Sq+St)} and its
	 * overlap-weighted arm {@code Rov = R*overlap^0.25} (the two D54 arms), percent identity, and
	 * both span coverages ({@code covq}/{@code covt}, overlap = min). {@code Sq}/{@code St} follow
	 * D61 ({@link ProteinSearcher#zeroedSelfScore}): {@code Σ max(0, Blosum62.score(x,x))} over every residue in
	 * the inclusive span (query span = full query under q-global; reference span [tStart,tStop]),
	 * so each zeroed score differs from the unzeroed score of the same span exactly by the X count.
	 * The separate {@code selfScore} column holds the unzeroed whole-query score.
	 *
	 * The row uses the shared {@link ProteinSearcher#d55Metrics} calculation.
	 */
	private static void emitRowD55(final StringBuilder sb, final ProteinSequence q, final String family,
			final FamilyShortlistSidecar sidecar, final List<ProteinSequence> targets, final int famIdx,
			final ProteinSearcher.ShortlistScratch scratch, final int selfScore, final int rank,
			final int isTrue, final boolean trueAbsent, final GlocalAminoSimd.Profile screenProfile, final int[] screenOut){
		final ProteinSequence target=targets.get(famIdx);
		final int Lq=q.length(), Lt=target.length();
		final AAAlignment aln=GlocalAminoLinear.align(q.enc, target.enc, false);//never null (unlike AAAligner)
		assert(aln!=null) : "GlocalAminoLinear.align returned null for q='"+q.id+"' on nonempty input";
		//D55/D60 Option-C metrics via the SHARED single implementation (ProteinSearcher.d55Metrics), so a
		//calibration row and the final assigner's decision use byte-identical numbers (D55MetricsSharedTest
		//pins parity). q-global geometry + the legal all-X denom==0 -> R=Rov=0 case are handled inside it.
		//scratch.d55m is the caller's reused per-thread holder (zero per-candidate allocation).
		final ProteinSearcher.D55Metrics m=scratch.d55m;
		ProteinSearcher.d55Metrics(q, target, aln, m);
		final double medLen=sidecar.medLen[famIdx];
		final double r=Lq/medLen;
		final float sc=scratch.compScores[famIdx];
		final int sk=scratch.sk[famIdx];
		sb.append(q.id).append('\t').append(family).append('\t').append(Lq).append('\t').append(Lt)
			.append('\t').append(medLen).append('\t').append(r).append('\t').append(sc).append('\t').append(sk)
			.append('\t').append(m.A).append('\t').append(m.R).append('\t').append(m.Rov).append('\t').append(aln.pident())
			.append('\t').append(m.covq).append('\t').append(m.covt).append('\t').append(m.overlap)
			.append('\t').append(aln.identities).append('\t').append(aln.length).append('\t').append(selfScore);
		if(rank>=0){sb.append('\t').append(rank).append('\t').append(isTrue).append('\t').append(trueAbsent ? 1 : 0);}
		if(screenProfile!=null){
			// ACTUAL Option-C prefilter (Sayu S3): score via GlocalAminoSimd (the SIMD kernel when
			// Shared.SIMD && Profile.fits, else the scalar fallback). PARITY: the screen score MUST equal the
			// detailed rawScore A (same recurrence, gap=4) -- a mismatch is a real defect, so crash loud.
			// screen_path is DETERMINISTIC from Shared.SIMD and Profile.fits (a pure function of qLen/rLen), so the SIMD/scalar
			// split aggregates exactly offline regardless of thread count (NOT the racy static simdCalls counters).
			//
			// The parity assertion is active when JVM assertions are enabled.
			GlocalAminoSimd.scoreOnly(screenProfile, target.enc, screenOut);
			final int screenA=screenOut[0];
			assert(screenA==m.A) : "Option-C screen vs detailed rawA parity broken: screen="+screenA+" detailed="+m.A
				+" q='"+q.id+"' fam='"+family+"'";
			final boolean simdPath=shared.Shared.SIMD && screenProfile.fits(target.enc.length);
			sb.append('\t').append(screenA).append('\t').append(simdPath ? "simd" : "scalar");
		}
	}


	/** True if {@code v} appears anywhere in {@code a} (the shortlist index array). */
	private static boolean contains(final int[] a, final int v){
		for(final int x:a){if(x==v){return true;}}
		return false;
	}

	/**
	 * Loads a 2-column {@code query<TAB>family} truth TSV (the 41_ sample's {@code truth.tsv} format).
	 *
	 * Loads a nonempty truth TSV mapping each query ID to its known family.
	 * The two columns are {@code query<TAB>family}, following the
	 * {@code truth.tsv} format from the 41_ sample.
	 */
	private static HashMap<String, String> loadTruth(final String fname){
		final HashMap<String, String> map=new HashMap<String, String>();
		final ByteFile bf=ByteFile.makeByteFile(fname, false);
		try{
			for(byte[] lineBytes=bf.nextLine(); lineBytes!=null; lineBytes=bf.nextLine()){
				if(lineBytes.length==0){continue;}
				final String line=new String(lineBytes);
				final int tab=line.indexOf('\t');
				if(tab<0){throw new RuntimeException("Malformed truth line (no tab): "+line);}
				map.put(line.substring(0, tab), line.substring(tab+1));
			}
		}finally{bf.close();}//close even on a malformed-line throw -- ByteFile can hold a reader thread/handle
		if(map.isEmpty()){throw new RuntimeException("No rows found in truth file: "+fname);}
		return map;
	}

	/** Prints usage text and exits. */
	private static void printUsageAndExit(){
		System.err.println(
			"FamilyCalibrationAssay (BBTools prot package) -- per-family threshold calibration/evaluation\n"+
			"(plans/PER_FAMILY_THRESHOLDS_v1.md, WP-A A1)\n\n"+
			"Usage: mode=own|shortlist queries=<q.faa> truth=<query_to_family.tsv> db=<consensus.fasta>\n"+
			"       sidecar=<sidecar.tsv> kmersets=<kmersets file> out=<out.tsv> [aligner=d55|aaaligner]\n"+
			"       [screen=none|simd] [shortlist=50] [threads=1]\n\n"+
			"mode=own:       one alignment per query, against its OWN true family (from truth=).\n"+
			"mode=shortlist: the real production shortlist path (F4 top-N), one row per aligned candidate,\n"+
			"                plus rank_f4 and is_true.\n"+
			"aligner=d55:      (default) the D55/D60 detailed aligner GlocalAminoLinear -- Option-C schema\n"+
			"                  (rawA, R, Rov, pident, covq, covt, overlap; + true_absent_from_top50 in shortlist).\n"+
			"aligner=aaaligner: the v1 AAAligner.align(byte[],byte[]) -- reproduces Eru's original rows.\n"+
			"screen=simd (d55 only): also score rawA through the ACTUAL GlocalAminoSimd Option-C prefilter,\n"+
			"                  emit screen_rawA + screen_path (simd/scalar), and assert per-row parity with the\n"+
			"                  detailed rawA. screen=none (default) leaves the schema unchanged.\n"+
			"All filters (minid/mincoverage/minscore/evalue) are OFF in both modes by design -- no\n"+
			"distribution is truncated (plans/PER_FAMILY_THRESHOLDS_v1.md sec 0).\n");
		System.exit(0);
	}
}
