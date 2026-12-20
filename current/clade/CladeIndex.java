package clade;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.FutureTask;

import ddl.DDLIndexBase;
import ddl.DDLRecord;
import parse.Parse;
import prok.GeneCaller;
import shared.Shared;
import tax.TaxTree;

public class CladeIndex implements Cloneable {

	public CladeIndex(Collection<Clade> coll) {
		for(Clade c : coll) {add(c);}
		sort();
	}
	
	private void sort() {
		for(ArrayList<Clade> list : gcDex) {
			if(list!=null) {Shared.sort(list);}
		}
	}

	public CladeIndex clone() {
		CladeIndex ci=null;
		try {
			ci = (CladeIndex) super.clone();
		} catch (CloneNotSupportedException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
		ci.comparisons=ci.slowComparisons=ci.sketchComparisons=0;//[clade/CladeIndex#001] FIXED - was missing sketchComparisons (a counter added later than the other two). clone() is per-thread (CladeSearcher:1011) and all three are summed back into the parent (CladeSearcher:969-971) for the stats line (530); a clone inheriting a nonzero parent sketchComparisons would over-count by ~N-threads. Latent today (parent counters are 0 at spawn, single search pass) and the only consequence is a wrong stat -- but the reset must be consistent. NOTE: shallow clone deliberately SHARES the read-only gcDex/cladeMap/ddlIndex; only the mutable per-thread counters are reset.
		return ci;
	}

	public static CladeIndex loadIndex(String... ref) {
		return loadIndex(Arrays.asList(ref));
	}

	public static CladeIndex loadIndex(Collection<String> ref) {
		CladeLoader loader=new CladeLoader();
		ConcurrentHashMap<Integer, Clade> map=loader.load(ref, null);
		CladeIndex index=new CladeIndex(map.values());
		if(USE_SKETCHES){
			index.cladeMap=map;
		}
		return index;
	}

	public static boolean parse(String arg, String a, String b) {
		if(a.equals("steps") || a.equals("maxsteps")){
			maxSteps=Integer.parseInt(b);
		}else if(a.equals("maxk") || a.equals("kmax")){
			Comparison.maxK=Clade.MAXK=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("callSSU") || a.equalsIgnoreCase("ssu")){
			Clade.callSSU=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("ssuindex")){
			USE_SSU_INDEX=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("parallelindex")){
			parallelIndexOverride=Parse.parseBoolean(b);
		}else if(a.equals("aligner") || a.equals("idaligner")){
			GeneCaller.useIDAligner=(b==null || !("f".equals(b) || "false".equals(b)));
			if(GeneCaller.useIDAligner) {idaligner.Factory.setType(b);}
		}else if(a.equals("heapsize") || a.equals("heap") || a.equals("buffer")){
			heapSize=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("comparisonCutoffMult") || a.equals("ccm")){
			Comparison.setComparisonCutoffMult(Float.parseFloat(b));
		}else if(a.equalsIgnoreCase("comparisonCutoffMult2") || a.equals("ccm2")){
			Comparison.setComparisonCutoffMult2(Float.parseFloat(b));
		}else if(a.equalsIgnoreCase("mink5bases") || a.equalsIgnoreCase("k5len")){
			Comparison.minK5Bases=Parse.parseKMG(b);
		}else if(a.equalsIgnoreCase("mink4bases") || a.equalsIgnoreCase("k4len")){
			Comparison.minK4Bases=Parse.parseKMG(b);
		}else if(a.equalsIgnoreCase("k4Mult")){
			Comparison.k4Mult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("k3Mult")){
			Comparison.k3Mult=Float.parseFloat(b);
		}else if(a.equals("gcdelta") || a.equals("gcdif")){
			gcDelta=Float.parseFloat(b);
		}else if(a.equals("strdelta") || a.equals("strdif")){
			strDelta=Float.parseFloat(b);
		}else if(a.equals("hhdelta") || a.equals("hhdif")){
			hhDelta=Float.parseFloat(b);
		}else if(a.equals("cagadelta") || a.equals("cagadif")){
			cagaDelta=Float.parseFloat(b);
		}else if(a.equals("gcmult")){
			gcMult=Float.parseFloat(b);
		}else if(a.equals("strmult")){
			strMult=Float.parseFloat(b);
		}else if(a.equals("hhmult")){
			hhMult=Float.parseFloat(b);
		}else if(a.equals("cagamult")){
			cagaMult=Float.parseFloat(b);
		}else if(a.equals("abs") || a.equals("absdif")){
			Comparison.method=Comparison.ABS;
		}else if(a.equals("abscomp")){
			Comparison.method=Comparison.ABSCOMP;
		}else if(a.equals("cos") || a.equals("cosine")){
			Comparison.method=Comparison.COS;
		}else if(a.equals("hel") || a.equals("hellinger")){
			Comparison.method=Comparison.HEL;
		}else if(a.equals("euc") || a.equals("euclidian")){
			Comparison.method=Comparison.EUC;
		}else if(a.equalsIgnoreCase("earlyExit") || a.equals("ee")){
			Comparison.earlyExit=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("calcCladeEntropy") || a.equals("entropy")){
			CladeObject.calcCladeEntropy=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("makeddls") || a.equals("ddls")){
			Clade.MAKE_DDLS=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("ddlk")){
			Clade.DDL_K=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("ddlbuckets")){
			Clade.DDL_BUCKETS=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("sketch") || a.equalsIgnoreCase("usesketches")
				|| a.equals("ddl")){
			USE_SKETCHES=Parse.parseBoolean(b);
			if(USE_SKETCHES){Clade.MAKE_DDLS=true;}
		}else if(a.equalsIgnoreCase("sketchfile") || a.equalsIgnoreCase("ddlfile")
				|| a.equalsIgnoreCase("ddlref") || a.equalsIgnoreCase("sketchref")){
			sketchFile=ddl.DDLCompare.resolveSketchAlias(b);
			USE_SKETCHES=true;
			Clade.MAKE_DDLS=true;
		}else if(a.equals("32k") || a.equals("4k")){//bare aliases for sketchfile=32k / sketchfile=4k
			sketchFile=ddl.DDLCompare.resolveSketchAlias(a);
			USE_SKETCHES=true;
			Clade.MAKE_DDLS=true;
		}else if(a.equalsIgnoreCase("sketchindex") || a.equalsIgnoreCase("sketchidx")
				|| a.equalsIgnoreCase("ddlindex") || a.equals("index")){
			USE_SKETCH_INDEX=Parse.parseBoolean(b);
			if(USE_SKETCH_INDEX){USE_SKETCHES=true; Clade.MAKE_DDLS=true;}
		}else if(a.equalsIgnoreCase("csr") || a.equalsIgnoreCase("ddlcsr") || a.equalsIgnoreCase("packedindex")){
			DDLIndexBase.USE_CSR=Parse.parseBoolean(b);//CSR packed sketch index vs the matrix reference (default CSR; csr=f for matrix)
		}else if(a.equalsIgnoreCase("csr2") || a.equalsIgnoreCase("index2") || a.equalsIgnoreCase("packed2")){
			DDLIndexBase.USE_CSR2=Parse.parseBoolean(b);//21-bit bit-packed CSR (CSRIndex2); ~1/3 smaller, ceiling 2^21-1 sketches; non-default
		}else if(a.equalsIgnoreCase("sketchhits") || a.equalsIgnoreCase("maxsketchhits")){
			maxSketchHits=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("minsketchhits") || a.equalsIgnoreCase("minsketches")){
			minSketchMatches=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("loadthreads")){
			CladeLoaderMT.loadThreads=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("ddlloadthreads") || a.equalsIgnoreCase("sketchloadthreads")){
			ddlLoadThreads=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("indexthreads")){
			indexThreads=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("bundlesize")){
			assert(false) : "recompile to change "+arg;
			//DDLLoaderMT.RECORDS_PER_BUNDLE=Integer.parseInt(b);
		}else if(a.equals("banself")){
			banSelf=Parse.parseBoolean(b);
		}else if(a.equals("includeself")){
			banSelf=!Parse.parseBoolean(b);
		}else if(a.equals("linear")){
			LINEAR_SEARCH=Parse.parseBoolean(b);
		}else if(a.equals("binary")){
			LINEAR_SEARCH=!Parse.parseBoolean(b);
		}else {
			return false;
		}
		return true;
	}

	public void add(Clade c) {
		int idx=Math.round(c.gc*100);
		ArrayList<Clade> list=gcDex[idx];
		if(list==null) {gcDex[idx]=list=new ArrayList<Clade>(16);}
		list.add(c);
		cladesLoaded++;
	}
	
	public void setFromBest(final Clade clade) {
		Comparison comp=findSingleBest(clade);
		if(comp==null) {return;}
		clade.name=comp.ref.name;
		clade.taxID=comp.ref.taxID;
		clade.lineage=comp.ref.lineage;
	}
	
	public Comparison findSingleBest(final Clade c) {
		ArrayList<Comparison> list=findBest(c, 1);
		return list==null || list.isEmpty() ? null : list.get(0);
	}
	
	public ArrayList<Comparison> findBestCladesOnly(final Clade c, final int maxHits) {
		return findBestCladesOnly(c, maxHits, banSelf);
	}

	private ArrayList<Comparison> findBestCladesOnly(final Clade c, final int maxHits, boolean excludeQueryTaxId) {
		assert(c.finished());
		final int center=Math.round(c.gc*100);
		final Comparison temp=new Comparison();
		final ComparisonHeap heap=new ComparisonHeap(maxHits);
		{//Seed the heap with a sentinel (query set, ref==null, all difs=1) so heap.worst() is non-null from the first findBestBinary call -- the limit math (worst.k5dif etc.) needs a baseline. The sentinel is evicted once maxHits real hits arrive; if fewer hits exist it survives in results with ref==null (callers guard: addSketchInfo:493, compareDDL ref-null, output skips).
			Comparison best=new Comparison();
			best.query=c;
			heap.offer(best);
		}
		synchronized(heap) {
			synchronized(c) {//Probably unnecessary...
				findBestBinary(c, gcDex[center], heap, temp, center, excludeQueryTaxId);
				//Expand GC buckets +/-i out to maxSteps; but if no REAL hit landed yet (worst still the ref==null sentinel), keep expanding to lim so at least one hit is found when any exists.
				for(int i=1, lim=maxSteps*2+2; i<=maxSteps || (heap.worst().ref==null && i<lim); i++) {
					int low=center-i, high=center+i;
					if(low>=0) {findBestBinary(c, gcDex[low], heap, temp, low, excludeQueryTaxId);}
					if(high<gcDex.length) {findBestBinary(c, gcDex[high], heap, temp, high, excludeQueryTaxId);}
				}
			}
		}
		ArrayList<Comparison> results=heap.toList();
		if(Clade.MAKE_DDLS){
			for(Comparison comp : results){comp.compareDDL();}
		}
		return results;
	}

	public ArrayList<Comparison> findBest(final Clade c, final int maxHits) {
		return findBest(c, maxHits, maxSketchHits);
	}

	public ArrayList<Comparison> findBest(final Clade c, final int maxHits, final int sketchHits) {
		return findBest(c, maxHits, sketchHits, true);
	}

	/** False uses cached-lineage sketch LCA, independent of unrelated loaded taxonomy. */
	public ArrayList<Comparison> findBest(final Clade c, final int maxHits, final int sketchHits,
			final boolean useSharedTree) {
		return findBest(c, maxHits, sketchHits, useSharedTree, USE_SSU_INDEX);
	}

	public ArrayList<Comparison> findBest(final Clade c, final int maxHits, final int sketchHits,
			final boolean useSharedTree, final boolean useSsuIndex) {
		return findBest(c, maxHits, sketchHits, useSharedTree, useSsuIndex, banSelf);
	}

	/** The SSU self filter can be stronger for an individual server request. */
	public ArrayList<Comparison> findBest(final Clade c, final int maxHits, final int sketchHits,
			final boolean useSharedTree, final boolean useSsuIndex, final boolean banSelfForSsu) {
		return findBest(c, maxHits, sketchHits, useSharedTree, useSsuIndex, banSelfForSsu, null);
	}

	ArrayList<Comparison> findBest(final Clade c, final int maxHits, final int sketchHits,
			final boolean useSharedTree, final boolean useSsuIndex, final boolean banSelfForSsu,
			final List<SsuCandidateIndex.CopyHits> copies) {
		normalizeQueryDDL(c);//Fold an oversized query sketch down to the DB resolution (fold queries, never the DB).
		final boolean structured=copies!=null;
		final boolean excludeQueryTaxId=structured && banSelfForSsu && c.taxID>0;
		ArrayList<Comparison> results=structured ? findBestCladesOnly(c, maxHits, excludeQueryTaxId) :
				findBestCladesOnly(c, maxHits);
		if(ddlIndex!=null){
			if(excludeQueryTaxId){addSketchInfo(results, c, sketchHits, useSharedTree, c.taxID);}
			else{addSketchInfo(results, c, sketchHits, useSharedTree);}
		}
		if(useSsuIndex && ssuIndex!=null && Clade.callSSU){
			addSsuCandidates(results, c, sketchHits, structured ? excludeQueryTaxId : banSelfForSsu, copies);
		}
		return results;
	}

	/** DDL resolution (bucket count) of the loaded sketch DB, which query sketches must match for DDL
	 *  comparison; -1 when no sketch DB is loaded. */
	public int refDDLBuckets(){
		return (sketchRecords!=null && !sketchRecords.isEmpty()) ? sketchRecords.get(0).ddl.buckets : -1;
	}

	int sketchRecordCount(){return sketchRecords==null ? 0 : sketchRecords.size();}
	int refDDLK(){return sketchRecordCount()==0 ? -1 : sketchRecords.get(0).ddl.k;}

	/** Folds an oversized query DDL down to the sketch-DB resolution so it can be compared against the DB
	 *  sketches. A larger sketch condenses cleanly to a smaller bucket count (bigger->smaller only), which
	 *  keeps the query and DB maxArrays the same length and avoids the SIMDLogLog length assertion. Only the
	 *  QUERY is folded; the DB is never modified. An undersized query (fewer buckets than the DB) cannot be
	 *  upsized and is left unchanged -- compareDDL/addSketchInfo then skip it on the bucket-size guard, and
	 *  the server rejects it with an explicit message (CladeServer.CladeClassificationHandler). */
	private void normalizeQueryDDL(final Clade c){
		if(c==null || c.ddl==null){return;}
		final int refBuckets=refDDLBuckets();
		if(refBuckets>0 && c.ddl.buckets>refBuckets){
			c.ddl=cardinality.DynamicDemiLog.condense(c.ddl, refBuckets);
		}
	}

	private void findBestLinear(Clade a, ArrayList<Clade> list, ComparisonHeap heap,
		Comparison temp, int gcLevel, boolean excludeQueryTaxId) {
		if(list==null || list.isEmpty()) {return;}
		//		System.err.println("\nSearching a list of size "+list.size());
		Comparison worst=heap.worst();
		float k5Limit=worst.k5dif;
		float gcLimit=worst.gcdif+Math.min(gcDelta, k5Limit*gcMult);
		float strLimit=worst.strdif+Math.min(strDelta, k5Limit*strMult);
		float hhLimit=worst.hhdif+Math.min(hhDelta, k5Limit*hhMult);
		float cagaLimit=worst.cagadif+Math.min(cagaDelta, k5Limit*cagaMult);
		//Early exit because GC won't match this list
		if(Math.abs((gcLevel*0.01f)-a.gc)>gcLimit+0.005f) {return;}
		for(Clade b : list) {//TODO: binary search using hh
			if(b==a || (b.taxID==a.taxID && excludeQueryTaxId)) {continue;}
			//			System.err.println("Comparing to "+b);
			comparisons++;
			if(!temp.quickCompare(a, b, gcLimit, strLimit, cagaLimit)) {continue;}
			slowComparisons++;
			float ret=temp.slowCompare(a, b, k5Limit);//ret is not currently used
			//			System.err.println("Comparison: "+temp);
			boolean added=heap.offer(temp);
			if(added) {
				//				System.err.println("***New worst!");
				worst=heap.worst();
				k5Limit=worst.k5dif;		
				gcLimit=worst.gcdif+Math.min(gcDelta, k5Limit*gcMult);
				strLimit=worst.strdif+Math.min(strDelta, k5Limit*strMult);
				hhLimit=worst.hhdif+Math.min(hhDelta, k5Limit*hhMult);
				cagaLimit=worst.cagadif+Math.min(cagaDelta, k5Limit*cagaMult);
			}
		}
	}

	private void findBestBinary(Clade a, ArrayList<Clade> list, ComparisonHeap heap,
		Comparison temp, int gcLevel, boolean excludeQueryTaxId) {
		if(list==null || list.isEmpty()) {return;}
		if(LINEAR_SEARCH) {findBestLinear(a, list, heap, temp, gcLevel, excludeQueryTaxId);return;}
		//		System.err.println("\nSearching a list of size "+list.size());
		Comparison worst=heap.worst();
		float k5Limit=worst.k5dif;
		float gcLimit=worst.gcdif+Math.min(gcDelta, k5Limit*gcMult);
		float strLimit=worst.strdif+Math.min(strDelta, k5Limit*strMult);
		float hhLimit=worst.hhdif+Math.min(hhDelta, k5Limit*hhMult);
		float cagaLimit=worst.cagadif+Math.min(cagaDelta, k5Limit*cagaMult);
		//Early exit because GC won't match this list
		if(Math.abs((gcLevel*0.01f)-a.gc)>gcLimit+0.005f) {return;}
		//CLEVER [verified in-file]: 3-layer pruning for approx-NN over GC-bucketed, hh-sorted clades. (1) skip whole GC buckets whose center is beyond gcLimit; (2) binary-search to the closest-hh entry, then scan outward both ways and BREAK as soon as hhdif exceeds hhLimit -- valid because the bucket is hh-sorted so hhdif is monotonic away from center (center itself is never broken-at, the i<center guard); (3) every accepted hit tightens worst.k5dif -> recomputes the gc/str/hh/caga limits downward, so pruning gets more aggressive as the top-K fills. Heuristic (hh-similarity proxies k-mer similarity), not exact.
		final int center=binarySearchHH(list, a.hh);
		for(int i=center; i>=0; i--) {
			Clade b=list.get(i);
			if(b==a || (b.taxID==a.taxID && excludeQueryTaxId)) {continue;}
			comparisons++;
			boolean pass=temp.quickCompare(a, b, gcLimit, strLimit, cagaLimit);
			if(temp.hhdif>hhLimit && i<center) {break;}//Never break at center
			if(!pass) {continue;}
			slowComparisons++;
			float ret=temp.slowCompare(a, b, k5Limit);//ret is not currently used
			boolean added=heap.offer(temp);
			if(added) {
				worst=heap.worst();
				k5Limit=worst.k5dif;		
				gcLimit=worst.gcdif+Math.min(gcDelta, k5Limit*gcMult);
				strLimit=worst.strdif+Math.min(strDelta, k5Limit*strMult);
				hhLimit=worst.hhdif+Math.min(hhDelta, k5Limit*hhMult);
				cagaLimit=worst.cagadif+Math.min(cagaDelta, k5Limit*cagaMult);
//				System.err.println("B gcLimit="+gcLimit+", strLimit="+strLimit+", hhLimit="+hhLimit);
			}
		}
		for(int i=center+1; i<list.size(); i++) {
			Clade b=list.get(i);
			if(b==a || (b.taxID==a.taxID && excludeQueryTaxId)) {continue;}
			comparisons++;
			boolean pass=temp.quickCompare(a, b, gcLimit, strLimit, cagaLimit);
			if(temp.hhdif>hhLimit) {break;}
			if(!pass) {continue;}
			slowComparisons++;
			float ret=temp.slowCompare(a, b, k5Limit);//ret is not currently used
			boolean added=heap.offer(temp);
			if(added) {
				worst=heap.worst();
				k5Limit=worst.k5dif;		
				gcLimit=worst.gcdif+Math.min(gcDelta, k5Limit*gcMult);
				strLimit=worst.strdif+Math.min(strDelta, k5Limit*strMult);
				hhLimit=worst.hhdif+Math.min(hhDelta, k5Limit*hhMult);
				cagaLimit=worst.cagadif+Math.min(cagaDelta, k5Limit*cagaMult);
//				System.err.println("C gcLimit="+gcLimit+", strLimit="+strLimit+", hhLimit="+hhLimit);
			}
		}
	}

	public static final int binarySearchHH(ArrayList<Clade> list, final float key) {
		final int length=(list==null ? 0 : list.size());
		if(length<2) {return 0;}
		else if(length==2) {
			return Math.abs(key-list.get(0).hh)<=Math.abs(key-list.get(1).hh) ? 0 : 1;
		}
		int a=0, b=length-1;
		while(b>a){
			final int mid=(a+b)/2;
			final float f=list.get(mid).hh;
			if(key<f){b=mid;}
			else if(key>f){a=mid+1;}
			else{return mid;}
		}
		assert(a==b) : a+", "+b;
		if(a==0 || a==length-1) {return a;}
		float dif1=Math.abs(key-list.get(a-1).hh);
		float dif2=Math.abs(key-list.get(a).hh);
		float dif3=Math.abs(key-list.get(a+1).hh);
		if(dif1<dif2) {return a-1;}
		if(dif3<dif2) {return a+1;}
		return a;
	}

	public int size() {
		return cladesLoaded;
	}

	public ArrayList<Clade> allClades(){
		ArrayList<Clade> list=new ArrayList<Clade>(cladesLoaded);
		for(ArrayList<Clade> bucket : gcDex){
			if(bucket!=null){list.addAll(bucket);}
		}
		return list;
	}

	/** Stable taxID, then position in the sorted resident index for duplicate/unassigned IDs. */
	int compareReferenceOrder(Clade a, Clade b){
		if(a==b){return 0;}
		int diff=Integer.compare(a.taxID>0 ? a.taxID : Integer.MAX_VALUE,
				b.taxID>0 ? b.taxID : Integer.MAX_VALUE);
		if(diff!=0){return diff;}
		final int ga=Math.round(a.gc*100), gb=Math.round(b.gc*100);
		if(ga!=gb){return Integer.compare(ga, gb);}
		final ArrayList<Clade> residents=gcDex[ga];
		for(Clade resident : residents){
			if(resident==a){return -1;}
			if(resident==b){return 1;}
		}
		throw new IllegalStateException("Comparison refers to clades outside the search index");
	}

	@SuppressWarnings("unchecked")
	final ArrayList<Clade>[] gcDex=new ArrayList[101];

//	/** Array of Clade lists indexed by GC percentage (0-100) */
//	@SuppressWarnings("unchecked")
//	final ArrayList<Clade>[][] gcDex2=new ArrayList[101][101];

	int cladesLoaded=0;
	/** Total number of quick comparisons performed during search operations */
	long comparisons=0;
	/** Number of detailed comparisons that passed the initial quick filter */
	long slowComparisons=0;
	long sketchComparisons=0;

	/** Number of intermediate comparisons to retain in the result heap */
	static int heapSize=50;//default 'slow' mode (was 20)
	/** Whether to exclude Clades with the same taxonomic ID from match results */
	static boolean banSelf=false;
	/**
	 * Maximum number of GC buckets to search in each direction from the query GC
	 */
	static int maxSteps=6;
	/** Maximum allowed GC content difference for initial filtering */
	static float gcDelta=0.05f;
	/** Maximum allowed strandedness difference for initial filtering */
	static float strDelta=0.12f;
	static float hhDelta=0.025f;
	static float cagaDelta=0.017f;
	static float gcMult=0.5f; //These are optimized for ABS; higher is safer
	static float strMult=1.2f;
	static float hhMult=0.5f;
	static float cagaMult=0.8f;
	
	static boolean LINEAR_SEARCH=false;
	static boolean showLoading=true;

	static boolean USE_SKETCHES=true;
	static boolean USE_SKETCH_INDEX=true;//default 'slow' mode (was false)
	static boolean USE_SSU_INDEX=true;
	private static final int MIN_AUTO_INDEX_THREADS=8;
	private static Boolean parallelIndexOverride;
	static int maxSketchHits=5;
	static int minSketchMatches=5;
	static int ddlLoadThreads=0;
	static int indexThreads=0;
	static String sketchFile=null;
	static final String DEFAULT_SKETCH_FILE="refseqSketchDDL_k25e5b4096.tsv.gz";
	static final String DEFAULT_SKETCH_FILES="?refseqSketchDDL_k25e5b4096.tsv.gz,?refseqSketchDDL_k25e5b4096_merged.tsv.gz,"
		+"?refseqSketchDDL_k25e5b32768.tsv.gz,"//dense 32k DB (better accuracy); after the 4k default so zero-config stays 4k, but auto-found if 4k is absent
		+"?refseqSketchDDL_k25e5b2048.tsv.gz,?refseqSketchDDL_k25e5b2048_merged.tsv.gz";

	DDLIndexBase ddlIndex;
	private SsuCandidateIndex ssuIndex;
	QuickCladeResult.Reference structuredReference;
	TaxTree structuredTree;
	ArrayList<DDLRecord> sketchRecords;
	ConcurrentHashMap<Integer, Clade> cladeMap;

	public void loadSketches(String resourceDir){
		sketchRecords=new ArrayList<DDLRecord>();
		File dir=new File(resourceDir);
		if(!dir.isDirectory()){
			System.err.println("WARNING: Sketch directory not found: "+resourceDir);
			return;
		}
		File[] files=dir.listFiles((d,name)->(name.endsWith(".ddl.gz") || name.endsWith(".ddl")
				|| (name.contains("_ddl") && name.endsWith(".tsv.gz"))));
		if(files==null || files.length==0){
			System.err.println("WARNING: No .ddl.gz files found in "+resourceDir);
			return;
		}
		Arrays.sort(files, (a, b)->Long.compare(b.length(), a.length()));

		final int totalThreads=ddlLoadThreads>0 ? ddlLoadThreads : Math.min(Shared.threads(), 16);
		long t0=System.nanoTime();

		if(files.length<2 || totalThreads<4){
			for(File f : files){
				ArrayList<DDLRecord> records=ddl.DDLLoaderMT.loadFile(f.getAbsolutePath(), Clade.DDL_K);
				sketchRecords.addAll(records);
			}
		}else{
			final int filesParallel=Math.min(files.length, Math.min(4, totalThreads/4));
			final int parseThreadsPerFile=Math.min(16, totalThreads);
			if(showLoading){System.err.println("Loading "+files.length+" DDL files: "+filesParallel+" parallel, "+parseThreadsPerFile+" parse threads each.");}
			final ExecutorService pool=Executors.newFixedThreadPool(filesParallel);
			@SuppressWarnings("unchecked")
			final Future<ArrayList<DDLRecord>>[] futures=new Future[files.length];
			for(int i=0; i<files.length; i++){
				final File f=files[i];
				futures[i]=pool.submit(()->{
					return ddl.DDLLoaderMT.loadFile(f.getAbsolutePath(), Clade.DDL_K, parseThreadsPerFile, 1);
				});
			}
			pool.shutdown();
			for(int i=0; i<futures.length; i++){
				try{
					sketchRecords.addAll(futures[i].get());
				}catch(Exception e){
					System.err.println("Error loading "+files[i].getName());
					e.printStackTrace();
				}
			}
		}
		long elapsed=System.nanoTime()-t0;
		if(showLoading){System.err.println("Loaded "+sketchRecords.size()+" sketches from "+files.length+" files in "+String.format("%.3f", elapsed/1e9)+" seconds.");}
	}

	public void finishSketches(ArrayList<DDLRecord> externalRecords){
		if(externalRecords!=null && !externalRecords.isEmpty()){
			prepareSketches(externalRecords);
			if(USE_SKETCH_INDEX){
				buildSketchIndex();
			}
		}
	}

	public void finishSketches(){
		finishSketches(sketchRecords);
	}

	/** Completes the reference indexes before returning the startup result to callers. */
	void finishReferenceIndexes(ArrayList<DDLRecord> records, boolean parallelSetup){
		final int budget=Math.min(Shared.threads(), indexBuildThreads());
		final Boolean override=parallelIndexOverride;
		final boolean overlap=(override==null ? budget>=MIN_AUTO_INDEX_THREADS : override);
		if(!parallelSetup || !overlap || budget<2 || !USE_SKETCH_INDEX ||
				records==null || records.isEmpty() || !needsSsuIndex() || getClass()!=CladeIndex.class){
			if(records!=null){finishSketches(records);}
			finishSsuIndex();
			return;
		}

		if(showLoading){
			System.err.println("Building reference indexes concurrently ("+(budget-1)+" genome workers, 1 SSU worker).");
		}
		// SSU reads the settled resident list, taxIDs and markers. Genome preparation
		// sorts a separate record list and only changes the residents' genome DDL field.
		StartupJoin startup=new StartupJoin();
		final FutureTask<SsuCandidateIndex> ssuTask=startup.start("QuickClade-SSU-index", () -> buildSsuIndex(1));
		DDLIndexBase genome=null;
		if(ssuTask!=null){
			try{
				prepareSketches(records);
				genome=buildGenomeIndex(records, budget-1);
			}catch(RuntimeException | Error failure){
				startup.record(failure);
			}
		}
		final SsuCandidateIndex ssu=startup.await(ssuTask);
		startup.finish();
		ddlIndex=genome;
		ssuIndex=ssu;
	}

	private void prepareSketches(ArrayList<DDLRecord> records){
		sketchRecords=records;
		java.util.Collections.sort(sketchRecords);
		attachSketchesToClades(cladeMap);
	}

	private static int indexBuildThreads(){
		return indexThreads>0 ? indexThreads : Math.min(Shared.threads(), 32);
	}

	public void attachSketchesToClades(ConcurrentHashMap<Integer, Clade> cladeMap){
		if(sketchRecords==null){return;}
		int attached=0;
		for(DDLRecord rec : sketchRecords){
			if(rec.taxID<=0){continue;}
			Clade c=cladeMap.get(rec.taxID);
			if(c==null){continue;}
			synchronized(c){
				if(c.ddl==null || c.ddl.filledBuckets()<1){
					c.ddl=rec.ddl;
					attached++;
				}else if(rec.ddl.cardinality()>=c.ddl.cardinality()){
					c.ddl=rec.ddl;
				}
			}
		}
		if(showLoading){System.err.println("Attached "+attached+" sketches to clades.");}
	}

	public void buildSketchIndex(){
		if(sketchRecords==null || sketchRecords.isEmpty()){return;}
		ddlIndex=buildGenomeIndex(sketchRecords, indexBuildThreads());
	}

	private static DDLIndexBase buildGenomeIndex(ArrayList<DDLRecord> records, int threads){
		final long start=System.nanoTime();
		final DDLIndexBase built=DDLIndexBase.create(records.get(0).ddl.buckets);
		built.addAll(records, threads);
		if(showLoading){
			System.err.println("Built sketch index with "+records.size()+" entries, "+
					built.populatedCells()+" populated cells in "+
					String.format("%.3f", (System.nanoTime()-start)/1e9)+" seconds.");
		}
		return built;
	}

	/** Build once, after the reference sequences and the genome DDL configuration are loaded. */
	void finishSsuIndex(){
		if(needsSsuIndex()){ssuIndex=buildSsuIndex(indexBuildThreads());}
	}

	private boolean needsSsuIndex(){
		return USE_SSU_INDEX && Clade.callSSU && ssuIndex==null;
	}

	private SsuCandidateIndex buildSsuIndex(int threads){
		final long start=System.nanoTime();
		final SsuCandidateIndex built=new SsuCandidateIndex(allClades(), threads);
		if(showLoading){
			System.err.println("Built SSU index for "+built.size()+" clades ("+
				built.size16()+" 16S, "+built.size18()+" 18S) in "+
				String.format("%.3f", (System.nanoTime()-start)/1e9)+" seconds.");
		}
		return built;
	}

	SsuCandidateIndex ssuIndex(){return ssuIndex;}

	private void addSsuCandidates(ArrayList<Comparison> results, Clade query, int limit, boolean banSelfForSsu,
			List<SsuCandidateIndex.CopyHits> copies){
		final List<SsuCandidateIndex.Hit> hits;
		if(copies==null){
			hits=ssuIndex.topHits(query, limit, banSelfForSsu);
		}else{
			copies.addAll(ssuIndex.nominateCopies(query, limit, banSelfForSsu));
			hits=SsuCandidateIndex.mergeCopyHits(copies);
		}
		for(SsuCandidateIndex.Hit hit : hits){
			Comparison candidate=null;
			for(Comparison comp : results){
				if(comp.ref==hit.ref){
					candidate=comp;
					break;
				}
			}
			if(candidate==null){
				candidate=new Comparison(query, hit.ref);
				if(Clade.MAKE_DDLS){candidate.compareDDL();}
				candidate.isSsuIndexOnly=true;
				results.add(candidate);
			}
			candidate.ssuIndexMatches=hit.matches;
		}
	}

	public void addSketchInfo(ArrayList<Comparison> results, Clade query){
		addSketchInfo(results, query, maxSketchHits);
	}

	public void addSketchInfo(ArrayList<Comparison> results, Clade query, final int maxSketchHits){
		addSketchInfo(results, query, maxSketchHits, true);
	}

	/** False uses cached-lineage sketch LCA, independent of unrelated loaded taxonomy. */
	public void addSketchInfo(ArrayList<Comparison> results, Clade query, final int maxSketchHits,
			final boolean useSharedTree){
		addSketchInfo(results, query, maxSketchHits, useSharedTree, -1);
	}

	private void addSketchInfo(ArrayList<Comparison> results, Clade query, int maxSketchHits,
			boolean useSharedTree, int excludedTaxId){
		if(ddlIndex==null || query.ddl==null || maxSketchHits<1){return;}
		//The DDL index is sized to the DB bucket count; a query at a different resolution (an undersized
		//sketch that findBest could not fold) would index out of range in DDLIndex.query. Skip the sketch
		//lookup on a size mismatch rather than throwing AIOOBE.
		if(query.ddl.buckets!=refDDLBuckets()){return;}
		final int[][] topSketch=excludedTaxId>0 ?
				ddlIndex.topHits(query.ddl, maxSketchHits, i -> sketchRecords.get(i).taxID!=excludedTaxId) :
				ddlIndex.topHits(query.ddl, maxSketchHits);
		if(topSketch==null || topSketch.length==0){return;}

		int bestIdx=topSketch[0][0];
		int bestMatches=topSketch[0][1];
		if(bestMatches<minSketchMatches){return;}

		DDLRecord bestRec=sketchRecords.get(bestIdx);
		TaxTree tree=useSharedTree ? TaxTree.getTree() : null;

		Clade bestSketchClade=(cladeMap!=null && bestRec.taxID>0 ? cladeMap.get(bestRec.taxID) : null);

		for(Comparison comp : results){
			if(comp.ref==null){continue;}
			comp.sketchTaxID=bestRec.taxID;
			comp.sketchName=bestRec.name;
			comp.sketchMatches=bestMatches;
			comp.sketchLCA=sketchLCA(comp.ref, bestRec.taxID, comp.ref.level, bestSketchClade, tree);
		}

		Clade bestCladeRef=(results.isEmpty() ? null : results.get(0).ref);

		if(cladeMap!=null){
			for(int s=0; s<topSketch.length; s++){
				int idx=topSketch[s][0];
				int matches=topSketch[s][1];
				if(matches<minSketchMatches){break;}
				DDLRecord rec=sketchRecords.get(idx);
				if(rec.taxID<=0){continue;}

				boolean found=false;
				for(Comparison comp : results){
					if(comp.ref!=null && comp.ref.taxID==rec.taxID){found=true; break;}
				}

				if(!found){
					Clade refClade=cladeMap.get(rec.taxID);
					if(refClade!=null){
						sketchComparisons++;
						Comparison sketchComp=new Comparison(query, refClade);
						sketchComp.sketchTaxID=rec.taxID;
						sketchComp.sketchName=rec.name;
						sketchComp.sketchMatches=matches;
						if(bestCladeRef!=null){
							sketchComp.sketchLCA=sketchLCA(refClade, bestCladeRef.taxID,
								refClade.level, bestCladeRef, tree);
						}
						if(Clade.MAKE_DDLS){sketchComp.compareDDL();}
						sketchComp.isSketchHit=true;
						results.add(sketchComp);
					}
				}
			}
		}
	}

	/** Chooses a safe LCA source: active taxonomy tree first, then exact stale ID, then cached lineage text. */
	static int sketchLCA(final Clade ref, final int otherTaxID, final int exactLevel,
			final Clade other, final TaxTree tree){
		final int taxID=(ref==null ? -1 : ref.taxID);
		if(treeContains(tree, taxID) && treeContains(tree, otherTaxID)){
			return tree.commonAncestorLevel(taxID, otherTaxID);
		}
		//Only after the tree cannot resolve the pair: stored Clade.level can lag the current/merged
		//TaxTree rank, but it is still the best exact-ID answer for stale local DDL records.
		if(taxID>0 && taxID==otherTaxID && exactLevel>=0){return exactLevel;}
		return lineageLCA(safeLineage(ref), safeLineage(other));
	}

	/** Returns a cached/resolvable lineage without trying to materialize stale taxids from TaxTree. */
	static CharSequence safeLineage(final Clade c){
		return c==null ? null : c.safeLineage();
	}

	/** True only for taxids the active taxonomy tree can resolve without asserting. */
	static boolean treeContains(final TaxTree tree, final int taxID){
		return tree!=null && taxID>0 && tree.getNode(taxID, true)!=null;
	}

	//Finest -> coarsest. st__ (strain) and ss__ (subspecies) are the two below-species rungs, both mapping to
	//formal SUBSPECIES: tree.commonAncestorLevel returns the FORMAL level of the LCA node, and the whole 16-rank
	//below-species band (strain, substrain, subspecies, ...) collapses to formal SUBSPECIES(1). Clade.lineage now
	//emits ;ss__<subsp>;st__<strain> for the leaf when they exist, so a strain reference vs its own sketch anchor
	//resolves to SUBSPECIES here (as the tree does) instead of rounding up to species -- which is what preserves
	//its subspecies-depth bonus in Comparison.compositeScore and stops the tree-free top-hit flips. st before ss
	//(strain is finer). d__ (domain) is the coarsest: current NCBI lineages carry d__ (superkingdom was renamed
	//domain); sk__ is kept for when superkingdom returns.
	private static final String[] LCA_PREFIXES={"st__","ss__","s__","g__","f__","o__","c__","p__","k__","sk__","d__"};
	private static final int[] LCA_LEVELS={
		TaxTree.SUBSPECIES, TaxTree.SUBSPECIES, TaxTree.SPECIES, TaxTree.GENUS, TaxTree.FAMILY, TaxTree.ORDER,
		TaxTree.CLASS, TaxTree.PHYLUM, TaxTree.KINGDOM, TaxTree.SUPERKINGDOM, TaxTree.DOMAIN
	};

	static int lineageLCA(CharSequence lineageA, CharSequence lineageB){
		if(lineageA==null || lineageB==null){return -1;}
		//Anchor each prefix to a token boundary with a leading ';', so a prefix matches only at the START of a
		//rank token -- never inside another token. Without this, "k__" matches inside "sk__" (and any prefix could
		//match inside a taxon name). Superkingdom is absent from current NCBI lineages but could return, so this
		//is a real latent-bug fix, not cosmetic.
		String a=";"+lineageA, b=";"+lineageB;
		for(int i=0; i<LCA_PREFIXES.length; i++){
			String prefix=";"+LCA_PREFIXES[i];
			int posA=a.indexOf(prefix);
			int posB=b.indexOf(prefix);
			if(posA<0 || posB<0){continue;}
			int startA=posA+prefix.length(), startB=posB+prefix.length();
			int endA=a.indexOf(';', startA);
			int endB=b.indexOf(';', startB);
			String nameA=a.substring(startA, endA<0 ? a.length() : endA);
			String nameB=b.substring(startB, endB<0 ? b.length() : endB);
			if(nameA.equals(nameB)){return LCA_LEVELS[i];}
		}
		return -1;
	}

}
