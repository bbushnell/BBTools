package bin;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.concurrent.atomic.AtomicLong;
import java.util.concurrent.locks.ReadWriteLock;

import bin.binmap.BinMap2;
import bin.binmap.Key;
import map.IntHashSet;
import parse.Parse;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import tax.TaxTree;
import template.Accumulator;
import template.ThreadWaiter;

/**
 * Binning engine for clustering genomic contigs by sequence composition and coverage.
 * Implements multiple clustering passes with varying stringency to group related sequences.
 * Uses k-mer, GC, depth, and covariance metrics for similarity assessment.
 *
 * @author Brian Bushnell
 * @date 2025
 */
public class Binner extends BinObject implements Accumulator<Binner.CompareThread> {
	//REVIEW (Eru 2026-06-19): the binning ENGINE — orchestrates Oracle (per-thread clones), the loaders' contigs/depth/
	//edges, and BinMap2 across staged passes (makeBinMap strict -> refine/residue/purify/fuse/recluster, increasing
	//stringency). Findings: #001 MEDIUM processResidue dest>0 should be >=0 (residual targeting cluster-0 not merged);
	//#002 LOW runPassC/F/G non-functional. NOT NN-input (consumes the Oracle/CellNet, doesn't compute features).

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Constructs a Binner with output stream for status messages.
	 * @param outstream_ Stream for progress and diagnostic output */
	Binner(PrintStream outstream_){outstream=outstream_;}

	/** Set starting values for sample-dependent cutoffs that setSamples does not
	 * overwrite unconditionally. QuickBin applies this run's arguments afterward. */
	static void resetSampleSettings(){
		overrideSetSamples=-1;
		maxCovariance2=0.0042f;
		minKmerProb2=0.82f;
		purifyStringency=3f;
		fuseStringency=1.6f;
		smallMult=2.0f;
		hugeMult=0.375f;
		mult4to3=0.625f;
		mult4to5=1.75f;
	}

	/**
	 * Parses command-line arguments to configure binning parameters.
	 * Handles stringency controls, size thresholds, and clustering behavior settings.
	 *
	 * @param arg Full argument string (unused)
	 * @param a Parameter name
	 * @param b Parameter value
	 * @return true if parameter was recognized and processed
	 */
	boolean parse(String arg, String a, String b) {

		if(a.equalsIgnoreCase("productMult")){
			productMult=Float.parseFloat(b);
		}

		else if(a.equalsIgnoreCase("perfectoracle")){
			PERFECT_ORACLE=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("banbadmerges")){
			BAN_BAD_MERGES=Parse.parseBoolean(b);
		}

		else if(a.equalsIgnoreCase("basePasses")){
			basePasses=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("baseRange")){
			baseRange=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("residueRange")){
			residueRange=Integer.parseInt(b);
		}

		else if(a.equalsIgnoreCase("prepass") || a.equalsIgnoreCase("passAA")){
			runPassAA=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassA") || a.equalsIgnoreCase("passA")){
			runPassA=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassB") || a.equalsIgnoreCase("passB")){
			runPassB=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassC") || a.equalsIgnoreCase("passC")){
			runPassC=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassD") || a.equalsIgnoreCase("passD")){
			runPassD=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassE") || a.equalsIgnoreCase("passE")){
			runPassE=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassF") || a.equalsIgnoreCase("passF")){
			runPassF=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("runPassG") || a.equalsIgnoreCase("passG")){
			runPassG=Parse.parseBoolean(b);
		}

		else if(a.equalsIgnoreCase("overrideSetSamples") || a.equals("oss")){
			overrideSetSamples=Integer.parseInt(b);
		}

		else if(a.equalsIgnoreCase("covlr") || a.equalsIgnoreCase("covlrgate")){
			useCovLRGate=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("covlrheuristic") || a.equalsIgnoreCase("covlrheur")){
			useCovLRHeuristic=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("covlrreplace")){
			//Back-compat alias for depthoracle=lr (with covlr=t, skips the hand depth cutoffs)
			depthOracleMode=(Parse.parseBoolean(b) ? DEPTH_LR : DEPTH_LEGACY);
		}else if(a.equalsIgnoreCase("depthoracle") || a.equalsIgnoreCase("depthmode")){
			if(b==null || b.equalsIgnoreCase("legacy") || b.equalsIgnoreCase("f") ||
					b.equalsIgnoreCase("false") || b.equalsIgnoreCase("off")){
				depthOracleMode=DEPTH_LEGACY;
			}else if(b.equalsIgnoreCase("lr") || b.equalsIgnoreCase("replace")){
				depthOracleMode=DEPTH_LR;
				useCovLRGate=true;
			}else if(b.equalsIgnoreCase("fused") || b.equalsIgnoreCase("hybrid")){
				depthOracleMode=DEPTH_FUSED;
			}else{
				assert(false) : "Bad depthoracle mode (legacy|lr|fused): "+arg;
			}
		}else if(a.equalsIgnoreCase("fusedthresh") || a.equalsIgnoreCase("depththresh")){
			fusedThresh=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrthresh")){
			covLRThresh=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrslope")){
			covLRSlope=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrheurscale")){
			covLRHeurScale=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrk")){
			CovLR.K=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrsigma")){
			CovLR.sigma=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrdet")){
			CovLR.DET=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrmratio") || a.equalsIgnoreCase("fmratio")){
			CovLR.mLnRatio=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrmcov") || a.equalsIgnoreCase("fmcov")){
			CovLR.mCov=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("covlrmlr") || a.equalsIgnoreCase("fmlr")){
			CovLR.mLr=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("fusedskipproduct") || a.equalsIgnoreCase("fusednoproduct")){
			fusedSkipProduct=Parse.parseBoolean(b);
		}

		else if(a.equalsIgnoreCase("maxTrimerDif1") || a.equalsIgnoreCase("max3merDif1")){
			max3merDif1=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxDif1") || a.equalsIgnoreCase("maxKmerDif1")){
			max4merDif1=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxPentamerDif1") || a.equalsIgnoreCase("max5merDif1")){
			max5merDif1=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxRatio1") || a.equalsIgnoreCase("maxDepthRatio1")){
			maxDepthRatio1=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxGCDif1")){
			maxGCDif1=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxCovariance1")){
			maxCovariance1=Float.parseFloat(b);
		}

		else if(a.equalsIgnoreCase("maxTrimerDif2") || a.equalsIgnoreCase("maxTrimerDif") || 
				a.equalsIgnoreCase("max3merDif")){
			max3merDif2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxKmerDif2") || a.equalsIgnoreCase("maxKmerDif")  || 
				a.equalsIgnoreCase("max4merDif") || a.equalsIgnoreCase("maxTetramerDif")){
			max4merDif2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxPentamerDif2") || a.equalsIgnoreCase("maxPentamerDif") || 
				a.equalsIgnoreCase("max5merDif")){
			max5merDif2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxDepthRatio2") || a.equalsIgnoreCase("maxDepthRatio")){
			maxDepthRatio2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxGCDif2") || a.equalsIgnoreCase("maxGCDif")){
			maxGCDif2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("maxCovariance2") || a.equalsIgnoreCase("maxCovariance")){
			maxCovariance2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("minkmerprob") || a.equalsIgnoreCase("minkmerprob2")){
			minKmerProb2=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("mult4to3") || a.equalsIgnoreCase("4to3mult")){
			mult4to3=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("mult4to5") || a.equalsIgnoreCase("4to5mult")){
			mult4to5=Float.parseFloat(b);
		}

		else if(a.equalsIgnoreCase("minSimilarity")){
			minSimilarity=Float.parseFloat(b);
		}

		//		else if(a.equalsIgnoreCase("minSizeToCluster")){
		//			minSizeToCluster=Parse.parseIntKMG(b);
		//		}else if(a.equalsIgnoreCase("minSizeToRefine")){
		//			minSizeToRefine=Parse.parseIntKMG(b);
		//		}
		else if(a.equalsIgnoreCase("minseedsize") || a.equals("minsizeseed") || a.equals("minseed")){
			minSizeToCompare=minSizeToMerge=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("minSizeToCompare")){
			minSizeToCompare=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("minSizeToMerge")){
			minSizeToMerge=Parse.parseIntKMG(b);
			//		}else if(a.equalsIgnoreCase("minSizeToAdd")){
			//			minSizeToAdd=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("minSizeResidue") || a.equalsIgnoreCase("minResidue")){
			minSizeResidue=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("minNetSize")){
			minNetSize=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("midNetSize")){
			midNetSize=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("largeNetSize")){
			largeNetSize=Parse.parseIntKMG(b);
		}

		else if(a.equalsIgnoreCase("residueStringency")){
			residueStringency=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("purifyStringency")){
			purifyStringency=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("smallthresh")){
			smallThresh=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("smallmult")){
			smallMult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("bigthresh")){
			bigThresh=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("bigmult")){
			bigMult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("hugethresh")){
			hugeThresh=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("hugemult")){
			hugeMult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("tinythresh")){
			tinyThresh=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("tinyMult") || a.equalsIgnoreCase("smallPenalty")){
			tinyMult=Float.parseFloat(b);
		}

		else if(a.equalsIgnoreCase("maxEdges")){
			maxEdges=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("minEdgeWeight")){
			minEdgeWeight=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("minEdgeRatio")){
			minEdgeRatio=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("reciprocalEdges")){
			reciprocalEdges=Parse.parseBoolean(b);
		}

		else if(a.equalsIgnoreCase("fuseLowerLimit")){
			fuseLowerLimit=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("fuseUpperLimit")){
			fuseUpperLimit=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("fuseUpperLimit2")){
			fuseUpperLimit2=Parse.parseIntKMG(b);
		}else if(a.equalsIgnoreCase("fuseStringency")){
			fuseStringency=Float.parseFloat(b);
		}

		else if(a.equalsIgnoreCase("lowDepthEdgeRatio")){
			lowDepthEdgeRatio=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("highDepthEdgeRatio")){
			highDepthEdgeRatio=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("goodEdgeMult")){
			goodEdgeMult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("transEdgeMult") || a.equalsIgnoreCase("goodTransEdgeMult") || 
				a.equalsIgnoreCase("goodTransitiveEdgeMult")){
			goodTransEdgeMult=Float.parseFloat(b);
		}

		else if(a.equals("netcutoff") || a.equals("cutoff")) {
			netCutoff_small=netCutoff_mid=netCutoff_large=Float.parseFloat(b);
		}else if(a.equals("netcutoff1") || a.equals("cutoff1")) {
			netCutoff1=Float.parseFloat(b);
		}else if(a.equals("cutoffsmall") || a.equals("smallcutoff")) {
			netCutoff_small=Float.parseFloat(b);
		}else if(a.equals("cutoffmid") || a.equals("midcutoff")) {
			netCutoff_mid=Float.parseFloat(b);
		}else if(a.equals("cutofflarge") || a.equals("largecutoff")) {
			netCutoff_large=Float.parseFloat(b);
		}else if(a.equals("netcutoffupper") || a.equals("cutoffupper") || a.equals("cutoff2")) {
			netCutoffUpper=Float.parseFloat(b);
		}else if(a.equals("netcutofflower") || a.equals("cutofflower")) {
			netCutoffLower=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("netMultUpper")) {
			netMultUpper=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("netMultLower")) {
			netMultLower=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("cutoffMultA")){
			cutoffMultA=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("cutoffMultB")){
			cutoffMultB=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("cutoffMultC")){
			cutoffMultC=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("cutoffMultD")){
			cutoffMultD=Float.parseFloat(b);
		}

		//		else if(a.equalsIgnoreCase("mtcompare") || a.equalsIgnoreCase("comparemt")){
		//			multiThreadedCompare=Parse.parseBoolean(b);
		//		}

		else {return false;}

		return true;
	}

	/*--------------------------------------------------------------*/
	/*----------------             Graph            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Follows edges between bins to merge highly connected components.
	 * Uses reciprocal edge weights and Oracle similarity scores to choose merge destinations.
	 *
	 * @param contigs List of all contigs for edge resolution
	 * @param input Bins to process for edge-based merging
	 * @param oracle Similarity calculator with configured thresholds
	 * @return Number of successful merges performed
	 */
	public long followEdges(ArrayList<Contig> contigs, ArrayList<? extends Bin> input, Oracle oracle){
		//		outstream.print("Following Edges:  \t");
		phaseTimer.start();
		long merges=0;
		merges=launchThreads(input, null, contigs, FOLLOW_MODE, 0, 0, oracle);
		//		phaseTimer.stopAndPrint();
		//		phaseTimer.start();

		//This phase can be much slower than edge-following, presumably when clusters get big.
		if(merges>0) {merges=mergeWithDest(contigs, input);}

		if(merges>0 && loud) {phaseTimer.stop("Merged "+merges+"/"+input.size()+" bins: \t");}
		return merges;
	}

	/**
	 * Executes merges by combining bins with their designated destinations.
	 * Validates merge targets and performs actual cluster consolidation.
	 *
	 * @param contigs Reference contig list
	 * @param input Bins with dest fields set to merge targets
	 * @return Number of bins successfully merged
	 */
	private int mergeWithDest(ArrayList<Contig> contigs, ArrayList<? extends Bin> input){
		int x=0, y=0, z=0;
		
//		Oracle oracle=new Oracle(1, 2, 1, 1, 1, 1, 1, 0, 0);//Just for the aligner
		for(Bin a : input) {
			if(!a.isCluster() && a.cluster()!=null) {a.dest=-1;continue;}
			if(a.isCluster() && a.numContigs()==0) {a.dest=-1;continue;}
			assert(a.isValid());
			if(a.dest<0) {
				//ignore
				x++;
			}else {
				y++;
				Bin b=contigs.get(a.dest);
				if(b.cluster()!=null) {b=b.cluster();}
				if(b==a) {//Don't merge
				}else if(b.isEmpty() || a.sameCluster(b)) {//Don't merge
//				}else if(!oracle.ssuCompatible(a, b)){//Don't merge
				}else {//Expected case
					if(a.labelTaxid>=0 && b.labelTaxid>=0) {
						long minSize=Tools.min(a.size(), b.size());
						addMerge(minSize, a.labelTaxid==b.labelTaxid);
						if(a.labelTaxid==b.labelTaxid) {
							goodMergesFollow++;
							goodMergeSizeFollow+=minSize;
						}else {
							badMergesFollow++;
							badMergeSizeFollow+=minSize;
						}
					}
					assert(b.isValid());
					if(a.isCluster()) {
						try {
							((Cluster)a).add(b);
						} catch (Throwable e) {
							System.err.println(a.numContigs()+", "+((Cluster)a).contigs);
							// TODO Auto-generated catch block
							e.printStackTrace();
							throw new RuntimeException(e);
						}
					}else if(b.isCluster()) {
						((Cluster)b).add(a);
					}else if(a.cluster()!=null){
						assert(false);
						a.cluster().add(b);
					}else {
						Cluster c=a.toCluster();
						c.add(b);
					}
					z++;
				}
			}
			a.dest=-1;
		}
		return z;
	}

	/**
	 * Counts total number of contigs contained in clustered bins.
	 * @param list List of bins to examine
	 * @return Sum of contig counts across all clusters
	 */
	private static final int countClustered(ArrayList<? extends Bin> list) {
		int clustered=0;
		for(Bin b : list) {
			clustered+=(b.cluster()!=null ? b.numContigs() : 0);
		}
		return clustered;
	}

	/**
	 * Converts contig/cluster list to unified bin list, filtering by size.
	 * Collapses clusters to single representatives to avoid duplicates.
	 *
	 * @param list Input contigs and clusters
	 * @param minSize Minimum size threshold for inclusion
	 * @return Filtered list of bins meeting size requirement
	 */
	public static final ArrayList<Bin> toBinList(ArrayList<? extends Bin> list, int minSize){
		ArrayList<Bin> bins=new ArrayList<Bin>();
		IntHashSet clusterSet=new IntHashSet(255);
		for(Bin a : list) {
			Cluster c=a.cluster();
			long size=(c==null ? a.size() : c.size());
			if(size<minSize) {continue;}

			if(c==null) {//Contig
				bins.add(a);
			}else if(!clusterSet.contains(c.id())){
				bins.add(c);
				clusterSet.add(c.id());
			}
			//			Bin b=bins.get(bins.size()-1);
			//			assert(b.size()>=minSize);//123
		}
		return bins;
	}

	/**
	 * Finds best merge target for a bin by following edge weights.
	 * Evaluates edge strength, reciprocity, and similarity scores to select optimal target.
	 *
	 * @param a Source bin seeking merge target
	 * @param contigs Reference contig list for edge resolution
	 * @param oracle Similarity calculator for candidate evaluation
	 * @return ID of best merge target, or -1 if none found
	 */
	private int followEdges(Bin a, ArrayList<Contig> contigs, Oracle oracle) {
		oracle.clear();
		ArrayList<KeyValue> edges=KeyValue.toList(a.pairMap);//TODO: Slow
		float bestScore=0;
		Bin target=null;
		assert(a.isCluster() || a.cluster()==null);

		int max=(!a.isCluster() ? maxEdges : maxEdges+Tools.min(2, maxEdges)*Tools.min(8, a.numContigs()-1));
		max=Tools.min(max, edges.size());
		int minWeight=(int)Math.ceil(minEdgeRatio*edges.get(0).value);
		minWeight=Tools.max(minWeight, minEdgeWeight);
		for(int i=0; i<max; i++) {
			KeyValue kv=edges.get(i);
			if(kv.value<minWeight) {break;}
			Contig c=contigs.get(kv.key);
			Bin b=(c.cluster()!=null ? c.cluster() : c);
			if(a==b || target==b) {continue;}
			int min=Tools.min((int)c.countEdgesTo(a), kv.value);
			//			if(min>minWeight) {min=c.countReciprocalEdges(a);}//Slow

			//			verbose=(a.id()==71 && b.id()==14499);
			if(verbose) {
				System.err.println("a="+a.id()+", b="+b.id()+", c="+c.id()+", v="+kv.value);
				System.err.println("ca="+c.countEdgesTo(a)+", cb="+c.countEdgesTo(b)+
						", ac="+a.countEdgesTo(c)+", bc="+b.countEdgesTo(c));
				System.err.println(b.numContigs()+", "+b.cluster().contigSet+
						"\naMap="+a.pairMap+"\nbMap="+b.pairMap+"\ncMap="+c.pairMap);
			}
			if(min>=minWeight) {
				//				float f=a.similarityTo(b, oracle.stringency0);
				float f=oracle.similarity(a, b, 1f);
				//				assert(f==f2) : f+", "+f2+", "+a.id()+", "+b.id()+", "+min+", "+minWeight;
				if(f>bestScore) {
					target=b;
					bestScore=f;
				}
			}
			assert(!verbose);
		}
		return target==null ? -1 : target.id();
	}

	/**
	 * Finds the cluster with strongest bidirectional edge connection to given bin.
	 * Used as fallback when similarity-based methods fail to find merge targets.
	 *
	 * @param a Source bin seeking connected cluster
	 * @param contigs Reference contig list
	 * @return Best connected cluster, or null if none found
	 */
	public Cluster findLinkedCluster(Bin a, ArrayList<Contig> contigs) {
		if(a.pairMap==null) {return null;}
		assert(a.isCluster() || a.cluster()==null);
		int bestValue=0;
		Cluster bestCluster=null;
		int[] keys=a.pairMap.keys(), values=a.pairMap.values();
		//		final int max=Tools.max(values);
		for(int i=0; i<keys.length; i++) {
			int key=keys[i];
			if(key!=a.pairMap.invalid()) {
				int v=values[i];
				Contig a2=contigs.get(key);
				assert(key==a2.id());
				Cluster c=contigs.get(key).cluster();
				if(c!=null && v>bestValue && c!=a) {
					assert(c.contigSet.contains(key));
					if(!a.isCluster() || a.id()<=c.id) {
						if(c.countEdgesTo(a)>0) {
							bestValue=v;
							bestCluster=c;
						}
					}
				}
			}
		}
		return bestCluster;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Binning           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Creates initial bin map by clustering similar sequences.
	 * Applies strict similarity thresholds to form high-confidence initial clusters.
	 *
	 * @param contigList All contigs to be organized
	 * @param input Optional pre-sorted bin list, or null to use contigList
	 * @return BinMap2 containing initial clusters and residual sequences
	 */
	public BinMap2 makeBinMap(ArrayList<Contig> contigList, ArrayList<? extends Bin> input) {
		outstream.print("Making BinMap:    \t");
		phaseTimer.start();
		makingBinMap=true;

		if(input==null) {
			input=contigList;
		}else {
			Collections.sort(input);
		}
		BinMap2 map=new BinMap2(contigList);
		Key key=Key.makeKey();
		float stringency=1;
		long contigsAdded=0;
		long clustersCreated=0;

		for(int i=1; i<input.size(); i++) {
			assert(input.get(i).size()<=input.get(i-1).size());
		}

		float[] ret=new float[1];
		float maxProduct=max4merDif1*maxDepthRatio1*Binner.productMult;
		Oracle oracle=new Oracle(maxGCDif1, maxDepthRatio1, max3merDif1, max4merDif1, max5merDif1, maxProduct, 
				maxCovariance1, minKmerProb2, 0);
		for(Bin a : input) {
			int initialContigs=a.numContigs();
			//			Cluster c=map.addOrMerge(a, minSizeToCompare*8, minSizeToMerge*4, minSizeToCompare,	
			//					maxKmerDif1, maxDepthRatio1, maxGCDif1, maxCovariance1, stringency, 
			//					TaxTree.SPECIES, true, true, key, ret, 0);
			Cluster c=map.addOrMerge(a, minSizeToCompare*8, minSizeToMerge*4, minSizeToCompare,	
					oracle, key, 0);
			if(c==null) {
				//residual.add(b);//Automatic
			}else {
				contigsAdded+=initialContigs;
				if(c.numContigs()==1) {
					clustersCreated++;
				}else if(c.labelTaxid>0 && a.labelTaxid>0) {
					long minSize=Tools.min(a.size(), c.size());
					addMerge(minSize, a.labelTaxid==c.labelTaxid);
					goodMergesCreate+=(c.labelTaxid==a.labelTaxid) ? 1 : 0;
					badMergesCreate+=(c.labelTaxid==a.labelTaxid) ? 0 : 1;
					if(a.labelTaxid!=c.labelTaxid) {
						badMergeSizeCreate+=minSize;
					}else {
						goodMergeSizeCreate+=minSize;
					}
				}
			}
		}
		makingBinMap=false;
		fastComparisons.addAndGet(oracle.fastComparisons);
		trimerComparisons.addAndGet(oracle.trimerComparisons);
		tetramerComparisons.addAndGet(oracle.tetramerComparisons);
		slowComparisons.addAndGet(oracle.slowComparisons);
		netComparisons.addAndGet(oracle.netComparisons);
		phaseTimer.stopAndPrint();
		outstream.println("Made "+map.size()+" lists containing "+clustersCreated+
				" clusters and "+contigsAdded+" contigs from "+contigList.size()+" elements.");
		return map;
	}

	/**
	 * Performs single refinement pass to merge compatible clusters.
	 * Uses relaxed thresholds compared to initial clustering for broader merging.
	 *
	 * @param map Bin map to refine
	 * @param stringency Similarity threshold multiplier (1.0 = default)
	 * @param taxlevel Taxonomic level for validation (unused)
	 * @param allowNoTaxID Whether to merge bins without taxonomic IDs (unused)
	 * @param allowHalfTaxID Whether to merge partially classified bins (unused)
	 * @param range Search range for candidate clusters
	 * @param minSize Minimum size for merge consideration
	 * @return Number of clusters merged in this pass
	 */
	public int refineBinMapPass(BinMap2 map, float stringency, 
			int taxlevel, boolean allowNoTaxID, boolean allowHalfTaxID, int range, int minSize) {
		//		System.err.println("Merging clusters pass.");

		float maxTrimerDif=max3merDif2*stringency;
		float maxKmerDif=max4merDif2*stringency;
		float max5merDif=max5merDif2*stringency;
		float maxDepthRatio=1+((maxDepthRatio2-1)*stringency);
		float maxGCDif=maxGCDif2*stringency;
		float maxProduct=maxKmerDif*maxDepthRatio*Binner.productMult;
		float maxCovariance=maxCovariance2*stringency;

		ArrayList<Cluster> clusters=map.toList(false);
		Collections.sort(clusters);
		Key key=Key.makeKey();

		for(int i=1; i<clusters.size(); i++) {
			assert(clusters.get(i).size()<=clusters.get(i-1).size());
		}

		//		System.err.println("maxKmerDif="+maxKmerDif+", maxDepthRatio="+maxDepthRatio+", maxGCDif="+maxGCDif
		//				+", maxProduct="+maxProduct+", allowNoTaxID="+allowNoTaxID+", allowHalfTaxID="+allowHalfTaxID
		//				+", range="+range);

		int merged=0;

		Oracle oracle=new Oracle(maxGCDif, maxDepthRatio, maxTrimerDif, maxKmerDif, max5merDif, 
				maxProduct, maxCovariance, minKmerProb2, 0);
		launchThreads(clusters, map, null, REFINE_MODE, range, minSize, oracle);
		for(Cluster c : clusters) {
			synchronized(c) {
				if(c.dest>=0) {
					merged++;
				}
			}
		}
		//		assert(false);
		//		assert(map.isValid());
		if(merged<1) {return 0;}

		for(int i=clusters.size()-1; i>=0; i--) {
			Cluster a=clusters.get(i);
			synchronized(a) {
				final int dest=a.dest;
				if(dest>=0 && dest!=a.id()) {
					Cluster b=map.contigList.get(dest).cluster;
					synchronized(b) {
						if(b==a) {//Don't merge
//						}else if(!oracle.ssuCompatible(a, b)){//Don't merge
						}else {
							assert(!b.contigSet.contains(a.id));
							assert(!a.contigSet.contains(b.id));
							assert(a.id()!=dest && a.id()!=b.id()) : a.id+", "+dest+", "+b.id+", "+(a.id()==dest)+", "+(b.id()==dest)+", "+(a.id()!=b.id());

							if(a.labelTaxid>0 && b.labelTaxid>0) {
								long smaller=Tools.min(a.size(), b.size());
								addMerge(smaller, a.labelTaxid==b.labelTaxid);
								goodMergesRefine+=(a.labelTaxid==b.labelTaxid) ? 1 : 0;
								badMergesRefine+=(a.labelTaxid==b.labelTaxid) ? 0 : 1;
								if(a.labelTaxid!=b.labelTaxid) {
									badMergeSizeRefine+=smaller;
								}else {
									goodMergeSizeRefine+=smaller;
								}
							}
							b.add(a);
							clusters.set(i, null);
						}
					}
				}
			}
		}

		map.clear(false);
		//		assert(map.isValid());
		Tools.condense(clusters);
		Collections.sort(clusters);
		for(Cluster c : clusters) {
			map.add(c, key);
		}
		assert(map.isValid());
		return merged;
	}

	/**
	 * Attempts to split large heterogeneous clusters into more homogeneous sub-clusters.
	 * Uses refined similarity thresholds to identify sequences that don't belong together.
	 *
	 * @param map Bin map containing clusters to potentially split
	 * @param stringency Similarity threshold for sub-clustering
	 * @param minSizeRecluster Minimum cluster size to consider for splitting
	 * @return Number of clusters that were successfully split
	 */
	public int recluster(BinMap2 map, float stringency, int minSizeRecluster) {

		float maxTrimerDif=max3merDif2*stringency;
		float maxKmerDif=max4merDif2*stringency;
		float max5merDif=max5merDif2*stringency;
		float maxDepthRatio=1+((maxDepthRatio2-1)*stringency);
		float maxGCDif=maxGCDif2*stringency;
		float maxProduct=maxKmerDif*maxDepthRatio*Binner.productMult;
		float maxCovariance=maxCovariance2*stringency;
		assert(isValid(map.toList(true), false));
		
		// Collect clusters worth reclustering
		ArrayList<Cluster> clusters = new ArrayList<Cluster>();
		{
			ArrayList<Cluster> clusters0 = map.toList(false);
			Collections.sort(clusters0);
			for(Cluster c : clusters0) {
				if(c.size < minSizeRecluster) break;
				if(c.numContigs() > 3) { // Need minimum size for meaningful splits
					clusters.add(c);
				}
			}
		}
		System.err.println("Recluster Targets: "+clusters.size());
		if(clusters.isEmpty()){return 0;}

		assert(isValid(map.toList(true), false));
		Oracle oracle=new Oracle(maxGCDif, maxDepthRatio, maxTrimerDif, maxKmerDif, max5merDif, 
				maxProduct, maxCovariance, minKmerProb2*0.8f, 0);

		// Launch threads for parallel reclustering
		launchThreads(clusters, map, null, RECLUSTER_MODE, 0, 0, oracle);

		// Collect results and rebuild map if changes made
		int splits=0;
		for(Cluster clust : clusters) {
			synchronized(clust) {
				if(clust.wasReclustered) { // Flag set by thread
					splits++;
				}
			}
		}
		System.err.println("Reclustered: "+splits);

		if(splits>0) {
			map.clear(true);
			ArrayList<Bin> bins = toBinList(map.contigList, 0);
			Collections.sort(bins);
			Key key = Key.makeKey();
			for(Bin b : bins) {map.add(b, key);}
		}
		assert(isValid(map.toList(true), false));
		return splits;
	}

	/**
	 * Removes outlier contigs from clusters to improve homogeneity.
	 * Identifies sequences that fit better in other clusters or should remain unclustered.
	 *
	 * @param map Bin map containing clusters to purify
	 * @param stringency Similarity threshold for outlier detection
	 * @param range Search range for alternative cluster assignments
	 * @param minSizePurify Minimum cluster size to consider for purification
	 * @param minSizeCompare Minimum size for comparison targets
	 * @return Number of contigs removed from their original clusters
	 */
	public int purify(BinMap2 map, float stringency, int range, int minSizePurify, int minSizeCompare) {
		//		System.err.println("Merging clusters pass.");

		float maxTrimerDif=max3merDif2*stringency;
		float maxKmerDif=max4merDif2*stringency;
		float max5merDif=max5merDif2*stringency;
		float maxDepthRatio=1+((maxDepthRatio2-1)*stringency);
		float maxGCDif=maxGCDif2*stringency;
		float maxProduct=maxKmerDif*maxDepthRatio*Binner.productMult;
		float maxCovariance=maxCovariance2*stringency;

		for(Contig c : map.contigList) {
			synchronized(c) {c.dest=-1;}
		}

		ArrayList<Cluster> clusters=new ArrayList<Cluster>();
		{
			ArrayList<Cluster> clusters0=map.toList(false);
			Collections.sort(clusters0);
			for(Cluster c : clusters0) {
				if(c.size<minSizePurify) {break;}
				if(c.numContigs()>1) {
					clusters.add(c);
				}
			}
		}
		//		System.err.println("Launching purify on "+clusters.size()+" clusters!");
		if(clusters.isEmpty()) {return 0;}

		int removed=0;

		Oracle oracle=new Oracle(maxGCDif, maxDepthRatio, maxTrimerDif, maxKmerDif, max5merDif, 
				maxProduct, maxCovariance, minKmerProb2*0.8f, 0);
		oracle.useEdges=false;
		launchThreads(clusters, map, null, PURIFY_MODE, range, minSizeCompare, oracle);
		for(Cluster clust : clusters) {
			synchronized(clust) {
				removed+=purifyCluster(clust);
			}
		}
		if(removed>0) {
			map.clear(true);
			ArrayList<Bin> bins=toBinList(map.contigList, 0);
			Collections.sort(bins);
			Key key=Key.makeKey();
			for(Bin b : bins) {
				map.add(b, key);
			}
		}
		return removed;
	}

	/**
	 * Detaches marked outliers and recomputes the original cluster from its retained members.
	 * Each detached contig becomes a singleton when the bin map is rebuilt.
	 * @param clust Target cluster to purify
	 * @return Number of contigs removed
	 */
	int purifyCluster(Cluster clust) {
		ArrayList<Contig> contigs=clust.contigs;
		int removed=0;
		for(int i=0; i<contigs.size(); i++) {
			Contig c=contigs.get(i);
			if(c.dest>=0 && c.dest!=clust.id) {
				c.cluster=null;
				removed++;
				contigs.set(i, null);
			}
		}
		if(removed>0) {
			@SuppressWarnings("unchecked")
			ArrayList<Contig> list=(ArrayList<Contig>) contigs.clone();
			clust.clear();
			for(Contig c : list) {
				if(c!=null) {
					c.cluster=null;
					clust.add(c);
				}
			}
			assert(clust.contigSet.contains(clust.id));
			if(clust.numDepths()>1) {clust.fillNormDepth();}
		}
		return removed;
	}

	/**
	 * Assigns residual bins by similarity, falling back to reciprocal contig links.
	 * Bins without a destination stay in the residual list.
	 *
	 * @param map Bin map with residual sequences to process
	 * @param stringency Similarity threshold multiplier
	 * @param taxlevel Taxonomic level for validation (unused)
	 * @param allowNoTaxID Whether to merge bins without taxonomic IDs (unused)
	 * @param allowHalfTaxID Whether to merge partially classified bins (unused)
	 * @param range Search range for target clusters
	 * @return Number of residual bins merged into target clusters
	 */
	public int processResidue(BinMap2 map, float stringency, 
			int taxlevel, boolean allowNoTaxID, boolean allowHalfTaxID, int range) {
		//		assert(map.isValid());
		System.err.println("Processing "+map.residual.size()+" residual entries.");
		Timer t=new Timer(outstream, true);
		if(map.residual.isEmpty()) {return 0;}

		float maxTrimerDif=max3merDif2*stringency;
		float maxKmerDif=max4merDif2*stringency;
		float max5merDif=max5merDif2*stringency;
		float maxDepthRatio=1+((maxDepthRatio2-1)*stringency);
		float maxGCDif=maxGCDif2*stringency;
		float maxProduct=maxKmerDif*maxDepthRatio*Binner.productMult;
		float maxCovariance=maxCovariance2*stringency;

		//		System.err.println("maxKmerDif="+maxKmerDif+", maxDepthRatio="+maxDepthRatio+", maxGCDif="+maxGCDif
		//				+", maxProduct="+maxProduct+", allowNoTaxID="+allowNoTaxID+", allowHalfTaxID="+allowHalfTaxID
		//				+", range="+range);
		int merged=0;
		map.residual=toBinList(map.residual, 0);
		//		assert(map.isValid());

		int minSize=Tools.max(minSizeToMerge, minClusterSize/5);
		Oracle oracle=new Oracle(maxGCDif, maxDepthRatio, maxTrimerDif, maxKmerDif, max5merDif, 
				maxProduct, maxCovariance, minKmerProb2, 0);
		launchThreads(map.residual, map, null, RESIDUE_MODE, range, minSize, oracle);
		for(Bin c : map.residual) {
			synchronized(c) {
				if(c.dest>=0) {merged++;}
			}
		}
		t.stopAndStart("Found "+merged+" merge targets.");

		if(merged<1) {return 0;}
		for(int i=0; i<map.residual.size(); i++) {
			Bin a=map.residual.get(i);
			//Zero is a valid representative ID; only a negative destination means no match.
			if(a.dest>=0) {
				Cluster b=map.contigList.get(a.dest).cluster;
				assert(a!=b) : "\n"+a.id()+"\n"+b.id()+"\n"+a.dest+"\n"+
				a.getClass()+"\n"+b.getClass()+"\n"+b.contigSet.contains(a.id());
				if(a.labelTaxid>0 && b.labelTaxid>0) {
					long smaller=Tools.min(a.size(), b.size());
					addMerge(smaller, a.labelTaxid==b.labelTaxid);
					goodMergesResidue+=(a.labelTaxid==b.labelTaxid) ? 1 : 0;
					badMergesResidue+=(a.labelTaxid==b.labelTaxid) ? 0 : 1;
					if(a.labelTaxid!=b.labelTaxid) {
						badMergeSizeResidue+=smaller;
					}else {
						goodMergeSizeResidue+=smaller;
					}
				}
				b.add(a);//Note at this point b could be a residue that becomes bigger than residue size
				map.residual.set(i, null);
			}
		}

		Tools.condenseStrict(map.residual);
		for(ArrayList<Cluster> list : map) {
			Collections.sort(list);
		}
		assert(map.isValid());

		t.stop("Merged "+Tools.plural("residual bin", merged)+" into clusters.");
		return merged;
	}

	/**
	 * Finds best cluster assignment for a residual contig.
	 *
	 * @param a Residual contig seeking cluster assignment
	 * @param map Bin map containing potential target clusters
	 * @param key Reusable key object for hash operations
	 * @param oracle Similarity calculator
	 * @param range Search range limit
	 * @param minSize Minimum target cluster size
	 * @return Best matching cluster, or null if none suitable
	 */
	public Cluster findBestResidualCluster(Bin a, BinMap2 map, Key key, Oracle oracle, 
			int range, int minSize) {
		if(a==null || a.size()<minSizeResidue) {return null;}
		int minSize2=(int)Tools.max(minSizeToCompare, a.size(), minSize);
		Cluster b=map.findBestCluster(a, minSize2, key, range, oracle);
		return b;
	}

	/**
	 * Performs complete refinement process with multiple passes at different stringencies.
	 * Executes passes AA through G with increasing tolerance to capture more associations.
	 * @param map Bin map to refine through multiple passes
	 * @return Total number of clusters merged across all passes
	 */
	public int refineBinMap(BinMap2 map) {
		System.err.println("Merging clusters.");
		if(sketchClusters) {sketcher.sketch(map.toList(false), false);}
		else {
			for(ArrayList<Cluster> list : map) {
				for(Cluster c : list) {
					if(c.sketchedSize()>=2*c.size()) {c.clearTax();}
				}
			}
		}
		phaseTimer.start();

		int removedThisPhase=0;
		int removedTotal=0;
		//		net0small.cutoff+=0.02;
		//		net0mid.cutoff+=0.02;
		//		net0large.cutoff+=0.02;
		if(sketchContigs || sketchClusters) {
			removedThisPhase=refinePhase(map, "aa", 2.5f, TaxTree.SPECIES, false, false, baseRange, minSizeToMerge, 8);
			removedTotal+=removedThisPhase;

			removedThisPhase=refinePhase(map, "bb", 1.5f, TaxTree.SPECIES, true, false, baseRange, minSizeToMerge, 8);
			removedTotal+=removedThisPhase;

			removedThisPhase=refinePhase(map, "cc", 1.0f, TaxTree.GENUS, true, true, baseRange, minSizeToMerge, 8);
			removedTotal+=removedThisPhase;
		}else {
			if(runPassAA) {
				removedThisPhase=refinePhase(map, "aa", 0.8f, -1, true, true, baseRange+1, Tools.max(4*minSizeToMerge, 20000), basePasses+1);
				removedTotal+=removedThisPhase;
			}
			if(runPassA) {
				removedThisPhase=refinePhase(map, "a", 0.8f, -1, true, true, baseRange, minSizeToMerge, basePasses+1);
				removedTotal+=removedThisPhase;
			}
			if(runPassB) {
				removedThisPhase=refinePhase(map, "b", 0.85f, -1, true, true, baseRange+2, minSizeToMerge, basePasses+2);
				removedTotal+=removedThisPhase;
			}
		}
		//		net0small.cutoff-=0.02;
		//		net0mid.cutoff-=0.02;
		//		net0large.cutoff-=0.02;
		if(runPassD) {
			removedThisPhase=refinePhase(map, "d", 0.9f, -1, true, true, baseRange, minSizeToMerge, basePasses+0);
			removedTotal+=removedThisPhase;
		}
		if(runPassE) {
			removedThisPhase=refinePhase(map, "e", 1.0f, -1, true, true, baseRange+2, minSizeToMerge, basePasses+3);
			removedTotal+=removedThisPhase;
		}

		phaseTimer.stop("Refinement merged "+removedTotal+" clusters. ");
		return removedTotal;
	}

	/**
	 * Executes multiple refinement passes at specified stringency level.
	 *
	 * @param map Bin map to process
	 * @param phase Phase identifier for logging
	 * @param stringency Similarity threshold multiplier
	 * @param taxLevel Taxonomic level (unused)
	 * @param noTax Allow no taxonomic ID (unused)
	 * @param halfTax Allow partial taxonomic ID (unused)
	 * @param range Search range
	 * @param initialMinSize Base minimum size (scaled by pass number)
	 * @param passes Number of passes to execute
	 * @return Total clusters merged in this phase
	 */
	int refinePhase(BinMap2 map, String phase,
			float stringency, int taxLevel, boolean noTax, boolean halfTax, int range, int initialMinSize, int passes) {
		Timer t=new Timer(outstream, true);
		int removedThisPhase=0;
		for(int pass=1; pass<=passes; pass++) {
			int initial=map.countClusters();
			int removed=refineBinMapPass(map, stringency, taxLevel, noTax, halfTax, range, initialMinSize*pass);
			removedThisPhase+=removed;
			if(loud) {
				System.err.print("Refinement Pass "+pass+phase+": Merged "+removed+"/"+initial+" clusters. ");
				t.stopAndStart("\t");
			}
			if(removed<2) {break;}
		}
		if(sketchClusters && removedThisPhase>0) {sketcher.sketch(map.toList(false), false);}
		return removedThisPhase;
	}

	/**
	 * Groups bins with identical taxonomic IDs into clusters.
	 * Creates perfect taxonomic clusters as initial grouping step.
	 * @param bins Input bins to cluster by taxonomy
	 * @return Clustered bins with taxonomically identical sequences grouped
	 */
	public ArrayList<Bin> clusterByTaxid(ArrayList<? extends Bin> bins){
		outstream.print("Clustering by Taxid: \t");
		phaseTimer.start();
		Collections.sort(bins);
		HashMap<Integer, Bin> map=new HashMap<Integer, Bin>();
		int clustersMade=0;
		int contigsClustered=0;

		ArrayList<Bin> out=new ArrayList<Bin>();
		for(int i=0; i<bins.size(); i++) {
			Bin b=bins.get(i);
			if(b.taxid()>0) {
				Integer key=Integer.valueOf(b.taxid());
				Bin old=map.get(key);
				if(old==null) {
					map.put(key, b);
					b=null;
				}else if(old.getClass()==Cluster.class) {
					//Todo: Write "similar" function.
					((Cluster)old).add(b);
					contigsClustered++;
					b=null;
				}else {
					Cluster a=new Cluster(clustersMade);
					a.add(old);
					a.add(b);
					map.put(key, a);
					clustersMade++;
					contigsClustered++;
					b=null;
				}
			}
			if(b!=null) {out.add(b);}
		}

		out.addAll(map.values());
		Collections.sort(out);

		phaseTimer.stopAndPrint();
		outstream.println("Made "+clustersMade+" clusters containing "+contigsClustered+"/"+bins.size()+" elements.");
		return out;
	}

	/**
	 * Attempts to merge medium-sized bins that may represent fragments of the same genome.
	 * Uses very strict similarity requirements to avoid contamination.
	 *
	 * @param contigs Reference contig list
	 * @param input Bins in size range suitable for fusion
	 * @param stringency Threshold multiplier for fusion decisions
	 * @return Number of successful fusion events
	 */
	public long fuse(ArrayList<Contig> contigs, BinMap2 binMap, ArrayList<? extends Bin> input, float stringency, int range){
		if(loud) {outstream.print("Initiating Fusion:  \t");}
		phaseTimer.start();

		float maxTrimerDif=max3merDif2*stringency;
		float maxKmerDif=max4merDif2*stringency;
		float max5merDif=max5merDif2*stringency;
		float maxDepthRatio=1+((maxDepthRatio2-1)*stringency);
		float maxGCDif=maxGCDif2*stringency;
		float maxProduct=maxKmerDif*maxDepthRatio*Binner.productMult;
		float maxCovariance=maxCovariance2*stringency;
		Oracle oracle=new Oracle(maxGCDif, maxDepthRatio, maxTrimerDif, maxKmerDif, max5merDif, 
				maxProduct, maxCovariance, minKmerProb2, 0);

		long merges=0;
		merges=launchThreads(input, binMap, contigs, FUSE_MODE, range, 0, oracle);

		//This phase can be slow.
		if(merges>0) {
			merges=mergeWithDest(contigs, input);
			if(loud) {phaseTimer.stop("Merged "+merges+"/"+input.size()+" bins: \t");}
		}
		return merges;
	}

	/*--------------------------------------------------------------*/

	/**
	 * Configures similarity thresholds based on expected number of samples.
	 * Adjusts stringency parameters to account for increased complexity in multi-sample datasets.
	 * @param samples Expected number of samples in the dataset
	 * @param mult Additional multiplier for threshold adjustment
	 */
	void setSamples(int samples, float mult) {
		if(overrideSetSamples>0) {samples=overrideSetSamples;}//oss=
		System.err.println("Setting cutoffs for "+samples+" samples.");
		if(samples<2) {//Single mode //maxkmerdif=0.0060 maxgcdif=0.045
			max4merDif2=0.0048f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.032f;
		}else if(samples<3){//Two mode
			max4merDif2=0.0056f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.033f;
		}else if(samples<4){//Three mode
			max4merDif2=0.0064f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.034f;
		}else if(samples<5){//Four mode
			max4merDif2=0.0072f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.036f;
			purifyStringency=3.0f;
		}else if(samples<6){//5
			max4merDif2=0.0080f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.038f;
			purifyStringency=2.5f;
		}else{//6+
			max4merDif2=0.0088f;
			maxDepthRatio2=1.35f;
			maxGCDif2=0.040f;
			purifyStringency=2.5f;
		}

		if(mult!=1) {
			float lowMult=((mult-1)*0.5f)+1;
			float highMult=((mult-1)*2f)+1;
			max4merDif2*=lowMult;
			maxDepthRatio2=1+(maxDepthRatio2-1)*(mult>1 ? lowMult : mult);
			maxGCDif2*=mult;
			maxCovariance2*=(mult);
			purifyStringency*=mult;
			fuseStringency=1+(fuseStringency-1)*mult;
			smallMult=1+(smallMult-1)*mult;


			minKmerProb2=1-smallMult*(1-minKmerProb2);
			minKmerProb2=Tools.mid(0, minKmerProb2, 1);

			if(mult>1) {
				hugeMult=1/(1+(1/hugeMult-1)/highMult);
			}else {
				hugeMult=1/(1+(1/hugeMult-1)/lowMult);
			}
		}
		max3merDif2=max4merDif2*mult4to3;//0.625f;
		max5merDif2=max4merDif2*mult4to5;//2.000f;
	}

	/** Prints current similarity threshold values for diagnostic purposes */
	void printThresholds(){
		System.err.println("maxTrimerDif:     "+max3merDif2);
		System.err.println("maxTetramerDif:   "+max4merDif2);
		System.err.println("maxPentamerDif:   "+max5merDif2);
//		System.err.println("mult4to5:         "+mult4to5);
		System.err.println("minKmerProb:      "+minKmerProb2);
		System.err.println("maxDepthRatio:    "+maxDepthRatio2);
		System.err.println("maxGCDif:         "+maxGCDif2);
		System.err.println("maxCovariance:    "+maxCovariance2);
		System.err.println("netCutoff:        "+netCutoff_large);
		System.err.println("netCutoffUpper:   "+netCutoffUpper);
		System.err.println("fuseStringency:   "+fuseStringency);
		System.err.println("purifyStringency: "+purifyStringency);
		//		System.err.println("smallThresh:      "+smallThresh);
		System.err.println("smallMult:        "+smallMult);
		//		System.err.println("bigThresh:        "+bigThresh);
		System.err.println("bigMult:          "+bigMult);
		System.err.println("hugeMult:         "+hugeMult);
	}

	/*--------------------------------------------------------------*/
	/*----------------     Classes and Threading    ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Launches parallel comparison threads for binning operations.
	 * Distributes work across multiple threads and collects results.
	 *
	 * @param list Bins to process
	 * @param map Bin map for cluster lookup
	 * @param contigs Reference contig list
	 * @param mode Processing mode (REFINE, RESIDUE, PURIFY, etc.)
	 * @param range Search range parameter
	 * @param minSize Minimum size threshold
	 * @param oracle Similarity calculator template
	 * @return Total number of merges performed across all threads
	 */
	private synchronized long launchThreads(ArrayList<? extends Bin> list, BinMap2 map, 
			ArrayList<Contig> contigs, int mode, int range, int minSize, Oracle oracle) {

		//Do anything necessary prior to processing

		//Determine how many threads may be used
		int threads=Tools.mid(1, list.size()/64, Shared.threads());
		if(compareThreadsOverride>0) {threads=compareThreadsOverride;}

		//		if(mode==FUSE_MODE) {threads=1;}//123
		threadMerges=0;

		//Fill a list with LoadThreads
		ArrayList<CompareThread> alpt=new ArrayList<CompareThread>(threads);
		//CLEVER [verified in-file]: each CompareThread gets its own oracle.clone() (per-thread CellNet copies + aligner),
		//so comparisons run lock-free; only the final merge-application (dest fields) is synchronized. Comparison counters
		//are AtomicLong, summed in accumulate. The accumulate/success() here are the CORRECT convention (errorState|=!success).
		for(int i=0; i<threads; i++){
			CompareThread ct=new CompareThread(list, map, contigs, i,
					threads, mode, range, minSize, oracle.clone());
			alpt.add(ct);
		}

		//Start the threads and wait for them to finish
		if(!ThreadWaiter.startAndWait(alpt, this)){
			throw new IllegalStateException("QuickBin comparison worker failed. Stopping the binning pass.");
		}

		return threadMerges;
	}

	@Override
	public synchronized void accumulate(CompareThread t) {
		synchronized(t){
			fastComparisons.addAndGet(t.oracle.fastComparisons);
			trimerComparisons.addAndGet(t.oracle.trimerComparisons);
			tetramerComparisons.addAndGet(t.oracle.tetramerComparisons);
			slowComparisons.addAndGet(t.oracle.slowComparisons);
			netComparisons.addAndGet(t.oracle.netComparisons);
			threadMerges+=t.mergesT;
			errorState|=(!t.success);
		}
	}

	@Override
	public ReadWriteLock rwlock() {return null;}

	@Override
	public boolean success() {return !errorState;}

	/** Worker thread that performs similarity comparisons and clustering operations.
	 * Each thread processes a subset of bins using different operational modes. */
	class CompareThread extends Thread {

		/**
		 * Creates worker thread for parallel binning operations.
		 *
		 * @param list Bins to process
		 * @param map_ Bin map for cluster operations
		 * @param contigs_ Reference contig list
		 * @param tid_ Thread ID for work distribution
		 * @param threads_ Total number of threads
		 * @param mode_ Operation mode
		 * @param range_ Search range parameter
		 * @param minSize_ Size threshold
		 * @param oracle_ Similarity calculator
		 */
		public CompareThread(ArrayList<? extends Bin> list, BinMap2 map_, ArrayList<Contig> contigs_, 
				int tid_, int threads_, int mode_, int range_, int minSize_, Oracle oracle_) {
			input=list;
			map=map_;
			contigs=(contigs_!=null ? contigs_ : map.contigList);
			tid=tid_;
			threads=threads_;
			mode=mode_;
			range=range_;
			minSize=minSize_;
			oracle=oracle_;
		}


		/** Executes the assigned binning operation based on thread mode */
		public void run() {
			synchronized(this) {
				if(mode==REFINE_MODE) {
					refine();
				}else if(mode==RESIDUE_MODE) {
					residue();
				}else if(mode==PURIFY_MODE) {
					purify();
				}else if(mode==FOLLOW_MODE) {
					follow();
				}else if(mode==FUSE_MODE) {
					fuse();
				}else if(mode==RECLUSTER_MODE) {
					recluster();
				}else {
					throw new RuntimeException("Bad mode: "+mode);
				}
			}
			success=true;
		}

		/** Follows edges to find merge targets for assigned bins.
		 * @return Number of merge targets found */
		private int follow() {
			for(int i=tid; i<input.size(); i+=threads) {
				Bin a=input.get(i);
				assert(a.dest<0);
				if(a.pairMap!=null) {
					int dest=followEdges(a, contigs, oracle);
					if(dest>=0) {
						mergesT++;
						synchronized(a) {a.dest=dest;}
					}
				}
			}
			return mergesT;
		}

		/** Attempts fusion of medium-sized bins in assigned work range.
		 * @return Number of successful fusions */
		private int fuse() {
			for(int i=tid; i<input.size(); i+=threads) {
				Bin a=input.get(i);
				if(a.size()<fuseLowerLimit) {
					assert(false);
					break;
				}
				if(a.size()>fuseUpperLimit) {continue;}
				fuseSeeks++;
				Bin b=findBestFuseTarget(a);
				mergesT+=(b==null ? 0 : 1);
				fuseTargets+=(b==null ? 0 : 1);
			}
			//			System.err.println("fuseSeeks="+fuseSeeks);
			//			System.err.println("fuseCompares="+fuseCompares);
			//			System.err.println("fuseTargets="+fuseTargets);
			return mergesT;
		}

		/**
		 * Finds best candidate for fusing with given bin.
		 * @param a Source bin seeking fusion partner
		 * @return Best fusion target, or null if none suitable
		 */
		private Bin findBestFuseTarget(Bin a) {
			oracle.best=null;
			oracle.topScore=-1;
			a.dest=-1;
			
			Cluster b=map.findBestCluster(a, a.size(), key, range, oracle);//a.size()+1 would prevent mutual targets, but it's probably OK
			if(b!=null && b!=a) {
				a.dest=b.id();
				assert(b.size()>=a.size());
			}
			return b;
		}

		/** Attempts to split heterogeneous clusters in assigned work range.
		 * @return Number of clusters successfully split */
		private int recluster() {
			AbstractRefiner refiner = AbstractRefiner.makeRefiner(oracle, AbstractRefiner.DEFAULT_TYPE);

			for(int i=tid; i<input.size(); i+=threads) {
				Cluster cluster = (Cluster)input.get(i);
				synchronized(cluster) {
					ArrayList<Bin> refined = refiner.refine(cluster);
					if(refined != null && refined.size() > 1) {
						// Set dest for each contig to its new cluster's representative (lowest ID)
						for(Bin newCluster : refined) {
							int representativeId = Integer.MAX_VALUE;
							// Find lowest contig ID in this refined cluster
							for(Contig c : newCluster) {
								representativeId = Math.min(representativeId, c.id());
							}
							// Set all contigs in this refined cluster to point to representative
							for(Contig c : newCluster) {
								c.dest = representativeId;
								cluster.wasReclustered=true;
							}
						}
						mergesT++;
					}
				}
			}
			return mergesT;
		}

		/** Purifies clusters by removing outlier contigs in assigned work range.
		 * @return Number of changes made */
		private int purify() {
			for(int i=tid; i<input.size(); i+=threads) {
				Bin a=input.get(i);
				assert(a.isCluster() && a.numContigs()>1);
				synchronized(a) {
					mergesT+=purifyCluster((Cluster)a);
				}
			}
			return mergesT;
		}

		/**
		 * Marks poorly fitting contigs for removal, including those that score
		 * at least 12.5% better against another cluster.
		 * @param clust Cluster to purify
		 * @return Number of contigs marked for removal or reassignment
		 */
		private int purifyCluster(Cluster clust) {
			int changes=0;
			clust.dest=-1;
			@SuppressWarnings("unchecked")
			ArrayList<Contig> contigs=(ArrayList<Contig>) clust.contigs.clone();
			for(Contig a : contigs) {
				synchronized(a) {
					a.dest=-1;
					a.score=oracle.similarity(clust, a, 1);
					if(a.score<0) {
						a.dest=a.id();
						changes++;
						//						synchronized(Binner.class) {
						//							oracle.verbose2=true;
						//							oracle.similarity(clust, a, 1);
						//							assert(false);
						//						}
					}
				}
			}
			Collections.sort(contigs, ScoreComparator.comparator);
			for(Contig a : contigs) {
				if(a.id()!=clust.id()) {
					Cluster b=map.findBestCluster(a, minSize, key, range, oracle);
					if(b!=null && b!=clust && oracle.topScore>=1.125f*a.score) {
						synchronized(a) {
							if(a.dest<0) {changes++;}
							a.dest=b.id();
						}
						//						System.err.print(".");
					}else {
						break;
					}
				}
			}
			return changes;
		}

		/** Attempts to assign residual contigs to clusters in assigned work range */
		private void residue() {
			for(int i=tid; i<input.size(); i+=threads) {
				Bin a=input.get(i);
				synchronized(a) {
					a.dest=-1;
					Cluster b=findBestResidualCluster(a, map, key, oracle, range, minSize);

					assert(a!=b);
					if(b==null) {
						b=findLinkedCluster(a, map.contigList);
						assert(a!=b);
					}

					if(b!=null) {
						a.dest=b.id;
						assert(a!=b);
						assert(a.cluster()!=b);
						assert(map.contigList.get(b.id).cluster==b);
					}
				}
			}
		}

		/** Refines bins by finding better cluster assignments in assigned work range */
		private void refine() {
			for(int i=tid; i<input.size(); i+=threads) {
				Bin a=input.get(i);
				synchronized(a) {
					a.dest=-1;
					if(a.size()>=minSizeToMerge) {
						refineBin(a);
					}
				}
			}
		}

		/** Finds best cluster for bin to merge with.
		 * @param a Bin seeking better cluster assignment */
		private void refineBin(Bin a) {
			a.dest=-1;
			int minSize2=(int)Tools.mid(minSize, a.size(), Integer.MAX_VALUE);
			Cluster b=map.findBestCluster(a, minSize2, key, range, oracle);

			if(b==null) {
				//do nothing
			}else {
				//				assert(a.size()<=b.size());
				assert(a!=b);
				assert(a.id()!=b.id);
				assert(!b.contigSet.contains(a.id()));
				assert(a.cluster()==null || !a.cluster().contigSet.contains(b.id));
				a.dest=b.id;
			}
		}

		final ArrayList<? extends Bin> input;
		final BinMap2 map;
		final ArrayList<Contig> contigs;
		final int tid;
		final int threads;
		final int mode;


		long fuseCompares=0;
		long fuseSeeks=0;
		long fuseTargets=0;
		
		final int range;
		final int minSize;
		final Key key=Key.makeKey();
		final float[] ret=new float[1];
		final Oracle oracle;
		boolean success=false;
		int mergesT=0;
	}

	/**
	 * Calculates size-based similarity threshold multiplier.
	 * Applies different standards for tiny, small, large, and huge sequences.
	 * @param size Sequence size in bases
	 * @return Multiplier for similarity thresholds
	 */
	public static float sizeAdjustMult(long size) {
		float f=sizeAdjustMult2(size);
		if(size<tinyThresh){// && size>minSizeToCompare) {
			f*=tinyMult;//This is to correct the exemption from residueStringency
		}
		return f;
	}

	/**
	 * Core size-adjustment calculation without tiny threshold penalty.
	 * @param size Sequence size in bases
	 * @return Base multiplier before tiny threshold adjustment
	 */
	static float sizeAdjustMult2(long size) {
		if(size<smallThresh) {return 1f+smallMult*(smallThresh-size)/(float)smallThresh;}
		if(size>2*hugeThresh) {return hugeMult;}
		if(size>hugeThresh) {
			float range=1f-hugeMult;
			return Tools.max(hugeMult, 1f-(size-hugeThresh)*range/hugeThresh);
		}
		if(size>2*bigThresh) {return bigMult;}
		if(size>bigThresh) {
			float range=1f-bigMult;
			return 1f-(size-bigThresh)*range/bigThresh;
		}
		return 1f;
	}

	/**
	 * Records merge event for quality assessment.
	 * @param size Size of smaller merged bin
	 * @param good Whether merge was taxonomically correct
	 */
	void addMerge(long size, boolean good) {
		int idx=(int)(Tools.log2(size));
		if(good) {goodMergeSize[idx]++;}
		else {badMergeSize[idx]++;}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Whether to use multiple threads for comparisons */
	boolean multiThreadedCompare=true;

	//	long refinementComparisons=0;
	//	long refinementComparisonsSlow=0;
	/** Optional sketcher for taxonomic assignment */
	BinSketcher sketcher;
	/** Base search range for cluster candidates */
	int baseRange=1;
	/** Base number of refinement passes */
	int basePasses=1;
	/** Search range for residual contig assignment */
	int residueRange=3;
	/** Whether any thread encountered an error */
	boolean errorState=false;
	/** Whether to run preliminary pass AA */
	boolean runPassAA=false;
	/** Whether to run refinement pass A */
	boolean runPassA=true;
	/** Whether to run refinement pass B */
	boolean runPassB=false;
	//TODO [bin/Binner#002] - CORRECTED 2026-06-20 (QuickBin cross-class review): of runPassC/F/G, ONLY runPassC is truly
	//never-read (parsed passC 78-79, default true, read NOWHERE per full-tree grep) -> non-functional, safe to DROP.
	//runPassF (default false) + runPassG (default true) ARE read at QuickBin:481/485, gating post-residue refinePhase
	//("f"/"g") -> functional toggles (F off-by-default, G ON-by-default = an actively-running pass). Do NOT drop F/G:
	//would orphan QuickBin:481/485 and disable an active pass. (Earlier "drop all three / never read" was WRONG — the
	//read-sites are in the CALLER, not Binner. Brian's "tested+removed" fits C and off-by-default F; but G runs by
	//default, so trust the code and let Brian reconcile.) LOW cleanup, runPassC only.
	/** Whether to run refinement pass C */
	boolean runPassC=true;
	/** Whether to run refinement pass D */
	boolean runPassD=true;
	/** Whether to run refinement pass E */
	boolean runPassE=true;
	/** Whether to run refinement pass F */
	boolean runPassF=false;
	/** Whether to run refinement pass G */
	boolean runPassG=true;

	long goodMergesFollow=0;
	long badMergesFollow=0;
	long goodMergeSizeFollow=0;
	long badMergeSizeFollow=0;
	long goodMergesCreate=0;
	long badMergesCreate=0;
	long goodMergeSizeCreate=0;
	long badMergeSizeCreate=0;
	long goodMergesRefine=0;
	long badMergesRefine=0;
	long goodMergeSizeRefine=0;
	long badMergeSizeRefine=0;
	long goodMergesResidue=0;
	long badMergesResidue=0;
	long goodMergeSizeResidue=0;
	long badMergeSizeResidue=0;

	long[] goodMergeSize=new long[40];
	long[] badMergeSize=new long[40];

	/** Main bin map containing all clusters and residual sequences */
	BinMap2 binMap;

	/*--------------------------------------------------------------*/

	/** Total merges performed by worker threads */
	private int threadMerges=0;
	/** Count of fast preliminary comparisons performed */
	public AtomicLong fastComparisons=new AtomicLong(0);
	/** Count of 3-mer composition comparisons performed */
	public AtomicLong trimerComparisons=new AtomicLong(0);
	/** Count of 4-mer composition comparisons performed */
	public AtomicLong tetramerComparisons=new AtomicLong(0);
	/** Count of detailed similarity calculations performed */
	public AtomicLong slowComparisons=new AtomicLong(0);
	/** Count of network-based comparisons performed */
	public AtomicLong netComparisons=new AtomicLong(0);

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Timer for tracking phase execution times */
	final Timer phaseTimer=new Timer();
	/** Output stream for progress and diagnostic messages */
	final PrintStream outstream;

	/*--------------------------------------------------------------*/
	/*----------------            Static Fields          ----------------*/
	/*--------------------------------------------------------------*/

	/** Whether to use perfect similarity oracle for testing */
	static boolean PERFECT_ORACLE=false;
	/** Whether to prevent merges known to be taxonomically incorrect */
	static boolean BAN_BAD_MERGES=false;

	/** Thread mode for cluster refinement operations */
	static final int REFINE_MODE=0;
	/** Thread mode for residual contig assignment */
	static final int RESIDUE_MODE=1;
	/** Thread mode for cluster purification */
	static final int PURIFY_MODE=2;
	/** Thread mode for edge-following operations */
	static final int FOLLOW_MODE=3;
	/** Thread mode for bin fusion operations */
	static final int FUSE_MODE=4;
	/** Thread mode for cluster splitting operations */
	static final int RECLUSTER_MODE=5;

	/** Minimum size for bins eligible for fusion */
	static int fuseLowerLimit=5000;
	/** Maximum size for bins eligible for fusion */
	static int fuseUpperLimit=900000;
	/** Maximum size for bins eligible to accept fusion */
	static int fuseUpperLimit2=9000000;
	/** Similarity stringency multiplier for fusion decisions */
	static float fuseStringency;
	/** Similarity stringency multiplier for purification decisions */
	static float purifyStringency;

	/** Similarity stringency multiplier for residual assignment */
	static float residueStringency=0.65f;
	/** Multiplier for combined similarity product thresholds */
	static float productMult=0.68f;
	/** Minimum overall similarity required for merging */
	static float minSimilarity=0.0f;

	/** Maximum number of edges to consider per bin */
	static int maxEdges=2;
	/** Minimum edge weight for consideration */
	static int minEdgeWeight=2;
	/** Whether to require reciprocal edge connections */
	static boolean reciprocalEdges=true;
	/** Minimum ratio of edge weight to maximum edge weight */
	static float minEdgeRatio=0.4f;

	static float lowDepthEdgeRatio=0.2f;
	static float highDepthEdgeRatio=2f;
	static float goodEdgeMult=1.35f;
	static float goodTransEdgeMult=1.25f;

	static int hugeThresh=1200000;
	static float hugeMult;
	static int bigThresh=100000;
	static float bigMult=0.725f;
	static int smallThresh=8000;
	static float smallMult;
	static int tinyThresh=1000;
	static float tinyMult=0.72f;

	//	static int minSizeToCluster=0;
	//	static int minSizeToRefine=500;
	/** Size of the bigger one */
	static int minSizeToCompare=2500;
	/** Size of the smaller one being compared */
	static int minSizeToMerge=2500;
	/** Minimum residual bin size for similarity lookup. Link-based assignment also considers smaller bins. */
	static int minSizeResidue=200;
	static int minNetSize=200;
	static int midNetSize=3000;
	static int largeNetSize=15000;
	static float netCutoffUpper=0.65f;
	static float netCutoffLower=0.547f;
	static float netCutoff_small=0.52f;
	static float netCutoff_mid=0.52f;
	static float netCutoff_large=0.52f;
	static float netCutoff1=0.65f;
	static float netMultUpper=1.4f;
	static float netMultLower=0.5f;
	static float cutoffMultA=2.7f;
	static float cutoffMultB=1.7f;
	static float cutoffMultC=1.6f;
	static float cutoffMultD=1.2f;

	static int overrideSetSamples;
	static int compareThreadsOverride=-1;

	/** Coverage likelihood-ratio triage veto in Oracle (covlr flag, default off; math in CovLR) */
	static boolean useCovLRGate=false;
	/** Scale Oracle's returned merge score by a logistic of the coverage LR (covlrheur, default off) */
	static boolean useCovLRHeuristic=false;
	/** Depth sub-oracle modes: LEGACY = the original hand depthRatio/covariance/product
	 * cutoffs (default, bitwise-old behavior); LR = the coverage LR substitutes for them
	 * (covlrreplace semantics; effective only with covlr=t); FUSED = one combined log-odds
	 * score from all predictors (CovLR.depthScore), thresholded once. */
	static final int DEPTH_LEGACY=0, DEPTH_LR=1, DEPTH_FUSED=2;
	static int depthOracleMode=DEPTH_LEGACY;
	/** depthoracle=fused acceptance threshold in log-odds units at stringency 1;
	 * scales additively with covLRSlope*ln(stringency*mult) like the covlr gate */
	static float fusedThresh=0f;
	/** When depthoracle=fused, drop the downstream product (composition x depth) veto exactly
	 * as LR mode does, so fused vs lr differ ONLY in the depth gate (fusedskipproduct, default
	 * off = keep the product veto, the shipped fused behavior). */
	static boolean fusedSkipProduct=false;
	/** covlr veto threshold in nats at stringency 1; effective thresh=covLRThresh-covLRSlope*ln(stringency*mult) */
	static float covLRThresh=-3f;
	/** Additive-in-nats stringency scaling for the covlr threshold */
	static float covLRSlope=8f;
	/** Logistic steepness of the covlrheur score factor: ret*=2/(1+e^(-scale*LR)) */
	static float covLRHeurScale=0.1f;

	//Optimal selection when forming clusters
	/** Maximum 3-mer composition difference for initial clustering */
	static float max3merDif1=0.1f;
	/** Maximum 4-mer composition difference for initial clustering */
	static float max4merDif1=0.002f;
	/** Maximum 5-mer composition difference for initial clustering */
	static float max5merDif1=0.003f;
	/** Maximum coverage depth ratio for initial clustering */
	static float maxDepthRatio1=1.05f;
	/** Maximum GC content difference for initial clustering */
	static float maxGCDif1=0.015f;
	/** Maximum coverage covariance for initial clustering */
	static float maxCovariance1=0.0001f;

	//When merging clusters
	/** Maximum 3-mer composition difference for cluster merging */
	static float max3merDif2=0.0040f;
	/** Maximum 4-mer composition difference for cluster merging */
	static float max4merDif2=0.0048f;
	/** Maximum 5-mer composition difference for cluster merging */
	static float max5merDif2=0.008f;
	/** Maximum coverage depth ratio for cluster merging */
	static float maxDepthRatio2=1.35f;
	/** Maximum GC content difference for cluster merging */
	static float maxGCDif2=0.032f;
	/** Maximum coverage covariance for cluster merging */
	static float maxCovariance2;//<.35 decreases CAMI contam, but <0.5 decreases synth3 completeness
	/** Minimum k-mer probability threshold for cluster merging */
	static float minKmerProb2;
	
	static float mult4to3;
	static float mult4to5;

	static {resetSampleSettings();}

}
