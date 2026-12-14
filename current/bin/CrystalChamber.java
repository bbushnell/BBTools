package bin;

import java.util.ArrayList;
import shared.Random;

/**
 * Proposes a two-way split using representative contigs and Oracle similarity.
 * QuickBin's optional recluster pass creates one refiner per comparison worker.
 * Each refiner draws its initial representatives from the same random-number
 * generator across the clusters assigned to that worker.
 *
 * "Like chemistry - sometimes you need to dissolve and re-precipitate
 * to allow components to find their optimal, pure state." - Kairos
 *
 * @author UMP45
 */
class CrystalChamber extends AbstractRefiner {
	//=== Eru review 2026-06-20 (V3; Brian's discretion grant) ===
	// [bin/CrystalChamber#001] Cluster.add changes contig ownership while building a proposed split.
	// refine restores those links when it rejects the split.

	/** Uses the historical per-refiner seed of 12345. */
	public CrystalChamber(Oracle oracle_){
		this(oracle_, 12345); // Default seed for backward compatibility
	}

	/** Uses the supplied seed for this refiner's sequence of initial representatives. */
	public CrystalChamber(Oracle oracle_, long seed){
		oracle=oracle_;
		maxIterations=50;
		convergenceThreshold=0.01f;
		minSplitImprovement=0.1f;
		random=shared.Shared.random(seed);
	}

	/** Accepts two nonempty groups that conserve the parent's base count, each contain
	 * at least 10% of its bases and have Oracle similarity at most 0.1 to each other. */
	@Override
	ArrayList<Bin> refine(Bin input){
		if(input==null || input.numContigs()<4){return null;}
		if(!input.isCluster()){return null;}

		Cluster cluster=(Cluster) input;
		ArrayList<Contig> contigs=new ArrayList<>(cluster.contigs);

		if(contigs.size()<4){return null;} // Need minimum size for meaningful split

		// Attempt binary recrystallization
		ArrayList<Cluster> crystals=recrystallize(contigs, 2);

		if(crystals==null || crystals.size()!=2){restoreOriginalCluster(cluster); return null;}

		// Validate split quality
		ArrayList<Bin> result=new ArrayList<Bin>(crystals);
		if(!isSplitBeneficial(input, result)){restoreOriginalCluster(cluster); return null;}

		// Additional validation: would Oracle recommend merging these back?
		if(shouldMergeBack(crystals.get(0), crystals.get(1))){restoreOriginalCluster(cluster); return null;}

		return result;
	}

	/**
	 * Performs iterative centroid-based clustering to separate contigs into k clusters.
	 * Uses farthest-first initialization followed by iterative assignment and centroid updates.
	 * Each update selects the largest member of its group. Stops after at most 50
	 * iterations or when every representative distance is at most 0.01. The last
	 * assignments form the output clusters, each identified by its lowest member ID.
	 *
	 * @param contigs List of contigs to cluster
	 * @param k Number of clusters to create (typically 2 for binary splitting)
	 * @return ArrayList of k Cluster objects, or null if clustering failed or produced empty clusters
	 */
	private ArrayList<Cluster> recrystallize(ArrayList<Contig> contigs, int k){
		if(contigs.size()<k){return null;}

		// Initialize centroids using most dissimilar contigs
		ArrayList<Centroid> centroids=initializeCentroids(contigs, k);
		if(centroids==null){return null;}

		ArrayList<ArrayList<Contig>> assignments=new ArrayList<>(k);
		for(int i=0; i<k; i++){
			assignments.add(new ArrayList<Contig>());
		}

		// Iterative refinement
		for(int iter=0; iter<maxIterations; iter++){
			// Clear previous assignments
			for(ArrayList<Contig> list : assignments){
				list.clear();
			}

			// Assign each contig to nearest centroid
			for(Contig contig : contigs){
				int bestCentroid=findNearestCentroid(contig, centroids);
				assignments.get(bestCentroid).add(contig);
			}

			// Check for empty clusters (bad initialization)
			boolean hasEmpty=false;
			for(ArrayList<Contig> list : assignments){
				if(list.isEmpty()){
					hasEmpty=true;
					break;
				}
			}
			if(hasEmpty){return null;}

			// Update centroids and check convergence
			boolean converged=true;
			for(int i=0; i<k; i++){
				Centroid newCentroid=calculateCentroid(assignments.get(i));
				if(centroidDistance(centroids.get(i), newCentroid)>convergenceThreshold){
					converged=false;
				}
				centroids.set(i, newCentroid);
			}

			if(converged){break;}
		}

		// Convert assignments to clusters
		ArrayList<Cluster> result=new ArrayList<>(k);
		for(int i=0; i<k; i++){
			ArrayList<Contig> members=assignments.get(i);
			if(members.isEmpty()){return null;}

			// Binner indexes clusters by representative contig ID when rebuilding the map.
			int representativeId=members.get(0).id();
			for(Contig contig : members){representativeId=Math.min(representativeId, contig.id());}
			Cluster cluster=new Cluster(representativeId);
			for(Contig contig : members){
				cluster.add(contig);
			}
			result.add(cluster);
		}

		return result;
	}

	/**
	 * Initialize centroids by finding most dissimilar contigs using farthest-first strategy.
	 * Draws the first contig at random. For each later seed, selects the first candidate
	 * with the largest minimum distance to the chosen seeds. Distance is one minus
	 * Oracle similarity, so a rejected comparison (score -1) contributes distance 2.
	 *
	 * @param contigs List of contigs to select centroids from
	 * @param k Number of centroids to initialize
	 * @return ArrayList of k Centroid objects, or null if initialization failed
	 */
	private ArrayList<Centroid> initializeCentroids(ArrayList<Contig> contigs, int k){
		if(contigs.size()<k){return null;}

		ArrayList<Centroid> centroids=new ArrayList<>(k);
		ArrayList<Contig> chosen=new ArrayList<>(k);

		// Choose first centroid randomly
		Contig first=contigs.get(random.nextInt(contigs.size()));
		chosen.add(first);
		centroids.add(new Centroid(first));

		// Choose remaining centroids to maximize dissimilarity
		for(int i=1; i<k; i++){
			Contig best=null;
			float maxMinDistance=-1;

			for(Contig candidate : contigs){
				if(chosen.contains(candidate)){continue;}

				// Find minimum distance to existing centroids
				float minDistance=Float.MAX_VALUE;
				for(Contig existing : chosen){
					float similarity=oracle.similarity(candidate, existing, 1.0f);
					float distance=1.0f-similarity; // Convert similarity to distance
					minDistance=Math.min(minDistance, distance);
				}

				// Choose candidate with maximum minimum distance (furthest from all)
				if(minDistance>maxMinDistance){
					maxMinDistance=minDistance;
					best=candidate;
				}
			}

			if(best==null){return null;}
			chosen.add(best);
			centroids.add(new Centroid(best));
		}

		return centroids;
	}

	/**
	 * Find the centroid with highest similarity to given contig.
	 * Ties keep the first centroid. If all comparisons reject, the contig goes to centroid zero.
	 *
	 * @param contig Contig to assign to nearest centroid
	 * @param centroids List of available centroids
	 * @return Index of centroid with highest similarity to the contig
	 */
	private int findNearestCentroid(Contig contig, ArrayList<Centroid> centroids){
		int best=0;
		float bestSimilarity=-1;

		for(int i=0; i<centroids.size(); i++){
			float similarity=centroids.get(i).similarityTo(contig, oracle);
			if(similarity>bestSimilarity){
				bestSimilarity=similarity;
				best=i;
			}
		}

		return best;
	}

	/**
	 * Calculate centroid of a group of contigs.
	 * Uses the first largest member as the group's scoring representative.
	 *
	 * @param contigs Group of contigs to calculate centroid for
	 * @return Centroid representing the group, or null if contigs is empty
	 */
	private Centroid calculateCentroid(ArrayList<Contig> contigs){
		if(contigs.isEmpty()){return null;}
		if(contigs.size()==1){return new Centroid(contigs.get(0));}

		// For now, use the largest contig as representative centroid
		// TODO: Could implement proper averaging of features
		Contig largest=contigs.get(0);
		for(Contig c : contigs){
			if(c.size()>largest.size()){largest=c;}
		}

		return new Centroid(largest);
	}

	/**
	 * Calculate distance between two centroids.
	 * Converts Oracle similarity to distance using (1.0 - similarity).
	 *
	 * @param a First centroid
	 * @param b Second centroid
	 * @return Distance between centroids, or Float.MAX_VALUE if either is null
	 */
	private float centroidDistance(Centroid a, Centroid b){
		if(a==null || b==null){return Float.MAX_VALUE;}
		float similarity=a.similarityTo(b.representative, oracle);
		return 1.0f-similarity;
	}

	/**
	 * Test whether Oracle would recommend merging the split clusters back together.
	 * If clusters are too similar, splitting them is counterproductive.
	 *
	 * @param a First cluster from split
	 * @param b Second cluster from split
	 * @return true if similarity between the two child clusters exceeds 0.1
	 */
	private boolean shouldMergeBack(Cluster a, Cluster b){
		float similarity=oracle.similarity(a, b, 1.0f);
		return similarity>minSplitImprovement; // If high similarity, don't split
	}

	/** Restores every contig's original cluster after a proposed split is rejected. */
	private void restoreOriginalCluster(Cluster originalCluster){
		for(Contig contig : originalCluster.contigs){
			contig.cluster=originalCluster;
		}
	}

	/** Inner class representing a cluster centroid.
	 * Currently uses a single representative contig for simplicity. */
	private static class Centroid {
		final Contig representative;

		Centroid(Contig rep){representative=rep;}

		float similarityTo(Contig contig, Oracle oracle){
			return oracle.similarity(representative, contig, 1.0f);
		}
	}

	/**
	 * Refines bin and converts result to IntHashSet representation.
	 * Each IntHashSet contains contig IDs from one refined cluster.
	 * @param input Bin to refine
	 * @return ArrayList of IntHashSet objects containing contig IDs, or null if refinement failed
	 */
	@Override
	ArrayList<map.IntHashSet> refineToIntSets(Bin input){
		ArrayList<Bin> refined=refine(input);
		if(refined==null){return null;}

		ArrayList<map.IntHashSet> result=new ArrayList<>();
		for(Bin bin : refined){
			if(bin.isCluster()){
				Cluster cluster=(Cluster) bin;
				map.IntHashSet intSet=new map.IntHashSet();
				for(Contig contig : cluster.contigs){
					intSet.add(contig.id());
				}
				result.add(intSet);
			}
		}
		return result.isEmpty() ? null : result;
	}

	// Configuration parameters
	private final Oracle oracle;
	private final int maxIterations;
	private final float convergenceThreshold;
	private final float minSplitImprovement;
	private final Random random;
}
