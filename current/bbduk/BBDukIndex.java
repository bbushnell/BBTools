package bbduk;

import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicLongArray;

import aligner.SideChannel4;
import fileIO.ByteStreamWriter;
import structures.IntList;
import var2.ScafMap;
import var2.VarMap;

/**
 * Abstract base class for BBDuk indices.
 * Defines the contract for kmer storage/retrieval and holds shared result state
 * (scaffold counts, reference names) populated during loading.
 * Implementations (e.g. Modulo, Mask) are responsible for managing their own
 * configuration parameters (k, dist, etc) and storage structures.
 * @author Brian Bushnell
 * @date November 19, 2025
 */
public abstract class BBDukIndex{
	
	/*--------------------------------------------------------------*/
	/*----------------       Abstract Methods       ----------------*/
	/*--------------------------------------------------------------*/

	/** @return True once both auxiliary-data loading and kmer loading have completed. */
	abstract boolean loaded();

	/**
	 * Loads assorted non-kmer data (reference sequences, sam headers, variants).
	 * @param in1_for_header Input file name for header parsing if needed.
	 */
	abstract void loadAssorted(String in1_for_header);

	/** Releases kmer tables and scaffold metadata when table release is enabled. */
	abstract void cleanup();

	/** Clear stored kmers to save memory. */
	abstract void unloadKmers();

	/** Clears scaffold names and releases lengths and per-scaffold counters. */
	abstract void unloadScaffolds();

	/** @return The number of tables/ways in the index. */
	abstract int ways();

	/**
	 * Adds a kmer to the table.
	 * @param kmer Forward kmer
	 * @param rkmer Reverse kmer
	 * @param k Kmer length
	 * @param extraBase Base added to end in case of deletions
	 * @param id Positive reference scaffold ID to associate with new keys
	 * @param kmask Length marker for the packed key
	 * @param hammingDistance Max subs allowed
	 * @param editDistance Max edits allowed
	 * @param tnum Zero-based index of the shard assigned to this loader worker
	 * @return Number of newly inserted keys on this shard, including configured variants
	 */
	abstract long addToMap(long kmer, long rkmer, int k, long extraBase, int id, long kmask,
		int hammingDistance, int editDistance, int tnum);

	/**
	 * Indexes successively shorter prefixes of the first full reference window.
	 * @param kmer Forward packed window
	 * @param rkmer Reverse packed window
	 * @param id Positive reference scaffold ID
	 * @param tnum Zero-based shard index
	 * @return Number of newly inserted keys on this shard, including configured variants
	 */
	abstract long addToMapRightShift(long kmer, long rkmer, int id, int tnum);

	/**
	 * Indexes successively shorter suffixes of the last full reference window.
	 * @param kmer Forward packed window
	 * @param rkmer Reverse packed window
	 * @param extraBase Encoded following base, or -1 when unavailable
	 * @param id Positive reference scaffold ID
	 * @param tnum Zero-based shard index
	 * @return Number of newly inserted keys on this shard, including configured variants
	 */
	abstract long addToMapLeftShift(long kmer, long rkmer, long extraBase, int id, int tnum);

	/** Rebalances a shard when its implementation supports and requires it.
	 * @param tnum Zero-based shard index */
	abstract void rebalance(int tnum);

	/** Writes stored keys and scaffold IDs to the caller's started writer.
	 * The caller finishes the writer and checks its error status.
	 * @param bsw Borrowed output writer
	 * @param i Minimum stored scaffold ID to emit, inclusive
	 * @param maxValue Maximum stored scaffold ID to emit, inclusive */
	abstract void dump(ByteStreamWriter bsw, int i, int maxValue);

	/** Marks kmers as loaded. */
	abstract void setKmersLoaded();

	/** Replaces each scaffold name with the core name of its reference group. */
	abstract void toRefNames();

	/** @return The SideChannel4 instance for alignment, or null. */
	abstract SideChannel4 sidechannel();

	/**
	 * Queries the index for a kmer.
	 * @param kmer Forward kmer
	 * @param rkmer Reverse kmer
	 * @param l Kmer length mask
	 * @param i Query scan position used for query skipping
	 * @param len Kmer length
	 * @param qHammingDistance2 Maximum number of substitutions allowed in the query
	 * @return Positive scaffold ID for a hit, or -1 for a miss or skipped lookup
	 */
	abstract int getValue(long kmer, long rkmer, long l, int i, int len,
		int qHammingDistance2);

	/** Writes per-reference statistics when a reference statistics file is configured.
	 * @param in1 First input read filename
	 * @param in2 Second input read filename, or null for a single input
	 * @param readsIn Number of input reads reported in the header */
	abstract void writeRefStats(String in1, String in2, long readsIn);
	
	/*--------------------------------------------------------------*/
	/*----------------        Shared Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** A scaffold's name is stored at scaffoldNames.get(id).
	 * scaffoldNames[0] is reserved, so the first id is 1. */
	final ArrayList<String> scaffoldNames=new ArrayList<String>();
	/** Zero-based reference group names, including a group for literal input when supplied. */
	ArrayList<String> refNames;
	/** Alternate reference names (if primary ref fails). */
	ArrayList<String> altRefNames;
	/** Scaffold count for each group in refNames, including the literal group. */
	int[] refScafCounts;
	/** Array of reference files from which to load kmers */
	String[] ref;
	/** Alternate reference to be used if main reference has no kmers */
	String[] altref;
	/** Array of literal strings from which to load kmers */
	String[] literal;
	/** Optional reference for sam file */
	String samref;

	/** Number of reads attributed to each scaffold ID. */
	AtomicLongArray scaffoldReadCounts;
	/** Sum of entire read lengths attributed to each scaffold ID. */
	AtomicLongArray scaffoldBaseCounts;
	/** scaffoldLengths[id] stores the length of that scaffold */
	IntList scaffoldLengths=new IntList();
	
	/** Number of reference reads processed for kmer loading */
	long refReads;
	/** Number of reference bases processed for kmer loading */
	long refBases;
	/** Full-length reference windows counted before sampling or insertion. */
	long refKmers;
	/** Number of unique kmers actually stored in hash tables */
	long storedKmers;
	
	/** Variant map (if loaded). */
	VarMap varMap;
	/** Scaffold map (if loaded). */
	ScafMap scafMap;
	/** True if variants should be fixed */
	boolean fixVariants;

	/** Has this class encountered errors while processing? */
	public boolean errorState;
	
}
