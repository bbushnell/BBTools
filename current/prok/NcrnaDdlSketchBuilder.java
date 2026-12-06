package prok;

import java.util.Arrays;

import cardinality.CardinalityTracker;
import cardinality.DynamicDemiLog;
import map.LongHashSet;
import map.IntHashSet;
import parse.LineParser1;
import prok.NcrnaTextIO.Input;
import shared.Tools;
import structures.IntList;

/** Native forward short/masked-long sketches with immutable bin allocation. Each worker reuses one
 * builder; returned DDL objects own only their native key arrays. The blacklist
 * is borrowed read-only and never learned from a clustering query.
 * @author Brian, Raiden, Ganyu
 */
public final class NcrnaDdlSketchBuilder implements CardinalityTracker.KmerConsumer{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public NcrnaDdlSketchBuilder(final int bins_, final long seed_, final LongHashSet blacklist_){
		this(bins_, seed_, blacklist_, false, NcrnaDdlScheme.FORWARD8_MASKED10);
	}

	public NcrnaDdlSketchBuilder(final int bins, final long seed, final LongHashSet blacklist,
			final NcrnaDdlScheme scheme){
		this(bins, seed, blacklist, false, scheme);
	}

	/** Fixed encoded keys do not need or change the caller's global DDL exponent. */
	public static NcrnaDdlSketchBuilder forKeyArrays(final int bins, final long seed, final LongHashSet blacklist){
		return forKeyArrays(bins, seed, blacklist, NcrnaDdlScheme.FORWARD8_MASKED10);
	}

	public static NcrnaDdlSketchBuilder forKeyArrays(final int bins, final long seed, final LongHashSet blacklist,
			final NcrnaDdlScheme scheme){
		return new NcrnaDdlSketchBuilder(bins, seed, blacklist, true, scheme);
	}

	private NcrnaDdlSketchBuilder(final int bins_, final long seed_, final LongHashSet blacklist_,
			final boolean arraysOnly, final NcrnaDdlScheme scheme_){
		this(bins_, seed_, blacklist_, arraysOnly, scheme_, NcrnaDdlSplit.QUARTER_SHORT);
	}

	/** Direct consensus resources and their queries share the explicitly selected split. */
	public static NcrnaDdlSketchBuilder forKeyArrays(final int bins, final long seed, final LongHashSet blacklist,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split){
		return new NcrnaDdlSketchBuilder(bins, seed, blacklist, true, scheme, split);
	}

	private NcrnaDdlSketchBuilder(final int bins_, final long seed_, final LongHashSet blacklist_,
			final boolean arraysOnly, final NcrnaDdlScheme scheme_, final NcrnaDdlSplit split_){
		validateBins(bins_);
		if(!arraysOnly && DynamicDemiLog.exponentBits()!=4 || blacklist_==null || scheme_==null || split_==null){
			throw new IllegalArgumentException("Sketches need native4+12keys, explicit word geometry, bin split and padding-word set");
		}
		scheme=scheme_;
		split=split_;
		bins=bins_;
		seed=seed_;
		blacklist=blacklist_;
	}

	/** Both supported selector partitions need a power of two; the vote map packs
	 * bin15/key16 into a nonnegative int (NcrnaDdlLayoutVotes). */
	public static void validateBins(final int bins){
		if(bins<256 || bins>32768 || (bins&(bins-1))!=0){
			throw new IllegalArgumentException("Profiles need a power-of-two bin count from256through32768: "+bins);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Sketches           ----------------*/
	/*--------------------------------------------------------------*/

	public DynamicDemiLog newSketch(){
		if(DynamicDemiLog.exponentBits()!=4){throw new IllegalStateException("Native DDL objects require exponent4; use fixed key arrays without changing a caller's global exponent");}
		return DynamicDemiLog.create(bins, scheme.longK, seed, 0, false, false);
	}

	/** Replaces reusable per-worker maxima with explicit native4+12 keys. */
	public void fillKeys(final byte[] sequence, final char[] output){
		fillKeys(sequence, output, null);
	}

	/** Optional query-only admission before maximum reduction. Reference profiles
	 * and the standard native key geometry remain unchanged. Null is the ordinary
	 * query path; the immutable existing-index lookup is shared across workers.
	 */
	public void fillKeys(final byte[] sequence, final char[] output, final NcrnaDdlReferenceKeys allowed){
		fillKeys(sequence, output, allowed, null);
	}
	/** Optional query-work census; keep disabled during query timing. */
	public void fillKeys(final byte[] sequence, final char[] output, final NcrnaDdlReferenceKeys allowed, final QueryStats stats){
		if(sequence==null || output==null || output.length!=bins || active!=null || activePrefix!=null || activeKeys!=null){
			throw new IllegalArgumentException("A worker fills one complete matching key array at a time");
		}
		if(allowed!=null && (allowed.bins!=bins || allowed.seed!=seed || allowed.scheme!=scheme || allowed.split!=split)){
			throw new IllegalArgumentException("Query reference-key filter must share this builder's exact word scheme, bin split, width and hash seed");
		}
		if(stats!=null){
			if(stats.bins!=bins){throw new IllegalArgumentException("Query-work counters must match this builder's bin width");}
			stats.clear();
		}
		Arrays.fill(output, (char)0);
		activeKeys=output;
		activeReferenceKeys=allowed;
		activeStats=stats;
		try{CardinalityTracker.forEachKmer(sequence, scheme.shortK, scheme.longK, false, true, this);}
		finally{
			activeKeys=null;
			activeReferenceKeys=null;
			activeStats=null;
		}
	}

	/** Fills caller-owned native scratch; no per-word object or intermediate
	 * hash/key array. Ambiguity interrupts the entire original span before masking. */
	public void fill(final byte[] sequence, final DynamicDemiLog output){
		if(sequence==null || output==null || output.buckets!=bins || active!=null || activePrefix!=null || activeKeys!=null){
			throw new IllegalArgumentException("A worker fills one complete matching native DDL at a time");
		}
		output.clear();
		active=output;
		try{CardinalityTracker.forEachKmer(sequence, scheme.shortK, scheme.longK, false, true, this);}
		finally{active=null;}
	}

	/** Retains every distinct eligible consensus bin/key before maximum reduction.
	 * Multiple words compressed to the same pair receive the virtual bonus once. */
	public void fillPrefix(final byte[] sequence, final Prefix output){
		if(sequence==null || output==null || output.bins!=bins || active!=null || activePrefix!=null || activeKeys!=null){
			throw new IllegalArgumentException("Consensus prefix enumeration requires matching worker-owned scratch");
		}
		output.clear();
		activePrefix=output;
		try{CardinalityTracker.forEachKmer(sequence, scheme.shortK, scheme.longK, false, true, this);}
		finally{activePrefix=null;}
	}

	@Override
	public void accept(final long word, final int k){
		assert((active!=null || activePrefix!=null || activeKeys!=null) && (k==scheme.shortK || k==scheme.longK))
			: "The shared forward iterator must preserve the declared word spans before native routing: "+scheme.name;
		final boolean shortWord=k==scheme.shortK;
		final long tagged=(shortWord ? word : word&scheme.longMask)
			|BuildNcrnaDdlLayoutCounts.wordTag(k, shortWord, true);
		if(blacklist.contains(tagged)){return;}
		final long hash=Tools.hash64shift(tagged^seed);
		final int partitionBits=split.partitionBits;
		final int partition=BuildNcrnaDdlLayoutCounts.partitionFor(hash, bins, partitionBits, shortWord);
		if(active!=null){active.storeHashed(tagged, hash, partition, partitionBits);}
		else{
			//Exact high-selector replacement used by DynamicDemiLog.storeHashed;
			//keep every encoded key here instead of that method's bin maximum.
			final int bucket=((int)hash&((bins-1)>>>partitionBits))
				|(partition<<(Integer.numberOfTrailingZeros(bins)-partitionBits));
			final int key=DynamicDemiLog.encodeKey(hash, 4, 12);
			if(activePrefix!=null){activePrefix.add((bucket<<16)|key);}
			else{
				if(activeStats!=null){activeStats.observe(bucket, key, activeKeys[bucket]);}
				if(key>activeKeys[bucket]){
					final boolean present=activeReferenceKeys==null || activeReferenceKeys.contains(bucket, key);
					if(activeStats!=null && activeReferenceKeys!=null){
						activeStats.postingLookups++;
						if(!present){activeStats.rejectedCandidates++;}
					}
					if(present){activeKeys[bucket]=(char)key;}
				}
			}
		}
	}

	/** Events after the existing padding-word blacklist. Occupied visits include
	 * repeats of the incumbent key; different-key contests count challenger words,
	 * not unique key species. contestedBins counts each affected bin once.
	 */
	public static final class QueryStats{
		public QueryStats(final int bins_){
			validateBins(bins_);
			bins=bins_;
			contested=new boolean[bins];
		}
		private void clear(){
			words=0;
			occupiedVisits=0;
			differentKeyContests=0;
			contestedBins=0;
			postingLookups=0;
			rejectedCandidates=0;
			Arrays.fill(contested, false);
		}
		private void observe(final int bin, final int key, final int incumbent){
			words++;
			if(incumbent!=0){
				occupiedVisits++;
				if(key!=incumbent){
					differentKeyContests++;
					if(!contested[bin]){
						contested[bin]=true;
						contestedBins++;
					}
				}
			}
		}
		public long words, occupiedVisits, differentKeyContests, postingLookups, rejectedCandidates;
		public int contestedBins;
		public final int bins;
		private final boolean[] contested;
	}

	public static final class Prefix implements NcrnaDdlLayoutVotes.KeyPrefix{
		public Prefix(final int bins_){
			validateBins(bins_);
			bins=bins_;
		}
		/** Historical bonus: exactly one native maximum per nonempty bin. */
		public void setMaxima(final char[] maxima){
			if(maxima==null || maxima.length!=bins){throw new IllegalArgumentException("Consensus maxima must match this prefix width");}
			clear();
			for(int bin=0; bin<bins; bin++){
				if(maxima[bin]!=0){add((bin<<16)|maxima[bin]);}
			}
		}
		private void clear(){
			keys.clear();
			packed.clear();
		}
		private void add(final int key){if(keys.add(key)){packed.add(key);}}
		@Override public int buckets(){return bins;}
		@Override public int keyCount(){return packed.size;}
		@Override public int packedKey(final int index){return packed.get(index);}
		@Override public boolean contains(final int key){return keys.contains(key);}
		private final int bins;
		private final IntHashSet keys=new IntHashSet(256);
		private final IntList packed=new IntList();
	}

	/*--------------------------------------------------------------*/
	/*----------------          Blacklist           ----------------*/
	/*--------------------------------------------------------------*/

	/** Reuses the existing exported padding-table format. Scope is selected
	 * explicitly, never inferred from the filename or treated as an all-gene fit.
	 * Only the decided256short/2048long prefixes are retained. */
	public static LongHashSet readBlacklist(final String path, final String scope){
		return readBlacklist(path, scope, NcrnaDdlScheme.FORWARD8_MASKED10);
	}

	public static LongHashSet readBlacklist(final String path, final String scope, final NcrnaDdlScheme scheme){
		if(path==null || scope==null || scope.isEmpty() || scheme==null){
			throw new IllegalArgumentException("The padding word file and its literal fit_side scope are required");
		}
		final LongHashSet words=new LongHashSet(4096);
		final int[] counts=new int[2];
		final LineParser1 p=new LineParser1('\t');
		try(Input input=new Input(path)){
			RrnaResourceIO.header(input.reader, BLACKLIST_HEADER, path);
			for(byte[] row=input.reader.nextLine(); row!=null; row=input.reader.nextLine()){
				p.set(row);
				if(p.terms()!=8){throw new IllegalArgumentException("Padding table requires eight fields: "+path);}
				if(!p.termEquals("TRUE_WINDOW_PADDING", 0) || !p.termEquals(scope, 7)){continue;}
				final boolean shortWord=p.termEquals(scheme.shortWordForm, 1);
				if(!shortWord && !p.termEquals(scheme.longWordForm, 1)){
					throw new IllegalArgumentException("Selected padding scope must use declared DDL word scheme "+scheme.name);
				}
				final int part=shortWord ? 0 : 1, limit=shortWord ? 256 : 2048;
				final int rank=p.parseInt(2);
				if(rank>limit){continue;}
				final long raw=p.parseLong(3), tagged=p.parseLong(4);
				final int k=shortWord ? scheme.shortK : scheme.longK;
				if(rank!=counts[part]+1 || raw<0 || raw>=(1L<<(2*k))
						|| !shortWord && (raw&scheme.longMask)!=raw
						|| tagged!=(raw|BuildNcrnaDdlLayoutCounts.wordTag(k, shortWord, true))
						|| p.parseLong(5)<1 || !words.add(tagged)){
					throw new IllegalArgumentException("Padding prefixes need ordered ranks, valid native forward words/tags and distinct positive-frequency entries: "+path);
				}
				counts[part]++;
			}
		}
		if(counts[0]!=256 || counts[1]!=2048){
			throw new IllegalArgumentException("Selected padding scope lacks the decided256short/2048long prefix: "+counts[0]+"/"+counts[1]);
		}
		assert(words.size()==2304) : "Distinct length tags must conserve both complete padding prefixes";
		return words;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	public final int bins;
	public final long seed;
	public final NcrnaDdlScheme scheme;
	public final NcrnaDdlSplit split;
	private final LongHashSet blacklist;
	private DynamicDemiLog active;
	private Prefix activePrefix;
	private char[] activeKeys;
	private NcrnaDdlReferenceKeys activeReferenceKeys;
	private QueryStats activeStats;
	public static final String BLACKLIST_HEADER="definition\tword_form\trank\traw_word\ttagged_word\tfrequency\tforward_sequence\tfit_side";
}
