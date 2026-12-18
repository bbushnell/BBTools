package prot;

import java.util.Arrays;
import java.util.Comparator;

import dna.AminoAcid;
import map.IntHashSet;
import structures.IntList;

/**
 * D253 in-memory coordinate table for one original contig. Builds base-count
 * checkpoints once and extracts full-envelope feature contributions without
 * materializing, calling or searching a truncated sequence. This bounded kernel
 * does not read a corpus, sample bins, assign taxonomy or launch training.
 *
 * Its inputs are source bytes, existing annotations, and intervals supplied by the caller.
 *
 * @author Nilou
 */
final class MagQCCoordinateMask{

	private MagQCCoordinateMask(){}

	/** Encodes one nonempty zero-based half-open interval for primitive sorting. */
	static long range(final int start, final int end){
		if(start<0 || end<=start){throw new IllegalArgumentException("Invalid retained interval: "+start+".."+end);}
		return ((long)start<<32)|(end&0xffffffffL);
	}

	/**
	 * Unions overlapping ranges within one contig/copy. Adjacent ranges merge only
	 * when explicitly continuous; false preserves a physical fragment boundary.
	 * Call separately for distinct copies/contigs; their coordinates cannot union.
	 *
	 * Sorts a copy of the ranges for one contig copy and validates each range. Overlapping
	 * ranges merge. Set {@code joinAdjacent} for continuous intervals or pass
	 * false to preserve physical fragment boundaries at shared endpoints.
	 * Normalize each contig copy separately.
	 */
	static long[] normalize(final long[] ranges, final int length, final boolean joinAdjacent){
		if(ranges==null || length<1){throw new IllegalArgumentException("A mask requires ranges and a positive contig length");}
		final long[] sorted=ranges.clone(); Arrays.sort(sorted);
		int size=0;
		for(final long value:sorted){
			final int start=(int)(value>>>32), end=(int)value;
			if(start<0 || end<=start || end>length){throw new IllegalArgumentException("Mask outside contig length "+length);}
			if(size>0){
				final int previousEnd=(int)sorted[size-1];
				if(start<previousEnd || (joinAdjacent && start==previousEnd)){
					sorted[size-1]=range((int)(sorted[size-1]>>>32), Math.max(previousEnd, end)); continue;
				}
			}
			sorted[size++]=value;
		}
		assert(size<=ranges.length) : "Interval union cannot create new retained fragments";
		return Arrays.copyOf(sorted, size);
	}

	/**
	 * One stable annotation identity; multipart CDS retain every physical row.
	 *
	 * Stores each physical row as a separate interval.
	 */
	static final class Feature{

		/** Creates one annotation with explicit per-CDS-row family ranks (-1 unmapped). */
		Feature(final int identity_, final int kind_, final int[] starts_, final int[] ends_,
				final int[] families_, final int anticodon_){
			this(identity_, kind_, starts_, ends_, families_, anticodon_, '.');
		}

		/**
		 * Preserves the original annotation strand; a dot records unknown, never an inferred direction.
		 *
		 * Preserves the supplied strand and represents an unknown direction with a dot.
		 */
		Feature(final int identity_, final int kind_, final int[] starts_, final int[] ends_,
				final int[] families_, final int anticodon_, final char strand_){
			if(strand_!='+' && strand_!='-' && strand_!='.'){
				throw new IllegalArgumentException("Unsupported annotation strand: "+strand_);
			}
			strand=strand_;
			if(identity_<0 || kind_<CDS || kind_>LAST_GENERIC_RNA || starts_==null || ends_==null || families_==null
					|| starts_.length==0 || starts_.length!=ends_.length || starts_.length!=families_.length){
				throw new IllegalArgumentException("Feature identity/type/physical-row arrays are invalid");
			}
			if(kind_!=CDS && starts_.length!=1){throw new IllegalArgumentException("RNA requires one physical envelope in this schema");}
			if(anticodon_<-1 || anticodon_>=64 || (kind_!=TRNA && anticodon_!=-1)){
				throw new IllegalArgumentException("Only tRNA may carry a structural anticodon code");
			}
			starts=starts_.clone(); ends=ends_.clone(); families=families_.clone();
			for(int i=0; i<starts.length; i++){
				if(starts[i]<0 || ends[i]<=starts[i] || (i>0 && starts[i]<ends[i-1])
						|| families[i]<-1 || (kind_!=CDS && families[i]!=-1)){
					throw new IllegalArgumentException("Physical parts must be sorted, nonoverlapping and correctly typed");
				}
			}
			identity=identity_; kind=kind_; anticodon=anticodon_;
			start=starts[0]; end=ends[ends.length-1];
		}

		final int identity, kind, anticodon, start, end;
		/** Exact annotation parity includes physical parts, family ranks, identity and strand. */
		boolean sameContents(final Feature other){
			return other!=null && identity==other.identity && kind==other.kind && anticodon==other.anticodon
				&& start==other.start && end==other.end && strand==other.strand
				&& Arrays.equals(starts, other.starts) && Arrays.equals(ends, other.ends) && Arrays.equals(families, other.families);
		}
		/** Number of physical query rows; legacy breakpoint replay requires one row per identity. */
		int partCount(){return starts.length;}
		/**
		 * Conservative retained-allocation accounting, not a measurement of JVM used heap.
		 * Allows 64 bytes per object, 32 per private array and 4 per element of each of the three int arrays, including alignment.
		 */
		long accountedResidentBytes(){return 160L+4L*starts.length+4L*ends.length+4L*families.length;}
		/** Reads a stable family rank without exposing the immutable backing array. */
		int family(final int part){return families[part];}
		/** Annotated bases exclude gaps between multipart rows. */
		long annotatedLength(){long total=0; for(int i=0; i<starts.length; i++){total+=ends[i]-starts[i];} return total;}
		/**
		 * Counts retained annotated bases on one fragment, never across different copies.
		 *
		 * Counts retained annotated bases within one fragment of this contig copy.
		 */
		long retainedLength(int from, int to){
			assert(from>=0 && to>from) : "Retention uses a validated nonempty fragment";
			long total=0; for(int i=0; i<starts.length; i++){total+=Math.max(0, Math.min(to, ends[i])-Math.max(from, starts[i]));} return total;
		}
		final char strand;
		private final int[] starts, ends, families;
	}

	/**
	 * Immutable source bytes, sorted features and compact positional count checkpoints.
	 *
	 * Immutable contig data, with annotations sorted by start and indexed base-count checkpoints.
	 */
	static final class Table{

		/**
		 * Takes defensive copies so callers cannot mutate the pinned geometry after indexing.
		 *
		 * Copies the base array and the array of references to immutable features.
		 */
		Table(final String contig_, final int tid_, final byte[] bases_, final Feature[] features_, final int familyCount_){
			this(contig_, tid_, bases_, features_, familyCount_, false);
		}

		/**
		 * Distinguishes an observed zero from a legacy source that never captured generic RNA.
		 *
		 * Records generic RNA availability so an observed zero stays distinct from missing measurements.
		 */
		Table(final String contig_, final int tid_, final byte[] bases_, final Feature[] features_, final int familyCount_,
				final boolean genericRnaAvailable_){
			if(contig_==null || contig_.isEmpty() || tid_<1 || bases_==null || bases_.length==0
					|| features_==null || familyCount_<1){throw new IllegalArgumentException("Invalid contig table identity or inputs");}
			contig=contig_;
			tid=tid_;
			familyCount=familyCount_;
			bases=bases_.clone();
			features=features_.clone();
			genericRnaAvailable=genericRnaAvailable_;
			final IntHashSet identities=new IntHashSet();
			long coding=0, squared=0;
			for(final Feature feature:features){
				if(feature==null || feature.end>bases.length || !identities.add(feature.identity)){
					throw new IllegalArgumentException("Duplicate identity or feature outside source contig "+contig);
				}
				if(feature.kind>=FIRST_GENERIC_RNA && !genericRnaAvailable){
					throw new IllegalArgumentException("Generic RNA features require the expanded source-map schema: "+contig);
				}
				for(int part=0; part<feature.families.length; part++){
					final int family=feature.families[part];
					if(feature.kind==CDS){
						final long length=feature.ends[part]-feature.starts[part];
						coding=Math.addExact(coding, length); squared=Math.addExact(squared, length*length);
					}
					if(family>=familyCount){throw new IllegalArgumentException("Feature family rank outside pinned vocabulary: "+family);}
				}
			}
			if(coding>Integer.MAX_VALUE){throw new IllegalArgumentException("Coding sum exceeds the native cache integer field");}
			Arrays.sort(features, new Comparator<Feature>(){
				@Override
				public int compare(final Feature a, final Feature b){return Integer.compare(a.start, b.start);}
			});
			prefixMaxEnd=new int[features.length];
			for(int i=0; i<features.length; i++){
				prefixMaxEnd[i]=Math.max(i==0 ? 0 : prefixMaxEnd[i-1], features[i].end);
			}
			checkpoints=new int[bases.length/BLOCK+1][TRACKS];
			final int[] counts=new int[TRACKS];
			for(int i=0; i<bases.length; i++){
				if(bases[i]<0){throw new IllegalArgumentException("Non-ASCII source base at "+i);}
				addBase(i, counts, 1);
				if((i+1)%BLOCK==0){System.arraycopy(counts, 0, checkpoints[(i+1)/BLOCK], 0, TRACKS);}
			}
		}

		/** Returns the pinned original length, including bases outside all selected masks. */
		int length(){return bases.length;}

		/**
		 * Exact whole-contig equality binds a new caller's input to retained panel coordinates.
		 *
		 * Compares the full source bytes before reusing the contig's panel coordinates.
		 */
		boolean sameBases(final byte[] other){
			assert(other!=null) : "Panel source equivalence requires actual called-assembly bases";
			return Arrays.equals(bases, other);
		}

		/**
		 * Compares actual ordered source bytes/features without exposing mutable arrays or relying on hashes.
		 *
		 * Compares contig metadata, source bytes, and the complete ordered annotation records.
		 */
		boolean sameContents(final Table other){
			if(other==null || tid!=other.tid || familyCount!=other.familyCount || genericRnaAvailable!=other.genericRnaAvailable || !contig.equals(other.contig)
					|| !Arrays.equals(bases, other.bases) || features.length!=other.features.length){return false;}
			for(int i=0; i<features.length; i++){if(!features[i].sameContents(other.features[i])){return false;}}
			return true;
		}

		/** Number of immutable annotation identities, including RNA. */
		int featureCount(){return features.length;}
		/**
		 * Includes actual base/checkpoint/feature array lengths for the production
		 * map-store budget. Shared strings/features are deliberately charged again;
		 * this bound does not describe transient import objects or actual GC heap.
		 *
		 * Estimates a conservative byte budget from the base, checkpoint, and
		 * feature array lengths. Each table charges shared strings and features
		 * in full. This accounting covers only objects retained after import and
		 * uses allocation allowances in place of JVM heap measurements.
		 */
		long accountedResidentBytes(){
			long bytes=256L+2L*contig.length()+bases.length+8L*features.length+4L*prefixMaxEnd.length+8L*checkpoints.length;
			for(final int[] row:checkpoints){bytes=Math.addExact(bytes, 32L+4L*row.length);}
			for(final Feature feature:features){bytes=Math.addExact(bytes, feature.accountedResidentBytes());}
			return bytes;
		}

		/** Returns an immutable annotation for provenance/strand inspection. */
		Feature feature(final int index){return features[index];}

		/**
		 * Extracts one physical fragment. The returned row uses the existing MVM
		 * sufficient-statistic contract; reference CDS identities remain separate.
		 * Workspace is reusable but must not be shared by concurrent callers.
		 *
		 * Summarizes one physical fragment for {@code MagQCVectorMaker}. The default
		 * counts annotations only when their full envelopes lie within the fragment.
		 * The observation carries source CDS identities separately from feature
		 * counts. Each concurrent caller needs its own reusable workspace.
		 */
		Observation observe(final int start, final int end, final Workspace work){
			return observe(start, end, work, 0);
		}

		/**
		 * Optional D253 partial-CDS policy. A cut physical CDS row contributes its
		 * clipped length and original family if at least minPartialCds bases remain.
		 * RNA still requires its full envelope. Zero preserves the historical rule.
		 * This is a coordinate approximation, not a new caller or family alignment.
		 */
		Observation observe(final int start, final int end, final Workspace work, final int minPartialCds){
			return observe(start, end, work, minPartialCds, null);
		}

		/** Rejects impossible clipped-family assignments without removing the CDS observation or its identity. */
		Observation observe(final int start, final int end, final Workspace work, final int minPartialCds,
				final MagQCCoordinateFamilyFilter filter){
			return observe(start, end, work, minPartialCds, filter, null);
		}

		/** Omits explicit CDS contributions for intact breakpoint examples; base/RNA tracks are unchanged. */
		Observation observe(final int start, final int end, final Workspace work, final int minPartialCds,
				final MagQCCoordinateFamilyFilter filter, final IntHashSet removed){
			return observe(start, end, work, minPartialCds, filter, removed, 0);
		}

		/** The v1.3 coordinate approximation retains CDS/RNA at a recorded percentage of annotated length. */
		Observation observeFraction(final int start, final int end, final Workspace work, final int percent){
			return observeFraction(start, end, work, percent, false);
		}

		/**
		 * Optional label identities share the observation retention decision; legacy rows avoid extra arrays.
		 *
		 * Only retained 16S, 23S, 5S and tRNA annotations carry those identities.
		 * Calls without RNA identities share empty arrays.
		 */
		Observation observeFraction(final int start, final int end, final Workspace work, final int percent,
				final boolean rnaIdentities){
			if(percent<1 || percent>100){throw new IllegalArgumentException("Gene retention percent must be1..100");}
			return observe(start, end, work, 0, null, null, percent, rnaIdentities);
		}

		/**
		 * Shares exact base tracks and native accumulators while keeping historical policies unchanged.
		 *
		 * This call disables optional RNA identity collection.
		 */
		private Observation observe(final int start, final int end, final Workspace work, final int minPartialCds,
				final MagQCCoordinateFamilyFilter filter, final IntHashSet removed, final int percent){
			return observe(start, end, work, minPartialCds, filter, removed, percent, false);
		}

		private Observation observe(final int start, final int end, final Workspace work, final int minPartialCds,
				final MagQCCoordinateFamilyFilter filter, final IntHashSet removed, final int percent, final boolean rnaIdentities){
			if(start<0 || end<=start || end>bases.length || work==null){throw new IllegalArgumentException("Invalid observation range/workspace");}
			if(minPartialCds!=0 && minPartialCds<3){throw new IllegalArgumentException("Partial-CDS minimum must be zero or at least one codon");}
			if(filter!=null && (minPartialCds!=80 || filter.familyCount()!=familyCount)){
				throw new IllegalArgumentException("Clipped-family filtering requires partial80 and the bound family width");
			}
			work.clear();
			addPrefix(end, work.counts, 1);
			addPrefix(start, work.counts, -1);
			// Prefix dimers are indexed by their right base. Remove the pair straddling the left cut.
			if(start>0){
				final int a=AminoAcid.baseToNumber[bases[start-1]], b=AminoAcid.baseToNumber[bases[start]];
				if(a>=0 && b>=0){work.counts[2+(a<<2)+b]--;}
			}
			final CacheBuilder.Acc acc=work.acc;
			for(int i=minPartialCds==0 && percent==0 ? firstFeature(start) : firstIntersection(start); i<features.length && features[i].start<end; i++){
				final Feature feature=features[i];
				final boolean intact=feature.start>=start && feature.end<=end;
				if(percent>0){
					if(100L*feature.retainedLength(start, end)<percent*feature.annotatedLength()){continue;}
				}else if(!intact && (minPartialCds==0 || feature.kind!=CDS)){continue;}
				if(feature.kind==CDS){
					if(removed!=null && removed.contains(feature.identity)){continue;}
					boolean retained=false;
					for(int j=0; j<feature.starts.length; j++){
						final int a=Math.max(start, feature.starts[j]), b=Math.min(end, feature.ends[j]);
						final boolean clipped=a!=feature.starts[j] || b!=feature.ends[j];
						if(b<=a || (clipped && b-a<minPartialCds)){continue;}
						acc.addCds(a+1L, b); retained=true;
						final int rank=feature.families[j];
						if(rank>=0 && (!clipped || filter==null || filter.passes(rank, b-a))){
							acc.mapped++; acc.fam.put(rank, Math.max(0, acc.fam.get(rank))+1);
						}
					}
					if(retained){work.identities.add(feature.identity);}
				}else if(feature.kind>=FIRST_GENERIC_RNA){
					acc.addGenericRna(feature.kind-FIRST_GENERIC_RNA);
				}else if(feature.kind==TRNA){
					acc.addTrna(feature.anticodon);
				}else{
					acc.addRrna(RRNA_TYPES[feature.kind-1]);
				}
				if(rnaIdentities && feature.kind!=CDS && feature.kind!=ROTHER && feature.kind<=TRNA){
					work.rnaIdentities.add(feature.identity); work.rnaKinds.add(feature.kind);
				}
			}
			final MagQCVectorMaker.Contig row=new MagQCVectorMaker.Contig();
			row.tid=tid; row.name=contig; row.length=end-start; row.gc=work.counts[0]; row.acgt=work.counts[1];
			row.cds=acc.cds; row.mapped=acc.mapped; row.coding=acc.coding; row.glenSum=acc.glenSum; row.glenSq=acc.glenSq;
			row.r16=acc.r16; row.r23=acc.r23; row.r5=acc.r5; row.rother=acc.rother; row.trna=acc.trna;
			if(genericRnaAvailable){row.genericRna=acc.genericRna==null ? new int[MagQCObservationLayout.GENERIC_COUNT] : acc.genericRna.clone();}
			row.dimer=Arrays.copyOfRange(work.counts, 2, TRACKS);
			final int[] keys=acc.fam.keys();
			for(final int key:keys){if(key!=acc.fam.invalid()){work.ranks.add(key);}}
			row.famRank=work.ranks.toArray();
			Arrays.sort(row.famRank);
			row.famCount=new int[row.famRank.length];
			for(int i=0; i<row.famRank.length; i++){row.famCount[i]=acc.fam.get(row.famRank[i]);}
			work.ranks.clear(); work.values.clear();
			for(int i=0; i<64; i++){
				final int n=acc.anticodon.get(i);
				if(n>0){work.ranks.add(i); work.values.add(n);}
			}
			row.antiRank=work.ranks.toArray(); row.antiCount=work.values.toArray();
			assert(row.gc>=0 && row.gc<=row.acgt && row.acgt<=row.length)
				: "Coordinate prefix subtraction must preserve native GC/ACGT conservation";
			return new Observation(row, work.identities.toArray(), start, end,
				rnaIdentities ? work.rnaIdentities.toArray() : EMPTY,
				rnaIdentities ? work.rnaKinds.toArray() : EMPTY);
		}

		/**
		 * Binary-searches the first eligible envelope start; annotations crossing the left cut are absent.
		 *
		 * The first eligible envelope starts at or after the fragment start.
		 */
		private int firstFeature(final int start){
			assert(start>=0 && start<=bases.length) : "Feature lookup is bounded by validated source coordinates";
			int low=0, high=features.length;
			while(low<high){final int mid=(low+high)>>>1; if(features[mid].start<start){low=mid+1;}else{high=mid;}}
			return low;
		}

		/**
		 * Finds the earliest possible left-crossing envelope without scanning the contig prefix.
		 *
		 * Uses prefix maximum ends for that search.
		 */
		private int firstIntersection(final int start){
			assert(start>=0 && start<=bases.length) : "Intersection search uses validated source coordinates";
			int low=0, high=prefixMaxEnd.length;
			while(low<high){final int mid=(low+high)>>>1; if(prefixMaxEnd[mid]<=start){low=mid+1;}else{high=mid;}}
			return low;
		}

		/** Adds one prefix in O(tracks+BLOCK), independent of total retained span length. */
		private void addPrefix(final int end, final int[] counts, final int sign){
			assert(end>=0 && end<=bases.length) : "Prefix position must belong to the pinned contig";
			final int block=end/BLOCK;
			for(int i=0; i<TRACKS; i++){counts[i]+=sign*checkpoints[block][i];}
			for(int i=block*BLOCK; i<end; i++){addBase(i, counts, sign);}
		}

		/** Uses CacheBuilder's GC/ACGT definition and KmerTracker's native dimer index. */
		private void addBase(final int i, final int[] counts, final int sign){
			assert(i>=0 && i<bases.length) : "Base track lookup cannot cross a source boundary";
			final byte b=bases[i];
			switch(b){
				case 'C': case 'c': case 'G': case 'g': counts[0]+=sign; counts[1]+=sign; break;
				case 'A': case 'a': case 'T': case 't': counts[1]+=sign; break;
				default: break;
			}
			if(i>0){
				final int left=AminoAcid.baseToNumber[bases[i-1]], right=AminoAcid.baseToNumber[b];
				if(left>=0 && right>=0){counts[2+(left<<2)+right]+=sign;}
			}
		}

		final String contig;
		final int tid, familyCount;
		final boolean genericRnaAvailable;
		private final byte[] bases;
		private final Feature[] features;
		private final int[] prefixMaxEnd;
		private final int[][] checkpoints;
	}

	/**
	 * Retained feature statistics and unique CDS identities for one fragment/copy.
	 *
	 * Coordinates are zero-based and half-open.
	 */
	static final class Observation{
		Observation(final MagQCVectorMaker.Contig row_, final int[] identities_, final int start_, final int end_){
			this(row_, identities_, start_, end_, EMPTY, EMPTY);
		}
		Observation(final MagQCVectorMaker.Contig row_, final int[] identities_, final int start_, final int end_,
				final int[] rnaIdentities_, final int[] rnaKinds_){
			assert(row_!=null && identities_!=null) : "Observation must bind feature and independent truth inputs";
			assert(rnaIdentities_!=null && rnaKinds_!=null && rnaIdentities_.length==rnaKinds_.length)
				: "RNA labels need the identity and kind from the same retained feature";
			row=row_; identities=identities_; start=start_; end=end_;
			rnaIdentities=rnaIdentities_; rnaKinds=rnaKinds_;
		}
		final MagQCVectorMaker.Contig row;
		final int[] identities;
		final int[] rnaIdentities, rnaKinds;
		final int start, end;
	}

	/**
	 * Worker-local scratch; returned observations own their arrays.
	 *
	 * Clearing the scratch leaves previously returned observations intact.
	 */
	static final class Workspace{
		/** Resets existing native feature accumulators without per-feature scratch allocation. */
		void clear(){
			assert(counts.length==TRACKS) : "Coordinate prefix scratch requires all base/dimer tracks";
			Arrays.fill(counts, 0); identities.clear(); ranks.clear(); values.clear();
			rnaIdentities.clear(); rnaKinds.clear();
			acc.cds=acc.coding=acc.r16=acc.r23=acc.r5=acc.rother=acc.trna=acc.mapped=0;
			acc.glenSum=acc.glenSq=0; acc.fam.clear(); acc.anticodon.clear();
			if(acc.genericRna!=null){Arrays.fill(acc.genericRna, 0);}
		}
		final CacheBuilder.Acc acc=new CacheBuilder.Acc();
		final int[] counts=new int[TRACKS];
		final IntList identities=new IntList(), ranks=new IntList(), values=new IntList();
		final IntList rnaIdentities=new IntList(), rnaKinds=new IntList();
	}

	static final int CDS=0, R16=1, R23=2, R5=3, ROTHER=4, TRNA=5;
	static final int FIRST_GENERIC_RNA=6, LAST_GENERIC_RNA=FIRST_GENERIC_RNA+MagQCObservationLayout.GENERIC_COUNT-1;
	private static final int BLOCK=1024, TRACKS=18;
	private static final int[] EMPTY=new int[0];
	private static final String[] RRNA_TYPES={"16S", "23S", "5S", "other"};
}
