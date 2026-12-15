package prot;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.Arrays;

/** Exact bounded upper tail of one measured negative-score population.
 * Scores use the canonical float precision consumed by deployed assignment.
 * Callers deduplicate family/panel/query observations before insertion and use
 * separate instances for different metrics and panels. Ties retain multiplicity;
 * missing or failed alignments are not observations. No scoring policy is applied.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyNegativeScoreTail{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Allocates lazily up to capacity scores, independently of heuristic shortlist size. */
	public FamilyNegativeScoreTail(final int capacity_){
		require(capacity_>0 && capacity_<=Integer.MAX_VALUE-8,
			"Negative-score retention requires a positive representable array capacity");
		capacity=capacity_;
	}

	/** Restores a complete retained tail, including its original measured denominator. */
	public static FamilyNegativeScoreTail restore(final int capacity, final long measured,
			final float[] descending){
		require(descending!=null && measured>=0 && descending.length==Math.min((long)capacity, measured),
			"Retained negative scores must contain exactly min(capacity, measured) observations");
		final FamilyNegativeScoreTail result=new FamilyNegativeScoreTail(capacity);
		for(int i=0; i<descending.length; i++){
			require(Float.isFinite(descending[i]) &&
				(i==0 || Float.compare(descending[i-1], descending[i])>=0),
				"Retained negative scores must be finite and ordered from greatest to least");
			result.offerRetained(descending[i]);
		}
		result.measured=measured;
		assert(result.size==Math.min((long)capacity, measured)) :
			"Restored tail must support the same order statistics as its original population";
		return result;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Counts one unique observation of a finite measured score, retaining it only when it belongs in the top K.
	 * Equal scores from distinct observations retain their multiplicity.
	 */
	public void add(final float value){
		require(Float.isFinite(value),"An unmeasured or nonfinite alignment cannot enter a negative-score percentile");
		final long next=Math.addExact(measured, 1);
		offerRetained(value);
		measured=next;
		assert(size==Math.min((long)capacity, measured)) :
			"The full measured denominator and retained order-statistic support must agree";
	}

	/** Merges disjoint populations without replacing their denominators by retained lengths.
	 * A source must retain at least this capacity; otherwise missing scores could
	 * belong in the merged tail. The source remains unchanged.
	 */
	public void merge(final FamilyNegativeScoreTail other){
		require(other!=null && other!=this && other.capacity>=capacity,
			"Tail merge requires a distinct, disjoint population with at least the destination capacity");
		final long total=Math.addExact(measured, other.measured);
		for(int i=0; i<other.size; i++){offerRetained(other.heap[i]);}
		measured=total;
		assert(size==Math.min((long)capacity, measured)) :
			"Merging retained tails must preserve complete support for the destination's top K";
	}

	/** Returns the exact score at ascending rank ceil(p*M) for decimal fraction {@code 0<p<=1},
	 * where M is the full measured count.
	 * Acceptance uses score>cutoff, so ties can only reduce the number above it.
	 * A requested rank outside the retained tail fails rather than approximating.
	 */
	public float cutoff(final double percentile){
		final long rank=ascendingRank(percentile, measured);
		final long fromTop=measured-rank+1;
		require(fromTop<=size,"Requested negative percentile is outside retained support: p="+
			percentile+", measured="+measured+", requiredTop="+fromTop+", retained="+size);
		final float[] sorted=Arrays.copyOf(heap, size);
		Arrays.sort(sorted);
		return sorted[size-(int)fromTop];
	}

	/** Detached greatest-first scores for versioned evidence output; duplicates remain present. */
	public float[] descending(){
		final float[] result=Arrays.copyOf(heap, size);
		Arrays.sort(result);
		for(int left=0, right=size-1; left<right; left++, right--){
			final float value=result[left]; result[left]=result[right]; result[right]=value;
		}
		assert(result.length==Math.min((long)capacity, measured)) :
			"Serialized tails must preserve every retained observation and the separate measured count";
		return result;
	}

	public long measured(){return measured;}
	public int retained(){return size;}
	public int capacity(){return capacity;}

	/** Decimal arithmetic avoids a binary product nudging an integral rank upward.
	 * The public double is interpreted through its canonical decimal string.
	 */
	public static long ascendingRank(final double percentile, final long measured){
		require(Double.isFinite(percentile) && percentile>0 && percentile<=1 && measured>0,
			"A negative percentile requires 0<p<=1 and a nonempty measured population");
		final long rank=BigDecimal.valueOf(percentile).multiply(BigDecimal.valueOf(measured))
			.setScale(0, RoundingMode.CEILING).longValueExact();
		assert(rank>=1 && rank<=measured) :
			"The empirical percentile must select an actual observation, never an interpolated score";
		return rank;
	}

	/** Inserts into a primitive min-heap; used by add and coarse worker merges. */
	private void offerRetained(final float value){
		assert(Float.isFinite(value)) : "Only validated measured values may reach the score heap";
		if(size<capacity){
			if(size==heap.length){
				final int grown=(int)Math.min((long)capacity, Math.max(8L, 2L*heap.length));
				heap=Arrays.copyOf(heap, grown);
			}
			int child=size++;
			while(child>0){
				final int parent=(child-1)>>>1;
				if(Float.compare(heap[parent], value)<=0){break;}
				heap[child]=heap[parent]; child=parent;
			}
			heap[child]=value;
			return;
		}
		if(Float.compare(value, heap[0])<=0){return;}
		int parent=0;
		while(parent<size/2){
			int child=parent*2+1;
			if(child+1<size && Float.compare(heap[child+1], heap[child])<0){child++;}
			if(Float.compare(value, heap[child])<=0){break;}
			heap[parent]=heap[child]; parent=child;
		}
		heap[parent]=value;
	}

	private static void require(final boolean valid, final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final int capacity;
	private float[] heap=new float[0];
	private int size;
	private long measured;
}
