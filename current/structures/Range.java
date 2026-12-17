package structures;
import java.util.ArrayList;
import java.util.Collections;

import shared.Tools;


/**
 * Mutable inclusive integer range, usually using zero-based, base-centered sequence coordinates.
 * Construction asserts ordered endpoints but permits negative coordinates.
 * Equality and ordering use endpoints only; obj1 is a borrowed association.
 * Callers must serialize mutation and preserve any ordering needed by searches.
 */
public class Range implements Comparable<Range>, Cloneable{

	/**
	 * Constructs a range from start to end coordinates.
	 * @param aa Start coordinate (inclusive)
	 * @param bb End coordinate (inclusive)
	 */
	public Range(int aa, int bb){
		assert(aa<=bb) : aa+">"+bb;
		a=aa;
		b=bb;
	}

	/**
	 * Constructs a range with an associated object.
	 * @param aa Start coordinate (inclusive)
	 * @param bb End coordinate (inclusive)
	 * @param oo Object to associate with this range
	 */
	public Range(int aa, int bb, Object oo){
		assert(aa<=bb) : aa+">"+bb;
		a=aa;
		b=bb;
		obj1=oo;
	}

	/** Creates a shallow copy, retaining the same associated object.
	 * @return A distinct Range with the same field values */
	public Range clone(){
		try{
			return (Range)super.clone();
		}catch(CloneNotSupportedException e){
			throw new RuntimeException(e);
		}
	}

	/*--------------------------------------------------------------*/

	/**
	 * Tests if this range includes a specific position.
	 * @param p Position to test
	 * @return true if position is within range bounds (inclusive)
	 */
	public boolean includes(int p){
		return p>=a && p<=b;
	}

	/**
	 * Tests if this range intersects with another range defined by coordinates.
	 * @param p1 Start coordinate of test range
	 * @param p2 End coordinate of test range
	 * @return true if ranges overlap
	 */
	public boolean intersects(int p1, int p2){
		return overlaps(a, b, p1, p2);
	}

	/**
	 * Tests if this range overlaps with a Feature.
	 * @param f Feature to test against
	 * @return true if this range overlaps the feature's coordinates
	 */
	public <K extends Feature> boolean overlaps(K f){
		return intersects(f.start(), f.stop());
	}

	/**
	 * Tests if this range overlaps with another range.
	 * @param f Range to test against
	 * @return true if ranges overlap
	 */
	public boolean overlaps(Range f){
		return intersects(f.a, f.b);
	}

	/**
	 * Calculates the overlap length between this range and another.
	 * @param f Range to calculate overlap with
	 * @return Positive overlap length, zero for adjacency, or negative gap length
	 */
	public int overlap(Range f){
		return overlap(a, b, f.a, f.b);
	}

	/**
	 * Tests if this range is adjacent to another range.
	 * @param p1 Start coordinate of test range
	 * @param p2 End coordinate of test range
	 * @return true if ranges touch but don't overlap
	 */
	public boolean adjacent(int p1, int p2){
		return adjacent(a, b, p1, p2);
	}

	/**
	 * Tests if this range is adjacent to a specific position.
	 * @param p1 Position to test
	 * @return true if position is adjacent to range boundary
	 */
	public boolean adjacent(int p1){
		return adjacent(a, b, p1);
	}

	/**
	 * Tests if this range touches another range (overlaps or is adjacent).
	 * @param p1 Start coordinate of test range
	 * @param p2 End coordinate of test range
	 * @return true if ranges touch or overlap
	 */
	public boolean touches(int p1, int p2){
		return touch(a, b, p1, p2);
	}

	/**
	 * Tests if this range touches a specific position.
	 * @param p1 Position to test
	 * @return true if position touches or overlaps the range
	 */
	public boolean touches(int p1){
		return touch(a, b, p1);
	}

	/**
	 * Tests if this range completely includes another range.
	 * @param p1 Start coordinate of test range
	 * @param p2 End coordinate of test range
	 * @return true if test range is completely contained within this range
	 */
	public boolean includes(int p1, int p2){
		return include(a, b, p1, p2);
	}

	/*--------------------------------------------------------------*/

	/**
	 * Tests if this range intersects with another range.
	 * @param r Range to test against
	 * @return true if ranges overlap
	 */
	public boolean intersects(Range r){
		return intersects(r.a, r.b);
	}

	/**
	 * Tests if this range touches another range (overlaps or is adjacent).
	 * @param r Range to test against
	 * @return true if ranges touch or overlap
	 */
	public boolean touches(Range r){
		return (intersects(r.a, r.b) || adjacent(r.a, r.b));
	}

	/**
	 * Tests if this range completely includes another range.
	 * @param r Range to test
	 * @return true if test range is completely contained within this range
	 */
	public boolean includes(Range r){
		return includes(r.a, r.b);
	}

	/**
	 * Returns b-a+1, including zero or negative results after one-sided clamping.
	 * Asserts that the result fits in an int when assertions are enabled.
	 */
	public int length(){
		final long length=(long)b-a+1;
		assert(length==(int)length) : "Range.length requires an int-representable result: "+a+", "+b+" -> "+length;
		return (int)length;
	}

	/*--------------------------------------------------------------*/

	/**
	 * Creates a new range that encompasses both this range and another.
	 * Ranges must touch (overlap or be adjacent) for merging to be valid.
	 * @param r Range to merge with
	 * @return New range spanning both input ranges
	 */
	public Range merge(Range r){
		assert(touches(r));
		Range r2=new Range(min(a, r.a), max(b, r.b), obj1);

		assert(r2.includes(this));
		assert(r2.includes(r));
		assert(r2.length()<=(long)length()+r.length()) :
				"Merging touching ranges cannot exceed their combined lengths: "+this+", "+r+" -> "+r2;
		return r2;
	}

	/**
	 * Extends this range to encompass another range.
	 * Modifies this range in-place rather than creating a new one.
	 * @param r Range to absorb
	 */
	public void absorb(Range r){
		assert(touches(r));
		a=min(a, r.a);
		b=max(b, r.b);
	}

	/** Extends this range to include a specific position.
	 * @param p Position to absorb into the range */
	public void absorb(int p){
		assert(touches(p));
		a=min(a, p);
		b=max(b, p);
	}

	/**
	 * Raises the start to at least zero and lowers the end to at most length-1.
	 * This one-sided clamping can leave an empty range with a greater than b;
	 * it does not move a wholly out-of-bounds range onto the sequence.
	 * @param length Maximum sequence length (exclusive upper bound)
	 */
	public void fixBounds(int length){
		a=Tools.max(0, a);
		b=Tools.min(length-1, b);
	}

	@Override
	public int hashCode(){
		return Integer.rotateLeft(~a, 16)^b;
	}

	@Override
	public boolean equals(Object r){
		if(!(r instanceof Range)){return false;}
		return equals((Range)r);
	}

	/**
	 * Tests equality with another range based on coordinates.
	 * @param r Range to compare with; may be null
	 * @return true if r is non-null and both endpoints match
	 */
	public boolean equals(Range r){
		return r!=null && a==r.a && b==r.b;
	}

	/** Orders by start, then end, without overflowing endpoint differences. */
	@Override
	public int compareTo(Range r){
		final long difference=(a!=r.a ? (long)a-r.a : (long)b-r.b);
		final int result=(int)difference;
		// Preserve the historical difference when it fits; otherwise preserve its sign.
		return result==difference ? result : (difference<0 ? -1 : 1);
	}

	@Override
	public String toString(){
		return a+(a==b ? "" : ("-"+b));
	}

	/**
	 * Appends range representation to a ByteBuilder.
	 * @param bb ByteBuilder to append to
	 * @return The modified ByteBuilder
	 */
	public ByteBuilder appendTo(ByteBuilder bb){
		bb.append(a);
		return (b==a ? bb : bb.dash().append(b));
	}

	/*--------------------------------------------------------------*/

	/**
	 * Merges overlapping and adjacent ranges in a list.
	 * Modifies the input list by absorbing each merged range into its predecessor
	 * and removing the resulting null slots. Input entries must be non-null and
	 * already sorted when sort is false.
	 *
	 * @param ranges List of ranges to merge
	 * @param sort Whether to sort the list first
	 * @return Number of ranges that were merged and removed
	 */
	public static int mergeList(ArrayList<Range> ranges, boolean sort){
		if(ranges.size()<2){return 0;}
		if(sort){Collections.sort(ranges);}

		Range current=ranges.get(0);
		int removed=0;
		for(int i=1; i<ranges.size(); i++){
			Range r=ranges.get(i);
			if(current.touches(r)){
				current.absorb(r);
				ranges.set(i, null);
				removed++;
			}else{
				current=r;
			}
		}
		if(removed>0){
			Tools.condenseStrict(ranges);
		}
		return removed;
	}

	/**
	 * Tests if a coordinate range includes a specific position.
	 *
	 * @param a1 Range start coordinate
	 * @param b1 Range end coordinate
	 * @param p Position to test
	 * @return true if position is within range bounds (inclusive)
	 */
	public static boolean include(int a1, int b1, int p){
		assert(a1<=b1) : a1+", "+b1+", "+p;
		return p>=a1 && p<=b1;
	}

	/**
	 * Tests if one coordinate range completely includes another.
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return true if second range is completely contained within first
	 */
	public static boolean include(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2>=a1 && b2<=b1;
	}

	/**
	 * Tests if two coordinate ranges overlap.
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return true if ranges overlap
	 */
	public static boolean overlaps(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2<=b1 && b2>=a1;
	}

	/**
	 * Calculates overlap length between two coordinate ranges.
	 * Adjacent ranges return zero; separated ranges return the negated gap length.
	 * Asserts that the result fits in an int when assertions are enabled.
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return Positive overlap length, zero for adjacency, or negative gap length
	 */
	public static int overlap(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		if(a1>a2){return overlap(a2, b2, a1, b1);}
		assert(a1<=a2);
//		System.err.println("Overlap("+a1+", "+b1+", "+a2+", "+b2+")");
		final long overlap=(long)min(b1, b2)-a2+1;
		assert(overlap==(int)overlap) : "Range.overlap requires an int-representable overlap or negated gap: "+
				a1+", "+b1+", "+a2+", "+b2+" -> "+overlap;
		return (int)overlap;
	}

	/**
	 * Calculates asymmetry between two ranges when aligned.
	 * Measures how much one range extends beyond the other on each side.
	 * Uses wide endpoint differences and asserts that the result fits in an int
	 * when assertions are enabled.
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return Measure of range asymmetry
	 */
	public static int lopsidedness(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		if(a1>a2){return lopsidedness(a2, b2, a1, b1);}
		assert(a1<=a2);
		final long left=(long)a2-a1;
		final long right=(long)b2-b1;
		final long result=Tools.mid(0L, left, right);
		assert(result==(int)result) : "Range.lopsidedness requires an int-representable asymmetry: "+
				a1+", "+b1+", "+a2+", "+b2+" -> "+result;
		return (int)result;
	}

	/**
	 * Tests if a coordinate range touches a position (overlaps or is adjacent).
	 *
	 * @param a1 Range start coordinate
	 * @param b1 Range end coordinate
	 * @param p Position to test
	 * @return true if position touches or overlaps the range
	 */
	public static boolean touch(int a1, int b1, int p){
		assert(a1<=b1) : a1+", "+b1+", "+p;
		return p<=(long)b1+1 && p>=(long)a1-1;
	}

	//Adjacent or overlapping
	/**
	 * Tests if two coordinate ranges touch (overlap or are adjacent).
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return true if ranges touch or overlap
	 */
	public static boolean touch(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2<=(long)b1+1 && b2>=(long)a1-1;
	}

	/**
	 * Tests if a position is adjacent to a coordinate range.
	 *
	 * @param a1 Range start coordinate
	 * @param b1 Range end coordinate
	 * @param p Position to test
	 * @return true if position is exactly adjacent to range boundary
	 */
	public static boolean adjacent(int a1, int b1, int p){
		assert(a1<=b1) : a1+", "+b1+", "+p;
		return p==(long)b1+1 || p==(long)a1-1;
	}

	//Touch but don't overlap
	/**
	 * Tests if two coordinate ranges are adjacent but don't overlap.
	 *
	 * @param a1 First range start
	 * @param b1 First range end
	 * @param a2 Second range start
	 * @param b2 Second range end
	 * @return true if ranges touch but don't overlap
	 */
	public static boolean adjacent(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2==(long)b1+1 || b2==(long)a1-1;
	}

	private static final int min(int x, int y){return x<y ? x : y;}
	private static final int max(int x, int y){return x>y ? x : y;}

	/*--------------------------------------------------------------*/

	/**
	 * Partitions feature endpoints into non-overlapping inclusive ranges.
	 * Input features use nonnegative, ordered endpoints. Gaps between features may
	 * produce ranges too. Returned ranges have no associated feature lists until
	 * {@link #populateRanges(Range[], ArrayList)} is called.
	 * @param features Features whose start and stop coordinates define the partition
	 * @return Partition ranges, or null if none were produced; null/empty input asserts
	 */
	public static <K extends Feature> Range[] toRanges(ArrayList<K> features){
		if(features==null || features.isEmpty()){
			assert(false) : "No features found.";//TODO: OK for some sequences; disable after testing.
			return null;
		}
		IntList starts=new IntList(features.size());
		IntList stops=new IntList(features.size());
		for(K f : features){
			if(f.stop()>=f.start()){//If it has nonzero length
				starts.add(f.start());
				stops.add(f.stop());
			}else{
				assert(false);
			}
		}
		starts.sort();
		stops.sort();
		starts.shrinkToUnique();
		stops.shrinkToUnique();
		ArrayList<Range> ranges=new ArrayList<Range>(starts.size+stops.size);
		int i=0, j=0;
		int openFeatures=0;//This does not work correctly due to shrinkToUnique; simpler to ignore it.
		int lastPoint=-1;
		boolean lastPointWasStart=false;
		int a=-1, b=-1;
		while(i<starts.size && j<stops.size){
			a=starts.get(i);
			b=stops.get(j);
			if(a<=b){
				//New start; make a new range as needed
				if(lastPoint>=0){
					Range r=null;
					if(lastPointWasStart){
						if(lastPoint<=a-1){
//							System.err.println("A: Adding "+(lastPoint)+", "+(a-1)+"; a="+a+", b="+b+", last="+lastPoint+", start="+lastPointWasStart);
							r=new Range(lastPoint, a-1);//right exclusive
						}
					}else{
						if(lastPoint+1<=a-1){
//							System.err.println("B: Adding "+(lastPoint+1)+", "+(a-1)+"; a="+a+", b="+b+", last="+lastPoint+", start="+lastPointWasStart+"; \tnon-feature");
							r=new Range(lastPoint+1, a-1);//fully exclusive
						}
					}
					if(r!=null){ranges.add(r);}
				}
				lastPoint=a;
				lastPointWasStart=true;
				openFeatures++;
				i++;
			}else{
				//New stop; always make a new range
				assert(lastPoint>=0);
				Range r=null;
				if(lastPointWasStart){
					if(lastPoint<=b){
//						System.err.println("C: Adding "+(lastPoint)+", "+(b)+"; a="+a+", b="+b+", last="+lastPoint+", start="+lastPointWasStart+";  \tfeature");
						r=new Range(lastPoint, b);//fully inclusive
					}
				}else{
					if(lastPoint+1<=b){
//						System.err.println("D: Adding "+(lastPoint+1)+", "+(b)+"; a="+a+", b="+b+", last="+lastPoint+", start="+lastPointWasStart);
						r=new Range(lastPoint+1, b);//left exclusive
					}
				}
				if(r!=null){ranges.add(r);}
				lastPoint=b;
				lastPointWasStart=false;
				openFeatures--;
				j++;
			}
		}
		assert(i>=starts.size); //Starts should run out first.
		while(j<stops.size){
			b=stops.get(j);
			//New stop; always make a new range
			assert(lastPoint>=0);
			Range r;
			if(lastPointWasStart){
				r=new Range(lastPoint, b);//fully inclusive
			}else{
				try{
					r=new Range(lastPoint+1, b);//left exclusive
				}catch(Throwable e){
					System.err.println("Error! lastPointWasStart="+lastPointWasStart+", lastPoint="+lastPoint+"\nstarts="+starts+"\nstops="+stops);
					throw new RuntimeException(e);
				}
			}
			ranges.add(r);
			lastPoint=b;
			lastPointWasStart=false;
			openFeatures--;
			j++;
		}
		return ranges.isEmpty() ? null : ranges.toArray(new Range[ranges.size()]);//These are still empty and need to be populated.
	}

	/**
	 * Associates features with ranges that overlap them.
	 * Appends to each range's obj1 list, creating the list when absent.
	 * A feature is skipped if its start is not contained in a range. Existing
	 * associations must be compatible ArrayLists; they are not cleared first.
	 * @param ranges Sorted, non-overlapping ranges, normally from toRanges
	 * @param features List of features to associate with ranges
	 */
	public static <K extends Feature> void populateRanges(Range[] ranges, ArrayList<K> features){
		for(K f : features){
			//TODO: I could maintain a start that occasionally gets incremented rather than
			//binary search each time, since the list is sorted.
			int index=findIndex(f.start(), ranges);
			if(index>-1){
				for(int i=index; i<ranges.length; i++){
					Range r=ranges[i];
					if(r.overlaps(f)){
						ArrayList<K> list=(ArrayList<K>)r.obj1;
						if(list==null){r.obj1=list=new ArrayList<K>(2);}//Must be pre-allocated (?) ...seems not...
						list.add(f);
					}else if(r.a>f.stop()){
						break;
					}
				}
			}
		}
	}

	/**
	 * Finds the index of the range containing a specific position.
	 * Uses binary search for efficiency on sorted range arrays.
	 *
	 * @param p Position to search for
	 * @param ranges Sorted array of non-overlapping ranges
	 * @return Index of a containing range, or -insertionIndex-1 if none contains p
	 */
	public static int findIndex(int p, Range[] ranges){
		final int x=findIndexBinary(p, ranges);
//		final int y=findIndexLinear(p, ranges);
//		assert(x==y) : p+", "+x+", "+y;
//		assert(x==findIndexLinear(p, ranges)) : p+", "+x+", "+findIndexLinear(p, ranges)+
//			"\n"+Arrays.toString(ranges);
//		assert(x!=y) : p+", "+x+", "+y;//Reminder to remove y.
		return x;
	}

	/**
	 * Linear search implementation for finding range index.
	 * Used for debugging and verification against binary search.
	 *
	 * @param p Position to search for
	 * @param ranges Array of ranges
	 * @return Index of a containing range, or -insertionIndex-1 if none contains p
	 */
	private static int findIndexLinear(int p, Range[] ranges){
		if(verbose){System.err.println("findIndexLinear("+p+", ranges)");}
//		if(ranges==null) {return -1;}
		for(int i=0; i<ranges.length; i++){
			Range r=ranges[i];
			if(verbose){System.err.println("p="+p+", r="+r);}

			if(p<r.a){
				if(verbose){System.err.println("returning "+(-i-1));}
				return -i-1;
			}else if(p<=r.b){
				if(verbose){System.err.println("returning "+i);}
				return i;
			}
		}
		if(verbose){System.err.println("returning "+(-ranges.length-1));}
		return -ranges.length-1;
	}

	/**
	 * Binary search implementation for finding range index.
	 * More efficient than linear search for large range arrays.
	 *
	 * @param p Position to search for
	 * @param ranges Sorted array of non-overlapping ranges
	 * @return Index of a containing range, or -insertionIndex-1 if none contains p
	 */
	private static int findIndexBinary(int p, Range[] ranges){
//		final int idxl=findIndexLinear(p, ranges);
//		if(ranges==null) {return -1;}
		if(verbose){System.err.println("findIndexBinary("+p+", ranges)");}
		int a=0, b=ranges.length-1;
		while(a<=b){
			// Nonnegative bounds make the unsigned sum average safe even if a+b wraps.
			final int mid=(a+b)>>>1;
			final Range r=ranges[mid];
			if(verbose){System.err.println("a="+a+", b="+b+", p="+p+", r="+r);}
			if(p<r.a){b=mid-1;}
			else if(p>r.b){a=mid+1;}
			else{
				if(verbose){System.err.println("Returning "+mid);}
//				assert(mid==idxl) : mid+", "+idxl;
				return mid;
			}
		}
		assert(a>b);//Not found
		final int ret=-max(a, b)-1;
		if(verbose){System.err.println("Returning "+ret);}
//		assert(ret==idxl) : ret+", "+idxl;
		return ret;//Return negative insert index minus 1
	}

	/** Searches start-sorted features, which may overlap, for the first start after p.
	 * @return Index of the first later start, list.size() if none, or -1 for an empty list. */
	public static <K extends Feature> int findIndexAfterBinary(int p, ArrayList<K> list){
//		if(list==null) {return -1;}
		if(list.isEmpty()){return -1;}
		int a=0, b=list.size()-1;
		while(a<b){
			// Nonnegative bounds make the unsigned sum average safe even if a+b wraps.
			int mid=(a+b)>>>1;
			K f=list.get(mid);
			if(p<f.start()){b=mid;}
			else{a=mid+1;}
		}
		assert(a==b);
		//Now a should be the index of rightmost element starting with or before p,
		//or the leftmost element after p
		K fm1=(a==0 ? null : list.get(a-1));
		K f=list.get(a);
		K fp1=(a==list.size()-1 ? null : list.get(a+1));
		assert((f.start()>p && (fm1==null || fm1.start()<=p)) ||
				(f.start()<=p && (fp1==null || fp1.start()>p)));//This is the goal at this point
		while(a<list.size() && list.get(a).start()<=p){a++;}
		return a;
	}

//		/** List is sorted by start point; may be overlapping.
//		 * Returns the leftmost feature starting at or after this point. */
//		private static <K extends Feature> int findIndexBinary(int p, ArrayList<K> list) {
////			if(list==null) {return -1;}
//			if(list.isEmpty()) {return -1;}
//			int a=0, b=list.size()-1;
//			while(a<b) {
//				int mid=(a+b)/2;
//				K f=list.get(mid);
//				if(p<=f.start()) {b=mid-1;}
//				else if(p>f.start()) {a=mid+1;}
//				else {return a=b=mid;}
//			}
//			assert(a==b);
//			//Now a should be the index before the first element with index at least p, or 0
//			K f=list.get(a);
//			if(p<f.start()) {
//				a++;
//				if(a>list.size()) {return
//			}
//			assert(a>b);//Not found
//			return -max(a, b)-1;//Return negative insert index minus 1
//		}

	/*--------------------------------------------------------------*/

	/**
	 * Parses a coordinate or a hyphen-delimited pair into a Range.
	 * Brackets, parentheses and commas are removed before parsing; commas are not
	 * coordinate separators. One field sets both endpoints; otherwise only the
	 * first two fields are used. Negative coordinates and whitespace are unsupported.
	 * @param s String to parse (e.g., "100", "100-200", "[100-200]")
	 * @return Range object representing the parsed coordinates
	 */
	public static Range toRange(String s){
		String[] s2=s.replace("[", "").replace("]", "").replace("(", "").replace(")", "").replace(",", "").split("-");

		int a, b;
		if(s2.length==1){
			a=b=Integer.parseInt(s2[0]);
		}else{
			a=Integer.parseInt(s2[0]);
			b=Integer.parseInt(s2[1]);
		}
		return new Range(a, b);
	}

//	@Override
//	public int compareTo(Range other) {
//		if(a<other.a){return -1;}
//		if(a>other.a){return 1;}
//
//		if(b<other.b){return -1;}
//		if(b>other.b){return 1;}
//
//		return 0;
//	}
//
//	public boolean includes(int p){
//		return p>=a && p<=b;
//	}
//
//	public boolean intersects(int p1, int p2){
//		return overlap(a, b, p1, p2);
//	}
//
//	public boolean includes(int p1, int p2){
//		assert(p1<=p2);
//		return p1>=a && p2<=b;
//	}
//
//	public boolean intersects(Range other){
//		return intersects(other.a, other.b);
//	}
//
//	public boolean touches(Range other){
//		if(intersects(other.a, other.b)){return true;}
//		return b==other.a-1 || a==other.b+1;
//	}
//
//	public boolean includes(Range other){
//		return includes(other.a, other.b);
//	}
//
//	@Override
//	public boolean equals(Object other){
//		return equals((Range)other);
//	}
//
//	public Range merge(Range other){
//		assert(touches(other));
//		Range r=new Range(min(a, other.a), max(b, other.b));
//
//		assert(r.includes(this));
//		assert(r.includes(other));
//		assert(r.length()<=length()+other.length());
//		return r;
//	}
//
//	public boolean equals(Range other){
//		return a==other.a && b==other.b;
//	}
//
//	@Override
//	public int hashCode(){
//		return Long.valueOf(Long.rotateLeft(a, 16)^b).hashCode();
//	}
//
//	@Override
//	public String toString(){
//		return a+(a==b ? "" : ("-"+b));
//	}
//
//	public static boolean overlap(int a1, int b1, int a2, int b2){
//		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
//		return a2<=b1 && b2>=a1;
//	}
//
//	public static Range[] toRanges(int[] ...arrays){
//		int len=0;
//		int[] combined=null;
//
//		if(arrays.length==1){
//			combined=arrays[0];
//			len=combined.length;
//		}else{
//			for(int i=0; i<arrays.length; i++){
//				len+=arrays[i].length;
//			}
//			combined=new int[len];
//			for(int i=0, index=0; i<arrays.length; i++){
//				for(int j=0; j<arrays[i].length; j++){
//					combined[index]=arrays[i][j];
//					index++;
//				}
//			}
//			Arrays.sort(combined);
//		}
//
//		ArrayList<Range> list=new ArrayList<Range>(16);
//		int start=combined[0], last=combined[0];
//
////		System.out.println(Arrays.toString(combined));
//
//		for(int i=0; i<len; i++){
//			int x=combined[i];
//			if(x>last+1){
//				list.add(new Range(start, last));
//				start=last=x;
//			}else{
//				last=x;
//			}
//		}
//		list.add(new Range(start, last));
//		return list.toArray(new Range[list.size()]);
//	}
//
//	public int length() {
//		return b-a+1;
//	}
//
//	private static final int min(int x, int y){return x<y ? x : y;}
//	private static final int max(int x, int y){return x>y ? x : y;}

	/*--------------------------------------------------------------*/

	/** Start coordinate of the range (inclusive) */
	public int a;
	/** End coordinate of the range (inclusive) */
	public int b;

	/** Optional object associated with this range */
	public Object obj1=null;
	/** Debug flag for verbose output during range operations */
	public static final boolean verbose=false;

}
