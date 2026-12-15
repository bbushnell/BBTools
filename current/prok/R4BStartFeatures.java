package prok;

import java.util.ArrayList;
import java.util.Arrays;

/**
 * B-only113/2917 stage-one feature packing.
 * Uses fixed633 arithmetic and the accepted corrected39 extension. It performs
 * no inference, annotation lookup, population filtering or stage-two normalization.
 * Introduced under UMP45's provisional Option1.
 *
 * Packs candidate starts sharing one stop. The scalar and full-slot layouts retain
 * all 39 extension fields and use benchmark priors. The clean slot layout retains
 * the first 36 extension fields.
 *
 * <p>Each worker owns an instance and reuses its scratch arrays across groups.
 * Call {@link #begin} with a complete group before reading candidate features.
 *
 * @author Fischl
 */
public final class R4BStartFeatures {

	/**
	 * Allocate reusable worker scratch; immutable resources may be shared across workers.
	 * @param resources_ Immutable normalization moments and family priors
	 */
	public R4BStartFeatures(final R4BStartResources resources_){
		require(resources_!=null, "B feature packing requires explicit frozen resources");
		resources=resources_;
	}

	/**
	 * Bind all native-ordinal candidates at one physical stop, without annotation admission.
	 * Builds coding and native-score ranks for the complete same-stop group.
	 * @param events_ Candidates in native ordinal order, retained until the next call
	 * @param context_ Resource context for this group and strand
	 * @param actualGenomeGc ACGT GC fraction of the input genome
	 */
	public void begin(final ArrayList<GeneCaller.HeadStartCandidateEvent> events_,
			final R4BStartResources.StopContext context_, final double actualGenomeGc){
		require(events_!=null && !events_.isEmpty() && Double.isFinite(actualGenomeGc) &&
			actualGenomeGc>=0 && actualGenomeGc<=1, "Nonempty complete group and actual ACGT GC fraction required");
		resources.validate(context_);
		events=events_; context=context_; gc=actualGenomeGc; size=events.size();
		ensureCapacity(size);
		assigned=0; bestStart=-Float.MAX_VALUE; longest=0; bestMargin=0; hasMargin=false;
		for(int i=0; i<size; i++){
			final GeneCaller.HeadStartCandidateEvent event=events.get(i);
			resources.validateEvent(event);
			require(context.matches(event) && event.ordinal==i && event.groupSize==size && event.startLeft>=0,
				"B builder requires one bound physical stop in complete native-ordinal order");
			fillBase(event, base[i]);
			masks[i]=baseMask(base[i]);
			codingOrder[i]=nativeOrder[i]=i;
			bestStart=Math.max(bestStart, base[i][8]); longest=Math.max(longest, base[i][7]);
			if(event.headAssigned){
				assigned++;
				if(event.headAlignmentMarginMeasured){
					final double margin=base[i][22];
					if(!hasMargin || margin>bestMargin){bestMargin=margin;}
					hasMargin=true;
				}
			}
		}
		require(longest>0, "Fixed633 length ratios require positive candidate lengths");
		sort(nativeOrder, 12); sort(codingOrder, 7);
		bestNative=base[nativeOrder[0]][12];
		for(int rank=0; rank<size; rank++){
			nativeRank[nativeOrder[rank]]=rank; codingRank[codingOrder[rank]]=rank;
			if(rank>0){
				final int previous=events.get(codingOrder[rank-1]).startLeft;
				final int current=events.get(codingOrder[rank]).startLeft;
				require(context.strand==0 ? previous<current : previous>current,
					"Fixed633 FP32 length order must agree with unique strand-aware coding coordinates");
			}
		}
	}

	/**
	 * Return the native ordinal belonging to a coding slot; outputs never silently change row identity.
	 * @param codingSlot Slot in the current group, starting at zero
	 * @return Native ordinal of the candidate at that slot
	 */
	public int nativeOrdinal(final int codingSlot){
		require(events!=null && codingSlot>=0 && codingSlot<size, "Coding slot outside the current complete group");
		return codingOrder[codingSlot];
	}

	/**
	 * Pack old115[0..41,44..114] with original B moments, preserving all39 extensions.
	 * The benchmark candidate omits scalar fields 42 and 43.
	 * @param ordinal Native ordinal of the candidate
	 * @param output Destination with {@link #SCALAR_WIDTH} entries
	 */
	public void scalar(final int ordinal, final float[] output){
		require(events!=null && ordinal>=0 && ordinal<size && output!=null && output.length==SCALAR_WIDTH,
			"Scalar packing requires one current candidate and exactly113 output fields");
		require(context.policy==R4BStartResources.PriorPolicy.BENCHMARK_EXACT,
			"Full39 scalar inputs require the original benchmark correction contract; deployment supports clean/plain/LOG tiers only");
		fill(ordinal);
		int at=0;
		for(int i=0; i<42; i++){output[at++]=resources.scalar.normalize(i, raw[i], present[i]);}
		for(int i=44; i<76; i++){output[at++]=resources.scalar.normalize(i, raw[i], present[i]);}
		for(int i=0; i<39; i++){output[at++]=resources.extension.normalize(i, extension[i], extensionPresent[i]);}
		assert(at==SCALAR_WIDTH) : "Remove only original length-context fields42/43, retaining the39-field extension";
	}

	/**
	 * Pack36*(valid+41+39)+GC; false requests the existing whole-group overflow fallback.
	 * Packs up to 36 benchmark candidates in coding order. Each slot contains a
	 * validity flag, 41 base fields, and 39 extension fields. Genome GC comes last.
	 * @param output Destination with {@link #SLOT_WIDTH} entries
	 * @return Whether the whole group fits, with false requesting the caller's fallback
	 */
	public boolean slots(final float[] output){
		require(events!=null && output!=null && output.length==SLOT_WIDTH,
			"Slot packing requires a bound group and exactly2917 output fields");
		require(context.policy==R4BStartResources.PriorPolicy.BENCHMARK_EXACT,
			"Full39 slot inputs require the original benchmark correction contract; deployment supports clean/plain/LOG tiers only");
		Arrays.fill(output, 0);
		if(size>36){return false;}
		for(int slot=0; slot<size; slot++){
			fill(codingOrder[slot]);
			final int at=slot*81;
			output[at]=1;
			for(int i=0; i<41; i++){output[at+1+i]=resources.slots.normalize(i, raw[i], present[i]);}
			for(int i=0; i<39; i++){output[at+42+i]=resources.extension.normalize(i, extension[i], extensionPresent[i]);}
		}
		output[2916]=resources.slots.normalize(41, gc, true);
		return true;
	}

	/**
	 * Pack36*(valid+41+36)+GC matching FrozenB2809Kernel; false requests whole-group fallback.
	 * Packs the clean 36-slot layout in coding order and appends normalized genome GC.
	 * Unused feature slots stay zero and unused ordinal entries stay at {@code -1}.
	 * @param output Destination with {@link #CLEAN_INPUTS} entries
	 * @param nativeOrdinals Optional slot-to-native ordinal destination
	 * @return Whether the whole group fits, with false requesting the caller's fallback
	 */
	public boolean cleanSlots(final float[] output, final int[] nativeOrdinals){
		require(events!=null && output!=null && output.length==CLEAN_INPUTS &&
			(nativeOrdinals==null || nativeOrdinals.length>=CLEAN_MAX_SLOTS),
			"Clean B packing requires a bound group, 2809 inputs and an optional 36-slot native map");
		Arrays.fill(output, 0);
		if(nativeOrdinals!=null){Arrays.fill(nativeOrdinals, -1);}
		if(size>CLEAN_MAX_SLOTS){return false;}
		for(int slot=0; slot<size; slot++){
			final int ordinal=codingOrder[slot];
			fill(ordinal);
			final int at=slot*CLEAN_SLOT_WIDTH;
			output[at]=1;
			for(int i=0; i<41; i++){output[at+1+i]=resources.slots.normalize(i, raw[i], present[i]);}
			for(int i=0; i<36; i++){output[at+42+i]=resources.extension.normalize(i, extension[i], extensionPresent[i]);}
			if(nativeOrdinals!=null){nativeOrdinals[slot]=ordinal;}
		}
		output[CLEAN_INPUTS-1]=resources.slots.normalize(41, gc, true);
		return true;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Fixed633 fields       ----------------*/
	/*--------------------------------------------------------------*/

	/** Fill the retained original76 coordinates and corrected39 in reusable scratch. */
	private void fill(final int ordinal){
		assert(ordinal>=0 && ordinal<size) : "Group binding precedes fixed633 numeric projection";
		Arrays.fill(raw, 0); Arrays.fill(present, false);
		final float[] current=base[ordinal];
		for(int i=0; i<33; i++){
			present[i]=(masks[ordinal]&(1L<<i))!=0;
			if(present[i]){raw[i]=current[i];}
		}
		for(int index:LOG_FIELDS){if(present[index]){raw[index]=Math.log1p(raw[index]);}}
		final GeneCaller.HeadStartCandidateEvent event=events.get(ordinal);
		resources.priors(event, context, raw, present);
		raw[41]=gc; present[41]=true;
		adjacent(ordinal, codingRank[ordinal]-1, 44);
		adjacent(ordinal, codingRank[ordinal]+1, 55);
		// Frozen633 fill() explicitly promotes the left operand before both subtractions.
		raw[66]=(double)current[12]-bestNative; raw[67]=(double)current[8]-bestStart;
		raw[68]=nativeRank[ordinal]/(double)size; raw[69]=codingRank[ordinal]/(double)size;
		raw[70]=current[7]/(double)longest;
		raw[71]=current[12]==bestNative ? 1 : 0; raw[72]=current[7]==longest ? 1 : 0;
		final boolean margin=event.headAssigned && event.headAlignmentMarginMeasured && hasMargin;
		raw[73]=margin ? 1 : 0; raw[74]=margin ? current[22]-bestMargin : 0;
		raw[75]=Math.log1p(assigned);
		for(int i=66; i<76; i++){present[i]=i!=74 || margin;}
		fillExtension(event);
	}

	/** Immediate eligible coding neighbours, including unassigned candidates and fractional codons. */
	private void adjacent(final int ordinal, final int neighbourRank, final int at){
		assert(at==44 || at==55) : "Original scalar neighbour blocks begin at44 and55";
		present[at]=true;
		if(neighbourRank<0 || neighbourRank>=size){return;}
		final int otherOrdinal=codingOrder[neighbourRank];
		final GeneCaller.HeadStartCandidateEvent a=events.get(ordinal), b=events.get(otherOrdinal);
		final float[] current=base[ordinal], other=base[otherOrdinal];
		require(current[7]>0 && other[7]>0, "Neighbour log ratios require positive captured lengths");
		raw[at]=1; raw[at+1]=((long)b.startLeft-a.startLeft)*(a.strand==0 ? 1 : -1)/3.0;
		raw[at+2]=Math.log(other[7]/(double)current[7]);
		raw[at+3]=(double)other[8]-current[8]; raw[at+4]=(double)other[12]-current[12];
		raw[at+5]=other[14]; raw[at+6]=other[15];
		raw[at+10]=a.headAssigned && b.headAssigned && a.headLiveFamilyOrdinal==b.headLiveFamilyOrdinal ? 1 : 0;
		for(int index:ADJACENT_ALWAYS){present[at+index]=true;}
		if(a.headIdentityMeasured && b.headIdentityMeasured){
			raw[at+7]=(double)other[20]-current[20]; present[at+7]=true;
		}
		if(a.headAvailable && b.headAvailable){raw[at+8]=ratio(other)-ratio(current); present[at+8]=true;}
		if(a.headAlignmentMarginMeasured && b.headAlignmentMarginMeasured){
			raw[at+9]=(double)other[22]-current[22]; present[at+9]=true;
		}
	}

	/** Preserve the observer's float/double text conversion before the offline FP32 parse. */
	private static void fillBase(final GeneCaller.HeadStartCandidateEvent e, final float[] x){
		assert(x.length==33) : "Fixed633 base schema has33 fields";
		x[0]=e.groupSize; x[1]=e.frame; x[2]=e.startCodon; x[3]=e.stopCodon;
		x[4]=e.startTruncated ? 1 : 0; x[5]=e.stopTruncated ? 1 : 0; x[6]=e.realStop ? 1 : 0;
		x[7]=e.candidateAaLength; x[8]=e.startScore; x[9]=e.stopScore; x[10]=e.kmerScore;
		x[11]=e.avgKmerScore; x[12]=e.nativeScore; x[13]=e.headState;
		x[14]=e.headAvailable ? 1 : 0; x[15]=e.headAssigned ? 1 : 0; x[16]=e.headFamilyMembers;
		x[17]=e.headIdentityMeasured ? 1 : 0; x[18]=e.headBlosumMeasured ? 1 : 0;
		x[19]=e.headAlignmentMarginMeasured ? 1 : 0; x[20]=e.headIdentity; x[21]=e.headBlosum;
		x[22]=capturedFloat(e.headAlignmentMargin); x[23]=e.headRawScore; x[24]=e.headDenominatorSelf;
		x[25]=e.headQuerySpan; x[26]=e.headReferenceSpan;
		x[27]=e.headLeftFreeGeometryAvailable ? 1 : 0; x[28]=e.headLeftFreeQuerySkipped; x[29]=e.headLeftFreeFamilySkipped;
		x[30]=e.headLeftFreeScoreGainAvailable ? 1 : 0; x[31]=e.headLeftFreeRawScoreGain;
		x[32]=e.headAvailable ? (float)ratio(x) : 0;
		final long mask=baseMask(x);
		for(int i=0; i<x.length; i++){
			if((mask&(1L<<i))!=0 && !Float.isFinite(x[i])){throw new IllegalArgumentException("Nonfinite captured base field "+i);}
		}
		for(int i:LOG_FIELDS){
			if((mask&(1L<<i))!=0 && x[i]<0){throw new IllegalArgumentException("Negative captured base log field "+i);}
		}
	}

	/**
	 * Base masks follow fixed633; a missing measurement is not a measured zero.
	 * Marks which base fields were measured so a measured zero remains usable.
	 */
	private static long baseMask(final float[] x){
		assert(x.length==33) : "Base mask indices refer to the original33-field schema";
		long mask=(1L<<33)-1;
		for(int i=0; i<MASKED.length; i+=2){if(x[MASKED[i+1]]==0){mask&=~(1L<<MASKED[i]);}}
		return mask;
	}

	private static double ratio(final float[] x){
		require(x[24]!=0 || x[23]==0, "Nonzero captured HEADS score over zero self score");
		return x[24]==0 ? 0 : (double)x[23]/x[24];
	}

	/*--------------------------------------------------------------*/
	/*----------------      Corrected extension     ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Exact SOURCE/mask/count order of Capture4NumericExtensionV1, without per-row strings.
	 * Fills corrected extension values and presence flags without constructing row text.
	 * The rare exact-FP32-midpoint conversion in capturedFloat may still use decimal strings.
	 */
	private void fillExtension(final GeneCaller.HeadStartCandidateEvent e){
		assert(extension.length==39) : "The corrected extension retains all39 fields";
		Arrays.fill(extensionPresent, true);
		extension[0]=e.bestMeasuredHeadAvailable ? 1 : 0;
		extension[1]=e.bestMeasuredHeadIdentity; extension[2]=e.bestMeasuredHeadBlosum;
		extension[3]=(float)e.bestMeasuredHeadRawScore; count(4, e.bestMeasuredHeadAlignmentCallsThrough);
		extension[5]=e.runnerUpMeasuredHeadAvailable ? 1 : 0;
		extension[6]=e.runnerUpMeasuredHeadIdentity; extension[7]=e.runnerUpMeasuredHeadBlosum;
		extension[8]=(float)e.runnerUpMeasuredHeadRawScore; count(9, e.runnerUpMeasuredHeadAlignmentCallsThrough);
		extension[10]=capturedFloat(e.bestMeasuredHeadActiveMargin); extension[11]=capturedFloat(e.bestMeasuredHeadActiveShortfall);
		extension[12]=capturedFloat(e.runnerUpMeasuredHeadActiveMargin); extension[13]=capturedFloat(e.runnerUpMeasuredHeadActiveShortfall);
		extension[14]=capturedFloat(e.bestToRunnerUpHeadBlosumGap); extension[15]=capturedFloat(e.bestToRunnerUpHeadIdentityGap);
		extension[16]=(float)e.bestToRunnerUpHeadRawScoreGap;
		extension[17]=capturedFloat(e.bestMeasuredHeadBaseMargin); extension[18]=capturedFloat(e.bestMeasuredHeadBaseShortfall);
		extension[19]=e.bestMeasuredHeadM90GateAvailable ? 1 : 0;
		extension[20]=capturedFloat(e.bestMeasuredHeadM90Margin); extension[21]=capturedFloat(e.bestMeasuredHeadM90Shortfall);
		extension[22]=capturedFloat(e.runnerUpMeasuredHeadBaseMargin); extension[23]=capturedFloat(e.runnerUpMeasuredHeadBaseShortfall);
		extension[24]=e.runnerUpMeasuredHeadM90GateAvailable ? 1 : 0;
		extension[25]=capturedFloat(e.runnerUpMeasuredHeadM90Margin); extension[26]=capturedFloat(e.runnerUpMeasuredHeadM90Shortfall);
		count(27, e.stopAssignedHeadCount); count(28, e.stopSameHeadFamilyCount); count(29, e.stopMarginMeasuredCount);
		extension[30]=(float)e.stopMarginRank; count(31, e.stopMarginRankTies); count(32, e.stopRatioMeasuredCount);
		extension[33]=(float)e.stopRatioRank; count(34, e.stopRatioRankTies); extension[35]=e.tailFamilyAssigned ? 1 : 0;
		for(int i:BEST_FIELDS){extensionPresent[i]=e.bestMeasuredHeadAvailable;}
		for(int i:RUNNER_FIELDS){extensionPresent[i]=e.runnerUpMeasuredHeadAvailable;}
		for(int i=14; i<=16; i++){extensionPresent[i]=e.bestMeasuredHeadAvailable && e.runnerUpMeasuredHeadAvailable;}
		extensionPresent[20]=extensionPresent[21]=e.bestMeasuredHeadAvailable && e.bestMeasuredHeadM90GateAvailable;
		extensionPresent[25]=extensionPresent[26]=e.runnerUpMeasuredHeadAvailable && e.runnerUpMeasuredHeadM90GateAvailable;
		extensionPresent[28]=e.headAssigned;
		require(e.stopMarginRank==-1 || e.stopMarginRank>=1, "Invalid captured margin rank");
		require(e.stopRatioRank==-1 || e.stopRatioRank>=1, "Invalid captured ratio rank");
		extensionPresent[30]=extensionPresent[31]=e.stopMarginRank>=1;
		extensionPresent[33]=extensionPresent[34]=e.stopRatioRank>=1;
		resources.relation(e, context, extension, extensionPresent);
		for(int i=0; i<39; i++){
			if(!Double.isFinite(extension[i])){throw new IllegalArgumentException("Nonfinite captured extension field "+i);}
			if(!extensionPresent[i]){extension[i]=0;}
		}
	}

	private void count(final int field, final int value){
		if(value<0){throw new IllegalArgumentException("Negative captured extension count at "+field);}
		extension[field]=Math.log1p((float)value);
	}

	/**
	 * Most double text parses equal a direct cast; only exact FP32 midpoints need decimal tie resolution.
	 * The midpoint lies between adjacent floats.
	 */
	static float capturedFloat(final double value){
		require(Double.isFinite(value), "Nonfinite captured double diagnostic");
		final float rounded=(float)value;
		require(Float.isFinite(rounded), "Captured diagnostic overflows FP32");
		if((double)rounded==value){return rounded;}
		final float other=(double)rounded<value ? Math.nextUp(rounded) : Math.nextDown(rounded);
		if(Float.isFinite(other) && value==((double)rounded+(double)other)*0.5){
			return Float.parseFloat(Double.toString(value));
		}
		return rounded;
	}

	/** Stable descending FP32 sort preserves native ordinal ties exactly as fixed633 finish(). */
	private void sort(final int[] order, final int field){
		assert(field==7 || field==12) : "Only captured length and native score determine these ranks";
		for(int i=1; i<size; i++){
			final int x=order[i]; int j=i-1;
			while(j>=0 && base[order[j]][field]<base[x][field]){order[j+1]=order[j]; j--;}
			order[j+1]=x;
		}
	}

	private void ensureCapacity(final int count){
		require(count>0, "Positive group scratch capacity required");
		if(base.length>=count){return;}
		final int capacity=Math.max(count, Math.max(4, base.length*2));
		final int old=base.length;
		base=Arrays.copyOf(base, capacity);
		for(int i=old; i<capacity; i++){base[i]=new float[33];}
		masks=new long[capacity]; nativeOrder=new int[capacity]; codingOrder=new int[capacity];
		nativeRank=new int[capacity]; codingRank=new int[capacity];
	}

	private static void require(final boolean ok, final String message){if(!ok){throw new IllegalArgumentException(message);}}

	public static final int SCALAR_WIDTH=113, SLOT_WIDTH=2917;
	public static final int CLEAN_MAX_SLOTS=36, CLEAN_SLOT_WIDTH=78, CLEAN_INPUTS=2809;
	private static final int[] LOG_FIELDS={0, 7, 16, 25, 26, 28, 29};
	private static final int[] MASKED={16, 15, 20, 17, 21, 18, 22, 19, 23, 14, 24, 14, 25, 14, 26, 14,
		28, 27, 29, 27, 31, 30, 32, 14};
	private static final int[] ADJACENT_ALWAYS={1, 2, 3, 4, 5, 6, 10};
	private static final int[] BEST_FIELDS={1, 2, 3, 4, 10, 11, 17, 18};
	private static final int[] RUNNER_FIELDS={6, 7, 8, 9, 12, 13, 22, 23};
	private final R4BStartResources resources;
	private ArrayList<GeneCaller.HeadStartCandidateEvent> events;
	private R4BStartResources.StopContext context;
	private float[][] base=new float[0][];
	private long[] masks=new long[0];
	private int[] nativeOrder=new int[0], codingOrder=new int[0], nativeRank=new int[0], codingRank=new int[0];
	private final double[] raw=new double[76], extension=new double[39];
	private final boolean[] present=new boolean[76], extensionPresent=new boolean[39];
	private int size, assigned;
	private float bestNative, bestStart, longest;
	private double gc, bestMargin;
	private boolean hasMargin;
}
