package prok;

import java.util.ArrayList;
import java.util.Arrays;
import java.nio.charset.StandardCharsets;

import fileIO.ByteFile;
import parse.LineParser1;
import parse.Parse;
import structures.ByteBuilder;

/**
 * Live stage-one LOG geometry for complete native same-stop candidate groups.
 * The arithmetic and masks retain the independently tested q271 geometry contract.
 * This class neither selects starts nor performs network input normalization.
 * Immutable moments/resources are shared; all mutable buffers belong to one worker.
 *
 * Packs the clean B feature prefix and genome GC, then appends 29 normalized
 * neighbour-geometry fields per coding slot. The chooser applies the network's
 * input transform and selects the start. Each worker reuses its packer and buffers
 * across groups.
 *
 * @author Fischl
 */
public final class R4LogTierFeatures {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Bind frozen construction resources and allocate reusable per-worker scratch.
	 * @param resources Frozen B moments and family priors
	 * @param geometry Fitted neighbour-geometry moments
	 * @param headLength Bound query-head length, currently 100 amino acids
	 */
	public R4LogTierFeatures(final R4BStartResources resources, final Normalizer geometry,
			final int headLength){
		require(resources!=null && geometry!=null && headLength==100,
			"Accepted LOG models require frozen B resources, moments and H=100");
		base=new R4BStartFeatures(resources);
		normalizer=geometry;
		head=headLength;
	}

	/**
	 * Pack raw107K+1 stage-one inputs; only a complete group above36 returns false.
	 * Packs a complete group into the selected tier without dropping candidates.
	 * A group of at most 36 candidates that exceeds the selected tier is invalid.
	 * @param events Candidates in native ordinal order
	 * @param context Resource context for the group's stop and strand
	 * @param actualGenomeGc ACGT GC fraction of the input genome
	 * @param slots Candidate capacity of the selected tier
	 * @param output Destination with {@code 107*slots+1} entries
	 * @param codingToNative Destination for native ordinals, with unused entries set to {@code -1}
	 * @return False only for a complete group above 36 candidates; true after successful packing
	 */
	public boolean pack(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
			final R4BStartResources.StopContext context, final double actualGenomeGc,
			final int slots, final float[] output, final int[] codingToNative){
		require(events!=null && !events.isEmpty() && validTier(slots) && output!=null &&
			output.length==107*slots+1 && codingToNative!=null && codingToNative.length>=slots,
			"LOG packing requires a complete nonempty group and exact tier-shaped buffers");
		Arrays.fill(output, 0);
		Arrays.fill(codingToNative, -1);
		if(events.size()>SLOTS){return false;}
		require(events.size()<=slots, "Tier must retain every native candidate, never truncate");
		base.begin(events, context, actualGenomeGc);
		final boolean packed=base.cleanSlots(clean, nativeMap);
		assert(packed) : "Whole-group overflow was handled before clean-prefix construction";
		System.arraycopy(clean, 0, output, 0, SLOT_STRIDE*slots);
		output[SLOT_STRIDE*slots]=clean[2808];
		group.reset(events.size(), context.strand, head);
		for(int slot=0; slot<events.size(); slot++){
			final GeneCaller.HeadStartCandidateEvent event=events.get(nativeMap[slot]);
			codingToNative[slot]=nativeMap[slot];
			group.set(slot, event.startLeft, event.headAssigned ? event.headLiveFamilyOrdinal : -1,
				event.headFreeEndMeasured, event.headFreeEndMeasured ? event.headFreeEndStartOffset : 0);
		}
		fill(group, work);
		for(int slot=0; slot<events.size(); slot++){
			normalizer.apply(work.values[slot], work.present[slot], normalized);
			System.arraycopy(normalized, 0, output, SLOT_STRIDE*slots+1+WIDTH*slot, WIDTH);
		}
		return true;
	}

	/**
	 * Validate the six retained model widths without accepting an accidental new ABI.
	 * Only the six retained candidate capacities are supported.
	 */
	public static boolean validTier(final int slots){
		return slots==4 || slots==8 || slots==12 || slots==16 || slots==24 || slots==36;
	}

	/**
	 * Restore the exact full-B LOG moments with named features, masks and namespace.
	 * Validates the presence rules alongside feature order and the training namespace.
	 * @param path LOG moment table in decimal or A48 format
	 * @param expectedHeadLength Query-head length required by the runtime
	 * @return Validated normalization parameters
	 */
	public static Normalizer readNormalizer(final String path, final int expectedHeadLength){
		require(path!=null && expectedHeadLength==100, "Explicit accepted LOG moment file and H=100 required");
		final ByteFile input=ByteFile.makeByteFile1(path, false);
		final LineParser1 parser=new LineParser1('\t');
		final long[] counts=new long[WIDTH];
		final double[] means=new double[WIDTH], deviations=new double[WIDTH];
		try{
			final byte[] marker=input.nextLine();
			final boolean a48=equal(marker, momentMarker(expectedHeadLength, true));
			require(a48 || equal(marker, momentMarker(expectedHeadLength, false)),
				"Wrong LOG moment population/recipe/namespace: "+path);
			require(equal(input.nextLine(), MOMENT_COLUMNS),
				"Wrong LOG moment columns: "+path);
			for(int i=0; i<WIDTH; i++){
				final byte[] row=input.nextLine();
				require(row!=null, "Missing LOG moment row "+i);
				parser.set(row);
				require(parser.terms()==7 && parser.parseInt(0)==i && parser.termEquals(NAMES[i], 1) &&
					parser.termEquals(isFlag(i) ? "flag" : "continuous", 2) && parser.termEquals(presenceRule(i), 3),
					"LOG moment order/type/presence differs at column "+i);
				counts[i]=parser.parseLong(4);
				means[i]=a48 ? readMomentFloat(parser, 5) : Double.parseDouble(parser.parseString(5));
				deviations[i]=a48 ? readMomentFloat(parser, 6) : Double.parseDouble(parser.parseString(6));
				if(a48 && counts[i]==0 && !isFlag(i) && deviations[i]==.001f){deviations[i]=.001;}
			}
			require(input.nextLine()==null, "Extra LOG moment rows: "+path);
		}finally{require(!input.close(), "LOG moment reader failed: "+path);}
		return new Normalizer(counts, means, deviations);
	}

	/** Exports the same bound moments with float32 payloads for separately measured parity. */
	static byte[] a48NormalizerBytes(final String path){
		final Normalizer moments=readNormalizer(path, 100);
		final ByteBuilder out=new ByteBuilder();
		out.append(momentMarker(100, true)).nl().append(MOMENT_COLUMNS).nl();
		for(int i=0; i<WIDTH; i++){
			final float mean=(float)moments.mean(i), sd=(float)moments.sd(i);
			require(Float.isFinite(mean) && Float.isFinite(sd) && sd>0, "LOG moments exceed float32 range");
			out.append(i).tab().append(NAMES[i]).tab().append(isFlag(i) ? "flag" : "continuous").tab()
				.append(presenceRule(i)).tab().append(moments.count(i)).tab()
				.appendFloatA48(mean).tab().appendFloatA48(sd).nl();
		}
		return out.toBytes();
	}

	private static float readMomentFloat(final LineParser1 row, final int term){
		final int length=row.setBounds(term);
		require(length>=1 && length<=6, "Malformed A48 LOG moment length");
		final float value=Float.intBitsToFloat((int)Parse.parseLongA48(row.line(), row.a(), row.a()+length));
		final String canonical=new ByteBuilder().appendFloatA48(value).toString();
		require(Float.isFinite(value) && row.termEquals(canonical, term), "Malformed A48 LOG moment");
		return value;
	}

	private static String momentMarker(final int headLength, final boolean a48){
		return "#head_neighbour_moments\tversion="+(a48 ? "2" : "1")+"\tfit_population=B"+
			"\ttraining_binding=B3809_geometry_linear_log_20261206_v1\thead_length="+headLength+
			"\thead_namespace=heads_full_genes_explorer_downstream_20261201_v1_cell0"+
			"\tvariant=log\tratio_clamp=-2,2\tratio_divisor=2\tsd_floor=0.001\tclip=-10,10"+
			(a48 ? "\tencoding=a48-f32" : "");
	}

	private static final String MOMENT_COLUMNS="column\tname\ttype\tpresence\tcount\tmean\tsd";

	/** Exact ASCII metadata comparison; never infer the schema from a filename. */
	private static boolean equal(final byte[] bytes, final String expected){
		return bytes!=null && Arrays.equals(bytes, expected.getBytes(StandardCharsets.US_ASCII));
	}

	/**
	 * Reused complete group, populated in validated upstream-to-downstream coding order.
	 * Family ordinals belong to ONE externally bound HEADS package;
	 * the adapter verifies IDs, checking each ordinal against its family ID.
	 */
	public static final class Group {
		private final int[] start=new int[SLOTS], family=new int[SLOTS], offset=new int[SLOTS];
		private final boolean[] measured=new boolean[SLOTS];
		private int size, strand, headLength;
		private long revision;

		/** Begin a new group; unused slots cannot retain an earlier group's evidence. */
		public void reset(final int count, final int direction, final int head){
			require(count>0 && count<=SLOTS, "Complete group must fit the existing36-slot ABI");
			require((direction==0 || direction==1) && head>0, "Bound strand and positive query-head length required");
			size=count;
			strand=direction;
			headLength=head;
			revision++;
			Arrays.fill(start, -1);
			Arrays.fill(family, -1);
			Arrays.fill(offset, 0);
			Arrays.fill(measured, false);
		}

		/** Retain one observed candidate; false measurement cannot carry invented coordinates. */
		public void set(final int slot, final int position, final int familyOrdinal,
				final boolean hasMeasurement, final int displacement){
			require(slot>=0 && slot<size && start[slot]<0, "Repeated or out-of-range coding slot");
			require(position>=0 && familyOrdinal>=-1, "Negative start or invalid HEAD ordinal");
			require(!hasMeasurement || familyOrdinal>=0, "A measured pinned HEAD winner must be assigned");
			require(hasMeasurement || displacement==0, "Unavailable free-end offset must be inert zero");
			start[slot]=position;
			family[slot]=familyOrdinal;
			measured[slot]=hasMeasurement;
			offset[slot]=displacement;
			revision++;
		}

		/** Reject incomplete/duplicate/out-of-order starts before defining immediate neighbours. */
		public void validate(){
			require(size>0 && size<=SLOTS && headLength>0 && (strand==0 || strand==1), "Unbound geometry group");
			for(int i=0; i<size; i++){
				require(start[i]>=0 && family[i]>=-1 && (!measured[i] || family[i]>=0), "Missing or invalid group member");
				require(measured[i] || offset[i]==0, "Unknown geometry must not retain another group's offset");
				if(i>0){require(strand==0 ? start[i]>start[i-1] : start[i]<start[i-1],
					"Coding slots require distinct monotonic starts on the declared strand");}
			}
		}
	}

	/** Thread-confined buffers; no per-candidate temporary objects are needed by fill(). */
	public static final class Workspace {
		public final double[][] values=new double[SLOTS][WIDTH];
		private final double[][] raw=new double[SLOTS][WIDTH];
		private final double[] downRatio=new double[SLOTS];
		public final boolean[][] present=new boolean[SLOTS][WIDTH];
		private final int[] support=new int[SLOTS], withinOne=new int[SLOTS], withinThree=new int[SLOTS];
		private Group owner;
		private long revision;

		/** Unsquashed residue-unit payload for same-pass diagnostic distributions. */
		public double rawValue(final int slot, final int column){
			require(owner!=null && owner.revision==revision && slot>=0 && slot<owner.size && column>=0 && column<WIDTH,
				"Raw diagnostics require a current measured group and a real candidate column");
			return raw[slot][column];
		}

		/** Unclipped ratio for one upstream-to-downstream adjacent pair, never both directions. */
		public double rawDownRatio(final int slot){
			require(owner!=null && owner.revision==revision && slot>=0 && slot+1<owner.size && present[slot][22],
				"Raw ratio requires a valid measured immediate downstream pair");
			return downRatio[slot];
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------      Geometry and masks      ----------------*/
	/*--------------------------------------------------------------*/

	/** Fill exactly the group's candidates; all unused rows and unknown payloads are positive zero. */
	public static void fill(final Group group, final Workspace work){
		measure(group, work);
		encode(group, work);
	}

	/**
	 * Measure primitive group geometry once; all three encodings reuse this result and its masks.
	 * Candidate geometry and presence are measured before applying the encodings' transforms.
	 */
	public static void measure(final Group group, final Workspace work){
		require(group!=null && work!=null, "Bound group and reusable workspace required");
		work.owner=null;
		group.validate();
		Arrays.fill(work.support, 0);
		Arrays.fill(work.withinOne, 0);
		Arrays.fill(work.withinThree, 0);
		Arrays.fill(work.downRatio, 0);
		for(int i=0; i<SLOTS; i++){
			Arrays.fill(work.raw[i], 0);
			Arrays.fill(work.values[i], 0);
			Arrays.fill(work.present[i], false);
		}
		for(int i=0; i<group.size; i++){
			final double[] x=work.raw[i];
			final boolean[] present=work.present[i];
			for(int k=0; k<WIDTH; k++){present[k]=isFlag(k);}
			x[0]=group.family[i]>=0 ? 1 : 0;
			x[1]=group.measured[i] ? 1 : 0;
			if(group.measured[i]){x[2]=group.offset[i];present[2]=true;}
		}
		for(int i=0; i<group.size; i++){
			for(int j=i+1; j<group.size; j++){
				final boolean valid=pairValid(group, i, j), adjacent=j==i+1;
				if(!valid && !adjacent){continue;}
				final long distance=distance(group, i, j);
				final long error=valid ? distance-3L*((long)group.offset[j]-group.offset[i]) : 0;
				if(adjacent){
					final double ratio=valid && distance!=0 ? ratio(distance, group.offset[i], group.offset[j]) : 0;
					neighbour(group, i, j, 14, distance, error, ratio, work.raw[i], work.present[i]);
					neighbour(group, j, i, 3, -distance, -error, ratio, work.raw[j], work.present[j]);
					work.downRatio[i]=ratio;
				}
				if(!valid){continue;}
				work.support[i]++;
				work.support[j]++;
				if(error>=-3 && error<=3){work.withinOne[i]++;work.withinOne[j]++;}
				if(error>=-9 && error<=9){work.withinThree[i]++;work.withinThree[j]++;}
			}
		}
		for(int i=0; i<group.size; i++){
			final int n=work.support[i];
			final double[] x=work.raw[i];
			require(n>=0 && n<group.size && work.withinOne[i]<=work.withinThree[i] && work.withinThree[i]<=n,
				"All-rival support excludes self and its nested windows must conserve candidates");
			if(n>0){
				x[25]=1;
				x[26]=work.withinOne[i]/(double)n;
				x[27]=work.withinThree[i]/(double)n;
				x[28]=Math.log1p(n);
				work.present[i][26]=work.present[i][27]=work.present[i][28]=true;
			}
		}
		work.owner=group;
		work.revision=group.revision;
	}

	/**
	 * Apply only the five signed squashes; measured pair/support work is shared across variants.
	 * Applies the LOG transforms to the current measured group.
	 */
	public static void encode(final Group group, final Workspace work){
		require(group!=null && work!=null && work.owner==group && work.revision==group.revision,
			"Encoding must reuse the exact measured group state; measure again after changing a candidate");
		for(int i=0; i<group.size; i++){
			System.arraycopy(work.raw[i], 0, work.values[i], 0, WIDTH);
			for(int column:SQUASH_COLUMNS){
				if(work.present[i][column]){work.values[i][column]=squash(work.raw[i][column], group.headLength);}
			}
		}
	}

	/** Fill an immediate directed neighbour, without searching past an unavailable one. */
	private static void neighbour(final Group g, final int i, final int j, final int base,
			final long distance, final long error, final double ratio, final double[] x, final boolean[] present){
		assert(base==3 || base==14) : "Frozen29-field geometry layout has only upstream and downstream blocks";
		assert(i>=0 && j>=0 && i<g.size && j<g.size) : "Directed blocks are populated only for existing adjacent slots";
		final boolean own=g.family[i]>=0, other=g.family[j]>=0;
		final boolean same=own && other && g.family[i]==g.family[j], valid=same && g.measured[i] && g.measured[j];
		x[base]=1;
		x[base+1]=other ? 1 : 0;
		x[base+2]=own || other ? 1 : 0;
		x[base+3]=own && other ? 1 : 0;
		x[base+4]=same ? 1 : 0;
		x[base+5]=valid ? 1 : 0;
		x[base+6]=distance/3.0;
		present[base+6]=true;
		if(!valid){return;}
		x[base+7]=error/3.0;
		present[base+7]=true;
		if(distance!=0){
			x[base+8]=Math.max(-2, Math.min(2, ratio))/2;
			x[base+9]=1;
			x[base+10]=ratio<-2 || ratio>2 ? 1 : 0;
			present[base+8]=true;
		}
	}

	/** Same-package family equality is meaningful only for two assigned measured winners. */
	private static boolean pairValid(final Group g, final int i, final int j){
		assert(i>=0 && j>=0 && i<g.size && j<g.size && i!=j) : "Support compares two distinct admitted candidates";
		return g.family[i]>=0 && g.family[i]==g.family[j] && g.measured[i] && g.measured[j];
	}

	/** Signed coding distance; widening precedes subtraction and strand multiplication. */
	public static long distance(final Group g, final int i, final int j){
		require(g!=null && i>=0 && j>=0 && i<g.size && j<g.size, "Distance requires two bound group slots");
		return (1L-2L*g.strand)*((long)g.start[j]-g.start[i]);
	}

	/** Signed origin mismatch in bases, including fractional-codon distances without rounding. */
	public static long residual(final Group g, final int i, final int j){
		return distance(g, i, j)-3L*((long)g.offset[j]-g.offset[i]);
	}

	/** Raw congruence, distinct from the capture's alignment-score ratio; zero denominator is invalid. */
	public static double ratio(final long distance, final int ownOffset, final int otherOffset){
		require(distance!=0, "Congruence ratio is unavailable at zero genomic distance; never use epsilon");
		return 3L*((long)otherOffset-ownOffset)/(double)distance;
	}

	/** Frozen LOG squash; no data-dependent scaling or alternative encoding is selected. */
	public static double squash(final double value, final int headLength){
		require(Double.isFinite(value) && headLength>0, "Finite geometry and bound positive H required");
		if(value==0){return 0;}
		return Math.copySign(Math.min(1, Math.log1p(Math.abs(value))/Math.log1p(headLength)), value);
	}

	/** Boolean columns bypass stage-one fitting; the slot-valid bits remain in the untouched prefix. */
	public static boolean isFlag(final int column){
		require(column>=0 && column<WIDTH, "Geometry column outside frozen29-field layout");
		if(column==0 || column==1 || column==25){return true;}
		if(column>=3 && column<25){final int k=(column-3)%11;return k<=5 || k>=9;}
		return false;
	}

	/** Stable named presence predicates are serialized beside the fitted parameters. */
	public static String presenceRule(final int column){
		if(isFlag(column)){return "always_known";}
		switch(column){
			case 2: return "offset_valid";
			case 9: return "up_present";
			case 10: return "up_geometry_valid";
			case 11: return "up_ratio_valid";
			case 20: return "down_present";
			case 21: return "down_geometry_valid";
			case 22: return "down_ratio_valid";
			case 26: case 27: case 28: return "support_valid";
			default: throw new AssertionError("No presence predicate for geometry column "+column);
		}
	}

	/**
	 * Frozen stage-one parameters; no refitting or stage-two trainer transform occurs here.
	 * These moments describe the neighbour-geometry fields.
	 */
	public static final class Normalizer {
		private final long[] count;
		private final double[] mean, sd;

		/** Restore a validated named feature table; flag rows must have identity parameters. */
		public Normalizer(final long[] counts, final double[] means, final double[] deviations){
			require(counts.length==WIDTH && means.length==WIDTH && deviations.length==WIDTH, "Wrong normalizer width");
			count=counts.clone();
			mean=means.clone();
			sd=deviations.clone();
			for(int i=0; i<WIDTH; i++){
				require(count[i]>=0 && Double.isFinite(mean[i]) && Double.isFinite(sd[i]) && sd[i]>=.001,
					"New feature moments must be finite with a positive floored SD");
				if(isFlag(i)){require(count[i]==0 && mean[i]==0 && sd[i]==1, "Flag moments must remain identity");}
				else if(count[i]==0){require(mean[i]==0 && sd[i]==.001, "All-missing feature has explicit zero-count parameters");}
			}
		}
		public long count(final int i){return count[i];}
		public double mean(final int i){return mean[i];}
		public double sd(final int i){return sd[i];}

		/** Normalize into reused output; unknown payload and flags follow their separate contracts. */
		public void apply(final double[] values, final boolean[] present, final float[] out){
			require(values.length==WIDTH && present.length==WIDTH && out.length==WIDTH, "Wrong normalization layout");
			for(int i=0; i<WIDTH; i++){
				require(Double.isFinite(values[i]), "Nonfinite geometry at application");
				if(isFlag(i)){
					require(present[i] && (values[i]==0 || values[i]==1), "Invalid geometry flag");
					out[i]=(float)values[i];
				}else if(present[i] && count[i]>0){
					final double z=(values[i]-mean[i])/sd[i];
					require(Double.isFinite(z), "Nonfinite standardized geometry");
					out[i]=(float)Math.max(-10, Math.min(10, z));
				}else{
					if(!present[i]){require(Double.doubleToRawLongBits(values[i])==0, "Unavailable input must be inert");}
					out[i]=0;
					// A wholly unobserved training column cannot acquire an evaluation-derived scale.
				}
			}
		}
	}


	/*--------------------------------------------------------------*/
	/*----------------             Fields           ----------------*/
	/*--------------------------------------------------------------*/

	private final R4BStartFeatures base;
	private final Normalizer normalizer;
	private final int head;
	private final float[] clean=new float[2809], normalized=new float[WIDTH];
	private final int[] nativeMap=new int[SLOTS];
	private final Group group=new Group();
	private final Workspace work=new Workspace();

	private static void require(final boolean condition, final String why){
		if(!condition){throw new IllegalArgumentException(why);}
	}
	private static final int[] SQUASH_COLUMNS={2,9,10,20,21};
	public static final String FORMAT="head_neighbour_geometry_v1";
	public static final int WIDTH=29, SLOTS=36, SLOT_STRIDE=78;
	public static final String[] NAMES={"has_family","offset_valid","own_offset",
		"up_present","up_has_family","up_either_assigned","up_both_assigned","up_same_family","up_geometry_valid",
		"up_distance","up_residual","up_ratio_half_clipped","up_ratio_valid","up_ratio_clipped",
		"down_present","down_has_family","down_either_assigned","down_both_assigned","down_same_family","down_geometry_valid",
		"down_distance","down_residual","down_ratio_half_clipped","down_ratio_valid","down_ratio_clipped",
		"support_valid","support_one_fraction","support_three_fraction","support_log_count"};
}
