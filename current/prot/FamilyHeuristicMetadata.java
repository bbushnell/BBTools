package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;

import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.Parse;
import structures.ByteBuilder;
import structures.IntHashMap;

/** Immutable roster-bound member medians and hydrophobicity means for heuristic ranking.
 * @author Yelan
 */
public final class FamilyHeuristicMetadata{

	/** Copies measured metadata from the complete physical roster into live-family order.
	 * Returned arrays own their values and keep rank gaps stable per run.
	 * Empty families leave gaps in the physical ranks. The caller keeps the source roster
	 * stable during the copy and retains the parser policy used to prepare ranking KD values.
	 */
	public static FamilyHeuristicMetadata fromPrepared(final FamilyMemberPreparation.Prepared[] complete,
			final boolean withHydrophobicity){
		return fromPrepared(complete,withHydrophobicity,MemberLengthRange.LEGACY_CAPACITY);
	}

	/** Retains the original-member interval when binding newly prepared whole-protein metadata. */
	public static FamilyHeuristicMetadata fromPrepared(final FamilyMemberPreparation.Prepared[] complete,
			final boolean withHydrophobicity,final MemberLengthRange range){
		require(complete!=null && complete.length>0,"Prepared metadata requires a complete nonempty physical roster");
		final HashSet<String> seen=new HashSet<String>();
		int live=0;
		for(int rank=0; rank<complete.length; rank++){
			final FamilyMemberPreparation.Prepared family=complete[rank];
			require(family!=null && family.rank==rank && family.id!=null && !family.id.isEmpty() &&
				seen.add(family.id) && family.members>=0,"Prepared metadata requires dense physical ranks, unique IDs and nonnegative counts");
			if(family.members>0){live++;}
		}
		require(live>0,"Prepared metadata requires at least one live family");
		final String[] ids=new String[live];
		final int[] ranks=new int[live];
		final long[] members=new long[live];
		final double[] medians=new double[live], hydro=withHydrophobicity ? new double[live] : null;
		for(int rank=0, ordinal=0; rank<complete.length; rank++){
			final FamilyMemberPreparation.Prepared family=complete[rank];
			if(family.members==0){continue;}
			ids[ordinal]=family.id;
			ranks[ordinal]=rank;
			members[ordinal]=family.members;
			medians[ordinal]=family.memberLengthMedian();
			if(withHydrophobicity){hydro[ordinal]=family.rankingHydrophobicity();}
			ordinal++;
		}
		return new FamilyHeuristicMetadata(ids,ranks,members,medians,hydro,range);
	}

	/** Native census quantile: exact middle-pair median and nearest-rank 10th or 90th percentile. */
	public static double lengthQuantile(final int[] histogram,final int count,final int percent,final MemberLengthRange range){
		require(range!=null && histogram!=null && histogram.length>range.max && count>0 && (percent==10 || percent==50 || percent==90),
			"Quantiles require a populated declared-range histogram and a requested10/50/90 percentile");
		long sum=0;
		for(int i=0; i<histogram.length; i++){
			require(histogram[i]>=0 && (range.contains(i) || histogram[i]==0),"Length histogram contains a count outside the declared member range");
			sum+=histogram[i];
		}
		require(sum==count,"Quantile denominator must equal the complete family member population");
		if(percent==50){
			return ((long)atRank(histogram,(count+1L)/2,range)+atRank(histogram,(count+2L)/2,range))/2.0;
		}
		return atRank(histogram,((long)count*percent+99)/100,range);
	}

	/** Preserve the hydro table's twelve-decimal formatter AND its selected native byte parser.
	 * Converts a measured mean with caller-owned scratch without changing outer policy.
	 * Statistics export uses its own Java-parser path, which must remain unchanged.
	 */
	public static double rankingHydrophobicity(final double mean,final ByteBuilder scratch){
		require(Double.isFinite(mean) && mean>=-4.5 && mean<=4.5 && scratch!=null,
			"Ranking KD requires a measured native-scale mean and caller-owned formatting scratch");
		scratch.clear().append(mean,12);
		return Parse.parseDouble(scratch.array,0,scratch.length);
	}

	/** Returns the length at a one-based order statistic without sorting member sequences. */
	private static int atRank(final int[] histogram,final long rank,final MemberLengthRange range){
		require(rank>0,"Member order statistics are one-based");
		long cumulative=0;
		for(int length=range.min; length<=range.max; length++){
			cumulative+=histogram[length];
			if(cumulative>=rank){return length;}
		}
		throw new IllegalArgumentException("Member order statistic exceeds histogram population: "+rank);
	}

	public FamilyHeuristicMetadata(FamilyTailCascade.SearchConfig config,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_){
		this(ids(config), ranks(config), members(config), medians_, medianPin_, familyHydro_, hydroPin_);
	}

	/** Explicit inherited-identity mode retains the same live-roster and numeric checks. */
	public FamilyHeuristicMetadata(FamilyTailCascade.SearchConfig config,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_){
		this(ids(config), ranks(config), members(config), medians_, medianPin_, familyHydro_, hydroPin_, verificationMode_);
	}

	/** File metadata is checked against its package's member interval, independent of runtime queries. */
	public FamilyHeuristicMetadata(FamilyTailCascade.SearchConfig config,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_,MemberLengthRange range){
		this(ids(config),ranks(config),members(config),medians_,medianPin_,familyHydro_,hydroPin_,verificationMode_,range);
	}

	public FamilyHeuristicMetadata(FamilyMemberPreparation.Prepared[] prepared,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_){
		this(ids(prepared), ranks(prepared), members(prepared), medians_, medianPin_, familyHydro_, hydroPin_);
	}

	/** Resident preparation propagates its own policy; no process-global verification switch. */
	public FamilyHeuristicMetadata(FamilyMemberPreparation.Prepared[] prepared,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_){
		this(ids(prepared), ranks(prepared), members(prepared), medians_, medianPin_, familyHydro_,
			hydroPin_, verificationMode_);
	}

	/** Binds retained sidecars to the prepared roster and its explicit member interval. */
	public FamilyHeuristicMetadata(FamilyMemberPreparation.Prepared[] prepared,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_,MemberLengthRange range){
		this(ids(prepared),ranks(prepared),members(prepared),medians_,medianPin_,familyHydro_,hydroPin_,verificationMode_,range);
	}

	public FamilyHeuristicMetadata(String[] ids_,int[] ranks_,long[] members_,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_){
		this(ids_, ranks_, members_, medians_, medianPin_, familyHydro_, hydroPin_, FamilyCalibration.VerificationMode.SHA80);
	}

	/** Compact family records already carry the validated live-order median length and mean KD. */
	public FamilyHeuristicMetadata(FamilyTailCascade.SearchConfig config,double[] lengths_,double[] hydrophobicities_){
		this(ids(config), ranks(config), members(config), lengths_, hydrophobicities_);
	}

	/** Copies in-memory values under the same member contract as their retained representation. */
	public FamilyHeuristicMetadata(FamilyTailCascade.SearchConfig config,double[] lengths_,double[] hydrophobicities_,
			MemberLengthRange range){
		this(ids(config),ranks(config),members(config),lengths_,hydrophobicities_,range);
	}

	/** Structural checks bind measured metadata to live families, not newly measured byte identity. */
	public FamilyHeuristicMetadata(String[] ids_,int[] ranks_,long[] members_,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_){
		this(ids_,ranks_,members_,medians_,medianPin_,familyHydro_,hydroPin_,verificationMode_,MemberLengthRange.LEGACY_CAPACITY);
	}

	/** Owns roster identity and explicit member bounds; input verification keeps its selected policy. */
	public FamilyHeuristicMetadata(String[] ids_,int[] ranks_,long[] members_,Path medians_,String medianPin_,
			Path familyHydro_,String hydroPin_,FamilyCalibration.VerificationMode verificationMode_,MemberLengthRange range){
		require(range!=null,"Ranking metadata requires its declared original-member interval");
		memberRange=range;
		require(verificationMode_!=null, "Member metadata needs an explicit verification policy");
		verificationMode=verificationMode_;
		structural=verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL ? new StructuralInputs() : null;
		require(ids_!=null && ranks_!=null && members_!=null && medians_!=null,
			"Member metadata binding requires live ids, ranks, members and medians");
		require((familyHydro_==null)==(hydroPin_==null), "Member KD binding must name both the table and pin or neither");
		require(ids_.length>0 && ranks_.length==ids_.length && members_.length==ids_.length,
			"Member metadata arrays must name the same nonempty live roster");
		ids=ids_.clone(); ranks=ranks_.clone(); members=members_.clone();
		validateRoster();
		medians=medians_.toAbsolutePath().normalize(); medianPin=medianPin_;
		familyHydro=familyHydro_==null ? null : familyHydro_.toAbsolutePath().normalize(); hydroPin=hydroPin_;
		verify(); lengths=readMedians(); hydrophobicities=familyHydro==null ? null : readHydrophobicities(); verify();
	}

	FamilyHeuristicMetadata(String[] ids_,int[] ranks_,long[] members_,
			double[] lengths_,double[] hydrophobicities_){
		this(ids_,ranks_,members_,lengths_,hydrophobicities_,MemberLengthRange.LEGACY_CAPACITY);
	}

	/** Detaches numerical metadata without rereading files or inferring member bounds from medians. */
	FamilyHeuristicMetadata(String[] ids_,int[] ranks_,long[] members_,
			double[] lengths_,double[] hydrophobicities_,MemberLengthRange range){
		require(range!=null,"In-memory ranking metadata requires its original-member interval");
		memberRange=range;
		require(ids_!=null && ranks_!=null && members_!=null && lengths_!=null,
			"In-memory member metadata binding requires live ids, ranks, members and medians");
		require(ids_.length>0 && ranks_.length==ids_.length && members_.length==ids_.length &&
			lengths_.length==ids_.length && (hydrophobicities_==null || hydrophobicities_.length==ids_.length),
			"In-memory member metadata arrays must name the same nonempty live roster");
		verificationMode=null; structural=null; medians=familyHydro=null; medianPin=hydroPin=null;
		ids=ids_.clone(); ranks=ranks_.clone(); members=members_.clone();
		validateRoster();
		lengths=lengths_.clone(); hydrophobicities=hydrophobicities_==null ? null : hydrophobicities_.clone();
		for(double value : lengths){
			require(memberRange.containsMedian(value),
				"Member median must be an integer or half integer in "+memberRange+"; no imputation");
		}
		if(hydrophobicities!=null){
			for(double value : hydrophobicities){FamilyHeuristicRanking.hydrophobicitySimilarity(value, value);}
		}
	}

	public int families(){return ids.length;}
	public int rank(int ordinal){
		require(ordinal>=0 && ordinal<ranks.length, "Family rank needs a live family ordinal");
		return ranks[ordinal];
	}
	public long members(int ordinal){
		require(ordinal>=0 && ordinal<members.length, "Family member count needs a live family ordinal");
		return members[ordinal];
	}
	public String id(int ordinal){
		require(ordinal>=0 && ordinal<ids.length, "Family ID needs a live family ordinal");
		return ids[ordinal];
	}
	public boolean hasHydrophobicity(){return hydrophobicities!=null;}
	public double median(int ordinal){
		require(ordinal>=0 && ordinal<lengths.length, "Member median diagnostics require a live family ordinal");
		return lengths[ordinal];
	}
	public double hydrophobicity(int ordinal){
		require(hydrophobicities!=null && ordinal>=0 && ordinal<hydrophobicities.length,
			"Member KD diagnostics require a bound hydrophobicity table and live family ordinal");
		return hydrophobicities[ordinal];
	}

	/** Recompute digests only in the default policy; structural mode checks metadata stability. */
	public void verify(){
		if(medians==null){return;}
		require(validIdentity(medianPin) &&
			Files.isRegularFile(medians) && !Files.isSymbolicLink(medians) &&
			(verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL ||
			medianPin.equals(DigestSuffix.file(medians.toString()))), "Member median binding changed: "+medians);
		if(familyHydro!=null){
			require(validIdentity(hydroPin) &&
				Files.isRegularFile(familyHydro) && !Files.isSymbolicLink(familyHydro) &&
				(verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL ||
				hydroPin.equals(DigestSuffix.file(familyHydro.toString()))), "Member KD binding changed: "+familyHydro);
		}
		if(structural!=null){
			try{structural.track(medians);if(familyHydro!=null){structural.track(familyHydro);}}
			catch(java.io.IOException | IllegalStateException failure){
				throw new IllegalArgumentException("Member metadata changed while bound",failure);
			}
		}
	}

	/** Unmeasured is permitted only under the explicit structural policy. */
	private boolean validIdentity(String pin){
		return pin!=null && (pin.matches("[0-9a-f]{20}") ||
			verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL && pin.equals("unmeasured"));
	}

	private void validateRoster(){
		final HashSet<String> seenIds=new HashSet<String>();
		final IntHashMap seenRanks=new IntHashMap(ranks.length*2+1);
		for(int i=0; i<ids.length; i++){
			require(ids[i]!=null && !ids[i].isEmpty() && ids[i].indexOf('\t')<0 && ids[i].indexOf('\n')<0 &&
				ids[i].indexOf('\r')<0 && seenIds.add(ids[i]), "Live family IDs must be unique for metadata binding");
			require(ranks[i]>=0 && seenRanks.get(ranks[i])<0,
				"Live physical ranks must be unique and nonnegative for metadata binding");
			seenRanks.put(ranks[i], i);
			require(members[i]>0, "Metadata binding requires live nonempty family member counts");
		}
	}

	private double[] readMedians(){
		final double[] values=new double[ids.length];
		final ByteFile input=ByteFile.makeByteFile1(medians.toString(), false);
		final LineParser1 lp=new LineParser1('\t');
		int count=0;
		try{
			final byte[] first=input.nextLine();
			if(Arrays.equals(first,PORTABLE_MEDIAN_HEADER)){return readPortable(input,false,values);}
			require(Arrays.equals(first, MEDIAN_HEADER), "Unexpected member median table schema");
			final HashMap<String,Integer> ordinals=new HashMap<String,Integer>();
			for(int i=0; i<ids.length; i++){
				require(ordinals.put(ids[i], i)==null, "Live family IDs must be unique for median binding");
			}
			final boolean[] seen=new boolean[values.length];
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				lp.set(line); require(lp.terms()==6, "Member median rows need six fields");
				final Integer ordinal=ordinals.get(lp.parseString(0));
				require(ordinal!=null && !seen[ordinal] && lp.parseLong(1)==members[ordinal],
					"Median identity and count must match the exact live family roster once");
				final double value=lp.parseDouble(3);
				require(memberRange.containsMedian(value),
					"Member median must be an integer or half integer in "+memberRange+"; no imputation");
				values[ordinal]=value; seen[ordinal]=true; count++;
			}
		}finally{require(!input.close(), "Member median table read failed");}
		require(count==ids.length, "Member median table is incomplete"); return values;
	}

	private double[] readHydrophobicities(){
		final double[] values=new double[ids.length];
		final ByteFile input=ByteFile.makeByteFile1(familyHydro.toString(), false);
		final LineParser1 lp=new LineParser1('\t');
		int rows=0, count=0;
		try{
			final byte[] first=input.nextLine();
			if(Arrays.equals(first,PORTABLE_HYDRO_HEADER)){return readPortable(input,true,values);}
			require(Arrays.equals(first, HYDRO_HEADER), "Unexpected member KD table schema");
			final IntHashMap ordinals=new IntHashMap(ids.length*2+1);
			for(int i=0; i<ranks.length; i++){ordinals.put(ranks[i], i);}
			final boolean[] seen=new boolean[values.length];
			final HashSet<String> rowIds=new HashSet<String>();
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				lp.set(line); require(lp.terms()==4, "Member KD rows need rank, identity, count and mean");
				final int rank=lp.parseInt(0); final String id=lp.parseString(1); final long n=lp.parseLong(2);
				require(rank==rows++ && n>=0 && !id.isEmpty() && rowIds.add(id),
					"Member KD rows must use dense nonnegative physical ranks and unique family identities");
				final int ordinal=ordinals.get(rank);
				if(n==0){
					require(ordinal<0 && lp.termEquals("NA", 3), "Empty KD rows must be non-live and explicitly undefined");
				}else{
					require(ordinal>=0 && !seen[ordinal] && id.equals(ids[ordinal]) && n==members[ordinal],
						"Member KD rank, identity and count must match the exact live family roster");
					values[ordinal]=lp.parseDouble(3);
					FamilyHeuristicRanking.hydrophobicitySimilarity(values[ordinal], values[ordinal]);
					seen[ordinal]=true; count++;
				}
			}
		}finally{require(!input.close(), "Member KD table read failed");}
		require(count==ids.length, "Member KD table is incomplete; no consensus fallback"); return values;
	}

	/** Reads the explicit live-roster sidecar using the existing A48 integer decoder.
	 * Decodes one A48 sidecar row per live family in roster order, checking its physical rank and count.
	 * Physical rank gaps remain legal; omitted, duplicated or reordered live rows do not.
	 * The owner closes the ByteFile, including on a malformed record.
	 */
	private double[] readPortable(final ByteFile input,final boolean hydro,final double[] values){
		require(Arrays.equals(input.nextLine(),PORTABLE_COLUMNS),"Portable member columns must declare rank, ID, count and float32 value");
		assert(values.length==ids.length) : "Member reader owns one value slot per live family";
		final LineParser1 lp=new LineParser1('\t');
		int ordinal=0;
		for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
			lp.set(line);
			require(lp.terms()==4 && ordinal<ids.length && a48(lp,0,0,31)==ranks[ordinal] &&
				lp.termEquals(ids[ordinal],1) && a48(lp,2,0,63)==members[ordinal],
				"Portable member rows must match every ordered live rank, family ID and member count");
			final float value=Float.intBitsToFloat((int)a48(lp,3,0,32));
			require(Float.isFinite(value),"Portable member float32 values must be finite");
			if(hydro){FamilyHeuristicRanking.hydrophobicitySimilarity(value,value);}
			else{require(memberRange.containsMedian(value),"Portable median must retain the exact integer/half-integer member range");}
			values[ordinal++]=value;
		}
		require(ordinal==ids.length,"Portable member table is incomplete");
		return values;
	}

	/** Writes only caller-consumed values and their roster binding. Medians must be
	 * exact float32 values. KD means are explicitly narrowed candidates and still
	 * require caller-output validation before replacing the original double values.
	 */
	void writePortable(final Path output,final boolean hydro){
		require(output!=null && !Files.exists(output) && (!hydro || hydrophobicities!=null),
			"Portable member output must be fresh and have its selected measured values");
		verify();
		final ByteStreamWriter out=FamilyMemberRetention.bgzfWriter(output);
		out.start();
		final ByteBuilder row=new ByteBuilder();
		try{
			out.print(row.append(hydro ? PORTABLE_HYDRO_HEADER : PORTABLE_MEDIAN_HEADER).nl().append(PORTABLE_COLUMNS).nl());
			for(int i=0;i<ids.length;i++){
				final double original=hydro ? hydrophobicities[i] : lengths[i];
				final float value=(float)original;
				require(Float.isFinite(value) && (hydro || (double)value==original),"Portable length conversion must preserve the exact median");
				row.clear().appendA48(ranks[i]).tab().append(ids[i]).tab().appendA48(members[i]).tab().appendFloatA48(value).nl();
				out.print(row);
			}
		}finally{require(!out.poisonAndWait(),"Portable member sidecar write failed: "+output);}
		verify();
	}

	/** Validates canonical unsigned-width A48 tokens before calling the established
	 * decoder. Count fields retain their signed-positive integer width.
	 */
	static long a48(final LineParser1 lp,final int column,final int skip,final int bits){
		assert(bits>0 && bits<=63 && skip>=0) : "A48 fields declare their raw integer width and optional role prefix";
		lp.setBounds(column);
		final byte[] line=lp.line();
		final int start=lp.a()+skip,end=lp.b(),length=end-start;
		final int symbols=(bits+5)/6;
		require(length>0 && length<=symbols && (length==1 || line[start]!='0'),"Noncanonical A48 field width or leading zero");
		for(int i=start;i<end;i++){require(line[i]>=48 && line[i]<=111,"Invalid A48 field symbol");}
		require(length<symbols || line[start]-48<(1L<<(bits-6*(symbols-1))),"A48 value exceeds its declared bit width");
		return Parse.parseLongA48(line,start,end);
	}

	private static String[] ids(FamilyTailCascade.SearchConfig config){
		require(config!=null && config.families!=null, "Metadata binding needs a classifier live roster");
		final String[] out=new String[config.families.length];
		for(int i=0; i<out.length; i++){out[i]=family(config, i).id;}
		return out;
	}

	private static int[] ranks(FamilyTailCascade.SearchConfig config){
		require(config!=null && config.families!=null, "Metadata binding needs a classifier live roster");
		final int[] out=new int[config.families.length];
		for(int i=0; i<out.length; i++){out[i]=family(config, i).rank;}
		return out;
	}

	private static long[] members(FamilyTailCascade.SearchConfig config){
		require(config!=null && config.families!=null, "Metadata binding needs a classifier live roster");
		final long[] out=new long[config.families.length];
		for(int i=0; i<out.length; i++){out[i]=family(config, i).members;}
		return out;
	}

	private static FamilyReference family(FamilyTailCascade.SearchConfig config, int ordinal){
		final FamilyReference family=config.families[ordinal];
		require(family!=null, "Metadata binding needs a complete classifier live roster");
		return family;
	}

	private static String[] ids(FamilyMemberPreparation.Prepared[] prepared){
		require(prepared!=null, "Metadata binding needs prepared live families");
		final String[] out=new String[prepared.length];
		for(int i=0; i<out.length; i++){out[i]=prepared(prepared, i).id;}
		return out;
	}

	private static int[] ranks(FamilyMemberPreparation.Prepared[] prepared){
		require(prepared!=null, "Metadata binding needs prepared live families");
		final int[] out=new int[prepared.length];
		for(int i=0; i<out.length; i++){out[i]=prepared(prepared, i).rank;}
		return out;
	}

	private static long[] members(FamilyMemberPreparation.Prepared[] prepared){
		require(prepared!=null, "Metadata binding needs prepared live families");
		final long[] out=new long[prepared.length];
		for(int i=0; i<out.length; i++){out[i]=prepared(prepared, i).members;}
		return out;
	}

	private static FamilyMemberPreparation.Prepared prepared(FamilyMemberPreparation.Prepared[] prepared, int ordinal){
		final FamilyMemberPreparation.Prepared family=prepared[ordinal];
		require(family!=null, "Metadata binding needs complete prepared live families");
		return family;
	}

	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}

	public final MemberLengthRange memberRange;
	private final Path medians, familyHydro;
	private final FamilyCalibration.VerificationMode verificationMode;
	private final StructuralInputs structural;
	private final String medianPin, hydroPin;
	private final String[] ids;
	private final int[] ranks;
	private final long[] members;
	private final double[] lengths, hydrophobicities;
	private static final byte[] MEDIAN_HEADER=("family\tmembers\tlength_p10\tlength_median"+
		"\tlength_p90\tcount_under_200").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] HYDRO_HEADER=("family_rank\tfamily_id\tN\thydrophobicity_mean")
		.getBytes(StandardCharsets.US_ASCII);
	private static final byte[] PORTABLE_MEDIAN_HEADER="#family_length_medians\t1\ta48_f32".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] PORTABLE_HYDRO_HEADER="#family_member_hydrophobicity\t1\ta48_f32_candidate".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] PORTABLE_COLUMNS="rank_a48\tfamily_id\tmembers_a48\tvalue_f32_a48".getBytes(StandardCharsets.US_ASCII);
}
