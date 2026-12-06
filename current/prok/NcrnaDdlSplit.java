package prok;

/** Immutable allocation of sketch bins to short and masked-long words.
 * Member-voted resources and omitted consensus choices retain quarter-short bins.
 * @author Brian, Raiden
 */
public enum NcrnaDdlSplit{

	QUARTER_SHORT(2, "25/75"),
	HALF_SHORT(1, "50/50");

	NcrnaDdlSplit(final int partitionBits_, final String name_){
		assert(partitionBits_==1 || partitionBits_==2)
			: "BuildNcrnaDdlLayoutCounts.partitionFor supports half-short and quarter-short selector partitions";
		partitionBits=partitionBits_;
		name=name_;
	}

	/** Experimental selection changes allocation only; no omitted default changes. */
	public static NcrnaDdlSplit parse(final String value){
		for(final NcrnaDdlSplit split:values()){
			if(split.name.equals(value)){return split;}
		}
		throw new IllegalArgumentException("DDL split must be 25/75 or 50/50, naming short then masked-long bins: "+value);
	}

	/** Percentages always name short bins first, masked-long bins second. */
	public final String name;
	public final int partitionBits;
}
