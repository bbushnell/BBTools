package prot;

/**
 * Fixed observation types and item order for MAG-QC subnet inputs.
 * The five historical ncRNA items retain their offsets; structural anticodon
 * counts and the unknown residual follow them in the extended expected-copy table.
 *
 * The 64 structural anticodon slots and one unknown residual are followed by
 * appended generic RNA families. The older offsets stay fixed.
 *
 * @author Yoimiya
 */
public final class MagQCObservationLayout{

	private MagQCObservationLayout(){}

	/**
	 * Returns the fixed special width, or -1 for a family-rank subset.
	 *
	 * The family-rank type is {@code famset}. Unknown types, including null, are rejected.
	 */
	public static int specialCount(String type){
		if("famset".equals(type)){return -1;}
		if("ncrna".equals(type)){return LEGACY_COUNT;}
		if("rrna".equals(type)){return RRNA_COUNT;}
		if("rna_v193".equals(type)){return RNA_V193_COUNT;}
		if("trna_anticodon".equals(type)){return ANTICODON_COUNT;}
		throw new IllegalArgumentException("Unknown MAG-QC observation type: "+type);
	}

	/**
	 * Canonical N-item key at a non-protein offset, independent of family count.
	 *
	 * Offsets 0..4 are legacy RNA, 5..68 anticodon codes, 69 the unknown residual,
	 * and 70..82 generic RNA.
	 *
	 * @param index Non-protein offset in the version1.9.3 observation order
	 * @return Stable serialized key for that offset
	 * @throws IllegalArgumentException If the offset is outside the fixed block
	 */
	public static String nonproteinKey(int index){
		if(index<0 || index>=V193_COUNT){
			throw new IllegalArgumentException("Non-protein observation offset outside [0,"+V193_COUNT+"): "+index);
		}
		if(index>=EXTENDED_COUNT){return GENERIC_KEYS[index-EXTENDED_COUNT];}
		if(index<LEGACY_COUNT){return LEGACY_KEYS[index];}
		if(index==EXTENDED_COUNT-1){return "trna_anticodon_unknown";}
		assert(index-LEGACY_COUNT<64) : "The 64 structural anticodon codes precede the unknown residual";
		return "trna_anticodon_"+(index-LEGACY_COUNT);
	}

	/**
	 * Serialized description checked independently of network width and payload hash.
	 *
	 * Returns the literal serialized description for a supported type.
	 * The {@code famset} sentinel is "-".
	 */
	public static String definition(String type){
		final int count=specialCount(type);
		if(count<0){return "-";}
		if("ncrna".equals(type)){return "5 ordered ncRNA observations";}
		if("rrna".equals(type)){return "r16,r23,r5,rother";}
		if("rna_v193".equals(type)){return "r16,r23,r5,rother;generic_rna_v193_13";}
		assert("trna_anticodon".equals(type)) : "specialCount accepts only the four frozen subnet types";
		return "structural anticodon codes 0..63,unknown residual";
	}

	/** Legacy r16, r23, r5, rother and total-tRNA positions. */
	public static final int LEGACY_COUNT=5;
	/** The first four legacy positions, excluding total tRNA. */
	public static final int RRNA_COUNT=4;
	/** All 64 structural anticodon codes followed by one unknown residual. */
	public static final int ANTICODON_COUNT=65;
	/** Width of the legacy RNA and anticodon blocks together. */
	public static final int EXTENDED_COUNT=LEGACY_COUNT+ANTICODON_COUNT;
	/** Appended after the legacy anticodon block; none of its seventy offsets move. */
	public static final int GENERIC_COUNT=13;
	public static final int V193_COUNT=EXTENDED_COUNT+GENERIC_COUNT;
	public static final int RNA_V193_COUNT=RRNA_COUNT+GENERIC_COUNT;

	/**
	 * CallGenes family identity, never a consensus-model name or a display label.
	 *
	 * Lookup is case-sensitive and returns -1 for null or unknown names.
	 */
	public static int genericIndex(final String family){
		if(family==null){return -1;}
		for(int i=0; i<GENERIC_KEYS.length; i++){if(GENERIC_KEYS[i].equals(family)){return i;}}
		return -1;
	}

	/**
	 * A selected generic feature must have one explicit identity in the locked prokaryotic roster.
	 *
	 * Returns the index within the generic-RNA block.
	 */
	public static int requireGenericIndex(final String family){
		final int index=genericIndex(family);
		if(index<0){throw new IllegalArgumentException("Generic RNA is outside the version1.9.3 observation roster: "+family);}
		return index;
	}

	/**
	 * Maps the widened RNA member to the stable global non-protein observation order.
	 *
	 * The first four items use legacy rRNA positions. The next thirteen use the
	 * generic RNA block, skipping tRNA and anticodon positions.
	 */
	public static int rnaV193Index(final int item){
		if(item<0 || item>=RNA_V193_COUNT){throw new IllegalArgumentException("Expanded RNA member item out of range: "+item);}
		return item<RRNA_COUNT ? item : EXTENDED_COUNT+item-RRNA_COUNT;
	}

	private static final String[] LEGACY_KEYS={"r16", "r23", "r5", "rother", "trna"};
	private static final String[] GENERIC_KEYS={"rnasep", "srp_small", "srp_large", "tmrna", "sixs_rf00013", "sixs_rf01685",
		"fmn", "sam1", "tpp", "glycine", "cobalamin_rf00174", "cobalamin_rf01482", "cobalamin_rf01689"};
}
