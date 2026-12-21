package ddl;

/**
 * Immutable DDL register-key layouts.
 * <p>
 * Legacy 16-bit keys keep the native 6-bit exponent and 10-bit mantissa bytes
 * unchanged. Compact keys reserve the bit above the projected exponent/mantissa
 * field as an occupancy marker, so literal zero remains the only empty key.
 *
 * Both layouts store registers in a 16-bit {@code char}. The compact layout
 * keeps the low four exponent bits, sets bit 14 for occupied registers and leaves
 * bit 15 clear. A compact register may be occupied with payload zero.
 *
 * Select register winners and fold registers using full scores before projecting
 * them. Discarding exponent bits can reverse the order of two scores. Bind the
 * layout explicitly when reading profiles or indexing their stored keys.
 */
public final class DDLKeyLayout{
	/**
	 * Canonical semantic descriptor; transport width alone cannot identify a compact layout.
	 *
	 * The descriptor is tab-separated.
	 *
	 * @return Descriptor including transport width, payload widths, occupancy and winner rule
	 */
	public String metadata(){
		return "#ddlkeylayout\ttransportbits=16\tkeybits="+keyBits+"\texponentbits="+exponentBits+
			"\tmantissabits="+mantissaBits+"\toccupancy="+(compact ? "bit"+keyBits : "nonzero")+
			"\twinner=full6bit_exponent_before_projection";
	}

	/**
	 * Reject incomplete or contradictory metadata instead of inferring from observed values.
	 *
	 * Resolves an exact canonical descriptor from {@link #metadata()}.
	 *
	 * @param text Complete descriptor line
	 * @return The canonical layout described by the line
	 * @throws IllegalArgumentException If the line does not exactly match a supported layout
	 */
	public static DDLKeyLayout fromMetadata(final String text){
		for(final DDLKeyLayout layout : new DDLKeyLayout[]{LEGACY16,COMPACT14}){
			if(layout.metadata().equals(text)){return layout;}
		}
		throw new IllegalArgumentException("Unsupported DDL key-layout metadata: "+text);
	}

	/**
	 * Explicit legacy selection is equivalent to the historical absence of this option.
	 *
	 * Canonicalizes the option map in place by removing explicit {@code keybits=16}.
	 *
	 * @param options Mutable option map. A missing key width leaves it unchanged.
	 * @throws IllegalArgumentException If the supplied key width is nonnumeric or unsupported
	 */
	public static void normalizeOption(final java.util.Map<String,String> options){
		if(options.containsKey("keybits")){
			final DDLKeyLayout layout=forBits(Integer.parseInt(options.get("keybits")));
			if(layout==LEGACY16){options.remove("keybits");}
			else{options.put("keybits",Integer.toString(layout.keyBits));}
		}
	}

	/**
	 * The optional suffix is written only for non-legacy member-profile descriptors.
	 *
	 * An absent {@code ;ddlkeybits=} suffix selects the legacy layout.
	 *
	 * @param geometry Profile geometry with an optional final key-width suffix
	 * @return The layout named by the suffix, or {@link #LEGACY16}
	 * @throws IllegalArgumentException If the descriptor is null or its key width is invalid
	 */
	public static DDLKeyLayout fromProfileGeometry(final String geometry){
		if(geometry==null){throw new IllegalArgumentException("Profile geometry is required");}
		final String tag=";ddlkeybits=";
		final int at=geometry.indexOf(tag);
		return at<0 ? LEGACY16 : forBits(Integer.parseInt(geometry.substring(at+tag.length())));
	}

	/**
	 * Selects the canonical layout for a payload width.
	 * @param bits Exponent plus mantissa bits, excluding any occupancy bit
	 * @return The legacy 16-bit or compact 14-bit layout
	 * @throws IllegalArgumentException If the payload width is neither 16 nor 14
	 */
	public static DDLKeyLayout forBits(final int bits){
		switch(bits){
			case 16: return LEGACY16;
			case 14: return COMPACT14;
			default: throw new IllegalArgumentException("DDL key width must be 14 (compact) or 16 (legacy): "+bits);
		}
	}

	/**
	 * Zero is an empty full-score slot. A positive full score may project to a
	 * zero compact payload before the occupancy bit is set.
	 *
	 * Checks that a stored register uses the permitted bits. Compact nonzero
	 * values require the occupancy marker. Zero is a valid empty register.
	 *
	 * @param stored Unsigned 16-bit register value
	 * @return Whether the value is valid in this layout
	 */
	public boolean validStored(final char stored){
		return (stored&~storedMask)==0 && (!compact || stored==0 || (stored&occupiedBit)!=0);
	}

	/** Historical six-bit exponent and ten-bit mantissa layout. */
	public static final DDLKeyLayout LEGACY16=
		new DDLKeyLayout("legacy16", 6, 10, 0);
	/** Four stored exponent bits, ten mantissa bits and an occupancy marker. */
	public static final DDLKeyLayout COMPACT14=
		new DDLKeyLayout("compact14", 4, 10, 1<<14);

	private DDLKeyLayout(final String name_, final int exponentBits_,
			final int mantissaBits_, final int occupiedBit_){
		name=name_;
		exponentBits=exponentBits_;
		mantissaBits=mantissaBits_;
		keyBits=exponentBits+mantissaBits;
		compact=(occupiedBit_!=0);
		occupiedBit=occupiedBit_;
		indexMask=(1<<keyBits)-1;
		storedMask=compact ? (occupiedBit|indexMask) : indexMask;
		mantissaMask=(1<<mantissaBits)-1;
		shiftOffset=63-mantissaBits;
		maxFullScore=(63<<mantissaBits)|mantissaMask;
		assert(exponentBits>0 && exponentBits<=6 && mantissaBits>0 && mantissaBits<=11)
			: "DDL key layouts need positive exponent/mantissa fields: exponent="
				+exponentBits+", mantissa="+mantissaBits;
		assert(keyBits+(compact ? 1 : 0)<=16)
			: "Projected key plus occupancy bit must fit a char: keyBits="+keyBits
				+", occupiedBit="+occupiedBit;
	}

	/**
	 * Encodes a hash into the full unsigned DDL score for this layout's mantissa
	 * precision. The leading-zero exponent is not truncated to compact storage.
	 *
	 * A zero hash uses the wrapped exponent zero, as in the legacy formula.
	 *
	 * @param hash Full hash of the observed word
	 * @return Full score from 1 through {@link #maxFullScore}, before projection
	 */
	public int fullScore(final long hash){
		final int nlz=Long.numberOfLeadingZeros(hash)&63;
		final int shift=shiftOffset-nlz;
		return Math.max(1, (nlz<<mantissaBits)+(int)((~(hash>>>shift))&mantissaMask));
	}

	/**
	 * Projects an already computed full score into this layout's stored char.
	 * Compact layouts set their occupancy bit after masking the compact key.
	 *
	 * @param fullScore Full score within range, or zero for an empty register
	 * @return The stored 16-bit register value
	 */
	public char encode(final int fullScore){
		assert(fullScore>=0 && fullScore<=maxFullScore)
			: "Full score out of range for "+name+": "+fullScore+" > "+maxFullScore;
		return fullScore==0 ? 0 : (char)(compact ? (occupiedBit|(fullScore&indexMask)) : fullScore);
	}

	/**
	 * Returns true when a stored register holds an observed key.
	 *
	 * @param stored Valid register for this layout, including literal zero
	 * @return Whether the stored value is nonzero
	 */
	public boolean occupied(final char stored){
		assert(validStored(stored)) : "Stored register must carry its layout's occupancy marker and no extra bits";
		return stored!=0;
	}

	/**
	 * Extracts the value used for compact indexing or legacy 16-bit comparison.
	 *
	 * An occupied compact register and an empty register can both yield payload zero.
	 *
	 * @param stored Register value for this layout
	 * @return Payload with the occupancy marker cleared
	 */
	public int key(final char stored){
		return stored&indexMask;
	}

	/** Layout name used in diagnostics. */
	public final String name;
	/** Number of exponent bits in the stored payload. */
	public final int exponentBits;
	/** Number of mantissa bits in the full score and stored payload. */
	public final int mantissaBits;
	/** Payload width, excluding any occupancy bit. */
	public final int keyBits;
	/** Occupancy marker mask, zero for the legacy layout. */
	public final int occupiedBit;
	/** Mask for the stored exponent and mantissa payload. */
	public final int indexMask;
	/** Mask of all permitted register bits, including any occupancy marker. */
	public final int storedMask;
	/** Largest full score before projection. */
	public final int maxFullScore;
	/** Whether this layout uses compact projection and explicit occupancy. */
	public final boolean compact;

	private final int mantissaMask;
	private final int shiftOffset;
}
