package ddl;

/**
 * Immutable DDL register-key layouts.
 * <p>
 * Legacy 16-bit keys keep the native 6-bit exponent and 10-bit mantissa bytes
 * unchanged. Compact keys reserve the bit above the projected exponent/mantissa
 * field as an occupancy marker, so literal zero remains the only empty key.
 */
public final class DDLKeyLayout{
	/** Canonical semantic descriptor; transport width alone cannot identify a compact layout. */
	public String metadata(){
		return "#ddlkeylayout\ttransportbits=16\tkeybits="+keyBits+"\texponentbits="+exponentBits+
			"\tmantissabits="+mantissaBits+"\toccupancy="+(compact ? "bit"+keyBits : "nonzero")+
			"\twinner=full6bit_exponent_before_projection";
	}

	/** Reject incomplete or contradictory metadata instead of inferring from observed values. */
	public static DDLKeyLayout fromMetadata(final String text){
		for(final DDLKeyLayout layout : new DDLKeyLayout[]{LEGACY16,COMPACT14}){
			if(layout.metadata().equals(text)){return layout;}
		}
		throw new IllegalArgumentException("Unsupported DDL key-layout metadata: "+text);
	}

	/** Explicit legacy selection is equivalent to the historical absence of this option. */
	public static void normalizeOption(final java.util.Map<String,String> options){
		if(options.containsKey("keybits")){
			final DDLKeyLayout layout=forBits(Integer.parseInt(options.get("keybits")));
			if(layout==LEGACY16){options.remove("keybits");}
			else{options.put("keybits",Integer.toString(layout.keyBits));}
		}
	}

	/** The optional suffix is written only for non-legacy member-profile descriptors. */
	public static DDLKeyLayout fromProfileGeometry(final String geometry){
		if(geometry==null){throw new IllegalArgumentException("Profile geometry is required");}
		final String tag=";ddlkeybits=";
		final int at=geometry.indexOf(tag);
		return at<0 ? LEGACY16 : forBits(Integer.parseInt(geometry.substring(at+tag.length())));
	}
	public static DDLKeyLayout forBits(final int bits){
		switch(bits){
			case 16:return LEGACY16;
			case 14:return COMPACT14;
			default:throw new IllegalArgumentException("DDL key width must be14 or legacy16: "+bits);
		}
	}

	/** Zero is an empty full-score slot; a positive full score may project to compact key zero. */
	public boolean validStored(final char stored){
		return (stored&~storedMask)==0 && (!compact || stored==0 || (stored&occupiedBit)!=0);
	}

	public static final DDLKeyLayout LEGACY16=
		new DDLKeyLayout("legacy16", 6, 10, 0);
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
	 */
	public int fullScore(final long hash){
		final int nlz=Long.numberOfLeadingZeros(hash)&63;
		final int shift=shiftOffset-nlz;
		return Math.max(1, (nlz<<mantissaBits)+(int)((~(hash>>>shift))&mantissaMask));
	}

	/**
	 * Projects an already computed full score into this layout's stored char.
	 * Compact layouts set their occupancy bit after masking the compact key.
	 */
	public char encode(final int fullScore){
		assert(fullScore>=0 && fullScore<=maxFullScore)
			: "Full score out of range for "+name+": "+fullScore+" > "+maxFullScore;
		return fullScore==0 ? 0 : (char)(compact ? (occupiedBit|(fullScore&indexMask)) : fullScore);
	}

	/** Returns true when a stored register holds an observed key. */
	public boolean occupied(final char stored){
		assert(validStored(stored)) : "Stored register must carry its layout's occupancy marker and no extra bits";
		return stored!=0;
	}

	/** Extracts the value used for compact indexing or legacy 16-bit comparison. */
	public int key(final char stored){
		return stored&indexMask;
	}

	public final String name;
	public final int exponentBits;
	public final int mantissaBits;
	public final int keyBits;
	public final int occupiedBit;
	public final int indexMask;
	public final int storedMask;
	public final int maxFullScore;
	public final boolean compact;

	private final int mantissaMask;
	private final int shiftOffset;
}
