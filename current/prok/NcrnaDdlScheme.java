package prok;

import kmer.AbstractKmerTable;

/** Immutable word geometry shared by profile construction and serving queries.
 * Masks clear one packed base in place after validation of the entire span.
 * @author Brian, Raiden
 */
public enum NcrnaDdlScheme{

	FORWARD8_MASKED10(8, 10),
	FORWARD7_MASKED9(7, 9);

	NcrnaDdlScheme(final int shortK_, final int longK_){
		assert(shortK_>0 && longK_==shortK_+2 && longK_<=31)
			: "The shared forward iterator needs ordered packed spans; the long word masks one base without shortening its span";
		shortK=shortK_;
		longK=longK_;
		longMask=AbstractKmerTable.makeMiddleMask(longK, false, 1);
		name=shortK+"+"+longK;
		geometry="FORWARD"+shortK+"_QUARTER_MASKED"+longK+"_THREE_QUARTERS_NATIVE4_12";
		shortWordForm="SHORT"+shortK;
		longWordForm="MASKED"+longK;
	}

	/** CLI choices are explicit; omitted selection retains the registered default. */
	public static NcrnaDdlScheme parse(final String value){
		for(final NcrnaDdlScheme scheme:values()){
			if(scheme.name.equals(value)){return scheme;}
		}
		throw new IllegalArgumentException("DDL word scheme must be 8+10 or 7+9, with one middle base masked in the longer span: "+value);
	}

	/** Metadata must identify the exact word geometry, not only the sketch width. */
	public static NcrnaDdlScheme fromGeometry(final String value){
		for(final NcrnaDdlScheme scheme:values()){
			if(scheme.geometry.equals(value)){return scheme;}
		}
		throw new IllegalArgumentException("Unsupported DDL word geometry: "+value);
	}

	/** Rejects words outside the declared spans or with a nonzero masked base. */
	public boolean shortPaddingWord(final long tagged){
		final long shortRaw=tagged^BuildNcrnaDdlLayoutCounts.wordTag(shortK, true, true);
		if(shortRaw>=0 && shortRaw<(1L<<(2*shortK))){return true;}
		final long longRaw=tagged^BuildNcrnaDdlLayoutCounts.wordTag(longK, false, true);
		if(longRaw<0 || longRaw>=(1L<<(2*longK)) || (longRaw&longMask)!=longRaw){
			throw new IllegalArgumentException("Padding word does not match declared DDL scheme "+name+": "+tagged);
		}
		return false;
	}

	public final int shortK, longK;
	public final long longMask;
	public final String name, geometry, shortWordForm, longWordForm;
}
