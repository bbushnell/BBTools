package prok;

import parse.Parse;

/** Immutable, experimental native start-offset policy over full translated CDS length.
 * Disabled unless explicitly requested; other native scoring constants remain scalar.
 * @author Brian Bushnell, Fischl
 */
public final class LengthE1Policy {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	private LengthE1Policy(final boolean enabled_, final float short_, final float long_,
			final int l1_, final int l2_){
		if(!Float.isFinite(short_) || !Float.isFinite(long_) || l1_<0 || l1_>l2_){
			throw new IllegalArgumentException("Length e1 requires finite endpoints and 0<=L1<=L2 in amino acids: "+
				short_+", "+long_+", "+l1_+", "+l2_);
		}
		enabled=enabled_;
		shortOffset=short_;
		longOffset=long_;
		l1=l1_;
		l2=l2_;
	}

	/** Creates one run policy; candidates retain only the resolved primitive offset. */
	public static LengthE1Policy ramp(final float shortOffset, final float longOffset,
			final int l1, final int l2){
		return new LengthE1Policy(true, shortOffset, longOffset, l1, l2);
	}

	/*--------------------------------------------------------------*/
	/*----------------           Scoring            ----------------*/
	/*--------------------------------------------------------------*/

	/** Resolve once using full candidate AA length, before any overlap penalty.
	 * length<L1 is short; length>=L2 is long; otherwise interpolate. Thus L1=L2=100
	 * puts 99 in short and 100 in long, and never divides by zero. */
	public float resolve(final int aminoAcids){
		assert(enabled && aminoAcids>0 && l1<=l2 && Float.isFinite(shortOffset) && Float.isFinite(longOffset)) :
			"Candidate e1 needs an enabled finite policy and positive translated length before DP: "+
			aminoAcids+", L1="+l1+", L2="+l2;
		if(!enabled || aminoAcids<=0){throw new IllegalArgumentException("Resolve length e1 only for an enabled positive-length CDS");}
		if(aminoAcids<l1){return shortOffset;}
		if(aminoAcids>=l2){return longOffset;}
		if(shortOffset==longOffset){return shortOffset;}
		final double t=(aminoAcids-(double)l1)/(l2-(double)l1);
		final float offset=(float)(shortOffset+t*((double)longOffset-shortOffset));
		assert(Float.isFinite(offset)) : "Finite endpoint interpolation must produce a finite candidate start offset";
		return offset;
	}

	/*--------------------------------------------------------------*/
	/*----------------         CLI Parsing          ----------------*/
	/*--------------------------------------------------------------*/

	/** Shared parser for ordinary calls and replay, frozen before creating any workers. */
	public static final class Builder {
		/** Accept only this policy's options; specifying endpoints alone does not enable it. */
		public boolean parse(final String key, final String value){
			assert(key!=null) : "The native and replay parsers must supply an option name";
			if(key.equalsIgnoreCase("lengthe1")){enabled=Parse.parseBoolean(value);}
			else if(key.equalsIgnoreCase("e1short")){shortOffset=Float.parseFloat(value);}
			else if(key.equalsIgnoreCase("e1long")){longOffset=Float.parseFloat(value);}
			else if(key.equalsIgnoreCase("e1l1")){l1=Parse.parseIntKMG(value);}
			else if(key.equalsIgnoreCase("e1l2")){l2=Parse.parseIntKMG(value);}
			else{return false;}
			return true;
		}

		/** Validate supplied endpoints even when disabled; OFF still uses the original scalar arithmetic. */
		public LengthE1Policy build(){
			final LengthE1Policy policy=new LengthE1Policy(enabled, shortOffset, longOffset, l1, l2);
			return enabled ? policy : OFF;
		}

		private boolean enabled;
		private float shortOffset=0.35f, longOffset=0.35f;
		private int l1=100, l2=100;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	public final boolean enabled;
	public final float shortOffset, longOffset;
	public final int l1, l2;
	public static final LengthE1Policy OFF=new LengthE1Policy(false, 0.35f, 0.35f, 100, 100);
}
