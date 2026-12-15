package prot;

import java.math.BigDecimal;
import java.util.HashSet;
import java.util.Locale;

import parse.Parse;
import prot.FamilyMatchInformation.View;
import structures.ByteBuilder;

/** Immutable stop-tail bonus formula for replay sweeps over one measured assignment.
 * The formula returns an absolute caller score contribution; callers must not multiply it
 * by the legacy tailbonus scale.
 * @author Yelan, Fischl
 */
public final class FamilyBonusFormula{

	/** Freeze the selected formula and derive ratio bounds once, outside candidate scoring.
	 * Builder and rebinding state are already validated.
	 * Decimal endpoint construction preserves the declared triangle support without per-candidate allocation. */
	private FamilyBonusFormula(Form form_,Signal signal_,LengthMode lengthMode_,
			double a_,double b_,double x_,double y_,double z_,double scale_,double cap_,double outer_,
			double shortA_,double shortB_,double shortScale_,double shortOuter_,
			double i0_, double longI0_, double shortI0_, boolean automaticI0_, int boundMatrixScale_,
			boolean shortBoost_, double shortMultiplier_, int shortL1_, int shortL2_, boolean zeroFloor_,
			double shortRescue_, boolean shortRescueFloor_, double shortRescueHalfWidth_, RescueShape shortRescueShape_){
		form=form_;
		signal=signal_;
		lengthMode=lengthMode_;
		a=a_;
		b=b_;
		x=x_;
		y=y_;
		z=z_;
		scale=scale_;
		cap=cap_;
		i0=i0_;
		outer=outer_;
		shortA=shortA_;
		shortB=shortB_;
		shortScale=shortScale_;
		shortOuter=shortOuter_;
		longI0=longI0_;
		shortI0=shortI0_;
		automaticI0=automaticI0_;
		boundMatrixScale=boundMatrixScale_;
		shortBoost=shortBoost_;
		shortMultiplier=shortMultiplier_;
		shortL1=shortL1_;
		shortL2=shortL2_;
		zeroFloor=zeroFloor_;
		shortRescue=shortRescue_;
		shortRescueFloor=shortRescueFloor_;
		shortRescueHalfWidth=shortRescueHalfWidth_;
		shortRescueShape=shortRescueShape_;
		// Decimal recipe endpoints avoid 1-.9 rounding below the intended .1 boundary.
		// This one-time conversion adds no per-candidate allocation or arithmetic.
		final BigDecimal width=BigDecimal.valueOf(shortRescueHalfWidth);
		shortRescueLower=BigDecimal.ONE.subtract(width).doubleValue();
		shortRescueUpper=BigDecimal.ONE.add(width).doubleValue();
	}

	public boolean requiresInformation(){return signal!=null && signal.information;}
	public boolean requiresView(){return form==Form.SQRT_RATIO && longI0>0;}
	public boolean requiresFamilySetView(){return requiresView() || lengthMode==LengthMode.VIEW_STEP;}
	/** Capture of the original bonus requires every experimental adjustment to be disabled. */
	public boolean adjustsBonus(){return shortBoost || zeroFloor || shortRescue>0;}
	/** A positive absolute-score amplitude enables the SHORT rescue route. */
	public boolean shortRescueEnabled(){return shortRescue>0;}
	/** The SHORT base is floored only when rescue is enabled and its own floor flag is set. */
	public boolean floorsShortRescue(){return shortRescue>0 && shortRescueFloor;}
	public boolean usesRawAlignmentScore(){return signal==Signal.BLOSUM_RAW;}

	/** Resolve an omitted raw divisor without mutating the requested formula.
	 * Rebinding checks every loaded matrix; an automatic scalar cannot represent
	 * different scales, even when an explicit-divisor override was requested.
	 */
	public FamilyBonusFormula bindRawScoreI0(final int matrixScale,final View view,
			final String binding,final boolean explicitOverride){
		if(!usesRawAlignmentScore()){return this;}
		require(matrixScale>0,"Bound matrix scale must be positive for "+binding);
		if(automaticI0){
			require(boundMatrixScale==0 || boundMatrixScale==matrixScale,
				"Automatic raw i0 requires the same matrix scale in every binding: "+binding);
			if(boundMatrixScale==0){
				return new FamilyBonusFormula(form,signal,lengthMode,a,b,x,y,z,scale,cap,outer,
					shortA,shortB,shortScale,shortOuter,
					matrixScale,longI0,shortI0,true,matrixScale,
					shortBoost,shortMultiplier,shortL1,shortL2,zeroFloor,shortRescue,shortRescueFloor,shortRescueHalfWidth,shortRescueShape);
			}
		}
		requireRawScoreI0(matrixScale,view,binding,explicitOverride);
		return this;
	}

	/** Raw alignment scores are emitted in the bound matrix's integer scale. */
	public void requireRawScoreI0(final int matrixScale,final View view,
			final String binding,final boolean explicitOverride){
		if(!usesRawAlignmentScore()){return;}
		require(matrixScale>0,"Bound matrix scale must be positive for "+binding);
		require(!automaticI0 || boundMatrixScale>0,
			"Automatic raw i0 must be bound before validation for "+binding);
		require(!automaticI0 || boundMatrixScale==matrixScale,
			"Automatic raw i0 requires the same matrix scale in every binding: "+binding);
		final double effectiveI0;
		if(requiresView()){
			if(view==null){throw new IllegalArgumentException("Raw per-view formula guard requires a LONG or SHORT binding for "+binding);}
			effectiveI0=(view==View.LONG ? longI0 : shortI0);
		}else{effectiveI0=i0;}
		final boolean matches=effectiveI0==matrixScale;
		if(!matches && !explicitOverride){
			throw new IllegalArgumentException("Raw alignment-score formula i0 must equal bound matrix scale for "+binding+
				": matrix scale="+matrixScale+" formula i0="+effectiveI0+
				"; set tailrawscorei0override=t only for an explicitly reviewed mismatch");
		}
	}

	public static void main(String[] args){
		try{
			final Builder builder=new Builder();
			for(String arg:args){
				final int split=arg.indexOf('=');
				require(split>0 && split<arg.length()-1,"Formula arguments must be flag=value");
				require(builder.parse(arg.substring(0,split),arg.substring(split+1)),"Unknown formula option: "+arg);
			}
			final FamilyBonusFormula formula=builder.build();
			require(formula!=null,"Formula validation requires a form");
			System.out.print(formula.recipe());
			System.out.println("FORMULA_PARAMETER_PASS");
		}catch(Throwable failure){failure.printStackTrace();System.exit(1);}
	}

	public float score(FamilyTailCascade.Assignment assignment){
		return score(assignment,null);
	}
	public float score(FamilyTailCascade.Assignment assignment,FamilyMatchInformation.View view){
		return score(assignment,view,-1);
	}
	/** Score one accepted assignment for a candidate ORF. candidateAaLength is the
	 * translated CDS length in amino acids, excluding a real terminal stop codon. */
	public float score(FamilyTailCascade.Assignment assignment,FamilyMatchInformation.View view,int candidateAaLength){
		final float base=baseScore(assignment, view, candidateAaLength);
		return assignment.assigned() ? adjustBonus(base, candidateAaLength, view, assignment.familyMedianLength) : base;
	}

	/** Original signed contribution, before optional flooring or positive-part boosting.
	 * Keeping this float boundary preserves the disabled caller's exact score and
	 * lets sign diagnostics observe the original penalty without evaluating it twice.
	 * @param assignment Borrowed measured assignment; an unassigned result contributes zero.
	 * @param view Winning family-set view, required only by a view-dependent base formula.
	 * @param candidateAaLength Full translated candidate length, used by candidate-length weighting.
	 * @return The finite original caller contribution, before any boost, zero floor or rescue.
	 */
	public float baseScore(final FamilyTailCascade.Assignment assignment, final View view, final int candidateAaLength){
		require(assignment!=null,"Formula scoring requires an assignment");
		if(!assignment.assigned()){return 0;}
		final double value;
		switch(form){
			case AXPLUSB:
				value=a*ratio(assignment)+b;
				break;
			case BLOSUM_RATIO:
				final double g=lengthMode.weight(view,candidateAaLength);
				value=mix(outer,shortOuter,g)*(Math.min(cap,mix(scale,shortScale,g)*ratio(assignment))+
					mix(a,shortA,g)+mix(b,shortB,g)*overlap(assignment));
				break;
			case SQRT_RATIO:
				value=Math.min(cap,scale*Math.sqrt(ratio(assignment,view)))+a+b*overlap(assignment);
				break;
			case X_Y_MIN_Z_RATIO:
				value=x+y*Math.min(z,ratio(assignment));
				break;
			default:
				throw new AssertionError("Unhandled bonus formula: "+form);
		}
		require(Double.isFinite(value) && value<=Float.MAX_VALUE && (form.signed || value>=0) &&
			(!form.signed || value>=-Float.MAX_VALUE),
			form.signed ? "Signed formula bonus must be finite and within the caller float range" :
			"Formula bonus must be finite, nonnegative and within the caller float range");
		return (float)value;
	}

	/** Apply the released positive-part length multiplier or the separate zero floor.
	 * The length is the full translated candidate, never an aligned span or DP overlap.
	 * Disabled boost returns the original float unless zero-floor mode is enabled.
	 * Enabled boost with multiplier one also returns it without arithmetic.
	 * @param base Finite original caller contribution, which may be negative.
	 * @param candidateAaLength Full amino-acid length; must be positive when boosting is enabled.
	 * @return Adjusted caller contribution; this overload rejects enabled SHORT rescue.
	 */
	public float adjustBonus(final float base, final int candidateAaLength){
		require(!shortRescueEnabled(), "SHORT rescue requires the winning view and actual family member median");
		require(Float.isFinite(base), "Bonus adjustment requires a finite original caller contribution");
		if(zeroFloor){return Math.max(base, 0f);}
		if(!shortBoost){return base;}
		require(candidateAaLength>0, "Enabled short boost requires the full positive candidate amino-acid length");
		if(shortMultiplier==1 || base<=0 || candidateAaLength>=shortL2){return base;}
		final double weight=candidateAaLength<=shortL1 ? 1 :
			(shortL2-candidateAaLength)/(double)(shortL2-shortL1);
		final double value=base+(shortMultiplier-1)*weight*base;
		require(Double.isFinite(value) && value<=Float.MAX_VALUE,
			"Positive-part boost exceeds the finite caller score range");
		return (float)value;
	}

	/** Add the selected SHORT-only rescue after the original float bonus boundary.
	 * The optional floor affects every matched SHORT base, including zero-weight ratios.
	 * LONG contributions preserve the original float by delegating to the boost/zero-floor route.
	 * Disabled rescue delegates to that same boost/zero-floor route.
	 * @param base Finite original caller contribution.
	 * @param candidateAaLength Full translated candidate length, not its aligned span.
	 * @param view Actual winning family set when rescue is enabled.
	 * @param memberMedian Prepared family-member median; flat rescue does not inspect it.
	 * @return The adjusted finite caller contribution after the original float rounding boundary.
	 */
	public float adjustBonus(final float base, final int candidateAaLength, final View view,
			final double memberMedian){
		if(!shortRescueEnabled()){return adjustBonus(base, candidateAaLength);}
		require(Float.isFinite(base), "SHORT rescue requires a finite original caller contribution");
		final double term=shortRescueTerm(view, candidateAaLength, memberMedian);
		if(view==View.LONG){return base;}
		final float adjustedBase=shortRescueFloor ? Math.max(base, 0f) : base;
		if(term==0){return adjustedBase;}
		final double value=adjustedBase+term;
		require(Double.isFinite(value) && value<=Float.MAX_VALUE && value>=-Float.MAX_VALUE,
			"SHORT rescue exceeds the finite caller score range");
		return (float)value;
	}

	/** Mathematical added term, before float rounding, for scoring and optional counters.
	 * Assignment.familyMedianLength is a prepared member statistic; no substitute
	 * denominator or absolute candidate-length cutoff is used. Flat rescue is
	 * independent of ratio and deliberately does not inspect length or median.
	 * @param view Winning family set; null is allowed only while rescue is disabled.
	 * @param candidateAaLength Positive full amino-acid length for a nonflat SHORT rescue.
	 * @param memberMedian Finite positive family-member median for a nonflat SHORT rescue.
	 * @return Added score before float rounding; zero when rescue is disabled or the view is not SHORT.
	 */
	public double shortRescueTerm(final View view, final int candidateAaLength, final double memberMedian){
		if(!shortRescueEnabled()){return 0;}
		require(view!=null, "SHORT rescue requires the actual winning family view");
		if(view!=View.SHORT){return 0;}
		if(shortRescueShape==RescueShape.FLAT){return shortRescue;}
		require(candidateAaLength>0 && Double.isFinite(memberMedian) && memberMedian>0,
			"SHORT rescue requires positive candidate length and a finite positive family member median");
		final double ratio=candidateAaLength/memberMedian;
		if(shortRescueShape==RescueShape.LOG_QUADRATIC || shortRescueShape==RescueShape.TILTED_TRIANGLE){
			return fittedShortRescue(ratio);
		}
		final double weight;
		if(shortRescueShape==RescueShape.TRAPEZOID){
			// Fixed released breakpoints: zero outside .3..1.7, flat across .7..1.3.
			if(ratio<=0.3 || ratio>=1.7){return 0;}
			if(ratio>=0.7 && ratio<=1.3){return shortRescue;}
			weight=ratio<0.7 ? (ratio-0.3)/0.4 : (1.7-ratio)/0.4;
		}else if(shortRescueHalfWidth==0.5){
			// Preserve the qualified original arithmetic, including its double rounding.
			if(ratio<=0.5 || ratio>=1.5){return 0;}
			weight=ratio<1 ? 2*ratio-1 : 3-2*ratio;
		}else{
			// Widths below an ulp can round both endpoints to one; the peak remains exact.
			if(ratio==1){return shortRescue;}
			if(ratio<=shortRescueLower || ratio>=shortRescueUpper){return 0;}
			// Subtract the nearby endpoint, not one: 1-abs(r-1)/width can round
			// an immediately interior ratio to zero at the new .1 lower endpoint.
			weight=ratio<1 ? (ratio-shortRescueLower)/shortRescueHalfWidth :
				(shortRescueUpper-ratio)/shortRescueHalfWidth;
		}
		assert(weight>0 && weight<=1) : "Interior rescue slopes between their guarded endpoints must stay in (0,1]";
		return shortRescue*weight;
	}

	/** Evaluate the joint conditional-start fit's ratio component at an empirical amplitude.
	 * These are model-guided caller experiments, not probabilities or native-score conversions.
	 * The compact variant retains the original .5..1.5 support; neither splices at100 aa.
	 * @param ratio Positive full-candidate length divided by the prepared member median.
	 * @return Shape weight multiplied by the configured absolute-score rescue amplitude.
	 */
	private double fittedShortRescue(final double ratio){
		final double weight;
		if(shortRescueShape==RescueShape.LOG_QUADRATIC){
			final double centered=Math.log(ratio)-FITTED_RATIO_LINEAR/(2*FITTED_RATIO_CURVATURE);
			weight=Math.exp(-FITTED_RATIO_CURVATURE*centered*centered);
		}else{
			assert(shortRescueShape==RescueShape.TILTED_TRIANGLE) :
				"Only the two joint-fit shapes may enter fittedShortRescue; shape="+shortRescueShape;
			if(ratio<=0.5 || ratio>=1.5){return 0;}
			final double q=Math.log(ratio), triangle=ratio<1 ? 2*ratio-1 : 3-2*ratio;
			weight=triangle*Math.exp(FITTED_RATIO_LINEAR*q-FITTED_RATIO_CURVATURE*q*q);
		}
		assert(Double.isFinite(weight) && weight>=0 && weight<=1) :
			"The normalized log-quadratic and fixed fitted triangle are bounded by the empirical amplitude; ratio="+
			ratio+" weight="+weight;
		return shortRescue*weight;
	}

	private double ratio(FamilyTailCascade.Assignment assignment){
		final double value=signal(assignment)/i0;
		require(Double.isFinite(value) && value>=0,"Formula signal divided by i0 must be finite and nonnegative");
		return value;
	}
	private double ratio(FamilyTailCascade.Assignment assignment,FamilyMatchInformation.View view){
		final double value=signal(assignment)/viewI0(view);
		require(Double.isFinite(value) && value>=0,"Formula signal divided by view i0 must be finite and nonnegative");
		return value;
	}

	private double signal(FamilyTailCascade.Assignment assignment){
		switch(signal){
			case BLOSUM_RAW:
				require(assignment.rawScore>0,"Raw-BLOSUM scoring requires a positive accepted alignment score");
				return assignment.rawScore;
			case EXACT_INFORMATION:
				require(assignment.informationMeasured,"Exact-information scoring requires measured information evidence");
				return assignment.informationRatio;
			case ALIGNMENT_BLOSUM:
				require(assignment.rawScore>0 && assignment.denominatorSelf>0,
					"Alignment-BLOSUM scoring requires a positive accepted alignment score and self score");
				return assignment.rawScore/(double)assignment.denominatorSelf;
			default:
				throw new AssertionError("Unhandled bonus signal: "+signal);
		}
	}
	private double viewI0(FamilyMatchInformation.View view){
		if(!requiresView()){return i0;}
		require(view!=null,"Per-view sqrt scoring requires an explicit LONG or SHORT family-set view");
		return view==FamilyMatchInformation.View.LONG ? longI0 : shortI0;
	}
	private double overlap(FamilyTailCascade.Assignment assignment){
		if(b==0 && shortB==0){return 0;}
		require(assignment.querySpan>0,"Overlap bonus requires a measured aligned query span");
		return assignment.querySpan;
	}
	private static double mix(double longValue,double shortValue,double shortWeight){
		return longValue+(shortValue-longValue)*shortWeight;
	}

	public ByteBuilder recipe(){
		final ByteBuilder out=new ByteBuilder("form\t").append(form.label).nl();
		out.append("signal\t").append(signal.label).nl();
		if(form==Form.AXPLUSB){
			out.append("i0\t").append(Double.toString(i0)).nl();
			out.append("a\t").append(Double.toString(a)).nl().append("b\t").append(Double.toString(b)).nl();
		}else if(form==Form.BLOSUM_RATIO){
			out.append("i0\t").append(Double.toString(i0)).nl();
			out.append("scale\t").append(Double.toString(scale)).nl().append("cap\t").append(Double.toString(cap)).nl()
				.append("a\t").append(Double.toString(a)).nl().append("b\t").append(Double.toString(b)).nl();
			if(outer!=1){out.append("outer\t").append(Double.toString(outer)).nl();}
			if(lengthMode!=LengthMode.OFF){
				out.append("formulalengthmode\t").append(lengthMode.label).nl()
					.append("shortscale\t").append(Double.toString(shortScale)).nl()
					.append("shorta\t").append(Double.toString(shortA)).nl()
					.append("shortb\t").append(Double.toString(shortB)).nl()
					.append("shortouter\t").append(Double.toString(shortOuter)).nl();
			}
		}else if(form==Form.SQRT_RATIO){
			if(requiresView()){
				out.append("longi0\t").append(Double.toString(longI0)).nl()
					.append("shorti0\t").append(Double.toString(shortI0)).nl();
			}else{out.append("i0\t").append(Double.toString(i0)).nl();}
			out.append("scale\t").append(Double.toString(scale)).nl().append("cap\t").append(Double.toString(cap)).nl()
				.append("a\t").append(Double.toString(a)).nl().append("b\t").append(Double.toString(b)).nl();
		}else if(form==Form.X_Y_MIN_Z_RATIO){
			out.append("i0\t").append(Double.toString(i0)).nl();
			out.append("x\t").append(Double.toString(x)).nl().append("y\t").append(Double.toString(y)).nl()
				.append("z\t").append(Double.toString(z)).nl();
		}else{throw new AssertionError("Unhandled bonus formula: "+form);}
		if(shortBoost){
			out.append("tailshortboost\ttrue\ntailshortboostmultiplier\t").appendSlow(shortMultiplier).nl()
				.append("tailshortboostl1\t").append(shortL1).nl()
				.append("tailshortboostl2\t").append(shortL2).nl();
		}
		if(zeroFloor){out.append("tailbonuszerofloor\ttrue\n");}
		if(shortRescueEnabled()){
			out.append("tailshortrescue\t").append(Double.toString(shortRescue)).nl()
				.append("tailshortrescuefloor\t").append(shortRescueFloor).nl();
			if(shortRescueShape!=RescueShape.TRIANGLE){
				out.append("tailshortrescueshape\t").append(shortRescueShape.label).nl();
			}
			if(shortRescueShape==RescueShape.TRAPEZOID){
				out.append("tailshortrescuebreakpoints\t0.3,0.7,1.3,1.7\n");
			}
			if(shortRescueShape==RescueShape.LOG_QUADRATIC || shortRescueShape==RescueShape.TILTED_TRIANGLE){
				out.append("tailshortrescuefit\tjoint_conditional_start_20261207\n")
					.append("tailshortrescueloglinear\t").append(Double.toString(FITTED_RATIO_LINEAR)).nl()
					.append("tailshortrescuelogcurvature\t").append(Double.toString(FITTED_RATIO_CURVATURE)).nl();
			}
			if(shortRescueShape==RescueShape.TRIANGLE && shortRescueHalfWidth!=0.5){
				out.append("tailshortrescuehalfwidth\t").append(Double.toString(shortRescueHalfWidth)).nl();
			}
		}
		return out;
	}

	public static final class Builder{
		public boolean parse(String key,String value){
			if(key==null){throw new IllegalArgumentException("Formula option key is required");}
			key=key.toLowerCase(Locale.ROOT);
			if(key.startsWith("tail")){key=key.substring(4);}
			if(!isKey(key)){return false;}
			require(value!=null && !value.isEmpty(),"Formula option "+key+" requires an explicit value");
			require(seen.add(key),"Duplicate formula option: "+key);
			if(key.equals("form")){form=Form.parse(value);}
			else if(key.equals("signal")){signal=Signal.parse(value);}
			else if(key.equals("a")){a=finite(value,key);}
			else if(key.equals("b")){b=finite(value,key);}
			else if(key.equals("x")){x=nonnegative(value,key);}
			else if(key.equals("y")){y=nonnegative(value,key);}
			else if(key.equals("z")){z=positive(value,key);}
			else if(key.equals("scale")){scale=nonnegative(value,key);}
			else if(key.equals("cap")){cap=positive(value,key);}
			else if(key.equals("outer")){outer=positive(value,key);}
			else if(key.equals("shorta")){shortA=finite(value,key);}
			else if(key.equals("shortb")){shortB=finite(value,key);}
			else if(key.equals("shortscale")){shortScale=nonnegative(value,key);}
			else if(key.equals("shortouter")){shortOuter=positive(value,key);}
			else if(key.equals("formulalengthmode")){lengthMode=LengthMode.parse(value);}
			else if(key.equals("i0")){i0=positive(value,key);}
			else if(key.equals("longi0")){longI0=positive(value,key);}
			else if(key.equals("shorti0")){shortI0=positive(value,key);}
			else if(key.equals("shortboost")){shortBoost=Parse.parseBoolean(value);}
			else if(key.equals("shortboostmultiplier")){shortMultiplier=positive(value,key);}
			else if(key.equals("shortboostl1")){shortL1=Integer.parseInt(value);}
			else if(key.equals("shortboostl2")){shortL2=Integer.parseInt(value);}
			else if(key.equals("bonuszerofloor")){zeroFloor=Parse.parseBoolean(value);}
			else if(key.equals("shortrescue")){shortRescue=nonnegative(value,key);}
			else if(key.equals("shortrescuefloor")){shortRescueFloor=Parse.parseBoolean(value);}
			else if(key.equals("shortrescuehalfwidth")){shortRescueHalfWidth=positive(value,key);}
			else if(key.equals("shortrescueshape")){shortRescueShape=RescueShape.parse(value);}
			else{throw new AssertionError("Unhandled formula option: "+key);}
			return true;
		}
		public FamilyBonusFormula build(){
			if(seen.isEmpty()){return null;}
			require(form!=null,"Formula constants require a form");
			if(signal==null){signal=Signal.BLOSUM_RAW;}
			if(!seen.contains("i0")){i0=1;}
			if(form==Form.AXPLUSB){
				only("form","signal","a","b","i0");
				require(seen.contains("a") && seen.contains("b"),"AXplusB requires a and b");
				require(a>=0 && b>=0,"AXplusB requires nonnegative a and b");
			}else if(form==Form.BLOSUM_RATIO){
				only("form","signal","scale","cap","outer","shortscale","shortouter",
					"i0","a","b","shorta","shortb","formulalengthmode",
					"shortboost","shortboostmultiplier","shortboostl1","shortboostl2","bonuszerofloor",
					"shortrescue","shortrescuefloor","shortrescuehalfwidth","shortrescueshape");
				require(seen.contains("scale") && seen.contains("cap"),"BLOSUMratio requires scale and cap");
				if(lengthMode==null){lengthMode=LengthMode.OFF;}
				final boolean shortEndpoint=seen.contains("shortscale") || seen.contains("shortouter") ||
					seen.contains("shorta") || seen.contains("shortb");
				if(lengthMode==LengthMode.OFF){
					require(!shortEndpoint,"Short formula endpoint requires tailformulalengthmode");
				}else{
					require(seen.contains("shortscale") && seen.contains("shortouter") &&
							seen.contains("shorta") && seen.contains("shortb"),
						"Length-mode BLOSUMratio requires shortscale, shortouter, shorta and shortb");
				}
			}else if(form==Form.SQRT_RATIO){
				only("form","signal","scale","cap","i0","longi0","shorti0","a","b");
				final boolean longSet=seen.contains("longi0"), shortSet=seen.contains("shorti0");
				require(!(seen.contains("i0") && (longSet || shortSet)) &&
					(signal==Signal.BLOSUM_RAW || seen.contains("i0") || longSet || shortSet),
					"sqrtRatio requires either i0 or longi0+shorti0");
				require(longSet==shortSet,"sqrtRatio per-view scoring requires both longi0 and shorti0");
				if(!seen.contains("scale")){scale=400;}
				if(!seen.contains("cap")){cap=400;}
			}else if(form==Form.X_Y_MIN_Z_RATIO){
				only("form","signal","x","y","z","i0");
				require(seen.contains("x") && seen.contains("y") && seen.contains("z"),
					"X+Y*min(Z,ratio) requires x, y and z");
			}else{throw new AssertionError("Unhandled bonus formula: "+form);}
			final boolean automatic=signal==Signal.BLOSUM_RAW && !seen.contains("i0") && !seen.contains("longi0");
			if(lengthMode==null){lengthMode=LengthMode.OFF;}
			require(!shortBoost || !zeroFloor,"Short boost and zero-floor-only are separate experimental treatments");
			require(!shortRescueFloor || shortRescue>0,
				"SHORT rescue floor requires a positive tailshortrescue amplitude");
			require(shortRescueHalfWidth<=1,
				"SHORT rescue halfwidth must be at most one so the lower ratio endpoint is nonnegative");
			require(shortRescueShape==RescueShape.TRIANGLE || !seen.contains("shortrescuehalfwidth"),
				"An explicit SHORT rescue halfwidth applies only to the triangle shape");
			require(shortRescue==0 || !(shortBoost || zeroFloor),
				"SHORT rescue cannot combine with the previous boost or global zero-floor treatments");
			final boolean boostParameters=seen.contains("shortboostmultiplier") ||
				seen.contains("shortboostl1") || seen.contains("shortboostl2");
			require(!boostParameters || seen.contains("shortboost"),
				"Short boost parameters require an explicit tailshortboost setting");
			if(shortBoost || boostParameters){
				require(seen.contains("shortboostmultiplier") && seen.contains("shortboostl1") &&
					seen.contains("shortboostl2") && shortMultiplier>=1 && shortL1>0 && shortL1<shortL2,
					"Short boost requires finite multiplier>=1 and positive integer L1<L2");
			}
			require(!(shortBoost || zeroFloor || shortRescue>0) || form==Form.BLOSUM_RATIO && lengthMode==LengthMode.VIEW_STEP,
				"Experimental bonus adjustments require the existing BLOSUMratio familyset_view_step formula");
			return new FamilyBonusFormula(form,signal,lengthMode,a,b,x,y,z,scale,cap,outer,
				shortA,shortB,shortScale,shortOuter,i0,longI0,shortI0,automatic,0,
				shortBoost,shortMultiplier,shortL1,shortL2,zeroFloor,shortRescue,shortRescueFloor,shortRescueHalfWidth,shortRescueShape);
		}
		private void only(String... allowed){
			for(String key:seen){
				boolean ok=false;for(String a:allowed){ok|=key.equals(a);}
				require(ok,"Formula option "+key+" does not apply to "+form.label);
			}
		}
		private final HashSet<String> seen=new HashSet<String>();
		private Form form;
		private Signal signal;
		private double a,b,x,y,z,scale,cap,outer=1,shortA,shortB,shortScale,shortOuter,i0,longI0,shortI0;
		private LengthMode lengthMode;
		private boolean shortBoost,zeroFloor,shortRescueFloor;
		private double shortRescue;
		private double shortRescueHalfWidth=0.5;
		private RescueShape shortRescueShape=RescueShape.TRIANGLE;
		private double shortMultiplier=1;
		private int shortL1,shortL2;
	}

	/** Experimental alternatives have fixed semantics; only the original triangle has a width option. */
	private enum RescueShape{
		TRIANGLE("triangle"), FLAT("flat"), TRAPEZOID("trapezoid"),
		LOG_QUADRATIC("log_quadratic"), TILTED_TRIANGLE("tilted_triangle");
		/** Retain the external recipe spelling for parsing and provenance output. */
		RescueShape(final String label_){label=label_;}
		/** Reject unknown spellings instead of silently falling back to the original shape. */
		static RescueShape parse(final String value){
			for(final RescueShape shape:values()){
				if(shape.label.equalsIgnoreCase(value)){return shape;}
			}
			throw new IllegalArgumentException("Unknown SHORT rescue shape: "+value);
		}
		/** Case-insensitive input name and exact spelling written to recipe output. */
		final String label;
	}

	private enum Form{
		AXPLUSB("AXplusB",false), BLOSUM_RATIO("BLOSUMratio",true), SQRT_RATIO("sqrtRatio",true),
		X_Y_MIN_Z_RATIO("X+Y*min(Z,ratio)",false);
		Form(String label_,boolean signed_){label=label_;signed=signed_;}
		static Form parse(String value){
			if("AXplusB".equalsIgnoreCase(value)){return AXPLUSB;}
			if("BLOSUMratio".equalsIgnoreCase(value)){return BLOSUM_RATIO;}
			if("sqrtRatio".equalsIgnoreCase(value)){return SQRT_RATIO;}
			if("cappedRatio".equalsIgnoreCase(value) || "X+Y*min(Z,ratio)".equalsIgnoreCase(value)){
				return X_Y_MIN_Z_RATIO;
			}
			throw new IllegalArgumentException("Unknown bonus formula: "+value);
		}
		final String label;
		final boolean signed;
	}

	private enum LengthMode{
		OFF("off"), VIEW_STEP("familyset_view_step"),
		ORF_STEP("candidate_orf_step"), ORF_RAMP("candidate_orf_ramp");
		LengthMode(String label_){label=label_;}
		/** Short endpoint is {@code length<=99} amino acids; long endpoint is {@code length>=100}
		 * for ORF_STEP, and {@code length>=150} for ORF_RAMP. */
		double weight(View view,int candidateAaLength){
			switch(this){
				case OFF:
					return 0;
				case VIEW_STEP:
					require(view!=null,"Formula view-step length mode requires a SHORT or LONG binding");
					return view==View.SHORT ? 1 : 0;
				case ORF_STEP:
					require(candidateAaLength>0,"Formula ORF-step length mode requires a positive candidate amino-acid length");
					return candidateAaLength<=99 ? 1 : 0;
				case ORF_RAMP:
					require(candidateAaLength>0,"Formula ORF-ramp length mode requires a positive candidate amino-acid length");
					return candidateAaLength<=99 ? 1 : candidateAaLength>=150 ? 0 : (150-candidateAaLength)/51.0;
				default:
					throw new AssertionError("Unhandled formula length mode: "+this);
			}
		}
		static LengthMode parse(String value){
			if(value==null){throw new IllegalArgumentException("Formula length mode requires a value");}
			if(value.equalsIgnoreCase("off") || value.equalsIgnoreCase("none")){return OFF;}
			if(value.equalsIgnoreCase("viewstep") || value.equalsIgnoreCase("view_step") ||
					value.equalsIgnoreCase("familyset_view_step")){
				return VIEW_STEP;
			}
			if(value.equalsIgnoreCase("orfstep") || value.equalsIgnoreCase("orf_step") ||
					value.equalsIgnoreCase("candidate_orf_step")){
				return ORF_STEP;
			}
			if(value.equalsIgnoreCase("orframp") || value.equalsIgnoreCase("orf_ramp") ||
					value.equalsIgnoreCase("candidate_orf_ramp")){
				return ORF_RAMP;
			}
			throw new IllegalArgumentException("Unknown formula length mode: "+value);
		}
		final String label;
	}

	private enum Signal{
		BLOSUM_RAW("blosum_raw",false),
		EXACT_INFORMATION("exact_information",true),
		ALIGNMENT_BLOSUM("alignment_blosum",false);
		Signal(String label_,boolean information_){label=label_;information=information_;}
		static Signal parse(String value){
			if(BLOSUM_RAW.label.equalsIgnoreCase(value)){return BLOSUM_RAW;}
			if(EXACT_INFORMATION.label.equalsIgnoreCase(value)){return EXACT_INFORMATION;}
			if(ALIGNMENT_BLOSUM.label.equalsIgnoreCase(value)){return ALIGNMENT_BLOSUM;}
			throw new IllegalArgumentException("Unknown bonus signal: "+value);
		}
		final String label;
		final boolean information;
	}

	private static boolean isKey(String key){
		return key.equals("form") || key.equals("signal") || key.equals("a") || key.equals("b") ||
			key.equals("x") || key.equals("y") || key.equals("z") || key.equals("scale") ||
			key.equals("cap") || key.equals("outer") || key.equals("i0") ||
			key.equals("longi0") || key.equals("shorti0") || key.equals("shorta") ||
			key.equals("shortb") || key.equals("shortscale") || key.equals("shortouter") ||
			key.equals("formulalengthmode") || key.equals("shortboost") ||
			key.equals("shortboostmultiplier") || key.equals("shortboostl1") ||
			key.equals("shortboostl2") || key.equals("bonuszerofloor") ||
			key.equals("shortrescue") || key.equals("shortrescuefloor") || key.equals("shortrescuehalfwidth") ||
			key.equals("shortrescueshape");
	}
	private static double finite(String text,String name){
		final double value=Double.parseDouble(text);
		require(Double.isFinite(value),name+" must be finite");
		return value;
	}
	private static double nonnegative(String text,String name){
		final double value=Double.parseDouble(text);
		require(Double.isFinite(value) && value>=0,name+" must be finite and nonnegative");
		return value;
	}
	private static double positive(String text,String name){
		final double value=Double.parseDouble(text);
		require(Double.isFinite(value) && value>0,name+" must be finite and positive");
		return value;
	}
	private static void require(boolean condition,String message){if(!condition){throw new IllegalArgumentException(message);}}

	private final Form form;
	private final Signal signal;
	private final LengthMode lengthMode;
	private final double a,b,x,y,z,scale,cap,outer,i0,longI0,shortI0;
	private final double shortA,shortB,shortScale,shortOuter;
	private final boolean automaticI0;
	private final int boundMatrixScale;
	/** Positive-part boost, global zero floor and rescue-specific SHORT floor, respectively. */
	private final boolean shortBoost, zeroFloor, shortRescueFloor;
	/** Absolute caller-score rescue amplitude; zero disables the rescue route. */
	private final double shortRescue;
	/** Triangle support half-width around ratio one, in (0,1]. */
	private final double shortRescueHalfWidth;
	/** Precomputed decimal recipe endpoints, each converted once to double. */
	private final double shortRescueLower, shortRescueUpper;
	/** Fixed shape policy; nontriangle shapes reject an explicit width option. */
	private final RescueShape shortRescueShape;
	/** Multiplier on the positive part of the base bonus for the shortest candidates. */
	private final double shortMultiplier;
	/** Full-candidate amino-acid endpoints: complete boost through L1, none at or beyond L2. */
	private final int shortL1, shortL2;

	// Joint conditional-start ratio coefficients; see Q285_BONUS_STATISTICAL_DESIGN_20261206.md.
	// Positive curvature here is the magnitude of the fitted negative quadratic coefficient.
	private static final double FITTED_RATIO_LINEAR=0.38612717991467294;
	private static final double FITTED_RATIO_CURVATURE=1.397218721418569;
}
