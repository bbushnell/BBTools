package prot;

/** Immutable score-table and token-unit policy shared by runtime metrics and construction gates.
 * Alignment mode and span/paired floors are deliberately held by their callers so
 * relaxed construction gates can reuse exactly the same score identity.
 * @author Ayaka
 */
public final class FamilyAlignmentScoring{

	private FamilyAlignmentScoring(Kind kind_,ProteinSubstitutionMatrix residueMatrix_,
			DimerSubstitutionMatrix dimerMatrix_,int gap_,IdentityUnit identityUnit_,
			SpanUnit spanUnit_,AmbiguityPolicy ambiguityPolicy_){
		kind=kind_;residueMatrix=residueMatrix_;dimerMatrix=dimerMatrix_;gap=gap_;
		identityUnit=identityUnit_;spanUnit=spanUnit_;ambiguityPolicy=ambiguityPolicy_;
	}

	/** Legacy residue scoring keeps the selected residue matrix's own gap and X policy. */
	public static FamilyAlignmentScoring residue(ProteinSubstitutionMatrix matrix){
		require(matrix!=null,"Residue alignment scoring requires a substitution matrix");
		return new FamilyAlignmentScoring(Kind.RESIDUE20,matrix,null,matrix.linearGap,
			IdentityUnit.RESIDUE_EXACT,SpanUnit.RESIDUE_ALIGNED_COLUMNS,
			AmbiguityPolicy.RESIDUE_X_ALLOWED);
	}

	/** Production identity uses the symbols actually scored by the alignment matrix.
	 * Reduced matrices compare reduced dimer symbols, and full-alphabet matrices
	 * compare original dimer symbols. */
	public static IdentityUnit alignmentIdentity(DimerSubstitutionMatrix matrix){
		require(matrix!=null,"Alignment identity requires a dimer matrix and its symbol mapping");
		return matrix.reduced() ? IdentityUnit.REDUCED_DIMER_EXACT : IdentityUnit.ORIGINAL_DIMER_EXACT;
	}

	/** Historical descriptors remain decodable, but their fitted gates cannot be reinterpreted for new execution. */
	public void requireAlignmentIdentity(){
		require(kind!=Kind.PODSUM || identityUnit==alignmentIdentity(dimerMatrix),
			"PODSUM identity must match the alignment alphabet; historical identity bindings require new calibration, not relabeling fitted gates");
	}

	/** PODSUM scoring in the alignment alphabet; gap, span and ambiguity remain explicit. */
	public static FamilyAlignmentScoring podsum(DimerSubstitutionMatrix matrix,int gap,
			SpanUnit spanUnit,AmbiguityPolicy ambiguityPolicy){
		return podsum(matrix,gap,alignmentIdentity(matrix),spanUnit,ambiguityPolicy);
	}

	/** Explicit identity remains available for historical bindings and policy-comparison fixtures. */
	public static FamilyAlignmentScoring podsum(DimerSubstitutionMatrix matrix,int gap,
			IdentityUnit identityUnit,SpanUnit spanUnit,AmbiguityPolicy ambiguityPolicy){
		require(matrix!=null,"PODSUM alignment scoring requires a dimer matrix");
		require(gap>0,"PODSUM alignment scoring requires an explicit positive gap");
		require(identityUnit!=null && identityUnit!=IdentityUnit.RESIDUE_EXACT,
			"PODSUM alignment identity must declare a token identity unit");
		require(spanUnit!=null && spanUnit!=SpanUnit.RESIDUE_ALIGNED_COLUMNS,
			"PODSUM alignment spans must declare a token-to-residue projection");
		require(ambiguityPolicy!=null && ambiguityPolicy!=AmbiguityPolicy.RESIDUE_X_ALLOWED,
			"PODSUM alignment must not inherit the residue X policy");
		return new FamilyAlignmentScoring(Kind.PODSUM,null,matrix,gap,identityUnit,spanUnit,ambiguityPolicy);
	}

	/** Parses an exact package-scale binding; callers must not invoke this per candidate.
	 * Restores the serialized scoring policy when loading a package. PODSUM bindings
	 * store the gap cost, identity unit, span unit and ambiguity policy before the
	 * matrix binding. The matrix parser consumes the entire remaining suffix. */
	public static FamilyAlignmentScoring parseBinding(String binding){
		require(binding!=null,"Family alignment scoring binding is required");
		if(binding.startsWith(RESIDUE_PREFIX)){
			return residue(ProteinSubstitutionMatrix.parseBinding(binding.substring(RESIDUE_PREFIX.length())));
		}
		require(binding.startsWith(PODSUM_PREFIX),"Unknown family alignment scoring binding");
		int a=PODSUM_PREFIX.length(), b=binding.indexOf(':',a);
		require(b>a,"PODSUM scoring binding is missing its gap");
		final int gap=parsePositiveInt(binding,a,b,"PODSUM gap");
		a=b+1;b=binding.indexOf(':',a);require(b>a,"PODSUM scoring binding is missing its identity unit");
		final IdentityUnit identity=IdentityUnit.parse(binding.substring(a,b));
		a=b+1;b=binding.indexOf(':',a);require(b>a,"PODSUM scoring binding is missing its span unit");
		final SpanUnit span=SpanUnit.parse(binding.substring(a,b));
		a=b+1;b=binding.indexOf(':',a);require(b>a,"PODSUM scoring binding is missing its ambiguity policy");
		final AmbiguityPolicy ambiguity=AmbiguityPolicy.parse(binding.substring(a,b));
		return podsum(DimerSubstitutionMatrix.parseBinding(binding.substring(b+1)),gap,identity,span,ambiguity);
	}

	/** Full policy equality without string construction on the common object-identity path. */
	public boolean same(FamilyAlignmentScoring other){
		if(this==other){return true;}
		if(other==null || kind!=other.kind || gap!=other.gap || identityUnit!=other.identityUnit ||
				spanUnit!=other.spanUnit || ambiguityPolicy!=other.ambiguityPolicy){return false;}
		return kind==Kind.RESIDUE20 ? residueMatrix.same(other.residueMatrix) : dimerMatrix.same(other.dimerMatrix);
	}

	/** Portable package-scale policy identity.
	 * Returns the serialized policy accepted by {@link #parseBinding(String)}.
	 * The serialized binding is computed lazily and cached. */
	public String binding(){
		String value=binding;
		if(value==null){
			value=kind==Kind.RESIDUE20 ? RESIDUE_PREFIX+residueMatrix.binding() :
				PODSUM_PREFIX+gap+':'+identityUnit.label+':'+spanUnit.label+':'+
				ambiguityPolicy.label+':'+dimerMatrix.binding();
			binding=value;
		}
		return value;
	}

	private static int parsePositiveInt(String text,int start,int end,String label){
		long value=0;
		for(int i=start;i<end;i++){
			final int digit=text.charAt(i)-'0';
			require(digit>=0 && digit<=9 && value<=(Integer.MAX_VALUE-digit)/10,
				label+" must be a positive decimal int");
			value=value*10+digit;
		}
		require(value>0,label+" must be positive");
		return (int)value;
	}

	private static void require(boolean ok,String message){if(!ok){throw new IllegalArgumentException(message);}}

	public static final String VERSION="family_alignment_scoring_v1";
	private static final String RESIDUE_PREFIX=VERSION+":residue20:";
	private static final String PODSUM_PREFIX=VERSION+":podsum:";

	public final Kind kind;
	/** Nonnull exactly for RESIDUE20. */
	public final ProteinSubstitutionMatrix residueMatrix;
	/** Nonnull exactly for PODSUM. */
	public final DimerSubstitutionMatrix dimerMatrix;
	public final int gap;
	public final IdentityUnit identityUnit;
	public final SpanUnit spanUnit;
	public final AmbiguityPolicy ambiguityPolicy;
	private volatile String binding;

	public enum Kind{RESIDUE20,PODSUM}
	public enum IdentityUnit{
		RESIDUE_EXACT("residue_exact"),
		ORIGINAL_DIMER_EXACT("original_dimer_exact"),
		REDUCED_DIMER_EXACT("reduced_dimer_exact");
		IdentityUnit(String label_){label=label_;}
		static IdentityUnit parse(String label){
			for(IdentityUnit value:values()){if(value.label.equals(label)){return value;}}
			throw new IllegalArgumentException("Unknown family alignment identity unit: "+label);
		}
		public final String label;
	}
	public enum SpanUnit{
		RESIDUE_ALIGNED_COLUMNS("residue_aligned_columns"),
		RESIDUE_BOUNDING_INTERVAL("residue_bounding_interval");
		SpanUnit(String label_){label=label_;}
		static SpanUnit parse(String label){
			for(SpanUnit value:values()){if(value.label.equals(label)){return value;}}
			throw new IllegalArgumentException("Unknown family alignment span unit: "+label);
		}
		public final String label;
	}
	public enum AmbiguityPolicy{
		RESIDUE_X_ALLOWED("residue_x_allowed"),
		FAIL_INVALID_SYMBOL("fail_invalid_symbol");
		AmbiguityPolicy(String label_){label=label_;}
		static AmbiguityPolicy parse(String label){
			for(AmbiguityPolicy value:values()){if(value.label.equals(label)){return value;}}
			throw new IllegalArgumentException("Unknown family alignment ambiguity policy: "+label);
		}
		public final String label;
	}
}
