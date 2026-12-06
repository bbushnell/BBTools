package prok;

/** Query admission through an existing ranking index, or the diagnostic pair.
 * Membership is compressed bin/key posting presence, not exact raw-word identity.
 * No bitset, duplicate postings or profile changes. Empty key zero is not a word.
 * @author Brian, Ganyu
 */
public final class NcrnaDdlReferenceKeys{

	public NcrnaDdlReferenceKeys(final NcrnaDdlProfileResource.ConsensusPair pair_){
		this(null, pair_);
	}

	/** One family/member consults only its own existing ranking index. */
	public static NcrnaDdlReferenceKeys forResource(final NcrnaDdlProfileResource resource){
		return new NcrnaDdlReferenceKeys(resource, null);
	}

	private NcrnaDdlReferenceKeys(final NcrnaDdlProfileResource resource_,
			final NcrnaDdlProfileResource.ConsensusPair pair_){
		if((resource_==null)==(pair_==null)){
			throw new IllegalArgumentException("Reference-key admission needs exactly one ranking resource or one diagnostic pair");
		}
		if(pair_!=null && (!pair_.memberOnly.orderOnly() || !pair_.replacement.orderOnly()
			|| !pair_.memberOnly.sameOrderingQuery(pair_.replacement)
			|| pair_.memberOnly.models()!=pair_.replacement.models())){
			throw new IllegalArgumentException("Reference-key admission requires one validated member/consensus-replacement pair");
		}
		final NcrnaDdlProfileResource bound=resource_==null ? pair_.memberOnly : resource_;
		if(bound.scheme()==null || bound.split()==null){
			throw new IllegalArgumentException("Reference-key admission requires explicit query word and bin-partition geometry");
		}
		pair=pair_;
		resource=resource_;
		bins=bound.buckets();
		seed=bound.seed();
		scheme=bound.scheme();
		split=bound.split();
	}

	/** Existing posting presence is checked before query-bin maximum reduction. */
	public boolean contains(final int bin, final int key){
		return pair==null ? resource.containsReferenceKey(bin, key) : pair.containsReferenceKey(bin, key);
	}
	/** Exact object binding prevents reusing a posting lookup from another reference axis. */
	public boolean matches(final NcrnaDdlProfileResource.ConsensusPair other){return pair!=null && pair==other;}
	public boolean matchesResource(final NcrnaDdlProfileResource other){return resource!=null && resource==other;}
	/** No additional array payload; the small wrapper still has ordinary object overhead. */
	public long payloadBytes(){return 0;}

	public final int bins;
	public final long seed;
	public final NcrnaDdlScheme scheme;
	public final NcrnaDdlSplit split;
	private final NcrnaDdlProfileResource.ConsensusPair pair;
	private final NcrnaDdlProfileResource resource;
}
