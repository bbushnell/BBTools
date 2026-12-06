package prok;

import java.util.ArrayList;

import parse.Parse;

/** Cold, explicit per-family consensus sketch settings. No resources are opened.
 * Resource loading, caller policy and the shared discovery seed index are retained;
 * the selected DDL replaces the native model-shortlist index.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaConsensusDdlSelection{

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/** Adds family:bins:hits[:scheme[:split[:hashmask[:queryfilter[:topfrac]]]]]. */
	public void add(final String value){
		require(value!=null && !value.isEmpty(), "Consensus selection requires family:bins:hits records");
		for(final String record:value.split(",", -1)){
			final String[] fields=record.split(":", -1);
			require(fields.length>=3 && fields.length<=8 && !fields[0].isEmpty() && !fields[1].isEmpty() && !fields[2].isEmpty(),
				"Use family:bins:hits[:scheme[:split[:hashmask[:queryfilter[:topfrac]]]]] per selected consensus mapper: "+record);
			final String family=supportedFamily(fields[0]);
			final NcrnaFamilyRegistry.Entry entry=NcrnaFamilyRegistry.get(family);
			final NcrnaDdlScheme scheme=fields.length>=4 ? NcrnaDdlScheme.parse(fields[3]) : entry.ddlScheme;
			final NcrnaDdlSplit allocation=fields.length>=5 ? NcrnaDdlSplit.parse(fields[4]) : NcrnaDdlSplit.QUARTER_SHORT;
			final long hashMask=fields.length>=6 ? parseHashMask(fields[5]) : NcrnaDdlProfileResource.DEFAULT_CONSENSUS_HASH_MASK;
			final boolean filter=fields.length>=7 && parseQueryFilter(fields[6]);
			final float topFraction=fields.length>=8 ? NcrnaNumbers.floatValue("consensus top fraction", fields[7]) : 0;
			NcrnaDdlAdmission.validateTopFraction(topFraction);
			require(scheme!=NcrnaDdlScheme.FORWARD7_MASKED9 || entry.indexK==7,
				"The 7+9 comparison requires a family's native 7-mer mapper: "+family);
			final int bins=CallGenes.parseSweepInt("consensus bins", fields[1], 256, 32768);
			final int hits=CallGenes.parseSweepInt("consensus admission", fields[2], 1, bins);
			NcrnaDdlSketchBuilder.validateBins(bins);
			require(hits>0 && hits<=bins, "Consensus admission must fit its own family's sketch width: "+record);
			for(final Choice choice:choices){
				require(!choice.family.equals(family), "Select each canonical consensus family once; duplicate="+family);
			}
			choices.add(new Choice(family, bins, hits, scheme, allocation, hashMask, filter, topFraction));
		}
	}

	/** Applies only ranking geometry; ordinary native cap/patience already resolved. */
	public void apply(final String family, final NcrnaFamilyLoader.Options options){
		assert(family!=null && options!=null)
			: "NcrnaFamilyLoader.load needs named per-family options before consensus selection";
		for(final Choice choice:choices){
			if(choice.family.equals(family)){
				options.consensusDdlBins=choice.bins;
				options.consensusDdlMinHits=choice.hits;
				options.consensusDdlScheme=choice.scheme;
				options.consensusDdlSplit=choice.split;
				options.consensusDdlHashMask=choice.hashMask;
				options.consensusDdlQueryFilter=choice.filter;
				options.consensusDdlTopFraction=choice.topFraction;
				return;
			}
		}
	}

	/** A selector cannot silently succeed when its family gate prevented loading. */
	private void validateLoaded(final Iterable<NcrnaFamily> families){
		assert(families!=null) : "Validate actual loaded families after CallGenes resource setup, before workers or output";
		for(final Choice choice:choices){
			validateLoaded(families, choice.family, choice.bins, choice.hits, choice.scheme, choice.split,
				choice.hashMask, choice.filter, choice.topFraction);
		}
	}

	public int size(){return choices.size();}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Shares the existing CLI aliases, eligibility rule and canonical identities. */
	public static String supportedFamily(final String family){
		final NcrnaFamilyRegistry.Entry entry=NcrnaFamilyRegistry.get(CallGenes.parseNcrnaFamily(family));
		require(entry.boundary!=null && !entry.boundary.trna && entry.outputType==ProkObject.RNA
			&& !NcrnaFamilyRegistry.isCobalamin(entry.id),
			"Consensus DDL supports generic non-cobalamin ncRNA families only");
		return entry.id;
	}

	/** Guards consensus settings only; this does not reconfigure the caller's
	 * other pre-existing static resource caches between invocations. */
	public static void validateInvocation(final Iterable<NcrnaFamily> families,
			final NcrnaConsensusDdlSelection selection, final String legacyFamily,
			final int legacyBins, final int legacyHits){
		validateInvocation(families, selection, legacyFamily, legacyBins, legacyHits, false);
	}

	static void validateInvocation(final Iterable<NcrnaFamily> families,
			final NcrnaConsensusDdlSelection selection, final String legacyFamily,
			final int legacyBins, final int legacyHits, final boolean ordinaryDefaults){
		assert(families!=null) : "Validate actual loaded consensus policies before CallGenes starts workers or output";
		require(selection==null || legacyFamily==null && legacyBins==0 && legacyHits==0,
			"Structured and single-family consensus selections cannot be combined");
		if(selection!=null){selection.validateLoaded(families);}
		else if(legacyFamily!=null){
			validateLoaded(families, legacyFamily, legacyBins, legacyHits,
				NcrnaFamilyRegistry.get(legacyFamily).ddlScheme, NcrnaDdlSplit.QUARTER_SHORT,
				NcrnaDdlProfileResource.DEFAULT_CONSENSUS_HASH_MASK, false, 0);
		}
		for(final NcrnaFamily family:families){
			final NcrnaDdlFamilyPolicy policy=family.ddlPolicy;
			final NcrnaFamilyRegistry.OrdinaryDdl ordinary=ordinaryDefaults ? NcrnaFamilyRegistry.ordinaryDdl(family.name) : null;
			if(ordinary!=null && (policy==null || policy.resource.consensusOnly())){
				require(matches(policy, NcrnaFamilyRegistry.OrdinaryDdl.BINS, ordinary.minHits, ordinary.scheme,
					ordinary.split, NcrnaDdlProfileResource.DEFAULT_CONSENSUS_HASH_MASK, false, ordinary.topFraction)
					&& policy.topN==ordinary.topN && policy.patience==ordinary.patience,
					"Ordinary consensus DDL requires the registered ranking and shortlist settings: "+family.name);
				continue;
			}
			if(policy==null || !policy.resource.consensusOnly()){continue;}
			boolean requested=family.name.equals(legacyFamily);
			if(selection!=null){
				for(final Choice choice:selection.choices){
					if(choice.family.equals(family.name)){requested=true; break;}
				}
			}
			require(requested, "A cached consensus DDL family was not requested by this invocation: "+family.name);
		}
	}

	private static void validateLoaded(final Iterable<NcrnaFamily> families, final String name, final int bins, final int hits,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split, final long hashMask,
			final boolean filter, final float topFraction){
		NcrnaFamily selected=null;
		for(final NcrnaFamily family:families){
			if(name.equals(family.name)){
				require(selected==null, "The shared caller must load each selected family once: "+name);
				selected=family;
			}
		}
		final NcrnaDdlFamilyPolicy policy=selected==null ? null : selected.ddlPolicy;
		require(matches(policy, bins, hits, scheme, split, hashMask, filter, topFraction),
			"Consensus DDL target must be enabled and loaded with its explicit settings: "+name);
	}

	private static boolean matches(final NcrnaDdlFamilyPolicy policy, final int bins, final int hits,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split, final long hashMask,
			final boolean filter, final float topFraction){
		return policy!=null && policy.resource.consensusOnly()
			&& policy.resource.buckets()==bins && policy.minimumHits==hits && policy.resource.scheme()==scheme
			&& policy.resource.split()==split && policy.resource.seed()==hashMask
			&& (policy.queryReferenceKeys!=null)==filter && policy.topFraction==topFraction;
	}

	/** Hash masks are signed 64-bit decimal XOR operands, never sampling seeds. */
	private static long parseHashMask(final String value){
		require(value!=null && !value.isEmpty(), "Consensus hash mask requires a signed 64-bit integer");
		try{return Long.parseLong(value);}
		catch(final NumberFormatException e){throw new IllegalArgumentException("Invalid consensus hash mask: "+value, e);}
	}

	/** Reject typos instead of silently treating an unknown spelling as off. */
	static boolean parseQueryFilter(final String value){
		require(value!=null && (value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true") || value.equals("1")
			|| value.equalsIgnoreCase("f") || value.equalsIgnoreCase("false") || value.equals("0")),
			"Consensus queryfilter must be t/f, true/false or1/0: "+value);
		return Parse.parseBoolean(value);
	}

	private static void require(final boolean valid, final String reason){
		if(!valid){throw new IllegalArgumentException(reason);}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Inner Classes         ----------------*/
	/*--------------------------------------------------------------*/

	private static final class Choice{
		Choice(final String family_, final int bins_, final int hits_, final NcrnaDdlScheme scheme_, final NcrnaDdlSplit split_,
				final long hashMask_, final boolean filter_, final float topFraction_){
			family=family_;
			bins=bins_;
			hits=hits_;
			scheme=scheme_;
			split=split_;
			hashMask=hashMask_;
			filter=filter_;
			topFraction=topFraction_;
		}
		final String family;
		final int bins, hits;
		final long hashMask;
		final boolean filter;
		final float topFraction;
		final NcrnaDdlScheme scheme;
		final NcrnaDdlSplit split;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final ArrayList<Choice> choices=new ArrayList<Choice>(4);
}
