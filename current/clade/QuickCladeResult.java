package clade;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/** Immutable QuickClade response with native numeric values and no resident or worker references. */
public final class QuickCladeResult {

	public static final String FORMAT="quickclade_struct";
	public static final String VERSION="v1";
	public static final String ALT_SCOPE="generated_candidates";
	public static final List<String> GENOME_MATCH_RANKS=Collections.unmodifiableList(Arrays.asList(
			"different_taxID", "different_species", "different_genus", "different_family",
			"different_order", "different_class", "different_phylum", "different_domain"));

	public final Reference reference;
	public final List<Query> queries;

	QuickCladeResult(Reference reference_, List<Query> queries_){
		reference=Objects.requireNonNull(reference_);
		queries=freeze(queries_);
	}

	public String toJson(){return QuickCladeCodec.toJson(this);}
	public String toTsv(){return QuickCladeCodec.toTsv(this);}

	public static final class Source {
		public final String path, storedSha80;

		Source(String path_, String storedSha80_){
			path=path_;
			storedSha80=storedSha80_;
		}

		@Override
		public boolean equals(Object obj){
			if(!(obj instanceof Source)){return false;}
			Source other=(Source)obj;
			return Objects.equals(path, other.path) && Objects.equals(storedSha80, other.storedSha80);
		}

		@Override
		public int hashCode(){return Objects.hash(path, storedSha80);}
	}

	public static final class Reference {
		public final List<Source> spectraSources, sketchSources;
		public final String spectraId, sketchId, taxonomyRelease, taxonomyTreeSha80;
		public final int genomeK, genomeBuckets, ssuSize, ssu16Size, ssu18Size;
		public final long genomeSeed;

		Reference(List<Source> spectraSources_, List<Source> sketchSources_, String spectraId_, String sketchId_,
				int genomeK_, int genomeBuckets_, long genomeSeed_, String taxonomyRelease_,
				String taxonomyTreeSha80_, int ssuSize_, int ssu16Size_, int ssu18Size_){
			spectraSources=freeze(spectraSources_);
			sketchSources=freeze(sketchSources_);
			spectraId=spectraId_;
			sketchId=sketchId_;
			genomeK=genomeK_;
			genomeBuckets=genomeBuckets_;
			genomeSeed=genomeSeed_;
			taxonomyRelease=taxonomyRelease_;
			taxonomyTreeSha80=taxonomyTreeSha80_;
			ssuSize=ssuSize_;
			ssu16Size=ssu16Size_;
			ssu18Size=ssu18Size_;
		}

		@Override
		public boolean equals(Object obj){
			if(!(obj instanceof Reference)){return false;}
			Reference other=(Reference)obj;
			return genomeK==other.genomeK && genomeBuckets==other.genomeBuckets && genomeSeed==other.genomeSeed &&
					ssuSize==other.ssuSize && ssu16Size==other.ssu16Size && ssu18Size==other.ssu18Size &&
					spectraSources.equals(other.spectraSources) && sketchSources.equals(other.sketchSources) &&
					Objects.equals(spectraId, other.spectraId) && Objects.equals(sketchId, other.sketchId) &&
					Objects.equals(taxonomyRelease, other.taxonomyRelease) &&
					Objects.equals(taxonomyTreeSha80, other.taxonomyTreeSha80);
		}

		@Override
		public int hashCode(){
			return Objects.hash(spectraSources, sketchSources, spectraId, sketchId, genomeK, genomeBuckets,
					genomeSeed, taxonomyRelease, taxonomyTreeSha80, ssuSize, ssu16Size, ssu18Size);
		}
	}

	public static final class Query {
		public final int ordinal;
		public final String name;
		/** True if the query contains a nonempty 16S or 18S copy. */
		public final boolean hasSsu;
		/** Independent maxima in GENOME_MATCH_RANKS order. A value of -1 denotes no measurement. */
		public final List<Integer> totalGenomeMatches, exclusiveGenomeMatches;
		public final List<Hit> hits;
		public final List<Alt> alternatives;
		public final List<SsuCopy> ssuCopies;

		Query(int ordinal_, String name_, boolean hasSsu_, List<Integer> totalGenomeMatches_,
				List<Integer> exclusiveGenomeMatches_, List<Hit> hits_, List<Alt> alternatives_, List<SsuCopy> ssuCopies_){
			ordinal=ordinal_;
			name=name_;
			hasSsu=hasSsu_;
			totalGenomeMatches=freeze(totalGenomeMatches_);
			exclusiveGenomeMatches=freeze(exclusiveGenomeMatches_);
			hits=freeze(hits_);
			alternatives=freeze(alternatives_);
			ssuCopies=freeze(ssuCopies_);
		}

		Query withOrdinal(int ordinal){
			return new Query(ordinal, name, hasSsu, totalGenomeMatches, exclusiveGenomeMatches, hits, alternatives, ssuCopies);
		}
	}

	public static final class Taxon {
		public final String rank, name;
		public final int taxId;

		Taxon(String rank_, String name_, int taxId_){
			rank=rank_;
			name=name_;
			taxId=taxId_;
		}
	}

	public static final class Hit {
		public final int rank, taxId, genomeMatches;
		public final String referenceName;
		/** Ordered as supplied by the reference, including repeated ranks. */
		public final List<Taxon> lineage;
		/** Canonical rank names as keys. A null entry means that rank is unassigned. */
		public final Map<String, Taxon> ranks;
		public final float ani, wkid, kid, k5Distance, composite, ssuIdentity;
		public final float gcdif, cagadif, hhdif;
		/** Estimated fraction of the reference genome covered by the query, or -1 if unavailable. */
		public final float completeness;
		public final Map<String, Float> confidence;

		Hit(int rank_, int taxId_, String referenceName_, List<Taxon> lineage_, Map<String, Taxon> ranks_,
				float ani_, float wkid_, float kid_, float k5Distance_, int genomeMatches_, float composite_,
				Map<String, Float> confidence_, float ssuIdentity_, float gcdif_, float cagadif_, float hhdif_, float completeness_){
			rank=rank_;
			taxId=taxId_;
			referenceName=referenceName_;
			lineage=freeze(lineage_);
			ranks=Collections.unmodifiableMap(new LinkedHashMap<>(ranks_));
			ani=ani_;
			wkid=wkid_;
			kid=kid_;
			k5Distance=k5Distance_;
			genomeMatches=genomeMatches_;
			composite=composite_;
			confidence=Collections.unmodifiableMap(new LinkedHashMap<>(confidence_));
			ssuIdentity=ssuIdentity_;
			gcdif=gcdif_;
			cagadif=cagadif_;
			hhdif=hhdif_;
			completeness=completeness_;
		}
	}

	public static final class Alt {
		public final String rank, genomeStatus, ssuStatus;
		public final String genomeReferenceName, ssuReferenceName, ssuMarker;
		public final int genomeTaxId, exclusiveMatches, totalPairMatches, ssuTaxId, ssuCopyOrdinal;
		public final float ssuIdentity;

		Alt(String rank_, String genomeStatus_, int genomeTaxId_, String genomeReferenceName_,
				int exclusiveMatches_, int totalPairMatches_, String ssuStatus_, int ssuTaxId_,
				String ssuReferenceName_, float ssuIdentity_, String ssuMarker_, int ssuCopyOrdinal_){
			rank=rank_;
			genomeStatus=genomeStatus_;
			genomeTaxId=genomeTaxId_;
			genomeReferenceName=genomeReferenceName_;
			exclusiveMatches=exclusiveMatches_;
			totalPairMatches=totalPairMatches_;
			ssuStatus=ssuStatus_;
			ssuTaxId=ssuTaxId_;
			ssuReferenceName=ssuReferenceName_;
			ssuIdentity=ssuIdentity_;
			ssuMarker=ssuMarker_;
			ssuCopyOrdinal=ssuCopyOrdinal_;
		}
	}

	public static final class SsuCopy {
		public final String marker, status;
		public final int ordinal;
		/** Null for disabled/unavailable searches, empty for an evaluated search without hits. */
		public final List<Nomination> nominations;

		SsuCopy(String marker_, int ordinal_, String status_, List<Nomination> nominations_){
			marker=marker_;
			ordinal=ordinal_;
			status=status_;
			nominations=nominations_==null ? null : freeze(nominations_);
		}
	}

	public static final class Nomination {
		public final int taxId, matches;

		Nomination(int taxId_, int matches_){
			taxId=taxId_;
			matches=matches_;
		}
	}

	private static <T> List<T> freeze(List<T> values){
		return Collections.unmodifiableList(new ArrayList<>(values));
	}
}

