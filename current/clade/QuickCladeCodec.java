package clade;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import json.JsonLiteral;
import json.JsonObject;
import json.JsonParser;
import tax.TaxTree;

/** UTF-8 encoders for the typed result and a validating JSON transport decoder. */
final class QuickCladeCodec {

	static byte[] encode(QuickCladeResult result, boolean json){
		return (json ? toJson(result) : toTsv(result)).getBytes(StandardCharsets.UTF_8);
	}

	static String toJson(QuickCladeResult result){
		return object("format", QuickCladeResult.FORMAT, "version", QuickCladeResult.VERSION,
				"alt_scope", QuickCladeResult.ALT_SCOPE, "reference", reference(result.reference),
				"queries", objects(result.queries, QuickCladeCodec::query)).toStringln();
	}

	static String toTsv(QuickCladeResult result){
		final StringBuilder out=new StringBuilder();
		row(out, "#"+QuickCladeResult.FORMAT, QuickCladeResult.VERSION);
		row(out, "#alt_scope", QuickCladeResult.ALT_SCOPE);
		row(out, "#columns", "REFERENCE", "spectra_id:text", "sketch_id:text", "genome_k:int",
				"genome_buckets:int", "genome_seed:long", "taxonomy_release:text", "taxonomy_tree_sha80:text",
				"ssu_size:int", "ssu_16s_size:int", "ssu_18s_size:int", "spectra_sources:json", "sketch_sources:json");
		row(out, "#columns", "QUERY", "ordinal:int", "name:text", "has_ssu:bool",
				"total_genome_matches:json", "exclusive_genome_matches:json");
		row(out, "#columns", "HIT", "ordinal:int", "rank:int", "tax_id:int", "reference_name:text", "lineage:json",
				"ranks:json", "ani:float", "wkid:float", "kid:float", "k5_distance:float", "genome_matches:int",
				"composite:float", "confidence:json", "ssu_identity:float", "gcdif:float", "cagadif:float", "hhdif:float",
				"completeness:float");
		row(out, "#columns", "ALT", "ordinal:int", "rank:text", "genome_status:text", "genome_tax_id:int",
				"genome_reference_name:text", "exclusive_matches:int", "total_pair_matches:int", "ssu_status:text",
				"ssu_tax_id:int", "ssu_reference_name:text", "ssu_identity:float", "ssu_marker:text", "ssu_copy_ordinal:int");
		row(out, "#columns", "SSU", "ordinal:int", "marker:text", "copy_ordinal:int", "status:text", "nominations:json");
		final QuickCladeResult.Reference r=result.reference;
		row(out, "REFERENCE", r.spectraId, r.sketchId, r.genomeK, r.genomeBuckets, r.genomeSeed,
				r.taxonomyRelease, r.taxonomyTreeSha80, r.ssuSize, r.ssu16Size, r.ssu18Size,
				objects(r.spectraSources, QuickCladeCodec::source), objects(r.sketchSources, QuickCladeCodec::source));
		for(QuickCladeResult.Query q : result.queries){
			row(out, "QUERY", q.ordinal, q.name, q.hasSsu,
					q.totalGenomeMatches.toArray(), q.exclusiveGenomeMatches.toArray());
			for(QuickCladeResult.Hit h : q.hits){
				row(out, "HIT", q.ordinal, h.rank, h.taxId, h.referenceName,
						objects(h.lineage, QuickCladeCodec::taxon), ranks(h.ranks), h.ani, h.wkid, h.kid,
						h.k5Distance, h.genomeMatches, h.composite, confidence(h.confidence), h.ssuIdentity,
						h.gcdif, h.cagadif, h.hhdif, h.completeness);
			}
			for(QuickCladeResult.Alt a : q.alternatives){
				row(out, "ALT", q.ordinal, a.rank, a.genomeStatus, a.genomeTaxId, a.genomeReferenceName,
						a.exclusiveMatches, a.totalPairMatches, a.ssuStatus, a.ssuTaxId, a.ssuReferenceName,
						a.ssuIdentity, a.ssuMarker, a.ssuCopyOrdinal);
			}
			for(QuickCladeResult.SsuCopy s : q.ssuCopies){
				row(out, "SSU", q.ordinal, s.marker, s.ordinal, s.status,
						s.nominations==null ? null : objects(s.nominations, QuickCladeCodec::nomination));
			}
		}
		return out.toString();
	}

	private static void row(StringBuilder out, String type, Object... values){
		out.append(type);
		for(Object value : values){
			out.append('\t');
			if(value==null){out.append("NA");}
			else if(value instanceof Object[]){escape(out, JsonObject.toString((Object[])value));}
			else{escape(out, value.toString());}
		}
		out.append('\n');
	}

	private static void escape(StringBuilder out, String value){
		if(value.equals("NA")){out.append("\\NA"); return;}
		for(int i=0; i<value.length(); i++){
			final char c=value.charAt(i);
			switch(c){
				case '\\': out.append("\\\\"); break;
				case '\t': out.append("\\t"); break;
				case '\n': out.append("\\n"); break;
				case '\r': out.append("\\r"); break;
				default: out.append(c);
			}
		}
	}

	private static JsonObject reference(QuickCladeResult.Reference r){
		return object("spectra_id", r.spectraId, "sketch_id", r.sketchId, "genome_k", r.genomeK,
				"genome_buckets", r.genomeBuckets, "genome_seed", r.genomeSeed, "taxonomy_release", r.taxonomyRelease,
				"taxonomy_tree_sha80", r.taxonomyTreeSha80, "ssu_size", r.ssuSize, "ssu_16s_size", r.ssu16Size,
				"ssu_18s_size", r.ssu18Size, "spectra_sources", objects(r.spectraSources, QuickCladeCodec::source),
				"sketch_sources", objects(r.sketchSources, QuickCladeCodec::source));
	}

	private static JsonObject source(QuickCladeResult.Source s){
		return object("path", s.path, "stored_sha80", s.storedSha80);
	}

	private static JsonObject query(QuickCladeResult.Query q){
		return object("ordinal", q.ordinal, "name", q.name, "has_ssu", q.hasSsu,
				"total_genome_matches", q.totalGenomeMatches, "exclusive_genome_matches", q.exclusiveGenomeMatches,
				"hits", objects(q.hits, QuickCladeCodec::hit),
				"alternatives", objects(q.alternatives, QuickCladeCodec::alt),
				"ssu_copies", objects(q.ssuCopies, QuickCladeCodec::copy));
	}

	private static JsonObject hit(QuickCladeResult.Hit h){
		return object("rank", h.rank, "tax_id", h.taxId, "reference_name", h.referenceName,
				"lineage", objects(h.lineage, QuickCladeCodec::taxon), "ranks", ranks(h.ranks),
				"ani", h.ani, "wkid", h.wkid, "kid", h.kid, "k5_distance", h.k5Distance,
				"genome_matches", h.genomeMatches, "composite", h.composite, "confidence", confidence(h.confidence),
				"ssu_identity", h.ssuIdentity, "gcdif", h.gcdif, "cagadif", h.cagadif, "hhdif", h.hhdif,
				"completeness", h.completeness);
	}

	private static JsonObject ranks(Map<String, QuickCladeResult.Taxon> ranks){
		final JsonObject out=new JsonObject();
		ranks.forEach((k, v) -> out.add(k, v==null ? null : taxon(v)));
		return out;
	}

	private static JsonObject confidence(Map<String, Float> confidence){
		final JsonObject out=new JsonObject();
		confidence.forEach((k, v) -> out.add(k, floating(v)));
		return out;
	}

	private static JsonObject taxon(QuickCladeResult.Taxon t){return object("rank", t.rank, "name", t.name, "tax_id", t.taxId);}

	private static JsonObject alt(QuickCladeResult.Alt a){
		return object("rank", a.rank, "genome_status", a.genomeStatus, "genome_tax_id", a.genomeTaxId,
				"genome_reference_name", a.genomeReferenceName, "exclusive_matches", a.exclusiveMatches,
				"total_pair_matches", a.totalPairMatches, "ssu_status", a.ssuStatus, "ssu_tax_id", a.ssuTaxId,
				"ssu_reference_name", a.ssuReferenceName, "ssu_identity", a.ssuIdentity, "ssu_marker", a.ssuMarker,
				"ssu_copy_ordinal", a.ssuCopyOrdinal);
	}

	private static JsonObject copy(QuickCladeResult.SsuCopy s){
		return object("marker", s.marker, "ordinal", s.ordinal, "status", s.status, "nominations",
				s.nominations==null ? null : objects(s.nominations, QuickCladeCodec::nomination));
	}

	private static JsonObject nomination(QuickCladeResult.Nomination n){return object("tax_id", n.taxId, "matches", n.matches);}

	private static JsonObject object(Object... entries){
		final JsonObject value=new JsonObject();
		for(int i=0; i<entries.length; i+=2){
			final Object entry=entries[i+1];
			value.add((String)entries[i], entry instanceof Float ? floating((Float)entry) : entry);
		}
		return value;
	}

	/** Bypass JsonObject's configurable decimal restriction, retaining the exact float. */
	private static JsonLiteral floating(float value){return new JsonLiteral(Float.toString(value));}

	private static <T> Object[] objects(List<T> values, Function<T, JsonObject> encoder){
		final Object[] out=new Object[values.size()];
		for(int i=0; i<out.length; i++){out[i]=encoder.apply(values.get(i));}
		return out;
	}

	static QuickCladeResult decodeJson(String text){
		if(text==null){throw new IllegalArgumentException("QuickClade returned no structured response");}
		final JsonParser parser=new JsonParser(text);
		if(!parser.validate()){throw new IllegalArgumentException("QuickClade returned invalid structured JSON");}
		final JsonObject root=parser.parseJsonObject();
		if(root==null || !QuickCladeResult.FORMAT.equals(root.getString("format")) ||
				!QuickCladeResult.VERSION.equals(root.getString("version")) ||
				!QuickCladeResult.ALT_SCOPE.equals(root.getString("alt_scope"))){
			throw new IllegalArgumentException("QuickClade server did not return quickclade_struct v1");
		}
		try{
			return new QuickCladeResult(readReference(required(root.getJson("reference"), "reference")),
					list(array(root, "queries"), QuickCladeCodec::readQuery));
		}catch(ClassCastException | AssertionError e){
			throw new IllegalArgumentException("QuickClade returned invalid v1 field types", e);
		}
	}

	private static QuickCladeResult.Reference readReference(JsonObject j){
		return new QuickCladeResult.Reference(list(array(j, "spectra_sources"), QuickCladeCodec::readSource),
				list(array(j, "sketch_sources"), QuickCladeCodec::readSource), text(j, "spectra_id"), text(j, "sketch_id"),
				integer(j, "genome_k"), integer(j, "genome_buckets"), required(j.getLong("genome_seed"), "genome_seed"),
				text(j, "taxonomy_release"), text(j, "taxonomy_tree_sha80"), integer(j, "ssu_size"),
				integer(j, "ssu_16s_size"), integer(j, "ssu_18s_size"));
	}

	private static QuickCladeResult.Source readSource(JsonObject j){
		return new QuickCladeResult.Source(text(j, "path"), text(j, "stored_sha80"));
	}

	private static QuickCladeResult.Query readQuery(JsonObject j){
		return new QuickCladeResult.Query(integer(j, "ordinal"), text(j, "name"), bool(j, "has_ssu"),
				matchCounts(j, "total_genome_matches"), matchCounts(j, "exclusive_genome_matches"),
				list(array(j, "hits"), QuickCladeCodec::readHit), list(array(j, "alternatives"), QuickCladeCodec::readAlt),
				list(array(j, "ssu_copies"), QuickCladeCodec::readCopy));
	}

	private static QuickCladeResult.Hit readHit(JsonObject j){
		final JsonObject ranks=required(j.getJson("ranks"), "ranks");
		final JsonObject confidence=required(j.getJson("confidence"), "confidence");
		final Map<String, QuickCladeResult.Taxon> rankMap=new LinkedHashMap<>();
		final Map<String, Float> profile=new LinkedHashMap<>();
		for(int level=TaxTree.SUBSPECIES; level<=TaxTree.DOMAIN; level++){
			final String rank=TaxTree.levelToString(level);
			if(!ranks.containsKey(rank)){throw new IllegalArgumentException("Missing QuickClade rank "+rank);}
			final JsonObject entry=ranks.getJson(rank);
			rankMap.put(rank, entry==null ? null : readTaxon(entry));
			profile.put(rank, number(confidence, rank));
		}
		return new QuickCladeResult.Hit(integer(j, "rank"), integer(j, "tax_id"), text(j, "reference_name"),
				list(array(j, "lineage"), QuickCladeCodec::readTaxon), rankMap, number(j, "ani"), number(j, "wkid"),
				number(j, "kid"), number(j, "k5_distance"), integer(j, "genome_matches"), number(j, "composite"),
				profile, number(j, "ssu_identity"), number(j, "gcdif"), number(j, "cagadif"), number(j, "hhdif"),
				j.containsKey("completeness") ? number(j, "completeness") : -1);
	}

	private static QuickCladeResult.Taxon readTaxon(JsonObject j){
		return new QuickCladeResult.Taxon(text(j, "rank"), text(j, "name"), integer(j, "tax_id"));
	}

	private static QuickCladeResult.Alt readAlt(JsonObject j){
		return new QuickCladeResult.Alt(text(j, "rank"), text(j, "genome_status"), integer(j, "genome_tax_id"),
				text(j, "genome_reference_name"), integer(j, "exclusive_matches"), integer(j, "total_pair_matches"),
				text(j, "ssu_status"), integer(j, "ssu_tax_id"), text(j, "ssu_reference_name"),
				number(j, "ssu_identity"), text(j, "ssu_marker"), integer(j, "ssu_copy_ordinal"));
	}

	private static QuickCladeResult.SsuCopy readCopy(JsonObject j){
		if(!j.containsKey("nominations")){throw new IllegalArgumentException("Missing QuickClade nominations");}
		final Object[] nominees=j.getArray("nominations");
		return new QuickCladeResult.SsuCopy(text(j, "marker"), integer(j, "ordinal"), text(j, "status"),
				nominees==null ? null : list(nominees, value -> new QuickCladeResult.Nomination(
						integer(value, "tax_id"), integer(value, "matches"))));
	}

	private static String text(JsonObject j, String key){
		if(!j.containsKey(key)){throw new IllegalArgumentException("Missing QuickClade field "+key);}
		return j.getString(key);
	}

	private static List<Integer> matchCounts(JsonObject j, String key){
		final Object[] counts=array(j, key);
		if(counts.length!=QuickCladeResult.GENOME_MATCH_RANKS.size()){
			throw new IllegalArgumentException("Wrong QuickClade match count length for "+key);
		}
		final List<Integer> values=new ArrayList<>(counts.length);
		long previous=Integer.MAX_VALUE;
		for(Object count : counts){
			if(!(count instanceof Long) || (Long)count<-1 || (Long)count>previous){
				throw new IllegalArgumentException("Invalid QuickClade match counts for "+key);
			}
			previous=(Long)count;
			values.add((int)previous);
		}
		return values;
	}

	private static boolean bool(JsonObject j, String key){
		final Object value=j.omap==null ? null : j.omap.get(key);
		if(!(value instanceof Boolean)){throw new IllegalArgumentException("Expected QuickClade boolean "+key);}
		return (Boolean)value;
	}

	private static int integer(JsonObject j, String key){
		final long value=required(j.getLong(key), key).longValue();
		return Math.toIntExact(value);
	}

	private static float number(JsonObject j, String key){
		final float value=required(j.getNumber(key), key).floatValue();
		if(!Float.isFinite(value)){throw new IllegalArgumentException("Invalid QuickClade field "+key);}
		return value;
	}

	private static Object[] array(JsonObject j, String key){return required(j.getArray(key), key);}

	private static <T> T required(T value, String key){
		if(value==null){throw new IllegalArgumentException("Missing QuickClade field "+key);}
		return value;
	}

	private static <T> List<T> list(Object[] values, Function<JsonObject, T> decoder){
		final List<T> out=new ArrayList<>(values.length);
		for(Object value : values){out.add(decoder.apply(required((JsonObject)value, "array member")));}
		return out;
	}

	private QuickCladeCodec(){}
}

