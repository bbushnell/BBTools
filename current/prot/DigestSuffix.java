package prot;

import java.security.MessageDigest;
import java.util.HashMap;

import fileIO.Sha80;

/**
 * Canonical 80-bit textual suffix of a SHA-256 digest. Full digest text is never constructed.
 *
 * Hashing delegates to {@link Sha80}. Legacy readers can normalize an
 * already supplied full digest. Current formats require the suffix directly.
 */
public final class DigestSuffix{

	static final int HEX_LENGTH=20;
	static final int BYTE_LENGTH=10;

	private DigestSuffix(){}

	/** Hashes the file's stored bytes, including compression bytes, and returns its lowercase sha80. */
	public static String file(final String path){
		return Sha80.file(path);
	}

	/** Hashes stored bytes using caller-owned scratch. Each worker must own its
	 * SHA-256 digest and nonempty buffer; both may be reused for subsequent files.
	 * Compression is part of the stored-byte identity, not decoded before hashing. */
	public static String file(final String path, final MessageDigest digest, final byte[] buffer){
		return Sha80.file(path, digest, buffer);
	}

	/** Returns the lowercase sha80 of the supplied byte sequence. */
	public static String bytes(final byte[] bytes){
		return Sha80.bytes(bytes);
	}

	/** Encodes the last ten digest bytes; rejects null or shorter input. */
	static String fromDigest(final byte[] digest){
		return Sha80.suffix(digest);
	}

	/**
	 * Validates a lowercase sha80 or legacy full digest, returning only its final twenty characters.
	 *
	 * Accepts exactly twenty or sixty-four hexadecimal characters without trimming.
	 *
	 * @param text Previously recorded suffix or legacy full digest
	 * @param label Name used in a validation error
	 * @return Normalized twenty-character suffix
	 */
	static String normalizeRecorded(final String text, final String label){
		if(text==null){throw new IllegalArgumentException("Missing digest for "+label);}
		if(text.length()!=HEX_LENGTH && text.length()!=64){
			throw new IllegalArgumentException("Digest for "+label+" must contain 20 suffix hex characters or one legacy 64-character value");
		}
		for(int i=0; i<text.length(); i++){
			final char c=text.charAt(i);
			if(!((c>='0' && c<='9') || (c>='a' && c<='f'))){
				throw new IllegalArgumentException("Digest for "+label+" is not lowercase hexadecimal");
			}
		}
		return text.substring(text.length()-HEX_LENGTH);
	}

	/** Requires exactly twenty lowercase hexadecimal characters, with no legacy full-digest fallback. */
	public static String requireSuffix(final String text, final String label){
		if(text==null || text.length()!=HEX_LENGTH){
			throw new IllegalArgumentException(label+" must be exactly 20 lowercase hexadecimal characters");
		}
		return normalizeRecorded(text, label);
	}

	/**
	 * Reads a schema-appropriate pin; schema 4 values must already have been normalized by the loader.
	 *
	 * Schemas 5 and 6 require the modern key and reject the legacy key. Schema 4
	 * requires only the normalized legacy key. Other schemas are rejected.
	 */
	static String requiredProfileHeader(final HashMap<String, String> header, final String base, final String path){
		final String schema=header.get("schema_version");
		if("5".equals(schema) || "6".equals(schema)){
			if(header.containsKey(base+"_sha256")){throw new IllegalArgumentException("Modern schema forbids legacy digest header for "+base+": "+path);}
			final String value=header.get(base+"_sha80");
			if(value==null){throw new IllegalArgumentException("Modern schema missing digest header for "+base+": "+path);}
			return requireSuffix(value, base+"_sha80");
		}
		if("4".equals(schema)){
			if(header.containsKey(base+"_sha80")){throw new IllegalArgumentException("Schema 4 forbids sha80 digest header for "+base+": "+path);}
			final String value=header.get(base+"_sha256");
			if(value==null || value.length()!=HEX_LENGTH){
				throw new IllegalArgumentException("Schema 4 legacy digest was not normalized at load for "+base+": "+path);
			}
			return requireSuffix(value, base+"_sha256 legacy suffix");
		}
		throw new IllegalArgumentException("Digest profile has unsupported schema_version: "+path);
	}

	/**
	 * Accepts exactly one modern or legacy header, validates it, and returns the normalized suffix.
	 *
	 * The modern value must already be a suffix. The legacy value may also be a full
	 * lowercase hexadecimal digest.
	 */
	static String requiredCompatibleHeader(final HashMap<String, String> header, final String base, final String path){
		final String modern=header.get(base+"_sha80"), legacy=header.get(base+"_sha256");
		if(modern!=null && legacy!=null){throw new IllegalArgumentException("Both modern and legacy digest headers exist for "+base+": "+path);}
		if(modern!=null){return requireSuffix(modern, base+"_sha80");}
		if(legacy!=null){return normalizeRecorded(legacy, base+"_sha256");}
		throw new IllegalArgumentException("File missing required digest header for '"+base+"': "+path);
	}

	/**
	 * Decodes a validated sha80 into ten bytes in hexadecimal display order.
	 *
	 * Returns a new array.
	 */
	static byte[] decodeSuffix(final String text, final String label){
		final String suffix=requireSuffix(text, label);
		final byte[] out=new byte[BYTE_LENGTH];
		for(int i=0; i<out.length; i++){
			out[i]=(byte)((Character.digit(suffix.charAt(2*i), 16)<<4)|Character.digit(suffix.charAt(2*i+1), 16));
		}
		return out;
	}
}
