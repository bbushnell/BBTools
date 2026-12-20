package clade;

import java.util.Arrays;

import parse.LineParser1;
import parse.Parse;
import shared.Tools;

/**
 * Context object for connection-specific parameters in CladeServer.
 * Ensures thread-safe handling of concurrent requests by giving
 * each connection its own isolated parameter set.
 *
 * @author Chloe
 * @date September 16, 2025
 */
public class CladeContext {

	/*--------------------------------------------------------------*/
	/*----------------         Constructors         ----------------*/
	/*--------------------------------------------------------------*/

	/** Default constructor with default values */
	public CladeContext() {
		// Default values
	}

	/** Copy constructor for cloning contexts */
	public CladeContext(CladeContext other) {
		this.format = other.format;
		this.hits = other.hits;
		this.heap = other.heap;
		this.printQTID = other.printQTID;
		this.banSelf = other.banSelf;
		this.caprecords = other.caprecords;//[clade/CladeContext#001] FIXED - copy ctor omitted caprecords (a later-added field); a cloned context would silently revert the record cap to MAX_VALUE. Latent: copy ctor currently has no callers (CladeServer uses new CladeContext() + parseRequestBody). Added for correctness.
		this.normalSearch = other.normalSearch;
		this.useSsuIndex = other.useSsuIndex;
		this.taxonomyRelease = other.taxonomyRelease;
	}
	


	/** Parse parameters from request body (SendClade format) */
	void parseRequestBody(byte[] requestBody){
		if(requestBody==null || requestBody.length<1){return;}

		// SendClade sends parameters in first line: format=oneline/hits=10/heap=1/
		int idx=Tools.indexOf(requestBody, '\n');
		byte[] line=(idx<0 ? requestBody : Arrays.copyOf(requestBody, idx+1));

		LineParser1 lp=new LineParser1('/');
		lp.set(line);
		parseParameters(lp);
	}

	void parseStructuredRequest(byte[] body){
		parseParameters(structuredHeader(body));
		if(!structured()){throw new IllegalArgumentException("Expected a structured format");}
	}

	private void parseParameters(LineParser1 lp){
		for(int i=0; i<lp.terms(); i++){
			//TODO: lp.termContains('=') would be nice
			String part=lp.parseString(i);
			if(part.isEmpty()){continue;}
			String[] kv=part.split("=");
			if(kv.length!=2){continue;}

			String key=kv[0].toLowerCase();
			String value=kv[1];
			
			if(key.equals("format")){
				format=parseFormat(value);
			}else if(key.equals("hits")){
				hits=Integer.parseInt(value);
			}else if(key.equals("heap")){
				heap=Integer.parseInt(value);
			}else if(key.equals("printqtid")){
				printQTID=Parse.parseBoolean(value);
			}else if(key.equals("banself")){
				banSelf=Parse.parseBoolean(value);
			}else if(key.equals("caprecords")){
				caprecords=Integer.parseInt(value);
			}else if(key.equals("ssuindex")){
				useSsuIndex=Parse.parseBoolean(value);
			}else if(key.equals("normalsearch")){
				normalSearch=Parse.parseBoolean(value);
			}
		}
		if(structured()){normalSearch=true;}
	}


	static boolean requestsStructured(byte[] body){
		final LineParser1 parser=structuredHeader(body);
		int format=CladeSearcher.HUMAN;
		for(int i=0; i<parser.terms(); i++){
			final String[] parts=parser.parseString(i).split("=");
			if(parts.length==2 && parts[0].equalsIgnoreCase("format")){format=parseFormat(parts[1]);}
		}
		return CladeSearcher.structuredFormat(format);
	}

	private static LineParser1 structuredHeader(byte[] body){
		int end=Tools.indexOf(body, '\n');
		if(end<0){end=body.length;}
		if(end>0 && body[end-1]=='\r'){end--;}
		final LineParser1 parser=new LineParser1('/');
		parser.set(Arrays.copyOf(body, end));
		return parser;
	}

	private static int parseFormat(String value){
		if(value.equals("json")){return CladeSearcher.JSON;}
		if(value.equals("struct")){return CladeSearcher.STRUCT;}
		return value.equals("oneline") || value.equals("machine") ? CladeSearcher.MACHINE : CladeSearcher.HUMAN;
	}

	boolean structured(){return CladeSearcher.structuredFormat(format);}

	int searchDepth(){
		return normalSearch ? Math.max(NORMAL_HEAP, hits) : Math.max(hits, heap);
	}

	int sketchHits(){
		return normalSearch ? recordsToGenerate() : CladeIndex.maxSketchHits;
	}

	int recordsToGenerate(){
		return normalSearch ? Math.max(CladeConfidence.TOP_EXAMINE, hits) : Math.max(1, hits);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Output format (HUMAN or ONELINE) */
	public int format = CladeSearcher.HUMAN;

	/** Number of hits to return per query */
	public int hits = 1;

	/** Heap size for comparisons */
	public int heap = 1;

	/** Print query TaxID */
	public boolean printQTID = false;

	/** Ban self-matches */
	public boolean banSelf = false;

	/** Hard cap on total results per query after sorting */
	public int caprecords = Integer.MAX_VALUE;

	/** Use the normal reranking path instead of exact legacy first-hit search */
	public boolean normalSearch = false;

	/** Permit nominations from the resident server SSU index for this request. */
	public boolean useSsuIndex = true;

	/** Optional identifier supplied by a local caller for its reference's taxonomy release. */
	public String taxonomyRelease;

	private static final int NORMAL_HEAP=50;
}
