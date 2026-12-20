package clade;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Date;
import java.util.concurrent.atomic.AtomicLong;

import com.sun.net.httpserver.HttpExchange;
import com.sun.net.httpserver.HttpHandler;
import com.sun.net.httpserver.HttpServer;

import java.util.Collections;

import fileIO.ReadWrite;
import idaligner.IDAligner;
import json.JsonObject;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import server.ServerTools;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import structures.ByteBuilder;

/**
 * HTTP server for taxonomic classification using QuickClade.
 * Refactored with clean handler architecture supporting multiple request types.
 *
 * Supports:
 * - Standard Clade format classification
 * - PreClade format classification (privacy-preserving)
 * - FetchClade by taxID/organism name
 * - FetchSSU (16S/18S) by taxID/organism name
 * - CompareSSU alignment
 *
 * @author Chloe
 * @date October 14, 2025
 */
public class CladeServer {

	/*--------------------------------------------------------------*/
	/*----------------            Startup           ----------------*/
	/*--------------------------------------------------------------*/

	/** Command line entrance */
	public static void main(String[] args) throws Exception {
		Timer t=new Timer();
		CladeServer cs=new CladeServer(args);

		t.stop("Time: ");

		System.err.println("Ready!");

		//Server runs until killed
	}

	/** Constructor */
	public CladeServer(String[] args) throws Exception {

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		//Set shared static variables
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		//Default values
		int port_=3069;
		String killCode_=null;
		String addressPrefix_=null;
		ArrayList<String> ref_=new ArrayList<String>();

		//Server should use sketch index by default (no startup cost concern)
		CladeIndex.USE_SKETCH_INDEX=true;
		CladeIndex.USE_SKETCHES=true;
		Clade.MAKE_DDLS=true;
		prok.ProkObject.call18S=true;

		//Create a parser object
		Parser parser=new Parser();

		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];

			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("verbose2")){
				verbose2=Parse.parseBoolean(b);
			}else if(a.equals("taxonomyrelease")){
				taxonomyRelease=b;
			}else if(a.equals("port")){
				port_=Integer.parseInt(b);
			}else if(a.equals("kill") || a.equals("killcode")){
				killCode_=b;
			}else if(a.equals("prefix") || a.equals("addressprefix")){
				addressPrefix=b;
			}else if(a.equals("ref") || a.equals("reference")){
				Tools.getFileOrFiles(b, ref_, true, false, false, false);
			}else if(CladeIndex.parse(arg, a, b)){
				//do nothing
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		{//Process parser fields
			in=parser.in1;
		}

		//Adjust final fields
		port=port_;
		killCode=killCode_;

		//Load reference
		if(ref_.isEmpty() && in!=null){ref_.add(in);}
		if(ref_.isEmpty()){
			throw new RuntimeException("No reference specified. Use ref=<file>");
		}

		outstream.println("Loading reference database...");
		Timer refTimer=new Timer();

		//Load DDL blacklist
		if(!cardinality.DynamicDemiLog.blacklistExists()){
			String blPath=dna.Data.findPath(ddl.DDLCompare.DEFAULT_BLACKLIST, false);
			if(blPath!=null){
				cardinality.DynamicDemiLog.loadBlacklist(blPath, Clade.DDL_K);
			}
		}

		//Auto-discover sketch file if not specified on command line
		if(CladeIndex.USE_SKETCHES && CladeIndex.sketchFile==null){
			CladeIndex.sketchFile=shared.Resources.find(CladeIndex.DEFAULT_SKETCH_FILES, false);
		}

		//Initialize CladeIndex with reference files
		if(verbose){System.err.println("[" + new Date() + "] Loading reference database from: " + ref_);}
		final QuickCladeReference structuredSources=new QuickCladeReference(ref_, taxonomyRelease);
		index=CladeIndex.loadIndex(ref_);
		if(verbose){System.err.println("[" + new Date() + "] Database loaded successfully with " + index.size() + " clades");}

		refTimer.stop();
		outstream.println("Loaded "+index.size()+" reference clades in "+refTimer);

		// Load sketches before starting either index, since their header sets DDL metadata.
		final Timer sketchTimer=new Timer();
		ArrayList<ddl.DDLRecord> sketchRecords=null;
		if(CladeIndex.USE_SKETCHES && CladeIndex.sketchFile!=null){
			outstream.println("Loading sketch file: "+CladeIndex.sketchFile);
			structuredSources.addSketch(CladeIndex.sketchFile);
			sketchRecords=ddl.DDLLoaderMT.loadFile(CladeIndex.sketchFile, Clade.DDL_K);
			//Record the loaded sketch resolution so the /bucketsize endpoint can advertise it to clients.
			sketchBuckets=(sketchRecords.isEmpty() ? Clade.DDL_BUCKETS : sketchRecords.get(0).ddl.buckets);
		}
		index.finishReferenceIndexes(sketchRecords, true);
		structuredSources.finish(index);
		if(sketchRecords!=null){
			sketchTimer.stop();
			outstream.println("Loaded "+sketchRecords.size()+" sketches and finished reference indexes in "+sketchTimer);
		}

		//Initialize the server
		initializeServer();
		if(verbose){
			System.err.println("[" + new Date() + "] CladeServer initialized on port " + port);
			System.err.println("[" + new Date() + "] Verbose mode: " + verbose + ", Verbose2: " + verbose2);
			System.err.println("[" + new Date() + "] Kill code: " + (killCode != null ? "enabled" : "disabled"));
		}
		outstream.println("Clade server started on port "+port);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Server Setup         ----------------*/
	/*--------------------------------------------------------------*/

	/** Initialize and start the HTTP server */
	private void initializeServer() throws Exception {

		//Try to bind the server to the port; repeat until successful
		for(int i=0; i<1000; i++){
			Exception ee=tryInitialize(2000);
			if(ee==null){
				int handlerThreads=Tools.max(2, Shared.threads());
				server.setExecutor(java.util.concurrent.Executors.newFixedThreadPool(handlerThreads));
				server.start();
				serverStartTime=System.currentTimeMillis();
				return;
			}else if(i>6){
				throw ee;
			}
		}
		KillSwitch.kill("Failed to bind to port "+port);
	}

	/** Try to bind to the port and create handler instances */
	private Exception tryInitialize(int millis){
		InetSocketAddress isa=new InetSocketAddress(port);
		Exception ee=null;
		try {
			server=HttpServer.create(isa, 0);
		} catch (java.net.BindException e) {//Expected
			System.err.println(e);
			System.err.println("\nWaiting "+millis+" ms");
			ee=e;
			try {
				Thread.sleep(millis);
			} catch (InterruptedException e1) {
				// TODO Auto-generated catch block
				e1.printStackTrace();
			}
			return ee;
		} catch (IOException e) {
			throw new RuntimeException(e);
		}

		//Create permanent handler instances
		cladeClassificationHandler=new CladeClassificationHandler();
		fetchCladeHandler=new FetchCladeHandler();
		fetchSSUHandler=new FetchSSUHandler();
		compareSSUHandler=new CompareSSUHandler();

		//Add handlers to server
		server.createContext("/", new UniversalHandler());
		server.createContext("/kill", new KillHandler());
		server.createContext("/stats", new StatsHandler());
		server.createContext("/bucketsize", new BucketSizeHandler());
		//Also expose it under the /quickclade proxy prefix: Apache forwards the FULL public path to this
		//server, so bbmapservers.jgi.doe.gov/quickclade/bucketsize arrives here as "/quickclade/bucketsize"
		//and must match a context of its own (longest-prefix routing would otherwise fall through to "/").
		server.createContext("/quickclade/bucketsize", new BucketSizeHandler());
		server.createContext("/favicon.ico", new IconHandler());
		return null;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Handlers             ----------------*/
	/*--------------------------------------------------------------*/

	/** Handles requests for favicon.ico */
	class IconHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			if(verbose2){System.err.println("Icon handler");}
			iconQueries.incrementAndGet();
			reply(t, "".getBytes(), 404);
		}
	}

	/** Routes requests based on body content */
	class UniversalHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			String method=t.getRequestMethod();
			if(verbose2){System.err.println("Universal handler - method: " + method);}

			//GET returns usage
			if("GET".equals(method)) {
				final long startTime=System.nanoTime();
				reply(t, usage().getBytes(), 200);
				logQuery(t, "help", System.nanoTime()-startTime, null);
				return;
			}

			//POST - route by request type
			final long startTime=System.nanoTime();
			String address=t.getRemoteAddress().toString();
			if(!hasPermission(t, address)){return;}

			ByteBuilder request=getRequest(t);
			if(request==null){
				reply(t, "Failed to read request".getBytes(), 400);
				return;
			}

			int type=queryType(request);
			byte[] response=null;

			switch(type) {
				case CLADE:
				case PRECLADE:
					cladeClassificationHandler.classifyAndReply(t, request);
					cladeQueries.incrementAndGet();
					logQuery(t, "request", System.nanoTime()-startTime, null);
					return;
				case FETCH_CLADE:
					response=fetchCladeHandler.getResponse(request);
					break;
				case FETCH_SSU:
					response=fetchSSUHandler.getResponse(request);
					break;
				case COMPARE_SSU:
					response=compareSSUHandler.getResponse(request);
					break;
				case BUCKET_SIZE:
					//Capability probe over the ONE publicly-proxied path: the reverse proxy only forwards the
					//base /quickclade path (sub-paths like GET /bucketsize are stripped), so a client behind the
					//proxy asks for the preferred sketch resolution by POSTing "//BucketSize" and reading it back.
					response=Integer.toString(sketchBuckets).getBytes();
					break;
				default:
					response="Invalid request type".getBytes();
			}

			if(response!=null){
				reply(t, response, 200);
			}else{
				reply(t, "Handler returned null response".getBytes(), 500);
			}
			logQuery(t, "request", System.nanoTime()-startTime, null);
		}
	}

	/** Handles /bucketsize: returns the loaded sketch DB's bucket count as a single base-10 text string,
	 *  so a client can size (or downsample) its query sketches to match this server before sending. */
	class BucketSizeHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			if(verbose2){System.err.println("BucketSize handler");}
			reply(t, Integer.toString(sketchBuckets).getBytes(), 200);
		}
	}

	/** Handles requests for server statistics */
	class StatsHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			if(verbose2){System.err.println("Stats handler");}
			final long startTime=System.nanoTime();
			ByteBuilder bb=new ByteBuilder();
			long uptimeMillis=System.currentTimeMillis()-serverStartTime;
			long uptimeSeconds=uptimeMillis/1000;
			bb.append("Server uptime: ").append(uptimeSeconds).append(" seconds").append('\n');
			bb.append("Total queries: ").append(queryCount.get()).append('\n');
			bb.append("Clade queries: ").append(cladeQueries.get()).append('\n');
			bb.append("Icon queries: ").append(iconQueries.get()).append('\n');
			bb.append("Reference clades: ").append(index.size()).append('\n');
			reply(t, bb.toBytes(), 200);
			logQuery(t, "stats", System.nanoTime()-startTime, null);
		}
	}

	/** Handles requests to kill the server */
	class KillHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			if(verbose2){System.err.println("Kill handler");}

			if(killCode==null){
				reply(t, "Kill code not enabled.".getBytes(), 403);
				return;
			}

			String query=t.getRequestURI().toString();
			if(verbose2){System.err.println("query="+query);}

			String[] parts=query.split("/");
			String code=(parts.length>2 ? parts[2] : null);

			if(code!=null && code.equals(killCode)){
				reply(t, "Shutting down server.".getBytes(), 200);
				System.exit(0);
			}else{
				reply(t, "Invalid kill code.".getBytes(), 403);
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------    Request Type Handlers     ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Handles Clade and PreClade classification requests.
	 * Parses incoming k-mer signatures and classifies against reference database.
	 */
	class CladeClassificationHandler implements HttpHandler {

		/**
		 * Standard HTTP handler interface - checks permission, gets request, processes, replies.
		 */
		@Override
		public void handle(HttpExchange t) throws IOException {
			String address=t.getRemoteAddress().toString();
			if(!hasPermission(t, address)){return;}

			ByteBuilder request=getRequest(t);
			if(request==null){
				reply(t, "Failed to read request".getBytes(), 400);
				return;
			}

			classifyAndReply(t, request);
		}

		void classifyAndReply(HttpExchange exchange, ByteBuilder request){
			final byte[] body=request.toBytes();
			if(!CladeContext.requestsStructured(body)){
				final byte[] legacy=getResponse(request);
				if(legacy!=null){reply(exchange, legacy, 200);}
				else{reply(exchange, "Handler returned null response".getBytes(), 500);}
				return;
			}

			final CladeContext context=new CladeContext();
			final ArrayList<Clade> queries;
			try{
				context.parseStructuredRequest(body);
				queries=parseStructuredClades(body);
			}catch(RuntimeException | AssertionError e){
				structuredError(exchange, e, 400);
				return;
			}
			try{
				final QuickCladeResult result=QuickCladeSearch.classify(queries, index, context, 1);
				final boolean json=context.format==CladeSearcher.JSON;
				ServerTools.reply(QuickCladeCodec.encode(result, json),
						json ? "application/json; charset=utf-8" : "text/tab-separated-values; charset=utf-8",
						exchange, verbose2, 200, true);
			}catch(IllegalArgumentException e){
				structuredError(exchange, e, 400);
			}catch(RuntimeException | AssertionError e){
				structuredError(exchange, e, 500);
			}
		}

		private ArrayList<Clade> parseStructuredClades(byte[] data){
			final LineParser1 newline=new LineParser1('\n');
			newline.set(data);
			if(newline.terms()>1 && newline.termStartsWith("//PreClade", 1)){
				return parseStructuredPreClade(newline);
			}
			final ArrayList<Clade> results=new ArrayList<>();
			final ArrayList<byte[]> record=new ArrayList<>();
			final LineParser1 tab=new LineParser1('\t');
			for(int i=1; i<newline.terms(); i++){
				final byte[] line=structuredLine(newline, i);
				if(structuredBlank(line)){continue;}
				if(line[0]=='#'){
					if(!record.isEmpty()){
						results.add(Clade.parseCladeFlex(record, tab, true));
						record.clear();
					}
				}else if(record.isEmpty()){
					throw new IllegalArgumentException("Expected a Clade record header");
				}
				record.add(line);
			}
			if(!record.isEmpty()){results.add(Clade.parseCladeFlex(record, tab, true));}
			return results;
		}

		private ArrayList<Clade> parseStructuredPreClade(LineParser1 newline){
			final ArrayList<Clade> results=new ArrayList<>();
			for(int i=2; i<newline.terms();){
				final byte[] separator=structuredLine(newline, i++);
				if(structuredBlank(separator)){continue;}
				if(separator.length!=1 || separator[0]!='#' || i+5>=newline.terms()){
					throw new IllegalArgumentException("Incomplete or invalid PreClade record");
				}
				final String name=structuredText(newline, i++);
				final PreClade pre=new PreClade(name, structuredCounts(newline, i), structuredCounts(newline, i+1),
						structuredCounts(newline, i+2), structuredCounts(newline, i+3), structuredCounts(newline, i+4));
				i+=5;
				for(int k=1; k<=5; k++){
					for(long count : pre.rawCounts[k]){
						if(count<0){throw new IllegalArgumentException("Negative PreClade k-mer count");}
					}
				}
				results.add(pre.toClade());
			}
			return results;
		}

		private String structuredCounts(LineParser1 newline, int term){
			final String counts=structuredText(newline, term);
			if(counts.endsWith(",")){throw new IllegalArgumentException("Empty PreClade k-mer count");}
			return counts;
		}

		private boolean structuredBlank(byte[] line){
			for(byte value : line){
				if(value!=' ' && value!='\t'){return false;}
			}
			return true;
		}

		private byte[] structuredLine(LineParser1 newline, int term){
			final byte[] line=newline.parseByteArray(term);
			return line.length>0 && line[line.length-1]=='\r' ? Arrays.copyOf(line, line.length-1) : line;
		}

		private String structuredText(LineParser1 newline, int term){
			return new String(structuredLine(newline, term), StandardCharsets.UTF_8);
		}

		private void structuredError(HttpExchange exchange, Throwable cause, int code){
			if(verbose || verbose2){cause.printStackTrace(outstream);}
			final JsonObject error=new JsonObject("error", code==400 ?
					"Invalid structured QuickClade request: "+cause.getMessage() :
					cause instanceof Comparison.ReferenceSketchException ? cause.getMessage() : "Structured QuickClade search failed");
			ServerTools.reply(error.toStringln().getBytes(StandardCharsets.UTF_8), "application/json; charset=utf-8",
					exchange, verbose2, code, true);
		}

		/**
		 * Processes Clade or PreClade request and returns classification results.
		 *
		 * @param request ByteBuilder containing request body
		 * @return byte[] classification results, or null on error
		 */
		byte[] getResponse(ByteBuilder request) {
			try {
				//Parse URL parameters into context
				CladeContext context=new CladeContext();
				//TODO: Parse URL parameters if needed

				//Parse request body parameters
				context.parseRequestBody(request.toBytes());

				//Parse clades from request body - byte[] parsing for efficiency
				ArrayList<Clade> clades=parseClades(request.toBytes());

				if(clades==null || clades.isEmpty()){
					return "No valid clades found in request".getBytes();
				}

				//Reject undersized query sketches with a clear, actionable message. An OVERSIZED query sketch is
				//auto-folded down to the DB resolution in CladeIndex.findBest; an UNDERSIZED one cannot be upsized,
				//so tell the client to rebuild at the server's resolution (readable via the //BucketSize marker)
				//rather than silently degrading to a spectra-only result.
				final int refBuckets=index.refDDLBuckets();
				if(refBuckets>0){
					for(Clade clade : clades){
						if(clade.ddl!=null && clade.ddl.buckets<refBuckets){
							return ("Query sketch has "+clade.ddl.buckets+" buckets but this server's database uses "
								+refBuckets+" buckets. Sketches cannot be upsized; rebuild the query at "+refBuckets
								+" buckets or more (query //BucketSize for the server's size).").getBytes();
						}
					}
				}

				//Process clades and generate response
				ByteBuilder response=new ByteBuilder();
				if(context.normalSearch){response.append(SendClade.NORMAL_SEARCH_ACK).nl();}
				IDAligner ssa=(Clade.callSSU ? idaligner.Factory.makeIDAligner() : null);

				int queryNumber=1;
				for(Clade clade : clades){
					ArrayList<Comparison> results;
					if(context.normalSearch){
						final QueryResult qr=QueryResult.build(clade, index, context, ssa);
						results=qr==null ? null : qr.displayList;
					}else{
						//Debug DDL state
						//Use heap for search depth (larger window finds better candidates), hits for output limit
						results=index.findBest(clade, context.searchDepth(), context.sketchHits(), true,
							context.useSsuIndex, context.banSelf || CladeIndex.banSelf);
					}
					if(!context.normalSearch && ssa!=null){
						for(Comparison comp : results){comp.align(ssa);}
						Collections.sort(results);
					}
					formatResults(clade, results, response, context, queryNumber);
					queryNumber++;
				}

				return response.toBytes();

			//Comprehension/QUESTION (flag Chloe/Brian): this catch(Exception) makes the server robust to bad requests,
			//but Clade.parseCladeFlex is assert-heavy and BBTools runs with -ea, so MALFORMED (untrusted) network input can
			//trip an AssertionError -- an Error, NOT an Exception -- which slips PAST this catch and surfaces as a raw
			//500/dropped connection instead of the intended "Internal server error" message. The server itself
			//survives (per-request thread pool). If graceful per-request handling of bad input is desired, catch
			//Throwable here; if crash-the-request-loudly is acceptable (BBTools crash-loud philosophy), this is WAI.
			} catch (Exception e) {
				if(verbose || verbose2){
					System.err.println("[" + new Date() + "] ERROR in CladeClassificationHandler: " + e.getMessage());
					e.printStackTrace(System.err);
				}
				return ("Internal server error: "+e.getMessage()).getBytes();
			}
		}

		/**
		 * Parse clades from request body - supports both standard Clade and PreClade formats.
		 * Uses LineParser1 for efficient byte[] parsing without String conversion.
		 */
		private ArrayList<Clade> parseClades(byte[] data){
			//CLEVER [verified in-file]: dual-format ingestion with auto-detection -- standard Clade (full k-mer counts)
			//vs PreClade (privacy-preserving: raw counts + name only, no taxonomy leaked to the server). The //PreClade
			//header is probed on BOTH the first line AND the second (to tolerate a leading URL-parameter line). All
			//parsing is driven by LineParser1 over the raw byte[] (split on '\n', then '\t'/',' per line) with NO
			//String allocation on the hot count-parsing path -- only the PreClade name is ever String-converted.
			if(verbose2){
				System.err.println("[" + new Date() + "] parseClades() ENTRY - parsing " + data.length + " bytes");
			}
			ArrayList<Clade> list=new ArrayList<Clade>();

			//Use LineParser1 to split by newlines - NO String conversion
			LineParser1 newlineParser=new LineParser1('\n');
			newlineParser.set(data);

			if(newlineParser.terms()==0) {
				if(verbose2){System.err.println("DEBUG: No lines found in data");}
				return list;
			}

			//Format detection: check first line for PreClade header
			if(newlineParser.termStartsWith("//PreClade", 0)){
				if(verbose2){System.err.println("DEBUG: Detected PreClade format (first line)");}
				return parsePreCladeFormat(newlineParser);
			} else {
				//Check if PreClade header is on second line (after parameters)
				if(newlineParser.terms()>1 && newlineParser.termStartsWith("//PreClade", 1)){
					if(verbose2){System.err.println("DEBUG: Detected PreClade format (second line)");}
					return parsePreCladeFormat(newlineParser);
				}

				//Standard Clade format - skip first line (parameters), process rest as Clade data
				if(verbose2){System.err.println("DEBUG: Detected standard Clade format");}
				return parseStandardCladeFormat(newlineParser);
			}
		}

		/**
		 * Parse standard Clade format - optimized with byte[] parsing.
		 * Collects lines between '#' markers and passes to Clade.parseCladeFlex().
		 */
		private ArrayList<Clade> parseStandardCladeFormat(LineParser1 newlineParser){
			ArrayList<Clade> list=new ArrayList<Clade>();

			//Create LineParser for parsing individual clade lines (tab-delimited)
			LineParser1 lp=new LineParser1('\t');

			//Use CladeLoader parsing approach: collect lines from one '#' to the next
			//Skip first term (parameter line)
			ArrayList<byte[]> currentClade=new ArrayList<byte[]>(20);
			for(int term=1; term<newlineParser.terms(); term++){
				byte[] line=newlineParser.parseByteArray(term);

				if(newlineParser.termStartsWith("#", term) && !currentClade.isEmpty()){
					//Found new clade header and we have collected lines - process previous clade
					Clade c=Clade.parseCladeFlex(currentClade, lp);
					if(c!=null){
						c.finish();
						list.add(c);
					}
					currentClade.clear();
				}
				//Always add current line to collection
				currentClade.add(line);
			}

			//Process final clade if any lines remain
			if(currentClade.size()>1){
				Clade c=Clade.parseCladeFlex(currentClade, lp);
				if(c!=null){
					c.finish();
					list.add(c);
				}
			}

			if(verbose2){System.err.println("DEBUG: parseStandardCladeFormat() parsed " + list.size() + " total clades");}
			return list;
		}

		/**
		 * Parse PreClade v2.0 format - optimized with byte[] and LineParser1.
		 * PreClade format contains 7 lines per sequence (header, name, 5 k-mer count lines).
		 */
		private ArrayList<Clade> parsePreCladeFormat(LineParser1 newlineParser){
			ArrayList<Clade> list=new ArrayList<Clade>();

			try {
				int term=0;

				//Skip the header line if present
				if(term<newlineParser.terms() && newlineParser.termStartsWith("//PreClade", term)){
					term++; //Skip the header
				}

				//Parse entries that start with #
				while(term<newlineParser.terms()){
					//Skip empty lines
					if(newlineParser.length(term)==0){
						term++;
						continue;
					}

					//Look for entry separator
					if(newlineParser.termEquals("#", term)){
						//Start of a PreClade entry - must have exactly 6 more lines
						if(term+6>=newlineParser.terms()){
							if(verbose2){
								System.err.println("ERROR: Incomplete PreClade v2.0 entry - need exactly 6 lines after #");
							}
							break;
						}

						//Extract the 6 byte[] lines after #
						byte[] nameLine=newlineParser.parseByteArray(term+1);     //Sequence name
						byte[] line1=newlineParser.parseByteArray(term+2);        //1-mers (5 values)
						byte[] line2=newlineParser.parseByteArray(term+3);        //2-mers (16 values)
						byte[] line3=newlineParser.parseByteArray(term+4);        //3-mers (64 values)
						byte[] line4=newlineParser.parseByteArray(term+5);        //4-mers (256 values)
						byte[] line5=newlineParser.parseByteArray(term+6);        //5-mers (1024 values)

						//Parse this PreClade entry using byte[] parsing
						Clade c=parsePreCladeV2Entry(nameLine, line1, line2, line3, line4, line5);
						if(c!=null){
							list.add(c);
						}

						//Move to next potential record
						term+=7; //Skip the # and 6 data lines
					} else {
						//Skip non-separator lines (shouldn't happen in valid format)
						term++;
					}
				}

			} catch (Exception e) {
				if(verbose2){
					System.err.println("ERROR parsing PreClade v2.0 format: " + e.getMessage());
					e.printStackTrace();
				}
			}

			if(verbose2){System.err.println("DEBUG: parsePreCladeFormat() parsed " + list.size() + " PreClade v2.0 entries");}
			return list;
		}

		/**
		 * Parse a single PreClade v2.0 entry - optimized with byte[] and LineParser1.
		 * Uses LineParser1.parseLongArray() which automatically detects comma delimiter.
		 */
		private Clade parsePreCladeV2Entry(byte[] nameLine, byte[] line1, byte[] line2,
				byte[] line3, byte[] line4, byte[] line5) {
			try {
				//Parse name from byte[] - only String we need
				String name=new String(nameLine).trim();

				//Use LineParser1 to parse comma-delimited count lines
				LineParser1 lp=new LineParser1(',');

				//Build k-mer counts array [1-5]
				long[][] counts=new long[6][]; //Index 0 unused, 1-5 for k=1 through k=5

				//Parse each k-mer line using LineParser1.parseLongArray()
				lp.set(line1);
				counts[1]=lp.parseLongArray(0);  //1-mers (5 values)

				lp.set(line2);
				counts[2]=lp.parseLongArray(0);  //2-mers (16 values)

				lp.set(line3);
				counts[3]=lp.parseLongArray(0);  //3-mers (64 values)

				lp.set(line4);
				counts[4]=lp.parseLongArray(0);  //4-mers (256 values)

				lp.set(line5);
				counts[5]=lp.parseLongArray(0);  //5-mers (1024 values)

				//Use byte[]-optimized PreClade constructor
				PreClade preClade=new PreClade(name, counts);
				return preClade.toClade();

			} catch (Exception e) {
				if(verbose2){
					System.err.println("ERROR parsing PreClade v2.0 entry: " + e.getMessage());
					e.printStackTrace();
				}
				return null;
			}
		}

		/**
		 * Format classification results for output.
		 * Supports both HUMAN and MACHINE formats.
		 */
		void formatResults(Clade query, ArrayList<Comparison> results, ByteBuilder bb, CladeContext ctx, int queryNumber){
			//Filter out null comparisons
			ArrayList<Comparison> validResults=new ArrayList<>();
			for(Comparison comp : results) {
				if(comp!=null && comp.ref!=null) {
					validResults.add(comp);
				}
			}

			if(ctx.format==CladeSearcher.MACHINE){
				//[clade/Comparison#001 RESOLUTION] The server PINS its machine layout: appendResultMachine(false,...)
				//below hardcodes printQTID=false (and adds no entropy column), so server responses always have the
				//fixed no-QTID column set -- SendClade's hardcoded Comparison(String,lp) column parser is safe against
				//the server precisely because the server never varies these columns. RESIDUAL (documented, flag Brian):
				//ctx.printQTID is IGNORED here even though usage() advertises printqtid={t|f}; and CladeSearcher
				//serverMode prepends machineHeader(printQTID) -- so quickclade "server=.. qtid=t" yields a header that
				//declares a QTID column the server's rows lack (header/row column mismatch). Defensible (the server
				//can't know a query's true taxID, so always-false is correct) but then printqtid should not be
				//advertised/headered in serverMode. -> #001 (DOC).
				bb.append("#Query").append(queryNumber).append('\n');
				int totalCount=0;
				for(Comparison comp : validResults){
					if(totalCount>=ctx.hits || totalCount>=ctx.caprecords){break;}
					comp.appendResultMachine(false, bb); bb.nl();
					totalCount++;
				}
			}else{
				bb.append("Query: ").append(query.name).nl();
				bb.append("GC: ").append(String.format("%.3f", query.gc)).nl();
				bb.append("Bases: ").append(query.monomerSum()).nl();
				bb.append("Contigs: ").append(query.contigs).nl();
				bb.nl();

				int hitNum=0;
				for(Comparison comp : validResults){
					if(hitNum>=ctx.hits || hitNum>=ctx.caprecords){break;}
					comp.appendResultHuman(bb, hitNum); bb.nl().nl();
					hitNum++;
				}
			}
		}
	}

	/**
	 * Handles FetchClade requests - fetches Clade file by taxID or organism name.
	 * Format: //FetchClade\nE.coli\nH.sapiens\n562
	 * Returns Clade file data for requested organisms.
	 */
	class FetchCladeHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			String address=t.getRemoteAddress().toString();
			if(!hasPermission(t, address)){return;}

			ByteBuilder request=getRequest(t);
			byte[] response=getResponse(request);
			reply(t, response, 200);
		}

		/**
		 * Process FetchClade request and return Clade file data.
		 * TODO: Implementation pending - returns null stub for now.
		 */
		byte[] getResponse(ByteBuilder request) {
			//Comprehension: this (and FetchSSU/CompareSSU getResponse) is an UNIMPLEMENTED stub returning null. The
			//UniversalHandler switch routes here, sees null, and replies 500 "Handler returned null response" -- a
			//graceful not-yet-implemented response, not a crash. (Also note: these handlers' own handle() methods are
			//dead -- routing goes through UniversalHandler.getResponse, not via per-handler server.createContext.)
			//TODO: Parse taxID/organism names from request
			//TODO: Lookup Clade objects from index
			//TODO: Format as Clade file
			return null; //Stub
		}
	}

	/**
	 * Handles FetchSSU requests - fetches 16S/18S sequences by taxID or organism name.
	 * Format: //FetchSSU\nE.coli\nH.sapiens\n562
	 * Returns FASTA format SSU sequences.
	 */
	class FetchSSUHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			String address=t.getRemoteAddress().toString();
			if(!hasPermission(t, address)){return;}

			ByteBuilder request=getRequest(t);
			byte[] response=getResponse(request);
			reply(t, response, 200);
		}

		/**
		 * Process FetchSSU request and return FASTA sequences.
		 * TODO: Implementation pending - returns null stub for now.
		 */
		byte[] getResponse(ByteBuilder request) {
			//TODO: Parse taxID/organism names from request
			//TODO: Lookup Clade objects from index
			//TODO: Extract r16S or r18S sequences
			//TODO: Format as FASTA
			return null; //Stub
		}
	}

	/**
	 * Handles CompareSSU requests - aligns query SSU to reference and finds best match.
	 * Format: //CompareSSU\n>query\nACGT...
	 * Returns alignment results.
	 */
	class CompareSSUHandler implements HttpHandler {

		@Override
		public void handle(HttpExchange t) throws IOException {
			String address=t.getRemoteAddress().toString();
			if(!hasPermission(t, address)){return;}

			ByteBuilder request=getRequest(t);
			byte[] response=getResponse(request);
			reply(t, response, 200);
		}

		/**
		 * Process CompareSSU request and return alignment results.
		 * TODO: Implementation pending - returns null stub for now.
		 */
		byte[] getResponse(ByteBuilder request) {
			//TODO: Parse query SSU sequence
			//TODO: Align against reference SSUs
			//TODO: Find best matches
			//TODO: Format results
			return null; //Stub
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Helper Methods         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Check if requester has permission to access server.
	 * Sends 403 response if permission denied.
	 */
	private static boolean hasPermission(HttpExchange t, String address) {
		if(addressPrefix!=null && !address.startsWith(addressPrefix)){
			if(!address.startsWith("/127.0.0.1")){
				String response="Access denied from "+address;
				reply(t, response.getBytes(), 403);
				return false;
			}
		}
		return true;
	}

	/**
	 * Read request body from HttpExchange into ByteBuilder.
	 */
	private static final ByteBuilder getRequest(HttpExchange t) {
		//Read request body
		if(verbose2){System.err.println("[" + new Date() + "] Reading request body...");}
		if(verbose){outstream.println("Reading request body...");}
		InputStream is=t.getRequestBody();
		ByteBuilder bb=new ByteBuilder();
		byte[] buffer=new byte[8192];
		int len;
		int totalBytes=0;
		try{
			while((len=is.read(buffer))!=-1){
				bb.append(buffer, 0, len);
				totalBytes+=len;
			}
			is.close();
		}catch(IOException e){
			e.printStackTrace();
			return null;
		}
		if(verbose2){System.err.println("[" + new Date() + "] Read " + totalBytes + " bytes from request body");}
		if(verbose){outstream.println("Read "+bb.length()+" bytes from body");}
		return bb;
	}

	/**
	 * Send reply to client.
	 */
	private static final void reply(HttpExchange t, byte[] response, int code) {
		ServerTools.reply(response, "text/plain", t, verbose2, code, true);
	}

	/**
	 * Detect request type from message body format.
	 * Checks header line for format markers.
	 */
	private static final int queryType(ByteBuilder data) {
		if(data==null || data.length()<1) {return INVALID;}
		if(!data.startsWith("//") || data.startsWith("//Clade")) {return CLADE;}
		if(data.startsWith("//PreClade")) {return PRECLADE;}
		if(data.startsWith("//FetchClade")) {return FETCH_CLADE;}
		if(data.startsWith("//FetchSSU")) {return FETCH_SSU;}
		if(data.startsWith("//CompareSSU")) {return COMPARE_SSU;}
		if(data.startsWith("//BucketSize")) {return BUCKET_SIZE;}
		return INVALID;
	}

	/**
	 * Generate usage/help information.
	 */
	private String usage(){
		StringBuilder sb=new StringBuilder();
		sb.append("CladeServer - Taxonomic Classification Server\n\n");
		sb.append("Supported request types:\n");
		sb.append("  Standard Clade format - Taxonomic classification\n");
		sb.append("  //PreClade - Privacy-preserving classification\n");
		sb.append("  //FetchClade - Fetch Clade file by taxID/organism\n");
		sb.append("  //FetchSSU - Fetch 16S/18S sequence by taxID/organism\n");
		sb.append("  //CompareSSU - Align query SSU to references\n");
		sb.append("  //BucketSize - Preferred sketch bucket count (POST marker; also GET /bucketsize)\n\n");
		sb.append("Parameters in URL: /format=oneline/hits=5/\n");
		sb.append("  format={human|oneline} - Output format\n");
		sb.append("  hits=<int> - Number of results per query\n");
		sb.append("  printqtid={t|f} - Print query TaxID\n");//[clade/CladeServer#001 DOC] advertised but IGNORED by formatResults (machine rows hardcode printQTID=false); see the formatResults note.
		sb.append("  banself={t|f} - Ban self-matches\n");
		sb.append("  bandupes={t|f} - Ban duplicate matches\n");
		sb.append("  heap=<int> - Heap size for comparisons\n");
		sb.append("\nCapability endpoints (GET):\n");
		sb.append("  /bucketsize - Preferred sketch bucket count, as a single integer\n");
		sb.append("  /stats - Server statistics\n");
		return sb.toString();
	}

	/**
	 * Log query information for monitoring.
	 */
	static void logQuery(HttpExchange t, String type, long nanos, String response){
		queryCount.incrementAndGet();

		if(verbose){
			ByteBuilder bb=new ByteBuilder();
			bb.append("[").append(new Date().toString()).append("] ");
			bb.append(t.getRemoteAddress().toString()).append(" ");
			if(type!=null){bb.append(type).append(" ");}
			bb.append(String.format("%.3f", nanos/1000000.0)).append("ms");
			if(response!=null && response.length()<100){
				bb.append(" response: ").append(response.trim());
			}
			outstream.println(bb);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Fields             ----------------*/
	/*--------------------------------------------------------------*/

	/** HTTP server instance */
	private HttpServer server;

	/** Input file (alternative to ref) */
	private String in=null;

	/** Server start time */
	private long serverStartTime;

	/** Permanent handler instances */
	private CladeClassificationHandler cladeClassificationHandler;
	private FetchCladeHandler fetchCladeHandler;
	private FetchSSUHandler fetchSSUHandler;
	private CompareSSUHandler compareSSUHandler;

	/*--------------------------------------------------------------*/
	/*----------------        Final Fields          ----------------*/
	/*--------------------------------------------------------------*/

	/** Server port */
	private final int port;

	/** Code required to shut down server */
	private final String killCode;

	/*--------------------------------------------------------------*/
	/*----------------        Static Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary output stream */
	private static PrintStream outstream;

	/** Display verbose output */
	private static boolean verbose=false;
	/** Display extra verbose output */
	private static boolean verbose2=false;

	/** Required address prefix */
	private static String addressPrefix;
	private String taxonomyRelease;

	/** Reference clade index */
	private static CladeIndex index;

	/** Bucket count of the loaded sketch DB, advertised by the /bucketsize capability endpoint so a client
	 *  can build (or downsample) its query sketches to this resolution before sending. */
	private static int sketchBuckets=Clade.DDL_BUCKETS;

	/** Query counters */
	private static final AtomicLong queryCount=new AtomicLong();
	private static final AtomicLong cladeQueries=new AtomicLong();
	private static final AtomicLong iconQueries=new AtomicLong();

	/** Request type constants */
	private static final int INVALID=0, CLADE=1, PRECLADE=2, FETCH_CLADE=3, COMPARE_SSU=4, FETCH_SSU=5, BUCKET_SIZE=6;
}
