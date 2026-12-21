package ddl;

import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.net.BindException;
import java.net.InetSocketAddress;
import java.util.ArrayList;
import java.util.StringJoiner;
import java.util.concurrent.Executors;
import java.util.concurrent.atomic.AtomicLong;

import com.sun.net.httpserver.HttpExchange;
import com.sun.net.httpserver.HttpHandler;
import com.sun.net.httpserver.HttpServer;

import java.util.HashMap;

import bin.GeneTools;
import cardinality.DynamicDemiLog;
import fileIO.FileFormat;
import idaligner.QuantumAligner;
import parse.Parse;
import prok.ProkObject;
import server.ServerTools;
import shared.Resources;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.Read;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.IntList;

/**
 * Persistent HTTP server for SSU (16S/18S) and ITS classification.
 * Preloads 312k DDL reference sketches and inverted index at startup,
 * then serves classification queries over HTTP.
 *
 * Modeled after CladeServer. Body-prefix routing:
 *   //JSON\n  — request JSON output (strip, then check next prefix)
 *   //Call\n  — gene-calling mode (strip, remaining body is genome FASTA)
 *   //Status  — health check
 *   (default) — raw FASTA, SSU compare mode
 *
 * @author Chloe, Brian Bushnell
 * @date May 20, 2026
 */
public class SSUServer {

	public static void main(String[] args){
		Timer t=new Timer();
		SSUServer server=new SSUServer(args);
		server.loadReferences();
		t.stop();
		System.err.println("References loaded in "+t);
		server.startServer();
	}

	/*--------------------------------------------------------------*/
	/*----------------        Constructor           ----------------*/
	/*--------------------------------------------------------------*/

	public SSUServer(String[] args){
		Read.U_TO_T=true;
		for(int i=0; i<args.length; i++){
			String[] split=Parse.splitOnFirst(args[i], '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(a.equals("port")){port=Integer.parseInt(b);}
			else if(a.equals("kill") || a.equals("killcode")){killCode=b;}
			else if(a.equals("prefix") || a.equals("addressprefix")){addressPrefix=b;}
			else if(a.equals("domain")){domain=b;}
			else if(a.equals("ref")){refFile=b;}
			else if(a.equals("ref16s") || a.equals("ref16")){ref16sFile=b;}
			else if(a.equals("ref18s") || a.equals("ref18")){ref18sFile=b;}
			else if(a.equals("k")){k=Integer.parseInt(b);}
			else if(a.equals("exponent") || a.equals("ebits")){
				exponent=Integer.parseInt(b);
				DynamicDemiLog.setExponent(exponent);
			}
			else if(a.equals("buckets")){buckets=Integer.parseInt(b);}
			else if(a.equals("csr") || a.equals("ddlcsr") || a.equals("packedindex")){DDLIndexBase.USE_CSR=Parse.parseBoolean(b);}
			else if(a.equals("csr2") || a.equals("index2") || a.equals("packed2")){DDLIndexBase.USE_CSR2=Parse.parseBoolean(b);}
			else if(a.equals("records") || a.equals("maxrecords")){maxRecords=Integer.parseInt(b);}
			else if(a.equals("minhits")){minHits=Integer.parseInt(b);}
			else if(a.equals("buffer")){buffer=Integer.parseInt(b);}
			else if(a.equals("maxsize")){maxSize=Long.parseLong(b);}
			else if(a.equals("t") || a.equals("threads")){threads=Integer.parseInt(b);}
			else if(a.equals("verbose")){verbose=true;}
			else if(a.equals("verbose2")){verbose2=true; verbose=true;}
		}
		if(threads<1){throw new IllegalArgumentException("SSUServer threads must be positive: "+threads);}
		DynamicDemiLog.setExponent(exponent);
	}

	/*--------------------------------------------------------------*/
	/*----------------      Reference Loading       ----------------*/
	/*--------------------------------------------------------------*/

	private void loadReferences(){
		System.err.println("SSUServer starting on port "+port+"  k="+k
			+"  exponent="+DynamicDemiLog.exponentBits()+"  buckets="+buckets);

		if(!DynamicDemiLog.blacklistExists()){
			String blPath=dna.Data.findPath("?riboDDLBlacklist.fa.gz", false);
			if(blPath!=null){DynamicDemiLog.loadBlacklist(blPath, k);}
		}

		if(refFile==null && ref16sFile==null && ref18sFile==null){
			refFile=Resources.find("?riboSketchDDL.tsv.gz");
		}
		if(refFile==null && ref16sFile==null && ref18sFile==null){
			System.err.println("ERROR: Required resource not found: riboSketchDDL.tsv.gz");
			System.err.println("Download it from:");
			System.err.println("  https://sourceforge.net/projects/bbmap/files/Resources/");
			System.err.println("Place it in BBTools/resources/ and try again.");
			System.exit(1);
		}

		ProkObject.callCDS=false;
		ProkObject.calltRNA=false;
		ProkObject.call23S=false;
		ProkObject.call5S=false;

		maps=DDLSSULoader.loadSSUMapsDefaults();
		mapITS=DDLSSULoader.loadITSMapDefault();

		try(ModelLoader model=new ModelLoader(GeneTools::loadPGM)){
			model.start();
			loadReferenceIndex();
		}
		System.err.println("PGM model loaded.");
		nRefs=refs.size();
		buildLookupMaps();
		startTime=System.currentTimeMillis();
	}

	private void loadReferenceIndex(){
		map.IntObjectMap<byte[]> map16=maps[0], map18=maps[1];
		if(ref16sFile!=null || ref18sFile!=null){
			refs=new ArrayList<>();
			DDLSSULoader.addRiboReferences(refs,ref16sFile,k,threads,map16,DDLRecord.RIBO_16S);
			DDLSSULoader.addRiboReferences(refs,ref18sFile,k,threads,map18,DDLRecord.RIBO_18S);
		}else{
			System.err.println("Loading references from "+refFile+"...");
			refs=DDLLoaderMT.loadFile(refFile, k, threads);
			int a16=0, a18=0, aITS=0;
			for(DDLRecord rec : refs){
				if(rec.taxID<=0){continue;}
				boolean isITS=(rec.filename!=null && (rec.filename.contains("its") || rec.filename.contains("ITS")));
				boolean is16S=(rec.filename!=null && rec.filename.contains("16S"));
				boolean is18S=(rec.filename!=null && rec.filename.contains("18S"));
				if(isITS && mapITS!=null){
					byte[] seq=mapITS.get(rec.taxID);
					if(seq!=null){rec.rITS=seq; aITS++;}
				}else if(is16S && map16!=null){
					byte[] seq=map16.get(rec.taxID);
					if(seq!=null){rec.r16S=seq; a16++;}
				}else if(is18S && map18!=null){
					byte[] seq=map18.get(rec.taxID);
					if(seq!=null){rec.r18S=seq; a18++;}
				}else if(map16!=null){
					byte[] seq=map16.get(rec.taxID);
					if(seq!=null){rec.r16S=seq; a16++;}
					else if(map18!=null){
						seq=map18.get(rec.taxID);
						if(seq!=null){rec.r18S=seq; a18++;}
					}
				}
			}
			System.err.println("Attached "+a16+" 16S, "+a18+" 18S, "+aITS+" ITS sequences to "+refs.size()+" refs.");
		}

		System.err.println("Total: "+refs.size()+" reference SSU DDLs.");
		if(refs.isEmpty()){
			StringJoiner paths=new StringJoiner(", ");
			if(ref16sFile==null && ref18sFile==null){paths.add(refFile);}
			if(ref16sFile!=null){paths.add(ref16sFile);}
			if(ref18sFile!=null){paths.add(ref18sFile);}
			throw new IllegalArgumentException("No reference sketches loaded from "+paths);
		}

		index=DDLIndexBase.create(refs.get(0).ddl.buckets);
		index.addAll(refs, threads);
		System.err.println("Built inverted index.");

		consensus16S=load16SConsensus();
		consensus18S=load18SConsensus();
	}

	/** Waits for the parallel model load on both successful and failed reference startup. */
	private static final class ModelLoader extends Thread implements AutoCloseable{
		private Throwable failure;

		ModelLoader(Runnable load){
			super(load,"SSUServer-model-loader");
			setDaemon(true);
			setUncaughtExceptionHandler((t,cause)->failure=cause);
		}

		@Override public void close(){
			InterruptedException interrupted=null;
			while(isAlive()){
				try{join();}
				catch(InterruptedException e){interrupted=e;}
			}
			if(interrupted!=null){Thread.currentThread().interrupt();}
			if(failure!=null){throw new IllegalStateException("Could not load SSUServer PGM",failure);}
			if(Thread.currentThread().isInterrupted()){
				throw new IllegalStateException("Interrupted while loading SSUServer PGM",interrupted);
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Server Startup         ----------------*/
	/*--------------------------------------------------------------*/

	private void startServer(){
		for(int attempt=0; attempt<100; attempt++){
			try{
				InetSocketAddress isa=new InetSocketAddress(port);
				httpServer=HttpServer.create(isa, 0);
				break;
			}catch(BindException e){
				System.err.println("Port "+port+" in use, retrying in 2s... (attempt "+(attempt+1)+")");
				try{Thread.sleep(2000);}catch(InterruptedException ie){}
			}catch(IOException e){
				throw new RuntimeException(e);
			}
		}
		if(httpServer==null){
			System.err.println("ERROR: Could not bind to port "+port+" after 100 attempts.");
			System.exit(1);
		}

		int handlerThreads=Tools.max(2, threads);
		httpServer.setExecutor(Executors.newFixedThreadPool(handlerThreads));
		httpServer.createContext("/", new UniversalHandler());
		httpServer.createContext("/kill", new KillHandler());
		httpServer.start();
		System.err.println("SSUServer ready on port "+port+" with "+nRefs+" references, "
			+handlerThreads+" handler threads.");
	}

	/*--------------------------------------------------------------*/
	/*----------------      Universal Handler       ----------------*/
	/*--------------------------------------------------------------*/

	private class UniversalHandler implements HttpHandler {
		@Override
		public void handle(HttpExchange t) throws IOException {
			if("OPTIONS".equalsIgnoreCase(t.getRequestMethod())){
				addCorsHeaders(t);
				t.sendResponseHeaders(204, -1);
				t.close();
				return;
			}
			if("GET".equalsIgnoreCase(t.getRequestMethod())){
				addCorsHeaders(t);
				byte[] usage=usageString().getBytes();
				t.sendResponseHeaders(200, usage.length);
				OutputStream os=t.getResponseBody();
				os.write(usage);
				os.close();
				t.close();
				return;
			}
			if(!hasPermission(t)){return;}

			ByteBuilder request=getRequest(t);
			if(request==null){
				reply(t, "# ERROR: Failed to read request body\n".getBytes(), 400);
				return;
			}
			if(maxSize>0 && request.length()>maxSize){
				String msg="{\"error\":\"Input exceeds maximum size of "+maxSize+" bytes\"}";
				reply(t, msg.getBytes(), 413);
				return;
			}

			queryCount.incrementAndGet();
			long tStart=System.nanoTime();

			try{
				byte[] response=getResponse(request);
				long elapsed=System.nanoTime()-tStart;
				if(verbose){
					System.err.println("Query from "+t.getRemoteAddress()
						+" size="+request.length()+" elapsed="+String.format("%.3f", elapsed*1e-9)+"s");
				}
				reply(t, response, 200);
			}catch(Exception e){
				e.printStackTrace();
				String msg="{\"error\":\"Internal server error: "+e.getMessage()+"\"}";
				reply(t, msg.getBytes(), 500);
			}
		}

		private byte[] getResponse(ByteBuilder request){
			boolean jsonOutput=false;
			boolean callMode=false;
			int reqRecords=maxRecords;
			int reqMinHits=minHits;
			int reqBuffer=buffer;
			String lookupName=null;
			int lookupTid=-1;
			int typeMask=0;
			String literal=null;
			String filename="http_query";

			String body=request.toString();
			if(body.startsWith("//JSON\n")){
				jsonOutput=true;
				body=body.substring(7);
			}
			if(body.startsWith("//Call\n")){
				callMode=true;
				body=body.substring(7);
			}
			if(body.startsWith("//Status")){
				return statusResponse().getBytes();
			}

			DDLFormatter formatter=makeFormatter(jsonOutput);

			while(body.startsWith("//")){
				int nl=body.indexOf('\n');
				String line;
				if(nl<0){
					line=body.substring(2);
					body="";
				}else{
					line=body.substring(2, nl);
					body=body.substring(nl+1);
				}
				String lc=line.toLowerCase();
				if(lc.equals("json")){jsonOutput=true; formatter.format=DDLFormatter.FORMAT_JSON; continue;}
				if(lc.equals("call")){callMode=true; continue;}
				if(lc.startsWith("status")){return statusResponse().getBytes();}
				if(lc.equals("its")){typeMask|=FLAG_ITS; continue;}
				if(lc.equals("16s")){typeMask|=FLAG_16S; continue;}
				if(lc.equals("18s")){typeMask|=FLAG_18S; continue;}
				if(lc.equals("ssu")){typeMask|=FLAG_SSU; continue;}
				String[] split=line.split("=", 2);
				if(split.length!=2){continue;}
				String a=split[0].toLowerCase();
				String b=split[1];
				if(formatter.parse(line, a, b)){/* handled */}
				else if(a.equals("records") || a.equals("maxrecords")){reqRecords=Integer.parseInt(b);}
				else if(a.equals("minhits")){reqMinHits=Integer.parseInt(b);}
				else if(a.equals("buffer")){reqBuffer=Integer.parseInt(b);}
				else if(a.equals("name") || a.equals("organism")){lookupName=b;}
				else if(a.equals("tid") || a.equals("taxid")){lookupTid=Integer.parseInt(b);}
				else if(a.equals("literal") || a.equals("seq")){literal=b;}
				else if(a.equals("rtype") || a.equals("ribotype") || a.equals("filtertype")){
					String t=b.toLowerCase();
					if(t.equals("its")){typeMask|=FLAG_ITS;}
					else if(t.equals("16s")){typeMask|=FLAG_16S;}
					else if(t.equals("18s")){typeMask|=FLAG_18S;}
					else if(t.equals("ssu")){typeMask|=FLAG_SSU;}
				}
				else if(a.equals("filename") || a.equals("file")){filename=b;}
			}

			if(lookupName!=null || lookupTid>=0){
				return processLookup(lookupName, lookupTid, typeMask, formatter, jsonOutput);
			}

			ArrayList<DDLRecord> queries;
			if(literal!=null){
				queries=processLiteral(literal, filename);
			}else if(callMode){
				queries=processCallMode(body, filename);
			}else{
				queries=processSSUMode(body, filename);
			}

			if(queries.isEmpty()){
				return DDLFormatter.emptySSUReport(jsonOutput).getBytes(java.nio.charset.StandardCharsets.US_ASCII);
			}

			return compareAndFormat(queries, formatter, jsonOutput, reqRecords, reqMinHits, reqBuffer);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Kill Handler          ----------------*/
	/*--------------------------------------------------------------*/

	private class KillHandler implements HttpHandler {
		@Override
		public void handle(HttpExchange t) throws IOException {
			String path=t.getRequestURI().getPath();
			String code=path.substring(path.lastIndexOf('/')+1);
			if(killCode!=null && killCode.equals(code)){
				reply(t, "SSUServer shutting down.\n".getBytes(), 200);
				System.err.println("Kill code received. Shutting down.");
				httpServer.stop(1);
				System.exit(0);
			}else{
				reply(t, "Invalid kill code.\n".getBytes(), 403);
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Query Processing       ----------------*/
	/*--------------------------------------------------------------*/

	private ArrayList<DDLRecord> processSSUMode(String fastaBody, String filename){
		QuantumAligner aligner=new QuantumAligner();
		ArrayList<DDLRecord> queries=new ArrayList<>();

		String[] lines=fastaBody.split("\n");
		StringBuilder seqBuilder=new StringBuilder();
		String currentName=null;

		for(String line : lines){
			line=line.trim();
			if(line.startsWith(">")){
				if(currentName!=null && seqBuilder.length()>0){
					DDLRecord rec=makeSSURecord(currentName, seqBuilder.toString(), aligner, filename);
					if(rec!=null){queries.add(rec);}
				}
				currentName=line.substring(1).trim();
				seqBuilder.setLength(0);
			}else if(!line.isEmpty()){
				seqBuilder.append(line);
			}
		}
		if(currentName!=null && seqBuilder.length()>0){
			DDLRecord rec=makeSSURecord(currentName, seqBuilder.toString(), aligner, filename);
			if(rec!=null){queries.add(rec);}
		}
		return queries;
	}

	private ArrayList<DDLRecord> processLiteral(String seq, String filename){
		QuantumAligner aligner=new QuantumAligner();
		ArrayList<DDLRecord> queries=new ArrayList<>();
		DDLRecord rec=makeSSURecord("literal", seq, aligner, filename);
		if(rec!=null){queries.add(rec);}
		return queries;
	}

	private DDLRecord makeSSURecord(String name, String seqStr, QuantumAligner aligner, String filename){
		byte[] bases=seqStr.getBytes();
		if(bases.length<50){return null;}
		float id16=(consensus16S!=null ? aligner.align(bases, consensus16S) : 0);
		float id18=(consensus18S!=null ? aligner.align(bases, consensus18S) : 0);
		float uBest=Tools.max(id16, id18);

		String contigName=name;
		int ssuStart=0;
		byte ssuStrand=(byte)'+';
		int colonIdx=name.lastIndexOf(':');
		if(colonIdx>0 && colonIdx<name.length()-1){
			String suffix=name.substring(colonIdx+1);
			char lastChar=suffix.charAt(suffix.length()-1);
			if(lastChar=='+' || lastChar=='-'){
				try{
					ssuStart=Integer.parseInt(suffix.substring(0, suffix.length()-1));
					ssuStrand=(byte)lastChar;
					contigName=name.substring(0, colonIdx);
				}catch(NumberFormatException e){}
			}
		}

		DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, 12345L, 0f, true);
		Read r=new Read(bases, null, name, 0);
		ddl.hash(r);
		DDLRecord rec=new DDLRecord(ddl, -1, -1, name);
		rec.bases=bases.length;
		rec.contigs=1;
		rec.cardinality=ddl.cardinality();
		rec.filename=filename;
		rec.contigName=contigName;
		rec.ssuStart=ssuStart;
		rec.ssuStrand=ssuStrand;
		if(uBest>=SSU_CONFIDENT){
			if(id16>=id18){rec.r16S=bases;}else{rec.r18S=bases;}
		}else if(uBest<ITS_CEILING){
			rec.rITS=bases;
		}else{
			rec.r16S=bases; rec.r18S=bases; rec.rITS=bases;
		}
		return rec;
	}

	private ArrayList<DDLRecord> processCallMode(String fastaBody, String filename){
		ArrayList<Read> reads=ServerTools.parseFastaBody(fastaBody);
		ArrayList<SSURecord> ssus=DDLQueryLoaderSF.findAllSSU(reads, filename, MIN_GENE_CALL_LENGTH);
		ArrayList<DDLRecord> queries=new ArrayList<>();
		for(SSURecord ssu : ssus){
			String cname=ssu.contigName;
			if(cname!=null && cname.indexOf(' ')>0){cname=cname.substring(0, cname.indexOf(' '));}
			Read r=new Read(ssu.bases, null, cname+":"+ssu.start+(char)ssu.strand, 0);
			DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, 12345L, 0f, true);
			ddl.hash(r);
			DDLRecord rec=new DDLRecord(ddl, -1, -1, r.id);
			rec.bases=ssu.bases.length;
			rec.contigs=1;
			rec.cardinality=ddl.cardinality();
			rec.filename=filename;
			rec.contigName=cname;
			rec.ssuStart=ssu.start;
			rec.ssuStrand=ssu.strand;
			if(ssu.is16S()){rec.r16S=ssu.bases;}else{rec.r18S=ssu.bases;}
			queries.add(rec);
		}
		return queries;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Lookup Mode           ----------------*/
	/*--------------------------------------------------------------*/

	private void buildLookupMaps(){
		fullNameMap=new HashMap<>();
		abbrNameMap=new HashMap<>();
		tidMap=new HashMap<>();
		for(int i=0; i<refs.size(); i++){
			DDLRecord rec=refs.get(i);
			if(rec.taxID>0){tidMap.computeIfAbsent(rec.taxID, x -> new IntList(1)).add(i);}
			if(rec.name==null){continue;}
			String full=rec.name.toLowerCase().replace(' ', '_');
			fullNameMap.computeIfAbsent(full, x -> new IntList(1)).add(i);
			String abbr=abbreviate(rec.name);
			if(abbr!=null){abbrNameMap.computeIfAbsent(abbr, x -> new IntList(1)).add(i);}
		}
		System.err.println("Built lookup maps: "+fullNameMap.size()+" names, "
			+abbrNameMap.size()+" abbreviated, "+tidMap.size()+" TIDs.");
	}

	private byte[] processLookup(String lookupName, int lookupTid,
			int typeMask, DDLFormatter formatter, boolean jsonOutput){
		IntList results=new IntList(4);
		if(lookupTid>=0){
			IntList matches=tidMap.get(lookupTid);
			if(matches!=null){results.addAll(matches);}
		}else{
			String key=lookupName.toLowerCase().replace(' ', '_');
			IntList matches=fullNameMap.get(key);
			if(matches==null){matches=abbrNameMap.get(key);}
			if(matches!=null){
				results.addAll(matches);
			}else{
				for(java.util.Map.Entry<String, IntList> e : fullNameMap.entrySet()){
					if(e.getKey().startsWith(key)){results.addAll(e.getValue());}
				}
			}
		}
		if(typeMask!=0){
			int kept=0;
			for(int i=0; i<results.size; i++){
				int ordinal=results.get(i);
				if((typeMask&riboFlag(refs.get(ordinal).reportedRiboType()))!=0){results.array[kept++]=ordinal;}
			}
			results.setSize(kept);
		}

		ByteBuilder bb=new ByteBuilder();
		if(jsonOutput){
			bb.append("{\"lookup\":true,\"ref_count\":").append(nRefs);
			bb.append(",\"match_count\":").append(results.size());
			bb.append(",\"results\":[");
			for(int i=0; i<results.size(); i++){
				int ordinal=results.get(i);
				DDLRecord rec=refs.get(ordinal);
				if(i>0){bb.append(',');}
				bb.append('\n').append("  {");
				bb.append("\"TaxID\":").append(rec.taxID);
				bb.append(",\"Type\":\"").append(DDLRecord.riboName(rec.reportedRiboType())).append('"');
				bb.append(",\"Name\":\""); ServerTools.escapeJson(bb, rec.name!=null ? rec.name : "-"); bb.append('"');
				if(formatter.printLineage){
					bb.append(",\"Lineage\":\""); ServerTools.escapeJson(bb, rec.lineage!=null ? rec.lineage : "-"); bb.append('"');
				}
				String seq=DDLFormatter.seqString(rec);
				bb.append(",\"Sequence\":\"").append(seq).append('"');
				bb.append('}');
			}
			bb.append("\n]}");
		}else{
			bb.append("TID\tType\tName");
			if(formatter.printLineage){bb.append("\tLineage");}
			bb.append("\tSequence").nl();
			for(int i=0; i<results.size; i++){
				int ordinal=results.get(i);
				DDLRecord rec=refs.get(ordinal);
				bb.append(rec.taxID).tab();
				bb.append(DDLRecord.riboName(rec.reportedRiboType())).tab();
				bb.append(rec.name!=null ? rec.name : "-");
				if(formatter.printLineage){bb.tab().append(rec.lineage!=null ? rec.lineage : "-");}
				bb.tab().append(DDLFormatter.seqString(rec));
				bb.nl();
			}
		}
		return bb.toBytes();
	}

	private static String abbreviate(String name){
		if(name==null || name.length()<3){return null;}
		String[] parts=name.toLowerCase().split("\\s+");
		if(parts.length<2){return null;}
		return parts[0].charAt(0)+"."+parts[1];
	}

	/*--------------------------------------------------------------*/
	/*----------------    Compare and Format        ----------------*/
	/*--------------------------------------------------------------*/

	private byte[] compareAndFormat(ArrayList<DDLRecord> queries, DDLFormatter formatter, boolean jsonOutput,
			int reqRecords, int reqMinHits, int reqBuffer){
		final int nQueries=queries.size();
		@SuppressWarnings("unchecked")
		final ArrayList<DDLComparison>[] allResults=new ArrayList[nQueries];
		final AtomicLong nextQuery=new AtomicLong(0);
		final AtomicLong totalComparisons=new AtomicLong(0);

		long ts=System.nanoTime();
		int compareThreads=Tools.min(threads, nQueries);
		CompareThread[] workers=new CompareThread[compareThreads];
		for(int wi=0; wi<compareThreads; wi++){
			workers[wi]=new CompareThread(queries, refs, nextQuery, allResults,
				nQueries, nRefs, k, reqRecords, reqBuffer, reqMinHits, true, index,
				totalComparisons, true, false);
		}
		CompareThread.startAndJoin(workers, nextQuery, nQueries);
		long tCompare=System.nanoTime()-ts;

		ByteBuilder bb=new ByteBuilder();
		if(jsonOutput){
			bb.append("{\"query_count\":").append(nQueries);
			bb.append(",\"ref_count\":").append(nRefs);
			bb.append(",\"elapsed_ms\":").append((int)(tCompare/1000000));
			bb.append(",\"results\":");
			formatter.jsonStart(bb);
		}else{
			formatter.header(bb);
		}
		for(int qi=0; qi<nQueries; qi++){
			if(allResults[qi]==null){continue;}
			int rank=0;
			for(DDLComparison c : allResults[qi]){
				if(c.equal<reqMinHits){continue;}
				c.rank=++rank;
				formatter.format(c, bb);
			}
		}
		if(jsonOutput){
			formatter.jsonEnd(bb);
			bb.append('}');
		}

		return bb.toBytes();
	}

	/*--------------------------------------------------------------*/
	/*----------------        HTTP Helpers          ----------------*/
	/*--------------------------------------------------------------*/

	private ByteBuilder getRequest(HttpExchange t){
		try{
			InputStream is=t.getRequestBody();
			ByteBuilder bb=new ByteBuilder(8192);
			byte[] buf=new byte[8192];
			int len;
			while((len=is.read(buf))>0){
				bb.append(buf, 0, len);
			}
			is.close();
			return bb;
		}catch(IOException e){
			return null;
		}
	}

	private void reply(HttpExchange t, byte[] response, int code){
		try{
			addCorsHeaders(t);
			t.sendResponseHeaders(code, response.length);
			OutputStream os=t.getResponseBody();
			os.write(response);
			os.close();
			t.close();
		}catch(IOException e){
			if(verbose){e.printStackTrace();}
		}
	}

	private void addCorsHeaders(HttpExchange t){
		ServerTools.addCorsHeaders(t, domain);
	}

	private boolean hasPermission(HttpExchange t) throws IOException {
		if(addressPrefix==null){return true;}
		String address=t.getRemoteAddress().toString();
		if(address.startsWith(addressPrefix) || address.startsWith("/127.0.0.1")){return true;}
		reply(t, "Access denied.\n".getBytes(), 403);
		return false;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Formatter Setup       ----------------*/
	/*--------------------------------------------------------------*/

	private DDLFormatter makeFormatter(boolean jsonOutput){
		DDLFormatter f=new DDLFormatter();
		if(jsonOutput){f.format=DDLFormatter.FORMAT_JSON;}
		f.useAlignmentANI=true;
		f.printSSU=false;
		f.printBases=false;
		f.printCompleteness=false;
		f.printQueryName=false;
		f.printRank=true;
		f.printType=true;
		f.printQLen=true;
		f.printRLen=true;
		f.printFile=true;
		f.printContig=true;
		f.printStart=true;
		f.printStrand=true;
		return f;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Status              ----------------*/
	/*--------------------------------------------------------------*/

	private String statusResponse(){
		long uptime=(System.currentTimeMillis()-startTime)/1000;
		return "SSUServer status: OK\n"
			+"Port: "+port+"\n"
			+"References: "+nRefs+"\n"
			+"Queries served: "+queryCount.get()+"\n"
			+"Uptime: "+uptime+"s\n"
			+"Memory: "+(Runtime.getRuntime().totalMemory()/(1024*1024))+"MB\n";
	}

	private String usageString(){
		return "SSUServer — SSU (16S/18S) and ITS classification server\n"
			+"POST raw FASTA to classify SSU/ITS sequences.\n"
			+"Prefix body with //JSON\\n for JSON output.\n"
			+"Prefix body with //Call\\n for gene-calling mode.\n"
			+"Literal mode: //literal=ACGTACGT...\\n\n"
			+"Lookup mode: //name=Escherichia_coli\\n or //tid=562\\n\n"
			+"  Type filter: //rtype=its\\n or //rtype=16s\\n or //rtype=18s\\n\n"
			+"Per-request parameters as //key=value\\n prefixes:\n"
			+"  //records=10\\n  //minhits=4\\n  //lineage=t\\n  //rank=t\\n\n"
			+"  All DDLFormatter flags supported (printANI, printWKID, etc.)\n"
			+"Port: "+port+"  References: "+nRefs+"\n";
	}

	/*--------------------------------------------------------------*/
	/*----------------          Helpers             ----------------*/
	/*--------------------------------------------------------------*/

	/** Keep the server's first-reference classifier aligned with the packaged family. */
	static byte[] load16SConsensus(){
		return loadFirstSequence(new prok.FamilyResourceResolver().resolve("16S", "consensus", null).path);
	}
	/** The server keeps the same legacy first reference as the SSU classifier. */
	static byte[] load18SConsensus(){
		return loadFirstSequence(new prok.FamilyResourceResolver().legacyConsensus("euk18S").path);
	}

	private static byte[] loadFirstSequence(String path){
		String resolved=dna.Data.findPath(path);
		if(resolved==null){System.err.println("Warning: consensus file not found: "+path); return null;}
		FileFormat ff=FileFormat.testInput(resolved, FileFormat.FASTA, null, true, true);
		ArrayList<Read> reads=StreamerFactory.getReads(-1, false, ff, null, null, null);
		return (reads!=null && !reads.isEmpty()) ? reads.get(0).bases : null;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Fields             ----------------*/
	/*--------------------------------------------------------------*/

	/* Configuration */
	private int port=3070;
	private int k=19;
	private int exponent=4;
	private int buckets=128;
	private int maxRecords=5;
	int minHits(){return minHits;}

	private int minHits=SSUCompare.DEFAULT_MIN_HITS;
	private int buffer=0;
	private int threads=Shared.threads();
	private long maxSize=100*1024*1024;
	private String killCode=null;
	private String addressPrefix=null;
	private String domain=null;
	private boolean verbose=false;
	private boolean verbose2=false;

	/* Reference file paths */
	private String refFile=null;
	private String ref16sFile=null;
	private String ref18sFile=null;

	/* Preloaded state (immutable after startup) */
	private ArrayList<DDLRecord> refs;
	private DDLIndexBase index;
	private map.IntObjectMap<byte[]>[] maps;
	private map.IntObjectMap<byte[]> mapITS;
	private byte[] consensus16S;
	private byte[] consensus18S;
	private int nRefs;
	private HashMap<String, IntList> fullNameMap;
	private HashMap<String, IntList> abbrNameMap;
	private HashMap<Integer, IntList> tidMap;

	/* Server state */
	private HttpServer httpServer;
	private long startTime;
	private final AtomicLong queryCount=new AtomicLong(0);

	private static final int MIN_GENE_CALL_LENGTH=800;
	private static final float SSU_CONFIDENT=0.64f;
	private static final float ITS_CEILING=0.56f;

	private static final int FLAG_16S=1, FLAG_18S=2, FLAG_ITS=4;
	private static final int FLAG_SSU=FLAG_16S|FLAG_18S;

	private static int riboFlag(int riboType){
		switch(riboType){
			case DDLRecord.RIBO_16S: return FLAG_16S;
			case DDLRecord.RIBO_18S: return FLAG_18S;
			case DDLRecord.RIBO_ITS: return FLAG_ITS;
			default: return 0;
		}
	}
}
