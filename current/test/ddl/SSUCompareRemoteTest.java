package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.InputStream;
import java.io.PrintStream;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.zip.GZIPOutputStream;

import com.sun.net.httpserver.HttpServer;
import ddl.SSUCompare;

/** A loopback echo server lets the public client check the complete body of each query mode. */
public final class SSUCompareRemoteTest{
	public static void main(String[] args) throws Exception{
		HttpServer server=HttpServer.create(new InetSocketAddress("127.0.0.1",0),0);
		Path fasta=Files.createTempFile("ssu-remote-", ".fa");
		Path empty=Files.createTempFile("ssu-remote-empty-", ".fa");
		Path gzip=Files.createTempFile("ssu-remote-", ".fa.gz");
		AtomicInteger requests=new AtomicInteger();
		try{
			server.createContext("/findssu/", exchange->{
				requests.incrementAndGet();
				try(InputStream input=exchange.getRequestBody()){
					ByteArrayOutputStream body=new ByteArrayOutputStream();
					byte[] chunk=new byte[1024];
					for(int n;(n=input.read(chunk))!=-1;){body.write(chunk,0,n);}
					byte[] response=body.toByteArray();
					int status=200;
					if(exchange.getRequestURI().getPath().endsWith("/unavailable")){
						status=503;
						response="Reference database unavailable".getBytes(StandardCharsets.US_ASCII);
					}
					exchange.sendResponseHeaders(status,response.length);
					exchange.getResponseBody().write(response);
				}finally{exchange.close();}
			});
			server.start();
			String address="address=http://127.0.0.1:"+server.getAddress().getPort()+"/findssu/";
			Files.write(fasta,Arrays.asList(">example","ACGT"),StandardCharsets.US_ASCII);
			check(address,"//name=Example alpha=one\n","name=Example alpha=one");
			check(address,"//json\n//lineage=t\n//rtype=16S\n//rtype=18S\n//rtype=ITS\n//tid=71\n",
					"organism=unused","taxid=71","its","ssu","format=json","lineage=t");
			check(address,"//records=2\n//minhits=1\n//buffer=7\n//json\n//literal=ACGT\n",
					"literal=ACGT","records=2","minhits=1","buffer=7","rank=t","json=t");
			check(address,"//records=5\n//minhits=5\n//lineage=t\n//rank=f\n//printname=f\n//printtid=f\n//literal=ACGT\n",
					"literal=ACGT","rank=f","printname=f","printtid=f","lineage=t");
			check(address,"//records=5\n//minhits=5\n>example\nACGT\n","call=f","in="+fasta);
			check(address,"//records=5\n//minhits=5\n//qlen=f\n//sequence=t\n>example\nACGT\n",
					"call=f","in="+fasta,"qlen=f","sequence=t");
			check(address,"//records=5\n//minhits=5\n//rlen=f\n//sequence=t\n//literal=ACGT\n",
					"literal=ACGT","rlen=f","seq=t");
			check(address,"//records=5\n//minhits=5\n>example\nACGT\n","call=f","in="+empty,"in="+fasta);
			String first=">example\nACGT", second=">second\r\nTGCA\r\n";
			Files.write(fasta,first.getBytes(StandardCharsets.US_ASCII));
			try(GZIPOutputStream out=new GZIPOutputStream(Files.newOutputStream(gzip))){
				out.write(second.getBytes(StandardCharsets.US_ASCII));
			}
			check(address,"//records=5\n//minhits=5\n"+first,"call=f","in="+fasta,"in="+empty);
			check(address,"//records=5\n//minhits=5\n"+first+"\n"+second,"call=f","in="+fasta,"in="+empty,"in="+gzip);
			check(address,"//records=5\n//minhits=5\n"+second+first,"call=f","in="+gzip,"in="+fasta);
			int sent=requests.get();
			byte[] compressed=Files.readAllBytes(gzip);
			Files.write(gzip,Arrays.copyOf(compressed,compressed.length-4));
			try{
				check(address,"","call=f","in="+fasta,"in="+gzip);
				throw new AssertionError("Incomplete gzip accepted");
			}catch(IllegalStateException e){
				if(!e.getMessage().contains(gzip.toString())){throw e;}
			}
			check(address,"# No valid SSU sequences found in input\n","call=f","in="+empty);
			check(address,"{\"query_count\":0,\"ref_count\":0,\"elapsed_ms\":0,\"results\":[]}","in="+empty,"json=t");
			reject(address,"input file","call=f");
			reject(address,"local=t","qf="+empty);
			reject(address,"local=t","queryfile="+empty,"in="+fasta);
			if(requests.get()!=sent){throw new AssertionError("An empty or invalid request reached the server");}
			checkHttpFailure(address+"unavailable");
		}finally{
			server.stop(0);
			Files.deleteIfExists(gzip);
			Files.deleteIfExists(empty);
			Files.deleteIfExists(fasta);
		}
	}

	private static void checkHttpFailure(String address) throws Exception{
		PrintStream previous=System.out;
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		try(PrintStream capture=new PrintStream(bytes,true,"UTF-8")){
			System.setOut(capture);
			SSUCompare.main(new String[]{address,"t=1","name=Example"});
			throw new AssertionError("HTTP 503 was reported as a successful lookup");
		}catch(IllegalStateException e){
			if(!e.getMessage().contains("HTTP 503") || !e.getMessage().contains("Reference database unavailable")){throw e;}
			if(bytes.size()!=0){throw new AssertionError("HTTP error body was written to the results");}
		}finally{System.setOut(previous);}
	}

	private static void reject(String address, String diagnostic, String... options) throws Exception{
		try{check(address,"",options);}
		catch(IllegalArgumentException e){
			if(e.getMessage().contains(diagnostic)){return;}
			throw e;
		}
		throw new AssertionError("Expected rejection for "+Arrays.toString(options));
	}

	private static void check(String address, String expected, String... options) throws Exception{
		ArrayList<String> args=new ArrayList<>(Arrays.asList(options));
		args.add(address);
		args.add("t=1");
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		PrintStream previous=System.out;
		try(PrintStream capture=new PrintStream(bytes,true,"UTF-8")){
			System.setOut(capture);
			SSUCompare.main(args.toArray(new String[0]));
		}finally{System.setOut(previous);}
		String actual=bytes.toString("UTF-8");
		if(!actual.equals(expected)){throw new AssertionError(Arrays.toString(options)+" sent:\n"+actual+"Expected:\n"+expected);}
	}
}
