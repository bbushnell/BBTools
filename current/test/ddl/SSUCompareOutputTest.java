package test.ddl;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import com.sun.net.httpserver.HttpServer;
import ddl.SSUCompare;

/** Local and remote report paths propagate stdout failures, including a failed final flush. */
public final class SSUCompareOutputTest{
	public static void main(String[] args) throws Exception{
		Path ref=Files.createTempFile("ssu-output-", ".tsv");
		Path fasta=Files.createTempFile("ssu-output-", ".fa");
		HttpServer server=HttpServer.create(new InetSocketAddress("127.0.0.1",0),0);
		try{
			server.createContext("/findssu/", exchange->{
				try{
					byte[] response="Lookup complete\n".getBytes(StandardCharsets.UTF_8);
					exchange.sendResponseHeaders(200,response.length);
					exchange.getResponseBody().write(response);
				}finally{exchange.close();}
			});
			server.start();
			String address="address=http://127.0.0.1:"+server.getAddress().getPort()+"/findssu/";
			Files.write(ref, Arrays.asList("#k\t19","#exponent\t4","#name\tExample","0\t1\t2\t3"), StandardCharsets.US_ASCII);
			Files.write(fasta, Arrays.asList(">example","ACGT"), StandardCharsets.US_ASCII);
			for(boolean failOnWrite : new boolean[]{true,false}){
				for(String query : new String[]{"name=Example","qf="+ref}){
					check(failOnWrite,"local=t","t=1","index=f","align=f","minhits=1","ref="+ref,query);
				}
				for(String query : new String[]{"name=Example","literal=ACGT","in="+fasta}){
					check(failOnWrite,address,"t=1","call=f",query);
				}
			}
		}finally{
			server.stop(0);
			Files.deleteIfExists(fasta);
			Files.deleteIfExists(ref);
		}
	}

	private static void check(boolean failOnWrite, String... args){
		PrintStream previous=System.out;
		try(PrintStream out=new PrintStream(new OutputStream(){
			@Override public void write(int b) throws IOException{
				if(failOnWrite){throw new IOException("fixture write failure");}
			}
			@Override public void flush() throws IOException{
				if(!failOnWrite){throw new IOException("fixture flush failure");}
			}
		})){
			System.setOut(out);
			SSUCompare.main(args);
			throw new AssertionError("Reported success after stdout failed for "+Arrays.toString(args));
		}catch(IllegalStateException e){
			if(!e.getMessage().contains("stdout")){throw e;}
		}finally{System.setOut(previous);}
	}
}
