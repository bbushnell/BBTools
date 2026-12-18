package driver;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.function.Consumer;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import shared.Shared;
import stream.ConcurrentReadInputStream;
import stream.Read;
import structures.ListNum;

/**
 * BLAST-based sequence filtering tool that processes genomic sequences by BLAST
 * alignment score cutoff. Executes BLAST commands and filters sequences based on
 * tabular output format, supporting both name-only and FASTA sequence output modes.
 *
 * @author Brian Bushnell
 * @date Jul 29, 2014
 */
public class EstherFilter {
	
	public static void main(String[] args){
		String query=args[0];
		String ref=args[1];
		float cutoff=Float.parseFloat(args[2]);
		boolean outputFasta=false;
		if(args.length>3 && args[3].equalsIgnoreCase("fasta")){
			outputFasta=true;
		}
		String command="blastall -p blastn -i "+query+" -d "+ref+" -e 0.00001 -m 8";
		
		ReadWrite.FORCE_KILL=true;

//		InputStream is=ReadWrite.getInputStreamFromProcess("stdin", command, false);
//		InputStream is=ReadWrite.getInputStreamFromProcess("", command, false);
		InputStream is=ReadWrite.getInputStreamFromProcess("foo", command, false, false, true);
		
		InputStreamReader isr=new InputStreamReader(is);
		BufferedReader b=new BufferedReader(isr, 32768);
		
//		System.out.println("Before");
		
		if(outputFasta){
//			System.out.println("A");
			processToFasta(b, cutoff, query);
		}else{
//			System.out.println("B");
			processToNames(b, cutoff);
		}
		
//		System.out.println("Finished");

//		ReadWrite.finishReading(is, "stdin", true, b, isr);
//		ReadWrite.finishReading(is, "", true, b, isr);
		ReadWrite.finishReading(is, "foo", true, b, isr);
		
	}
	
	public static void processToFasta(BufferedReader b, float cutoff, String query){
		ArrayList<String> names=new ArrayList<String>();
		forEachPassingName(b, cutoff, name -> {
			if(names.isEmpty() || !names.get(names.size()-1).equals(name)){
				names.add(name);
			}
		});
		outputFasta(query, names);
	}

	public static void processToNames(BufferedReader b, float cutoff){
		forEachPassingName(b, cutoff, System.out::println);
	}

	private static void forEachPassingName(BufferedReader b, float cutoff, Consumer<String> consumer){
		try{
			long lineNumber=0;
//		System.out.println("Reading line 0");
//		System.out.println("Starting");
			for(String line=b.readLine(); line!=null; line=b.readLine()){
//			System.out.println("Reading line");
				lineNumber++;
				String[] fields=line.split("\t", -1);
				if(fields.length<12 || fields[0].isEmpty()){
					System.err.println("Skipping BLAST row "+lineNumber+": missing query name or score column.");
					continue;
				}
				final float score;
				try{
					score=Float.parseFloat(fields[11].trim());
				}catch(NumberFormatException e){
//				System.err.println("Bad line:\n"+line);
					System.err.println("Skipping BLAST row "+lineNumber+": invalid score.");
					continue;
				}
				if(!Float.isFinite(score)){
					System.err.println("Skipping BLAST row "+lineNumber+": non-finite score.");
					continue;
				}
				if(score>=cutoff){
					consumer.accept(fields[0]);
				}
			}
		}catch(IOException e){
			throw new UncheckedIOException("Error reading the BLAST report.", e);
		}
	}

	public static void outputFasta(String fname, ArrayList<String> names){
		
		Shared.sort(names);
		
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, false, true);
		ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(-1L, false, ff, null);
		cris.start(); //4567
		ListNum<Read> ln=cris.nextList();
		ArrayList<Read> reads=(ln!=null ? ln.list : null);
		
		/* Iterate through read lists from the input stream */
		while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
			
			for(Read r : reads){
				if(Collections.binarySearch(names, r.id)>=0){
					System.out.println(r.toFasta(70));
				}
			}
			
			/* Dispose of the old list and fetch a new one */
			cris.returnList(ln);
			ln=cris.nextList();
			reads=(ln!=null ? ln.list : null);
		}
		/* Cleanup */
		//TODO: Possible bug [driver/EstherFilter#002] - LOW: unguarded cris.returnList(ln) — at normal loop exit ln may be null (if nextList() returned null), so this can NPE at cleanup; other tools guard `if(ln!=null){cris.returnList(ln.id, ...)}`. Also cris is never closed (no closeStream/errorState). Niche tool → LOW.
		cris.returnList(ln);
	}
	
	
}
