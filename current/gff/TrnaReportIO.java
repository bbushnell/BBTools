package gff;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** File and display conventions shared by the standalone boundary reports. */
final class TrnaReportIO {

	static void collectRefPaths(File directory, Map<String, String> out) throws IOException {
		File[] files=directory.listFiles();
		if(files==null){throw new IOException("Could not list reference directory: "+directory);}
		for(File file : files){
			Matcher matcher=REF_NAME.matcher(file.getName());
			if(file.isFile() && matcher.matches()){out.put(matcher.group(1), file.getAbsolutePath());}
		}
	}

	/** Reads tRNA rows, grouped by contig, as start, end and strand sign. */
	static Map<String,List<int[]>> parseGff(String name, boolean gzip) throws IOException {
		Path path=Paths.get(name);
		Map<String,List<int[]>> rows=new HashMap<>();
		try(InputStream raw=Files.newInputStream(path);
				BufferedReader reader=new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(raw) : raw))){
			long lineNumber=0;
			for(String line=reader.readLine(); line!=null; line=reader.readLine()){
				lineNumber++;
				if(line.isEmpty() || line.charAt(0)=='#'){continue;}
				String[] fields=line.split("\t");
				if(fields.length<3 || !fields[2].equals("tRNA")){continue;}
				int[] locus=parseLocus(fields, name, lineNumber);
				rows.computeIfAbsent(fields[0], key -> new ArrayList<>()).add(locus);
			}
		}
		return rows;
	}

	private static int[] parseLocus(String[] fields, String name, long line) throws IOException {
		String location=name+":"+line;
		if(fields.length<8){throw new IOException("Incomplete tRNA row at "+location);}
		try{
			int start=Integer.parseInt(fields[3]);
			int end=Integer.parseInt(fields[4]);
			if(start<1 || end<start){throw new IOException("Invalid coordinates at "+location);}
			int strand=fields[6].equals("-") ? -1 : 1;
			return new int[]{start, end, strand};
		}catch(NumberFormatException e){
			throw new IOException("Invalid integer coordinates at "+location, e);
		}
	}

	static String ratio(long numerator, long denominator) {
		return denominator==0 ? "N/A" : String.format("%.4f", numerator/(double)denominator);
	}

	private static final Pattern REF_NAME=Pattern.compile("^tid_([0-9]+)_.*\\.gff\\.gz$");
}
