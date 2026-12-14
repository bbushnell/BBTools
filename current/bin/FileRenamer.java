package bin;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashSet;

import json.JsonObject;
import parse.PreParser;
import sketch.DisplayParams;
import sketch.SendSketch;
import sketch.Sketch;
import sketch.SketchIdComparator;
import sketch.SketchObject;
import sketch.SketchTool;

/**
 * Renames files with top sketch hit taxid.
 * Loads sequence files as sketches, compares them against RefSeq database,
 * and renames each file by prepending the taxonomic ID of the best match.
 *
 * @author Brian Bushnell
 * @date June 3, 2025
 */
public class FileRenamer {

	public static void main(String[] args){
		PreParser pp=new PreParser(args, null, false);
		args=pp.args;
		DisplayParams params=new DisplayParams();
		params.format=DisplayParams.FORMAT_JSON;
		ArrayList<Sketch> inSketches=loadFileSketches(args, params);
		ArrayList<JsonObject> results=SendSketch.sendSketches(inSketches, "refseq", params);
		renameFiles(args, results);
	}

	/** Restores argument order after parallel loading using the per-file sketch IDs. */
	static ArrayList<Sketch> loadFileSketches(String[] args, DisplayParams params){
		if(args.length==0){throw new IllegalArgumentException("Supply at least one input sequence file.");}
		SketchObject.postParse();
		SketchTool tool=new SketchTool(10000, params);
		ArrayList<Sketch> inSketches=tool.loadSketches_MT(Sketch.PER_FILE, params.samplerate, params.maxReads,
				params.minEntropy, params.minProb, params.minQual, args);
		if(inSketches==null || inSketches.size()!=args.length || inSketches.contains(null)){
			throw new IllegalArgumentException("Expected one sketch per input file for "+args.length+" files.");
		}
		inSketches.sort(SketchIdComparator.comparator);
		return inSketches;
	}

	/** Checks the complete result set and all paths before moving the first file. */
	static void renameFiles(String[] args, ArrayList<JsonObject> results){
		if(results==null || results.size()!=args.length){
			throw new IllegalStateException("Expected one sketch result per input file for "+args.length+" files.");
		}
		Path[] sources=new Path[args.length], targets=new Path[args.length];
		HashSet<Path> seen=new HashSet<Path>();
		for(int i=0; i<args.length; i++){
			JsonObject result=results.get(i);
			if(result==null){
				throw new IllegalStateException("Missing sketch result for "+args[i]);
			}
			JsonObject top=(result.jmapSize()==0 ? null : result.jmap.values().iterator().next());
			SketchRecord topHit=(top==null ? null : new SketchRecord(top));
			int taxid=(topHit==null ? -1 : topHit.taxid);
			
			Path source=Paths.get(args[i]);
			Path target=source.resolveSibling("tid_"+taxid+"_"+source.getFileName());
			if(!Files.isRegularFile(source)){throw new IllegalArgumentException("Missing input file: "+source);}
			if(!seen.add(source.toAbsolutePath().normalize())){throw new IllegalArgumentException("Duplicate input file: "+source);}
			if(Files.exists(target, LinkOption.NOFOLLOW_LINKS)){throw new IllegalStateException("Destination already exists: "+target);}
			sources[i]=source;
			targets[i]=target;
		}
		for(int i=0; i<sources.length; i++){
			try{Files.move(sources[i], targets[i]);}
			catch(IOException e){throw new UncheckedIOException("Failed to rename "+sources[i]+" to "+targets[i], e);}
		}
	}
	
}
