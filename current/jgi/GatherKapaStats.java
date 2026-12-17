package jgi;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map.Entry;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import json.JsonObject;
import json.JsonParser;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import server.ServerTools;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import structures.ByteBuilder;

/**
 * Gathers Kapa spike-in statistics for a list of plate identifiers.
 * Each non-empty, non-comment input line supplies a plate name in its first
 * tab-delimited field and an optional lot in its second field. Plate data is
 * requested from the plate UI service and aggregated by expected and measured
 * Kapa tags. Output is a summary table by default, or detailed observations
 * with {@code raw=t} or {@code printraw=t}.
 * Lines beginning with {@code '#'} count toward input totals but create no
 * plates or service requests. Zero-length lines are ignored.
 *
 * @author Brian Bushnell
 * @date May 9, 2016
 */
public class GatherKapaStats{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * Creates and runs the plate-statistics pipeline.
	 * Closes a redirected diagnostic stream only after {@link #process(Timer)}
	 * returns normally; standard output and standard error remain open.
	 * @param args Command-line arguments, including shared preprocessing options
	 */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();
		
		//Create an instance of this class
		GatherKapaStats x=new GatherKapaStats(args);
		
		//Run the object
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Constructor.
	 * Parses arguments, configures file handling, and prepares a later
	 * {@link #process(Timer)} call. Checks input and output paths without reading
	 * plate data or contacting the plate UI service.
	 * @param args Command-line arguments, including shared preprocessing options
	 */
	public GatherKapaStats(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		//Set shared static variables prior to parsing
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		{//Parse the arguments
			final Parser parser=parse(args);
			overwrite=parser.overwrite;
			append=parser.append;
			
			in1=parser.in1;

			out1=parser.out1;
		}
		
		fixExtensions(); //Add or remove .gz or .bz2 as needed
		checkFileExistence(); //Ensure files can be read and written
		checkStatics(); //Adjust file-related static fields as needed for this program

		ffout1=FileFormat.testOutput(out1, FileFormat.TXT, null, true, overwrite, append, false);
		ffin1=FileFormat.testInput(in1, FileFormat.TXT, null, true, true);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Parse arguments from the command line.
	 * Parses {@code lines}, {@code verbose}, {@code raw}, and {@code printraw},
	 * delegating shared options such as {@code in}, {@code out}, {@code ow}, and
	 * {@code append} to {@link Parser}. Nonpositive {@code lines} values are unlimited;
	 * positive limits count nonempty lines, including comments.
	 * Argument values retain equals signs after the first one.
	 * @param args Arguments after shared preprocessing
	 * @return Parser holding the shared input, output, and file-writing options
	 */
	private Parser parse(String[] args){
		
		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("lines")){
				maxLines=Long.parseLong(b);
				if(maxLines<0){maxLines=Long.MAX_VALUE;}
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
//				ByteFile1.verbose=verbose;
//				ByteFile2.verbose=verbose;
//				ReadWrite.verbose=verbose;
			}else if(a.equals("raw") || a.equals("printraw")){
				printRaw=Parse.parseBoolean(b);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		
		return parser;
	}
	
	/** Add or remove .gz or .bz2 as needed */
	private void fixExtensions(){
		in1=Tools.fixExtension(in1);
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
	}
	
	/** Ensure files can be read and written */
	private void checkFileExistence(){
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1)){
			outstream.println((out1==null)+", "+out1);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out1+"\n");
		}
		
		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in1)){
			throw new RuntimeException("\nCan't read some input files.\n");
		}
		
		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in1, out1)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
	}
	
	/** Adjust file-related static fields as needed for this program */
	private static void checkStatics(){
		if(!ByteFile.FORCE_MODE_BF2){
			ByteFile.FORCE_MODE_BF2=false;
			ByteFile.FORCE_MODE_BF1=true;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Main processing pipeline for Kapa contamination analysis.
	 * Loads plate identifiers, fetches their service data, and aggregates Kapa statistics.
	 * Writes a summary or detailed observations when output is configured; disabling
	 * output still performs loading and analysis.
	 * Closes input after loading and shuts down the writer after output; exceptions
	 * can bypass subsequent cleanup. Returned input-close and writer errors are retained.
	 * Stops the supplied timer and prints timing, input counts, and the reported output
	 * count to the diagnostic stream before checking the retained error state.
	 * @param t Running timer to stop after processing and output cleanup
	 * @throws RuntimeException if {@link #errorState} is set at the final check
	 */
	void process(Timer t){
		
		ByteFile bf=ByteFile.makeByteFile(ffin1);
		ArrayList<Plate> plates=loadPlates(bf);
		errorState|=bf.close();
		
		analyzePlates(plates);
		
		ByteStreamWriter bsw=makeBSW(ffout1);
		if(bsw!=null){
			if(printRaw){
				printRawResults(bsw);
			}else{
				printResults(bsw);
			}
			errorState|=bsw.poisonAndWait();
		}
		
		t.stop();
		
		outstream.println(Tools.timeLinesBytesProcessed(t, linesProcessed, bytesProcessed, 8));
		
		outstream.println();
		outstream.println("Lines Out:         \t"+linesOut);
//		outstream.println("Valid Lines:       \t"+linesOut);
//		outstream.println("Invalid Lines:     \t"+(linesProcessed-linesOut));
		
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Loads plate information from input file and fetches detailed data from web API.
	 * Zero-length lines are skipped. Each counted non-empty line increments
	 * {@link #linesProcessed} and adds its length plus one to {@link #bytesProcessed}.
	 * A leading {@code '#'} marks a comment, which creates no {@link Plate} or
	 * service request. Other lines use the first tab-delimited field as the plate
	 * name and the optional second field as the lot; later fields are ignored.
	 *
	 * The returned Plate objects contain the fetched well data.
	 *
	 * @param bf Source of plate-name lines
	 * @return Plates populated from the counted non-comment input lines
	 */
	private ArrayList<Plate> loadPlates(ByteFile bf){
		
		ArrayList<Plate> plates=new ArrayList<Plate>();
		byte[] line=bf.nextLine();
		
		while(line!=null){
			if(line.length>0){
				if(maxLines>0 && linesProcessed>=maxLines){break;}
				linesProcessed++;
				bytesProcessed+=(line.length+1);
				
				final boolean valid=(line[0]!='#');
				
				if(valid){
					String[] split=new String(line).split("\t");
					assert(split.length>=1) : Arrays.toString(split);
					String name=split[0];
					String lot=(split.length>1 ? split[1] : null);
					Plate plate=new Plate(name, lot);
					plate.fillFromWeb();
					plates.add(plate);
					plateMap.put(name, plate);
				}
			}
			line=bf.nextLine();
		}
		return plates;
	}
	
	/**
	 * Analyzes contamination patterns across all plates and wells.
	 * Aggregates every measured Kapa entry, including each well's correct tag.
	 * Wells with positive total Kapa reads contribute per-tag PPM values and
	 * plate names, grouped by the expected tag, for later reporting.
	 * @param plates List of plates with well data to analyze
	 */
	private void analyzePlates(ArrayList<Plate> plates){
		for(Plate p : plates){
			for(Well w : p.wells){
				long kapaReads=w.correctKapaReads+w.incorrectKapaReads;
				if(kapaReads>0){
					final double mult=1000000.0/kapaReads;
					TagData td=tagMap.get(w.correctKapaTag);
					if(td==null){
						td=new TagData(w.correctKapaTag, w.name);
						tagMap.put(w.correctKapaTag, td);
					}
					td.timesSeen++;
					for(Entry<String, KapaEntry> e : w.kapaMap.entrySet()){
						KapaEntry ke=e.getValue();
						double ppmk=ke.reads*mult;
						td.add(ke.tagName, ppmk, p.name);
					}
				}
			}
		}
	}
	
	/**
	 * Writes the summary header and one row per stored expected/measured tag pair.
	 * Outputs quartile statistics, averages, and standard deviations from sorted PPM
	 * values, with missing observations padded by zero.
	 * Quartile indices are rounded positions in that array. {@code Observed}
	 * counts strictly positive values; {@code Total} is {@link TagData#timesSeen},
	 * and {@code Fraction} is their ratio. An empty aggregation still writes the
	 * header, whose columns are #Tag, Other, Min, 25%, 50%, 75%, Max, Avg, Stdev,
	 * Observed, Total, and Fraction.
	 * @param bsw Output writer
	 */
	private void printResults(ByteStreamWriter bsw){
		ArrayList<TagData> list=new ArrayList<TagData>();
		list.addAll(tagMap.values());
		Collections.sort(list);
		ByteBuilder bb=new ByteBuilder();
		bb.append("#Tag\tOther\tMin\t25%\t50%\t75%\tMax\tAvg\tStdev\tObserved\tTotal\tFraction\n");
		for(TagData td : list){
			ArrayList<String> keys=new ArrayList<String>();
			keys.addAll(td.ppmMap.keySet());
			Collections.sort(keys);
			final int len=td.timesSeen;
			for(String key : keys){
				double[] ppmk=td.getPpmArray(key, true);
//				if(ppmk.length<seen){
//					ppmk=Arrays.copyOf(ppmk, newLength)
//				}
				assert(len==ppmk.length);
				int count=0;
				for(double d : ppmk){
					if(d>0){count++;}
				}
				double min=ppmk[0];
				double max=ppmk[len-1];
				double p25=ppmk[(int)Math.round((len-1)*.25)];
				double p50=ppmk[(int)Math.round((len-1)*.50)];
				double p75=ppmk[(int)Math.round((len-1)*.75)];
				double avg=simd.Vector.sum(ppmk)/len;
				double stdev=Tools.standardDeviation(ppmk);
				bb.append(td.name).append('\t');
				bb.append(key).append('\t');
				bb.append(min, 2).append('\t');
				bb.append(p25, 2).append('\t');
				bb.append(p50, 2).append('\t');
				bb.append(p75, 2).append('\t');
				bb.append(max, 2).append('\t');
				bb.append(avg, 2).append('\t');
				bb.append(stdev, 2).append('\t');
				bb.append(count).append('\t');
				bb.append(len).append('\t');
				bb.append(count/(double)len, 4).append('\n');
				bsw.print(bb);
				linesOut++;
				bytesOut+=bb.length;
				bb.clear();
//				bsw.println(Arrays.toString(ppmk));
			}
		}
		if(!bb.isEmpty()){
			linesOut++;
			bytesOut+=bb.length;
			bsw.print(bb);
		}
	}
	
	/**
	 * Unused alternative to the detailed output selected by {@code raw=t}.
	 * Writes tab-delimited tag, other-tag and total fields followed by a
	 * comma-separated list of sorted, zero-padded PPM values for each tag pair.
	 * @param bsw ByteStreamWriter for output
	 */
	private void printRawResults0(ByteStreamWriter bsw){
		ArrayList<TagData> list=new ArrayList<TagData>();
		list.addAll(tagMap.values());
		Collections.sort(list);
		ByteBuilder bb=new ByteBuilder();
		bb.append("#Tag\tOther\tTotal\tPPM,...\n");
		for(TagData td : list){
			ArrayList<String> keys=new ArrayList<String>();
			keys.addAll(td.ppmMap.keySet());
			Collections.sort(keys);
			final int len=td.timesSeen;
			for(String key : keys){
				double[] ppmk=td.getPpmArray(key, true);
//				if(ppmk.length<seen){
//					ppmk=Arrays.copyOf(ppmk, newLength)
//				}
				assert(len==ppmk.length);
				bb.append(td.name).append('\t');
				bb.append(key).append('\t');
				bb.append(len).append('\t');
				String comma="";
				for(double d : ppmk){
					bb.append(comma);
					bb.append(d, 2);
					comma=",";
				}
				bb.append('\n');
				
				bsw.print(bb);
				linesOut++;
				bytesOut+=bb.length;
				bb.clear();
//				bsw.println(Arrays.toString(ppmk));
			}
		}
		if(!bb.isEmpty()){
			linesOut++;
			bytesOut+=bb.length;
			bsw.print(bb);
		}
	}
	
	/**
	 * Includes plate names, well identifiers, read counts, and calculated
	 * contamination metrics in tabular format for detailed analysis. Genomic read
	 * counts and genomic PPM are inferred estimates. PPM and plate-name arrays stay
	 * unsorted together so their entries remain paired. Entries with null plate
	 * names are padding and are skipped; zero PPM alone does not suppress a row.
	 * @param bsw Output writer
	 */
	private void printRawResults(ByteStreamWriter bsw){
		ArrayList<TagData> list=new ArrayList<TagData>();
		list.addAll(tagMap.values());
		Collections.sort(list);
		ByteBuilder bb=new ByteBuilder();
		bb.append("#Plate\tSinkWell\tSinkCorrectTag\tSinkReads\tSinkCorrectKapaReads\tSinkTotalKapaReads\t"
				+"SourceWell\tMeasuredTag\tSourceReads\tSourceCorrectKapaReads\tSourceKapaReadsInSink\t"
				+"KPPM (SourceKapa/SinkKapa)\tGReads (InferredContamGenomicReads)\t"
				+"GPPM (InferredContamGenomicPPM)\n");
		for(TagData td : list){
			ArrayList<String> keys=new ArrayList<String>();
			keys.addAll(td.ppmMap.keySet());
			Collections.sort(keys);
			final int len=td.timesSeen;
			for(String key : keys){
				double[] ppmk=td.getPpmArray(key, false);
				String[] plateNames=td.getPlateNameArray(key, false);
//				if(ppmk.length<seen){
//					ppmk=Arrays.copyOf(ppmk, newLength)
//				}
				assert(len==ppmk.length);
				for(int i=0; i<ppmk.length; i++){
					double d=ppmk[i];
					String plateName=plateNames[i];
					if(plateName!=null){
						Plate plate=plateMap.get(plateName);
						Well sink=plate.tagToCorrectWellMap.get(td.name);
						Well source=plate.tagToCorrectWellMap.get(key);
						if(source==null){source=dummy;}
						KapaEntry keSource=sink.kapaMap.get(key);
						long contamReads=keSource.reads;
						double greads=contamReads*(source.reads/(double)source.correctKapaReads);
						double gppm=1000000*greads/(double)sink.reads;
						
						bb.append(plateName).tab();
						bb.append(td.wellName).tab();
						bb.append(td.name).tab();
						bb.append(sink.reads).tab();
						bb.append(sink.correctKapaReads).tab();
						bb.append(sink.correctKapaReads+sink.incorrectKapaReads).tab();
						bb.append(source.name).tab();
						bb.append(key).tab();
						bb.append(source.reads).tab();
						bb.append(source.correctKapaReads).tab();
						bb.append(contamReads).tab();
						bb.append(d, 2).tab();
						bb.append(greads, 2).tab();
						bb.append(gppm, 2).nl();
					}
				}
				
				bsw.print(bb);
				linesOut++;
				bytesOut+=bb.length;
				bb.clear();
//				bsw.println(Arrays.toString(ppmk));
			}
		}
		if(!bb.isEmpty()){
			linesOut++;
			bytesOut+=bb.length;
			bsw.print(bb);
		}
	}
	
	/**
	 * Creates and starts a ByteStreamWriter for the specified file format.
	 * @param ff FileFormat specification for output
	 * @return Started ByteStreamWriter or null if ff is null
	 */
	private static ByteStreamWriter makeBSW(FileFormat ff){
		if(ff==null){return null;}
		ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		return bsw;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------        Nested Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Represents a sequencing plate with associated wells and Kapa spike-in data.
	 * Maps each well's expected Kapa tag to a well for raw-output lookup. The
	 * input lot is retained as metadata. The service request uses the plate name.
	 */
	class Plate{
		
		/**
		 * Constructs a Plate with its name and an optional lot number.
		 * Stores input identifiers without fetching plate data.
		 * @param name_ Plate identifier from the first input field
		 * @param lot_ Optional lot string, or null if the second field is absent
		 */
		public Plate(String name_, String lot_){
			name=name_;
			lot=lot_;
		}
		
		/**
		 * Fetches complete well data from JGI web API and populates plate information.
		 * Creates Well objects for each position and builds tag-to-well mapping
		 * for contamination analysis.
		 */
		void fillFromWeb(){
			JsonObject data=grabData();
			int size=data.jmapSize();
			wells=new ArrayList<Well>(size);
			if(size<1){
				outstream.println("No Kapa for plate "+name);
				return;
			}
			for(Entry<String, JsonObject> e : data.jmap.entrySet()){
				String key=e.getKey();
				JsonObject jo=e.getValue();
				Well well=new Well(key, jo, name);
				wells.add(well);
				tagToCorrectWellMap.put(well.correctKapaTag, well);
				if(verbose && well.name.contentEquals("B1")){
					System.err.println(well);
				}
			}
		}
		
		/**
		 * Retrieves JSON data from JGI web API for this plate.
		 * Constructs API URL, fetches data, and parses JSON response
		 * containing well and Kapa information.
		 * @return JsonObject containing plate data from web API
		 */
		JsonObject grabData(){
			String address=addressPrefix+name+addressSuffix;
//			System.err.println("Reading "+address);
			ByteBuilder message=ServerTools.readPage(address, true);
			assert(message!=null && message.length()>0) : "No data from address "+address;
			
			jp.set(message.toBytes());
			JsonObject jo=jp.parseJsonObject();
			assert(jo!=null && jo.jmapSize()==1 && jo.omapSize()==0) : jo.toString();
			
			JsonObject data=jo.getJson("data");
			assert(data!=null) : jo.toString();
//			assert(data.jmapSize()>0 /*&& data.smapSize()==0*/) : data.toString()+"\n\n"+data.smap+"\n\n"+data.jmapSize(); //These assertions are not important, just making sure I understand the API
			return data;
		}

		/** Plate identifier name */
		final String name;
		/** Plate lot number */
		final String lot;
		
		/** List of wells on this plate */
		ArrayList<Well> wells;
		/** Maps Kapa tags to their corresponding correct wells */
		LinkedHashMap<String, Well> tagToCorrectWellMap=new LinkedHashMap<String, Well>();
		
	}
	
	/**
	 * Represents a single well on a sequencing plate with library and Kapa data.
	 * Contains sequencing metadata and read counts, with any available cross-contamination
	 * measurements from other wells.
	 * The sentinel named {@code X}, compared without case, returns before Kapa
	 * parsing and supplies the raw-output fallback for an absent source well.
	 */
	class Well{
		
//		"library_name":"CSNGW",
//        "asm_comments":"",
//        "instrument_type":"HiSeq-2500 1TB",
//        "asm_qc_status":"Pass",
//        "dt_created":"2018-05-08 18:05:36",
//        "alq_container_barcode":"27-353939",
//        "seq_unit_name":"12396.3.255039.ATGCCTG-ACAGGCA.fastq.gz",
//        "seq_proj_id":"1190410",
//        "raw_reads":8039600,
//        "seq_proj_name":"Ensifer meliloti 417 Resequencing",
//        "account_jgi_sci_prog":"Microbial",
//        "alq_initial_mass_ng":"n.a.",
//        "library_protocol":"Regular (DNA)",
//        "run_configuration":"2x101",
		
		/**
		 * Constructs a Well from JSON data, copying its metadata and loading Kapa
		 * statistics for a nonsentinel well.
		 * Missing {@code raw_reads} is represented by zero. Missing Kapa data is
		 * reported when a diagnostic stream is available.
		 *
		 * @param name_ Well position identifier (e.g., "A1", "B2") from the enclosing plate response
		 * @param jo JSON object for one well
		 * @param plate Plate name used in the missing-Kapa warning
		 */
		public Well(String name_, JsonObject jo, String plate){
			name=name_;

			library=jo.getString("library_name");
			instrument=jo.getString("instrument_type");
			date=jo.getString("dt_created");
			alq_container_barcode=jo.getString("alq_container_barcode");
			seq_unit_name=jo.getString("seq_unit_name");
			seq_proj_id=jo.getString("seq_proj_id");
			seq_proj_name=jo.getString("seq_proj_name");
			Long temp=jo.getLong("raw_reads");
			reads=(temp==null ? 0 : temp.longValue());
			run_configuration=jo.getString("run_configuration");
			
			if(name.equalsIgnoreCase("X")){return;}
			JsonObject kapa=jo.getJson("kapa");
			if(kapa==null && outstream!=null){
				outstream.println("No Kapa for "+library+", plate "+plate);
			}else{
				loadKapa(kapa);
			}
		}
		
//		"hit":77972,
//        "name":"tag059",
//        "offppm":3.9802975272401615,
//        "offhit":32,
//        "converted_offtarget_reads_ppm":246.31785207079872,
//        "kapa_stats_file":"dna/00/50/16/18//29495471-kapa.stats",
//        "pct":0.9698492462311559
		
		/**
		 * Loads Kapa spike-in contamination data from JSON object.
		 * Reads name, hit, offhit, converted_offtarget_reads_ppm and offwells.
		 * Seeds the correct-tag entry before adding four-element offwell tuples;
		 * repeated tag names replace earlier entries. Values must have the expected types.
		 * @param kapa Required Kapa object with numeric counts and an offwells array
		 */
		void loadKapa(JsonObject kapa){
			correctKapaTag=kapa.getString("name");
			correctKapaReads=kapa.getLong("hit");
			incorrectKapaReads=kapa.getLong("offhit");
			Number n=kapa.getNumber("converted_offtarget_reads_ppm");
			Class<?> c=n.getClass();
			if(c==Double.class){
				converted_offtarget_reads_ppm=(Double)n;
			}else{
				converted_offtarget_reads_ppm=(Long)n;
			}
			Object[] offwells=kapa.getArray("offwells");
			
			kapaMap=new LinkedHashMap<String, KapaEntry>(3+offwells.length*2);
			kapaMap.put(correctKapaTag, new KapaEntry(name, correctKapaReads, correctKapaTag));
//			tagToReads.put(correctKapaTag, correctKapaReads);
			for(Object o : offwells){
				KapaEntry ke=new KapaEntry((Object[])o);
//				tagToReads.put(ke.tagName, ke.reads);
				kapaMap.put(ke.tagName, ke);
			}
		}
		
		@Override
		public String toString(){
			StringBuilder sb=new StringBuilder();
			sb.append("name\t"+name).append('\n');
			sb.append("correctKapaTag\t"+correctKapaTag).append('\n');
			sb.append("reads\t"+reads).append('\n');
			sb.append("correctKapaReads\t"+correctKapaReads).append('\n');
			sb.append("incorrectKapaReads\t"+incorrectKapaReads).append('\n');
			for(KapaEntry e : kapaMap.values()){
				sb.append(e.toString()).append('\n');
			}
			return sb.toString();
		}
		
		/** Well position identifier */
		final String name;
		
		/** Library name for this well */
		String library;
		/** Sequencing instrument type used */
		String instrument;
		/** Date when sequencing was performed */
		String date;
		/** Container barcode for the well */
		String alq_container_barcode;
		/** Sequencing unit name/filename */
		String seq_unit_name;
		/** Sequencing project identifier */
		String seq_proj_id;
		/** Total number of raw reads for this well */
		long reads;
		/** Sequencing project name */
		String seq_proj_name;
		/** Sequencing run configuration (e.g., "2x101") */
		String run_configuration;
		
		/** The correct Kapa tag assigned to this well */
		String correctKapaTag;
		/** Number of reads with correct Kapa tag */
		long correctKapaReads;
		/** Number of reads with incorrect Kapa tags */
		long incorrectKapaReads;
		/** Parts per million of converted off-target reads */
		double converted_offtarget_reads_ppm;

		/** Maps Kapa tag names to contamination entries for this well */
		LinkedHashMap<String, KapaEntry> kapaMap;
//		LinkedHashMap<String, Long> tagToReads=new LinkedHashMap<String, Long>();
		
//        "asm_comments":"",
//        "instrument_type":"HiSeq-2500 1TB",
//        "asm_qc_status":"Pass",
//        "dt_created":"2018-05-08 18:05:36",
//        "alq_container_barcode":"27-353939",
//        "seq_unit_name":"12396.3.255039.ATGCCTG-ACAGGCA.fastq.gz",
//        "seq_proj_id":"1190410",
//        "raw_reads":8039600,
//        "seq_proj_name":"Ensifer meliloti 417 Resequencing",
//        "account_jgi_sci_prog":"Microbial",
//        "alq_initial_mass_ng":"n.a.",
//        "library_protocol":"Regular (DNA)",
//        "run_configuration":"2x101",
		
	}
	
	/**
	 * Stores a read count and the source well name for a specific Kapa tag in a well.
	 * Entries include the well's correct tag and tags listed in the offwell observations.
	 */
	class KapaEntry{
		
//		"offwells":[
//                    [
//                        "A1",
//                        0.00017413801681675706,
//                        14,
//                        "tag001"
//                    ],

		/**
		 * Reads one four-element {@code offwells} entry. Element 1 is not used.
		 * @param array Object array containing {@code [wellName, ?, readCount, tagName]}
		 *        with the source well at index 0, a {@code Long} read count at 2,
		 *        and the tag name at 3
		 */
		KapaEntry(Object[] array){
			assert(array.length==4) : Arrays.toString(array);
			wellName=(String)array[0];
			reads=(Long)array[2];
			tagName=(String)array[3];
		}
		
		/**
		 * Constructs KapaEntry with explicit parameters. Used for the well's own correct tag.
		 * @param wellName_ Source well name
		 * @param reads_ Reads assigned to this tag
		 * @param tagName_ Kapa tag identifier
		 */
		KapaEntry(String wellName_, long reads_, String tagName_){
			wellName=wellName_;
			reads=reads_;
			tagName=tagName_;
		}
		
		@Override
		public String toString(){
			return wellName+"\t"+tagName+"\t"+reads;
		}
		
		/** Source well name used as the label for this tag, including correct-tag entries */
		String wellName;
		/** Number of reads with this tag, including correct-tag entries */
		long reads;
		/** Kapa tag identifier */
		String tagName;
		
	}
	
	//Ugly because it was retrofitted to support unsorted arrays and plate names
	/**
	 * Collects parts-per-million measurements from different plates for one
	 * expected Kapa tag. {@link #timesSeen}
	 * counts participating wells with that expected tag and positive total Kapa
	 * reads. Each measured tag has paired PPM and plate-name lists; conversion
	 * pads missing observations to {@code timesSeen} with zero and null.
	 */
	class TagData implements Comparable<TagData>{
		
		/**
		 * Constructs TagData for a specific tag and well combination.
		 * @param name_ Kapa tag identifier
		 * @param wellName_ Associated well name
		 */
		TagData(String name_, String wellName_){
			name=name_;
			wellName=wellName_;
		}
		
		/**
		 * Records both the parts-per-million value and associated plate name for the
		 * measured tag in paired observation lists.
		 *
		 * @param tag Measured Kapa tag in the sink well
		 * @param ppmk This tag's reads as PPM of the sink's total Kapa reads
		 * @param plate Plate name used for raw-output reconstruction
		 */
		void add(String tag, double ppmk, String plate){
			ArrayList<Double> list=ppmMap.get(tag);
			if(list==null){
				list=new ArrayList<Double>();
				ppmMap.put(tag, list);
			}
			list.add(ppmk);

			ArrayList<String> list2=plateNameMap.get(tag);
			if(list2==null){
				list2=new ArrayList<String>();
				plateNameMap.put(tag, list2);
			}
			list2.add(plate);
		}
		
		/**
		 * Gets array of parts-per-million values for a specific tag.
		 * Pads with zero to {@link #timesSeen} and optionally sorts the values.
		 * @param key Tag identifier to retrieve values for
		 * @param sort Sort PPM independently; leave false to retain pairing with plate names
		 * @return New observation array, or null if the measured tag is absent
		 */
		double[] getPpmArray(String key, boolean sort){
			ArrayList<Double> list=ppmMap.get(key);
			return toPpmArray(list, sort);
		}
		
		/**
		 * Gets array of plate names associated with contamination measurements.
		 * The names remain paired with unsorted PPM observations when sort is false.
		 * @param key Tag identifier to retrieve plate names for
		 * @param sort Sort names independently; requires all padded entries to be nonnull
		 * @return timesSeen-length array padded with null, or null when this tag is absent
		 */
		String[] getPlateNameArray(String key, boolean sort){
			ArrayList<String> list=plateNameMap.get(key);
			return toPlateArray(list, sort);
		}
		
		/**
		 * Converts ArrayList of PPM values to fixed-size array.
		 * Pads with zeros to match expected observation count, {@link #timesSeen}.
		 * Optionally sorts the values for summaries.
		 *
		 * @param list Observed PPM values for one measured tag
		 * @param sort Whether to sort values in ascending order
		 * @return Padded array, or null when the observation list is absent
		 */
		double[] toPpmArray(ArrayList<Double> list, boolean sort){
			if(list==null){return null;}
//			double[] array=new double[list.size()];
			double[] array=new double[timesSeen];
			for(int i=0; i<list.size(); i++){
				array[i]=list.get(i);
			}
			if(sort){Arrays.sort(array);}
			return array;
		}
		
		/**
		 * Converts ArrayList of plate names to fixed-size array.
		 * Pads with nulls to match expected observation count, {@link #timesSeen}.
		 * Raw output leaves both this array and its PPM array unsorted to
		 * preserve pairing. Natural-order sorting expects non-null elements.
		 *
		 * @param list Observed plate names for one measured tag
		 * @param sort Whether to sort names alphabetically
		 * @return Padded array, or null when the observation list is absent
		 */
		String[] toPlateArray(ArrayList<String> list, boolean sort){
			if(list==null){return null;}
//			double[] array=new double[list.size()];
			String[] array=new String[timesSeen];
			for(int i=0; i<list.size(); i++){
				array[i]=list.get(i);
			}
			if(sort){Arrays.sort(array);}
			return array;
		}

		@Override
		public int compareTo(TagData other){
			return name.compareTo(other.name);
		}
		
		/** Kapa tag identifier */
		final String name;
		/** Associated well name for this tag */
		final String wellName;
		/** Participating wells across plates with this expected tag and positive total Kapa reads */
		int timesSeen=0;

		/** Maps tag names to lists of PPM contamination values */
		LinkedHashMap<String, ArrayList<Double>> ppmMap=new LinkedHashMap<String, ArrayList<Double>>(203);
		/** Maps tag names to lists of associated plate names */
		LinkedHashMap<String, ArrayList<String>> plateNameMap=new LinkedHashMap<String, ArrayList<String>>(203);
		
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Input file path containing plate names and lot numbers */
	private String in1=null;
	/** Output file path for contamination results */
	private String out1=null;
	
	/** URL prefix for JGI API calls */
	private String addressPrefix="https://rqc.jgi.doe.gov/api/plate_ui/page/";
	/** URL suffix for JGI API Kapa data requests */
	private String addressSuffix="/kapa spikein";//"/kapa spikein";
	
	/** Whether to output raw data instead of statistical summary */
	private boolean printRaw=false;
	
	/*--------------------------------------------------------------*/
	
	/** Counted nonempty input lines, including comments. */
	private long linesProcessed=0;
	/** Output-block count, including empty blocks; not a detailed-output row count. */
	private long linesOut=0;
	/** Counted line lengths plus one assumed terminator byte per counted line. */
	private long bytesProcessed=0;
	/** Bytes in counted output blocks, including headers, before compression. */
	private long bytesOut=0;
	
	/** Limit on counted nonempty input lines; nonpositive values impose no limit. */
	private long maxLines=Long.MAX_VALUE;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Input file format specification */
	private final FileFormat ffin1;
	/** Output file format specification */
	private final FileFormat ffout1;
	
	/** JSON parser for processing API responses */
	private final JsonParser jp=new JsonParser();

	/** Maps Kapa tag names to aggregated contamination data */
	private final LinkedHashMap<String, TagData> tagMap=new LinkedHashMap<String, TagData>(203);
	/** Maps plate names to Plate objects for analysis */
	private final LinkedHashMap<String, Plate> plateMap=new LinkedHashMap<String, Plate>(203);
	
	/** Dummy well object used when source well is not found */
	final Well dummy=new Well("X", new JsonObject(), "X");
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Output stream for status messages and errors */
	private PrintStream outstream=System.err;
	/** Whether to output detailed processing information */
	public static boolean verbose=false;
	/** Whether an error has occurred during processing */
	public boolean errorState=false;
	/** Whether to overwrite existing output files */
	private boolean overwrite=true;
	/** Whether to append to existing output files */
	private boolean append=false;
	
}
