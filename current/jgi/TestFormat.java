package jgi;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;

import align2.BandedAlignerConcrete;
import align2.QualityTools;
import barcode.Barcode;
import barcode.BarcodeStats;
import dna.AminoAcid;
import dna.Data;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import gff.GffValidator;
import json.JsonObject;
import json.JsonParser;
import map.IntHashMapBinary;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import server.ServerTools;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import shared.TrimRead;
import sketch.DisplayParams;
import sketch.SendSketch;
import sketch.Sketch;
import sketch.SketchMakerMini;
import sketch.SketchObject;
import sketch.SketchTool;
import stream.ConcurrentReadInputStream;
import stream.FASTQ;
import stream.Read;
import structures.ByteBuilder;
import structures.ListNum;
import structures.LongPair;
import structures.Range;
import structures.SuperLongList;
import tracker.AdapterTracker;
import tracker.KmerTracker;
import tracker.ReadStats;
import var2.BedValidator;
import var2.VCFValidator;

/**
 * Detects input file formats and reports optional full-file summaries.
 * <p>Sequence inputs accumulate read, base, quality, barcode, ZMW, and
 * configured optional merge, trim, sketch, and histogram statistics. GFF, BED,
 * and VCF inputs use bounded validators; VAR inputs load record counts and
 * selected header metadata. Default-enabled sketching can attempt a RefSeq
 * lookup when a sketch is produced.</p>
 *
 * @author Brian Bushnell
 * @date Jan 6, 2018
 *
 */
public class TestFormat{

	/**
	 * Launcher entry point; constructs an instance, processes inputs, and closes
	 * redirected output after processing returns normally.
	 *
	 * @param args command line arguments
	 */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();

		//Create an instance of this class
		TestFormat x=new TestFormat(args);

		//Run the object
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Applies shared read/I/O/sketch/statistics defaults, parses arguments,
	 * records input paths, initializes requested sketch helpers, and checks
	 * selected auxiliary paths, including expected barcode lists, for duplicates.
	 * {@link PreParser} checks help, expands configuration files and selects the
	 * diagnostic stream before report options are parsed.
	 * Enabled length-histogram output is also checked against existing named inputs.
	 * Configured-input classification and scans are deferred to {@link #process(Timer)}.
	 *
	 * @param args command line arguments
	 */
	public TestFormat(String[] args){

		this(new PreParser(args, null, false));
	}

	private TestFormat(PreParser pp){
		this(pp.args, pp.outstream, 0, null);
	}

	private TestFormat(String[] args, java.io.PrintStream status, int fileNumber, ArrayList<String> inputs){
		outstream=status;

		Read.JUNK_MODE=Read.FLAG_JUNK;
		Read.CHANGE_QUALITY=false;
		Read.NULLIFY_BROKEN_QUALITY=true;
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		SketchObject.defaultParams.minProb=0;
		FileFormat.PRINT_WARNING=false;

		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(new File(arg).isFile()){
				in.add(arg);
				continue;
			}else if(a.equals("full")){
				full=Parse.parseBoolean(b);
			}else if(a.equals("bedfields")){
				if(b==null){throw new IllegalArgumentException("bedfields requires auto or a standard-field count");}
				bedFields=b.equalsIgnoreCase("auto") ? 0 : Integer.parseInt(b);
				if(bedFields!=0 && !((bedFields>=3 && bedFields<=9) || bedFields==12)){
					throw new IllegalArgumentException("bedfields must be auto, 3-9, or 12");
				}
			}else if(a.equals("in") || a.equals("in1")){
				in.add(b);
				continue;
			}else if(a.equals("sketchsize")){
				sketchSize=Parse.parseIntKMG(b);
			}else if(a.equalsIgnoreCase("parseZmw") || a.equals("zmw") || a.equals("zmws")){
				parseZmw=Parse.parseBoolean(b);
			}else if(a.equals("barcodes") || a.equals("barcodefile") || a.equals("indexes") || a.equals("indices")){
				barcodeFile=b;
			}else if(a.equals("expectedbarcodes") || a.equals("expectedindexes") || a.equals("expectedindices") || a.equals("barcodelist") || a.equals("indexlist")){
				expectedCodeFile=b;
			}else if(a.equals("hist") || a.equals("hists")){
				if(!Parse.parseBoolean(b)){
					qhistFile=ihistFile=khistFile=bhistFile=lhistFile=gchistFile=zmwhistFile=null;
				}
			}else if(a.equals("qhist") || a.equals("qhistfile")){
				qhistFile=b;
			}else if(a.equals("ihist") || a.equals("ihistfile")){
				ihistFile=b;
			}else if(a.equals("khist") || a.equals("khistfile")){
				khistFile=b;
			}else if(a.equals("bhist") || a.equals("bhistfile") ||
					a.equals("basehist") || a.equals("basehistogram")){
				//Jean: route all aliases through the same local filename and boolean handling.
				if(b==null || b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")){
					bhistFile=null;
//					forceMakeBhist=false;
				}else if(b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")){
//					forceMakeBhist=true;
				}else{
					bhistFile=b;
//					forceMakeBhist=true;
				}
			}else if(a.equals("maxbhistlen") || a.equals("bhistlen")){
				maxBhistLen=Parse.parseIntKMG(b);
			}else if(a.equals("lhist") || a.equals("lhistfile") || a.equals("lengthhistogram")){
				final boolean generic=a.equals("lengthhistogram");
				lhistFile=(generic && "none".equalsIgnoreCase(b) ? null : b);
				if(generic && lhistFile!=null){System.err.println("Set length histogram output to "+lhistFile);}
			}else if(a.equals("zmwhist") || a.equals("zmwhistfile")){
				zmwhistFile=b;
			}else if(a.equals("gchist") || a.equals("gchistfile")){
				gchistFile=b;
			}else if(a.equals("junk") || a.equals("junkfile")){
				junkFile=b;
			}else if(a.equalsIgnoreCase("printBarcodes")){
				printBarcodes=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("printQhist")){
				printQhist=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("printIhist")){
				printIhist=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("printJunk") || a.equals("junk")){
				printJunk=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("printSpeed") || a.equals("speed")){
				printSpeed=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("fast")){
				fast=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("slow")){
				fast=!Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("edist") || a.equalsIgnoreCase("calcedist") || a.equalsIgnoreCase("edits")){
				BarcodeStats.calcEdist=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("sketch") || a.equalsIgnoreCase("card")){
				makeSketch=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("merge")){
				doMerge=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trim")){
				doTrim=Parse.parseBoolean(b);
			}else if(a.equals("dimer") || a.equals("dimers") || a.equalsIgnoreCase("countdimers")){
				countDimers=Parse.parseBoolean(b);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				in.add(arg);
				continue;
			}
			options.add(arg);
		}

		{//Process parser fields
			Parser.processQuality();

//			assert(false) : FASTQ.DETECT_QUALITY+", "+FASTQ.IGNORE_BAD_QUALITY+", "+FASTQ.ASCII_OFFSET;
//			System.err.println(FASTQ.DETECT_QUALITY+", "+FASTQ.IGNORE_BAD_QUALITY+", "+FASTQ.ASCII_OFFSET);

			maxReads=parser.maxReads;
			makeSketch=(makeSketch || parser.loglog);
			SketchObject.targetSketchSize=sketchSize;
//			loglog=(parser.loglog ? CardinalityTracker.makeTracker(parser) : null);
		}
//		assert(false) : sketch+", "+parser.loglog;
		if(makeSketch && in.size()<=1){
			SketchObject.AUTOSIZE=false;
//			SketchObject.defaultParams.minKeyOccuranceCount=2;
			SketchObject.defaultParams.parse("trackcounts", "trackcounts", null);
//			SketchObject.defaultParams.minProb=0;
			SketchObject.postParse();
			tool=new SketchTool(sketchSize, SketchObject.defaultParams);
			smm=new SketchMakerMini(tool, SketchObject.ONE_SKETCH, SketchObject.defaultParams);
		}else{
			tool=null;
			smm=null;
		}

		if(barcodeFile!=null){
			if(barcodeFile.indexOf('#')>0){
//				barcodeFile1=barcodeFile.replace('#', '1');
//				barcodeFile2=barcodeFile.replace('#', '2');
				barcodeFile=barcodeFile.replace('#', 's');
			}
		}

		if(fileNumber>0){
			qhistFile=outputForFile(qhistFile, fileNumber, inputs);
			ihistFile=outputForFile(ihistFile, fileNumber, inputs);
			khistFile=outputForFile(khistFile, fileNumber, inputs);
			bhistFile=outputForFile(bhistFile, fileNumber, inputs);
			lhistFile=outputForFile(lhistFile, fileNumber, inputs);
			gchistFile=outputForFile(gchistFile, fileNumber, inputs);
			zmwhistFile=outputForFile(zmwhistFile, fileNumber, inputs);
			adapterFile=outputForFile(adapterFile, fileNumber, inputs);
			barcodeFile=outputForFile(barcodeFile, fileNumber, inputs);
			junkFile=outputForFile(junkFile, fileNumber, inputs);
			ReadStats.QUAL_HIST_FILE=outputForFile(ReadStats.QUAL_HIST_FILE, fileNumber, inputs);
			ReadStats.BQUAL_HIST_FILE=outputForFile(ReadStats.BQUAL_HIST_FILE, fileNumber, inputs);
			ReadStats.QUAL_COUNT_HIST_FILE=outputForFile(ReadStats.QUAL_COUNT_HIST_FILE, fileNumber, inputs);
			ReadStats.AVG_QUAL_HIST_FILE=outputForFile(ReadStats.AVG_QUAL_HIST_FILE, fileNumber, inputs);
			ReadStats.BQUAL_HIST_OVERALL_FILE=outputForFile(ReadStats.BQUAL_HIST_OVERALL_FILE, fileNumber, inputs);
			ReadStats.MATCH_HIST_FILE=outputForFile(ReadStats.MATCH_HIST_FILE, fileNumber, inputs);
			ReadStats.INSERT_HIST_FILE=outputForFile(ReadStats.INSERT_HIST_FILE, fileNumber, inputs);
			ReadStats.QUAL_ACCURACY_FILE=outputForFile(ReadStats.QUAL_ACCURACY_FILE, fileNumber, inputs);
			ReadStats.INDEL_HIST_FILE=outputForFile(ReadStats.INDEL_HIST_FILE, fileNumber, inputs);
			ReadStats.ERROR_HIST_FILE=outputForFile(ReadStats.ERROR_HIST_FILE, fileNumber, inputs);
			ReadStats.ENTROPY_HIST_FILE=outputForFile(ReadStats.ENTROPY_HIST_FILE, fileNumber, inputs);
			ReadStats.BARCODE_STATS_FILE=outputForFile(ReadStats.BARCODE_STATS_FILE, fileNumber, inputs);
			ReadStats.TIME_HIST_FILE=outputForFile(ReadStats.TIME_HIST_FILE, fileNumber, inputs);
			ReadStats.IDENTITY_HIST_FILE=outputForFile(ReadStats.IDENTITY_HIST_FILE, fileNumber, inputs);
		}
		makeBhist=bhistFile!=null;
		makeLhist=lhistFile!=null;
		makeGChist=gchistFile!=null;
		ReadStats.COLLECT_BASE_STATS=makeBhist;
		ReadStats.COLLECT_GC_STATS=makeGChist;
		ReadStats.BASE_HIST_FILE=bhistFile;
		ReadStats.GC_HIST_FILE=gchistFile;
		//Lengths are already counted once per read in sll; shared collection is unnecessary.
		ReadStats.COLLECT_LENGTH_STATS=false;
		ReadStats.LENGTH_HIST_FILE=null;
		ReadStats.GC_BINS=4000;
		ReadStats.GC_BINS_AUTO=true;

		initialQin=FASTQ.ASCII_OFFSET;
		initialDetectQuality=FASTQ.DETECT_QUALITY;


		//TODO: Check auxiliary outputs other than the length histogram against the
		// input path in single-input mode.
		if(!Tools.testForDuplicateFiles(true, qhistFile, ihistFile, khistFile, bhistFile, lhistFile, gchistFile, zmwhistFile,
				barcodeFile, /*barcodeFile1, barcodeFile2,*/ expectedCodeFile, junkFile)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
		if(full && makeLhist && in.size()==1){checkLengthHistogramOutput();}
	}

	/**
	 * Checks the length destination against existing named inputs before processing.
	 * Protects both raw-writer and process-codec filename spellings.
	 * @throws IllegalArgumentException if the destination aliases an input file
	 * @throws RuntimeException if the file-identity comparison reports an I/O error
	 */
	private void checkLengthHistogramOutput(){
		assert(full && makeLhist && lhistFile!=null) :
			"Constructor validates the enabled path used by printSequenceResults; full="+full+
			", makeLhist="+makeLhist+", lhistFile="+lhistFile;
		final String outputName=lhistFile.trim().replace('\\', '/');
		if(lengthHistogramToStream(outputName)){return;}
		checkOutputPath(outputName, in, "Length histogram output");
		//Raw output replaces pipes; process-backed output can retain the original spelling.
		if(outputName.indexOf('|')>=0){checkOutputPath(outputName.replace('|', '_'), in, "Length histogram output");}
	}

	/** Numbers multi-file outputs in argument order and protects inputs from overwrite. */
	private static String outputForFile(String name, int number, ArrayList<String> inputs){
		if(name==null){return null;}
		name=name.trim().replace('\\', '/');
		if(lengthHistogramToStream(name)){return name;}
		File file=new File(name);
		String path=new File(file.getParent(), number+"."+file.getName()).getPath();
		checkOutputPath(path, inputs, "Output");
		if(path.indexOf('|')>=0){checkOutputPath(path.replace('|', '_'), inputs, "Output");}
		return path;
	}

	/** Checks one possible physical output path, including the reader's bare-name fallback. */
	private static void checkOutputPath(final String outputName, ArrayList<String> inputs, String label){
		assert(outputName!=null) : "The enabled length-output guard must supply a physical filename.";
		final File output=new File(outputName);
		if(!output.exists()){return;}
		for(final String fname : inputs){
			if(fname==null){continue;}
			final String inputName=fname.trim().replace('\\', '/');
			if(inputName.startsWith("jar:")){continue;}
			File input=new File(inputName);
			if(!input.exists() && inputName.indexOf('/')<0 &&
				!inputName.equalsIgnoreCase("stdin") && !inputName.regionMatches(true, 0, "stdin.", 0, 6)){
				input=new File(Data.ROOT_CURRENT+"/"+inputName);
			}
			if(!input.exists()){continue;}
			try{
				if(Files.isSameFile(input.toPath(), output.toPath())){
					throw new IllegalArgumentException(label+" must not overwrite an input file: "+
						outputName+" matches "+fname);
				}
			}catch(IOException e){
				throw new RuntimeException("Could not compare output and input: "+
					outputName+" and "+fname, e);
			}
		}
	}

	/**
	 * Waives file checks only for stream sinks whose writer route is known to use raw output.
	 * Process codecs and BAM backends have different aliases, so ambiguous routes retain protection.
	 * This conservative check does not probe codec availability or open any stream.
	 * @param name Trimmed output name after slash normalization
	 * @return Whether the destination is a proven stream sink
	 */
	private static boolean lengthHistogramToStream(final String name){
		assert(name!=null) : "The enabled length-output guard must supply the writer's destination.";
		final boolean sink=name.equals("stdout") || name.startsWith("stdout.") ||
			name.equals("stderr") || name.startsWith("stderr.") || name.equals("/dev/null");
		if(!sink){return false;}
		//ByteStreamWriter infers BAM from FileFormat's lowercased extension before choosing a backend.
		if(ReadWrite.rawExtension(name.toLowerCase()).equals("bam")){return false;}
		if(name.endsWith(".bz2") || name.endsWith(".xz") || name.endsWith(".dsrc") ||
			name.endsWith(".fqz") || name.endsWith(".ac") || name.endsWith(".zst")){return false;}
		//FileFormat derives subprocess permission independently of the writer's requested flag.
		//ReadWrite can also select an external compressor when FORCE_PIGZ is set.
		if(name.endsWith(".gz") || name.endsWith(".gzip") || name.endsWith(".bgz") || name.endsWith(".bgzip")){
			return false;
		}
		return true;
	}


	/**
	 * Reports each input independently, in argument order.
	 * Throws if processing records a validation or I/O error.
	 * With multiple input paths, skips directories and times each report separately.
	 * @param t Caller-started timer stopped at the end of a single-input report
	 */
	void process(Timer t){
		if(in.size()==1){
			processOne(in.get(0), t, false);
		}else{
			final String[] settings=options.toArray(new String[0]);
			final byte qout=FASTQ.ASCII_OFFSET_OUT;
			final boolean detectOut=FASTQ.DETECT_QUALITY_OUT;
			final ArrayList<String> protectedInputs=new ArrayList<String>(in);
			if(expectedCodeFile!=null){protectedInputs.add(expectedCodeFile);}
			for(int i=0; i<in.size(); i++){
				String fname=in.get(i);
				if(new File(fname).isDirectory()){
					outstream.println("Skipping directory: "+fname);
					continue;
				}
				ReadStats.clear();
				ReadStats.merged=null;
				FASTQ.ASCII_OFFSET=initialQin;
				FASTQ.DETECT_QUALITY=initialDetectQuality;
				FASTQ.ASCII_OFFSET_OUT=qout;
				FASTQ.DETECT_QUALITY_OUT=detectOut;
				TestFormat report=new TestFormat(settings, outstream, i+1, protectedInputs);
				report.processOne(fname, new Timer(), true);
				errorState|=report.errorState;
			}
		}
		if(errorState){throw new RuntimeException("TestFormat encountered a validation or I/O error; results may be incomplete.");}
	}

	/** Probes one input and prints its format-specific report before advancing. */
	private void processOne(String fname, Timer t, boolean label){
		if(!full){
			if(label){System.out.print(fname+"\t");}
			FileFormat.printFormat(fname);
			t.stop();
			if(printSpeed){outstream.println("Time:                         \t"+t);}
			return;
		}
		final FileFormat ff=test(fname);
		long vcfRecords=0;
		if(label && !ff.gff() && !ff.bed() && !ff.vcf()){println("File\t\t"+fname);}
		if(ff.gff()){
			processGff(ff);
		}else if(ff.bed()){
			errorState|=!BedValidator.printResult(BedValidator.validateFile(ff, bedFields), ff, System.out, outstream);
		}else if(ff.vcf()){
			final VCFValidator.Result result=VCFValidator.validateFile(ff);
			vcfRecords=result.records;
			errorState|=!VCFValidator.printResult(result, ff, System.out, outstream);
		}else if(ff.isSequence()){
			processReads(ff);
			printSequenceResults();
		}else if(ff.var()){
			loadVars(ff);
			printVariantResults();
		}else{
			outstream.println("No full-file analysis for format: "+ff.rawExtension());
		}
//		System.err.println(ff);

		t.stop();
		if(printSpeed){
			outstream.println("Time:                         \t"+t);
			if(ff.isSequence()){
				outstream.println("Reads Processed:    "+readsProcessed+" \t"+Tools.format("%.2fk reads/sec", (readsProcessed/(double)(t.elapsed))*1000000));
			}else if(ff.var() || ff.vcf()){
				final long count=variantsProcessed+vcfRecords;
				outstream.println("Vars Processed:     "+count+" \t"+Tools.format("%.2fk vars/sec", (count/(double)(t.elapsed))*1000000));
			}
		}
	}

	/** Reports GFF core-field coverage separately from sequence and variant statistics. */
	private void processGff(final FileFormat ff){
		final GffValidator.Result result=GffValidator.validateFile(ff);
		println("File\t\t"+ff.name());
		println("Format\t\tgff");
		println("Compression\t"+(ff.bgzip() ? "bgzip" : FileFormat.COMPRESSION_ARRAY[ff.compression()]));
		println("ValidationScope\tGFF core fields; attributes, directives, ontology, relationships, and FASTA contents unchecked");
		println("FeatureLines\t"+result.features);
		println("InvalidFeatures\t"+result.invalid);
		println("CommentLines\t"+result.comments);
		println("BlankLines\t"+result.blanks);
		println("UncheckedFastaLines\t"+result.fastaLines);
		if(result.firstError!=null){outstream.println(ff.name()+":"+result.firstErrorLine+": "+result.firstError);}
		if(result.readError){outstream.println("Read/decompression/close failure in "+ff.name());}
		errorState|=!result.passedCoreChecks();
	}

	/**
	 * Prints accumulated VAR record totals and optional header metrics under the
	 * metadata for this input file.
	 */
	void printVariantResults(){
		println("Format\t\t"+FileFormat.FORMAT_ARRAY[format]);
		println("Compression\t"+(bgzip ? "bgzip" : FileFormat.COMPRESSION_ARRAY[compression]));
		println("HeaderLines\t"+headerLinesProcessed);
		println("Variants\t"+variantsProcessed);
		if(ploidy>0){println("Ploidy\t\t"+ploidy);}
		if(pairingRate>0){println("PairingRate\t"+Tools.format("%.4f", pairingRate));}
		if(mapqAvg>0){println("MapqAvg\t\t"+Tools.format("%.2f", mapqAvg));}
		if(totalQualityAvg>0){println("QualityAvg\t\t"+Tools.format("%.2f", totalQualityAvg));}
		if(readLengthAvg>0){println("ReadLengthAvg\t"+Tools.format("%.2f", readLengthAvg));}
	}

	/**
	 * Prints stored metadata and aggregate length statistics, sorting the collected
	 * lengths, plus quality-offset and negative-quality fields when applicable.
	 * With {@code full=false}, returns after those basic summaries. Otherwise sets
	 * {@code ReadStats.overwrite}, writes accumulated ReadStats outputs and the
	 * configured per-read length histogram, selects
	 * amino output when {@code acidsNotBasesProcessed*8>basesProcessed}, and emits
	 * eligible extended and auxiliary summaries.
	 */
	void printSequenceResults(){

		println("Format\t\t"+FileFormat.FORMAT_ARRAY[format]);
		println("Compression\t"+(bgzip ? "bgzip" : FileFormat.COMPRESSION_ARRAY[compression]));
		println("Interleaved\t"+interleaved);
		if(sortOrder!=null){println("SortOrder\t"+sortOrder);}
		println("MaxLen\t\t"+maxLen);
		println("MinLen\t\t"+(minLen<Integer.MAX_VALUE ? minLen : 0));
		println("AvgLen\t\t"+Tools.format("%.2f", basesProcessed/Tools.max(1.0, readsProcessed)));
		sll.sort();
		println("StdevLen\t"+Tools.format("%.2f", sll.stdev()));
		println("ModeLen\t\t"+sll.mode());

		if(format!=FileFormat.FASTA && format!=FileFormat.UNKNOWN){
			println("QualOffset\t"+offset);
			long negatives=simd.Vector.sum(qhist, 0, 127);
			println("NegativeQuals\t"+negatives);
		}
		if(differs){}

		if(!full){return;}

		amino=acidsNotBasesProcessed*8>basesProcessed;
//		System.out.println(acidsProcessed+","+basesProcessed);
		println("");

		ReadStats.overwrite=true;
		errorState|=ReadStats.writeAll();
		if(makeLhist){
			final ReadStats stats=new ReadStats(false);
			stats.writeHistogramToFile(lhistFile, "#Length\tCount\n", sll, false);
			errorState|=stats.errorState;
		}
		if(amino){
			printAminoTop();
		}else{
			printNucleotideTop();
		}

		if(simd.Vector.sum(qhist)>0){
			printQhist();
		}
		if(doMerge && pairsProcessed>0 && !amino && simd.Vector.sum(ihist)>0){
			printIhist();
		}
		if(!amino && barcodeStats.size()>0){
			printBarcodes();
		}
		if(!amino && aTrack.makeSequence()){
			aTrack.writeAdapterConsensus(adapterFile);
		}
		if(!amino && junkProcessed>0){
			printJunk();
		}
	}

	/** Prints first header plus aggregate amino-acid totals, case and symbol classes. */
	void printAminoTop(){
		println("Content\t\tAminoAcids");
		println("FirstHeader\t"+firstHeader);
		println("Sequences\t"+readsProcessed);
		println("Residues\t"+basesProcessed);
		println("-Lowercase\t"+lowerUpperSymbol[0]);
		println("-Uppercase\t"+lowerUpperSymbol[1]);
		println("-Non-Letter\t"+lowerUpperSymbol[2]);
		println("-FullyDefined\t"+AXEGO[0]);
		println("-Stop\t\t"+AXEGO[2]);
		println("-No-call\t"+AXEGO[1]);
		println("-Gap\t\t"+AXEGO[3]);
		println("-Invalid\t"+AXEGO[4]);
	}

	/**
	 * Prints aggregate nucleotide case, symbol-class, GC, configured dimer,
	 * sketch/cardinality, barcode, ZMW and merge summaries. Configured sketch
	 * output can create a kmer-depth histogram, attempt to delete an existing
	 * non-stdio kmer histogram target when no sketch is produced, write or delete
	 * a ZMW histogram, and request a RefSeq JSON top hit.
	 */
	void printNucleotideTop(){

		long GC=ACGTUNIGO[1]+ACGTUNIGO[2];
		long ATU=ACGTUNIGO[0]+ACGTUNIGO[3]+ACGTUNIGO[4];
		long T=ACGTUNIGO[3];
		long U=ACGTUNIGO[4];
		long N=ACGTUNIGO[5];
		long I=ACGTUNIGO[6];
		long G=ACGTUNIGO[7];
		long O=ACGTUNIGO[8];

		println("Content\t\tNucleotides");
		println("Type\t\t"+(U==0 ? "DNA" : T==0 ? "RNA" : "Mixed"));
		println("FirstHeader\t"+firstHeader);
		println("Reads\t\t"+readsProcessed);
		println("-JunkReads\t"+junkProcessed);
		println("-ChastityFail\t"+chastityFail);
		println("-BadPairNames\t"+badPairs);
		println("");
		println("Bases\t\t"+basesProcessed);
		println("-Lowercase\t"+lowerUpperSymbol[0]);
		println("-Uppercase\t"+lowerUpperSymbol[1]);
		println("-Non-Letter\t"+lowerUpperSymbol[2]);
		println("-FullyDefined\t"+(GC+ATU));
		println("-No-call\t"+(N));
		println("-Degenerate\t"+(I));
		println("-Gap\t\t"+(G));
		println("-Invalid\t"+(O));
		println("");
		println("GC\t\t"+Tools.format("%.3f", GC*1.0/(GC+ATU)));
		if(makeGChist){
			println("-GCMedian\t"+Tools.format("%.3f", ReadStats.GCMedian));
			println("-GCMode\t\t"+Tools.format("%.3f", ReadStats.GCMode));
			println("-GCSTDev\t"+Tools.format("%.3f", ReadStats.GCSTDev));
			println("");
		}
		if(countDimers){
			println("Strandedness\t"+Tools.format("%.3f", dimers.strandedness()));
			println("AAATRatio\t"+Tools.format("%.3f", dimers.AAAT()));
			println("CCCGRatio\t"+Tools.format("%.3f", dimers.CCCG()));
			println("HHRatio\t\t"+Tools.format("%.3f", dimers.HH()));
			println("PPRatio\t\t"+Tools.format("%.3f", dimers.PP()));
			println("");
		}
//		if(loglog!=null){println("Cardinality\t"+loglog.cardinality());}
		if(smm!=null){
			sketch=smm.toSketch(smm.pacBioDetected ? 2 : 1);
//			System.err.println(smm.pacBioDetected);
			println("Cardinality\t"+(sketch==null ? 0 : sketch.genomeSizeEstimate()));
			println("Cardinality_3+\t"+(sketch==null ? 0 : sketch.genomeSizeEstimate(3)));
			if(khistFile!=null){
				if(sketch!=null){
					ArrayList<LongPair> list=sketch.toKhist();
					ByteStreamWriter bsw=new ByteStreamWriter(khistFile, true, false, false);
					bsw.start();
					bsw.println("#Depth\tCount");
					for(LongPair lp : list){
						bsw.print(lp.a).print('\t').print(lp.b).nl();
					}
					errorState|=bsw.poisonAndWait();
				}else{
					try{
						if(!FileFormat.isStdio(khistFile) && new File(khistFile).exists()){
							new File(khistFile).delete();
						}
					}catch(Exception e){
						e.printStackTrace();
					}
				}
			}
			if(zmwhistFile!=null){
				if(parseZmw && zmwMap.size()>0){
					IntHashMapBinary counts=zmwMap.toCountHistogram();
					int[] keys=counts.toKeyArray();
					Arrays.sort(keys);
					ByteStreamWriter bsw=new ByteStreamWriter(zmwhistFile, true, false, false);
					bsw.start();
					bsw.println("#Passes\tCount");
					for(int i=0, prev=0; i<keys.length; i++){
						int key=keys[i];
						int value=counts.get(key);
						while(prev<key-1){
							prev++;
							bsw.print(prev).print('\t').print(0).nl();
						}
						bsw.print(key).print('\t').print(value).nl();
						prev=key;
					}
					errorState|=bsw.poisonAndWait();

				}else{
					ReadWrite.delete(zmwhistFile, false);
				}
			}
			if(sketch!=null){
				ServerTools.suppressErrors=true;
				String results=SendSketch.sendSketch(sketch, "refseq", DisplayParams.FORMAT_JSON, 0);
//				assert(results!=null) : results+", "+sketch.toString();
				if(results!=null){
					JsonObject all=JsonParser.parseJsonObjectStatic(results);
//					System.err.println(all);
					if(all!=null && all.jmapSize()>0){
						JsonObject topHit=null;
						for(String key : all.jmap.keySet()){
							JsonObject hit=all.jmap.get(key);
							topHit=hit;
							break;
						}
						println("Organism\t"+topHit.getString("taxName"));
						println("TaxID   \t"+topHit.getLong("TaxID"));
					}
				}
			}
		}
		println("Barcodes\t"+barcodeStats.size());
		println("ZMWs    \t"+zmwMap.cardinality());
		if(doMerge && pairsProcessed>0){
			final long numMerged=simd.Vector.sum(ihist);
			final double insertAvg=Tools.averageHistogram(ihist);
			final int insertMode=Tools.maxIndex(ihist);
			final double mergeFraction=(numMerged/(1.0*Tools.max(mergeAttempts, 1)));
			final double adapterBaseFraction=(adapterBases/(1.0*Tools.max(basesProcessed, 1)));
			final double adapterReadFraction=(adapterReads/(1.0*Tools.max(readsProcessed, 1)));
			println("\nMergable\t"+Tools.format("%.2f%%", 100*mergeFraction));
			if(mergeFraction>0.02){
				println("-InsertMean\t"+Tools.format("%.2f", insertAvg));
				println("-InsertMode\t"+insertMode);
				println("-AdapterReads\t"+Tools.format("%.3f%%", 100*adapterReadFraction));
				println("-AdapterBases\t"+Tools.format("%.3f%%", 100*adapterBaseFraction));
				if(aTrack.makeSequence()){
					println("-Adapter1\t"+aTrack.seq1);
					println("-Adapter2\t"+aTrack.seq2);
				}
			}
		}
	}

	/**
	 * Prints aggregate quality statistics; means exclude nonpositive qualities,
	 * while the score range, optional inline histogram and optional file output
	 * include every occupied {@code qhist} bin after subtracting {@link #qOffset}.
	 * Trim percentages are emitted only under {@link #doTrim}; {@link #qhistFile}
	 * is written only when it is configured and {@code sum(qhist)>0}.  File-write
	 * failures caught here set this instance's accumulated error state.
	 */
	void printQhist(){
		long qSum=0;
		double errorSum=0;
		long qCalled=0;
		for(int q=1, qo=1+qOffset; qo<qhist.length; q++, qo++){
			long count=qhist[qo];
			qCalled+=count;
			qSum+=q*count;
			errorSum+=(count*QualityTools.PROB_ERROR[q]);
		}
		qCalled=Tools.max(1, qCalled);
		double avg=qSum/(double)qCalled;
		double errorAvg=errorSum/qCalled;
		double logAvg=QualityTools.probErrorToPhredDouble(errorAvg);
		double trimMult=100.0/(Tools.max(basesProcessed, 1));
		println("\nQErrorRate\t"+Tools.format("%.3f%%", 100*errorAvg));
		println("-QAvgLog\t"+Tools.format("%.2f", logAvg));
		println("-QAvgLinear\t"+Tools.format("%.2f", avg));
		println("-qMinUncalled\t"+qMinUncalled);
		println("-qMaxUncalled\t"+qMaxUncalled);
		println("-qMinCalled\t"+qMinCalled);
		println("-qMaxCalled\t"+qMaxCalled);
		println("-qScoreRange\t"+qhistToRangeString(qhist));

		if(doTrim){
			println("-TrimmedAtQ5\t"+Tools.format("%.2f%%", trimhist[5]*trimMult));
			println("-TrimmedAtQ10\t"+Tools.format("%.2f%%", trimhist[10]*trimMult));
			println("-TrimmedAtQ15\t"+Tools.format("%.2f%%", trimhist[15]*trimMult));
			println("-TrimmedAtQ20\t"+Tools.format("%.2f%%", trimhist[20]*trimMult));
//			println("-TrimmedAtQ25\t"+Tools.format("%.2f%%", trimhist[25]*trimMult));
//			println("-TrimmedAtQ30\t"+Tools.format("%.2f%%", trimhist[30]*trimMult));
		}

		if(printQhist){
			println("\nQhist:");
			for(int i=0; i<qhist.length; i++){
				long q=qhist[i];
				if(q>0){println((i-qOffset)+"\t\t"+q);}
			}
		}
		if(qhistFile!=null && simd.Vector.sum(qhist)>0){
			try{
				StringBuilder sb=new StringBuilder();
				sb.append("#QErrorRate\t"+Tools.format("%.3f%%\n", 100*errorAvg));
				sb.append("#QAvgLog\t"+Tools.format("%.2f\n", logAvg));
				sb.append("#QAvgLinear\t"+Tools.format("%.2f", avg));
				printToFileOffset(qhist, true, sb.toString(), qhistFile, qOffset);
			}catch(Throwable e){
				System.err.println("ERROR - Could not write qhist: "+e.toString());
				errorState=true;
			}
		}
	}

	/**
	 * Renders contiguous runs of positive quality-histogram bins as a
	 * comma-delimited range string, or an empty string when no bin is occupied.
	 *
	 * @param qhist non-null quality-bin counts stored with {@link #qOffset}
	 * @return compact range description for positive bins
	 */
	static String qhistToRangeString(long[] qhist){
		ArrayList<Range> list=qhistToRanges(qhist);
		if(list.isEmpty()){return "";}
		ByteBuilder bb=new ByteBuilder();
		for(Range r : list){
			if(!bb.isEmpty()){bb.comma();}
			r.appendTo(bb);
		}
		return bb.toString();
	}

	/**
	 * Allocates one {@link Range} for each contiguous positive-bin run, converting
	 * each occupied array index to a quality value by subtracting the fixed
	 * offset 128.
	 *
	 * @param qhist non-null quality-bin counts stored with {@link #qOffset}
	 * @return ordered ranges covering all positive bins
	 */
	static ArrayList<Range> qhistToRanges(long[] qhist){
		ArrayList<Range> list=new ArrayList<Range>();
		Range current=null;
		for(int i=0; i<qhist.length; i++){
			final long count=qhist[i];
			final int q=i-128;
			if(count>0){
				if(current==null){
					current=new Range(q, q);
					list.add(current);
				}else if(current.touches(q)){
					current.absorb(q);
				}else{
					current=new Range(q, q);
					list.add(current);
				}
			}
		}
		return list;
	}

	/**
	 * Calculates insert and adapter statistics from accumulated merge counters.
	 * {@link #printIhist} gates only standard-output rows for occupied insert
	 * bins; a configured {@link #ihistFile} receives mean, mode, adapter-read and
	 * adapter-base headers plus occupied insert bins.  File-write failures caught
	 * here set this instance's accumulated error state.
	 */
	void printIhist(){

		final long numMerged=simd.Vector.sum(ihist);
		final double insertAvg=Tools.averageHistogram(ihist);
		final int insertMode=Tools.maxIndex(ihist);
		final double mergeFraction=(numMerged/(1.0*Tools.max(mergeAttempts, 1)));
		final double adapterBaseFraction=(adapterBases/(1.0*Tools.max(basesProcessed, 1)));
		final double adapterReadFraction=(adapterReads/(1.0*Tools.max(readsProcessed, 1)));
		if(printIhist){
			println("\nIhist:");
			for(int i=0; i<ihist.length; i++){
				long q=ihist[i];
				if(q>0){println(i+"\t\t"+q);}
			}
		}

		if(ihistFile!=null){
			try{
				StringBuilder sb=new StringBuilder();
				sb.append("#InsertMean\t"+Tools.format("%.2f\n", insertAvg));
				sb.append("#InsertMode\t"+insertMode+"\n");
				sb.append("#AdapterReads\t"+Tools.format("%.2f%%\n", 100*adapterReadFraction));
				sb.append("#AdapterBases\t"+Tools.format("%.2f%%\n", 100*adapterBaseFraction));
				printToFile(ihist, true, sb.toString(), ihistFile);
			}catch(Throwable e){
				System.err.println("ERROR - Could not write ihist: "+e.toString());
				errorState=true;
			}
		}
	}

	/**
	 * Writes optional barcode-file output, recalculates aggregate barcode
	 * statistics, and prints aggregate barcode statistics in both single- and
	 * paired-barcode modes.  Paired-barcode mode mutates
	 * {@link BarcodeStats#leftStats} and {@link BarcodeStats#rightStats} before
	 * adding Barcode1 and Barcode2 summaries; the optional barcode list is printed
	 * only under {@link #printBarcodes}. After optional file output, the sticky
	 * shared {@link BarcodeStats#errorState} flag is accumulated into this
	 * instance's error state without resetting it. This does not provide per-call
	 * error attribution for concurrent writers.
	 */
	void printBarcodes(){
		final BarcodeStats bs=barcodeStats;

		if(barcodeFile!=null){
			bs.printToFile(barcodeFile, true);
			errorState|=BarcodeStats.errorState;//Jean: preserve delegated and earlier shared writer errors.
		}

		println("");
		if(barcodesPerRead>1){
			bs.leftStats=bs.makeLeft();
			bs.rightStats=bs.makeRight();
			bs.calcStats();
			println(bs.toStats("Barcodes"));
			bs.leftStats.calcStats();
			println(bs.leftStats.toStats("Barcode1"));
			bs.rightStats.calcStats();
			println(bs.rightStats.toStats("Barcode2"));
		}else{
			bs.calcStats();
			println(bs.toStats(""));
		}

		if(printBarcodes){
			ArrayList<Barcode> list=bs.toList();
			println("\nBarcodeList:");
			for(Barcode bc : list){println(bc);}
		}
	}

	/**
	 * Emits the headers collected for the optional junk list.  Worker threads add
	 * to that list only when {@link #printJunk} is enabled; the same flag gates
	 * standard-output listing, while configured {@link #junkFile} output writes
	 * the collected list independently of that flag.  The path is selected by the
	 * earlier {@code junk}/{@code junkfile} parser branch.  File-write failures
	 * caught here set this instance's accumulated error state.
	 */
	void printJunk(){
		if(printJunk){
			println("\nJunkList:");
			for(String s : invalidHeaders){
				println(s);
			}
		}

		if(junkFile!=null){
			try{
				TextStreamWriter tsw=new TextStreamWriter(junkFile, true, false, false);
				tsw.start();
				for(String s : invalidHeaders){
					tsw.println(s);
				}
				errorState|=tsw.poisonAndWait();
			}catch(Throwable e){
				System.err.println("ERROR - Could not write junk file: "+e.toString());
				errorState=true;
			}
		}
	}

	/** Emits one report line to standard output. */
	void println(Object o){System.out.println(o);}

	/**
	 * Classifies one configured non-null input path. The name-based probe avoids
	 * file reads; the second factory call requests subprocess permission, allows
	 * file reads, and requests forced content probing subject to FileFormat's
	 * conditions, using the first call's format hint. When that second request
	 * returns a descriptor, this method selectively updates this instance's
	 * format, compression, and format-specific state. FASTQ probing temporarily
	 * forces {@code FASTQ.ASCII_OFFSET=33} and restores it only after
	 * {@code testInterleavedAndQuality} returns normally; FASTA records
	 * interleaving and SAM/BAM records sort order.
	 *
	 * @param fname non-null configured input path
	 * @return metadata returned by the second probe request
	 */
	private FileFormat test(String fname){
		FileFormat ffName=FileFormat.testInput(fname, FileFormat.FASTQ, null, false, false, false);
		FileFormat ffContent=FileFormat.testInput(fname, ffName.format(), null, true, true, true);
		FileFormat ff=ffContent;

//		offset=33;
//		maxLen=0;
//		minLen=Integer.MAX_VALUE;
//		interleaved=false;

//		assert(false) : ffName+"\n"+ffContent;
		if(ff==null){
			System.out.println("null");
		}else{
			format=ff.format();
			compression=ff.compression();
			bgzip=ff.bgzip();
			if(ff.fastq()){
				byte qold=stream.FASTQ.ASCII_OFFSET;
				stream.FASTQ.ASCII_OFFSET=33;
				int[] qi=FileFormat.testInterleavedAndQuality(fname, false);
				offset=qi[0];
				interleaved=(qi[1]==FileFormat.INTERLEAVED);
				maxLen=Tools.max(maxLen, qi[2]);
				minLen=Tools.min(minLen, qi[2]);
				barcodesPerRead=qi[4];
				barcodeDelimiter=(byte)qi[5];
				stream.FASTQ.ASCII_OFFSET=qold;
			}else if(ff.fasta()){
				interleaved=stream.FASTQ.testInterleavedFasta(fname, false);
			}else if(ff.samOrBam()){
				sortOrder=ff.sortOrder();
			}
		}

		return ff;
	}

	/**
	 * Streams one sequence input through worker threads and accumulates their
	 * per-input results. When {@link #initialQin} is nonnegative, its stored
	 * FASTQ offset and detection state are restored before opening the reader.
	 * The CRIS is started before per-input barcode statistics and any
	 * expected-code list are initialized; after {@link #spawnThreads(FileFormat,
	 * ConcurrentReadInputStream)} returns normally, this method calls
	 * {@link ReadWrite#closeStream(stream.ConcurrentReadStreamInterface)} and accumulates
	 * the returned error flag.
	 *
	 * @param ff non-null sequence format metadata selected by {@link #test(String)}
	 */
	void processReads(FileFormat ff){

		if(initialQin>=0){
			FASTQ.ASCII_OFFSET=initialQin;
			FASTQ.DETECT_QUALITY=initialDetectQuality;
		}

		final ConcurrentReadInputStream cris;
		{
			cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ff, null);
			cris.start();
		}
		final boolean paired=cris.paired();
		barcodeStats=new BarcodeStats((char)barcodeDelimiter, barcodesPerRead, "Full");
		barcodeStats.length1=ff.barcodeLength(1);
		barcodeStats.length2=ff.barcodeLength(2);
		if(expectedCodeFile!=null){
			barcodeStats.loadBarcodeList(expectedCodeFile, barcodeDelimiter, false, false);
		}
		spawnThreads(ff, cris);

		errorState|=ReadWrite.closeStream(cris);
		if(verbose){outstream.println("Finished.");}
	}

	/**
	 * Loads VAR summary metadata through EOF; blank lines are skipped, not
	 * treated as EOF. Nonheader records increment only
	 * {@link #variantsProcessed}. Header lines increment
	 * {@link #headerLinesProcessed}, assert that a second tab-delimited field is
	 * present, and selectively replace stored numeric metrics for recognized
	 * keys; unknown keys with values are ignored after the split-field assertion.
	 * Complete VAR records are not validated here, accumulated state is not
	 * globally reset, and the input close result is ORed into this instance's
	 * accumulated error state only after normal EOF parsing reaches the close
	 * call.
	 */
	void loadVars(FileFormat ff){
		final ByteFile bf=ByteFile.makeByteFile(ff);
		final byte delimiter='\t';
		byte[] line=bf.nextLine();
		while(line!=null){
			if(line.length==0){line=bf.nextLine(); continue;}
			if(line[0]!='#'){
				variantsProcessed++;
//				Var v=new Var(line, delimiter);
			}else{
				headerLinesProcessed++;
				String[] split=new String(line).split("\t");
				String a=split[0], b=(split.length>1 ? split[1] : null);
				assert(split.length>1) : new String(line);
				if(a.equalsIgnoreCase("#ploidy")){
					ploidy=Integer.parseInt(b);
				}else if(a.equalsIgnoreCase("#pairingRate")){
					pairingRate=Double.parseDouble(b);
				}else if(a.equalsIgnoreCase("#totalQualityAvg")){
					totalQualityAvg=Double.parseDouble(b);
				}else if(a.equalsIgnoreCase("#mapqAvg")){
					mapqAvg=Double.parseDouble(b);
				}else if(a.equalsIgnoreCase("#readLengthAvg")){
					readLengthAvg=Double.parseDouble(b);
				}
			}
			line=bf.nextLine();
		}
		errorState|=bf.close();
	}


	/*--------------------------------------------------------------*/

	/**
	 * Builds the ASCII base classifier used for sequence-content bins.
	 * A/C/G/T/U/N, IUPAC degenerate letters, dash, and other ASCII bytes map
	 * to the ACGTUNIGO nucleotide buckets; negative bytes are handled by
	 * {@link TestThread#processRead(Read)} before this table is indexed.
	 */
	private static final byte[] makeToNum(){
		byte[] array=new byte[128];
		Arrays.fill(array, (byte)8);
		array['a']=array['A']=0;
		array['c']=array['C']=1;
		array['g']=array['G']=2;
		array['t']=array['T']=3;
		array['u']=array['U']=4;
		array['n']=array['N']=5;
		array['-']=7;
		for(byte b : AminoAcid.degenerateBases){
			if(Character.isLetter(b)){
				array[b]=array[Tools.toLowerCase(b)]=6;
			}
		}
		return array;
	}

	/**
	 * Builds the ASCII amino-acid classifier used for amino, no-call, stop,
	 * gap, and invalid residue bins.
	 */
	private static final byte[] makeToAmino(){
		byte[] array=new byte[128];
		Arrays.fill(array, (byte)4);
		for(AminoAcid aa : AminoAcid.AlphabeticalAAs){
			array[aa.letter]=0;
			array[Tools.toLowerCase(aa.letter)]=0;
		}
		array['X']=array['x']=array['.']=1;
		array['*']=2;
		array['-']=3;
		return array;
	}

	/**
	 * Builds a lookup marking ASCII letters that are amino acids but not
	 * recognized as nucleotide codes.
	 */
	private static final byte[] makeAminoOnly(){
		byte[] array=new byte[128];
		Arrays.fill(array, (byte)0);
		for(int i=0; i<128; i++){
			if(Character.isLetter(i) && AminoAcid.acidToNumberExtended[i]>=0 && AminoAcid.baseToNumberExtended[i]<0){array[i]=1;}
		}
		return array;
	}

	/**
	 * Builds the ASCII lower/upper/symbol classifier used for case counts.
	 */
	private static final byte[] makeToLUS(){
		byte[] array=new byte[128];
		for(int i=0; i<128; i++){
			if(Tools.isLowerCase(i)){
				array[i]=0;
			}else if(Tools.isUpperCase(i)){
				array[i]=1;
			}else{
				array[i]=2;
			}
		}
		return array;
	}

	/** Returns {@code 7} for negative bytes, or the precomputed ASCII base bin. */
	private static byte toNum(byte b){
		return b<0 ? 7 : toNum[b];
	}

	/** Returns the symbol bin for negative bytes, or the precomputed ASCII case bin. */
	private static byte toLUS(byte b){
		return b<0 ? 2 : toLUS[b];
	}

	/*--------------------------------------------------------------*/

	/**
	 * Runs one worker inline or starts and joins multiple workers. After those
	 * calls return, merges each worker's recorded state and sets errorState if
	 * any worker reports unsuccessful completion. Unchecked worker failures
	 * retain the separately tracked terminal-propagation and queue-release
	 * limitations.
	 */
	private void spawnThreads(final FileFormat ff, final ConcurrentReadInputStream cris){

		//Do anything necessary prior to processing

		//Determine how many threads may be used
		int threads=Shared.threads();
		if(threads>=48){
			threads=Tools.min(40, threads/2);
		}

		//Fill a list with ProcessThreads
		ArrayList<TestThread> alpt=new ArrayList<TestThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new TestThread(ff, cris));
		}

		boolean success=true;
		if(threads<2){
			alpt.get(0).run();
		}else{

			//Start the threads
			for(TestThread pt : alpt){
				pt.start();
			}

			//Wait for completion of all threads
			for(TestThread pt : alpt){

				//Wait until this thread has terminated
				while(pt.getState()!=Thread.State.TERMINATED){
					try{
						//Attempt a join operation
						pt.join();
					}catch(InterruptedException e){
						//Potentially handle this, if it is expected to occur
						e.printStackTrace();
					}
				}
			}
		}

		//Accumulate per-thread statistics
		for(TestThread pt : alpt){
			//Accumulate per-thread statistics
			readsProcessed+=pt.readsProcessed_T;
			pairsProcessed+=pt.pairsProcessed_T;
			basesProcessed+=pt.basesProcessed_T;
			mergeAttempts+=pt.mergeAttempts_T;
			success&=pt.success_T;

			acidsNotBasesProcessed+=pt.acidsNotBasesProcessed_T;
			junkProcessed+=pt.junkProcessed_T;
			chastityFail+=pt.chastityFail_T;
			badPairs+=pt.badPairs_T;
			adapterBases+=pt.adapterBases_T;
			adapterReads+=pt.adapterReads_T;

			minLen=Tools.min(minLen, pt.minLen_T);
			maxLen=Tools.max(maxLen, pt.maxLen_T);
			sll.add(pt.sllT);
			if(parseZmw && pt.parseZmwT){
				zmwMap.incrementAll(pt.zmwMapT);
			}else{
				parseZmw=false;
			}

			qMinUncalled=Tools.min(qMinUncalled, pt.qMinUncalledT);
			qMaxUncalled=Tools.max(qMaxUncalled, pt.qMaxUncalledT);
			qMinCalled=Tools.min(qMinCalled, pt.qMinCalledT);
			qMaxCalled=Tools.max(qMaxCalled, pt.qMaxCalledT);

			add(ACGTUNIGO, pt.ACGTUNIGO_T);
			add(AXEGO, pt.AXEGO_T);
			add(lowerUpperSymbol, pt.lowerUpperSymbol_T);
			add(qhist, pt.qhist_T);
			add(ihist, pt.ihist_T);
			add(trimhist, pt.trimhist_T);
			dimers.add(pt.dimersT);

			barcodeStats.merge(pt.barcodeStats_T);
			aTrack.merge(pt.aTrack_T);
			invalidHeaders.addAll(pt.invalidHeaders_T);

			if(makeSketch){
				smm.add(pt.smm_T);
			}
		}

		//Track whether any threads failed
		if(!success){errorState=true;}

		//Do anything necessary after processing
	}

	/**
	 * Writes a histogram with no index offset.
	 *
	 * @param hist bin counts indexed from zero
	 * @param nzo when true, write only bins with counts greater than zero
	 * @param header non-null text emitted before the tabular bins
	 * @param fname destination file name
	 */
	private void printToFile(long[] hist, boolean nzo, String header, String fname){
		printToFileOffset(hist, nzo, header, fname, 0);
	}

	/**
	 * Writes a header followed by histogram rows whose first column is
	 * {@code i-offset}; only {@link ByteStreamWriter#poisonAndWait()} contributes
	 * to this instance's accumulated error state here.
	 *
	 * @param hist bin counts indexed from zero
	 * @param nzo when true, skip bins whose counts are not positive
	 * @param header non-null text emitted before the tabular bins
	 * @param fname destination file name
	 * @param offset value subtracted from each emitted bin index
	 */
	private void printToFileOffset(long[] hist, boolean nzo, String header, String fname, int offset){
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, false);
		bsw.start();
		bsw.println(header.getBytes());
		for(int i=0; i<hist.length; i++){
			long x=hist[i];
			if(!nzo || x>0){
				bsw.print(i-offset);
				bsw.print('\t');
				bsw.print(x);
				bsw.print('\n');
			}
		}
		errorState|=bsw.poisonAndWait();
	}

	/** Adds source elements into a destination with at least source.length bins. */
	private static void add(long[] dest, long[] source){
		for(int i=0; i<source.length; i++){
			dest[i]+=source[i];
		}
	}

	private final class TestThread extends Thread{

		/** Captures shared input state and allocates an optional thread-local sketcher. */
		TestThread(FileFormat ff_, ConcurrentReadInputStream cris_){
			ff=ff_;
			cris=cris_;
			if(makeSketch){
				smm_T=new SketchMakerMini(tool, 0, SketchObject.defaultParams);
			}else{
				smm_T=null;
			}
		}

		/** Processes lists from the shared reader and marks success only after return. */
		@Override
		public void run(){
			//TODO: Probable bug - an unchecked worker failure can strand upstream queue users;
			//success_T records failure only after joins, so a terminal-propagation audit is still needed.
			processInThread();
			success_T=true;
		}

		/**
		 * Pulls read lists to normal exhaustion, samples first-list metadata, and
		 * returns each list reached along that path.
		 */
		void processInThread(){

			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ff==null || ff.samOrBam()) || (r.mate!=null)==cris.paired());
				if(parseZmw){
					try{
						int zmw=Parse.parseZmw(r.id);
						parseZmwT=(zmw>=0 && zmw<=1000000000);
					}catch(Exception e){}
				}
				if(r.numericID==0){
					synchronized(cris){
						assert(firstHeader==null);
						firstHeader=r.id;
					}
				}
			}

			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");}

				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					final Read r2=r1.mate;
					processPair(r1, r2);
				}

				cris.returnList(ln);
				if(verbose){outstream.println("Returned a list.");}
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}

		/** Updates per-read counts and optional pair, merge, insert, and adapter counters. */
		void processPair(Read r1, Read r2){
			assert(r1!=null);
			processRead(r1);
			processRead(r2);

			if(r2!=null){
				pairsProcessed_T++;
				String s1=r1==null ? null : r1.id;
				String s2=r2==null ? null : r2.id;
				boolean b=FASTQ.testPairNames(s1, s2, true);
				if(!b){badPairs_T++;}

				if(doMerge && r1.length()>10 && r1.mateLength()>10){
					mergeAttempts_T++;
					final int insert=BBMerge.findOverlapLoose(r1, r2, false);
					if(insert>0){
						ihist_T[Tools.min(insert, ihist_T.length-1)]++;
						int max=Tools.max(r1.length(), r2.length());
						if(insert<max){
							int trim1=(Tools.max(r1.length()-insert, 0));
							int trim2=(Tools.max(r2.length()-insert, 0));
							if(trim1>0){
								adapterBases_T+=trim1;
								adapterReads_T++;
							}
							if(trim2>0){
								adapterBases_T+=trim2;
								adapterReads_T++;
							}
							aTrack_T.storeAdapterSequence(r1, insert);
							aTrack_T.storeAdapterSequence(r2, insert);
						}
					}
				}
			}
		}

		/**
		 * Treats a null read as a no-op; otherwise records each read's length
		 * and enabled or available sketch, trim, base, quality, base-histogram,
		 * and GC-histogram observations to thread-local state. ZMW and barcode
		 * observations are limited to pairnum()==0.
		 */
		void processRead(Read r){
			if(r==null){return;}
			final byte[] bases=r.bases;
			final byte[] quals=r.quality;
			final int len=r.length();
			readsProcessed_T++;
			basesProcessed_T+=len;
			maxLen_T=Tools.max(len, maxLen_T);
			minLen_T=Tools.min(len, minLen_T);
			sllT.add(len);

			if(parseZmwT && r.pairnum()==0){
				int zmw=-1;
				try{
					zmw=Parse.parseZmw(r.id);
				}catch(Exception e){
					e.printStackTrace();
				}
				if(zmw>=0){
					zmwMapT.increment(zmw);
				}else{
					parseZmwT=false;
				}
			}

			if(makeBhist){
				if(maxBhistLen<1 || r.length()<=maxBhistLen){
					readstatsT.addToBaseHistogram(r);
				}
			}
			//sllT already records each read's length; the ReadStats helper would count mates twice.
			if(makeGChist){readstatsT.addToGCHistogram(r);}

			boolean cf=r.failsChastity(false);
			if(r.junk() || cf){
				if(r.junk()){junkProcessed_T++;}
				if(cf){chastityFail_T++;}
				if(printJunk){invalidHeaders_T.add(r.id);}
			}

			if(r.pairnum()==0){addBarcode(r);}

			if(bases!=null){

				if(doTrim){
					testTrim(bases, quals);
				}

//				if(loglog!=null){loglog.hash(r);}
				if(smm_T!=null){smm_T.processRead(r);}
//				if(fast){
//					for(byte b : bases){
//						ACGTUNIGO[toNum[b]]++;
//						lowerUpperSymbol[toLUS[b]]++;
//						AXEGO[toAmino[b]]++;
//						acidsNotBasesProcessed+=aminoOnly[b];
//					}
//				}else{
					for(byte b : bases){
						if(b>=0){
							ACGTUNIGO_T[toNum[b]]++;
							lowerUpperSymbol_T[toLUS[b]]++;
							AXEGO_T[toAmino[b]]++;
							acidsNotBasesProcessed_T+=aminoOnly[b];
						}else{
							ACGTUNIGO_T[8]++;
							lowerUpperSymbol_T[2]++;
							AXEGO_T[4]++;
						}
					}
//				}
				if(countDimers){dimersT.add(bases);}
			}
			if(quals!=null){
				for(int i=0; i<quals.length; i++){
					byte q=quals[i];
					byte b=bases[i];
					qhist_T[q+128]++;

					if(AminoAcid.isFullyDefined(b)){
						qMinCalledT=Tools.min(q, qMinCalledT);
						qMaxCalledT=Tools.max(q, qMaxCalledT);
					}else{
						qMinUncalledT=Tools.min(q, qMinUncalledT);
						qMaxUncalledT=Tools.max(q, qMaxUncalledT);
					}
				}
			}
		}

		/**
		 * Records optimal trimming totals for Q5..Q20 when qualities are present,
		 * or a Q5 fallback credited to Q10/Q15/Q20/Q25/Q30 otherwise.
		 */
		void testTrim(byte[] bases, byte[] quals){
			if(quals!=null){
				for(int trimq=5; trimq<=20; trimq++){
					long packed=TrimRead.testOptimal(bases, quals, QualityTools.PROB_ERROR[trimq]);
					int a0=(int)((packed>>32)&0xFFFFFFFFL);
					int b0=(int)((packed)&0xFFFFFFFFL);
					trimhist_T[trimq]+=a0+b0;
				}
			}else{
				long packed=TrimRead.testOptimal(bases, quals, QualityTools.PROB_ERROR[5]);
				int a0=(int)((packed>>32)&0xFFFFFFFFL);
				int b0=(int)((packed)&0xFFFFFFFFL);
				trimhist_T[10]+=a0+b0;
				trimhist_T[15]+=a0+b0;
				trimhist_T[20]+=a0+b0;
				trimhist_T[25]+=a0+b0;
				trimhist_T[30]+=a0+b0;
			}
		}

		/** Adds a read's barcode to this worker's barcode accumulator when present.
		 * processRead calls this for pairnum()==0. */
		void addBarcode(Read r){
			String code=r.barcode(false);
			if(code==null){return;}
			barcodeStats_T.increment(code, 1);
		}

		/* Thread-local status, reader handles, counters, histograms, and optional helpers. */
		boolean parseZmwT=false;
		private boolean success_T=false;

		private final FileFormat ff;
		private final ConcurrentReadInputStream cris;

		private long readsProcessed_T=0;
		private long pairsProcessed_T=0;
		private long basesProcessed_T=0;
		private long mergeAttempts_T=0;
		private long acidsNotBasesProcessed_T=0;
		private long junkProcessed_T=0;
		private long chastityFail_T=0;
		private long badPairs_T=0;
		private long adapterBases_T=0;
		private long adapterReads_T=0;

		private int qMinUncalledT=999;
		private int qMaxUncalledT=-999;
		private int qMinCalledT=999;
		private int qMaxCalledT=-999;

		private long[] ACGTUNIGO_T=new long[9];
		private long[] AXEGO_T=new long[5];
		private long[] lowerUpperSymbol_T=new long[3];
		private long[] qhist_T=new long[256];
		private long[] ihist_T=new long[1000];
		private long[] trimhist_T=new long[51];
		private KmerTracker dimersT=new KmerTracker(2, 0);
		private int minLen_T=Integer.MAX_VALUE;
		private int maxLen_T=0;

//		private HashMap<String, Barcode> barcodes_T=new HashMap<String, Barcode>();
		private BarcodeStats barcodeStats_T=barcodeStats.copySpecial();
		private AdapterTracker aTrack_T=new AdapterTracker();
		private ArrayList<String> invalidHeaders_T=new ArrayList<String>();
		private final SketchMakerMini smm_T;

		SuperLongList sllT=new SuperLongList(lengthLimit);
		private final ReadStats readstatsT=new ReadStats();

//		private final BitSet zmwsT=new BitSet(8192);
		private IntHashMapBinary zmwMapT=new IntHashMapBinary(2048);

		private final BandedAlignerConcrete bandy=(BarcodeStats.calcEdist ? new BandedAlignerConcrete(35) : null);
	}

	/*--------------------------------------------------------------*/

	/* Configured input paths collected during argument parsing. */
	private final ArrayList<String> in=new ArrayList<String>();
	private final ArrayList<String> options=new ArrayList<String>();

	/*--------------------------------------------------------------*/

	/* Aggregate VAR fields and sequence counters/histograms for one input. */
	private long variantsProcessed=0;
	private long headerLinesProcessed=0;
	private long readsProcessed=0;
	private long pairsProcessed=0;
	private long basesProcessed=0;
	private long mergeAttempts=0;
	private long acidsNotBasesProcessed=0;
	private long junkProcessed=0;
	private long chastityFail=0;
	private long badPairs=0;
	private long adapterBases=0;
	private long adapterReads=0;

	private long[] ACGTUNIGO=new long[9];
	private long[] AXEGO=new long[5];
	private long[] lowerUpperSymbol=new long[3];
	private long[] qhist=new long[256];
	private long[] ihist=new long[1000];
	private long[] trimhist=new long[51];
	private int minLen=Integer.MAX_VALUE;
	private int maxLen=0;

	private KmerTracker dimers=new KmerTracker(2, 0);

	private int qMinUncalled=999;
	private int qMaxUncalled=-999;
	private int qMinCalled=999;
	private int qMaxCalled=-999;

	private final int lengthLimit=100000;
	private SuperLongList sll=new SuperLongList(lengthLimit);
//	private BitSet zmws=new BitSet(8192);
	private IntHashMapBinary zmwMap=new IntHashMapBinary(2048);
	private boolean parseZmw=true;

	private ArrayList<String> invalidHeaders=new ArrayList<String>();
	private final SketchTool tool;
	private final SketchMakerMini smm;
	private Sketch sketch=null;

	private final byte initialQin;
	private final boolean initialDetectQuality;

//	private HashMap<String, Barcode> barcodes=new HashMap<String, Barcode>();
	private int barcodesPerRead;
	private byte barcodeDelimiter;
	/** Barcode state recreated by processReads for each sequence input. */
	private BarcodeStats barcodeStats;

	private AdapterTracker aTrack=new AdapterTracker();

	/*--------------------------------------------------------------*/

	int ploidy=-1;
	double pairingRate=-1;
	double mapqAvg=-1;
	double totalQualityAvg=-1;
	double readLengthAvg=-1;

	/*--------------------------------------------------------------*/

	/* Current sequence/VAR report metadata and optional read-processing controls. */
	private int format=FileFormat.UNKNOWN;
	private int compression=FileFormat.UNKNOWN;
	private boolean bgzip=false;
	private boolean amino=false;
	private boolean differs=false;
	private boolean interleaved=false;
	private String sortOrder=null;
	private int offset=33;
	private boolean makeSketch=true;
	private boolean doMerge=true;
	private boolean doTrim=true;
	private int sketchSize=40000;
	private boolean countDimers=true;

	/*--------------------------------------------------------------*/

	/* Parser-controlled limits, output toggles, accumulated runtime error, and auxiliary output paths. */
	private long maxReads=-1;
	private boolean full=true;
	/** Zero infers standard BED fields; a positive value declares a BEDn+ prefix. */
	private int bedFields=0;
	private boolean fast=true;

	private boolean printSpeed=false;
	private boolean errorState=false;

	private boolean printBarcodes=false;
	private boolean printQhist=false;
	private boolean printIhist=false;
	private boolean printJunk=false;
	private boolean makeBhist;
//	private boolean forceMakeBhist=false;;
	private int maxBhistLen=10000;
	private final boolean makeLhist;
	private final boolean makeGChist;

	private String qhistFile="qhist.txt";
	private String ihistFile="ihist.txt";
	private String khistFile="khist.txt";
	private String bhistFile="bhist.txt";
	private String lhistFile="lhist.txt";
	private String gchistFile="gchist.txt";
	private String zmwhistFile="zmwhist.txt";

	private String adapterFile="adapters.fa";

	private String firstHeader=null;

	private String barcodeFile="barcode#.txt";
	private String junkFile="junk.txt";
	private String expectedCodeFile=null;//List of expected barcodes

	/*--------------------------------------------------------------*/

	/* Static offsets and ASCII lookup tables for base, amino-acid, and case bins. */
	private final static int qOffset=128;
	private static final byte[] toNum=makeToNum();
	private static final byte[] toLUS=makeToLUS();
	private static final byte[] toAmino=makeToAmino();
	private static final byte[] aminoOnly=makeAminoOnly();

	/*--------------------------------------------------------------*/

	private java.io.PrintStream outstream=System.err;
	public static boolean verbose=false;

}
