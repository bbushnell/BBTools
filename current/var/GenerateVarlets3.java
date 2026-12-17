package var;

import java.io.OutputStream;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.HashMap;

import align2.MultiStateAligner9PacBio;
import align2.MultiStateAligner9ts;
import align2.TranslateColorspaceRead;
import dna.Data;
import fileIO.ReadWrite;
import fileIO.TextFile;
import pacbio.SiteR;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentGenericReadInputStream;
import stream.RTextInputStream;
import stream.Read;
import stream.SiteScore;
import stream.SiteScoreR;
import structures.CoverageArray;
import template.ThreadWaiter;

/** Writes mapped-read variant evidence in blocks to limit memory use.
 * The optional site file must be sorted by read ID so it can be read incrementally. */
public class GenerateVarlets3 {
	
	
	/**
	 * Program entry point for variant calling from aligned reads.
	 * Parses command-line arguments and initializes variant calling with
	 * specified input files, output template, and processing parameters.
	 * @param args Command-line arguments including input files and parameters
	 */
	public static void main(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, new Object() { }.getClass().getEnclosingClass(), false);
			args=pp.args;
			//outstream=pp.outstream;
		}
		
		boolean genomeSpecified=false;
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		
		String reads1=args[0];
		String reads2=args[1].equalsIgnoreCase("null") ?  null : args[1];
		String outname=args[2];
		String pcovFile=null;
		String covFile=null;
		String sitesfile=null;
		int minChrom=-1;
		int maxChrom=-1;
		int distFromDefined=-1;
		
		for(int i=3; i<args.length; i++){
			final String arg=args[i];
			final String[] split=arg.split("=", 2);
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(a.equals("condense")){
				CONDENSE=Parse.parseBoolean(b);
			}else if(a.equals("condensesnps")){
				CONDENSE_SNPS=Parse.parseBoolean(b);
			}else if(a.startsWith("splitsubs")){
				SPLIT_SUBS=Parse.parseBoolean(b);
			}else if(a.startsWith("illumina")){
				PAC_BIO_MODE=!Parse.parseBoolean(b);
			}else if(a.startsWith("pacbio")){
				PAC_BIO_MODE=Parse.parseBoolean(b);
			}else if(a.equals("tosssolo1")){
				TOSS_SOLO1=Parse.parseBoolean(b);
			}else if(a.equals("tosssolo2")){
				TOSS_SOLO2=Parse.parseBoolean(b);
			}else if(a.startsWith("minchrom")){
				minChrom=Integer.parseInt(b);
			}else if(a.startsWith("maxchrom")){
				maxChrom=Integer.parseInt(b);
			}else if(a.startsWith("build") || a.startsWith("genomebuild") || a.startsWith("genome")){
				Data.setGenome(Integer.parseInt(b));
				genomeSpecified=true;
				System.out.println("Set GENOME_BUILD to "+Data.GENOME_BUILD);
			}else if(a.equals("threads") || a.equals("t")){
				THREADS=(Integer.parseInt(b));
			}else if(a.startsWith("buffer") || a.startsWith("writebuffer")){
				WRITE_BUFFER=(Integer.parseInt(b));
			}else if(a.startsWith("maxreads")){
				MAX_READS=(Long.parseLong(b));
			}else if(a.startsWith("minenddist")){
				MIN_END_DIST=Integer.parseInt(b);
			}else if(a.startsWith("alignrow")){
				ALIGN_ROWS=Integer.parseInt(b);
			}else if(a.startsWith("aligncol")){
				ALIGN_COLUMNS=Integer.parseInt(b);
			}else if(a.startsWith("pcovtipdist")){
				PCOV_TIP_DIST=Integer.parseInt(b);
			}else if(a.equals("blocksize")){
				BLOCKSIZE=(Integer.parseInt(b));
			}else if(a.equals("norefcap") || a.equals("distfromdefined") || a.equals("maxdistfromdefined")){
				distFromDefined=(Integer.parseInt(b));
			}else if(a.startsWith("sites") || a.startsWith("sitesfile")){
				sitesfile=(b==null || b.equalsIgnoreCase("null") ? null : b);
			}else if(a.startsWith("pcov") || a.startsWith("perfectcov")){
				pcovFile=(b==null || b.equalsIgnoreCase("null") ? null : b);
			}else if(a.equals("cov")  || a.startsWith("coverage")){
				covFile=(b==null || b.equalsIgnoreCase("null") ? null : b);
			}else{
				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		if(!genomeSpecified){throw new RuntimeException("Please set genome number.");}
		if(minChrom<0){minChrom=1;}
		if(maxChrom<0){maxChrom=Data.numChroms;}
		
		assert(minChrom<=maxChrom && minChrom>=0);
		
		if(ReadWrite.ZIPLEVEL<2){ReadWrite.ZIPLEVEL=2;}
		GenerateVarlets3 gv=new GenerateVarlets3(reads1, reads2, outname, MAX_READS, sitesfile, pcovFile, distFromDefined);
		gv.process();
	}
	
	/**
	 * Constructs GenerateVarlets3 with input file paths.
	 *
	 * @param fname1 Path to first input file (required)
	 * @param fname2 Path to second input file (may be null for single-end)
	 * @param outname_ Output file name template with '#' placeholder
	 * @param maxReads Maximum reads to process, or -1 for unlimited
	 * @param sitesfile_ Path to alignment sites file (may be null)
	 * @param pcovFile Path to perfect coverage file (may be null)
	 * @param distFromDefined_ Maximum distance from defined bases for no-refs
	 */
	public GenerateVarlets3(String fname1, String fname2, String outname_, long maxReads, String sitesfile_, String pcovFile, int distFromDefined_){
		this(new RTextInputStream(fname1, fname2, maxReads), outname_, maxReads, sitesfile_, pcovFile, distFromDefined_);
		assert(fname2==null || !fname1.equals(fname2)) : "Error - input files have same name.";
	}
	
	/**
	 * Constructs GenerateVarlets3 with input stream.
	 * Initializes site mapping, coverage arrays, and nearest defined base arrays
	 * for variant filtering and processing.
	 *
	 * @param stream_ Input stream for reading sequence data
	 * @param outname_ Output file name template with '#' placeholder
	 * @param maxReads Maximum reads to process
	 * @param sitesfile_ Path to alignment sites file (may be null)
	 * @param pcovFile Path to perfect coverage file (may be null)
	 * @param distFromDefined_ Maximum distance from defined bases for no-refs
	 */
	public GenerateVarlets3(RTextInputStream stream_, String outname_, long maxReads, String sitesfile_, String pcovFile, int distFromDefined_){
		sitesfile=sitesfile_;
		sitesTextFile=(sitesfile==null ? null : new TextFile(sitesfile, false));
		stream=stream_;
		outname=outname_;
		assert(outname==null || outname.contains("#")) : "Output file name must contain the character '#' to be used for key number.";
		makeKeyMap();
		
		cris=(USE_CRIS ? new ConcurrentGenericReadInputStream(stream, null, maxReads) : null);
		if(CONDENSE_SNPS){assert(!SPLIT_SUBS);}
		
		maxDistFromDefined=distFromDefined_;
		
		if(maxDistFromDefined>0){
			//Unfortunately, this serializes the chromosome loading.
			nearestDefinedBase=new char[Data.numChroms+1][];
			for(int i=1; i<=Data.numChroms; i++){
				nearestDefinedBase[i]=Data.getChromosome(i).nearestDefinedBase();
			}
		}else{
			nearestDefinedBase=null;
		}
		
		if(pcovFile!=null){
			assert(pcovFile.contains("#") || Data.numChroms<2);
			pcov=new CoverageArray[Data.numChroms+1];
			for(int i=1; i<=Data.numChroms; i++){
				String fname=pcovFile.replaceFirst("#", ""+i);
				pcov[i]=ReadWrite.read(CoverageArray.class, fname, true);
			}
		}else{
			pcov=null;
		}
		
	}
	
	/** Completes processing by writing remaining variants and closing streams.
	 * Sorts variant keys and writes any remaining buffered variants to output files. */
	public void finish(){
		
		try{
			ArrayList<Long> keys=new ArrayList<Long>(keymap.keySet());
			Shared.sort(keys);
			for(long k : keys){
				ArrayList<Varlet> vars=keymap.remove(k);
				if(!vars.isEmpty()){
					if(MERGE_EQUAL_VARLETS){Varlet.mergeBuffer(vars);}
					writeList(vars);
				}
			}
		}finally{
			if(cris!=null ? ReadWrite.closeStream(cris) : stream.close()){
				throw new IllegalStateException("Error closing mapped-read input");
			}
		}
	}
	
	/**
	 * Main processing method that coordinates multi-threaded variant calling.
	 * Creates processing threads, collects statistics, and reports results.
	 * Handles both concurrent and sequential read processing modes.
	 */
	public void process(){
		
		Timer t=new Timer();
		
		if(sitesfile==null){
			sitemap=null;
		}
		
		if(THREADS<1){throw new IllegalArgumentException("At least one processing thread is required");}
		if(cris!=null){cris.start();}
		ProcessThread[] threadHandles=new ProcessThread[THREADS];
		for(int i=0; i<THREADS; i++){
			threadHandles[i]=new ProcessThread();
			threadHandles[i].start();
		}
		
		long varsMade=0;
		long norefsMade=0;
		long snpMade=0;
		long delMade=0;
		long subnMade=0;
		long subdMade=0;
		long subiMade=0;
		long insMade=0;
		long deltaLen=0;
		long sitesProcessed=0;
		long readsProcessed=0;
		
		ThreadWaiter.waitForThreadsToFinish(threadHandles);
		for(int i=0; i<threadHandles.length; i++){
			ProcessThread pt=threadHandles[i];
			varsMade+=pt.varsMade;
			norefsMade+=pt.norefsMade;
			snpMade+=pt.snpMade;
			delMade+=pt.delMade;
			subnMade+=pt.subnMade;
			subdMade+=pt.subdMade;
			subiMade+=pt.subiMade;
			insMade+=pt.insMade;
			deltaLen+=pt.deltaLen;
			sitesProcessed+=pt.sitesProcessed;
			readsProcessed+=pt.readsProcessed;
		}
		
		boolean siteError=(sitesTextFile!=null && sitesTextFile.close());
		finish();
		if(siteError){throw new IllegalStateException("Error reading site file "+sitesfile);}
		for(ProcessThread pt : threadHandles){
			if(pt.failure!=null){throw new IllegalStateException("Error generating varlets", pt.failure);}
		}
		assert(sitemap==null || sitemap.size()==0) : sitemap;
		
		t.stop();

		System.out.println("\nOutput variations count");
		System.out.println("Total (minus no-ref):  \t"+(varsMade-norefsMade));
		System.out.println("Deletions:             \t"+(delMade));
		System.out.println("D-type subs:           \t"+(subdMade));
		System.out.println("Insertions:            \t"+(insMade));
		System.out.println("I-type subs:           \t"+(subiMade));
		System.out.println("Snps:                  \t"+(snpMade));
		System.out.println("N-type subs:           \t"+(subnMade));
		System.out.println("No-refs:               \t"+(norefsMade));
		System.out.println("Delta Length:          \t"+(deltaLen));
		System.out.println("Lines Loaded:          \t"+(linesLoaded));
		System.out.println("Lines Retained:        \t"+(linesRetained));
		System.out.println("Reads Processed:       \t"+(readsProcessed));
		System.out.println("Sites Loaded:          \t"+(sitesLoaded));
		System.out.println("Sites Retained:        \t"+(sitesRetained));
		System.out.println("Sites Processed:       \t"+(sitesProcessed));
		System.out.println();
		System.out.println("Max Site Table Size:   \t"+maxSiteTableSize);
		System.out.println();
		System.out.println("Time:\t"+t);
	}
	
	
	/**
	 * Reads sorted site groups through the first retained read ID beyond maxID.
	 * @return Highest retained ID seen, or Long.MAX_VALUE at EOF
	 */
	private final long readSites(TextFile tf, long maxID) {
		long maxFound=-1;
		
		final boolean retainSemiperfect=maxDistFromDefined!=0;
		synchronized(sitemap){
//			System.out.print("Sync for "+maxID+".");
			if(maxID>=maxSiteRead && tf.isOpen()){
//				System.out.print(" ... ");
//				System.out.println("Looking for ")
				String s;
				for(s=tf.nextLine(); s!=null; s=tf.nextLine()){
//					SiteScoreR[] array=CalcCoverageFromSites.toSites(s);
//					SiteR head=new SiteR(array[0]);
//					sitemap.put(head.idPairnum, head);
//					for(int i=1; i<array.length; i++){
//						head.next=new SiteR(array[i]);
//						assert(head.idPairnum==head.next.idPairnum) : "Not sorted correctly.";
//						head=head.next;
//					}
					SiteR head=toImperfectSites(s, retainSemiperfect);
					if(head!=null){
						sitemap.put(head.idPairnum, head);
						long id=head.numericID();
						assert(id>=maxFound);
						maxFound=id;
					}
					if(maxFound>maxID){break;}
				}
				maxSiteRead=Tools.max(maxFound, maxSiteRead);
				if(s==null){
					tf.close();
//					System.out.println(" closing file at maxFound="+maxFound+", maxRead="+maxSiteRead+", lines="+linesLoaded);
					maxSiteRead=Long.MAX_VALUE;
				}
			}
//			System.out.println(" maxFound="+maxFound+", maxRead="+maxSiteRead+", lines="+linesLoaded);
			if(maxSiteRead<=maxID){assert(!tf.isOpen());}
			maxSiteTableSize=Tools.max(maxSiteTableSize, sitemap.size());
			
		}
		
		return maxSiteRead;
	}
	
	/**
	 * Converts text line to linked list of imperfect alignment sites.
	 * Filters sites based on perfection status and coverage requirements.
	 *
	 * @param s Tab-delimited line of site data
	 * @param retainSemiperfect Whether to retain semiperfect alignments
	 * @return Head of linked list of retained sites, or null if none retained
	 */
	public SiteR toImperfectSites(String s, boolean retainSemiperfect){
		SiteR head=null;
		SiteR prev=null;
		String[] split=s.split("\t");
		

		sitesLoaded+=split.length;
		linesLoaded++;
		
		for(int i=0; i<split.length; i++){
			SiteScoreR ssr=SiteScoreR.fromText(split[i]);
			
			boolean retain=true;
			
			if(ssr.perfect || (ssr.semiperfect && !retainSemiperfect)){retain=false;}
			
			//Note that this relies on the semiperfect tag being correct in order to generate no-refs from semiperfect reads.
			if(retain && !ssr.semiperfect && pcov!=null){
				CoverageArray ca=pcov[ssr.chrom];
				boolean toss=true;
				for(int j=ssr.start-PCOV_TIP_DIST; toss && j<=ssr.stop+PCOV_TIP_DIST; j++){
					toss=ca.get(j)>=MIN_PCOV_DEPTH_TO_TOSS;
				}
				if(toss){retain=false;}
//				for(int j=ssr.start-PCOV_TIP_DIST; retain && j<=ssr.stop+PCOV_TIP_DIST; j++){
//					retain=ca.get(j)<MIN_PCOV_DEPTH_TO_TOSS;
//				}
			}
			
			if(retain){
				
				SiteR sr=new SiteR(ssr);
				if(head==null){
					head=sr;
					prev=head;
				}else{
					assert(sr.idPairnum==prev.idPairnum) : "Not sorted correctly.";
					prev.next=sr;
					prev=sr;
				}
			}
		}
//		assert(head==null) : head.toTextRecursive(null);
		
		if(head!=null){
			sitesRetained+=head.listLength();
			linesRetained++;
		}
		return head;
	}

	
	/**
	 * Alternative method to convert text to site array and link into list.
	 * @param s Tab-delimited line of site data
	 * @return Head of linked list of sites, or null if empty
	 */
	public static SiteR toImperfectSites2(String s){
		SiteScoreR[] array=SiteScoreR.fromTextArray(s);
		if(array!=null && array.length>0){
			SiteR[] a2=new SiteR[array.length];
			for(int i=0; i<a2.length; i++){
				a2[i]=new SiteR(array[i]);
				if(i>0){a2[i-1].next=a2[i];}
			}
			return a2[0];
		}
		return null;
	}

	/**
	 * Writes list of variants to appropriate output file based on genomic location.
	 *
	 * @param list List of variants to write
	 */
	private void writeList(ArrayList<Varlet> list){
		assert(list!=null && list.size()>0);
		long key=key(list.get(0).chromosome, list.get(0).beginLoc);
		String fname=fname(key, outname);
		boolean allowSubprocess=false;
		OutputStream os=ReadWrite.getOutputStream(fname, true, true, allowSubprocess);
		PrintWriter pw=new PrintWriter(os);
		
		
		for(Varlet v : list){
			pw.println(v.toText());
		}
		if(ReadWrite.finishWriting(pw, os, fname, allowSubprocess)){throw new IllegalStateException("Error writing "+fname);}
	}
	 
	
	/** Worker thread for processing reads and generating variants.
	 * Handles alignment, variant calling, and filtering in parallel processing. */
	private final class ProcessThread extends VarletReadWorker {
		
		public ProcessThread(){
			super(GenerateVarlets3.this.stream, GenerateVarlets3.this.cris);
		}
		
		/**
		 * Updates read objects with their corresponding alignment sites from site map.
		 * Handles both single and paired-end reads, removing sites from map after use.
		 * @param reads List of reads to update with site information
		 */
		private void fixReadSites(ArrayList<Read> reads){
			assert(sitemap!=null);
			if(reads==null || reads.size()==0){return;}
			long max=-2;
			for(Read r : reads){
				max=Tools.max(max, r.numericID);
			}
			synchronized(sitemap){
				if(max>=maxSiteRead){
					readSites(sitesTextFile, max);
				}
				for(Read r : reads){
					restoreSites(r);
					if(r.mate!=null){restoreSites(r.mate);}
				}
			}
		}

		/** Called with sitemap locked. Restores retained sites in side-file order. */
		private void restoreSites(Read read){
			SiteR head=sitemap.remove(SiteR.idPairnum(read.numericID, read.pairnum()));
			ArrayList<SiteScore> old=read.sites;
			read.sites=null;
			if(head==null){return;}
			read.sites=new ArrayList<SiteScore>();
			for(SiteR site=head; site!=null; site=site.next){
				SiteScore match=(old==null ? null : find(site, old));
				if(match==null){throw new IllegalArgumentException("Cannot find retained site "+site+" for read "+read.numericID);}
				read.sites.add(match);
			}
		}

		/**
		 * Processes a batch of reads for variant calling.
		 * Handles both site-based and direct processing modes.
		 * @param reads List of reads to process
		 */
		@Override
		void processReads(ArrayList<Read> reads){
			if(sitemap==null){
				for(Read r : reads){
					Read r2=r.mate;
					assert(r2==null || r.mate.mate==r);

					if(r2==null){
						processRead(r);
					}else{
						if(!TOSS_SOLO1 || r.paired()){processRead(r);}
						if(!TOSS_SOLO2 || r2.paired()){processRead(r2);}
					}
				}
			}else{
				fixReadSites(reads);
				
				for(Read r : reads){
					Read r2=r.mate;
					assert(r2==null || r.mate.mate==r);
					
					if(r2==null){
						multiprocessRead(r);
					}else{
						if(!TOSS_SOLO1 || r.paired()){multiprocessRead(r);}
						if(!TOSS_SOLO2 || r2.paired()){multiprocessRead(r2);}
					}
				}
			}
		}
		
		/**
		 * Processes a single read with multiple alignment sites.
		 * Calls variant processing for each site the read aligns to.
		 * @param r Read to process with multiple sites
		 */
		private void multiprocessRead(Read r){

//			assert(head==null) : "\n"+r.pairnum()+", "+key+",\n"+r.list+",\n"+r.mate.list+"\n"+head.toTextRecursive(null)+"\n";
			
			if(r.numSites()==0){return;}
			
			readsProcessed++;
			for(SiteScore ss : r.sites){
				r.clearSite();
				r.setFromSite(ss);
				r.match=null;
				
				r.setPaired(ss.pairedScore>0);
				r.setPerfect(ss.perfect);
				r.setRescued(ss.rescued);
				
				processRead(r);
			}
		}
		
		/** Finds the alignment matching a retained site, or returns null if none matches. */
		private SiteScore find(SiteScoreR ssr, ArrayList<SiteScore> list) {
			for(SiteScore ss : list){
				if(ssr.equals(ss)){return ss;}
			}
			return null;
		}
		
		/**
		 * Finds matching SiteScore in list for given SiteR.
		 * @param sr Site record to match
		 * @param list List of site scores to search
		 * @return Matching SiteScore or null if not found
		 */
		private SiteScore find(SiteR sr, ArrayList<SiteScore> list) {
			for(SiteScore ss : list){
				if(sr.equals(ss)){return ss;}
			}
			return null;
		}
		

		/**
		 * Core method for processing individual reads to generate variants.
		 * Handles alignment, variant calling, filtering, and statistics collection.
		 * Applies distance filters, coverage filters, and end distance requirements.
		 * @param r Read to process for variant calling
		 */
		private void processRead(Read r){
			sitesProcessed++;
			
			assert(r.numericID<Integer.MAX_VALUE) : r.toText(false);
			
			boolean flag=false;
			if(false && (/*r.numericID==30719442 ||  r.numericID==107055007  || */ r.numericID==42829556) /*&& r.length()<=35*/){
				System.err.println("Processing read:");
				System.err.println("\n"+r.toText(false));
				System.err.println("\n"+r.strand());
				System.err.println("\n");
				System.err.println(new String(r.bases));
				System.err.println(r.match==null ? "null" : new String(r.match));
				System.err.println("\n");
				tcr.verbose=true;
				flag=true;
				System.err.println("Mapped Length: "+(r.stop-r.start+1));
			}
			
			
//			if(r.chrom<1 && r.list!=null && r.list.size()>0){
//				SiteScore ss=r.list.get(0); //Should not be necessary
//				r.start=ss.start;
//				r.stop=ss.stop;
//				r.chrom=ss.chrom;
//				r.setStrand(ss.strand);
//			}
			assert((r.chrom>=1)==r.mapped()) : r.toText(false);
			if(!r.mapped()){//Unmapped.
				assert(r.sites==null || r.sites.isEmpty()) : r.toText(false);
				return;
			}
			if(r.invalid()){return;} //Probably trimmed too short to be used.
			
			if(r.match!=null){
				if(r.perfect()){//Hopefully this will be set correctly...
					assert(TranslateColorspaceRead.perfectMatch(r.match));
					return;
				}else if(TranslateColorspaceRead.perfectMatch(r.match)){
					return;
				}
			}
			
			assert(r.numericID<Integer.MAX_VALUE) : r.toText(false);
			
			if(flag){
				System.err.println("r.match = "+(r.match==null ? null : new String(r.match)));
				System.err.println("Mapped Length: "+(r.stop-r.start+1));
			}
//			if(r.match!=null){
//				for(int i=0; i<r.match.length; i++){
//					if(r.match[i]=='I'){
//						r.match=null;
//						if(flag){System.err.println("nullified match string");}
//						break;
//					}
//				}
//			}
			
//			r.match=null; //TODO - why are some match strings backwards?
			if(r.match==null){
				if(flag){
					System.err.println("realigning match string");
					System.err.println("Mapped Length: "+(r.stop-r.start+1));
				}
				tcr.realign_new(r, 20, true, 0, false); //Also generates the match string
				if(TranslateColorspaceRead.perfectMatch(r.match)){return;}
				if(flag){
					System.err.println("new match string:\n"+(r.match==null ? null : new String(r.match)));
					System.err.println("Mapped Length: "+(r.stop-r.start+1));
				}
			}
			assert(r.numericID<Integer.MAX_VALUE) : r.toText(false);
			r.errors=r.estimateErrors();
			assert(r.numericID<Integer.MAX_VALUE) : r.toText(false);
			
			if(r.match==null){
				System.err.println("Could not align read "+r.numericID);
				return;
			}else if(r.match[0]=='X'){
				System.err.println("Could not align read "+r.numericID+": "+new String(r.match));
				return;
			}
			
			assert(r.numericID<Integer.MAX_VALUE) : r.toText(false);
			
//			assert(CONDENSE);
//			assert(false) : r+"\n"+CONDENSE+"\n"+CONDENSE_SNPS+"\n"+SPLIT_SUBS;
			ArrayList<Varlet> vars=tcr.toVars(r, CONDENSE, CONDENSE_SNPS, SPLIT_SUBS);
			
			if(vars==null){return;}
			
//			if(r.numericID==36858949){
//				System.err.println(r.toText(false));
//				System.err.println(r.copies);
//				System.err.println(r.mate.toText(false));
//				System.err.println(r.mate.copies);
//				System.err.println();
//
//				for(Varlet v : vars){
//					System.err.println(v.toText());
//					System.err.println(v.numReads);
//				}
//				assert(false);
//			}

			char[] nearest=(nearestDefinedBase == null ? null : nearestDefinedBase[r.chrom]);
			CoverageArray ca=(pcov==null ? null : pcov[r.chrom]);
			
			for(Varlet v : vars){
				if(v.endDist>=MIN_END_DIST){
					assert(v.numUniqueReads==1);
					assert(v.numSemiUniqueReads==1);
					assert(v.numPlusReads1+v.numMinusReads1+v.numPlusReads2+v.numMinusReads2==1);
					assert(v.numReads>=1);
					//				assert(!TranslateColorspaceReadPacBio.COUNT_DUPLICATES_WHEN_MAKING_VARLETS || v.numReads==1);
					assert(v.numReads==r.copies);
					assert(v.readLen==r.length());
					
					boolean retain=true;
					if(maxDistFromDefined>=0 && v.varType==Variation.NOREF){
						char dist=(maxDistFromDefined==0 ? 1 : Tools.min(nearest[v.beginLoc], nearest[v.endLoc]));
						if(dist>maxDistFromDefined){retain=false;}
					}
					
					if(retain && v.varType!=Variation.NOREF && ca!=null){
						boolean toss=true;
						assert(PCOV_TIP_DIST>0);
						for(int j=v.beginLoc-PCOV_TIP_DIST; toss && j<=v.endLoc+PCOV_TIP_DIST; j++){
							toss=ca.get(j)>=MIN_PCOV_DEPTH_TO_TOSS;
						}
						if(toss){retain=false;}
					}
					
					if(retain){
						varsMade++;
						if(v.varType==Variation.NOREF){norefsMade++;}
						else if(v.varType==Variation.SNP){snpMade++;}
						else if(v.varType==Variation.DEL){delMade++;}
						else if(v.varType==Variation.INS){insMade++;}
						else if(v.varType==Variation.DELINS){
							int a=v.lengthRef();
							int b=v.lengthVar();
							if(a==b){subnMade++;}
							else if(a>b){subdMade++;}
							else{subiMade++;}
						}
						deltaLen+=v.lengthDif();
						addVar(v);
					}
					
				}
			}
//			System.out.println(varsMade+", "+norefsMade);
		}
		
		/** TODO: Synchronize once per read, not once per varlet */
		private void addVar(Varlet v){
			long key=key(v.chromosome, v.beginLoc);
			ArrayList<Varlet> list=keymap.get(key);
			assert(list!=null) : "\nCan't find "+key+" in "+keymap.keySet()+"\n";
			synchronized(list){
				list.add(v);
				if(list.size()>=WRITE_BUFFER){

					if(MERGE_EQUAL_VARLETS){
						Varlet.mergeBuffer(list);
					}else{
						Shared.sort(list);
					}

					writeList(list);
					list.clear();
				}
			}
		}

		/** Translator for handling colorspace reads and generating variants */
		private final TranslateColorspaceRead tcr=new TranslateColorspaceRead(PAC_BIO_MODE ?
				new MultiStateAligner9PacBio(ALIGN_ROWS, ALIGN_COLUMNS) :  new MultiStateAligner9ts(ALIGN_ROWS, ALIGN_COLUMNS));
		/** Count of total variants generated by this thread */
		private long varsMade=0;
		/** Count of no-ref variants generated by this thread */
		private long norefsMade=0;
		/** Count of SNP variants generated by this thread */
		private long snpMade=0;
		/** Count of deletion variants generated by this thread */
		private long delMade=0;
		/** Count of N-type substitution variants generated by this thread */
		private long subnMade=0;
		/** Count of deletion-type substitution variants generated by this thread */
		private long subdMade=0;
		/** Count of insertion-type substitution variants generated by this thread */
		private long subiMade=0;
		/** Count of insertion variants generated by this thread */
		private long insMade=0;
		/** Total length difference caused by variants from this thread */
		private long deltaLen=0;
		/** Count of alignment sites processed by this thread */
		private long sitesProcessed=0;
		/** Count of reads processed by this thread */
		private long readsProcessed=0;
		
		
	}
	

	/** Generates an output block key from the chromosome and start position. */
	protected static final long key(int chrom, int start){
		long k=((long)chrom<<32)+(Tools.max(start, 0))/BLOCKSIZE;
		return k;
	}
	
	protected static final long[] keys(final int chrom){
		int lim=(Data.chromLengths[chrom]+1000)/BLOCKSIZE;
		long[] keys=new long[lim+1];
		for(int i=0; i<=lim; i++){
			long key=key(chrom, i*BLOCKSIZE);
			keys[i]=key;
		}
		return keys;
	}
	
	/**
	 * Generates output filename for a genomic block key.
	 * @param key Genomic block key
	 * @param outname Output filename template with '#' placeholder
	 * @return Actual filename with key substituted for '#'
	 */
	protected static final String fname(long key, String outname){
		if(outname==null){outname="GV2TempFile_#.txt";}
		assert(outname.contains("#")) : outname;
		assert(!outname.endsWith(".gz") && !outname.endsWith(".zip") && !outname.endsWith(".bz2")) : outname;
		return outname.replace("#", "b"+Data.GENOME_BUILD+"_"+key);
	}
	
	/** Creates mapping of genomic block keys to variant lists and initializes output files.
	 * Writes headers to all output files and creates empty variant lists for each block. */
	private final void makeKeyMap(){
		final String header=Varlet.textHeader()+"\n";
		keymap=new HashMap<Long, ArrayList<Varlet>>();
		for(int chrom=1; chrom<=Data.numChroms; chrom++){
			long[] keys=keys(chrom);
			for(long key : keys){
				keymap.put(key, new ArrayList<Varlet>(WRITE_BUFFER));
				ReadWrite.writeString(header, fname(key, outname), false);
			}
		}
	}
	
	/**
	 * Maps genomic block keys to lists of variants for memory-efficient processing
	 */
	private HashMap<Long, ArrayList<Varlet>> keymap;
	/**
	 * Array of nearest defined base distances for each chromosome, used for no-ref filtering
	 */
	private final char[][] nearestDefinedBase;
	/**
	 * Maximum distance from defined reference bases for retaining no-ref variants
	 */
	private final int maxDistFromDefined;

	/**
	 * Perfect coverage arrays for each chromosome, used to filter variants in high-coverage regions
	 */
	private final CoverageArray[] pcov;

	/** Output file name template containing '#' placeholder for block numbers */
	public final String outname;
	/** Path to file containing alignment sites for reads */
	public final String sitesfile;
	/** Text file reader for processing alignment sites */
	private TextFile sitesTextFile;
	/** Maximum site ID that has been read from the sites file */
	private long maxSiteRead=-1;
	/** Maximum size reached by the site lookup table during processing */
	private static long maxSiteTableSize=-1;

	/** Total number of alignment sites loaded from file */
	private static long sitesLoaded=0;
	/** Number of alignment sites retained after filtering */
	private static long sitesRetained=0;
	/** Total number of lines loaded from sites file */
	private static long linesLoaded=0;
	/** Number of lines retained after filtering from sites file */
	private static long linesRetained=0;
	
	/** Maps read numeric IDs to their alignment sites for processing */
	private HashMap<Long, SiteR> sitemap=new HashMap<Long, SiteR>(4096);
	/** Input stream for reading sequence data */
	private final RTextInputStream stream;
	/** Concurrent input stream for multi-threaded read processing */
	private final ConcurrentGenericReadInputStream cris;
	
	/** Whether to use concurrent read input stream for processing */
	public static boolean USE_CRIS=true; //Similar speed either way.  "true" may be better with many threads.
	
	/** Number of processing threads to use */
	public static int THREADS=Shared.LOGICAL_PROCESSORS;
	/** Buffer size for variant lists before writing to disk */
	public static int WRITE_BUFFER=16000; //Bigger number uses more memory, for less frequent writes.

	/** Whether to condense adjacent variants into complex variants */
	public static boolean CONDENSE=true;
	/** Whether to condense adjacent SNPs into multi-base substitutions */
	public static boolean CONDENSE_SNPS=true;
	/** Whether to split substitutions into separate SNP events */
	public static boolean SPLIT_SUBS=false;

	/** Whether to discard unpaired read 1 from paired-end data */
	public static boolean TOSS_SOLO1=false;
	/** Whether to discard unpaired read 2 from paired-end data */
	public static boolean TOSS_SOLO2=false;

	/** Whether to merge identical variants from different reads */
	public static boolean MERGE_EQUAL_VARLETS=false;
	/** Whether to use PacBio-specific alignment parameters and processing */
	public static boolean PAC_BIO_MODE=true;
	/** Number of rows in alignment matrix for sequence alignment */
	public static int ALIGN_ROWS=2020;
	/** Number of columns in alignment matrix for sequence alignment */
	public static int ALIGN_COLUMNS=3000;
	
	/** Maximum number of reads to process, or -1 for unlimited */
	public static long MAX_READS=-1;
	/** Minimum distance from read ends for variants to be retained */
	public static int MIN_END_DIST=4;
	/** Size of genomic blocks for splitting output files */
	public static int BLOCKSIZE=1000000;
	/** Imperfect reads fully covered by perfect reads to this depth or more will be tossed. */
	public static int MIN_PCOV_DEPTH_TO_TOSS=2;
	/** Extend perfect coverage depth requirement by this much of the tips of variations and reads before tossing them.
	 * A higher number means more varlets will be retained. */
	public static int PCOV_TIP_DIST=8;
	
}
