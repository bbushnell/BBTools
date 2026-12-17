package bin;

import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashMap;

import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.Read;
import stream.SamLine;
import stream.SamReadInputStream;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Writer;
import stream.WriterFactory;
import structures.ListNum;

/**
 * Renames CAMI benchmark contigs to include tid_ labels.
 * Reads a CAMI binning_gs.tsv key file and appends _tid_TAXID
 * to contig names in both FASTA and SAM/BAM files.
 *
 * Usage: renamecami.sh in=contigs.fa sam=mapped.bam key=binning_gs.tsv
 *        out=renamed.fa outsam=renamed.bam
 *
 * @author Eru, Brian Bushnell
 * @date July 24, 2026
 */
public class RenameCAMI {

	public static void main(String[] args) {
		Timer t=new Timer();
		RenameCAMI x=new RenameCAMI(args);
		try{x.process(t);}finally{Shared.closeStream(x.outstream);}
	}

	public RenameCAMI(String[] args) {

		PreParser pp=new PreParser(args, getClass(), false);
		outstream=pp.outstream;
		try{parse(pp.args);}catch(RuntimeException | Error e){
			Shared.closeStream(outstream);
			throw e;
		}
	}

	private void parse(String[] args){
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		Parser parser=new Parser();
		for(int i=0; i<args.length; i++) {
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")) {b=null;}

			if(a.equals("key") || a.equals("cami")) {
				keyFile=b;
			} else if(a.equals("sam") || a.equals("insam") || a.equals("bam")) {
				samIn=b;
			} else if(a.equals("outsam") || a.equals("outbam")) {
				samOut=b;
			} else if(a.equals("dropunlabeled") || a.equals("drop")) {
				dropUnlabeled=Parse.parseBoolean(b);
			} else if(a.equals("verbose")) {
				verbose=Parse.parseBoolean(b);
			} else if(parser.parse(arg, a, b)) {
				//do nothing
			} else {
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		in1=parser.in1;
		out1=parser.out1;
		overwrite=parser.overwrite;

		if(keyFile==null) {
			throw new RuntimeException("Error - a CAMI key file is required (key=binning_gs.tsv).");
		}
		if((in1==null)!=(out1==null)) {
			throw new IllegalArgumentException("FASTA renaming requires both in= and out=.");
		}
		if((samIn==null)!=(samOut==null)) {
			throw new IllegalArgumentException("SAM/BAM renaming requires both sam= and outsam=.");
		}
		if(in1==null && samIn==null) {
			throw new IllegalArgumentException("Specify at least one input/output pair: in= and out=, or sam= and outsam=.");
		}
	}

	void process(Timer t) {
		checkOutputPaths();
		keyMap=loadKeyFile(keyFile);
		outstream.println("Loaded "+keyMap.size()+" contig-to-taxid mappings from "+keyFile);

		long fastaRenamed=0, fastaDropped=0;
		long samRenamed=0, samDropped=0;

		if(in1!=null && out1!=null) {
			long[] counts=renameFasta();
			fastaRenamed=counts[0];
			fastaDropped=counts[1];
		}

		if(samIn!=null && samOut!=null) {
			long[] counts=renameSam();
			samRenamed=counts[0];
			samDropped=counts[1];
		}

		t.stop();
		if(in1!=null) {
			outstream.println("FASTA: "+fastaRenamed+" contigs renamed, "+fastaDropped+" dropped.");
		}
		if(samIn!=null) {
			outstream.println("SAM: "+samRenamed+" alignments renamed, "+samDropped+" dropped.");
		}
		outstream.println("Time: "+t);
	}

	/** Checks both destinations before either writer can modify a file needed by the other pass. */
	private void checkOutputPaths(){
		RenamerPaths paths=new RenamerPaths("RenameCAMI", overwrite);
		paths.addInput(keyFile);
		paths.addInput(in1);
		paths.addInput(samIn);
		paths.checkOutput(out1, false);
		paths.checkOutput(samOut, false);
	}

	/**
	 * Loads a CAMI binning_gs.tsv file.
	 * Format: lines starting with @ are headers/metadata.
	 * Data lines are tab-separated: SEQUENCEID BINID TAXID [_LENGTH]
	 */
	private HashMap<String, Integer> loadKeyFile(String fname) {
		HashMap<String, Integer> map=new HashMap<String, Integer>();
		ByteFile bf=ByteFile.makeByteFile(fname, false);
		boolean readError;
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()) {
				if(line.length<1 || line[0]=='@' || line[0]=='#') {continue;}
				String[] tabs=new String(line).split("\t", 4);
				if(tabs.length<3) {continue;}
				try{
					int taxid=Integer.parseInt(tabs[2].trim());
					if(taxid>0){map.put(tabs[0].trim(), taxid);}
				}catch(NumberFormatException e){
					// Rows without a numeric taxID have no mapping.
				}
			}
		}finally{readError=bf.close();}
		if(readError){throw new RuntimeException("Error reading CAMI key file "+fname);}
		return map;
	}

	private long[] renameFasta() {
		FileFormat ffin=FileFormat.testInput(in1, FileFormat.FASTA, null, true, true);
		FileFormat ffout=FileFormat.testOutput(out1, FileFormat.FASTA, null, true, overwrite, false, true);

		Streamer st=StreamerFactory.makeStreamer(ffin, null, true, -1, false, true, -1);
		long renamed=0, dropped=0;
		boolean writeError;
		st.start();
		try{
			Writer fw=WriterFactory.makeWriter(ffout, null, -1, null, false);
			fw.start();
			try{
				for(ListNum<Read> ln=st.nextList(); ln!=null; ln=st.nextList()) {
					ArrayList<Read> list=ln.list;
					for(int i=0; i<list.size(); i++) {
						Read r=list.get(i);
						String baseName=r.id.split("\\s+", 2)[0];
						Integer tid=keyMap.get(baseName);
						if(tid!=null) {
							r.id=baseName+"_tid_"+tid;
							renamed++;
						} else if(dropUnlabeled) {
							list.set(i, null);
							dropped++;
						}
					}
					if(dropUnlabeled){list.removeIf(r -> r==null);}
					fw.addReads(ln);
				}
			}finally{writeError=fw.poisonAndWait();}
		}finally{st.close();}
		if(writeError || st.errorState()){throw new RuntimeException("Error renaming FASTA from "+in1+" to "+out1);}
		return new long[] {renamed, dropped};
	}

	private long[] renameSam() {
		FileFormat ffin=FileFormat.testInput(samIn, FileFormat.SAM, null, true, true);
		FileFormat ffout=FileFormat.testOutput(samOut, FileFormat.SAM, null, true, overwrite, false, true);

		SamLine.SET_FROM_OK=true;

		Streamer st=StreamerFactory.makeStreamer(ffin, null, true, -1, true, false, -1);
		st.start();
		long renamed=0, dropped=0;
		try {
			// Both input streamers publish the header before returning records or EOF.
			ListNum<SamLine> ln=st.nextLines();
			ArrayList<byte[]> header=renameHeader(SamReadInputStream.getSharedHeader(false));
			Writer fw=WriterFactory.makeWriter(ffout, null, -1, header, false);
			fw.start();
			boolean writeError;
			try {
				for(; ln!=null; ln=st.nextLines()) {
					ArrayList<SamLine> list=ln.list;
					for(int i=0; i<list.size(); i++) {
						SamLine sl=list.get(i);
						String rn=sl.rnameS();
						String primary=renamedReference(rn);
						if(primary!=null) {
							if(SamLine.RNAME_AS_BYTES){sl.setRname(primary.getBytes(StandardCharsets.US_ASCII));}
							else{sl.setRnameS(primary);}
							renamed++;
						}else if(dropUnlabeled && rn!=null && !rn.equals("*")){
							list.set(i, null);
							dropped++;
							continue;
						}
						String mate=renamedReference(sl.rnextS());
						if(mate!=null){sl.setRnext(mate.getBytes(StandardCharsets.US_ASCII));}
					}
					if(dropUnlabeled){list.removeIf(sl -> sl==null);}
					fw.addLines(ln);
				}
			}finally{
				writeError=fw.poisonAndWait();
			}
			if(writeError || st.errorState()){throw new RuntimeException("Error renaming alignments from "+samIn+" to "+samOut);}
		}finally{
			st.close();
		}
		return new long[] {renamed, dropped};
	}

	/** Returns the mapped reference name, or null when the field should be preserved. */
	private String renamedReference(String name){
		if(name==null || name.equals("*") || name.equals("=")){return null;}
		Integer tid=keyMap.get(name);
		return tid==null ? null : name+"_tid_"+tid;
	}

	/** Copies the header list, replacing only mapped SN fields of sequence dictionary entries.
	 * Checks that each output dictionary name is unique. */
	private ArrayList<byte[]> renameHeader(ArrayList<byte[]> input){
		if(input==null){return null;}
		ArrayList<byte[]> result=new ArrayList<byte[]>(input.size());
		HashMap<String, String> originalNames=new HashMap<String, String>();
		for(byte[] line : input){
			if(Tools.startsWith(line, "@SQ\t")){
				// A one-byte charset preserves unrelated header bytes on the round trip.
				String[] fields=new String(line, StandardCharsets.ISO_8859_1).split("\t", -1);
				for(int i=1; i<fields.length; i++){
					if(fields[i].startsWith("SN:")){
						String original=fields[i].substring(3);
						String name=renamedReference(original);
						String outputName=(name==null ? original : name);
						String previous=originalNames.putIfAbsent(outputName, original);
						if(previous!=null){
							throw new IllegalArgumentException("References '"+previous+"' and '"+original+
									"' in "+samIn+" have the same output reference name '"+outputName+"'.");
						}
						if(name!=null){
							fields[i]="SN:"+name;
							line=String.join("\t", fields).getBytes(StandardCharsets.ISO_8859_1);
						}
						break;
					}
				}
			}
			result.add(line);
		}
		return result;
	}

	private String in1=null;
	private String out1=null;
	private String samIn=null;
	private String samOut=null;
	private String keyFile=null;
	private boolean dropUnlabeled=false;
	private boolean overwrite=false;

	private HashMap<String, Integer> keyMap;
	private PrintStream outstream=System.err;
	public static boolean verbose=false;
}
