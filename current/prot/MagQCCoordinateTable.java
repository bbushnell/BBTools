package prot;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;

import fileIO.ByteFile;
import fileIO.FileFormat;
import map.IntHashMap;
import parse.LineParser1;
import stream.Read;
import stream.FastaStreamerZT;
import structures.ListNum;
import prot.MagQCCoordinateMask.Feature;
import prot.MagQCCoordinateMask.Table;

/**
 * Bounded D253 importer for hash-bound original contigs, GFF and accepted physical
 * contribution rows. Native scanGenes supplies source-global CDS ordinals; this
 * adapter cross-checks every row and adds original RNA envelopes and strands.
 * No new gene calls or searches occur. This is a small-roster importer, not a
 * whole-corpus streaming deployment or a training-vector generator.
 *
 * Tables retain FASTA encounter order. The receipt records input digest
 * suffixes and row counts.
 *
 * @author Nilou, Yoimiya
 */
public final class MagQCCoordinateTable{

	private MagQCCoordinateTable(){}

	/**
	 * Loads one complete, explicitly bounded contribution artifact without dropping any input rows.
	 *
	 * Loads the artifact and its referenced FASTA and GFF from files.
	 */
	public static Dataset load(final String fasta, final String gff, final String contribution,
			final String contributionPin, final int expectedFamilies, final int maxCds, final long maxBases){
		return load(fasta, gff, contribution, contributionPin, expectedFamilies, maxCds, maxBases, null);
	}

	/**
	 * Reopenable source transport, with declared identity separate from physical storage.
	 * Each open transfers one fresh byte reader to the importer. Verify must bind the
	 * expected pin to actual bytes or a previously verified immutable storage object
	 * whose current identity still matches; a fresh stat alone is not verification.
	 * The caller keeps the parent storage alive until all imports finish.
	 *
	 * The storage must remain available through final verification.
	 */
	public interface InputAccess{
		ByteFile open(String declaredPath);
		void verify(String declaredPath, String expectedPin);
	}

	/**
	 * Imports verified member streams through native parsers; a null access retains the legacy filename path.
	 *
	 * Checks each digest suffix before reading and again before returning. The
	 * contribution limit counts physical CDS rows. The base limit is checked
	 * after FASTA parsing materializes reads.
	 */
	public static Dataset load(final String fasta, final String gff, final String contribution,
			final String contributionPin, final int expectedFamilies, final int maxCds, final long maxBases, final InputAccess supplied){
		if(expectedFamilies<1 || maxCds<1 || maxBases<1){throw new IllegalArgumentException("Positive import limits are required");}
		final InputAccess access=supplied==null ? FILES : supplied;
		verify(access, contribution, contributionPin);
		final Importer importer=new Importer(expectedFamilies, maxCds, access);
		importer.readContributions(contribution);
		final String fastaPin=importer.pins.get("#assembly_sha80"), gffPin=importer.pins.get("#gff_sha80");
		verify(access, fasta, fastaPin);
		verify(access, gff, gffPin);
		long bases=0;
		for(final Read read:supplied==null ? PruningHardcaseTiles.readFasta(fasta) : readFasta(access, fasta)){
			final String name=ReferenceCdsSurvivalSidecar.normalizeHeader(read.id);
			final int tid=ReferenceCdsShredSurvivalTable.tidFromKey(name);
			bases=Math.addExact(bases, read.length());
			if(tid<1 || read.length()<1 || bases>maxBases || importer.contigs.containsKey(name)){
				throw new IllegalArgumentException("Invalid/duplicate original contig or exceeded base limit: "+name);
			}
			importer.contigs.put(name, new InputContig(name, tid, read.bases));
		}
		if(importer.contigs.isEmpty()){throw new IllegalArgumentException("Empty original assembly");}
		final ReferenceCdsShredSurvivalTable.Summary scan;
		if(supplied==null){
			scan=ReferenceCdsShredSurvivalTable.scanGenes(gff, fasta, -1, importer);
		}else{
			final int count=importer.contigs.size();
			final String[] names=new String[count];
			final int[] lengths=new int[count], tids=new int[count];
			int j=0;
			for(final InputContig contig:importer.contigs.values()){
				names[j]=contig.name;
				lengths[j]=contig.bases.length;
				tids[j++]=contig.tid;
			}
			scan=ReferenceCdsShredSurvivalTable.scanGenes(access.open(gff), gff, names, lengths, tids, importer);
		}
		if(scan.cdsRows!=importer.physical.size() || importer.canonicalRows!=scan.cdsRows){
			throw new IllegalArgumentException("Contribution and canonical GFF physical-row sets differ");
		}
		importer.readGff(gff);
		final Table[] tables=new Table[importer.contigs.size()];
		int i=0; long identities=0;
		for(final InputContig input:importer.contigs.values()){
			for(final Parts parts:input.cds){
				input.features.add(parts.feature()); identities++;
			}
			tables[i++]=new Table(input.name, input.tid, input.bases,
				input.features.toArray(new Feature[input.features.size()]), expectedFamilies);
		}
		if(identities!=scan.genes){throw new IllegalArgumentException("Source-global identity count differs from native scan");}
		// Detect input mutation between metadata verification and completed import.
		verify(access, contribution, contributionPin);
		verify(access, fasta, fastaPin);
		verify(access, gff, gffPin);
		return new Dataset(tables, contributionPin, fastaPin, gffPin, scan.genes, scan.cdsRows,
			importer.rnaRows, importer.ignoredRows, bases);
	}

	/** Validates pin syntax before delegating physical-byte identity to the selected transport. */
	private static void verify(final InputAccess access, final String path, final String pin){
		DigestSuffix.requireSuffix(pin, "coordinate import "+path);
		access.verify(path, pin);
	}

	/** Reuses the native synchronous FASTA parser; every acquired reader closes on all exits. */
	private static ArrayList<Read> readFasta(final InputAccess access, final String path){
		final FileFormat format=FileFormat.testInput(path, FileFormat.FASTA, null, false, false);
		return readFasta(format, access.open(path));
	}

	/** Owns a supplied byte reader and drains it without parser workers or changes to global settings. */
	static ArrayList<Read> readFasta(final FileFormat format, final ByteFile bytes){
		return readFasta(format, bytes, false);
	}

	/** Native UTF8 identifiers must match the independently decoded capture metadata. */
	static ArrayList<Read> readFastaUtf8(final FileFormat format, final ByteFile bytes){
		return readFasta(format, bytes, true);
	}

	private static ArrayList<Read> readFasta(final FileFormat format, final ByteFile bytes, final boolean utf8Headers){
		final String path=format==null ? "supplied FASTA" : format.name();
		final ArrayList<Read> result;
		FastaStreamerZT reader=null; Throwable failure=null;
		try{
			assert(format!=null && bytes!=null) : "Synchronous FASTA import requires a descriptor and an owned open byte reader";
			result=new ArrayList<Read>();
			reader=new FastaStreamerZT(format, 0, -1, bytes, utf8Headers); reader.start();
			for(ListNum<Read> batch=reader.nextList(); batch!=null; batch=reader.nextList()){result.addAll(batch.list);}
		}catch(RuntimeException | Error problem){failure=problem; throw problem;}
		finally{
			try{
				if(reader!=null){reader.close();}else if(bytes!=null && bytes.close()){throw new IllegalStateException("Error closing supplied FASTA "+path);}
			}catch(RuntimeException | Error closing){
				if(failure==null){throw closing;} if(closing!=failure){failure.addSuppressed(closing);}
			}
		}
		if(reader.errorState()){throw new IllegalStateException("Error reading supplied FASTA "+path);}
		return result;
	}

	/**
	 * Immutable import receipt values plus contig tables. CDS identity keys are (table.tid, feature.identity).
	 *
	 * The tables defensively copy the input bases and features.
	 */
	public static final class Dataset{
		Dataset(final Table[] tables_, final String contribution_, final String fasta_, final String gff_,
				final long genes_, final long cds_, final long rna_, final long ignored_, final long bases_){
			assert(tables_!=null && tables_.length>0 && genes_<=cds_) : "Imported rows must conserve native gene identities";
			tables=tables_; contributionPin=contribution_; fastaPin=fasta_; gffPin=gff_;
			genes=genes_; cds=cds_; rna=rna_; ignored=ignored_; bases=bases_;
		}
		/** Exact ordered bases/features and receipt parity, intended for independent input-transport checks. */
		public boolean sameContents(final Dataset other){
			if(other==null || genes!=other.genes || cds!=other.cds || rna!=other.rna || ignored!=other.ignored || bases!=other.bases
					|| !contributionPin.equals(other.contributionPin) || !fastaPin.equals(other.fastaPin) || !gffPin.equals(other.gffPin)
					|| tables.length!=other.tables.length){return false;}
			for(int i=0; i<tables.length; i++){if(!tables[i].sameContents(other.tables[i])){return false;}}
			return true;
		}
		final Table[] tables;
		public final String contributionPin, fastaPin, gffPin;
		public final long genes, cds, rna, ignored, bases;
	}

	/** One retained physical CDS row, checked against both canonical ordinals and the source GFF strand. */
	private static final class Physical{
		Physical(final String contig_, final int tid_, final int ordinal_, final int local_, final int start_, final int end_, final int rank_){
			contig=contig_; tid=tid_; ordinal=ordinal_; local=local_; start=start_; end=end_; rank=rank_;
		}
		final String contig;
		final int tid, ordinal, local, start, end, rank;
		boolean canonical, gff;
		char strand;
	}

	/**
	 * Per-identity physical parts. Canonical ordinals assigned per taxon within the input prevent collisions across contigs.
	 */
	private static final class Parts{
		Parts(final int ordinal_){ordinal=ordinal_;}
		Feature feature(){
			assert(!rows.isEmpty()) : "A canonical CDS identity must retain at least one physical row";
			final Physical[] parts=rows.toArray(new Physical[rows.size()]);
			Arrays.sort(parts, new Comparator<Physical>(){
				@Override
				public int compare(final Physical a, final Physical b){return Integer.compare(a.start, b.start);}
			});
			final int[] starts=new int[parts.length], ends=new int[parts.length], ranks=new int[parts.length];
			final char strand=parts[0].strand;
			for(int i=0; i<parts.length; i++){
				if(!parts[i].canonical || !parts[i].gff || parts[i].strand!=strand){throw new IllegalArgumentException("Incomplete or mixed-strand CDS identity");}
				starts[i]=parts[i].start; ends[i]=parts[i].end; ranks[i]=parts[i].rank;
			}
			return new Feature(ordinal, MagQCCoordinateMask.CDS, starts, ends, ranks, -1, strand);
		}
		final int ordinal;
		final ArrayList<Physical> rows=new ArrayList<Physical>();
	}

	/** Temporary input state; bases and features become immutable in the published kernel table. */
	private static final class InputContig{
		InputContig(final String name_, final int tid_, final byte[] bases_){name=name_; tid=tid_; bases=bases_;}
		final String name;
		final int tid;
		final byte[] bases;
		final IntHashMap ordinalToParts=new IntHashMap();
		final ArrayList<Parts> cds=new ArrayList<Parts>();
		final ArrayList<Feature> features=new ArrayList<Feature>();
	}

	/** Source-bound joins share the canonical scan rather than reimplementing gene identity rules. */
	private static final class Importer implements ReferenceCdsShredSurvivalTable.GeneContributionSink{
		Importer(final int families_, final int maxCds_, final InputAccess access_){families=families_; maxCds=maxCds_; access=access_;}

		/**
		 * Parses the accepted table schema, columns and family vocabulary before consuming rows.
		 * Checks the final row count against the trailer. The caller verifies source pins before opening the source FASTA and GFF.
		 */
		void readContributions(final String path){
			final LineParser1 lp=new LineParser1('\t'); final ByteFile file=access.open(path);
			boolean schema=false, columns=false, ended=false, vocabulary=false;
			Throwable failure=null;
			try{
				for(byte[] line=file.nextLine(); line!=null; line=file.nextLine()){
					if(line.length==0){throw new IllegalArgumentException("Blank contribution row");}
					lp.set(line);
					if(line[0]=='#'){
						if(lp.termEquals("#schema_version", 0)){
							if(schema || !lp.termEquals(ReferenceCdsGeneContributionTable.SCHEMA, 1)){throw new IllegalArgumentException("Contribution schema mismatch");} schema=true;
						}else if(lp.termEquals("#columns", 0)){
							if(columns || !new String(line, java.nio.charset.StandardCharsets.UTF_8).equals("#columns\t"+ReferenceCdsGeneContributionTable.COLUMNS)){
								throw new IllegalArgumentException("Contribution columns differ from native producer");
							} columns=true;
						}else if(lp.termEquals("#expected_families", 0)){
							if(vocabulary || lp.parseInt(1)!=families){throw new IllegalArgumentException("Family vocabulary size mismatch");} vocabulary=true;
						}else if(lp.termEquals("#assembly_sha80", 0) || lp.termEquals("#gff_sha80", 0)){
							if(lp.terms()!=3 || pins.put(lp.parseString(0), lp.parseString(2))!=null){throw new IllegalArgumentException("Duplicate source pin");}
						}else if(lp.termEquals("#end", 0)){
							if(ended || !lp.termEquals("G="+physical.size(), 1)){throw new IllegalArgumentException("Contribution row trailer mismatch");} ended=true;
						}
						continue;
					}
					if(!schema || !columns || !vocabulary || ended || lp.terms()!=11 || !lp.termEquals("G", 0) || physical.size()>=maxCds){
						throw new IllegalArgumentException("Incomplete, oversized or malformed contribution table");
					}
					final String query=lp.parseString(1), contig=lp.parseString(4);
					final int tid=lp.parseInt(2), ordinal=lp.parseInt(3), local=lp.parseInt(5), start=lp.parseInt(6), end=lp.parseInt(7);
					final boolean assigned=lp.termEquals("ASSIGNED", 10);
					final int rank=lp.termEquals("-", 9) ? -1 : lp.parseInt(9);
					if(tid<1 || ordinal<0 || local<0 || start<0 || end<=start || lp.parseInt(8)!=end-start
							|| rank<-1 || rank>=families || assigned!=(rank>=0) || !query.equals(contig+"_g"+local)
							|| physical.put(query, new Physical(contig, tid, ordinal, local, start, end, rank))!=null){
						throw new IllegalArgumentException("Invalid or duplicate physical contribution: "+query);
					}
				}
			}catch(RuntimeException | Error problem){failure=problem; throw problem;}
			finally{closeInput(file, path, failure);}
			if(!schema || !columns || !vocabulary || !ended || physical.isEmpty()){throw new IllegalArgumentException("Incomplete contribution artifact");}
		}

		/**
		 * Matches each native GFF-derived identity/coordinate to exactly one retained contribution row.
		 *
		 * Matches contig, row number, taxon ID, ordinal and coordinates.
		 */
		@Override
		public void observe(final String contig, final int local, final int tid, final int ordinal, final int start, final int end){
			final Physical row=physical.get(contig+"_g"+local); final InputContig input=contigs.get(contig);
			if(row==null || row.canonical || input==null || input.tid!=tid || row.tid!=tid || row.ordinal!=ordinal
					|| row.start!=start || row.end!=end || !row.contig.equals(contig)){
				throw new IllegalArgumentException("Contribution differs from canonical GFF identity/coordinates: "+contig+"_g"+local);
			}
			row.canonical=true; canonicalRows++;
			int index=input.ordinalToParts.get(ordinal);
			if(index<0){index=input.cds.size(); input.ordinalToParts.put(ordinal, index); input.cds.add(new Parts(ordinal));}
			input.cds.get(index).rows.add(row);
			geneTotals.put(tid, Math.max(geneTotals.get(tid), Math.addExact(ordinal, 1)));
		}

		/**
		 * Adds source RNA and binds CDS strand through the same contig-local GFF row numbering.
		 *
		 * Coordinates in the imported tables are zero-based and half-open.
		 */
		void readGff(final String path){
			final LineParser1 lp=new LineParser1('\t'); final ByteFile file=access.open(path);
			String current=null; int local=0; long cds=0;
			Throwable failure=null;
			try{
				for(byte[] line=file.nextLine(); line!=null; line=file.nextLine()){
					if(line.length==0 || line[0]=='#'){continue;}
					lp.set(line); if(lp.terms()!=9){throw new IllegalArgumentException("Expected nine GFF fields");}
					final boolean protein=lp.termEquals("CDS", 2), trna=lp.termEquals("tRNA", 2), rrna=lp.termEquals("rRNA", 2);
					if(!protein && !trna && !rrna){ignoredRows++; continue;}
					final String name=ReferenceCdsSurvivalSidecar.normalizeHeader(lp.parseString(0));
					final InputContig input=contigs.get(name); final int start=lp.parseInt(3)-1, end=lp.parseInt(4);
					final String direction=lp.parseString(6);
					if(input==null || start<0 || end<=start || end>input.bases.length || direction.length()!=1
							|| "+-.".indexOf(direction.charAt(0))<0){throw new IllegalArgumentException("Invalid GFF source/envelope/strand: "+name);}
					if(protein){
						if(!name.equals(current)){current=name; local=0;}
						final Physical row=physical.get(name+"_g"+local++);
						if(row==null || !row.canonical || row.gff || row.start!=start || row.end!=end){throw new IllegalArgumentException("Physical GFF row join mismatch");}
						row.gff=true; row.strand=direction.charAt(0); cds++; continue;
					}
					final int attrLength=lp.length(8), attrStart=lp.a();
					int kind=MagQCCoordinateMask.TRNA, anticodon=-1;
					if(trna){
						anticodon=CacheBuilder.parseAnticodonCode(line, attrStart, attrLength);
					}else{
						int size=0; while(size<attrLength && line[attrStart+size]!=','){size++;}
						final String subtype=new String(line, attrStart, size, java.nio.charset.StandardCharsets.UTF_8);
						kind=subtype.equals("16S") ? 1 : subtype.equals("23S") ? 2 : subtype.equals("5S") ? 3 : 4;
					}
					final int previous=Math.max(0, rnaTotals.get(input.tid));
					final int identity=Math.addExact(Math.max(0, geneTotals.get(input.tid)), previous);
					rnaTotals.put(input.tid, previous+1);
					input.features.add(new Feature(identity, kind, new int[]{start}, new int[]{end}, new int[]{-1}, anticodon, direction.charAt(0)));
					rnaRows++;
				}
			}catch(RuntimeException | Error problem){failure=problem; throw problem;}
			finally{closeInput(file, path, failure);}
			if(cds!=physical.size()){throw new IllegalArgumentException("GFF physical rows were dropped or repeated");}
		}

		final int families, maxCds;
		final InputAccess access;
		final HashMap<String, String> pins=new HashMap<String, String>();
		final HashMap<String, Physical> physical=new HashMap<String, Physical>();
		final LinkedHashMap<String, InputContig> contigs=new LinkedHashMap<String, InputContig>();
		final IntHashMap geneTotals=new IntHashMap(), rnaTotals=new IntHashMap();
		long canonicalRows, rnaRows, ignoredRows;
	}

	/** A failed close must not obscure the original parsing or callback exception. */
	private static void closeInput(final ByteFile input, final String label, final Throwable failure){
		try{if(input.close()){throw new IllegalStateException("Error closing coordinate input "+label);}}
		catch(RuntimeException | Error closing){
			if(failure==null){throw closing;} if(closing!=failure){failure.addSuppressed(closing);}
		}
	}

	/** The original filename entrypoint retains its byte hashing and native parsing behavior. */
	private static final InputAccess FILES=new InputAccess(){
		@Override
		public ByteFile open(final String path){return ByteFile.makeByteFile(path, true);}
		@Override
		public void verify(final String path, final String pin){
			if(!ReferenceCdsGeneContributionTable.sha80(path).equals(pin)){
				throw new IllegalArgumentException("Coordinate import hash mismatch: "+path);
			}
		}
	};
}
