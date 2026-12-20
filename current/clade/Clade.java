package clade;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Base64;

import bin.AdjustEntropy;
import bin.SimilarityMeasures;
import parse.LineParser1;
import prok.CallGenes;
import prok.GeneCaller;
import prok.Orf;
import cardinality.DynamicDemiLog;
import shared.KillSwitch;
import shared.Tools;
import stream.Read;
import structures.ByteBuilder;
import structures.BytePrefixDispatcher;
import tax.PrintTaxonomy;
import tax.TaxNode;
import tax.TaxTree;
import tracker.EntropyTracker;
import tracker.KmerTracker;

/**
 * Represents a taxonomic clade with k-mer frequency signatures.
 * Contains 1-mer through 5-mer counts and derived statistics for genome comparison, using canonical k-mers to reduce dimensionality.
 * @author Brian Bushnell
 * @date April 12, 2025
 */
public class Clade extends CladeObject implements Comparable<Clade>, Cloneable{

	/**
	 * Constructs a Clade with the specified taxonomic information.
	 * Initializes k-mer count arrays from 1-mer through 5-mer using canonical indexing.
	 * @param taxID_ The taxonomic ID number
	 * @param level_ The taxonomic level (e.g., species, genus)
	 * @param name_ The taxonomic name
	 */
	public Clade(int taxID_, int level_, String name_) {
		taxID=taxID_;
		level=level_;
		name=name_;
		counts=new long[6][];
		counts[1]=new long[arrayLength[1]];
		counts[2]=new long[arrayLength[2]];
		counts[3]=new long[arrayLength[3]];
		counts[4]=new long[arrayLength[4]];
		counts[5]=new long[arrayLength[5]];//Could be optionally allocated later
	}

	public static Clade makeClade(int tid) {
		if(perSequence || !useTree) {return new Clade(tid, -1, null);}
		TaxNode tn=tree.getNode(tid);
		assert(tn!=null);
		if(tn==null) {
			return new Clade(tid, -1, null);//TODO: Changed to "Unknown_TaxID_" + tid in server version
		}
		return new Clade(tn.id, tn.level, tn.name);
	}
	
	public static Clade parseClade(ArrayList<byte[]> list, LineParser1 lp) {
		int lines=0;
		int coding=Clade.DECIMAL;
		int maxk=5;
		
		int pos=0;
		lp.set(list.get(pos));
		while(lp.startsWith('#')) {//Any number of header lines; but lines with tabs are parsed
			assert(lp.startsWith('#'));
			if(lp.terms()>1) {
				lines=lp.parseInt(1);//NOTE: parsed but never read again -- parsing is driven by startsWith() asserts + list.size(), not this count, so a wrong header count is harmless (don't "fix" it as load-bearing).
				for(int i=2; i<lp.terms(); i++) {
					if(lp.termEquals("DEC", i)) {coding=Clade.DECIMAL;}
					else if(lp.termEquals("A48", i)) {coding=Clade.A48;}
					else if(lp.termEquals("DECo", i)) {coding=Clade.OFFSET_DEC;}
					else if(lp.termEquals("A48o", i)) {coding=Clade.OFFSET_A48;}
					else if(lp.termStartsWith("MAXK", i)) {maxk=lp.parseInt(i, 4);}
				}
			}
			pos++;
			lp.set(list.get(pos));
		}
		
		//First non-header line
		assert(lp.startsWith("tid"));
		int tid=lp.parseInt(1);
		
		pos++;
		lp.set(list.get(pos));
		assert(lp.startsWith("level"));
		int level=lp.parseInt(1);
		
		pos++;
		lp.set(list.get(pos));
		assert(lp.startsWith("name"));
		String name=lp.parseString(1);
		
		Clade c=new Clade(tid, level, name);
		
		pos++;
		synchronized(c) {
			if(Tools.startsWith(list.get(pos), "lineage")) {//Optional
				lp.set(list.get(pos));
				c.lineage=lp.parseString(1);
				pos++;
			}
			if(Tools.startsWith(list.get(pos), "domain")) {//Optional; cladeloader adddomain=t embeds the domain category (0-6)
				lp.set(list.get(pos));
				c.domain=lp.parseInt(1);
				pos++;
			}
			if(Tools.startsWith(list.get(pos), "gc")) {pos++;}//Optional
			if(Tools.startsWith(list.get(pos), "entropy")) {//Optional and slow, but should be in ref
				lp.set(list.get(pos));
				c.entropy=lp.parseFloat(1);
				pos++;
			}
			if(Tools.startsWith(list.get(pos), "strandedness")) {pos++;}//Calculated from dimers
			
			
			lp.set(list.get(pos));
			assert(lp.startsWith("bases")) : lp;//Could be calculated from monomers
			c.setBases(lp.parseLong(1));

			pos++;
			lp.set(list.get(pos));
			assert(lp.startsWith("contigs")) : lp;
			c.contigs=lp.parseLong(1);

			final boolean offset=(coding==Clade.OFFSET_DEC || coding==Clade.OFFSET_A48);
			for(int k=1; k<=maxk; k++) {
				pos++;
				lp.set(list.get(pos));
				assert(lp.startsWith((char)(k+'0')));
				final int terms=lp.terms();
				final int expected=arrayLength[k]+1+(offset ? 1 : 0);
				assert(k<2 || terms==1 || terms==canonicalKmers[k]+1+(offset ? 1 : 0)) :
					k+", "+c.counts[k].length+", "+canonicalKmers[k]+", "+terms+", "+expected+", "+c.bases;
				assert(terms==expected || (k>3 && terms==1)) :
					k+", "+c.counts[k].length+", "+canonicalKmers[k]+", "+terms+", "+expected+", "+c.bases;

				if(offset ? terms>=expected : terms>=arrayLength[k]+1) {
					if(coding==Clade.DECIMAL) {lp.parseLongArray(1, c.counts[k]);}
					else if(coding==Clade.A48) {lp.parseLongArrayA48(1, c.counts[k]);}
					else if(coding==Clade.OFFSET_DEC) {lp.parseLongArrayOffsetDec(1, c.counts[k]);}
					else {lp.parseLongArrayOffsetA48(1, c.counts[k]);}
				}else{
					c.counts[k]=null;
				}
			}

			//Derive bases from the monomer counts instead of trusting the stored field.
			//Databases built before 53259e69 parsed `bases` with parseInt, so any taxon exceeding
			//2^31 bases wrapped NEGATIVE at load time -- 92 such records exist in the shipped
			//refseqA48_with_ribo.spectra, including heavily-sequenced organisms like E. coli.
			//The 1-mer counts were never affected (they parse through parseLongArray), so they are
			//the authoritative total. Recomputing HERE, at the single point where a clade enters
			//the program from a file, means a corrupted count cannot propagate at all -- rather
			//than every downstream reader having to remember to call monomerSum(). That matters
			//because `bases` is not merely displayed: compareABSCOMP gates k4 and k5 on
			//bases<minK4Bases/minK5Bases, so a negative value silently demoted those references to
			//a 3-mer-only comparison forever. Falls back to the parsed value when counts[1] is
			//absent (a maxk-limited or counts-stripped record), which is all monomerSum() does.
			c.setBases(c.monomerSum());


			for(pos++; pos<list.size(); pos++) {
				final byte[] line=list.get(pos);
				lp.set(line);
				if(lp.startsWith("16S")) {
					c.readSsuCopy(true, lp.parseByteArray(1));
				}else if(lp.startsWith("18S")) {
					c.readSsuCopy(false, lp.parseByteArray(1));
				}else if(lp.startsWith("ddl")) {
					if(lp.terms()>1){
						char[] loaded=new char[lp.terms()-1];
						for(int i=0; i<loaded.length; i++){
							loaded[i]=(char)lp.parseLongA48(i+1);
						}
						c.ddl=DynamicDemiLog.fromArray(loaded, c.taxID, c.name, DDL_K);
					}
				}else if(lp.startsWith("k") && MAXK<5) {
					//do nothing
				}else{//TODO: Sometimes terminal blank lines are added
					assert(line==null || line.length==0) : "Unknown line for TaxID "+c+
						"\npos="+pos+", line='"+new String(line)+"'";
				}
			}
			c.finish();
		}
		return c;
	}
	
	//Field-name -> id for the ORDER-INDEPENDENT parser (parseCladeFlex). Extend by adding a name here AND a
	//switch case. Dispatch is zero-allocation (BytePrefixDispatcher on the line bytes -- no per-line String).
	private static final String[] FLEX_NAMES={"tid","level","name","lineage","domain","gc","entropy",
		"strandedness","bases","contigs","ddl","16S","18S","qc_name64","qc_lineage64"};
	private static final int F_TID=0, F_LEVEL=1, F_NAME=2, F_LINEAGE=3, F_DOMAIN=4, F_ENTROPY=6,
		F_CONTIGS=9, F_DDL=10, F_16S=11, F_18S=12, F_NAME64=13, F_LINEAGE64=14;//gc(5)/strandedness(7)/bases(8) recognized-but-derived
	private static final BytePrefixDispatcher FLEX=new BytePrefixDispatcher(FLEX_NAMES, (byte)'\t');
	//A record must carry these; bases/contigs are optional (bases recomputed from monomers, contigs->0).
	private static final long FLEX_REQUIRED=(1L<<F_TID)|(1L<<F_LEVEL)|(1L<<F_NAME);

	/**
	 * ORDER-INDEPENDENT record parser -- an alternative to {@link #parseClade} that dispatches metadata rows by
	 * NAME (any order; unknown rows skipped) rather than by fixed position, then parses the k-mer count block in
	 * strict fixed order. This is the backward-AND-forward-compatible shape: an old build skips a field it does
	 * not know, a new build handles a field an old file lacks. Produces a Clade IDENTICAL to parseClade for
	 * well-formed records. Metadata dispatch is zero-allocation; the only allocations are the name/lineage
	 * Strings, same as parseClade. Kept as a peer of parseClade for A/B benchmarking.
	 */
	public static Clade parseCladeFlex(ArrayList<byte[]> list, LineParser1 lp) {
		return parseCladeFlex(list, lp, false);
	}

	static Clade parseCladeFlex(ArrayList<byte[]> list, LineParser1 lp, boolean strict) {
		if(strict && list.size()<7){throw new IllegalArgumentException("Incomplete Clade record");}
		int coding=Clade.DECIMAL;
		int maxk=5;

		int pos=0;
		lp.set(list.get(pos));
		while(lp.startsWith('#')) {//header/comment rows: parse coding/MAXK, skip anything unrecognized
			if(lp.terms()>1) {
				for(int i=2; i<lp.terms(); i++) {
					if(lp.termEquals("DEC", i)) {coding=Clade.DECIMAL;}
					else if(lp.termEquals("A48", i)) {coding=Clade.A48;}
					else if(lp.termEquals("DECo", i)) {coding=Clade.OFFSET_DEC;}
					else if(lp.termEquals("A48o", i)) {coding=Clade.OFFSET_A48;}
					else if(lp.termStartsWith("MAXK", i)) {maxk=lp.parseInt(i, 4);}
				}
			}
			pos++;
			if(strict && pos>=list.size()){throw new IllegalArgumentException("Clade header has no record");}
			lp.set(list.get(pos));
		}
		if(strict && (maxk<3 || maxk>5)){throw new IllegalArgumentException("Clade MAXK must be between 3 and 5");}

		//Order-independent metadata dispatch, up to the first k-mer line (starts with a digit).
		int tid=-1, level=-1, domain=-1;
		String name=null, lineage=null;
		float entropy=0;
		long contigs=0, used=0;
		for(; pos<list.size(); pos++) {
			final byte[] line=list.get(pos);
			if(line==null || line.length==0 || line[0]=='#') {continue;}
			if(line[0]>='0' && line[0]<='9') {break;}//k-mer data begins
			lp.set(line);
			final int field=FLEX.lookup(line, 0, line.length);
			if(strict && lp.terms()<2){throw new IllegalArgumentException("Invalid Clade metadata");}
			switch(field) {
				case F_TID: tid=strict ? Integer.parseInt(lp.parseString(1)) : lp.parseInt(1); used|=(1L<<F_TID); break;
				case F_LEVEL: level=strict ? Integer.parseInt(lp.parseString(1)) : lp.parseInt(1); used|=(1L<<F_LEVEL); break;
				case F_NAME: name=lp.parseString(1); used|=(1L<<F_NAME); break;
				case F_LINEAGE: lineage=lp.parseString(1); break;
				case F_DOMAIN: domain=strict ? Integer.parseInt(lp.parseString(1)) : lp.parseInt(1); break;
				case F_ENTROPY: entropy=strict ? Float.parseFloat(lp.parseString(1)) : lp.parseFloat(1); break;
				case F_CONTIGS: contigs=strict ? Long.parseLong(lp.parseString(1)) : lp.parseLong(1); break;
				default: break;//gc/strandedness/bases: derived/recomputed; unknown: ignored (extensible)
			}
		}
		if(strict && (used&FLEX_REQUIRED)!=FLEX_REQUIRED){
			throw new IllegalArgumentException("Clade record is missing tid, level or name");
		}
		if(strict && pos+maxk>list.size()){throw new IllegalArgumentException("Incomplete Clade k-mer spectra");}
		assert((used&FLEX_REQUIRED)==FLEX_REQUIRED) :
			"Record missing a required field (tid/level/name); usedMask="+used;

		Clade c=new Clade(tid, level, name);
		synchronized(c) {
			c.lineage=lineage;
			c.domain=domain;
			c.entropy=entropy;
			c.contigs=contigs;

			final boolean offset=(coding==Clade.OFFSET_DEC || coding==Clade.OFFSET_A48);
			for(int k=1; k<=maxk; k++) {
				lp.set(list.get(pos));
				assert(lp.startsWith((char)(k+'0'))) : "Expected "+k+"-mer counts at line "+pos+": "+lp;
				final int terms=lp.terms();
				final int expected=arrayLength[k]+1+(offset ? 1 : 0);
				if(strict && (!lp.termEquals(k+"mers", 0) || (terms!=expected && (k<=3 || terms!=1)))){
					throw new IllegalArgumentException("Invalid Clade "+k+"-mer spectrum");
				}
				assert(k<2 || terms==1 || terms==canonicalKmers[k]+1+(offset ? 1 : 0)) :
					k+", "+c.counts[k].length+", "+canonicalKmers[k]+", "+terms+", "+expected+", "+c.bases;
				assert(terms==expected || (k>3 && terms==1)) :
					k+", "+c.counts[k].length+", "+canonicalKmers[k]+", "+terms+", "+expected+", "+c.bases;
				if(offset ? terms>=expected : terms>=arrayLength[k]+1) {
					if(strict){validateStructuredCounts(list.get(pos), coding);}
					if(coding==Clade.DECIMAL) {lp.parseLongArray(1, c.counts[k]);}
					else if(coding==Clade.A48) {lp.parseLongArrayA48(1, c.counts[k]);}
					else if(coding==Clade.OFFSET_DEC) {lp.parseLongArrayOffsetDec(1, c.counts[k]);}
					else {lp.parseLongArrayOffsetA48(1, c.counts[k]);}
					if(strict && offset){
						for(long count : c.counts[k]){
							if(count<0){throw new IllegalArgumentException("Clade k-mer count overflow");}
						}
					}
				}else{
					c.counts[k]=null;
				}
				pos++;
			}

			c.setBases(c.monomerSum());//authoritative total from 1-mers (overflow history in parseClade)

			for(; pos<list.size(); pos++) {
				final byte[] line=list.get(pos);
				if(line==null || line.length==0 || line[0]=='#') {continue;}
				lp.set(line);
				final int field=FLEX.lookup(line, 0, line.length);
				// An explicitly empty SSU copy retains its position in saved spectra.
				if(strict && (lp.terms()<2 || (field>=0 && field!=F_16S && field!=F_18S && lp.length(1)==0))){
					throw new IllegalArgumentException("Invalid trailing Clade data");
				}
				switch(field) {
					case F_16S: c.readSsuCopy(true, lp.parseByteArray(1)); break;
					case F_18S: c.readSsuCopy(false, lp.parseByteArray(1)); break;
					case F_NAME64: c.name=decodeStructuredText(lp); break;
					case F_LINEAGE64: c.lineage=decodeStructuredText(lp); break;
					case F_DDL:
						if(lp.terms()>1) {
							char[] loaded=new char[lp.terms()-1];
							for(int i=0; i<loaded.length; i++) {loaded[i]=(char)lp.parseLongA48(i+1);}
							c.ddl=DynamicDemiLog.fromArray(loaded, c.taxID, c.name, DDL_K);
						}
						break;
					default: break;//"kmers" when MAXK<5, or unknown trailing metadata -> ignored
				}
			}
			c.finish();
		}
		return c;
	}

	public void add(Read r, EntropyTracker et, GeneCaller caller) {
		add(r.bases, et);
		addSsuCopies(collectSsuCopies(r, caller, null));
	}

	/** Collects each selected marker feature, including sequence-identical copies at different loci. */
	static ArrayList<SsuCopy> collectSsuCopies(Read r, GeneCaller caller, ArrayList<SsuCopy> copies) {
		if(caller==null || r.length()<900) {return copies;}
		assert(callSSU);
		ArrayList<Orf> genes=caller.callGenes(r);
		if(genes==null) {return copies;}
		for(int i=0; i<genes.size(); i++) {
			Orf orf=genes.get(i);
			final boolean is16S=orf.is16S();
			if(is16S || orf.is18S()) {
				if(copies==null) {copies=new ArrayList<>();}
				copies.add(new SsuCopy(is16S, CallGenes.fetch(orf, r).bases, r.numericID, i));
			}
		}
		return copies;
	}

	void addSsuCopies(ArrayList<SsuCopy> copies) {
		if(copies==null) {return;}
		for(SsuCopy copy : copies) {
			if(primarySsu(copy.is16S)==null) {setPrimarySsu(copy.is16S, copy.bases);}
			else {addExtraSsu(copy.is16S, copy.bases);}
		}
	}

	/** The final row of each marker is the primary sequence, as in legacy readers. */
	private void readSsuCopy(boolean is16S, byte[] bases) {
		final byte[] primary=primarySsu(is16S);
		if(primary!=null) {addExtraSsu(is16S, primary);}
		setPrimarySsu(is16S, bases);
	}

	private byte[] primarySsu(boolean is16S) {return is16S ? r16S : r18S;}
	private ArrayList<byte[]> extraSsu(boolean is16S) {return is16S ? extra16S : extra18S;}

	private void setPrimarySsu(boolean is16S, byte[] bases) {
		if(is16S) {r16S=bases;}
		else {r18S=bases;}
	}

	private void addExtraSsu(boolean is16S, byte[] bases) {
		ArrayList<byte[]> extra=extraSsu(is16S);
		if(extra==null) {
			extra=new ArrayList<>();
			if(is16S) {extra16S=extra;}
			else {extra18S=extra;}
		}
		extra.add(bases);
	}

	int ssuCopyCount(boolean is16S) {
		final ArrayList<byte[]> extra=extraSsu(is16S);
		return (primarySsu(is16S)==null ? 0 : 1)+(extra==null ? 0 : extra.size());
	}

	/** Copy ordinals are marker-local and start with the primary copy. */
	byte[] ssuCopy(boolean is16S, int ordinal) {
		final byte[] primary=primarySsu(is16S);
		if(primary==null) {return extraSsu(is16S).get(ordinal);}
		return ordinal==0 ? primary : extraSsu(is16S).get(ordinal-1);
	}

	static final class SsuCopy {
		SsuCopy(boolean is16S_, byte[] bases_, long contigOrdinal_, int featureOrdinal_) {
			is16S=is16S_;
			bases=bases_;
			contigOrdinal=contigOrdinal_;
			featureOrdinal=featureOrdinal_;
		}

		final boolean is16S;
		final byte[] bases;
		final long contigOrdinal;
		final int featureOrdinal;
	}

	public void add(byte[] seq, EntropyTracker et) {
		addSequence(seq, et);
	}

	/** Same accumulator as add(byte[],EntropyTracker), returning this contig's entropy
	 * so CladeBuilder can reproduce the serial weighted-mean order after workers join. */
	float addSequence(byte[] seq, EntropyTracker et) {
		assert(seq!=null && (!calcCladeEntropy || et!=null)) : "Clade sequence counts require bases and a private entropy tracker when enabled";
		//THREAD-SAFETY: intentionally NOT synchronized (hot path). It does read-modify-write on counts/bases/entropy/
		//contigs, so the CALLER must guarantee single-thread access to `this` -- e.g. CladeLoader accumulates into a
		//thread-local `dummy` then merges into the shared map via the synchronized add(Clade). Calling this on a Clade
		//SHARED across threads is a data race that silently corrupts counts (see clade/CladeLoader#001).
		finished=false;
		countKmersMulti(seq, counts, 5);
		float seqEntropy=(calcCladeEntropy ? et.averageEntropy(seq, false) : 0);
		entropy=(entropy*bases+seqEntropy*seq.length)/(float)(bases+seq.length);
		//running bases-weighted mean: reads `bases` BEFORE incrementBases below, so weights are (old bases : new seq.length) -- correct only in this order. When calcCladeEntropy=false (default, CladeObject:498) seqEntropy=0, so entropy decays toward 0 across adds; intended -- field is query-only, and gcCompEntropy/entdif (Comparison:113) then derives from ~0 on BOTH query+ref.

		incrementBases(seq.length);
		contigs++;
		addToSketch(seq);
		return seqEntropy;
	}
	
	private void addToSketch(byte[] seq) {
		if(!MAKE_DDLS) {return;}
		if(ddl==null) {ddl=DynamicDemiLog.create(DDL_BUCKETS, DDL_K, DDL_SEED, 0f, true);}
		ddl.hash(seq, null);
	}

	public synchronized void addDDL(DynamicDemiLog other) {
		if(other==null) {return;}
		if(ddl==null) {ddl=DynamicDemiLog.create(DDL_BUCKETS, DDL_K, DDL_SEED, 0f, true);}
		ddl.add(other);
	}
	
	/**
	 * Merges another Clade into this one, combining counts and updating statistics.
	 * If this Clade is empty, it adopts the taxonomic information of the other Clade.
	 * @param c The Clade to merge into this one
	 */
	public synchronized void add(Clade c) {
		finished=false;
		synchronized(c) {//lock order this-then-c; deadlock-free -- merges accumulate into a distinct per-taxID target from source clades (no reciprocal a.add(b)/b.add(a)); see CladeLoaderMF cladeMap merge. CladeLoaderSF:108 hand-merges to bypass the c.taxID>0 assert below.
			assert(c.taxID>0) : "\n"+this+"\n"+c+"\n";
			assert(c.bases>0) : "\n"+this+"\n"+c+"\n";//Not really necessary, but preventable
			assert(taxID==c.taxID || (taxID<1 && bases==0)) : "\n"+this+"\n"+c+"\n";
			if(taxID!=c.taxID) {
				assert(taxID<0 && bases==0);
				taxID=c.taxID;
				level=c.level;
				name=c.name;
				lineage=c.lineage;
			}
			
			Tools.add(counts, c.counts);
			entropy=(entropy*bases+c.entropy*c.bases)/(float)(bases+c.bases);

			incrementBases(c.bases);
			contigs+=c.contigs;
			addDDL(c.ddl);
		}
	}
	
	/**
	 * Completes the Clade by calculating derived statistics.
	 * Computes GC content, strandedness, homopolymer and CA-GA measures, entropy compensation, and k-mer frequency arrays.
	 * Once completed, the Clade's state should not be modified.
	 */
	public synchronized void finish() {
		if(finished) {return;}
		gc=calcGC();
		strandedness=EntropyTracker.strandedness(counts[2], 2);
		hh=KmerTracker.HH(counts[2]);
		caga=KmerTracker.CAGA(counts[2]);
		gcCompEntropy=AdjustEntropy.compensate(gc, entropy);
		frequencies=new float[6][];
		//A missing 3-mer array is NOT a normal state: every record carries one, CONCISE output never
		//omits it, and difABSCOMP(3) is called unconditionally. Fail loudly and by name rather than
		//NPE several frames deep inside SIMD code, where the message names only a local variable "a".
		assert(counts[3]!=null) : KillSwitch.assertDie("Clade tid="+taxID+" ("+name+") has no 3-mer "
				+"counts; the record is truncated or was written by a broken writer.");
		frequencies[3]=toFrequencies(counts[3], 3);//[clade/Clade#002] resolved: toFrequencies now guards sum==0 (all-N / zero-3mer; note bases>0 guards do NOT catch all-N because Clade.add counts N into bases). ABSCOMP default was already safe via simd Vector.compensate's Math.max guard; only the non-ABSCOMP 1/sum path was unguarded.
		if(MAKE_FREQUENCIES && (method==ABSCOMP || method==ABS)) {
			//Guard on the ARRAY, not on `bases` alone. toBytes derives its CONCISE maxK from bases,
			//so a record whose bases was WRONG when written carries no k4/k5 counts at all. That is
			//exactly the 92 spectra records corrupted by the pre-53259e69 parseInt overflow: all 92
			//lost both spectra, because a negative bases made the writer treat them as tiny. While
			//bases stayed corrupt on reload the bases-only guard happened to match, so nothing threw;
			//repairing bases at load makes the guard stop firing and hands toFrequencies a null array.
			//An absent higher-k array is a NORMAL state (short records legitimately have none), so it
			//yields null frequencies rather than an error -- unlike the k3 case asserted above.
			frequencies[4]=(maxK<4 || counts[4]==null || bases<Comparison.minK4Bases ? null : toFrequencies(counts[4], 4));
			frequencies[5]=(maxK<5 || counts[5]==null || bases<Comparison.minK5Bases ? null : toFrequencies(counts[5], 5));
			if(DELETE_COUNTS) {counts[3]=counts[4]=counts[5]=null;}
		}
		finished=true;
	}
	
	private synchronized float calcGC() {
		long[] acgtn=counts[1];
		long a=acgtn[0], c=acgtn[1], g=acgtn[2], t=acgtn[3];
		return (float)((g+c)/Math.max(a+g+c+t, 1.0));
	}
	
	/**
	 * Makes a k-mer frequency array with raw or GC-compensated frequencies.
	 * For ABSCOMP, calls SimilarityMeasures.compensate to normalize within GC content groups; otherwise normalizes counts to sum to 1.
	 * Assumes counts come from a canonical k-mer array for compensated mode.
	 */
	public static float[] toFrequencies(long[] counts, final int k) {
		if(Comparison.method==Comparison.ABSCOMP) {return SimilarityMeasures.compensate(counts, k);}
		long sum=Tools.sum(counts);
		float inv=(sum==0 ? 0 : 1f/sum);//[clade/Clade#002] FIXED - was 1f/sum: a zero-sum counts[k] (all-N contig or bases==0 clade) -> 1/0=Inf -> NaN freqs. sum==0->inv=0 gives an all-zero freq vector (compares as maximally different), matching the guarded ABSCOMP path (simd Vector.compensate L342 inv/Math.max(aSum,1)). Only non-ABSCOMP methods reach here; ABSCOMP (default, incl. the CladeServer network path) was already safe.
		float[] freqs=new float[counts.length];
		for(int i=0; i<counts.length; i++) {freqs[i]=counts[i]*inv;}
		return freqs;
	}
	
	synchronized boolean hasSSU() {return ssuCopyCount(true)>0 || ssuCopyCount(false)>0;}

	boolean hasSsuSequence(){
		return hasSsuSequence(true) || hasSsuSequence(false);
	}

	private boolean hasSsuSequence(boolean is16S){
		for(int i=0, copies=ssuCopyCount(is16S); i<copies; i++){
			final byte[] bases=ssuCopy(is16S, i);
			if(bases!=null && bases.length>0){return true;}
		}
		return false;
	}
	
	public synchronized void clear() {
		finished=false;

		taxID=level=-1;
		name=lineage=null;

		setBases(0);
		contigs=0;
		gc=entropy=gcCompEntropy=strandedness=hh=caga=0;
		Tools.fill(counts, 0);
		ddl=null;
		r16S=r18S=null;
		extra16S=extra18S=null;
	}
	
	@Override
	public int compareTo(Clade b) {
		if(hh!=b.hh) {return hh>b.hh ? 1 : -1;}
		if(gc!=b.gc) {return gc>b.gc ? 1 : -1;}
		if(bases!=b.bases) {return bases>b.bases ? 1 : -1;}
		return taxID-b.taxID;
	}

	public CharSequence lineage() {
		if(lineage!=null) {return lineage;}
		return taxID<1 ? "NA" : (lineage=lineage(taxID).toString());
	}

	/** Returns a cached/resolvable lineage without asserting on stale local sketch taxids. */
	public CharSequence safeLineage() {
		if(lineage!=null) {return lineage;}
		return taxID>0 && tree!=null && tree.getNode(taxID, true)==null ? null : lineage();
	}
	
	public static CharSequence lineage(int tid) {
		return lineage(tid, tree);
	}

	/** Formats canonical ranks and the optional strain suffix using the specified tree. */
	public static CharSequence lineage(int tid, TaxTree tree){
		if(tree==null || tid<1) {return "NA";}
		TaxNode tn=tree.getNode(tid);
		if(tn==null) {return "NA";}
		//Base lineage (UNCHANGED): makeTaxLine emits every canonical/simple rank up to DOMAIN_E, INCLUDING all
		//simple subspecies (ss__) ancestors -- a lineage can have several (e.g. Norovirus has four). Walk up to
		//DOMAIN_E (not SUPERKINGDOM_E): current NCBI taxonomy puts the top node (e.g. Bacteria) at the DOMAIN rank,
		//above superkingdom, so stopping at SUPERKINGDOM_E dropped it. Emitting d__/sk__ when present makes the
		//lineage self-sufficient for domain 1-hot and cross-kingdom LCA -- no TaxTree at query time.
		StringBuilder sb=PrintTaxonomy.makeTaxLine(tree, tn, MIN_LINEAGE_LEVEL_E, TaxTree.DOMAIN_E, true, true);
		//Append the STRAIN token (st__), which makeTaxLine DROPS because isSimple(STRAIN_E)=false (simple
		//subspecies ss__ ancestors are already in the base above -- do NOT re-emit them, or coarser shared ss
		//rungs get lost). tree.commonAncestorLevel returns the FORMAL level of the LCA node, and the whole
		//below-species band collapses to SUBSPECIES(1); a strain reference vs its own sketch anchor therefore has a
		//subspecies-depth LCA in tree mode. Without st__, string-derived lineageLCA rounds that up to species,
		//dropping the subspecies-depth bonus in Comparison.compositeScore and flipping the top hit from the exact
		//strain to the species record. Strain is the finest below-species rank, so it goes last (after any ss__).
		for(TaxNode t=tn; t!=null && t.level<TaxTree.SPECIES; ) {
			if(t.levelExtended==TaxTree.STRAIN_E) {sb.append(";st__").append(t.name); break;}
			if(t.id==t.pid) {break;}
			t=tree.getNode(t.pid);
		}
		return sb;
	}
	
	public synchronized String toString() {
		ByteBuilder bb=new ByteBuilder();
		bb.append("tid=").append(taxID).append("\tgc=").append(gc, 4).append("\tname=").append(name);
		return bb.toString();
	}
	
	public synchronized ByteBuilder toBytes(ByteBuilder bb) {
		return toBytes(bb, false);
	}

	synchronized ByteBuilder toBytes(ByteBuilder bb, boolean structured) {
		if(bb==null) {bb=new ByteBuilder();}
		assert(finished);
		if(!finished) {finish();}
		{//header
			int lines=10+counts.length-1;
			if(domain>=0){lines++;}
			if(ddl!=null){lines++;}
			lines+=ssuCopyCount(true)+ssuCopyCount(false);
			if(structured){lines+=2;}
			bb.append('#').tab().append(lines);
			bb.tab().append(outputCoding==DECIMAL ? "DEC" : outputCoding==A48 ? "A48" :
				outputCoding==OFFSET_DEC ? "DECo" : "A48o");
			if(MAXK!=5) {bb.tab().append("MAXK").append(MAXK);}
			bb.nl();
		}
		bb.append("tid\t").append(taxID).nl();
		bb.append("level\t").append(level).tab().append(TaxTree.levelToString(Math.max(0, level))).nl();
		bb.append("name\t").append(structured ? "-" : name).nl();
		if(!structured && writeLineage && taxID>1) {bb.append("lineage\t").append(lineage()).nl();}
		if(domain>=0) {bb.append("domain\t").append(domain).nl();}
		bb.append("gc\t").append(gc, 4).nl();
		bb.append("entropy\t");
		if(structured){bb.append(Float.toString(entropy));}
		else{bb.append(entropy, 8);}
		bb.nl();
		bb.append("strandedness\t").append(strandedness, 8).nl();
		bb.append("bases\t").append(bases).nl();
		bb.append("contigs\t").append(contigs).nl();
		int maxK=Math.min(MAXK, bases<Comparison.minK4Bases ? 3 : bases<Comparison.minK5Bases ? 4 : 5);
//		assert(false) : MAXK+", "+bases+", "+outDEC+", "+Arrays.toString(counts);
		for(int k=1; k<counts.length && k<=MAXK; k++) {
			bb.append(k).append("mers");
			if(counts[k]!=null && (structured || k<=maxK || !CONCISE)) {
				bb.tab();
				if(outputCoding==DECIMAL) {bb.append(counts[k], '\t');}
				else if(outputCoding==A48) {bb.appendA48(counts[k], '\t');}
				else if(outputCoding==OFFSET_DEC) {bb.appendOffsetDec(counts[k], '\t');}
				else {bb.appendOffsetA48(counts[k], '\t');}
			}
			bb.nl();
		}
		if(ddl!=null){bb.append("ddl\t"); ddl.toBytes(bb); bb.nl();}
		appendSsuRows(bb, true);
		appendSsuRows(bb, false);
		if(structured){
			appendStructuredText(bb, "qc_name64", name);
			appendStructuredText(bb, "qc_lineage64", lineage);
		}
		return bb;
	}
	
	private static void appendStructuredText(ByteBuilder out, String label, String text){
		out.append(label).tab();
		if(text==null){out.append('-');}
		else{out.append('+').append(Base64.getEncoder().encodeToString(text.getBytes(StandardCharsets.UTF_8)));}
		out.nl();
	}

	/** Validates encoded counts without allocating a string for each field. */
	private static void validateStructuredCounts(byte[] line, int coding){
		final int radix=(coding==DECIMAL || coding==OFFSET_DEC) ? 10 : 64;
		final int tab=Tools.indexOf(line, '\t');
		long count=0;
		int digits=0;
		for(int i=tab+1; i<=line.length; i++){
			if(i==line.length || line[i]=='\t'){
				if(digits==0){throw new IllegalArgumentException("Empty Clade k-mer count");}
				count=0;
				digits=0;
				continue;
			}
			final int digit=line[i]-'0';
			if(digit<0 || digit>=radix || count>(Long.MAX_VALUE-digit)/radix){
				throw new IllegalArgumentException("Invalid Clade k-mer count");
			}
			count=count*radix+digit;
			digits++;
		}
	}

	private static String decodeStructuredText(LineParser1 parser){
		final String value=parser.parseString(1);
		if(value.equals("-")){return null;}
		if(!value.startsWith("+")){throw new IllegalArgumentException("Invalid structured query text");}
		return new String(Base64.getDecoder().decode(value.substring(1)), StandardCharsets.UTF_8);
	}

	private void appendSsuRows(ByteBuilder bb, boolean is16S) {
		final String label=is16S ? "16S\t" : "18S\t";
		final ArrayList<byte[]> extra=extraSsu(is16S);
		if(extra!=null) {
			for(byte[] bases : extra) {bb.append(label).append(bases).nl();}
		}
		final byte[] primary=primarySsu(is16S);
		if(primary!=null) {bb.append(label).append(primary).nl();}
	}

	/** A search may replace its own sketch field when folding a finished query. */
	Clade copyForSearch(){
		try{return (Clade)super.clone();}
		catch(CloneNotSupportedException e){throw new AssertionError(e);}
	}

	public boolean finished() {return finished;}
	
	public int taxID=-1;
	public int level=-1;
	public String name=null;
	public String lineage=null;
	/** Domain category 0-6 (0 bacteria,1 archaea,2 virus,3 animal,4 plant,5 fungi,6 other-euk); -1 = absent.
	 *  Embedded by cladeloader adddomain=t so the runtime domain 1-hot needs no TaxTree at load. */
	public int domain=-1;
	public final long[][] counts;
	public float[][] frequencies;

	public byte[] r16S;
	public byte[] r18S;
	private ArrayList<byte[]> extra16S, extra18S;
	public DynamicDemiLog ddl;

	public void setBases(long x) {
		bases=x;
//		assert(bases>=0) : x; //Some database records are negative
	}
	void incrementBases(long x) {
		bases+=x;
//		assert(bases>=0) : x;
	}
	public long monomerSum() {return counts==null || counts[1]==null ? bases : Tools.sum(counts[1]);}
	public long bases;
	public long contigs;
	public float gc;
	public float entropy;
	public float gcCompEntropy;
	public float strandedness;
	public float hh;
	public float caga;
	private volatile boolean finished=false;
	
	//CLEVER [verified in-file]: 4 pluggable serialization codings, dispatched symmetrically in toBytes (L352-355) and parseClade (L135-138), with the active coding selected from the header token so old+new DBs both load. A48 packs longs as base-48 ASCII; OFFSET_* additionally offset/delta-encode (per appendOffsetDec/parseLongArrayOffsetDec; impl in structures/parse, not verified here) -- both shrink the millions of refseq k-mer counts on disk vs plain DECIMAL.
	public static final int DECIMAL=0, A48=1, OFFSET_DEC=2, OFFSET_A48=3;
	public static int outputCoding=A48;
	public static int MAXK=5;
	public static boolean callSSU=true;
	public static boolean writeLineage=true;
	public static boolean MAKE_FREQUENCIES=true;
	public static boolean DELETE_COUNTS=false;//Only OK when searching local index. Which includes on server.
	public static boolean CONCISE=true;//TODO: Set to true once tested and running on server
	public static boolean MAKE_DDLS=true;
	public static int DDL_K=25;
	public static int DDL_BUCKETS=4096;
	public static long DDL_SEED=12345L;
	
}
