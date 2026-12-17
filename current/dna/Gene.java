package dna;
import java.io.Serializable;

import shared.Shared;
import shared.Tools;

/**
 * Legacy chromosome-numbered transcript annotation with inclusive, zero-based coordinates.
 * Transcript and coding intervals are genomic spans; exon sums exclude introns.
 * Exons must be ordered by increasing genomic position on either strand. Strand-aware
 * offsets and exon numbers start at the transcript's biological 5-prime end.
 * <p>Most fields are final, but the supplied exon array is borrowed, not copied.
 * Its elements and the public code tables must remain stable while readers use them;
 * this class provides no synchronization or deep immutability. The empty constructor
 * creates a sentinel, not an annotation suitable for every query or formatter.
 * Derived lengths are computed during construction; deserialized annotations retain
 * their stored values and need regeneration to adopt corrected length calculations.
 *
 * @author Brian Bushnell
 * @date Created 2012
 */
public class Gene implements Comparable<Gene>, Serializable{

	/** Serial version UID for serialization compatibility */
	private static final long serialVersionUID=-1342555621377050981L;

	/** Creates an empty Gene with default values (-1) for all numeric fields */
	public Gene(){
		chromosome=-1;
//		nc_accession=null;
		symbol=null;
		proteinAcc=null;
		id=-1;
		mrnaAcc=null;
		status=-1;
		completeness=-1;
		strand=-1;
		codeStart=txStart=-1;
		codeStop=txStop=-1;
		exons=null;
		cdsStartStat=-1;
		cdsEndStat=-1;
		exonFrames=null;
		txLength=-1;
		codeLength=-1;
		exonLength=-1;
		exonCodeLength=-1;
		aaLength=-1;
		utrLength5prime=-1;
		utrLength3prime=-1;
		readCorrectly=false;
		untranslated=false;
		pseudo=false;
		description=null;
		fullDescription=null;
		valid=true;
		primarySource=-1;
	}

	/**
	 * Creates a Gene with full annotation data and calculates derived fields.
	 * Coordinates are inclusive and zero-based; coding boundaries must lie in the
	 * transcript span. Equal coding endpoints use the legacy zero-length coding
	 * convention; untranslated remains caller-supplied.
	 * Exon arrays are borrowed. Missing/unknown annotation labels map to -1; empty or
	 * dash transcript/protein accessions become null. The constructor marks the record
	 * readCorrectly and copies valid_, rather than performing complete biological validation.
	 * UTR sums count inclusive exonic bases strictly before/after the coding boundaries;
	 * the legacy zero-coding and untranslated conventions remain distinct.
	 *
	 * @param chrom chromosome number
	 * @param strand_ + (0) or - (1) strand
	 * @param txStart_ transcription start position
	 * @param txStop_ transcription end position
	 * @param cdStart_ coding region start
	 * @param cdStop_ coding region end
	 * @param gid gene ID number
	 * @param name_ gene symbol/name
	 * @param trans_ mRNA transcript accession
	 * @param protTrans_ protein accession
	 * @param status_ validation status string
	 * @param completeness_ completeness status string
	 * @param exons_ Borrowed exons in ascending genomic order, or null
	 * @param untran true if untranslated gene
	 * @param pseudo_ true if pseudogene
	 * @param valid_ true if gene data is valid
	 * @param primarySource_ source database name
	 * @param descript_ gene description
	 * @param fullDescript_ full gene description
	 */
	public Gene(byte chrom, byte strand_, int txStart_, int txStop_, int cdStart_, int cdStop_, int gid,
			String name_, String trans_, String protTrans_, String status_, String completeness_,
			Exon[] exons_, boolean untran, boolean pseudo_, boolean valid_,
			String primarySource_, String descript_, String fullDescript_){

		chromosome=chrom;
//		nc_accession=null;
		symbol=name_;
		id=gid;
		mrnaAcc=((trans_==null || trans_.length()<1 || trans_.equals("-")) ? null : trans_);
		proteinAcc=((protTrans_==null || protTrans_.length()<1 || protTrans_.equals("-")) ? null : protTrans_);

		primarySource=primarySource_==null ? -1 : (byte)Tools.find(primarySource_, sourceCodes);
		description=descript_;
		fullDescription=fullDescript_;

		status=status_==null ? -1 : (byte)Tools.find(status_, statusCodes);
		completeness=completeness_==null ? -1 : (byte)Tools.find(completeness_, completenessCodes);
		strand=strand_;

		exons=exons_;

		txStart=txStart_;
		txStop=txStop_; //Assuming pure 0-based numbering.
		codeStart=cdStart_;
		codeStop=cdStop_; //Assuming pure 0-based numbering.

		assert(codeStart>=txStart) : "("+txStart+", "+txStop+"), ("+codeStart+", "+codeStop+") for "+mrnaAcc;
		assert(codeStop<=txStop) : "("+txStart+", "+txStop+"), ("+codeStart+", "+codeStop+") for "+mrnaAcc;

//		cdsStartStat=(byte)find("?", endStatCodes);
//		cdsEndStat=(byte)find("?", endStatCodes);
		cdsStartStat=-1;
		cdsEndStat=-1;

		exonFrames=null;

		txLength=txStop-txStart+1;
		codeLength=(codeStop==codeStart ? 0 : codeStop-codeStart+1);

		untranslated=untran;
		pseudo=pseudo_;

		int eLen=0, ecLen=0, utr0=0, utr2=0;

		if(exons!=null){

			for(Exon e : exons){

				//Gene#002: Whole UTR exons include both endpoints; spanning exons exclude the coding boundary.
				utr0+=max(0, min(e.b, codeStart)-e.a)+(e.b<codeStart ? 1 : 0);
				utr2+=max(0, e.b-max(e.a, codeStop))+(e.a>codeStop ? 1 : 0);

				int len=e.b-e.a+1;
				eLen+=len;
				len=(min(e.b, codeStop)-max(e.a, codeStart));
				len=max(0, len+1);
				ecLen+=len;
			}
		}

		exonLength=(eLen<2 ? 0 : eLen);
		exonCodeLength=(codeLength<1 || exonLength<1 ? 0 : ecLen);
		aaLength=exonCodeLength/3-1;

		assert(exonLength>=exonCodeLength) : exonLength+", "+codeLength+", "+exonCodeLength+"\n"+this+"\n";
		assert(codeLength>=exonCodeLength) : exonLength+", "+codeLength+", "+exonCodeLength+"\n"+this+"\n";

		//assert(exonCodeLength%3 == 0); //This should be true with a correct database

		if(strand==Shared.PLUS){
			utrLength5prime=untranslated ? 0 : utr0;
			utrLength3prime=untranslated ? 0 : utr2;
		}else{
			utrLength5prime=untranslated ? 0 : utr2;
			utrLength3prime=untranslated ? 0 : utr0;
		}

		//System.err.println(name+", "+exonLength+", "+exonCodeLength+(exons==null ? "" : ", "+exons.length));

		readCorrectly=true;
		valid=(readCorrectly && valid_);
	}

	/**
	 * Reconstructs an annotation using this record's structure and selected missing
	 * labels from another compatible record. Null labels and negative IDs/statuses
	 * fall back to g; an empty coding span can adopt g's nonempty coding span.
	 * The result borrows this record's exons and recomputes lengths in the constructor.
	 * It retains this record's strand, source, untranslated/pseudo flags and validity,
	 * rather than merging every field. The new constructor marks readCorrectly true.
	 * Assertions require matching strand/exon counts and near-equal exon lengths.
	 * A missing source stays missing instead of being adopted from g.
	 *
	 * @param g gene to merge with this one
	 * @return new merged Gene object
	 */
	public Gene merge(Gene g){

		assert((exons==null && g.exons==null) ||
				(exons!=null && g.exons!=null && exons.length==g.exons.length));
//		assert(exonLength==g.exonLength);
		assert(Math.abs(exonLength-g.exonLength)<=8) : "\n\n"+this+"\n\n"+g+"\n\n";
		assert(strand==g.strand);
//		assert(codeStart==g.codeStart);
//		assert(codeStop==g.codeStop);

		String Xsymbol=symbol;
		String XproteinAcc=proteinAcc;
		int Xid=id;
		String XmrnaAcc=mrnaAcc;
		int Xstatus=status;
		int Xcompleteness=completeness;
		int XcodeStart=codeStart;
		int XcodeStop=codeStop;
		int XtxStart=txStart;
		int XtxStop=txStop;
		int XcdsStartStat=cdsStartStat;
		int XcdsEndStat=cdsEndStat;
		byte[] XexonFrames=exonFrames;
		int XtxLength=txLength;
		int XcodeLength=codeLength;
		int XexonLength=exonLength;
		int XexonCodeLength=exonCodeLength;
		int XaaLength=aaLength;
		int XutrLength5prime=utrLength5prime;
		int XutrLength3prime=utrLength3prime;
//		boolean XreadCorrectly=readCorrectly;
		boolean Xuntranslated=untranslated;
		boolean Xpseudo=pseudo;
		String Xdescription=description;
		String XfullDescription=fullDescription;
		boolean Xvalid=valid;

		assert(untranslated || g.untranslated || g.codeStart>=txStart) : "\n"+this+"\n\n"+g;
		assert(untranslated || g.untranslated || g.codeStop<=txStop) : "\n"+this+"\n\n"+g;

		if(Xsymbol==null){Xsymbol=g.symbol;}
		if(XproteinAcc==null){XproteinAcc=g.proteinAcc;}
		if(Xid<0){Xid=g.id;}
		if(XmrnaAcc==null){XmrnaAcc=g.mrnaAcc;}
		if(Xstatus<0){Xstatus=g.status;}
		if(Xcompleteness<0){Xcompleteness=g.completeness;}

		if(XcodeStart==XcodeStop && g.codeStart<g.codeStop){
			assert(g.codeStart>=txStart);
			assert(g.codeStop<=txStop);
			XcodeStart=g.codeStart;
			XcodeStop=g.codeStop;
		}

		//These two should never happen...
		if(XtxStart<0){XtxStart=g.txStart;}
		if(XtxStop<0){XtxStop=g.txStop;}

		if(XcdsStartStat<0){XcdsStartStat=g.cdsStartStat;}
		if(XcdsEndStat<0){XcdsEndStat=g.cdsEndStat;}
		if(XexonFrames==null){XexonFrames=g.exonFrames;}
		if(XtxLength<0){XtxLength=g.txLength;}
		if(XcodeLength<0){XcodeLength=g.codeLength;}
		if(XexonLength<0){XexonLength=g.exonLength;}
		if(XexonCodeLength<0){XexonCodeLength=g.exonCodeLength;}
		if(XaaLength<0){XaaLength=g.aaLength;}
		if(XutrLength5prime<0){XutrLength5prime=g.utrLength5prime;}
		if(XutrLength3prime<0){XutrLength3prime=g.utrLength3prime;}
		if(Xdescription==null){Xdescription=g.description;}
		if(XfullDescription==null){XfullDescription=g.fullDescription;}

//		if(XreadCorrectly){}
//		if(Xuntranslated){}
//		if(Xpseudo){}
//		if(Xvalid){}

		//TODO Note that the readCorrectly field gets lost here
		Gene out=new Gene(chromosome, strand, XtxStart, XtxStop, XcodeStart, XcodeStop, Xid,
				Xsymbol, XmrnaAcc, XproteinAcc,
				Xstatus< 0 ? null : statusCodes[Xstatus], Xcompleteness<0 ? null : completenessCodes[Xcompleteness],
				//Gene#001: Missing/unknown source labels have a negative index, as in toString().
				exons, Xuntranslated, Xpseudo, Xvalid, primarySource>=0 ? sourceCodes[primarySource] : null,
				Xdescription, XfullDescription);

		return out;
	}

	/**
	 * Converts strand string to numeric code.
	 * @param s strand string ("+", "-", or "?")
	 * @return 0 for plus strand, 1 for minus strand, 2 for unknown
	 */
	public static byte toStrand(String s){
		assert(s!=null && s.length()==1);
		final char c=s.charAt(0);
		if(c=='+'){return Shared.PLUS;}
		else if(c=='-'){return Shared.MINUS;}
		else if(c=='?'){return 2;}
		throw new RuntimeException("Unknown strand: "+s);
	}

	/**
	 * Converts chromosome string to numeric chromosome ID.
	 * Strips a "chr" prefix if present and parses the remainder as an integer.
	 * Requires a numeric chromosome token (e.g. "chr1" or "1"); purely non-numeric
	 * names ("chrX"/"chrY"/"chrM"/"U") are unsupported and throw NumberFormatException.
	 * BBTools is chromosome-number-centric; the human-era X/Y/M/U name map (commented below) was retired.
	 * @param s chromosome string (e.g. "chr1", "1")
	 * @return chromosome number
	 */
	public static int toChromosome(final String s){
////		assert(false) : s;
//		String s2=s;
//		if(s2.endsWith("random")){s2="U";}
//		if(s2.startsWith("chr")){s2=s2.substring(3);}
//		if(s2.equals("MT")){s2="M";}
////		int loc=find2(s2.toUpperCase(), chromCodes);
//		int loc=find3(s2.toUpperCase(), chromCodes);
//
//		if(loc<0){
//			if(!Tools.isDigit(s2.charAt(0))){
//				loc=find3("U", chromCodes);
//			}else{
//				try {
//					loc=Integer.parseInt(s2);
//				} catch (NumberFormatException e) {
//					throw new RuntimeException(e);
//				}
//				assert(loc>=23 && loc<=26) : loc+", "+s;
//			}
//		}
//		assert(loc>=0) : s;
//		return loc;

		String s2=s;
		if(s2.startsWith("chr")){s2=s2.substring(3);}
		int loc=Integer.parseInt(s2); //numeric chromosome token required; see javadoc

		assert(loc>=0) : s;
		return loc;
	}

	/**
	 * Converts genome build string to numeric build number.
	 * Strips a case-insensitive build, b or hg prefix and an optional equals sign.
	 * Returns the numeric suffix directly; UCSC-to-NCBI build conversion belongs to callers.
	 * For example, {@code build36} and {@code b36} return 36, while {@code hg18} returns 18.
	 * @param s build string
	 * @return build number as integer
	 */
	public static int toBuild(final String s){
		String s2=s.toLowerCase();
		if(s2.startsWith("build")){s2=s2.substring(5);}
		else if(s2.startsWith("b")){s2=s2.substring(1);}
		else if(s2.startsWith("hg")){s2=s2.substring(2);}

		if(s2.startsWith("=")){s2=s2.substring(1);}

		assert(Tools.isDigit(s2.charAt(0))) : s;

		return Integer.parseInt(s2);
	}

	/**
	 * Parses comma-separated exon coordinates and creates Exon objects.
	 * Starts are already zero-based; exclusive ends become inclusive by subtracting one.
	 * Fills the existing exon array and interns intervals through Exon.table. This helper
	 * requires matching coordinate counts and array capacity; it is not thread-safe.
	 *
	 * @param eStarts comma-separated exon start positions
	 * @param eEnds comma-separated exon end positions
	 * @param chr chromosome number
	 * @param str strand
	 */
	private void fillExons(String eStarts, String eEnds, byte chr, byte str){
		String[] s1=eStarts.split(",");
		String[] s2=eEnds.split(",");

		int last=-1;

		for(int i=0; i<s1.length; i++){
			int a=Integer.parseInt(s1[i]);
			int b=Integer.parseInt(s2[i])-1; //Note the -1 for 0-based numbering.
			assert(a>last) : eStarts;
			last=a;

			boolean cds=overlap(a, b, codeStart, codeStop);
			boolean utr=(a<codeStart || b>codeStop);

			Exon key=new Exon(a, b, chr, str, utr, cds);
			Exon value=Exon.table.get(key);
			if(value==null){
				value=key;
				Exon.table.put(key, key);
			}
			exons[i]=value;
		}
	}

	/**
	 * Parses CCDS-format exon coordinate string into Exon array.
	 * Handles bracket notation: "[start1-end1, start2-end2, ...]" with inclusive,
	 * zero-based endpoints. Returns a new array of intervals interned in Exon.table;
	 * the unsynchronized shared table requires external ownership during parsing.
	 *
	 * @param estring CCDS exon coordinate string
	 * @param chr chromosome number
	 * @param str strand
	 * @return array of Exon objects
	 */
	private Exon[] fillExonsCCDS(String estring, byte chr, byte str){
		String[] intervals=estring.replace("[", "").replace("]", "").replace(" ", "").split(",");

		int last=-1;

		Exon[] array=new Exon[intervals.length];

		for(int i=0; i<intervals.length; i++){
			String[] temp=intervals[i].split("-");
			int a=Integer.parseInt(temp[0]);
			int b=Integer.parseInt(temp[1]); //Note the pure 0-based numbering.
			assert(a>last) : estring;
			last=a;

			boolean cds=overlap(a, b, codeStart, codeStop);
			boolean utr=(a<codeStart || b>codeStop);

			Exon key=new Exon(a, b, chr, str, utr, cds);
			Exon value=Exon.table.get(key);
			if(value==null){
				value=key;
				Exon.table.put(key, key);
			}
			array[i]=value;
		}
		return array;
	}

	/**
	 * Converts genomic coordinate to gene-relative offset.
	 * Counts exonic bases before index in transcript order; introns contribute zero.
	 * Positions outside the exons clamp to the preceding cumulative exon count,
	 * including zero before the 5-prime end and total exon length beyond the 3-prime end.
	 * Requires nonnull, sorted exons and a plus/minus strand.
	 * @param index genomic coordinate
	 * @return offset from gene start in gene coordinates
	 */
	public int toGeneRelativeOffset(int index){

		int off=0;

		if(strand==Shared.PLUS){

			//		System.out.println();
			for(Exon e : exons){
				//			System.out.print(e+" * ");

				int temp=0;
				if(e.intersects(index)){
					temp=(int)(index-e.a);
				}else if(e.a>index){
					break;
				}else{
					temp=e.length();
				}
				assert(temp<=e.length()) : index +" \t "+e+" \t "+temp+" \t "+e.length();
				assert(temp>=0) : index+", "+e;
				off+=temp;
			}

		}else if(strand==Shared.MINUS){
			for(int i=exons.length-1; i>=0; i--){
				Exon e=exons[i];

				int temp=0;
				if(e.intersects(index)){
					temp=(int)(e.b-index);
				}else if(e.b<index){
					break;
				}else{
					temp=e.length();
				}
				assert(temp<=e.length()) : index +" \t "+e+" \t "+temp+" \t "+e.length();
				assert(temp>=0) : index+", "+e;
				off+=temp;
			}

		}else{assert false : strand;}

		return off;
	}

	/**
	 * Converts a position to a strand-aware exon number and within-exon offset.
	 * Intronic positions select the next exon in transcript order with offset zero;
	 * positions beyond the 3-prime end return exon count and offset zero.
	 * Requires nonnull, sorted exons and a plus/minus strand.
	 * @param index genomic coordinate
	 * @return array of [exon_number, offset_within_exon]
	 */
	public int[] toExonRelativeOffset(int index){

		int ex=0;
		int off=0;

		if(strand==0){

			//		System.out.println();
			for(Exon e : exons){
				//			System.out.print(e+" * ");

				int temp=0;
				if(e.intersects(index)){
					temp=(int)(index-e.a);
				}else if(e.a>index){
					break;
				}else{
					ex++;
				}
				assert(temp<=e.length()) : index +" \t "+e+" \t "+temp+" \t "+e.length();
				assert(temp>=0) : index+", "+e;
				off=temp;
			}

		}else if(strand==1){
			for(int i=exons.length-1; i>=0; i--){
				Exon e=exons[i];

				int temp=0;
				if(e.intersects(index)){
					temp=(int)(e.b-index);
				}else if(e.b<index){
					break;
				}else{
					ex++;
				}
				assert(temp<=e.length()) : index +" \t "+e+" \t "+temp+" \t "+e.length();
				assert(temp>=0) : index+", "+e;
				off=temp;
			}

		}else{assert false : strand;}

//		if((index-143053138)>-3 && (index-143053138)<3){
//			assert(false) : ("\n\nLooking for "+index+" in\n"+this+
//					"\n\nwith exons\n"+Arrays.toString(exons)+"\n\nResult: "+off+"\n\n");
//		}
//
//		if((index-143053111)>-10 && (index-143053111)<10){
//			assert(false) : ("\n\nLooking for "+index+" in\n"+this+
//					"\n\nwith exons\n"+Arrays.toString(exons)+"\n\nResult: "+off+"\n\n");
//		}

//		if(off==1 && exons[exons.length-1].b==143053111){
//			assert(false) : ("\n\nLooking for "+index+" in\n"+this+
//					"\n\nwith exons\n"+Arrays.toString(exons)+"\n\nResult: "+off+"\n\n");
//		}

		//		System.out.println();
		return new int[] {ex, off};
	}

	/** Determines if this gene is a hypothetical/predicted gene based on symbol naming.
	 * @return true if gene symbol indicates hypothetical status */
	public boolean isHypothetical(){
		return isHypothetical(symbol);
	}

	/**
	 * Determines if gene symbol indicates hypothetical/predicted status.
	 * Checks for "Corf" patterns and "LOC" prefixes with numeric suffixes.
	 * @param s gene symbol string
	 * @return true if symbol indicates hypothetical gene
	 */
	public static boolean isHypothetical(String s){
		if(s==null){return false;}
		if(s.startsWith("C") && s.contains("orf")){return true;}
		if(s.length()>=4 && s.startsWith("LOC") && Tools.isDigit(s.charAt(3))){return true;}
		return false;
	}

	/**
	 * Tests if gene is a normal protein-coding gene.
	 * Excludes untranslated, pseudogenes, and hypothetical genes.
	 * @return true if valid protein-coding gene
	 */
	public boolean isNormalGene(){
		return valid && !untranslated && !pseudo && !isHypothetical();
	}

	/**
	 * Tests if genomic position intersects transcribed region.
	 * @param point genomic coordinate
	 * @return true if point is within transcription boundaries
	 */
	public boolean intersectsTx(int point){
		return point>=txStart && point<=txStop;
	}
	/**
	 * Tests if genomic position intersects translated region.
	 * @param point genomic coordinate
	 * @return true if point is within translation boundaries
	 */
	public boolean intersectsTr(int point){
		assert(!untranslated);
		return (untranslated ? false : point>=translationStart() && point<=translationStop());
	}
	/**
	 * Tests if genomic position intersects coding region.
	 * For untranslated genes, uses transcription boundaries instead.
	 * @param point genomic coordinate
	 * @return true if point intersects coding sequence
	 */
	public boolean intersectsCode(int point){
//		assert(!untranslated) : "point = "+point+"\ngene = "+this;
//		return (untranslated ? false : point>=codeStart && point<=codeEnd);
		return (untranslated ? intersectsTx(point) : point>=codeStart && point<=codeStop);
	}
	/**
	 * Tests if genomic position intersects any exon.
	 * @param point genomic coordinate
	 * @return true if point falls within an exon
	 */
	public boolean intersectsExon(int point){
		for(Exon e : exons){
			if(e.intersects(point)){return true;}
		}
		return false;
	}

	/** Tests exon membership and, for translated records, coding-span membership. */
	public boolean intersectsCodeAndExon(int point){
		if(!untranslated && !intersectsCode(point)){return false;}
		for(Exon e : exons){
			if(e.intersects(point)){return true;}
		}
		return false;
	}

	/** Tests overlap with an exon and independently with the coding span.
	 * For untranslated records only exon overlap is required. The two overlaps need
	 * not occur at the same queried base; this is not a coding-exon overlap length. */
	public boolean intersectsCodeAndExon(int a, int b){
		if(!untranslated && !intersectsCode(a, b)){return false;}
		for(Exon e : exons){
			if(e.intersects(a, b)){return true;}
		}
		return false;
	}

	/** Tests inclusive overlap with a gap between consecutive exons, regardless of coding status.
	 * Null or fewer than two exons returns false; adjacent exons violate the gap assertion. */
	public boolean intersectsIntron(int a, int b){
		if(exons==null || exons.length<2){return false;}
		if(!overlap(a, b, exons[0].a, exons[exons.length-1].b)){return false;}
		for(int i=1; i<exons.length; i++){
			Exon e1=exons[i-1];
			Exon e2=exons[i];
			assert(e1.b<e2.a) : "\n"+e1+"\n"+e2+"\n"+this+"\n";

			assert(a<=b && e1.b+1<=e2.a-1) : "\n"+e1+"\n"+e2+"\n"+this+"\n";

			if(overlap(a, b, e1.b+1, e2.a-1)){return true;}
		}
		return false;
	}

	/** Tests containment between consecutive exon boundaries with the requested margin.
	 * A margin of one excludes both exon endpoints; zero includes them. Coding status
	 * is ignored. Requires ordered endpoints and a nonnegative margin from the caller. */
	public boolean isDeepIntronic(int a, int b, int distFromEnds){
		if(exons==null){return false;}
		for(int i=1; i<exons.length; i++){
			Exon e1=exons[i-1];
			Exon e2=exons[i];
			assert(e1.b<e2.a) : "\n"+e1+"\n"+e2+"\n"+this+"\n";
			if(a>=e1.b+distFromEnds && b<=e2.a-distFromEnds){return true;}
		}
		return false;
	}

	/**
	 * Tests if interval intersects exon splice sites (start/end boundaries).
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval crosses exon boundaries
	 */
	public boolean intersectsSplice(int a, int b){
		assert(b>=a);
		if(exons==null || exons.length<2){return false;}
		if(b<txStart || a>txStop){return false;}
		for(Exon e : exons){
			if(e.a>=a && e.a<=b){return true;}
			if(e.b>=a && e.b<=b){return true;}
		}
		return false;
	}

	/**
	 * Tests if interval intersects gene within nearby distance threshold.
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval is near gene coding regions
	 */
	public boolean intersectsNearby(int a, int b){
		return intersectsCodeAndExon(a-NEAR, b+NEAR);
	}

	/**
	 * Finds which endpoint (a or b) is closer to the given point.
	 *
	 * @param a first coordinate
	 * @param b second coordinate
	 * @param point target coordinate
	 * @return the coordinate (a or b) closest to point
	 */
	private static int closestToPoint(int a, int b, int point){
		int a2=(a>point ? a-point : point-a);
		int b2=(b>point ? b-point : point-b);
		return a2<b2 ? a : b;
	}

	/**
	 * Finds the nearest coding endpoint or exon endpoint, retaining the first tie.
	 * Coding endpoints are skipped for intervals strictly inside one intron; otherwise
	 * they precede all exon endpoints. Exon numbers and side labels follow strand order.
	 * Requires sorted, nonnull exons and an ordered inclusive query interval.
	 * @param a Inclusive query start
	 * @param b Inclusive query end
	 * @return {
	 * 	distance,<br>
	 * 	nearest exon number (-1 means coding start or stop),<br>
	 * 	side (0 means start, 1 means stop),<br>
	 * 	position (1 means inside, 2 means outside, 3 means both),<br>
	 *  site coordinate
	 *  }
	 */
	public int[] nearestSpliceSite(int a, int b){

		int bestDist=999999999;
		int nearestExon=-1;
		int side=-1;
		int position=0;
		int bestSite=-1;

		boolean strictlyIntronic=this.isDeepIntronic(a, b, 1);

		if(!strictlyIntronic){
			{
				int point=codeStart;
				int x=Exon.distToPoint(a, b, point);
				if(x<bestDist){
					bestDist=x;
					bestSite=point;
					nearestExon=-1;
					position=0;
					if(a<point){position|=2;}
					if(b>=point){position|=1;}
					side=(strand==Shared.PLUS ? 0 : 1);
					if(strand==Shared.PLUS){
						side=0;
					}else if(strand==Shared.MINUS){
						side=1;
					}
				}

				point=codeStop;
				x=Exon.distToPoint(a, b, point);
				if(x<bestDist){
					bestDist=x;
					bestSite=point;
					nearestExon=-1;
					position=0;
					if(b>point){position|=2;}
					if(a<=point){position|=1;}
					side=(strand==Shared.PLUS ? 1 : 0);
				}
			}
		}

		for(int i=0; i<exons.length; i++){
			Exon e=exons[i];

			int point=e.a;
			int x=Exon.distToPoint(a, b, point);
			if(x<bestDist){
				bestDist=x;
				bestSite=point;
				nearestExon=i;
				side=(strand==Shared.PLUS ? 0 : 1);
				position=0;
				if(a<point){position|=2;}
				if(b>=point){position|=1;}
			}

			point=e.b;
			x=Exon.distToPoint(a, b, point);
			if(x<bestDist){
				bestDist=x;
				bestSite=point;
				nearestExon=i;
				side=(strand==Shared.PLUS ? 1 : 0);
				position=0;
				if(b>point){position|=2;}
				if(a<=point){position|=1;}
			}
		}

		if(nearestExon>=0 && strand==Shared.MINUS){
			nearestExon=exons.length-nearestExon-1;
		}

		return new int[] {bestDist, nearestExon, side, position, bestSite};
	}

	/**
	 * Tests if interval intersects transcribed region.
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval overlaps transcription boundaries
	 */
	public boolean intersectsTx(int a, int b){
		assert(a<=b);
		return overlap(a, b, txStart, txStop);
	}
	/**
	 * Tests if interval intersects translated region.
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval overlaps translation boundaries
	 */
	public boolean intersectsTr(int a, int b){
		assert(a<=b);
		assert(!untranslated);
		return (untranslated ? false : overlap(a, b, translationStart(), translationStop()));
	}
	/**
	 * Tests if interval intersects coding region.
	 * For untranslated genes, uses transcription boundaries instead.
	 *
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval overlaps coding sequence
	 */
	public boolean intersectsCode(int a, int b){
		assert(a<=b);
//		assert(!untranslated) : "a="+a+", b="+b+"\ngene = "+this;
//		return (untranslated ? false : overlap(a, b, codeStart, codeEnd));
		return (untranslated ? intersectsTx(a, b) : overlap(a, b, codeStart, codeStop));
	}
	/**
	 * Tests if interval intersects any exon.
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval overlaps an exon
	 */
	public boolean intersectsExon(int a, int b){
//		if(!intersectsCode(a, b)){return false;}
		assert(a<=b);
		for(Exon e : exons){
			if(e.intersects(a, b)){return true;}
		}
		return false;
	}
	/**
	 * Tests overlap with either terminal transcript interval, including coding boundary bases.
	 * Does not restrict the query to exons. An untranslated record uses its whole transcript.
	 * @param a start coordinate
	 * @param b end coordinate
	 * @return true if interval overlaps UTR regions
	 */
	public boolean intersectsUTR(int a, int b){
		if(!intersectsTx(a, b)){return false;}
		if(untranslated){return true;}
		if(overlap(a, b, txStart, codeStart)){return true;}
		if(overlap(a, b, codeStop, txStop)){return true;}
		return false;
	}
	/** Tests the strand-selected 3-prime terminal interval, including its coding boundary.
	 * Returns false for untranslated records and does not require exon overlap. */
	public boolean intersectsUTR3(int a, int b){
		if(!intersectsTx(a, b)){return false;}
		if(untranslated){return false;}
		if(strand==Shared.MINUS){
			if(overlap(a, b, txStart, codeStart)){return true;}
		}else{
			if(overlap(a, b, codeStop, txStop)){return true;}
		}
		return false;
	}
	/** Tests the strand-selected 5-prime terminal interval, including its coding boundary.
	 * Returns false for untranslated records and does not require exon overlap. */
	public boolean intersectsUTR5(int a, int b){
		if(!intersectsTx(a, b)){return false;}
		if(untranslated){return false;}
		if(strand==Shared.PLUS){
			if(overlap(a, b, txStart, codeStart)){return true;}
		}else{
			if(overlap(a, b, codeStop, txStop)){return true;}
		}
		return false;
	}

	/**
	 * Tests if two intervals overlap.
	 *
	 * @param a1 start of first interval
	 * @param b1 end of first interval
	 * @param a2 start of second interval
	 * @param b2 end of second interval
	 * @return true if intervals overlap
	 */
	private static boolean overlap(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2<=b1 && b2>=a1;
	}

	/** Returns tab-delimited header string for gene output format.
	 * @return header string for gene table output */
	public static final String header(){
		return "#chrom\tsymbol\tgeneId\tmrnaAcc\tproteinAcc" +
				"\tstrand\tcodeStart\tcodeStop\ttxStart\ttxStop" +
				"\t(UNTRANSLATED?)\t(PSEUDOGENE?)\tstatus\tcompleteness\tsource" +
				"\t[exon0start-exon0stop, ...exonNstart-exonNstop]" +
				"\tfullName\tdescription";
	}

//	public CharSequence toRefSeqFormat(){
//		return driver.ToRefGeneFormat.format(this);
//	}

	/** Formats the legacy tab-delimited annotation, with an inclusive exon interval list.
	 * Requires a valid strand and in-range nonnegative label indices; negative label
	 * indices emit empty columns. The empty sentinel is unsupported.
	 * A final trim can remove trailing empty columns. */
	@Override
	public String toString(){

		StringBuilder sb=new StringBuilder(256);

		sb.append(chromosome+"\t");
		sb.append(symbol+"\t");
		sb.append(id+"\t");
		sb.append(mrnaAcc+"\t");
		assert(proteinAcc==null || !proteinAcc.equals("null"));
		sb.append((proteinAcc==null ? "" : proteinAcc)+"\t");
		sb.append(Shared.strandCodes[strand]+"\t");
		sb.append(codeStart+"\t");
		sb.append(codeStop+"\t");
		sb.append(txStart+"\t");
		sb.append(txStop);

		sb.append("\t"+(untranslated ? "UNTRANS" : ""));
		sb.append("\t"+(pseudo ? "PSEUDO" : ""));

		sb.append("\t"+(status>=0 ? statusCodes[status] : ""));
		sb.append("\t"+(completeness>=0 ? completenessCodes[completeness] : ""));
		sb.append("\t"+(primarySource>=0 ? sourceCodes[primarySource] : ""));

		sb.append("\t[");
		String comma="";
		for(int i=0; exons!=null && i<exons.length; i++){
			sb.append(comma+exons[i].a+"-"+exons[i].b);
			comma=", ";
		}
		sb.append("]");

		assert(description==null || (!description.equals("null") && description.length()>0));
		sb.append("\t"+(description==null ? "" : description));

		assert(fullDescription==null || (!fullDescription.equals("null") && fullDescription.length()>0));
		sb.append("\t"+(fullDescription==null ? "" : fullDescription));

		String s=sb.toString();
		return Character.isWhitespace(s.charAt(0)) ? s : s.trim();
	}

	/** Returns abbreviated string representation with key gene information.
	 * @return compact gene summary string */
	public String toShortString(){

		StringBuilder sb=new StringBuilder(256);

		sb.append("chr"+chromosome+"\t");
		sb.append(symbol+"\t");
		sb.append(mrnaAcc+"\t");
		sb.append(Shared.strandCodes[strand]+"\t");
		sb.append("("+codeStart+" - "+codeStop+")");
		return sb.toString();
	}

	/** Orders chromosome, transcript/coding coordinates, exon length, strand, ID and labels.
	 * Symbol and transcript accession use lexicographic order with nulls last;
	 * individual exon coordinates and most annotation flags do not participate. */
	@Override
	public int compareTo(Gene other){
		if(chromosome<other.chromosome){return -1;}
		if(chromosome>other.chromosome){return 1;}

		if(txStart<other.txStart){return -1;}
		if(txStart>other.txStart){return 1;}

		if(txStop<other.txStop){return -1;}
		if(txStop>other.txStop){return 1;}

		if(codeStart<other.codeStart){return -1;}
		if(codeStart>other.codeStart){return 1;}

		if(codeStop<other.codeStop){return -1;}
		if(codeStop>other.codeStop){return 1;}

		if(exonLength<other.exonLength){return -1;}
		if(exonLength>other.exonLength){return 1;}

		if(strand<other.strand){return -1;}
		if(strand>other.strand){return 1;}

		if(id<other.id){return -1;}
		if(id>other.id){return 1;}

		int s=compareNullsLast(symbol, other.symbol);
		if(s!=0){return s;}
		return compareNullsLast(mrnaAcc, other.mrnaAcc);
	}

	/**
	 * Tests if genes have identical genomic coordinates and exon structure.
	 * Checks coordinates, strand, exon length and each exon interval, but ignores IDs,
	 * labels and most annotations. This relation is different from equals(), not a
	 * stricter version of it. Requires a nonnull argument.
	 * @param other gene to compare
	 * @return true if genes are structurally identical
	 */
	public boolean isIdenticalTo(Gene other){
		if(chromosome!=other.chromosome){return false;}
		if(strand!=other.strand){return false;}
		if(txStart!=other.txStart){return false;}
		if(txStop!=other.txStop){return false;}
		if(codeStart!=other.codeStart){return false;}
		if(codeStop!=other.codeStop){return false;}
		if(exonLength!=other.exonLength){return false;}
//		if(pseudo!=other.pseudo || untranslated!=other.untranslated){return false;}
		if(exons==null){
			if(other.exons!=null){return false;}
		}else{
			if(other.exons==null || (other.exons.length!=exons.length)){return false;}
			for(int i=0; i<exons.length; i++){
				Exon e1=exons[i], e2=other.exons[i];
				if(e1.a!=e2.a || e1.b!=e2.b){return false;}
				//assert(e1.equals(e2));
				//if(!e1.equals(e2)){return false;}
			}
		}
		return true;
	}

	/** Legacy typed equality; null or a non-Gene argument is unsupported. */
	@Override
	public boolean equals(Object other){
		return equals((Gene)other);
	}

	/**
	 * Tests equality using compareTo() method for consistent ordering.
	 * @param other gene to compare
	 * @return true if genes are equal
	 */
	public boolean equals(Gene other){//TODO check this
		return this==other ? true : compareTo(other)==0;
	}

	/** Hashes transcript coordinates, chromosome and strand, a subset of equality fields. */
	@Override
	public int hashCode(){
		int xor=txStart^(Integer.rotateLeft(txStop, 16));
		xor^=(chromosome<<20);
		xor^=strand;
		return xor;
	}

	/**
	 * Returns the lowest exon coordinate, falling back to codeStart when no exons exist.
	 * Despite the legacy name, this can include untranslated exonic sequence.
	 * Uses first exon start if exons exist, otherwise coding start.
	 * @return translation start position
	 */
	public int translationStart(){ //TODO Make into a field
		return (exons==null || exons.length==0) ? codeStart : exons[0].a;
	}

	/**
	 * Returns the highest exon coordinate, falling back to codeStop when no exons exist.
	 * Despite the legacy name, this can include untranslated exonic sequence.
	 * Uses last exon end if exons exist, otherwise coding end.
	 * @return translation stop position
	 */
	public int translationStop(){ //TODO Make into a field
		return (exons==null || exons.length==0) ? codeStop : exons[exons.length-1].b;
	}

	/**
	 * Returns coding start position adjusted for strand orientation.
	 * On plus strand returns codeStart, on minus strand returns codeStop.
	 * @return strand-adjusted coding start
	 */
	public int codeStartStrandCompensated(){ //TODO Make into a field
		return strand==Shared.PLUS ? codeStart : codeStop;
	}

	/**
	 * Returns coding stop position adjusted for strand orientation.
	 * On plus strand returns codeStop, on minus strand returns codeStart.
	 * @return strand-adjusted coding stop
	 */
	public int codeStopStrandCompensated(){ //TODO Make into a field
		return strand==Shared.PLUS ? codeStop : codeStart;
	}

	/** Returns translation start position adjusted for strand orientation.
	 * @return strand-adjusted translation start */
	public int translationStartStrandCompensated(){ //TODO Make into a field
		if(strand==Shared.PLUS){
			return (exons==null || exons.length==0) ? codeStart : exons[0].a;
		}else{
			return (exons==null || exons.length==0) ? codeStop : exons[exons.length-1].b;
		}
	}

	/** Returns translation stop position adjusted for strand orientation.
	 * @return strand-adjusted translation stop */
	public int translationStopStrandCompensated(){ //TODO Make into a field
		if(strand==Shared.PLUS){
			return (exons==null || exons.length==0) ? codeStop : exons[exons.length-1].b;
		}else{
			return (exons==null || exons.length==0) ? codeStart : exons[0].a;
		}
	}

	/**
	 * Returns exon start position adjusted for strand orientation.
	 * @param exNum exon number (0-based)
	 * @return strand-adjusted exon start position
	 */
	public int exonStartStrandCompensated(int exNum){
		if(strand==Shared.PLUS){
			return (exons==null || exons.length==0) ? codeStart : exons[exNum].a;
		}else{
			return (exons==null || exons.length==0) ? codeStop : exons[exons.length-exNum-1].b;
		}
	}

	/**
	 * Returns exon stop position adjusted for strand orientation.
	 * @param exNum exon number (0-based)
	 * @return strand-adjusted exon stop position
	 */
	public int exonStopStrandCompensated(int exNum){
		if(strand==Shared.PLUS){
			return (exons==null || exons.length==0) ? codeStop : exons[exNum].b;
		}else{
			return (exons==null || exons.length==0) ? codeStart : exons[exons.length-exNum-1].a;
		}
	}

	/**
	 * Finds exon number closest to the given interval.
	 * Returns strand-compensated exon number for consistent orientation.
	 *
	 * @param a interval start
	 * @param b interval end
	 * @return exon number closest to interval
	 */
	public int findClosestExon(int a, int b){
		if(exons==null || exons.length==0){return 0;}
		int best=Integer.MAX_VALUE;
		int exnum=-1;
		for(int i=0; i<exons.length; i++){
			Exon e=exons[i];
			int x=calcDistance(a, b, e.a, e.b);
			if(x<best){
				best=x;
				if(strand==Shared.PLUS){exnum=i;}
				else{exnum=exons.length-i-1;}
			}
		}
		assert(exnum>=0);
		return exnum;
	}

	/** Calculates the minimal distance between two ranges: (a1, b1) and (a2, b2). */
	public static final int calcDistance(int a1, int b1, int a2, int b2){
		assert(a1<=b1);
		assert(a2<=b2);
		int r;
		if(b1>=a2 && b2>=a1){r=0;}
		else if(a1>b2){r=a1-b2;}
		else{r=a2-b1;}
		assert(r>=0) : r;
		return r;
	}

	/** Returns minimum of two integers */
	private static final int min(int x, int y){return x<y ? x : y;}
	/** Returns maximum of two integers */
	private static final int max(int x, int y){return x>y ? x : y;}
	/** Null-safe String comparison with nulls ordered last. */
	private static final int compareNullsLast(String x, String y){
		if(x==null){return y==null ? 0 : 1;}
		if(y==null){return -1;}
		return x.compareTo(y);
	}

	/** Transcription start position */
	public final int txStart;
	/** Transcription end position */
	public final int txStop;
	/** Coding region start */
	public final int codeStart;
	/** Coding region end */
	public final int codeStop;

	/** Length of transcribed area */
	public final int txLength;

	/** Inclusive coding-span length, except equal endpoints use the legacy value zero. */
	public final int codeLength;

	/** Sum of inclusive exon lengths, clamped to zero when that sum is less than two. */
	public final int exonLength;

	/** Length of exonic coding region */
	public final int exonCodeLength;

	/** exonCodeLength/3 minus one presumed stop codon; can be -1 for noncoding records. */
	public final int aaLength;

	/** Inclusive exonic bases before the biological coding start; zero for untranslated records. */
	public final int utrLength5prime;
	/** Inclusive exonic bases after the biological coding stop; zero for untranslated records. */
	public final int utrLength3prime;

	/** Reference sequence chromosome or scaffold */
	public final byte chromosome;
	/** + or - for strand */
	public final byte strand;
	/** Reserved index into endStatCodes; current constructors initialize it to -1. */
	public final byte cdsStartStat;
	/** Reserved index into endStatCodes; current constructors initialize it to -1. */
	public final byte cdsEndStat;

	/** True if gene was parsed successfully from input */
	public final boolean readCorrectly;

	/** Borrowed mutable exon array in ascending genomic order, or null. */
	public final Exon[] exons;

	/** Exon frame {0,1,2}, or -1 if no frame for exon */
	public final byte[] exonFrames;

	/** Name of gene (usually transcript_id from GTF) */
	public final String mrnaAcc;

	/** Protein accession */
	public final String proteinAcc;

	/** Alternate name (e.g. gene_id from GTF) */
	public final String symbol;

	/** Brief gene description */
	public final String description;

	/** Complete gene description */
	public final String fullDescription;

	/** Index into sourceCodes array for data source */
	public final byte primarySource;

	/* CCDS file format:
	 * chromosome	nc_accession	gene	gene_id	ccds_id	ccds_status	cds_strand	cds_from	cds_to	cds_locations	match_type */

	/* CCDS format stuff */

//	public final String nc_accession;
	/** Validation status index into statusCodes array */
	public final byte status;
	/** Completeness status index into completenessCodes array */
	public final byte completeness;
	/** Numeric gene identifier */
	public final int id;

	/** True if gene is not translated to protein */
	public final boolean untranslated;
	/** True if gene is a pseudogene */
	public final boolean pseudo;
	/** Caller-supplied validity for populated records; not a complete validation result. */
	public final boolean valid;

	/** Array of data source names for primarySource field indexing */
	public static final String[] sourceCodes={
		"seqGene", "knownGene", "refGene", "unionGene",
		"reserved1", "reserved2", "reserved3", "reserved4"
	};

	/** Index with cdsStartStat and cdsEndStat */
	public static final String[] endStatCodes={"none", "unk", "incmpl", "cmpl"};

	/** Array of gene validation status names */
	public static final String[] statusCodes={
		"Unknown", "Reviewed", "Validated", "Provisional", "Predicted", "Inferred", "Public"

//		"Public", "Reviewed, update pending", "Reviewed, withdrawal pending",
//		"Withdrawn", "Withdrawn, inconsistent annotation",
//		"Under review, withdrawal", "Under review, update",

	};

	/** Array of gene completeness status names */
	public static final String[] completenessCodes={
		"Unknown", "Complete5End", "Complete3End", "FullLength", "IncompleteBothEnds", "Incomplete5End", "Incomplete3End", "Partial"
	};

	/** Index with chromosome number */
	public static final String[] chromCodes={"A", "1", "2", "3", "4", "5", "6",
		"7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18",
		"19", "20", "21", "22", "X", "Y", "M", "U"};

	/** Distance threshold for nearby intersection queries */
	private static final int NEAR=Data.NEAR;

	/** Status code for unknown gene validation status */
	public static final byte STAT_UNKNOWN=0;
	/** Status code for reviewed gene */
	public static final byte STAT_REVIEWED=1;
	/** Status code for validated gene */
	public static final byte STAT_VALIDATED=2;
	/** Status code for provisional gene */
	public static final byte STAT_PROVISIONAL=3;
	/** Status code for predicted gene */
	public static final byte STAT_PREDICTED=4;
	/** Status code for inferred gene */
	public static final byte STAT_INFERRED=5;
	/** Status code for public gene */
	public static final byte STAT_PUBLIC=6;

}
