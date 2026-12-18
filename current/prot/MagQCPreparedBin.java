package prot;

import java.util.Arrays;

import parse.LineParser1;
import structures.ByteBuilder;

/**
 * Reusable whole-bin sufficient statistics for the frozen MAG-QC input layout.
 * Counts are raw integers, never recomputed normalization or truth labels.
 *
 * Legacy rows carry the base counts. Version 2 appends observed contig count and N50.
 * Version 3 appends generic RNA counts captured for every contig. A single worker
 * owns each mutable instance.
 *
 * @author Nilou
 */
public final class MagQCPreparedBin{

	static final String SCHEMA="magqc_prepared_bin_v1";
	static final String COLUMNS="bin_id\tqc_status\tqc_domain\tqc_phylum\tlength_bp\tgc_bases\tacgt_bases"
		+"\tcoding_bp\tcds\tmapped_cds\tgene_length_sum\tgene_length_sq_sum\tr16\tr23\tr5\trother"
		+"\ttrna_total\tfamily_counts\tanticodon_counts\tdimers";
	static final String SCHEMA_V2="magqc_prepared_bin_v2";
	static final String COLUMNS_V2=COLUMNS+"\tcontig_count\tn50_bp";
	static final String SCHEMA_V3="magqc_prepared_bin_v3";
	static final String COLUMNS_V3=COLUMNS_V2+"\tgeneric_rna_counts";

	/** Allocates scratch once at the resource-bound family width. */
	public MagQCPreparedBin(int familyCount){
		if(familyCount<1){throw new IllegalArgumentException("Prepared bins require a positive bound family width");}
		families=new int[familyCount]; agg.setFam(families);
	}

	/**
	 * Parses strict integer fields and typed count lists without transient field arrays.
	 *
	 * Accepts 20-, 22-, or 23-column rows. Validates sparse ranks and supplied
	 * fragmentation values. Missing observations remain unavailable in older rows.
	 * A failed parse may leave partial state. Use the row only after parsing succeeds.
	 */
	public void parse(byte[] line){
		parser.set(line);
		if(parser.terms()!=20 && parser.terms()!=22 && parser.terms()!=23){
			throw new IllegalArgumentException("Prepared bin requires 20 legacy, 22 v2 or 23 v3 columns");
		}
		agg.reset(); Arrays.fill(families, 0);
		storedN50=0;
		id=MagQCReplayText.term(parser, 0); status=MagQCReplayText.term(parser, 1);
		domain=MagQCReplayText.term(parser, 2); phylum=MagQCReplayText.term(parser, 3);
		length=number(4, Long.MAX_VALUE); agg.gc=number(5, Long.MAX_VALUE);
		agg.acgt=number(6, Long.MAX_VALUE); agg.coding=number(7, Long.MAX_VALUE);
		agg.cds=(int)number(8, Integer.MAX_VALUE); agg.mapped=(int)number(9, Integer.MAX_VALUE);
		agg.glenSum=number(10, Long.MAX_VALUE); agg.glenSq=number(11, Long.MAX_VALUE);
		agg.r16=(int)number(12, Integer.MAX_VALUE); agg.r23=(int)number(13, Integer.MAX_VALUE);
		agg.r5=(int)number(14, Integer.MAX_VALUE); agg.rother=(int)number(15, Integer.MAX_VALUE);
		agg.trna=(int)number(16, Integer.MAX_VALUE);
		sparse(17, families); sparse(18, agg.anti); denseDimers(19);
		if(parser.terms()>=22){
			agg.contigs=(int)number(20, Integer.MAX_VALUE);
			storedN50=number(21, Long.MAX_VALUE);
			validateFragmentation();
		}
		if(parser.terms()==23){
			sparse(22, agg.genericRna); agg.genericRnaContigs=agg.contigs;
		}
		validate();
	}

	/** Returns observed contigs; legacy serialized bins cannot supply this statistic. */
	int contigCount(){
		if(agg.contigs<=0){throw new IllegalArgumentException("Prepared bin lacks observed fragmentation: "+id);}
		return agg.contigs;
	}

	/**
	 * Returns true N50, including the ceiling at odd total lengths; no label-derived proxy.
	 *
	 * Uses the observed value from a stored prepared row or computes it from captured
	 * contig lengths.
	 */
	long n50(){
		if(agg.nlens==0){
			if(storedN50<=0){throw new IllegalArgumentException("Prepared bin lacks observed N50: "+id);}
			return storedN50;
		}
		assert(agg.nlens==agg.contigs) : "Every observed contig must contribute one length to N50";
		final int[] sorted=agg.scratch(agg.nlens);
		System.arraycopy(agg.lens, 0, sorted, 0, agg.nlens);
		Arrays.sort(sorted, 0, agg.nlens);
		long total=0;
		for(int i=0; i<agg.nlens; i++){
			if(sorted[i]<=0){throw new IllegalArgumentException("Nonpositive observed contig length: "+id);}
			total=Math.addExact(total, sorted[i]);
		}
		if(total!=length){throw new IllegalArgumentException("Observed contig lengths do not sum to bin length: "+id);}
		final long half=total/2+(total&1);
		long cumulative=0;
		for(int i=agg.nlens-1; i>=0; i--){
			cumulative+=sorted[i];
			if(cumulative>=half){return sorted[i];}
		}
		throw new IllegalStateException("Positive observed lengths did not reach half of bin length");
	}

	/**
	 * Rejects missing or impossible fragmentation summaries before any v2 row is emitted.
	 *
	 * Checks observed contig count and N50 against total bin length.
	 */
	private void validateFragmentation(){
		final int count=contigCount(); final long midpoint=n50();
		if(count>length || midpoint>length || (count==1 && midpoint!=length)){
			throw new IllegalArgumentException("Prepared fragmentation is inconsistent with bin length: "+id);
		}
	}

	/**
	 * Checks only invariants supported by the cache/aggregation contract, not assumed mapped-count identities.
	 *
	 * Checks identities, count bounds and shared encoding preconditions.
	 */
	void validate(){
		if(id==null || id.isEmpty() || domain==null || domain.isEmpty() || phylum==null || phylum.isEmpty()){
			throw new IllegalArgumentException("Prepared bin identity and QuickClade fields must be explicit");
		}
		if(!"classified".equals(status) && !"partial".equals(status) && !"unknown".equals(status)){
			throw new IllegalArgumentException("Unknown QuickClade status for "+id);
		}
		// CacheBuilder sequence scan counts G/C as ACGT and each ACGT base as one base of length.
		if(length<=0 || agg.gc<0 || agg.gc>agg.acgt || agg.acgt>length){
			throw new IllegalArgumentException("Prepared bin violates 0<=GC<=ACGT<=positive length: "+id);
		}
		// MVM.copyAnticodonSnapshot derives unknown=trna-classified; a negative residual is invalid.
		long classified=0;
		for(int count:agg.anti){classified+=count;}
		if(classified>agg.trna){throw new IllegalArgumentException("Structural anticodons exceed total tRNA for "+id);}
		// Existing MVM.computeContext/encodeCount add one in int arithmetic. Refuse that endpoint
		// until the legacy arithmetic is changed separately; this is not a biological count bound.
		if(agg.cds==Integer.MAX_VALUE || agg.r16==Integer.MAX_VALUE || agg.r23==Integer.MAX_VALUE ||
			agg.r5==Integer.MAX_VALUE || agg.rother==Integer.MAX_VALUE || agg.trna==Integer.MAX_VALUE){
			throw new IllegalArgumentException("Prepared CDS/RNA counts must leave room for the existing count+1 encoding: "+id);
		}
		for(int i=0; i<agg.genericRna.length; i++){
			if(agg.genericRna[i]<0 || agg.genericRna[i]==Integer.MAX_VALUE){
				throw new IllegalArgumentException("Generic RNA counts require nonnegative count+1 encodable values: "+id+" item="+i);
			}
		}
		// Coding is summed CDS length (CacheBuilder.Acc.addCds), so overlap may exceed assembly length.
		// No family-sum=mapped or mapped<=CDS assertion is implied by the serving contract.
	}

	/**
	 * Preserves whole-bin sufficient statistics for later reencoding with retrained subnets.
	 *
	 * Appends the legacy 20-column observation row and its newline.
	 */
	void appendTo(final ByteBuilder out){appendTo(out, false);}

	/**
	 * New typed audit boundary retains the integer/list checks formerly supplied by parse.
	 *
	 * Also checks the v2 fragmentation contract.
	 */
	void validateTypedV2(){
		if(length<0 || agg.gc<0 || agg.acgt<0 || agg.coding<0 || agg.glenSum<0 || agg.glenSq<0
			|| agg.contigs<0 || agg.cds<0 || agg.mapped<0 || agg.r16<0 || agg.r23<0 || agg.r5<0 || agg.rother<0 || agg.trna<0){
			throw new IllegalArgumentException("Typed audit counts must satisfy the prepared parser's nonnegative integer contract");
		}
		// Primitive types retain parse's upper bounds; array indices retain sparse rank order/uniqueness/range.
		for(int i=0; i<families.length; i++){
			if(families[i]<0){throw new IllegalArgumentException("Negative typed audit family count at rank "+i);}
		}
		for(int i=0; i<agg.anti.length; i++){
			if(agg.anti[i]<0){throw new IllegalArgumentException("Negative typed audit anticodon count at rank "+i);}
		}
		for(int i=0; i<agg.dimer.length; i++){
			if(agg.dimer[i]<0){throw new IllegalArgumentException("Negative typed audit dimer count at index "+i);}
		}
		validate(); validateFragmentation();
	}

	/** The v2 transport appends observed contig count and N50 without changing the legacy prefix. */
	void appendTo(final ByteBuilder out, final boolean fragmentation){
		appendTo(out, fragmentation, false);
	}

	/**
	 * The v3 transport appends measured generic RNA counts without reinterpreting legacy fields.
	 *
	 * The legacy row may have a v2 or v3 suffix. The v3 suffix requires v2 observations.
	 */
	void appendTo(final ByteBuilder out, final boolean fragmentation, final boolean genericRna){
		validate();
		if(fragmentation){validateFragmentation();}
		if(genericRna){
			if(!fragmentation){throw new IllegalArgumentException("The expanded RNA transport requires the observed v2 fragmentation prefix");}
			requireGenericRna();
		}
		MagQCReplayText.appendTerm(out, id).tab(); MagQCReplayText.appendTerm(out, status).tab();
		MagQCReplayText.appendTerm(out, domain).tab(); MagQCReplayText.appendTerm(out, phylum).tab()
			.append(length).tab().append(agg.gc).tab().append(agg.acgt).tab().append(agg.coding).tab()
			.append(agg.cds).tab().append(agg.mapped).tab().append(agg.glenSum).tab().append(agg.glenSq).tab()
			.append(agg.r16).tab().append(agg.r23).tab().append(agg.r5).tab().append(agg.rother).tab().append(agg.trna).tab();
		appendSparse(out, families); out.tab(); appendSparse(out, agg.anti); out.tab();
		for(int i=0; i<16; i++){if(i>0){out.append(',');} out.append(agg.dimer[i]);}
		if(fragmentation){out.tab().append(contigCount()).tab().append(n50());}
		if(genericRna){out.tab(); appendSparse(out, agg.genericRna);}
		out.nl();
	}

	/**
	 * Legacy absent observations must never become biological zeros for a wider network.
	 *
	 * The expanded input layout requires generic RNA observations for every contig.
	 */
	void requireGenericRna(){
		if(agg.contigs<=0 || agg.genericRnaContigs!=agg.contigs){
			throw new IllegalArgumentException("Expanded RNA inputs require counts captured for every contig: "+id
				+" captured="+agg.genericRnaContigs+" contigs="+agg.contigs);
		}
	}

	/** Uses the parser's ordered sparse convention, including an explicit empty marker. */
	private static void appendSparse(final ByteBuilder out, final int[] counts){
		boolean first=true;
		for(int i=0; i<counts.length; i++){
			if(counts[i]<0){throw new IllegalArgumentException("Cannot serialize a negative prepared count");}
			if(counts[i]>0){if(!first){out.append(';');} out.append(i).append(':').append(counts[i]); first=false;}
		}
		if(first){out.append('-');}
	}

	/** Parses a nonnegative decimal integer with an explicit overflow bound. */
	private long number(int field, long max){
		parser.setBounds(field);
		return number(parser.line(), parser.a(), parser.b(), max);
	}

	/** Shared byte-range integer parser; malformed fields never wrap or silently become zero. */
	private static long number(byte[] line, int from, int to, long max){
		assert(from>=0 && to<=line.length) : "LineParser bounds and list delimiters must remain inside the source row";
		if(from>=to){throw new IllegalArgumentException("Missing prepared integer");}
		long value=0;
		for(int i=from; i<to; i++){
			final int digit=line[i]-'0';
			if(digit<0 || digit>9 || value>(max-digit)/10){throw new IllegalArgumentException("Malformed or overflowing prepared integer");}
			value=value*10+digit;
		}
		return value;
	}

	/** Rank lists are strictly increasing and unique; a dash explicitly denotes all zero counts. */
	private void sparse(int field, int[] counts){
		parser.setBounds(field);
		final byte[] line=parser.line(); final int end=parser.b();
		int start=parser.a(), previous=-1;
		if(end-start==1 && line[start]=='-'){return;}
		if(start==end){throw new IllegalArgumentException("Use - for an empty prepared count list");}
		while(start<end){
			int colon=start; while(colon<end && line[colon]!=':' && line[colon]!=';'){colon++;}
			if(colon==end || line[colon]!=':'){throw new IllegalArgumentException("Prepared count requires rank:count");}
			int stop=colon+1; while(stop<end && line[stop]!=';'){stop++;}
			final int rank=(int)number(line, start, colon, Integer.MAX_VALUE);
			final int count=(int)number(line, colon+1, stop, Integer.MAX_VALUE);
			if(rank<=previous || rank>=counts.length){throw new IllegalArgumentException("Prepared count ranks must be unique, ordered and in range");}
			counts[rank]=count; previous=rank;
			if(stop==end){return;}
			start=stop+1;
			if(start==end){throw new IllegalArgumentException("Trailing prepared count delimiter");}
		}
	}

	/**
	 * KmerTracker uses the cache's native sixteen-dimer order; no precomputed ratios are accepted.
	 *
	 * The parser requires exactly sixteen raw dimer counts.
	 */
	private void denseDimers(int field){
		parser.setBounds(field);
		final byte[] line=parser.line(); final int end=parser.b();
		int start=parser.a();
		for(int i=0; i<16; i++){
			int stop=start; while(stop<end && line[stop]!=','){stop++;}
			agg.dimer[i]=(int)number(line, start, stop, Integer.MAX_VALUE);
			if((i==15)!=(stop==end)){throw new IllegalArgumentException("Prepared dimer field requires exactly 16 counts");}
			start=stop+1;
		}
	}

	String id, status, domain, phylum;
	long length;
	private long storedN50;
	final int[] families;
	final MagQCVectorMaker.Agg agg=new MagQCVectorMaker.Agg();
	private final LineParser1 parser=new LineParser1((byte)'\t');
}
