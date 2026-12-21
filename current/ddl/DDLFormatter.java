package ddl;

import java.io.PrintStream;

import structures.ByteBuilder;

/**
 * Instance-based output formatter for DDL comparison results.
 * Controls column selection, output format, and result rendering.
 * All mutable formatter state is per-instance — safe for multi-use, server mode,
 * and concurrent callers with different settings when each output uses its own formatter.
 *
 * Owns its own {@link #parse} method for CLI argument delegation:
 * the caller's parse loop calls {@code if(formatter.parse(arg, a, b)){}} first,
 * falling through to its own handling only if the formatter doesn't claim the arg.
 *
 * @author Noire, Brian Bushnell
 * @date May 17, 2026
 */
public class DDLFormatter implements Cloneable {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public DDLFormatter(){}

	@Override
	public DDLFormatter clone(){
		try{
			return (DDLFormatter)super.clone();
		}catch(CloneNotSupportedException e){
			throw new RuntimeException(e);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Parsing            ----------------*/
	/*--------------------------------------------------------------*/

	/** Parses a single CLI argument.
	 * @param arg Original argument string
	 * @param a Lowercase parameter name (leading hyphens stripped)
	 * @param b Value string (may be null for boolean flags)
	 * @return true if this argument was recognized and handled */
	public boolean parse(String arg, String a, String b){
		if(a.equals("format")){
			if(b==null || b.equalsIgnoreCase("tab") || b.equalsIgnoreCase("tabular")){
				format=FORMAT_TAB;
			}else if(b.equalsIgnoreCase("json")){
				format=FORMAT_JSON;
			}else if(b.equalsIgnoreCase("oneline") || b.equalsIgnoreCase("3col")
					|| b.equalsIgnoreCase("query_ref_ani")){
				format=FORMAT_QUERY_REF_ANI;
			}else{
				format=Integer.parseInt(b);
			}
		}
		else if(a.equals("json")){
			if(b==null || b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")){
				format=FORMAT_JSON;
			}
		}
		else if(a.equals("printani") || a.equals("ani")){printANI=parseBool(b);}
		else if(a.equals("printwkid") || a.equals("wkid")){printWKID=parseBool(b);}
		else if(a.equals("printcompleteness") || a.equals("completeness")){printCompleteness=parseBool(b);}
		else if(a.equals("printcontainment") || a.equals("containment")){printContainment=parseBool(b);}
		else if(a.equals("printmatches") || a.equals("matches")){printMatches=parseBool(b);}
		else if(a.equals("printbases") || a.equals("bases")){printBases=parseBool(b);}
		else if(a.equals("printtaxid") || a.equals("showtaxid") || a.equals("printtid") || a.equals("showtid")){printTaxID=parseBool(b);}
		else if(a.equals("printname") || a.equals("showname")){printName=parseBool(b);}
		else if(a.equals("printcardinality") || a.equals("cardinality") || a.equals("card")){printCardinality=parseBool(b);}
		else if(a.equals("printqueryname") || a.equals("queryname") || a.equals("qname")){printQueryName=parseBool(b);}
		else if(a.equals("printssu") || a.equals("ssuani")){printSSU=parseBool(b);}
		else if(a.equals("printtype") || a.equals("type")){printType=parseBool(b);}
		else if(a.equals("printqlen") || a.equals("qlen")){printQLen=parseBool(b);}
		else if(a.equals("printrlen") || a.equals("rlen")){printRLen=parseBool(b);}
		else if(a.equals("printfile")){printFile=parseBool(b);}
		else if(a.equals("printcontig")){printContig=parseBool(b);}
		else if(a.equals("printstart")){printStart=parseBool(b);}
		else if(a.equals("printstrand")){printStrand=parseBool(b);}
		else if(a.equals("printrank") || a.equals("rank")){printRank=parseBool(b);}
		else if(a.equals("printlineage") || a.equals("lineage")){printLineage=parseBool(b);}
		else if(a.equals("printsequence") || a.equals("sequence") || a.equals("seq")){printSequence=parseBool(b);}
		else if(a.equals("alignani") || a.equals("usealignmentani")){useAlignmentANI=parseBool(b);}
		else if(a.equals("printall")){
			boolean x=parseBool(b);
			printANI=x; printWKID=x; printCompleteness=x; printContainment=x;
			printMatches=x; printBases=x; printTaxID=x; printName=x;
			printCardinality=x; printQueryName=x; printSSU=x;
		}
		else if(a.equals("noheader")){noHeader=parseBool(b);}
		else{return false;}
		return true;
	}

	private static boolean parseBool(String b){
		return b==null || b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true");
	}

	/*--------------------------------------------------------------*/
	/*----------------       Format Dispatch        ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes the finished report and checks stdout for write or flush failures. */
	static void writeResults(ByteBuilder bb){
		writeResults(bb.toString());
	}

	static void writeResults(String report){
		PrintStream out=System.out;
		out.print(report);
		if(out.checkError()){throw new IllegalStateException("Could not write DDL results to stdout");}
	}

	/** Empty result for an SSU request that supplied no usable query sequences. */
	static String emptySSUReport(boolean json){
		return json ? "{\"query_count\":0,\"ref_count\":0,\"elapsed_ms\":0,\"results\":[]}" : "# No valid SSU sequences found in input\n";
	}

	/** Formats a header line into the ByteBuilder.
	 * Call once before formatting results (unless noHeader is set). */
	public void header(ByteBuilder bb){
		if(noHeader){return;}
		switch(format){
			case FORMAT_TAB: headerTab(bb); break;
			case FORMAT_JSON: break;
			case FORMAT_QUERY_REF_ANI: headerQueryRefAni(bb); break;
			default: headerTab(bb); break;
		}
	}

	/** Formats a single comparison result into the ByteBuilder.
	 * @param c The comparison to format
	 * @param bb Destination ByteBuilder */
	public void format(DDLComparison c, ByteBuilder bb){
		switch(format){
			case FORMAT_TAB: formatTab(c, bb); break;
			case FORMAT_JSON: formatJson(c, bb); break;
			case FORMAT_QUERY_REF_ANI: formatQueryRefAni(c, bb); break;
			default: formatTab(c, bb); break;
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Tabular Format         ----------------*/
	/*--------------------------------------------------------------*/

	private void headerTab(ByteBuilder bb){
		boolean first=true;
		if(printANI){if(!first){bb.tab();} bb.append("ANI"); first=false;}
		if(printWKID){if(!first){bb.tab();} bb.append("WKID"); first=false;}
		if(printRank){if(!first){bb.tab();} bb.append("Rank"); first=false;}
		if(printCompleteness){if(!first){bb.tab();} bb.append("Complt"); first=false;}
		if(printContainment){if(!first){bb.tab();} bb.append("Cont"); first=false;}
		if(printMatches){if(!first){bb.tab();} bb.append("Matches"); first=false;}
		if(printSSU){if(!first){bb.tab();} bb.append("SSU"); first=false;}
		if(printType){if(!first){bb.tab();} bb.append("Type"); first=false;}
		if(printQLen){if(!first){bb.tab();} bb.append("qLen"); first=false;}
		if(printRLen){if(!first){bb.tab();} bb.append("rLen"); first=false;}
		if(printBases){if(!first){bb.tab();} bb.append("Bases"); first=false;}
		if(printCardinality){if(!first){bb.tab();} bb.append("Card"); first=false;}
		if(printTaxID){if(!first){bb.tab();} bb.append("TID"); first=false;}
		if(printQueryName){if(!first){bb.tab();} bb.append("Query"); first=false;}
		if(printName){if(!first){bb.tab();} bb.append("Name"); first=false;}
		if(printFile){if(!first){bb.tab();} bb.append("File"); first=false;}
		if(printContig){if(!first){bb.tab();} bb.append("Contig"); first=false;}
		if(printStart){if(!first){bb.tab();} bb.append("Start"); first=false;}
		if(printStrand){if(!first){bb.tab();} bb.append("Strand"); first=false;}
		if(printLineage){if(!first){bb.tab();} bb.append("Lineage"); first=false;}
		if(printSequence){if(!first){bb.tab();} bb.append("Sequence"); first=false;}
		bb.nl();
	}

	private void formatTab(DDLComparison c, ByteBuilder bb){
		boolean first=true;
		if(printANI){
			if(!first){bb.tab();}
			appendMetric(bb, displayAni(c), 4);
			first=false;
		}
		if(printWKID){if(!first){bb.tab();} appendMetric(bb, c.wkid, 4); first=false;}
		if(printRank){if(!first){bb.tab();} bb.append(c.rank); first=false;}
		if(printCompleteness){if(!first){bb.tab();} appendMetric(bb, c.completenessAB, 4); first=false;}
		if(printContainment){if(!first){bb.tab();} appendMetric(bb, c.containmentAB, 4); first=false;}
		if(printMatches){if(!first){bb.tab();} bb.append(c.equal); first=false;}
		if(printSSU){if(!first){bb.tab();} appendMetric(bb, c.ssuIdentity, 4); first=false;}
		if(printType){if(!first){bb.tab();} bb.append(ssuType(c.refRecord)); first=false;}
		if(printQLen){if(!first){bb.tab();} bb.append(ssuLen(c.queryRecord)); first=false;}
		if(printRLen){if(!first){bb.tab();} bb.append(ssuLen(c.refRecord)); first=false;}
		if(printBases){if(!first){bb.tab();} bb.append(c.refRecord!=null ? c.refRecord.bases : 0); first=false;}
		if(printCardinality){if(!first){bb.tab();} bb.append(c.refRecord!=null ? c.refRecord.cardinality : -1); first=false;}
		if(printTaxID){if(!first){bb.tab();} bb.append(c.refRecord!=null ? c.refRecord.taxID : -1); first=false;}
		if(printQueryName){if(!first){bb.tab();} bb.append(qname(c)); first=false;}
		if(printName){if(!first){bb.tab();} bb.append(rname(c)); first=false;}
		if(printFile){if(!first){bb.tab();} bb.append(c.queryRecord!=null && c.queryRecord.filename!=null ? c.queryRecord.filename : "-"); first=false;}
		if(printContig){if(!first){bb.tab();} bb.append(c.queryRecord!=null && c.queryRecord.contigName!=null ? c.queryRecord.contigName : "-"); first=false;}
		if(printStart){if(!first){bb.tab();} bb.append(c.queryRecord!=null && c.queryRecord.ssuStart>=0 ? c.queryRecord.ssuStart : -1); first=false;}
		if(printStrand){if(!first){bb.tab();} bb.append(c.queryRecord!=null && c.queryRecord.ssuStrand!=0 ? (char)c.queryRecord.ssuStrand : '-'); first=false;}
		if(printLineage){if(!first){bb.tab();} bb.append(c.refRecord!=null && c.refRecord.lineage!=null ? c.refRecord.lineage : "-"); first=false;}
		if(printSequence){if(!first){bb.tab();} bb.append(seqString(c.refRecord)); first=false;}
		bb.nl();
	}

	/*--------------------------------------------------------------*/
	/*----------------        JSON Format           ----------------*/
	/*--------------------------------------------------------------*/

	/** Starts a JSON array. Call before formatting individual results. */
	public void jsonStart(ByteBuilder bb){
		bb.append('[').nl();
		jsonFirst=true;
	}

	/** Ends a JSON array. Call after all results are formatted. */
	public void jsonEnd(ByteBuilder bb){
		bb.nl().append(']').nl();
	}

	private void formatJson(DDLComparison c, ByteBuilder bb){
		if(!jsonFirst){bb.append(',').nl();}
		jsonFirst=false;
		bb.append("  {");
		boolean f=true;
		if(printANI){if(!f){bb.append(',');} bb.append("\"ANI\":"); appendJsonFloat(bb, displayAni(c), 6); f=false;}
		if(printWKID && c.wkid>=0){if(!f){bb.append(',');} bb.append("\"WKID\":"); appendJsonFloat(bb, c.wkid, 6); f=false;}
		if(printRank){if(!f){bb.append(',');} bb.append("\"Rank\":").append(c.rank); f=false;}
		if(printCompleteness && c.completenessAB>=0){if(!f){bb.append(',');} bb.append("\"Completeness\":"); appendJsonFloat(bb, c.completenessAB, 6); f=false;}
		if(printContainment && c.containmentAB>=0){if(!f){bb.append(',');} bb.append("\"Containment\":"); appendJsonFloat(bb, c.containmentAB, 6); f=false;}
		if(printMatches){if(!f){bb.append(',');} bb.append("\"Matches\":").append(c.equal); f=false;}
		if(printBases && c.refRecord!=null){if(!f){bb.append(',');} bb.append("\"Bases\":").append(c.refRecord.bases); f=false;}
		if(printCardinality && c.refRecord!=null){if(!f){bb.append(',');} bb.append("\"Cardinality\":").append(c.refRecord.cardinality); f=false;}
		if(printSSU && c.ssuIdentity>=0){if(!f){bb.append(',');} bb.append("\"SSU\":"); appendJsonFloat(bb, c.ssuIdentity, 4); f=false;}
		if(printType){if(!f){bb.append(',');} bb.append("\"Type\":\"").append(ssuType(c.refRecord)).append('"'); f=false;}
		if(printQLen){if(!f){bb.append(',');} bb.append("\"qLen\":").append(ssuLen(c.queryRecord)); f=false;}
		if(printRLen){if(!f){bb.append(',');} bb.append("\"rLen\":").append(ssuLen(c.refRecord)); f=false;}
		if(printTaxID && c.refRecord!=null){if(!f){bb.append(',');} bb.append("\"TaxID\":").append(c.refRecord.taxID); f=false;}
		String qn=qname(c); if(printQueryName && !qn.equals("-")){if(!f){bb.append(',');} bb.append("\"Query\":\""); escapeJson(bb, qn); bb.append('"'); f=false;}
		String rn=rname(c); if(printName && !rn.equals("-")){if(!f){bb.append(',');} bb.append("\"Name\":\""); escapeJson(bb, rn); bb.append('"'); f=false;}
		if(c.queryRecord!=null){
			if(printFile && c.queryRecord.filename!=null){if(!f){bb.append(',');} bb.append("\"File\":\""); escapeJson(bb, c.queryRecord.filename); bb.append('"'); f=false;}
			if(printContig && c.queryRecord.contigName!=null){if(!f){bb.append(',');} bb.append("\"Contig\":\""); escapeJson(bb, c.queryRecord.contigName); bb.append('"'); f=false;}
			if(printStart && c.queryRecord.ssuStart>=0){if(!f){bb.append(',');} bb.append("\"Start\":").append(c.queryRecord.ssuStart); f=false;}
			if(printStrand && c.queryRecord.ssuStrand!=0){if(!f){bb.append(',');} bb.append("\"Strand\":\""); escapeJson(bb, (char)c.queryRecord.ssuStrand); bb.append('"'); f=false;}
		}
		if(printLineage){
			if(!f){bb.append(',');}
			bb.append("\"Lineage\":\""); escapeJson(bb, c.refRecord!=null && c.refRecord.lineage!=null ? c.refRecord.lineage : "-"); bb.append('"');
			f=false;
		}
		if(printSequence){if(!f){bb.append(',');} bb.append("\"Sequence\":\""); escapeJson(bb, seqString(c.refRecord)); bb.append('"');}
		bb.append('}');
	}

	private static void escapeJson(ByteBuilder bb, String s){
		for(int i=0; i<s.length(); i++){
			escapeJson(bb, s.charAt(i));
		}
	}

	private static void escapeJson(ByteBuilder bb, char c){
		switch(c){
			case '"': bb.append('\\', '"'); break;
			case '\\': bb.append('\\', '\\'); break;
			case '\n': bb.append('\\', 'n'); break;
			case '\r': bb.append('\\', 'r'); break;
			case '\t': bb.append('\\', 't'); break;
			case '\b': bb.append('\\', 'b'); break;
			case '\f': bb.append('\\', 'f'); break;
			default:
				if(c<0x20 || c>=128){
					bb.append('\\', 'u').append(HEX[(c>>>12)&15], HEX[(c>>>8)&15],
						HEX[(c>>>4)&15], HEX[c&15]);
				}else{bb.append(c);}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------    Query-Ref-ANI Format      ----------------*/
	/*--------------------------------------------------------------*/

	private void headerQueryRefAni(ByteBuilder bb){
		bb.append("Query\tRef\tANI");
		if(printWKID){bb.append("\tWKID");}
		if(printCompleteness){bb.append("\tComplt");}
		if(printMatches){bb.append("\tMatches");}
		if(printSSU){bb.append("\tSSU");}
		if(printTaxID){bb.append("\tTID");}
		bb.nl();
	}

	private void formatQueryRefAni(DDLComparison c, ByteBuilder bb){
		bb.append(qname(c));
		bb.tab();
		bb.append(rname(c));
		bb.tab();
		appendFloat(bb, displayAni(c), 4);
		if(printWKID){bb.tab(); appendMetric(bb, c.wkid, 4);}
		if(printCompleteness){bb.tab(); appendMetric(bb, c.completenessAB, 4);}
		if(printMatches){bb.tab(); bb.append(c.equal);}
		if(printSSU){bb.tab(); appendMetric(bb, c.ssuIdentity, 4);}
		if(printTaxID){bb.tab(); bb.append(c.refRecord!=null ? c.refRecord.taxID : -1);}
		bb.nl();
	}

	/*--------------------------------------------------------------*/
	/*----------------          Helpers             ----------------*/
	/*--------------------------------------------------------------*/

	private float displayAni(DDLComparison c){
		return useAlignmentANI ? c.ssuIdentity : c.ani;
	}

	/** Query name from record, or "-" if unavailable. */
	private static String qname(DDLComparison c){
		return c.queryRecord!=null && c.queryRecord.name!=null ? c.queryRecord.name : "-";
	}

	/** Ref name from record, or "-" if unavailable. */
	private static String rname(DDLComparison c){
		return c.refRecord!=null && c.refRecord.name!=null ? c.refRecord.name : "-";
	}

	private static String ssuType(DDLRecord rec){
		return rec!=null ? DDLRecord.riboName(rec.reportedRiboType()) : "-";
	}

	private static int ssuLen(DDLRecord rec){
		if(rec==null){return 0;}
		byte[] b=rec.riboBytes();
		return b!=null ? b.length : 0;
	}

	static String seqString(DDLRecord rec){
		if(rec==null){return "-";}
		byte[] b=rec.riboBytes();
		return b!=null ? new String(b) : "-";
	}

	/** Appends a float with fixed decimal places. */
	private static void appendFloat(ByteBuilder bb, float v, int decimals){
		bb.appendSlow(v, decimals);
	}

	/** Appends a metric that may be unavailable (-1). Prints "-" if unavailable. */
	private static void appendMetric(ByteBuilder bb, float v, int decimals){
		if(v<0){bb.append('-');}
		else{bb.appendSlow(v, decimals);}
	}

	/** Appends a float for JSON (no padding). */
	private static void appendJsonFloat(ByteBuilder bb, float v, int decimals){
		if(Float.isFinite(v)){bb.appendSlow(v, decimals);}
		else{bb.append("null");}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/* Format selection */
	public int format=FORMAT_TAB;

	/* Column visibility — all instance fields */
	public boolean printANI=true;
	public boolean printWKID=true;
	public boolean printCompleteness=true;
	public boolean printContainment=false;
	public boolean printMatches=true;
	public boolean printBases=true;
	public boolean printTaxID=true;
	public boolean printName=true;
	public boolean printQueryName=false;
	public boolean printCardinality=false;
	public boolean printSSU=false;
	public boolean printType=false;
	public boolean printQLen=false;
	public boolean printRLen=false;
	public boolean printFile=false;
	public boolean printContig=false;
	public boolean printStart=false;
	public boolean printStrand=false;
	public boolean printRank=false;
	public boolean printLineage=false;
	public boolean printSequence=false;
	public boolean useAlignmentANI=false;

	/* Header control */
	public boolean noHeader=false;

	/* JSON state */
	private boolean jsonFirst=true;

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	public static final int FORMAT_TAB=0;
	public static final int FORMAT_JSON=1;
	public static final int FORMAT_QUERY_REF_ANI=2;
	private static final char[] HEX="0123456789abcdef".toCharArray();
}
