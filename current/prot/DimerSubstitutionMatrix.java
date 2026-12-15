package prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;

import dna.AminoAcid;
import fileIO.ByteFile;
import parse.LineParser1;
import structures.ByteBuilder;

/** Strict reader for full400 version1 and paired reduced version2 PODSUM55 matrices in eighth-bit units.
 * The file deliberately leaves gap choice to the aligner. No production defaults
 * or residue-only matrix readers are modified by loading this separate format.
 * The reader also accepts affinity/uniformity reference matrices. Reduced files
 * map every original dimer to a class before listing the score table.
 * A worker uses the default gap cost of {@value #DEFAULT_GAP} eighth-bits
 * or the cost supplied to {@link #newWorker(int)}.
 * @author Qiqi
 */
public final class DimerSubstitutionMatrix{

	private DimerSubstitutionMatrix(int[][] ownedScores, int[] ownedMap, String method, String metric_, double lambda_){
		scores=ownedScores;map=ownedMap;alphabetSize=scores.length;linkage=method;metric=metric_;referenceLambda=lambda_;
	}

	/** Requires version/name/alphabet/units, complete unique rows/columns, symmetric integers and a total reduced map. */
	public static DimerSubstitutionMatrix read(String filename){
		require(filename!=null, "Dimer matrix path is required");
		final Path path=Paths.get(filename);
		require(Files.isRegularFile(path) && !Files.isSymbolicLink(path), "Expected regular dimer matrix file");
		final ByteFile reader=ByteFile.makeByteFile(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t');
		final ByteBuilder scratch=new ByteBuilder();
		int[][] table=null;
		int[] map=null;
		String method="full", metric="full";
		double lambda=0;
		int[] order=null;
		int rowCount=0;
		try{
			final byte[] first=reader.nextLine();
			require(first!=null, "Missing PODSUM55 header");
			final String header=new String(first, StandardCharsets.US_ASCII);
			int n=SYMBOLS;
			if(!HEADER.equals(header)){
				n=0;
				for(String candidate:new String[]{"complete", "weighted_average"}){
					for(int size:new int[]{160, 180, 200, 220, 240, 256}){
						for(String candidateMetric:new String[]{"squared", "cosine", "pearson"}){
							if(header.equals(reducedHeader(size,candidate,candidateMetric))){n=size;method=candidate;metric=candidateMetric;}
						}
					}
				}
				if(n==0 && header.startsWith("#bbgap_reference_dimer_matrix\t")){
					final String[] fields=header.split("\t",-1);
					require(fields.length==8 && fields[3].startsWith("symbols=") && fields[5].startsWith("lambda="), "Malformed reference matrix header");
					n=Integer.parseInt(fields[3].substring(8));lambda=Double.parseDouble(fields[5].substring(7));
					require(header.equals(referenceHeader(n,lambda)), "Reference matrix header must bind its exact method and lambda");
					method="affinity_uniformity";metric="reference";
				}
				require(n>0, "Expected full400, paired row-reduced, or explicit affinity/uniformity reference PODSUM55 header");
				map=new int[SYMBOLS];Arrays.fill(map, -1);
			}
			table=new int[n][n];
			final boolean[] columns=new boolean[n], rows=new boolean[n];
			int mapped=0;
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				final byte[] normalized=normalize(line, scratch);
				if(normalized.length==0){continue;}
				parser.set(normalized);
				if(normalized[0]=='#'){
					require(!parser.termStartsWith("#bbgap_", 0), "Repeated or conflicting matrix metadata");
					if(parser.termStartsWith("#map", 0)){
						require(map!=null && order==null && parser.terms()==3 && parser.termEquals("#map", 0), "Map must precede reduced matrix columns");
						final int original=symbol(parser, 1), reduced=integer(parser, 2);
						require(map[original]<0 && reduced>=0 && reduced<n, "Repeated original symbol or invalid reduced class");
						map[original]=reduced;mapped++;
					}
					continue;
				}
				if(order==null){
					require(parser.terms()==n, "Dimer matrix needs exactly its declared number of columns");
					if(map!=null){
						require(mapped==SYMBOLS, "Reduced matrix needs all400 original symbols");
						final boolean[] used=new boolean[n];
						for(int id:map){require(id>=0 && id<n, "Incomplete original-symbol map");used[id]=true;}
						for(boolean present:used){require(present, "Reduced classes must all be nonempty");}
					}
					order=new int[n];
					for(int j=0; j<n; j++){
						final int symbol=map==null ? symbol(parser, j) : classSymbol(parser, j, n);
						require(!columns[symbol], "Duplicate dimer column label");
						columns[symbol]=true;order[j]=symbol;
					}
				}else{
					require(parser.terms()==n+1, "Dimer matrix row requires label plus all declared scores");
					final int i=map==null ? symbol(parser, 0) : classSymbol(parser, 0, n);
					require(!rows[i], "Duplicate dimer row label");
					rows[i]=true;rowCount++;
					for(int j=0; j<n; j++){table[i][order[j]]=integer(parser, j+1);}
				}
			}
			require(order!=null && rowCount==n, "Incomplete dimer matrix");
			for(int i=0; i<n; i++){
				for(int j=0; j<i; j++){require(table[i][j]==table[j][i], "Dimer substitution scores must be symmetric");}
			}
		}finally{require(!reader.close(), "Failed reading dimer matrix");}
		return new DimerSubstitutionMatrix(table, map, method, metric, lambda);
	}

	/** New workers detach a private score copy and own their DP scratch. */
	public StopAnchoredAminoLinear.SymbolWorker newWorker(){return newWorker(DEFAULT_GAP);}
	public StopAnchoredAminoLinear.SymbolWorker newWorker(int gap){return new StopAnchoredAminoLinear.SymbolWorker(scores, gap);}
	/** Looks up two indices in this matrix's alphabet. For a reduced matrix, first
	 * convert original dimer codes with {@link #mappedSymbol(int)}. */
	public int score(int query, int reference){
		require(query>=0 && query<alphabetSize && reference>=0 && reference<alphabetSize, "Score indices must fit the declared alphabet");
		return scores[query][reference];
	}
	/** Map original dimers into this matrix's alphabet. Full400 maps identically. */
	public int mappedSymbol(int original){
		require(original>=0 && original<SYMBOLS, "Original dimer code must be0..399");
		return map==null ? original : map[original];
	}
	public boolean reduced(){return map!=null;}
	public boolean reference(){return metric.equals("reference");}
	/** Portable score identity. Gap and alignment/identity/span policy belong to the metric
	 * descriptor, not this matrix. Every original map entry and integer score is retained.
	 */
	public String binding(){
		String value=binding;
		if(value==null){
			final StringBuilder out=new StringBuilder("podsum1:").append(alphabetSize).append(':')
				.append(linkage).append(':').append(metric).append(':').append(Double.toHexString(referenceLambda));
			for(int i=0;i<SYMBOLS;i++){out.append(':').append(mappedSymbol(i));}
			for(int[] row:scores){for(int score:row){out.append(':').append(score);}}
			value=out.toString();binding=value;
		}
		return value;
	}
	/** Strict once-per-package decoder; never interprets a residue20 binding as PODSUM. */
	public static DimerSubstitutionMatrix parseBinding(String text){
		require(text!=null && text.startsWith("podsum1:"),"Expected versioned PODSUM matrix binding");
		final String[] fields=text.split(":",-1);
		require(fields.length>=5,"Incomplete PODSUM matrix descriptor");
		final int n=Integer.parseInt(fields[1]);
		require(n==400 || supportedRowReductionSize(n),"PODSUM binding requires160,180,200,220,240,256 or400 symbols");
		require(fields.length==5+SYMBOLS+n*n,"PODSUM binding must contain every map entry and score");
		final String method=fields[2],metric=fields[3];
		final double lambda=Double.parseDouble(fields[4]);
		require(Double.isFinite(lambda) && lambda>=0,"Reference strength must be finite and nonnegative");
		if(n==400){require(method.equals("full") && metric.equals("full") && lambda==0,"Full400 cannot carry a reduction recipe");}
		else if(metric.equals("reference")){
			require((n==200 || n==256) && method.equals("affinity_uniformity"),
				"Reference binding requires its actual partition method and200/256 symbols");
		}
		else{
			require((method.equals("complete") || method.equals("weighted_average")) &&
				(metric.equals("squared") || metric.equals("cosine") || metric.equals("pearson")) && lambda==0,
				"Unknown row-reduction recipe or unexpected reference strength");
		}
		final int[] map=n==400 ? null : new int[SYMBOLS];
		final boolean[] used=new boolean[n];
		int at=5;
		for(int i=0;i<SYMBOLS;i++){
			final int value=Integer.parseInt(fields[at++]);
			require(value>=0 && value<n && (n!=400 || value==i),"Invalid or nonidentity full400 map");
			used[value]=true;if(map!=null){map[i]=value;}
		}
		for(boolean present:used){require(present,"Every declared reduced class must be represented");}
		final int[][] scores=new int[n][n];
		for(int i=0;i<n;i++){for(int j=0;j<n;j++){scores[i][j]=Integer.parseInt(fields[at++]);}}
		for(int i=0;i<n;i++){for(int j=0;j<i;j++){require(scores[i][j]==scores[j][i],"PODSUM scores must be symmetric");}}
		assert(at==fields.length) : "Complete map/table binding must leave no unconsumed package fields";
		return new DimerSubstitutionMatrix(scores,map,method,metric,lambda);
	}
	public boolean same(DimerSubstitutionMatrix other){return other!=null && binding().equals(other.binding());}
	/** Row-reduced alphabets share this size contract across CLI, file headers and package bindings. */
	public static boolean supportedRowReductionSize(final int size){
		return size==160 || size==180 || size==200 || size==220 || size==240 || size==256;
	}
	public static String reducedHeader(int size, String method, String metric){
		require(supportedRowReductionSize(size) && ("complete".equals(method) || "weighted_average".equals(method)), "Unknown reduced alphabet");
		require("squared".equals(metric) || "cosine".equals(metric) || "pearson".equals(metric), "Unknown paired row metric");
		return "#bbgap_reduced_dimer_matrix\t2\tname=PODSUM55\tsymbols="+size+"\tmetric="+metric+"\tcoordinates=paired_focal\tlinkage="+method+"\tunits=eighth_bit\tgap=deferred";
	}
	public static String referenceHeader(int size, double lambda){
		require((size==200 || size==256) && Double.isFinite(lambda) && lambda>=0, "Reference needs200/256 classes and explicit finite nonnegative lambda");
		return "#bbgap_reference_dimer_matrix\t1\tname=PODSUM55\tsymbols="+size
			+"\tpartition=normalized_odds_uniformity\tlambda="+Double.toString(lambda)+"\tunits=eighth_bit\tgap=deferred";
	}

	public static String classLabel(int id){
		require(id>=0 && id<256, "Reduced class label must be0..255");
		return "C"+(id<100 ? "0" : "")+(id<10 ? "0" : "")+id;
	}
	private static int classSymbol(LineParser1 parser, int term, int size){
		require(parser.setBounds(term)==4 && parser.parseByteFromCurrentField(0)=='C', "Expected C000-style class label");
		int id=0;
		for(int k=1; k<4; k++){
			final int digit=parser.parseByteFromCurrentField(k)-'0';
			require(digit>=0 && digit<=9, "Invalid class label");id=id*10+digit;
		}
		require(id<size, "Class label exceeds declared alphabet");return id;
	}
	public static String label(int symbol){
		require(symbol>=0 && symbol<SYMBOLS, "Dimer dictionary index must be0..399");
		return new String(new char[]{(char)AminoAcid.numberToAcid[symbol/20], (char)AminoAcid.numberToAcid[symbol%20]});
	}

	/** Same whitespace normalization idiom as ProteinSubstitutionMatrixIO, with reusable scratch. */
	private static byte[] normalize(byte[] line, ByteBuilder scratch){
		scratch.clear();
		boolean separator=false;
		for(byte b:line){
			if(b==' ' || b=='\t' || b=='\r' || b=='\f' || b==11){separator=scratch.length()>0;}
			else{
				if(separator){scratch.tab();}
				scratch.append(b);separator=false;
			}
		}
		return scratch.toBytes();
	}

	/** Resolve labels using the same encoded order as the counter, never row position. */
	private static int symbol(LineParser1 parser, int term){
		require(parser.setBounds(term)==2, "Dimer labels must contain two uppercase standard residues");
		final int a=parser.parseByteFromCurrentField(0), b=parser.parseByteFromCurrentField(1);
		require(a>='A' && a<='Z' && b>='A' && b<='Z', "Noncanonical dimer label");
		final int x=AminoAcid.acidToNumber[a], y=AminoAcid.acidToNumber[b];
		require(x>=0 && x<20 && y>=0 && y<20, "Ambiguity is not a dimer matrix row");
		return 20*x+y;
	}

	/** Checked signed decimal parsing, following ProteinSubstitutionMatrixIO's overflow guard. */
	private static int integer(LineParser1 parser, int term){
		parser.setBounds(term);
		final byte[] line=parser.line();
		int at=parser.a();
		final int end=parser.b();
		require(at<end, "Empty dimer score");
		final boolean negative=line[at]=='-';
		if(negative || line[at]=='+'){at++;}
		require(at<end, "Dimer score needs decimal digits");
		final long limit=negative ? 2147483648L : Integer.MAX_VALUE;
		long value=0;
		for(; at<end; at++){
			final int digit=line[at]-'0';
			require(digit>=0 && digit<=9 && value<=(limit-digit)/10, "Invalid or overflowing dimer score");
			value=value*10+digit;
		}
		return (int)(negative ? -value : value);
	}

	private static void require(boolean ok, String why){if(!ok){throw new IllegalArgumentException(why);}}
	public static final int SYMBOLS=400;
	/** Untuned linear cost in eighth-bit units; a worker records the actual supplied value. */
	public static final int DEFAULT_GAP=32;
	public static final String HEADER="#bbgap_dimer_matrix\t1\tname=PODSUM55\tsymbols=400\tunits=eighth_bit\tgap=deferred";
	public final int alphabetSize;
	public final String linkage, metric;
	/** Active only for reference() matrices; row/full matrices have no compensation setting. */
	public final double referenceLambda;
	private final int[][] scores;
	private final int[] map;
	private volatile String binding;
}
