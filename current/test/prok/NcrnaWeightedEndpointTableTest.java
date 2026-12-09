package test.prok;

import java.nio.charset.StandardCharsets;
import java.io.File;

import prok.NcrnaSignedEndpointErrors;
import prok.NcrnaSignedEndpointErrors.Distribution;
import prok.NcrnaPositionalLeaveOneOut;
import prok.NcrnaEnrichmentEncoding;
import prok.NcrnaWeightedEndpointTable;
import prok.RrnaPositionalKmerTable;
import prok.RrnaPositionalKmerTable.Table;
import prok.NcrnaTextIO.Input;
import structures.ByteBuilder;
import structures.UnsignedFloat;

/** Independent per-offset count oracle for signed, nonuniform backgrounds.
 * A repeated word occurs at offsets with different valid denominators; one
 * locus also has unavailable offsets. No fitted network or biological input.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaWeightedEndpointTableTest{

	public static void runFixtures(){
		final byte[][] sequences={
			bases("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
			bases("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
			bases("AAAAAAAANAAAAAACGTACGTACGTACGTACGTAAAAAAA"),
			bases("AAAAAAAAAAAAAA")};
		for(final String end:new String[]{"5prime", "3prime"}){
			check(sequences, end, 5);
			check(sequences, end, 9);
		}
	}

	/** Real omitted-locus counts precede quantization; disk values match cached serving. */
	public static void runCompactFixtures(final File root){
		final byte[][] sequences={bases("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
			bases("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"),
			bases("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"),
			bases("TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT")};
		final NcrnaEnrichmentEncoding encoding=new NcrnaEnrichmentEncoding(12, UnsignedFloat.forBits(12).encode(1));
		for(int k=7; k<=9; k++){
			final Distribution distribution=new Distribution(ERROR_OFFSETS, ERROR_COUNTS);
			final NcrnaSignedEndpointErrors errors=new NcrnaSignedEndpointErrors("fixture", distribution, distribution);
			final Table geometry=new Table("fixture", "5prime", k, 0, .5, 3);
			final NcrnaWeightedEndpointTable table=new NcrnaWeightedEndpointTable(geometry, errors);
			for(final byte[] sequence:sequences){
				geometry.add(sequence, ENDPOINT);
				table.add(sequence, ENDPOINT);
			}
			geometry.finish();
			table.finish();
			if(k==7){checkSignedA48(root, table);}
			table.encodeEnrichment();
			final NcrnaWeightedEndpointTable.View excluded=table.leaveOneOut();
			final NcrnaPositionalLeaveOneOut windows=new NcrnaPositionalLeaveOneOut(geometry, table);
			for(int omitted=0; omitted<sequences.length; omitted++){
				excluded.set(sequences[omitted], ENDPOINT);
				windows.set(sequences[omitted], ENDPOINT);
				final float[] output=new float[7];
				require(windows.scoreWindow(ENDPOINT, output, 0), "Literal complete toy loci must remain available after LOO quantization");
				for(int site=0; site<7; site++){
					final int word=RrnaPositionalKmerTable.encode(sequences[omitted], ENDPOINT+site-3, k);
					final float expected=encoding.score((float)literal(sequences, omitted, word, k));
					require(Float.floatToIntBits(expected)==Float.floatToIntBits(output[site])
						&& Float.floatToIntBits(expected)==Float.floatToIntBits(excluded.neuralScoreKey(word)),
						"Quantized LOO must equal independent omitted-locus recount THEN encoding, not a subtraction from quantized scores");
				}
			}
			final String path=new File(root, "compact.k"+k+".weighted.tsv.gz").getPath();
			table.writeScores(path);
			final NcrnaWeightedEndpointTable loaded=NcrnaWeightedEndpointTable.loadScores(path, "fixture");
			require(loaded.geometry.k==k && loaded.geometry.offset==0 && loaded.geometry.radius==3,
				"Compact metadata must preserve the actual word geometry rather than imply K9");
			for(int word=0; word<geometry.space; word++){
				final float expected=encoding.score((float)literal(sequences, -1, word, k));
				require(Float.floatToIntBits(expected)==Float.floatToIntBits((float)table.scoreKey(word))
					&& Float.floatToIntBits(expected)==Float.floatToIntBits((float)loaded.scoreKey(word)),
					"Every dense packed key must round-trip to the same independently counted and quantized neural float");
			}
			final float[] before=new float[7], after=new float[7];
			require(table.scoreWindow(sequences[0], ENDPOINT, before, 0) && loaded.scoreWindow(sequences[0], ENDPOINT, after, 0)
				&& java.util.Arrays.equals(before, after), "Loaded and training-evaluation tables must supply identical available feature slices");
			final String twice=new File(root, "compact.k"+k+".resaved.tsv.gz").getPath();
			loaded.writeScores(twice);
			final NcrnaWeightedEndpointTable reloaded=NcrnaWeightedEndpointTable.loadScores(twice, "fixture");
			for(int word=0; word<geometry.space; word++){
				require(loaded.scoreKey(word)==reloaded.scoreKey(word), "Resaving cached decoded scores must be idempotent across the complete dense key space");
			}
			if(k==7){
				final ByteBuilder text=new ByteBuilder();
				try(Input input=new Input(path)){
					for(byte[] row=input.reader.nextLine(); row!=null; row=input.reader.nextLine()){text.append(row).nl();}
				}
				final String valid=text.toString();
				final int data=valid.indexOf("dense_packed_keys\n")+"dense_packed_keys\n".length();
				require(data>"dense_packed_keys\n".length(), "The test must mutate actual packed data after complete metadata");
				rejectCompact(root, "precision", valid.replace("enrichment_a48\t12\t32\t", "enrichment_a48\t18\t32\t"));
				rejectCompact(root, "bias", valid.replace("enrichment_a48\t12\t32\t", "enrichment_a48\t12\t33\t"));
				rejectCompact(root, "symbol", valid.substring(0, data)+"!"+valid.substring(data+1));
				rejectCompact(root, "noncanonical", valid.substring(0, data)+"10"+valid.substring(data+2));
				rejectCompact(root, "odd", valid.substring(0, valid.length()-2)+"\n");
				rejectCompact(root, "missing", valid.substring(0, valid.lastIndexOf('\n', valid.length()-2)+1));
				rejectCompact(root, "extra", valid+"00\n");
			}
		}
	}

	private static void checkSignedA48(final File root, final NcrnaWeightedEndpointTable table){
		final String decimalPath=new File(root, "signed.decimal.tsv").getPath();
		table.writeScores(decimalPath);
		final String decimal=readText(decimalPath);
		final int[] specialBits={0, 0x80000000, 1, 0x800000ff, 0x3f8000ff, 0xbf8000ff, 0x3f802000, 0xbf802000};
		final String decimalHeader="\nkmer\tlog_score\n";
		final int headerStart=decimal.indexOf(decimalHeader);
		require(headerStart>=0, "The test must modify scores after intact signed-bin rows");
		final int firstRow=headerStart+decimalHeader.length();
		final StringBuilder special=new StringBuilder(decimal.substring(0, firstRow));
		int position=firstRow;
		for(final int bits:specialBits){
			final int tab=decimal.indexOf('\t', position);
			special.append(decimal, position, tab+1).append(Float.intBitsToFloat(bits)).append('\n');
			position=decimal.indexOf('\n', tab+1)+1;
		}
		special.append(decimal, position, decimal.length());
		final String specialPath=new File(root, "signed.special.tsv").getPath();
		NcrnaLearningPopulationTest.write(specialPath, special.toString());
		final NcrnaWeightedEndpointTable original=NcrnaWeightedEndpointTable.loadDecimalScores(specialPath, "fixture");
		for(int word=0; word<specialBits.length; word++){
			require(Float.floatToRawIntBits((float)original.scoreKey(word))==specialBits[word],
				"The decimal fixture must retain signed zero and subnormal inputs");
		}

		for(final int precision:new int[]{32, 24, 18}){
			final String path=new File(root, "signed.a48_"+precision+".tsv").getPath();
			original.writeScores(path, precision);
			final NcrnaWeightedEndpointTable loaded=NcrnaWeightedEndpointTable.loadLogScores(path, "fixture");
			for(int word=0; word<original.geometry.space; word++){
				final int before=Float.floatToRawIntBits((float)original.scoreKey(word));
				final int after=Float.floatToRawIntBits((float)loaded.scoreKey(word));
				int expected=before;
				if(precision<32){
					final int unit=1<<(32-precision);
					expected=before&-unit;
					if((before&(unit-1))>=unit/2 && (before&0x7fffffff)<0x7f800000-unit){expected+=unit;}
				}
				require(expected==after, "A48 signed scores must round to the selected width");
			}
			final String text=readText(path);
			final String header="kmer\tlog_score_a48_"+precision+"\n";
			final int row=text.indexOf(header)+header.length();
			final int tab=text.indexOf('\t', row), next=text.indexOf('\n', tab);
			final String key=text.substring(row, tab);
			final String prefix=text.substring(0, tab+1);
			final String suffix=text.substring(next);
			final String nonfinite=new ByteBuilder().appendA48(0x7f800000>>>(32-precision)).toString();
			final String overlong="0000000".substring(0, (precision+5)/6+1);
			rejectCompact(root, "signed"+precision+".empty", prefix+suffix);
			rejectCompact(root, "signed"+precision+".alphabet", prefix+"!"+suffix);
			rejectCompact(root, "signed"+precision+".width", prefix+overlong+suffix);
			rejectCompact(root, "signed"+precision+".nonfinite", prefix+nonfinite+suffix);
			rejectCompact(root, "signed"+precision+".precision", text.replace(header, "kmer\tlog_score_a48_30\n"));
			rejectCompact(root, "signed"+precision+".missing", text.substring(0, row)+text.substring(next+1));
			rejectCompact(root, "signed"+precision+".duplicate", text+key+"\t0\n");
			final int bins=text.indexOf("\n#offset_bp\t");
			final int firstBin=text.indexOf('\n', bins+1)+1;
			final int count=text.indexOf('\t', firstBin);
			final int weight=text.indexOf('\t', count+1)+1;
			final int weightEnd=text.indexOf('\t', weight);
			rejectCompact(root, "signed"+precision+".metadata", text.substring(0, weight)+"-1"+text.substring(weightEnd));
			if(precision==32){
				rejectCompact(root, "signed32.overflow", prefix+"400000"+suffix);
			}
			if(precision==24 || precision==32){checkImplicitA48(root, original, loaded, precision);}
		}
	}

	private static void checkImplicitA48(final File root, final NcrnaWeightedEndpointTable original,
			final NcrnaWeightedEndpointTable keyed, final int bits){
		final int keys=keyed.geometry.space;
		final int digits=(bits+5)/6;
		for(final boolean fixed:new boolean[]{false, true}){
			final String name="implicit."+bits+(fixed ? ".fixed" : ".lines");
			final String path=new File(root, name+".tsv").getPath();
			original.writeImplicitA48Scores(path, bits, fixed);
			checkImplicitValues(keyed, NcrnaWeightedEndpointTable.loadLogScores(path, "fixture"));
			boolean rejected=false;
			try{NcrnaWeightedEndpointTable.loadDecimalScores(path, "fixture");}
			catch(IllegalArgumentException expected){rejected=true;}
			require(rejected, "The decimal-only reader must reject implicit A48 input");
			if(!fixed){continue;}
			final String text=readText(path);
			final String framing="\tframing=fixed\n";
			final int end=text.indexOf(framing);
			require(end>=0, "The fixture needs an explicit fixed framing descriptor");
			final int start=end+framing.length();
			final String head=text.substring(0, start);
			final String body=text.substring(start, text.length()-1);
			require(body.length()==keys*digits, "Each fixed-width score must have its declared storage width");
			final String wrapped=new File(root, name+".wrapped.tsv").getPath();
			NcrnaLearningPopulationTest.write(wrapped, head+body.substring(0, digits)+"\n"+body.substring(digits));
			checkImplicitValues(keyed, NcrnaWeightedEndpointTable.loadLogScores(wrapped, "fixture"));
			final String inf=new ByteBuilder().appendA48(0x7f800000>>>(32-bits)).toString();
			rejectCompact(root, name+".nonfinite", head+inf+body.substring(digits));
			rejectCompact(root, name+".partial", head+body.substring(0, body.length()-1));
			rejectCompact(root, name+".short", head+body.substring(digits));
			rejectCompact(root, name+".extra", head+body+body.substring(0, digits));
			rejectCompact(root, name+".count", head.replace("\tcount="+keys+"\t", "\tcount="+(keys-1)+"\t")+body);
			rejectCompact(root, name+".geometry", head.replace("\tk="+keyed.geometry.k+"\t", "\tk=9\t")+body);
			rejectCompact(root, name+".width", head.replace("\tbits="+bits+"\t", "\tbits=18\t")+body);
			rejectCompact(root, name+".framing", head.replace(framing, "\tframing=unknown\n")+body);
		}
	}

	private static void checkImplicitValues(final NcrnaWeightedEndpointTable keyed,
			final NcrnaWeightedEndpointTable implicit){
		for(int key=0; key<keyed.geometry.space; key++){
			require(Double.doubleToRawLongBits(keyed.scoreKey(key))==Double.doubleToRawLongBits(implicit.scoreKey(key)),
				"Implicit scores must match keyed scores at every packed index");
		}
	}

	private static String readText(final String path){
		final ByteBuilder text=new ByteBuilder();
		try(Input input=new Input(path)){
			for(byte[] row=input.reader.nextLine(); row!=null; row=input.reader.nextLine()){
				text.append(row).nl();
			}
		}
		return text.toString();
	}

	private static void rejectCompact(final File root, final String name, final String text){
		final String path=new File(root, "compact.invalid."+name+".tsv").getPath();
		NcrnaLearningPopulationTest.write(path, text);
		try{NcrnaWeightedEndpointTable.loadScores(path, "fixture");}
		catch(IllegalArgumentException expected){return;}
		throw new AssertionError("Malformed compact "+name+" input must fail before inference");
	}

	private static void check(final byte[][] sequences, final String end, final int k){
		final Distribution distribution=new Distribution(ERROR_OFFSETS, ERROR_COUNTS);
		final NcrnaSignedEndpointErrors errors=new NcrnaSignedEndpointErrors("fixture", distribution, distribution);
		final Table geometry=new Table("fixture", end, k, 0, .5, 3);
		final NcrnaWeightedEndpointTable table=new NcrnaWeightedEndpointTable(geometry, errors);
		for(final byte[] sequence:sequences){
			geometry.add(sequence, ENDPOINT);
			table.add(sequence, ENDPOINT);
		}
		geometry.finish();
		table.finish();
		final NcrnaWeightedEndpointTable.CountData raw=table.countData();
		final long[] total=table.totalOccurrences();
		final double[] expectedRaw=new double[4];
		final NcrnaWeightedEndpointTable.View view=table.leaveOneOut();
		final NcrnaPositionalLeaveOneOut windows=new NcrnaPositionalLeaveOneOut(geometry, table);
		for(int omitted=-1; omitted<sequences.length; omitted++){
			if(omitted>=0){
				view.set(sequences[omitted], ENDPOINT);
				windows.set(sequences[omitted], ENDPOINT);
			}
			final int limit=k==5 ? geometry.space : 5;
			for(int index=0; index<limit; index++){
				final int word=k==5 ? index : index==0 ? 0 : index==1 ? geometry.space/3
					: index==2 ? geometry.space-1 : index==3 ? 12345 : 54321;
				final double expected=literal(sequences, omitted, word, k);
				if(omitted<0){
					literal(sequences, omitted, word, k, expectedRaw);
					require(raw.anchor[word]==(long)expectedRaw[0]
						&& Double.doubleToLongBits(raw.background[word])==Double.doubleToLongBits(expectedRaw[1])
						&& Double.doubleToLongBits(raw.backgroundPrior)==Double.doubleToLongBits(expectedRaw[2])
						&& total[word]==(long)expectedRaw[3],
						"Exported compact-count quantities must match independent per-offset sequence counting and denominator normalization");
				}
				final double actual=omitted<0 ? table.scoreKey(word) : view.scoreKey(word);
				require(Double.doubleToLongBits(actual)==Double.doubleToLongBits(expected),
					"Weighted full/LOO scores must exactly match independently counted per-offset frequencies: "+omitted+" key="+word);
			}
			checkWindows(sequences, omitted, k, table, omitted<0 ? null : windows);
		}
		// A failed binding must not leave the preceding locus usable.
		try{view.set(null, ENDPOINT);}
		catch(IllegalArgumentException expected){/* The next lookup must fail. */}
		boolean rejected=false;
		try{view.scoreKey(0);}
		catch(IllegalArgumentException expected){rejected=true;}
		require(rejected, "Weighted LOO must invalidate a preceding locus before a failed bind");
	}

	/** Both cached and distant paths use the independently counted weighted view. */
	private static void checkWindows(final byte[][] sequences, final int omitted, final int k,
			final NcrnaWeightedEndpointTable table, final NcrnaPositionalLeaveOneOut view){
		final byte[] bases=sequences[Math.max(0, omitted)];
		final float[] output=new float[7];
		final float[] expected=new float[7];
		for(final int delta:new int[]{-17, -4, 0, 4, 17}){
			boolean complete=true;
			for(int site=0; site<output.length; site++){
				final int position=ENDPOINT+delta+site-3;
				final int word=position<0 || position+k>bases.length ? -1 : RrnaPositionalKmerTable.encode(bases, position, k);
				if(word<0){complete=false;}
				else{expected[site]=(float)literal(sequences, omitted, word, k);}
			}
			final boolean available=view==null ? table.scoreWindow(bases, ENDPOINT+delta, output, 0)
				: view.scoreDistantWindow(ENDPOINT+delta, output, 0);
			require(available==complete, "Explicit weighted window availability must match literal clipped/ambiguous word positions");
			if(available){
				for(int site=0; site<output.length; site++){
					require(Float.floatToIntBits(output[site])==Float.floatToIntBits(expected[site]),
						"Every available weighted word must match the independent full/omitted-locus count oracle");
				}
			}
		}
	}

	/** Literal scan recomputes each queried word's counts without using table rows. */
	private static double literal(final byte[][] sequences, final int omitted, final int word, final int k){
		return literal(sequences, omitted, word, k, null);
	}

	private static double literal(final byte[][] sequences, final int omitted, final int word, final int k,
			final double[] raw){
		final long[] valid=new long[4], counts=new long[4];
		for(int locus=0; locus<sequences.length; locus++){
			if(locus==omitted){continue;}
			final byte[] bases=sequences[locus];
			for(int bin=0; bin<ERROR_OFFSETS.length; bin++){
				final int position=ENDPOINT+ERROR_OFFSETS[bin];
				if(position<0 || position+k>bases.length){continue;}
				final int observed=RrnaPositionalKmerTable.encode(bases, position, k);
				if(observed<0){continue;}
				valid[bin]++;
				if(observed==word){counts[bin]++;}
			}
		}
		final double prior=.5*(1<<(2*k));
		final double anchor=(counts[1]+.5)/(valid[1]+prior);
		double background=0, observed=0, backgroundPrior=0;
		for(int bin=0; bin<ERROR_OFFSETS.length; bin++){
			if(bin==1){continue;}
			background+=(ERROR_COUNTS[bin]/6.0)*((counts[bin]+.5)/(valid[bin]+prior));
			if(raw!=null){
				observed+=(ERROR_COUNTS[bin]/6.0)*(counts[bin]/(valid[bin]+prior));
				backgroundPrior+=(ERROR_COUNTS[bin]/6.0)*(.5/(valid[bin]+prior));
			}
		}
		if(raw!=null){
			raw[0]=counts[1];
			raw[1]=observed*(valid[1]+prior);
			raw[2]=backgroundPrior*(valid[1]+prior);
			if(raw.length>3){raw[3]=counts[0]+counts[1]+counts[2]+counts[3];}
		}
		return Math.log(anchor/background);
	}

	private static byte[] bases(final String text){return text.getBytes(StandardCharsets.US_ASCII);}
	private static void require(final boolean valid, final String why){
		if(!valid){throw new AssertionError(why);}
	}
	private static final int ENDPOINT=10;
	private static final int[] ERROR_OFFSETS={-7, 0, 2, 8};
	private static final long[] ERROR_COUNTS={2, 4, 1, 3};
}
