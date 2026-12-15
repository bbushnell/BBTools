package prot;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;

import ddl.DDLRegisterCodec;
import dna.Data;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import shared.Shared;
import structures.ByteBuilder;

/** Row-oriented portable A48 carrier for direct fixed-length family references.
 * The five legacy header lines are retained verbatim after the magic line, so
 * header/schema validation stays in FamilyReferenceCodec. Each physical family
 * has one row. Live rows encode gates and scalar bounds as raw floating-point bits.
 * Empty rows use literal {@code NA} for the payload.
 * @author Yelan
 */
public final class FamilyReferenceA48{

	private FamilyReferenceA48(){}

	/** Converts one legacy metric-bound reference table to portable A48 and verifies exact retained fields. */
	public static void main(String[] args)throws Exception{
		String in=null, out=null;
		int maxFamilies=-1, threads=32;
		long maxBytes=Long.MAX_VALUE, expectedBytes=-1;
		for(String arg:args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected flag=value argument: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(), value=arg.substring(equals+1);
			if("in".equals(key)){in=value;}
			else if("out".equals(key)){out=value;}
			else if("maxfamilies".equals(key)){maxFamilies=Integer.parseInt(value);}
			else if("threads".equals(key) || "t".equals(key)){threads=Integer.parseInt(value);}
			else if("maxbytes".equals(key)){maxBytes=Long.parseLong(value);}
			else if("expectedbytes".equals(key)){expectedBytes=Long.parseLong(value);}
			else{throw new IllegalArgumentException("Unknown flag: "+key);}
		}
		require(in!=null && out!=null && maxFamilies>=0 && threads>0,
			"Require in=, out=, maxfamilies= and positive threads");
		final Path source=Paths.get(in), dest=Paths.get(out);
		if(expectedBytes>=0){
			require(Files.size(source)==expectedBytes, "Unexpected input size for "+in);
		}
		requireExternalBgzip9(threads);
		final FamilyReferenceLoader.Loaded original=FamilyReferenceLoader.loadMetricBound(in, threads, maxFamilies);
		final long raw=write(dest, original.header, original.all, maxBytes);
		final FamilyReferenceLoader.Loaded reloaded=FamilyReferenceLoader.loadMetricBound(out, threads, maxFamilies);
		final Counts counts=compare(original, reloaded);
		require(counts.errors()==0, "Portable reload changed "+counts.errors()+" retained fields");
		require(ReadWrite.isBGZip(out), "Portable output is not BGZF: "+out);
		System.out.println("input_bytes\ta48_raw_bytes\ta48_bgzf9_bytes\ttotal_families"+
			"\tlive_families\tempty_families\tmembers\tresidues\tvalid_words\tblocks\tbgzip\terrors"+
			"\tscalar_bound_changes\tmax_scalar_abs_diff");
		System.out.println((expectedBytes>=0 ? expectedBytes : Files.size(source))+"\t"+raw+"\t"+
			Files.size(dest)+"\t"+original.header.totalFamilies+"\t"+original.header.liveFamilies+
			"\t"+original.header.emptyFamilies+"\t"+original.members+"\t"+original.residues+
			"\t"+original.validWords+"\t"+original.blocks+"\ttrue\t"+counts.errors()+
			"\t"+counts.scalarBounds+"\t"+counts.maxScalarDiff);
	}

	public static boolean recognizes(final byte[] firstLine){
		return Arrays.equals(firstLine, MAGIC_BYTES);
	}

	static boolean recognizes(final String path){
		final ByteFile input=ByteFile.makeByteFile1(path, false);
		try{return recognizes(input.nextLine());}
		finally{if(input.close()){throw new IllegalStateException("Portable reference probe failed: "+path);}}
	}

	static FamilyReferenceLoader.Loaded load(final String path, final int maxFamilies,
			final boolean metricAware, final boolean structural){
		final ByteFile input=ByteFile.makeByteFile1(path, false);
		final LineParser1 lp=new LineParser1('\t');
		try{
			require(recognizes(input.nextLine()), "Unsupported portable reference magic");
			final byte[][] headerLines=new byte[FamilyReferenceCodec.LINES_PER_FAMILY][];
			for(int i=0; i<headerLines.length; i++){
				headerLines[i]=input.nextLine();
				require(headerLines[i]!=null, "Portable reference header is incomplete");
			}
			final FamilyReferenceCodec.Header header=metricAware ?
				FamilyReferenceCodec.parseMetricBoundHeader(headerLines, 0, lp) :
				FamilyReferenceCodec.parseHeader(headerLines, 0, lp);
			if(structural!=FamilyReferenceCodec.structuralSchema(header.schema)){
				throw new IllegalArgumentException("Saved structural profiles require the explicit fixed-policy loader");
			}
			require(header.totalFamilies<=maxFamilies,
				"Reference census exceeds maxFamilies="+maxFamilies);
			require(Arrays.equals(input.nextLine(), COLUMNS_BYTES),
				"Portable reference columns changed");
			final FamilyReference[] records=new FamilyReference[header.totalFamilies];
			int rows=0;
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				require(rows<records.length, "Portable reference data exceeds header census");
				records[rows]=parse(line, rows++, lp, header);
			}
			require(rows==records.length, "Portable reference table is incomplete");
			final int blocks=(records.length+FamilyReferenceLoader.FAMILIES_PER_BLOCK-1)/
				FamilyReferenceLoader.FAMILIES_PER_BLOCK;
			return FamilyReferenceLoader.fromDecodedWire(header, records, blocks, metricAware, structural);
		}finally{
			if(input.close()){throw new IllegalStateException("Portable reference read failed: "+path);}
		}
	}

	/** Writes a complete physical roster with the supplied header and no sidecar state.
	 * Returns the uncompressed byte count.
	 */
	public static long write(final Path out, final FamilyReferenceCodec.Header header,
			final FamilyReference[] records, final long maxBytes){
		require(out!=null && !Files.exists(out, LinkOption.NOFOLLOW_LINKS), "Portable reference output must be fresh");
		require(maxBytes>0, "Portable reference output exceeds maxoutputbytes before the header");
		final ByteStreamWriter writer=new ByteStreamWriter(out.toString(), false, false, false);
		final ByteBuilder buffer=new ByteBuilder(4096);
		long bytes=0;
		writer.start();
		try{
			buffer.append(MAGIC).nl();
			FamilyReferenceCodec.appendHeader(header, buffer);
			buffer.append(COLUMNS).nl();
			bytes=buffer.length();
			require(bytes<=maxBytes, "Portable reference output exceeds maxoutputbytes in the header");
			writer.print(buffer);
			require(records!=null && records.length==header.totalFamilies,
				"Portable reference writer requires the complete physical roster");
			for(FamilyReference family:records){
				append(family, header, buffer.clear());
				bytes=Math.addExact(bytes, buffer.length());
				require(bytes<=maxBytes, "Portable reference output exceeds maxoutputbytes in the rows");
				writer.print(buffer);
			}
		}finally{require(!writer.poisonAndWait(), "Portable reference writer failed");}
		return bytes;
	}

	private static FamilyReference parse(final byte[] line, final int ordinal,
			final LineParser1 lp, final FamilyReferenceCodec.Header header){
		lp.set(line);
		require(lp.terms()==COLUMNS_COUNT, "Portable reference row has the wrong field count");
		final int rank=(int)a48(lp, RANK, 31);
		final String id=lp.parseString(FAMILY);
		final long members=a48(lp, MEMBERS, 63), residues=a48(lp, RESIDUES, 63),
			validWords=a48(lp, VALID_WORDS, 63);
		if(members==0){
			for(int i=COSINE_LOWER; i<COLUMNS_COUNT; i++){
				require(lp.termEquals("NA", i), "Empty portable family requires literal NA payload fields");
			}
			require(residues==0 && validWords==0, "Empty family must have zero residue/word counts");
			return FamilyReference.empty(id, rank);
		}
		final float cosineLower=f32(lp, COSINE_LOWER), identityLower=f32(lp, IDENTITY_LOWER),
			blosumLower=f32(lp, BLOSUM_LOWER), cosineAccept=f32(lp, COSINE_ACCEPT),
			identityUpper=f32(lp, IDENTITY_UPPER), blosumFinal=f32(lp, BLOSUM_FINAL);
		final FamilyReference.CosineCalibration cosine=cosine(lp.parseString(COSINE_STATE));
		final FamilyReference.AlignmentCalibration alignment=alignment(lp.parseString(ALIGNMENT_STATE));
		final int scalarMask=(int)a48(lp, SCALAR_MASK, 5);
		final double[] scalarBounds=new double[10];
		for(int i=0; i<scalarBounds.length; i++){
			scalarBounds[i]=f64(lp, SCALAR0+i);
			require(Double.isFinite(scalarBounds[i]), "Portable scalar bounds must be finite");
		}
		lp.setBounds(CONSENSUS);
		final byte[] raw=Arrays.copyOfRange(lp.line(), lp.a(), lp.b());
		final char[] ddl=ddl(lp, DDL, header.width);
		final float[] spectrum=spectrum(lp, SPECTRUM, header.spectrumWidth);
		final boolean explicitAlignment=FamilyReferenceCodec.alignmentStateSchema(header.schema);
		final boolean explicitCosine=FamilyReferenceCodec.cosineStateSchema(header.schema);
		try{
			if(explicitCosine){
				return new FamilyReference(id, rank, members, residues, validWords,
					new ProteinSequence(id, raw), ddl, spectrum, cosineLower, identityLower,
					blosumLower, cosineAccept, identityUpper, blosumFinal, raw, scalarMask,
					scalarBounds, alignment, cosine);
			}
			if(explicitAlignment){
				require(cosine==FamilyReference.CosineCalibration.ENABLED,
					"Implicit-cosine schemas require available cosine gates");
				return new FamilyReference(id, rank, members, residues, validWords,
					new ProteinSequence(id, raw), ddl, spectrum, cosineLower, identityLower,
					blosumLower, cosineAccept, identityUpper, blosumFinal, raw, scalarMask,
					scalarBounds, alignment);
			}
			require(alignment==FamilyReference.AlignmentCalibration.ENABLED &&
					cosine==FamilyReference.CosineCalibration.ENABLED,
				"Implicit-state schemas require available gates");
			return new FamilyReference(id, rank, members, residues, validWords,
				new ProteinSequence(id, raw), ddl, spectrum, cosineLower, identityLower,
				blosumLower, cosineAccept, identityUpper, blosumFinal, raw, scalarMask,
				scalarBounds);
		}catch(IllegalArgumentException problem){
			throw new IllegalArgumentException("Invalid portable family at ordinal "+ordinal+
				": "+problem.getMessage(), problem);
		}
	}

	private static ByteBuilder append(final FamilyReference f,
			final FamilyReferenceCodec.Header header, final ByteBuilder out){
		require(f!=null && header!=null && out!=null, "Missing portable family/header/output");
		FamilyReferenceCodec.validateGates(f, header);
		out.appendA48(f.rank).tab().append(f.id).tab().appendA48(f.members).tab()
			.appendA48(f.residues).tab().appendA48(f.validWords).tab();
		if(f.members==0){
			for(int i=5; i<COLUMNS_COUNT; i++){
				if(i>5){out.tab();}
				out.append("NA");
			}
			return out.nl();
		}
		require(f.explicitAlignmentCalibration==FamilyReferenceCodec.alignmentStateSchema(header.schema) &&
				f.explicitCosineCalibration==FamilyReferenceCodec.cosineStateSchema(header.schema),
			"Portable reference row disagrees with calibration-state schema: "+f.id);
		require(f.ddl.length==header.width && f.spectrum.length==header.spectrumWidth,
			"Portable payload widths disagree with the header: "+f.id);
		f32(out, f.cosineLower).tab();
		f32(out, f.identityLower).tab();
		f32(out, f.blosumLower).tab();
		f32(out, f.cosineAccept).tab();
		out.append(f.cosineCalibration.label).tab();
		f32(out, f.identityUpper).tab();
		f32(out, f.blosumFinal).tab().append(f.alignmentCalibration.label).tab()
			.appendA48(f.scalarMask);
		for(double bound:f.scalarBounds){
			out.tab();
			f64(out, bound);
		}
		out.tab().append(f.consensusRaw).tab();
		DDLRegisterCodec.encode(f.ddl, "a48-triplet", out);
		out.tab();
		for(float value:f.spectrum){f32(out, value);}
		return out.nl();
	}

	private static FamilyReference.AlignmentCalibration alignment(final String label){
		if(FamilyReference.AlignmentCalibration.ENABLED.label.equals(label)){
			return FamilyReference.AlignmentCalibration.ENABLED;
		}
		if(FamilyReference.AlignmentCalibration.UNAVAILABLE.label.equals(label)){
			return FamilyReference.AlignmentCalibration.UNAVAILABLE;
		}
		throw new IllegalArgumentException("Unknown portable alignment calibration state");
	}

	private static FamilyReference.CosineCalibration cosine(final String label){
		if(FamilyReference.CosineCalibration.ENABLED.label.equals(label)){
			return FamilyReference.CosineCalibration.ENABLED;
		}
		if(FamilyReference.CosineCalibration.UNAVAILABLE.label.equals(label)){
			return FamilyReference.CosineCalibration.UNAVAILABLE;
		}
		throw new IllegalArgumentException("Unknown portable cosine calibration state");
	}

	private static char[] ddl(final LineParser1 lp, final int term, final int width){
		final byte[] line=lp.line();
		final int start=lp.setBounds(term);
		require(start==width*3, "Portable DDL stream has the wrong fixed width");
		final char[] out=new char[width];
		try{
			DDLRegisterCodec.decode(line, lp.a(), start, "a48-triplet", out);
		}catch(IOException problem){
			throw new IllegalArgumentException(ddlMessage(problem), problem);
		}
		return out;
	}

	/** Keep the row-level DDL diagnostics stable after delegating the byte decoder. */
	private static String ddlMessage(final IOException problem){
		final String message=problem.getMessage();
		if("Invalid A48 symbol".equals(message)){return "Invalid fixed A48 symbol";}
		if("Triplet exceeds uint16".equals(message)){
			return "Fixed A48 value exceeds its declared bit width";
		}
		return "Invalid portable DDL stream: "+message;
	}

	private static float[] spectrum(final LineParser1 lp, final int term, final int width){
		final byte[] line=lp.line();
		final int start=lp.setBounds(term);
		require(start==width*6, "Portable spectrum stream has the wrong fixed width");
		final float[] out=new float[width];
		for(int i=0, a=lp.a(); i<out.length; i++, a+=6){
			out[i]=Float.intBitsToFloat((int)fixed(line, a, 6, 32));
		}
		return out;
	}

	private static ByteBuilder f32(final ByteBuilder out, final float value){
		return fixed(out, Integer.toUnsignedLong(Float.floatToRawIntBits(value)), 6);
	}

	private static float f32(final LineParser1 lp, final int term){
		require(lp.setBounds(term)==6, "Portable float32 A48 field must be exactly six symbols");
		return Float.intBitsToFloat((int)fixed(lp.line(), lp.a(), 6, 32));
	}

	private static ByteBuilder f64(final ByteBuilder out, final double value){
		return fixed64(out, Double.doubleToRawLongBits(value));
	}

	private static double f64(final LineParser1 lp, final int term){
		require(lp.setBounds(term)==11, "Portable float64 A48 field must be exactly eleven symbols");
		return Double.longBitsToDouble(fixed64(lp.line(), lp.a()));
	}

	private static ByteBuilder fixed(final ByteBuilder out, final long value, final int symbols){
		assert(symbols>0 && symbols<=10) : "Fixed A48 widths are explicitly sized";
		require(value>=0 && (symbols==10 || value<(1L<<(6*symbols))),
			"Fixed A48 value exceeds its declared width");
		final int len=value==0 ? 1 : (64-Long.numberOfLeadingZeros(value)+5)/6;
		require(len<=symbols, "Existing A48 encoder exceeded the fixed field width");
		for(int pad=len; pad<symbols; pad++){out.append('0');}
		out.appendA48(value);
		return out;
	}

	private static ByteBuilder fixed64(final ByteBuilder out, final long value){
		out.appendA48(value>>>60);
		return fixed(out, value&0x0FFFFFFFFFFFFFFFL, 10);
	}

	private static long fixed(final byte[] line, final int start, final int symbols, final int bits){
		assert(symbols>0 && bits>0 && bits<=63 && bits<=symbols*6) : "Fixed A48 field width must cover its bit domain";
		final int end=start+symbols;
		for(int i=start; i<end; i++){
			require(line[i]>=48 && line[i]<=111, "Invalid fixed A48 symbol");
		}
		final long value=Parse.parseLongA48(line, start, end);
		require(value<(1L<<bits), "Fixed A48 value exceeds its declared bit width");
		return value;
	}

	/** Fixed 64-bit values use one high 4-bit A48 symbol and ten full low symbols. */
	private static long fixed64(final byte[] line, final int start){
		final int end=start+11;
		require(line[start]>=48 && line[start]<=63, "Portable float64 high A48 symbol exceeds 64 bits");
		for(int i=start+1; i<end; i++){
			require(line[i]>=48 && line[i]<=111, "Invalid fixed A48 symbol");
		}
		return Parse.parseLongA48(line, start, end);
	}

	private static long a48(final LineParser1 lp, final int term, final int bits){
		lp.setBounds(term);
		return FamilyHeuristicMetadata.a48(lp, term, 0, bits);
	}

	private static void require(final boolean ok, final String message){
		if(!ok){throw new IllegalArgumentException(message);}
	}

	/** Reuse the converter's exact field check before a fitted package binds replacement references. */
	static void requireEquivalent(final FamilyReferenceLoader.Loaded original,
			final FamilyReferenceLoader.Loaded replacement){
		require(original!=null && replacement!=null, "Reference replacement requires both decoded models");
		final Counts counts=compare(original,replacement);
		require(counts.errors()==0, "Reference replacement changed "+counts.errors()+" retained fields");
	}

	/** Counts every retained object field changed by a portable write/read cycle. */
	private static Counts compare(final FamilyReferenceLoader.Loaded a,
			final FamilyReferenceLoader.Loaded b){
		require(a.header.schema.equals(b.header.schema) && a.header.k==b.header.k &&
				a.header.width==b.header.width && a.header.seed==b.header.seed &&
				a.header.totalFamilies==b.header.totalFamilies &&
				a.header.liveFamilies==b.header.liveFamilies &&
				a.header.emptyFamilies==b.header.emptyFamilies &&
				a.header.formulaVersion.equals(b.header.formulaVersion) &&
				a.header.spectrumEncoding.equals(b.header.spectrumEncoding) &&
				Double.doubleToLongBits(a.header.scalarZ)==Double.doubleToLongBits(b.header.scalarZ) &&
				a.header.alignmentMetric.same(b.header.alignmentMetric),
			"Header changed across portable reload");
		require(a.all.length==b.all.length && a.live.length==b.live.length &&
			a.members==b.members && a.residues==b.residues && a.validWords==b.validWords,
			"Reference census changed across portable reload");
		final Counts counts=new Counts();
		for(int i=0; i<a.all.length; i++){
			final FamilyReference x=a.all[i], y=b.all[i];
			if(!x.id.equals(y.id)){counts.ids++;}
			if(x.rank!=y.rank){counts.ranks++;}
			if(x.members!=y.members){counts.members++;}
			if(x.residues!=y.residues){counts.residues++;}
			if(x.validWords!=y.validWords){counts.validWords++;}
			if(!Arrays.equals(x.consensusRaw, y.consensusRaw)){counts.consensus++;}
			if(!Arrays.equals(x.ddl, y.ddl)){counts.ddl++;}
			if(!Arrays.equals(x.spectrum, y.spectrum)){counts.spectrum++;}
			if(x.scalarMask!=y.scalarMask){counts.scalarMasks++;}
			if(x.alignmentCalibration!=y.alignmentCalibration ||
					x.explicitAlignmentCalibration!=y.explicitAlignmentCalibration){
				counts.alignmentStates++;
			}
			if(x.cosineCalibration!=y.cosineCalibration ||
					x.explicitCosineCalibration!=y.explicitCosineCalibration){
				counts.cosineStates++;
			}
			if((x.members==0)!=(y.members==0)){counts.empties++;}
			if(Float.floatToRawIntBits(x.cosineLower)!=Float.floatToRawIntBits(y.cosineLower) ||
					Float.floatToRawIntBits(x.identityLower)!=Float.floatToRawIntBits(y.identityLower) ||
					Float.floatToRawIntBits(x.blosumLower)!=Float.floatToRawIntBits(y.blosumLower) ||
					Float.floatToRawIntBits(x.cosineAccept)!=Float.floatToRawIntBits(y.cosineAccept) ||
					Float.floatToRawIntBits(x.identityUpper)!=Float.floatToRawIntBits(y.identityUpper) ||
					Float.floatToRawIntBits(x.blosumFinal)!=Float.floatToRawIntBits(y.blosumFinal)){
				counts.gates++;
			}
			for(int j=0; j<x.scalarBounds.length; j++){
				if(Double.doubleToLongBits(x.scalarBounds[j])!=Double.doubleToLongBits(y.scalarBounds[j])){
					counts.scalarBounds++;
					counts.maxScalarDiff=Math.max(counts.maxScalarDiff,
						Math.abs(x.scalarBounds[j]-y.scalarBounds[j]));
				}
			}
		}
		return counts;
	}

	/** Forces subprocess BGZF level 9 and rejects installations lacking level/thread flags. */
	private static void requireExternalBgzip9(final int threads){
		require(Data.BGZIP() && Data.BGZIP_VERSION_levelFlag && Data.BGZIP_VERSION_threadsFlag,
			"External bgzip must support -l and -@");
		Shared.setThreads(threads);
		ReadWrite.setZipThreads(threads);
		ReadWrite.setZipThreadMult(1f);
		ReadWrite.ZIPLEVEL=9;
		ReadWrite.ALLOW_ZIPLEVEL_CHANGE=false;
		ReadWrite.USE_BGZF=true;
		ReadWrite.USE_BGZIP=true;
		ReadWrite.FORCE_BGZIP=true;
		ReadWrite.PREFER_BGZIP=true;
		ReadWrite.ALLOW_NATIVE_BGZF=false;
	}

	/** Field-level mismatch counts for the converter's post-write exactness report. */
	private static final class Counts{
		long ids, ranks, members, residues, validWords, consensus, ddl, spectrum;
		long gates, scalarMasks, scalarBounds, alignmentStates, cosineStates, empties;
		double maxScalarDiff;

		long errors(){
			return ids+ranks+members+residues+validWords+consensus+ddl+spectrum+
				gates+scalarMasks+scalarBounds+alignmentStates+cosineStates+empties;
		}
	}

	static final String MAGIC="#family_reference_a48\t2";
	private static final byte[] MAGIC_BYTES=MAGIC.getBytes(StandardCharsets.US_ASCII);
	private static final String COLUMNS="rank_a48\tfamily_id\tmembers_a48\tresidues_a48\tvalid_words_a48"+
		"\tcosine_lower_f32\tidentity_lower_f32\tblosum_lower_f32\tcosine_accept_f32\tcosine_state"+
		"\tidentity_upper_f32\tblosum_final_f32\talignment_state\tscalar_mask_a48"+
		"\tscalar0_f64\tscalar1_f64\tscalar2_f64\tscalar3_f64\tscalar4_f64"+
		"\tscalar5_f64\tscalar6_f64\tscalar7_f64\tscalar8_f64\tscalar9_f64"+
		"\tconsensus\tddl_u16x3_a48\tspectrum_f32x6_a48";
	private static final byte[] COLUMNS_BYTES=COLUMNS.getBytes(StandardCharsets.US_ASCII);
	private static final int COLUMNS_COUNT=27;
	private static final int RANK=0, FAMILY=1, MEMBERS=2, RESIDUES=3, VALID_WORDS=4,
		COSINE_LOWER=5, IDENTITY_LOWER=6, BLOSUM_LOWER=7, COSINE_ACCEPT=8, COSINE_STATE=9,
		IDENTITY_UPPER=10, BLOSUM_FINAL=11, ALIGNMENT_STATE=12, SCALAR_MASK=13,
		SCALAR0=14, CONSENSUS=24, DDL=25, SPECTRUM=26;
}
