package prot;

import java.nio.charset.StandardCharsets;
import java.util.Arrays;

import parse.LineParser1;
import structures.ByteBuilder;

/** Five-line family codec with explicit dimer or projected-monomer storage. Parsers are caller-owned and thread-local.
 * @author Sayu
 */
public final class FamilyReferenceCodec{

	private FamilyReferenceCodec(){}
	public static final int LINES_PER_FAMILY=5,DDL_WIDTH=1024,SPECTRUM_WIDTH=400,MONOMER_WIDTH=20;
	private static final int FIRST_SCALAR_SCALE=6,FIRST_SPECTRUM_SCALE=16;
	private static final int ROUND_DOWN=-1,ROUND_NEAREST=0,ROUND_UP=1;
	private static final long MAX_UNSIGNED24=0xFFFFFFL;
	public static final String SCHEMA="family_reference_v7",
		FORMULA_VERSION="k5_identity30_blosum_uncapped_v4",SPECTRUM_ENCODING="a48_f32";
	public static final String MONOMER_SCHEMA="family_reference_v8";
	/** Member-derived profiles with explicit fixed runtime policy and no fitted gates. */
	public static final String STRUCTURAL_MONOMER_SCHEMA="family_structure_v1";
	/** Fresh PODSUM measurements use the configured native identity floor, without monomer conversion. */
	public static final String PODSUM_FORMULA_VERSION="podsum_configured_identity_floor_v1";
	/** New geometry is explicit; unchanged v7/v8 headers retain their exact historical bytes. */
	public static final String METRIC_SCHEMA="family_reference_v9",METRIC_MONOMER_SCHEMA="family_reference_v10";
	public static final String ALIGNMENT_SCHEMA="family_reference_v11",ALIGNMENT_MONOMER_SCHEMA="family_reference_v12";
	public static final String MATRIX_SCHEMA="family_reference_v13",MATRIX_MONOMER_SCHEMA="family_reference_v14";
	public static final String PAIRED_SCHEMA="family_reference_v15",PAIRED_MONOMER_SCHEMA="family_reference_v16";
	public static final String COSINE_ALIGNMENT_SCHEMA="family_reference_v17",
		COSINE_ALIGNMENT_MONOMER_SCHEMA="family_reference_v18";
	public static final String COSINE_MATRIX_SCHEMA="family_reference_v19",
		COSINE_MATRIX_MONOMER_SCHEMA="family_reference_v20";
	public static final String COSINE_PAIRED_SCHEMA="family_reference_v21",
		COSINE_PAIRED_MONOMER_SCHEMA="family_reference_v22";
	public static final String SCALED24_SCHEMA="family_reference_v23";
	private static final byte[] MONOMER_LABEL="#spectrum\t20\ta48_f32".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] MONOMER_SCALED24_LABEL="#spectrum\t20\ta48_u24_scaled".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] COMPACT_DDL_LABEL="#ddl\t512\tA48".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] ALIGNMENT_GATES_LABEL=("#gates\tcosine_lower\tidentity_lower\tblosum_lower\tcosine_accept"+
		"\tidentity_upper\tblosum_final\tscalar_mask\talignment_state\thydro_min\thydro_max\tcharge_min\tcharge_max"+
		"\taromatic_min\taromatic_max\tsmall_min\tsmall_max\tpi_min\tpi_max").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] COSINE_ALIGNMENT_GATES_LABEL=("#gates\tcosine_lower\tidentity_lower\tblosum_lower\tcosine_accept"+
		"\tcosine_state\tidentity_upper\tblosum_final\tscalar_mask\talignment_state\thydro_min\thydro_max\tcharge_min\tcharge_max"+
		"\taromatic_min\taromatic_max\tsmall_min\tsmall_max\tpi_min\tpi_max").getBytes(StandardCharsets.US_ASCII);
	private static final byte[][] HEADER_LABELS={
		("#gates\tcosine_lower\tidentity_lower\tblosum_lower\tcosine_accept\tidentity_upper"+
		"\tblosum_final\tscalar_mask\thydro_min\thydro_max\tcharge_min\tcharge_max\taromatic_min"+
		"\taromatic_max\tsmall_min\tsmall_max\tpi_min\tpi_max").getBytes(StandardCharsets.US_ASCII),
		"#consensus\tamino_acids".getBytes(StandardCharsets.US_ASCII),
		"#ddl\t1024\tA48".getBytes(StandardCharsets.US_ASCII),
		"#spectrum\t400\ta48_f32".getBytes(StandardCharsets.US_ASCII)
	};

	public static final class Header{
		public Header(String schema,int k,int width,long seed,int totalFamilies,int liveFamilies,int emptyFamilies,
				String formulaVersion,String spectrumEncoding){
			this(schema,k,width,seed,totalFamilies,liveFamilies,emptyFamilies,formulaVersion,spectrumEncoding,0);
		}
		public Header(String schema,int k,int width,long seed,int totalFamilies,int liveFamilies,int emptyFamilies,
				String formulaVersion,String spectrumEncoding,double scalarZ){
			this(schema,k,width,seed,totalFamilies,liveFamilies,emptyFamilies,formulaVersion,spectrumEncoding,
				scalarZ,FamilyAlignmentMetric.LEGACY);
		}
		/** A new schema requires an explicit pinned metric and positive span. */
		public Header(String schema,int k,int width,long seed,int totalFamilies,int liveFamilies,int emptyFamilies,
				String formulaVersion,String spectrumEncoding,double scalarZ,FamilyAlignmentMetric alignmentMetric){
			this(schema,k,width,seed,totalFamilies,liveFamilies,emptyFamilies,formulaVersion,spectrumEncoding,
				scalarZ,alignmentMetric,null);
		}
		/** Checks the schema's metric, scoring, geometry and scale metadata as one binding.
		 * A metric-bound schema requires an explicit pinned metric with a positive minimum span.
		 */
		private Header(String schema,int k,int width,long seed,int totalFamilies,int liveFamilies,int emptyFamilies,
				String formulaVersion,String spectrumEncoding,double scalarZ,FamilyAlignmentMetric alignmentMetric,
				ScaleSet scaleSet){
			require(Double.isFinite(scalarZ) && scalarZ>=0,
				"Scalar z must be finite and nonnegative; zero disables package gates");
			this.scalarZ=scalarZ;
			final boolean bound=metricSchema(schema);
			require((SCHEMA.equals(schema) || MONOMER_SCHEMA.equals(schema) || structuralSchema(schema) || bound) &&
				(FORMULA_VERSION.equals(formulaVersion) || PODSUM_FORMULA_VERSION.equals(formulaVersion)) &&
				SPECTRUM_ENCODING.equals(spectrumEncoding),
				"Unsupported family reference schema/formula/encoding");
			require(alignmentMetric!=null && (bound ? pinnedMetric(alignmentMetric.mode) :
				alignmentMetric.same(FamilyAlignmentMetric.LEGACY)),
				"Reference schema and alignment metric disagree; new geometry needs an explicit new package");
			require(pairedSchema(schema) ? alignmentMetric.minimumPaired>0 : alignmentMetric.minimumPaired==0,
				"Paired minima require an explicit paired-bound reference schema");
			this.alignmentMetric=alignmentMetric;
			require(!PODSUM_FORMULA_VERSION.equals(formulaVersion) || alignmentMetric.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM,
				"Configured native identity floors are supported only by explicitly bound PODSUM scoring");
			require(matrixSchema(schema) ||
					alignmentMetric.scoring.same(FamilyAlignmentScoring.residue(ProteinSubstitutionMatrix.BLOSUM62)),
				"Custom scores require a matrix-bound schema; legacy headers cannot discard score provenance");
			this.spectrumWidth=monomerSchema(schema) ? MONOMER_WIDTH : SPECTRUM_WIDTH;
			require(k>=4 && k<=6 && validDdlWidth(width),"Reference requires K4..K6 and a supported power-of-two DDL width");
			require(totalFamilies>=0 && liveFamilies>=0 && emptyFamilies>=0 &&
				(long)liveFamilies+emptyFamilies==totalFamilies,"Reference header census mismatch");
			require((scaleSet!=null)==scaled24Schema(schema),
				"24-bit reference scale metadata must occur only on the scaled schema");
			if(scaleSet!=null){scaleSet.validate(spectrumWidth);}
			this.schema=schema; this.k=k; this.width=width; this.seed=seed; this.totalFamilies=totalFamilies;
			this.liveFamilies=liveFamilies; this.emptyFamilies=emptyFamilies; this.formulaVersion=formulaVersion;
			this.spectrumEncoding=spectrumEncoding; this.scales=scaleSet;
		}
		public final String schema,formulaVersion,spectrumEncoding;
		public final int k,width,totalFamilies,liveFamilies,emptyFamilies,spectrumWidth;
		public final long seed;
		public final double scalarZ;
		public final FamilyAlignmentMetric alignmentMetric;
		private final ScaleSet scales;
	}

	/** Legacy consumers must fail rather than silently apply historical arithmetic to new gates. */
	public static Header parseHeader(byte[] line,LineParser1 lp){
		final Header header=parseMetricBoundHeader(line,lp);
		require(header.alignmentMetric.same(FamilyAlignmentMetric.LEGACY),
			"This reference uses a bound alignment metric; the consumer must explicitly support metric-aware loading");
		return header;
	}
	/** Parses either format for consumers that actually honor Header.alignmentMetric. */
	public static Header parseMetricBoundHeader(byte[] line,LineParser1 lp){
		require(line!=null && lp!=null,"Missing header/parser"); lp.set(line);
		require((lp.terms()==11 || lp.terms()==13 || lp.terms()==14 || lp.terms()==15 || lp.terms()==16) &&
			lp.termEquals("#family_reference",0),"Expected legacy, metric-bound or matrix-bound reference header");
		final String schema=lp.parseString(1);
		final boolean bound=metricSchema(schema);
		require(lp.terms()==(scaled24Schema(schema) ? 16 : pairedSchema(schema) ? 15 :
				matrixSchema(schema) ? 14 : bound ? 13 : 11),
			"Alignment and matrix metadata must match the reference schema");
		FamilyAlignmentMetric metric=FamilyAlignmentMetric.LEGACY;
		if(bound){
			final FamilyAlignmentMetric.Mode mode=metricMode(lp.parseString(11));
			metric=new FamilyAlignmentMetric(mode,integer(lp,12),matrixSchema(schema) ?
				parseScoringBinding(lp.parseString(13)) :
				FamilyAlignmentScoring.residue(ProteinSubstitutionMatrix.BLOSUM62),
				pairedSchema(schema) ? integer(lp,14) : 0);
		}
		final ScaleSet scales=scaled24Schema(schema) ? ScaleSet.parse(lp.parseString(15),
			scaledFieldCount(monomerSchema(schema) ? MONOMER_WIDTH : SPECTRUM_WIDTH)) : null;
		return new Header(schema,integer(lp,2),integer(lp,3),signedLong(lp,4),integer(lp,5),
			integer(lp,6),integer(lp,7),lp.parseString(8),lp.parseString(9),finiteDouble(lp,10),
			metric,scales);
	}
	/** The header occupies one full five-line record, keeping batch boundaries aligned. */
	public static Header parseHeader(byte[][] lines,int offset,LineParser1 lp){
		return parseHeader(lines,offset,lp,false);
	}
	/** Five-line counterpart for metric-aware consumers; payload layout remains unchanged. */
	public static Header parseMetricBoundHeader(byte[][] lines,int offset,LineParser1 lp){
		return parseHeader(lines,offset,lp,true);
	}
	private static Header parseHeader(byte[][] lines,int offset,LineParser1 lp,boolean metricAware){
		require(lines!=null && offset>=0 && offset<=lines.length-LINES_PER_FAMILY,"Incomplete five-line reference header");
		final Header header=metricAware ? parseMetricBoundHeader(lines[offset],lp) : parseHeader(lines[offset],lp);
		for(int i=0;i<HEADER_LABELS.length;i++){
			final byte[] label=i==0 && cosineStateSchema(header.schema) ? COSINE_ALIGNMENT_GATES_LABEL :
				i==0 && alignmentStateSchema(header.schema) ? ALIGNMENT_GATES_LABEL :
				i==2 ? ddlLabel(header.width) :
				i==3 && scaled24Schema(header.schema) ? MONOMER_SCALED24_LABEL :
				i==3 && header.spectrumWidth==MONOMER_WIDTH ? MONOMER_LABEL : HEADER_LABELS[i];
			require(Arrays.equals(lines[offset+i+1],label),"Invalid reference header label line "+(i+2));
		}
		return header;
	}
	public static ByteBuilder appendHeader(Header h,ByteBuilder out){
		require(h!=null && out!=null,"Missing header/output");
		out.append("#family_reference").tab().append(h.schema).tab().append(h.k).tab().append(h.width).tab()
			.append(h.seed).tab()
			.append(h.totalFamilies).tab().append(h.liveFamilies).tab().append(h.emptyFamilies).tab()
			.append(h.formulaVersion).tab().append(h.spectrumEncoding)
			.tab().append(Double.toString(h.scalarZ));
		if(metricSchema(h.schema)){out.tab().append(h.alignmentMetric.name()).tab().append(h.alignmentMetric.minimumSpan);}
		if(matrixSchema(h.schema)){out.tab().append(h.alignmentMetric.scoring.binding());}
		if(pairedSchema(h.schema)){out.tab().append(h.alignmentMetric.minimumPaired);}
		if(scaled24Schema(h.schema)){out.tab().append(h.scales.toString());}
		out.nl();
		for(int i=0;i<HEADER_LABELS.length;i++){
			out.append(i==0 && cosineStateSchema(h.schema) ? COSINE_ALIGNMENT_GATES_LABEL :
				i==0 && alignmentStateSchema(h.schema) ? ALIGNMENT_GATES_LABEL :
				i==2 ? ddlLabel(h.width) :
				i==3 && scaled24Schema(h.schema) ? MONOMER_SCALED24_LABEL :
				i==3 && h.spectrumWidth==MONOMER_WIDTH ? MONOMER_LABEL : HEADER_LABELS[i]).nl();
		}
		return out;
	}
	/** Reference widths are explicit on the wire; the legacy default remains 1024. */
	static boolean validDdlWidth(final int width){return ddl.DDLFamilyProfiles.validProfileWidth(width);}
	private static byte[] ddlLabel(final int width){
		require(validDdlWidth(width),"DDL label requires a supported declared width");
		return width==512 ? COMPACT_DDL_LABEL : width==DDL_WIDTH ? HEADER_LABELS[2] :
			("#ddl\t"+width+"\tA48").getBytes(StandardCharsets.US_ASCII);
	}
	static boolean alignmentStateSchema(String schema){
		return SCALED24_SCHEMA.equals(schema) || structuralSchema(schema) ||
			ALIGNMENT_SCHEMA.equals(schema) || ALIGNMENT_MONOMER_SCHEMA.equals(schema) ||
			COSINE_ALIGNMENT_SCHEMA.equals(schema) || COSINE_ALIGNMENT_MONOMER_SCHEMA.equals(schema) ||
			matrixSchema(schema);
	}
	static boolean matrixSchema(String schema){
		return MATRIX_SCHEMA.equals(schema) || MATRIX_MONOMER_SCHEMA.equals(schema) ||
			COSINE_MATRIX_SCHEMA.equals(schema) || COSINE_MATRIX_MONOMER_SCHEMA.equals(schema) ||
			pairedSchema(schema);
	}
	private static boolean pairedSchema(String schema){
		return SCALED24_SCHEMA.equals(schema) || PAIRED_SCHEMA.equals(schema) || PAIRED_MONOMER_SCHEMA.equals(schema) ||
			COSINE_PAIRED_SCHEMA.equals(schema) || COSINE_PAIRED_MONOMER_SCHEMA.equals(schema);
	}
	static boolean cosineStateSchema(String schema){
		return SCALED24_SCHEMA.equals(schema) || structuralSchema(schema) ||
			COSINE_ALIGNMENT_SCHEMA.equals(schema) || COSINE_ALIGNMENT_MONOMER_SCHEMA.equals(schema) ||
			COSINE_MATRIX_SCHEMA.equals(schema) || COSINE_MATRIX_MONOMER_SCHEMA.equals(schema) ||
			COSINE_PAIRED_SCHEMA.equals(schema) || COSINE_PAIRED_MONOMER_SCHEMA.equals(schema);
	}
	private static boolean pinnedMetric(FamilyAlignmentMetric.Mode mode){
		return mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_TRIM_LEFT_ALIGNED_QUERY ||
			mode==FamilyAlignmentMetric.Mode.PIN_LEFT_TRIM_RIGHT_ALIGNED_QUERY ||
			mode==FamilyAlignmentMetric.Mode.PIN_RIGHT_OVERHANG_ONLY_ALIGNED_QUERY;
	}
	private static FamilyAlignmentMetric.Mode metricMode(String label){
		for(FamilyAlignmentMetric.Mode mode:FamilyAlignmentMetric.Mode.values()){
			if(mode.label.equals(label)){
				require(pinnedMetric(mode),"Metric-bound references require a pinned aligned-query contract");
				return mode;
			}
		}
		throw new IllegalArgumentException("Unknown family alignment metric: "+label);
	}
	private static FamilyAlignmentScoring parseScoringBinding(String binding){
		if(binding.startsWith("family_alignment_scoring_v1:")){
			return FamilyAlignmentScoring.parseBinding(binding);
		}
		return FamilyAlignmentScoring.residue(ProteinSubstitutionMatrix.parseBinding(binding));
	}
	private static boolean metricSchema(String schema){
		return !structuralSchema(schema) && (METRIC_SCHEMA.equals(schema) || METRIC_MONOMER_SCHEMA.equals(schema) || alignmentStateSchema(schema));
	}
	static boolean structuralSchema(String schema){return STRUCTURAL_MONOMER_SCHEMA.equals(schema);}
	private static boolean monomerSchema(String schema){
		return SCALED24_SCHEMA.equals(schema) || structuralSchema(schema) ||
			MONOMER_SCHEMA.equals(schema) || METRIC_MONOMER_SCHEMA.equals(schema) ||
			ALIGNMENT_MONOMER_SCHEMA.equals(schema) || MATRIX_MONOMER_SCHEMA.equals(schema) ||
			PAIRED_MONOMER_SCHEMA.equals(schema) || COSINE_ALIGNMENT_MONOMER_SCHEMA.equals(schema) ||
			COSINE_MATRIX_MONOMER_SCHEMA.equals(schema) || COSINE_PAIRED_MONOMER_SCHEMA.equals(schema);
	}
	private static boolean scaled24Schema(String schema){return SCALED24_SCHEMA.equals(schema);}

	/** Builds a scaled 24-bit monomer header from the actual finite values the writer will emit.
	 * Scale construction uses the active fields across the supplied roster.
	 * Lower gates and scalar minima round down, upper gates and scalar maxima round up,
	 * and spectrum values round to nearest.
	 */
	public static Header scaled24Header(Header source,FamilyReference[] all){
		require(source!=null && all!=null && all.length==source.totalFamilies,
			"Scaled 24-bit references require the matching source census");
		require(canScale24(source),
			"Scaled 24-bit references currently mirror the paired cosine-state monomer package");
		final ScaleAccumulator[] acc=ScaleAccumulator.array(scaledFieldCount(MONOMER_WIDTH));
		for(FamilyReference f:all){
			require(f!=null,"Scaled 24-bit references cannot infer missing family rows");
			if(f.members==0){continue;}
			validateGates(f,source);
			require(f.spectrum.length==source.spectrumWidth && f.ddl.length==source.width,
				"Scaled 24-bit payload widths must match the source header: "+f.id);
			acc[0].add(f.cosineLower);
			if(f.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED){
				acc[1].add(f.identityLower);
				acc[2].add(f.blosumLower);
				acc[4].add(f.identityUpper);
				acc[5].add(f.blosumFinal);
			}
			if(f.cosineCalibration==FamilyReference.CosineCalibration.ENABLED){acc[3].add(f.cosineAccept);}
			for(int i=0;i<f.scalarBounds.length;i++){
				if((f.scalarMask&(1<<(i/2)))!=0){acc[FIRST_SCALAR_SCALE+i].add(f.scalarBounds[i]);}
			}
			for(int i=0;i<f.spectrum.length;i++){acc[FIRST_SPECTRUM_SCALE+i].add(f.spectrum[i]);}
		}
		final Scale[] scales=new Scale[acc.length];
		for(int i=0;i<scales.length;i++){
			final int direction=i<3 || i>=FIRST_SCALAR_SCALE && i<FIRST_SPECTRUM_SCALE && ((i-FIRST_SCALAR_SCALE)&1)==0 ?
				ROUND_DOWN : i<FIRST_SPECTRUM_SCALE ? ROUND_UP : ROUND_NEAREST;
			scales[i]=acc[i].toScale(direction);
		}
		return new Header(SCALED24_SCHEMA,source.k,source.width,source.seed,source.totalFamilies,
			source.liveFamilies,source.emptyFamilies,source.formulaVersion,source.spectrumEncoding,
			source.scalarZ,source.alignmentMetric,new ScaleSet(scales));
	}

	private static int scaledFieldCount(final int spectrumWidth){return FIRST_SPECTRUM_SCALE+spectrumWidth;}

	static boolean canScale24(final Header source){
		return source!=null && source.spectrumWidth==MONOMER_WIDTH && pairedSchema(source.schema) &&
			cosineStateSchema(source.schema) && matrixSchema(source.schema);
	}

	public static FamilyReference parseFiveLines(byte[][] lines,int offset,LineParser1 lp){
		return parseFiveLines(lines,offset,lp,null);
	}

	/** Optional caller-owned worker timing; null performs no clock reads.
	 * Only successful records contribute. Intervals are disjoint elapsed time, not CPU time.
	 * DTO construction includes its validation and norm calculation, not the norm alone.
	 */
	public static FamilyReference parseFiveLines(byte[][] lines,int offset,LineParser1 lp,ParseTiming timing){
		return parseFiveLines(lines,offset,lp,timing,false,false,false);
	}

	/** Worker batches may precede the header. Final census must enforce widths and formula-specific floors. */
	public static FamilyReference parseFiveLinesAnySpectrum(byte[][] lines,int offset,LineParser1 lp,ParseTiming timing){
		return parseFiveLinesAnySpectrum(lines,offset,lp,timing,null);
	}

	/** Header-aware worker entry point; required for v23 scaled 24-bit row payloads. */
	public static FamilyReference parseFiveLinesAnySpectrum(byte[][] lines,int offset,LineParser1 lp,ParseTiming timing,
			Header header){
		return parseFiveLines(lines,offset,lp,timing,true,true,true,header);
	}

	private static FamilyReference parseFiveLines(byte[][] lines,int offset,LineParser1 lp,ParseTiming timing,
			boolean allowMonomers,boolean allowAlignmentState,boolean allowExplicitWidth){
		return parseFiveLines(lines,offset,lp,timing,allowMonomers,allowAlignmentState,allowExplicitWidth,null);
	}

	private static FamilyReference parseFiveLines(byte[][] lines,int offset,LineParser1 lp,ParseTiming timing,
			boolean allowMonomers,boolean allowAlignmentState,boolean allowExplicitWidth,Header header){
		final long start=timing==null ? 0 : System.nanoTime();
		require(lines!=null && lp!=null && offset>=0 && offset<=lines.length-LINES_PER_FAMILY,"Incomplete five-line record");
		for(int i=0;i<LINES_PER_FAMILY;i++){require(lines[offset+i]!=null,"Null family payload line");}
		lp.set(lines[offset]); require(lp.terms()==6 && lp.termEquals("#family",0),"Expected six-field #family metadata");
		final String id=lp.parseString(1); final int rank=integer(lp,2);
		final long members=nonnegativeLong(lp,3),residues=nonnegativeLong(lp,4),words=nonnegativeLong(lp,5);
		if(members==0){
			for(int i=1;i<5;i++){
				final byte[] x=lines[offset+i];
				require(x.length==2 && x[0]=='N' && x[1]=='A',
					"Empty family requires four literal NA payload lines");
			}
			final long metadataEnd=timing==null ? 0 : System.nanoTime();
			require(residues==0 && words==0,"Empty family must have zero residue/word counts");
			final FamilyReference result=FamilyReference.empty(id,rank);
			if(timing!=null){
				final long end=System.nanoTime();
				timing.records++; timing.metadataGatesNanos+=metadataEnd-start; timing.dtoNormNanos+=end-metadataEnd;
			}
			return result;
		}
		lp.set(lines[offset+1]);
		final int gateTerms=lp.terms();
		final boolean scaled=header!=null && scaled24Schema(header.schema);
		final boolean explicitCosine=gateTerms==19, explicitAlignment=gateTerms>=18;
		require(gateTerms==17+(explicitCosine ? 1 : 0)+(explicitAlignment ? 1 : 0) &&
				(!explicitAlignment || allowAlignmentState),
			"Expected six A48 gates, scalar mask, optional alignment state and ten decimal bounds");
		require(!scaled || explicitCosine && explicitAlignment,
			"Scaled 24-bit references require explicit cosine and alignment-state rows");
		final FamilyReference.CosineCalibration cosineCalibration=explicitCosine ? cosineCalibration(lp,4) :
			FamilyReference.CosineCalibration.ENABLED;
		final int identityOffset=explicitCosine ? 5 : 4;
		final int scalarIndex=identityOffset+2, alignmentIndex=scalarIndex+1,
			scalarMask=integer(lp,scalarIndex), scalarOffset=alignmentIndex+(explicitAlignment ? 1 : 0);
		final FamilyReference.AlignmentCalibration alignmentCalibration=explicitAlignment ? alignmentCalibration(lp,alignmentIndex) :
			FamilyReference.AlignmentCalibration.ENABLED;
		final boolean alignActive=alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED,
			cosineActive=cosineCalibration==FamilyReference.CosineCalibration.ENABLED;
		final float cl=scaled ? header.scales.parseFloat(lp,0,0,true) : FamilyGateCodec.readLower(lp,0);
		final float il=scaled ? header.scales.parseFloat(lp,1,1,alignActive) : FamilyGateCodec.readLower(lp,1);
		final float bl=scaled ? header.scales.parseFloat(lp,2,2,alignActive) : FamilyGateCodec.readLower(lp,2);
		final float cu=scaled ? header.scales.parseFloat(lp,3,3,cosineActive) : FamilyGateCodec.readCosineAccept(lp,3);
		final float iu=scaled ? header.scales.parseFloat(lp,identityOffset,4,alignActive) :
			FamilyGateCodec.readUpper(lp,identityOffset);
		final float bf=scaled ? header.scales.parseFloat(lp,identityOffset+1,5,alignActive) :
			FamilyGateCodec.readFinalBlosum(lp,identityOffset+1);
		final double[] scalarBounds=new double[10];
		for(int i=0;i<scalarBounds.length;i++){
			scalarBounds[i]=scaled ? header.scales.parseDouble(lp,scalarOffset+i,FIRST_SCALAR_SCALE+i,
				(scalarMask&(1<<(i/2)))!=0) : finiteDouble(lp,scalarOffset+i);
		}
		final long metadataEnd=timing==null ? 0 : System.nanoTime();
		final byte[] raw=lines[offset+2]; final ProteinSequence consensus=new ProteinSequence(id,raw);
		lp.set(lines[offset+3]); final int ddlWidth=lp.terms();
		require(ddlWidth==DDL_WIDTH || allowExplicitWidth && validDdlWidth(ddlWidth),
			"Expected legacy1024 registers or a supported explicit-width payload; header census must match");
		final char[] ddl=new char[ddlWidth];
		for(int i=0;i<ddl.length;i++){ddl[i]=(char)a48(lp,i,65535L);}
		final long consensusDdlEnd=timing==null ? 0 : System.nanoTime();
		lp.set(lines[offset+4]); final int spectrumWidth=lp.terms();
		require(spectrumWidth==SPECTRUM_WIDTH || allowMonomers && spectrumWidth==MONOMER_WIDTH,
			"Expected 400 A48 dimer values or explicitly supported 20 projected monomers");
		require(!scaled || spectrumWidth==header.spectrumWidth,"Scaled spectrum width must match its header");
		final float[] spectrum=new float[spectrumWidth];
		for(int i=0;i<spectrum.length;i++){
			spectrum[i]=scaled ? header.scales.parseFloat(lp,i,FIRST_SPECTRUM_SCALE+i,true) :
				Float.intBitsToFloat((int)a48(lp,i,0xffffffffL));
		}
		final long spectrumEnd=timing==null ? 0 : System.nanoTime();
		final FamilyReference result=explicitAlignment ?
			new FamilyReference(id,rank,members,residues,words,consensus,ddl,spectrum,cl,il,bl,cu,iu,bf,raw,
					scalarMask,scalarBounds,alignmentCalibration,cosineCalibration,explicitCosine) :
			new FamilyReference(id,rank,members,residues,words,consensus,ddl,spectrum,cl,il,bl,cu,iu,bf,raw,
				scalarMask,scalarBounds);
		if(!allowAlignmentState){validateIdentityFloor(result,30);}
		if(timing!=null){
			final long end=System.nanoTime();
			timing.records++; timing.metadataGatesNanos+=metadataEnd-start;
			timing.consensusDdlNanos+=consensusDdlEnd-metadataEnd;
			timing.spectrumNanos+=spectrumEnd-consensusDdlEnd; timing.dtoNormNanos+=end-spectrumEnd;
		}
		return result;
	}

	/** Mutable worker-local sums; merge only after the source worker has joined.
	 * Not thread-safe. Empty records contribute metadata/NA validation and DTO work only.
	 * Summed worker elapsed intervals overlap across workers and are not loader wall time.
	 */
	public static final class ParseTiming{
		public void add(ParseTiming other){
			require(other!=null,"Missing completed worker timing to merge");
			records+=other.records; metadataGatesNanos+=other.metadataGatesNanos;
			consensusDdlNanos+=other.consensusDdlNanos; spectrumNanos+=other.spectrumNanos;
			dtoNormNanos+=other.dtoNormNanos;
		}
		public long records,metadataGatesNanos,consensusDdlNanos,spectrumNanos,dtoNormNanos;
	}

	public static ByteBuilder appendFiveLines(FamilyReference f,ByteBuilder out){
		require(f!=null && (f.members==0 || f.ddl.length==DDL_WIDTH),
			"Nonlegacy DDL widths require an explicit matching reference header");
		validateIdentityFloor(f,30);
		return appendFiveLines(f,out,false);
	}

	/** New stateful schemas must opt in so unavailable alignment gates cannot be flattened to legacy bytes. */
	public static ByteBuilder appendFiveLines(FamilyReference f,ByteBuilder out,Header header){
		require(header!=null && f!=null,"Missing family/reference header for payload output");
		validateGates(f,header);
		require(f.members==0 || f.ddl.length==header.width && f.spectrum.length==header.spectrumWidth,
			"Reference payload widths disagree with output header: "+f.id);
		if(scaled24Schema(header.schema)){return appendFiveLinesScaled(f,out,header);}
		return appendFiveLines(f,out,alignmentStateSchema(header.schema),cosineStateSchema(header.schema));
	}

	/** Both resident and serialized packages enforce the floor declared by their formula. */
	static void validateGates(FamilyReference family,Header header){
		require(family!=null && header!=null,"Gate validation requires a family and its actual package header");
		validateIdentityFloor(family,PODSUM_FORMULA_VERSION.equals(header.formulaVersion) ? 0 : 30);
		require(family.members==0 || family.cosineCalibration==FamilyReference.CosineCalibration.ENABLED ||
			cosineStateSchema(header.schema),"Unavailable cosine gates require an explicit cosine-state reference schema");
	}

	/** A data record has no metric; reject legacy under-floor gates before publishing or using that package. */
	private static void validateIdentityFloor(FamilyReference family,float floor){
		if(family.members>0 && family.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED){
			require(family.identityUpper>=Math.max(family.identityLower,floor),
				"Identity acceptance must preserve the package formula floor and member lower: "+family.id+" floor="+floor);
		}
	}

	private static ByteBuilder appendFiveLines(FamilyReference f,ByteBuilder out,boolean explicitAlignment){
		return appendFiveLines(f,out,explicitAlignment,false);
	}
	private static ByteBuilder appendFiveLines(FamilyReference f,ByteBuilder out,boolean explicitAlignment,
			boolean explicitCosine){
		require(f!=null && out!=null,"Missing family/output");
		require(f.members==0 || f.explicitAlignmentCalibration==explicitAlignment,
			"Reference alignment-state row disagrees with package header: "+f.id);
		require(f.members==0 || f.explicitCosineCalibration==explicitCosine,
			"Reference cosine-state row disagrees with package header: "+f.id);
		out.append("#family").tab().append(f.id).tab().append(f.rank).tab().append(f.members).tab()
			.append(f.residues).tab().append(f.validWords).nl();
		if(f.members==0){return out.append("NA\nNA\nNA\nNA\n");}
		FamilyGateCodec.appendLower(out,f.cosineLower).tab(); FamilyGateCodec.appendLower(out,f.identityLower).tab();
		FamilyGateCodec.appendLower(out,f.blosumLower).tab(); FamilyGateCodec.appendCosineAccept(out,f.cosineAccept).tab();
		if(explicitCosine){out.append(f.cosineCalibration.label).tab();}
		FamilyGateCodec.appendUpper(out,f.identityUpper).tab();
		FamilyGateCodec.appendFinalBlosum(out,f.blosumFinal).tab().append(f.scalarMask);
		if(explicitAlignment){out.tab().append(f.alignmentCalibration.label);}
		for(double bound:f.scalarBounds){out.tab().append(Double.toString(bound));} out.nl();
		out.append(f.consensusRaw).nl();
		for(int i=0;i<f.ddl.length;i++){if(i>0){out.tab();} out.appendA48((long)f.ddl[i]);} out.nl();
		for(int i=0;i<f.spectrum.length;i++){if(i>0){out.tab();} out.appendFloatA48(f.spectrum[i]);}
		return out.nl();
	}

	private static ByteBuilder appendFiveLinesScaled(FamilyReference f,ByteBuilder out,Header header){
		require(f!=null && out!=null && header!=null && header.scales!=null,"Missing scaled family/header/output");
		out.append("#family").tab().append(f.id).tab().append(f.rank).tab().append(f.members).tab()
			.append(f.residues).tab().append(f.validWords).nl();
		if(f.members==0){return out.append("NA\nNA\nNA\nNA\n");}
		final boolean alignActive=f.alignmentCalibration==FamilyReference.AlignmentCalibration.ENABLED,
			cosineActive=f.cosineCalibration==FamilyReference.CosineCalibration.ENABLED;
		header.scales.append(out,0,f.cosineLower,ROUND_DOWN,true).tab();
		header.scales.append(out,1,f.identityLower,ROUND_DOWN,alignActive).tab();
		header.scales.append(out,2,f.blosumLower,ROUND_DOWN,alignActive).tab();
		header.scales.append(out,3,f.cosineAccept,ROUND_UP,cosineActive).tab();
		out.append(f.cosineCalibration.label).tab();
		header.scales.append(out,4,f.identityUpper,ROUND_UP,alignActive).tab();
		header.scales.append(out,5,f.blosumFinal,ROUND_UP,alignActive).tab().append(f.scalarMask);
		out.tab().append(f.alignmentCalibration.label);
		for(int i=0;i<f.scalarBounds.length;i++){
			out.tab();
			header.scales.append(out,FIRST_SCALAR_SCALE+i,f.scalarBounds[i],
				(i&1)==0 ? ROUND_DOWN : ROUND_UP,(f.scalarMask&(1<<(i/2)))!=0);
		}
		out.nl();
		out.append(f.consensusRaw).nl();
		for(int i=0;i<f.ddl.length;i++){if(i>0){out.tab();} out.appendA48((long)f.ddl[i]);} out.nl();
		for(int i=0;i<f.spectrum.length;i++){
			if(i>0){out.tab();}
			header.scales.append(out,FIRST_SPECTRUM_SCALE+i,f.spectrum[i],ROUND_NEAREST,true);
		}
		return out.nl();
	}

	/** Header scales in field order, with a dot on the wire for inactive fields. */
	private static final class ScaleSet{
		ScaleSet(Scale[] scales_){
			require(scales_!=null,"Missing 24-bit reference scales");
			scales=scales_;
			for(Scale scale:scales){require(scale!=null,"Missing 24-bit reference scale");}
		}
		static ScaleSet parse(String text,int expected){
			require(text!=null && expected>0,"Missing 24-bit reference scale string");
			final Scale[] scales=new Scale[expected];
			int start=0;
			for(int i=0;i<expected;i++){
				final int end=text.indexOf('|',start)<0 ? text.length() : text.indexOf('|',start);
				require(end>start,"Empty 24-bit reference scale");
				final int comma=text.indexOf(',',start);
				if(comma>=0 && comma<end){
					require(comma>start && comma<end-1,"Invalid linear 24-bit reference scale");
					scales[i]=Scale.linear(parseHigh24(text,start,comma),parseHigh24(text,comma+1,end));
				}else{scales[i]=Scale.constant(parseHigh24(text,start,end));}
				start=end+1;
			}
			require(start==text.length()+1,"Wrong number of 24-bit reference scales");
			return new ScaleSet(scales);
		}
		void validate(int spectrumWidth){
			require(spectrumWidth==MONOMER_WIDTH && scales.length==scaledFieldCount(spectrumWidth),
				"Scaled 24-bit references require six gates, ten scalar bounds and twenty monomer scales");
		}
		float parseFloat(LineParser1 lp,int term,int field,boolean active){
			return (float)parseDouble(lp,term,field,active);
		}
		double parseDouble(LineParser1 lp,int term,int field,boolean active){
			require(field>=0 && field<scales.length,"24-bit reference scale index out of range");
			final Scale scale=scales[field];
			if(!active){
				require(lp.termEquals(".",term),"Inactive 24-bit reference fields must omit payloads");
				return 0;
			}
			return scale.parse(lp,term);
		}
		ByteBuilder append(ByteBuilder out,int field,double value,int direction,boolean active){
			require(field>=0 && field<scales.length,"24-bit reference scale index out of range");
			if(!active){return out.append('.');}
			return scales[field].append(out,value,direction,field<FIRST_SCALAR_SCALE || field>=FIRST_SPECTRUM_SCALE);
		}
		@Override
		public String toString(){
			final StringBuilder sb=new StringBuilder(scales.length*10);
			for(int i=0;i<scales.length;i++){
				if(i>0){sb.append('|');}
				scales[i].appendTo(sb);
			}
			return sb.toString();
		}
		private final Scale[] scales;
	}

	/** Decodes a header constant or a linear grid indexed by an unsigned 24-bit row code. */
	private static final class Scale{
		static Scale constant(final int bits){return new Scale(true,bits,decodeHigh24(bits),0,0,0,0);}
		static Scale linear(final int baseBits,final int stepBits){
			final float base=decodeHigh24(baseBits), step=decodeHigh24(stepBits);
			require(Float.isFinite(base) && Float.isFinite(step) && step>0,"Invalid linear 24-bit reference scale");
			return new Scale(false,0,0,baseBits,base,stepBits,step);
		}
		private Scale(boolean constant_,int constantBits_,float constantValue_,int baseBits_,float base_,
				int stepBits_,float step_){
			constant=constant_;
			constantBits=constantBits_;
			constantValue=constantValue_;
			baseBits=baseBits_;
			base=base_;
			stepBits=stepBits_;
			step=step_;
		}
		double parse(LineParser1 lp,int term){
			if(constant){
				require(lp.termEquals(".",term),"Constant 24-bit reference fields must omit row payloads");
				return constantValue;
			}
			final long code=a48(lp,term,MAX_UNSIGNED24);
			return (double)base+(double)code*(double)step;
		}
		ByteBuilder append(ByteBuilder out,double value,int direction,boolean narrowed){
			if(constant){
				validateDecoded(value,direction,constantValue);
				return out.append('.');
			}
			final int code=encode(value,direction,narrowed);
			return out.appendA48(code);
		}
		void appendTo(StringBuilder sb){
			appendA48(sb,constant ? constantBits : baseBits);
			if(!constant){
				sb.append(',');
				appendA48(sb,stepBits);
			}
		}
		private int encode(double value,int direction,boolean narrowed){
			require(Double.isFinite(value),"Scaled 24-bit reference payload cannot encode a nonfinite value");
			long code;
			final double raw=(value-(double)base)/(double)step;
			if(direction==ROUND_DOWN){
				code=(long)Math.floor(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
				code=floorCode(code, value, narrowed);
			}else if(direction==ROUND_UP){
				code=(long)Math.ceil(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
				code=ceilCode(code, value, narrowed);
			}else{
				code=Math.round(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
			}
			final double decoded=decode(code,narrowed);
			validateDecoded(value,direction,decoded);
			return (int)code;
		}
		private static void validateDecoded(double value,int direction,double decoded){
			require(Double.isFinite(value),"Scaled 24-bit reference payload cannot encode a nonfinite value");
			require(Double.isFinite(decoded) && (direction==ROUND_NEAREST || (direction==ROUND_DOWN ?
				decoded<=value : decoded>=value)),
				"Scaled 24-bit reference payload cannot move outward with its finite scale");
		}
		/** Finds the last code at or below the source value in the reader's precision. */
		private long floorCode(long code,double value,boolean narrowed){
			if(decode(code,narrowed)>value){
				long low=0,high=code;
				while(low<high){
					final long mid=(low+high)>>>1;
					if(decode(mid,narrowed)<=value){low=mid+1;}else{high=mid;}
				}
				return low==0 ? 0 : low-1;
			}
			long low=code+1,high=MAX_UNSIGNED24+1;
			while(low<high){
				final long mid=(low+high)>>>1;
				if(decode(mid,narrowed)<=value){low=mid+1;}else{high=mid;}
			}
			return low-1;
		}
		/** Finds the first code at or above the source value in the reader's precision. */
		private long ceilCode(long code,double value,boolean narrowed){
			if(decode(code,narrowed)<value){
				long low=code+1,high=MAX_UNSIGNED24+1;
				while(low<high){
					final long mid=(low+high)>>>1;
					if(decode(mid,narrowed)<value){low=mid+1;}else{high=mid;}
				}
				return low>MAX_UNSIGNED24 ? MAX_UNSIGNED24 : low;
			}
			long low=0,high=code;
			while(low<high){
				final long mid=(low+high)>>>1;
				if(decode(mid,narrowed)<value){low=mid+1;}else{high=mid;}
			}
			return low;
		}
		private double decode(long code){return (double)base+(double)code*(double)step;}
		private double decode(long code,boolean narrowed){
			final double value=decode(code);
			return narrowed ? (float)value : value;
		}
		private final boolean constant;
		private final int constantBits,baseBits,stepBits;
		private final float constantValue,base,step;
	}

	private static final class ScaleAccumulator{
		static ScaleAccumulator[] array(int length){
			final ScaleAccumulator[] acc=new ScaleAccumulator[length];
			for(int i=0;i<acc.length;i++){acc[i]=new ScaleAccumulator();}
			return acc;
		}
		void add(double value){
			require(Double.isFinite(value) && value<=Float.MAX_VALUE && value>=-Float.MAX_VALUE,
				"24-bit reference scale cannot represent a finite field");
			if(!seen){
				min=max=value;
				seen=true;
			}else{
				min=Math.min(min,value);
				max=Math.max(max,value);
			}
		}
		Scale toScale(int direction){
			if(!seen){return Scale.constant(high24Nearest(0));}
			if(min==max){
				final int bits=high24(min,direction);
				if(direction!=ROUND_NEAREST || (double)decodeHigh24(bits)==min){return Scale.constant(bits);}
				return singletonScale(min);
			}
			final int baseBits=high24Floor(min);
			final float base=decodeHigh24(baseBits);
			int stepBits=high24Ceil((max-(double)base)/(double)MAX_UNSIGNED24);
			while((double)base+(double)MAX_UNSIGNED24*(double)decodeHigh24(stepBits)<max){
				stepBits=nextHigherHigh24(stepBits);
			}
			return Scale.linear(baseBits,stepBits);
		}
		private boolean seen;
		private double min,max;
	}

	private static Scale singletonScale(final double value){
		final int baseBits=high24Floor(value);
		final float base=decodeHigh24(baseBits);
		final int stepBits=high24Ceil((value-(double)base)/(double)MAX_UNSIGNED24);
		return Scale.linear(baseBits,stepBits);
	}

	private static int high24(double value,int direction){
		return direction==ROUND_DOWN ? high24Floor(value) : direction==ROUND_UP ? high24Ceil(value) : high24Nearest(value);
	}
	private static int high24Floor(double value){
		require(Double.isFinite(value) && value>=-Float.MAX_VALUE && value<=Float.MAX_VALUE,
			"24-bit reference floor is outside finite float32 range");
		if(value==0){return 0;}
		float f=(float)value;
		if((double)f>value){f=Math.nextDown(f);}
		int bits=Float.floatToRawIntBits(f)>>>8;
		while(decodeHigh24(bits)>value){bits=nextLowerHigh24(bits);}
		while(Float.isFinite(decodeHigh24(nextHigherHigh24(bits))) && decodeHigh24(nextHigherHigh24(bits))<=value){
			bits=nextHigherHigh24(bits);
		}
		require(Float.isFinite(decodeHigh24(bits)),"24-bit reference floor cannot be represented by a finite outward value");
		return bits;
	}
	private static int high24Ceil(double value){
		require(Double.isFinite(value) && value>=-Float.MAX_VALUE && value<=Float.MAX_VALUE,
			"24-bit reference ceiling is outside finite float32 range");
		if(value==0){return 0;}
		float f=(float)value;
		if((double)f<value){f=Math.nextUp(f);}
		int bits=Float.floatToRawIntBits(f)>>>8;
		while(decodeHigh24(bits)<value){bits=nextHigherHigh24(bits);}
		while(Float.isFinite(decodeHigh24(nextLowerHigh24(bits))) && decodeHigh24(nextLowerHigh24(bits))>=value){
			bits=nextLowerHigh24(bits);
		}
		require(Float.isFinite(decodeHigh24(bits)),"24-bit reference ceiling cannot be represented by a finite outward value");
		return bits;
	}
	private static int high24Nearest(double value){
		int best=0; double delta=Double.POSITIVE_INFINITY;
		try{
			final int floor=high24Floor(value);
			best=floor; delta=Math.abs((double)decodeHigh24(floor)-value);
		}catch(IllegalArgumentException ignored){}
		try{
			final int ceil=high24Ceil(value);
			final double ceilDelta=Math.abs((double)decodeHigh24(ceil)-value);
			if(ceilDelta<delta){best=ceil; delta=ceilDelta;}
		}catch(IllegalArgumentException ignored){}
		require(delta<Double.POSITIVE_INFINITY,"24-bit reference nearest cannot be represented by a finite value");
		return best;
	}
	private static int nextHigherHigh24(final int bits){return (bits&0x800000)==0 ? bits+1 : bits-1;}
	private static int nextLowerHigh24(final int bits){return (bits&0x800000)==0 ? bits-1 : bits+1;}
	/** Decodes the stored high 24 bits as a float with the low eight bits set to zero. */
	private static float decodeHigh24(final int bits){return Float.intBitsToFloat(bits<<8);}
	private static int parseHigh24(String text,int start,int end){
		require(end>start && end-start<=4,"A 24-bit A48 scale token needs one to four symbols");
		require(end-start==1 || text.charAt(start)!='0',"Noncanonical 24-bit A48 scale token");
		int bits=0;
		for(int i=start;i<end;i++){
			final int symbol=text.charAt(i)-48;
			require(symbol>=0 && symbol<=63,"Invalid 24-bit A48 scale symbol");
			bits=(bits<<6)|symbol;
		}
		require(bits<=MAX_UNSIGNED24 && Float.isFinite(decodeHigh24(bits)),"Invalid 24-bit A48 scale float");
		return bits;
	}
	private static void appendA48(StringBuilder sb,int value){
		require(value>=0 && value<=MAX_UNSIGNED24,"24-bit A48 scale value out of range");
		if(value==0){sb.append('0'); return;}
		final int highBit=31-Integer.numberOfLeadingZeros(value), symbols=highBit/6+1;
		for(int shift=(symbols-1)*6;shift>=0;shift-=6){sb.append((char)(48+((value>>shift)&0x3F)));}
	}

	private static double finiteDouble(LineParser1 lp,int term){
		// Preserve exact decimal-double roundtrips, including exponent notation;
		// Parse's fast decimal path does not support exponents.
		final double value=Double.parseDouble(lp.parseString(term));
		require(Double.isFinite(value),"Scalar fields must be finite decimal doubles"); return value;
	}
	private static long a48(LineParser1 lp,int term,long max){
		final int length=lp.setBounds(term),start=lp.a(); final byte[] line=lp.line();
		require(length>0 && length<=6 && (length==1 || line[start]!='0'),"Noncanonical A48 token");
		for(int i=start;i<lp.b();i++){require(line[i]>=48 && line[i]<=111,"Invalid A48 alphabet");}
		final long value=lp.parseLongA48(term); require(value>=0 && value<=max,"A48 value exceeds field range"); return value;
	}
	private static int integer(LineParser1 lp,int term){
		final long x=nonnegativeLong(lp,term);
		require(x<=Integer.MAX_VALUE,"Reference integer overflow");
		return (int)x;
	}
	private static FamilyReference.AlignmentCalibration alignmentCalibration(LineParser1 lp,int term){
		if(lp.termEquals(FamilyReference.AlignmentCalibration.ENABLED.label,term)){
			return FamilyReference.AlignmentCalibration.ENABLED;
		}
		if(lp.termEquals(FamilyReference.AlignmentCalibration.UNAVAILABLE.label,term)){
			return FamilyReference.AlignmentCalibration.UNAVAILABLE;
		}
		throw new IllegalArgumentException("Unknown alignment calibration availability");
	}
	private static FamilyReference.CosineCalibration cosineCalibration(LineParser1 lp,int term){
		if(lp.termEquals(FamilyReference.CosineCalibration.ENABLED.label,term)){
			return FamilyReference.CosineCalibration.ENABLED;
		}
		if(lp.termEquals(FamilyReference.CosineCalibration.UNAVAILABLE.label,term)){
			return FamilyReference.CosineCalibration.UNAVAILABLE;
		}
		throw new IllegalArgumentException("Unknown cosine calibration availability");
	}
	private static long nonnegativeLong(LineParser1 lp,int term){
		final long x=signedLong(lp,term);
		require(x>=0,"Negative reference count/rank");
		return x;
	}
	private static long signedLong(LineParser1 lp,int term){
		final int length=lp.setBounds(term); require(length>0,"Empty decimal integer");
		final byte[] bytes=lp.line(); int pos=lp.a(); final boolean negative=bytes[pos]=='-'; if(negative){pos++;}
		require(pos<lp.b(),"Missing decimal digits");
		long value=0; final long limit=negative ? Long.MIN_VALUE : -Long.MAX_VALUE;
		for(;pos<lp.b();pos++){
			final int digit=bytes[pos]-'0';
			require(digit>=0 && digit<=9 && value>=limit/10,"Invalid or overflowing decimal integer");
			value*=10; require(value>=limit+digit,"Decimal integer overflow"); value-=digit;
		}
		return negative ? value : -value;
	}
	private static void require(boolean condition,String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}
}
