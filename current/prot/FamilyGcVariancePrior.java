package prot;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Objects;

import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteFile;
import parse.LineParser1;
import parse.Parse;
import structures.DoubleList;

/** Immutable variance table or separable SD factors shared by GC policy consumers.
 * Knots may come from pooled empirical bins or separately supplied factor files.
 * This class interpolates the supplied values; it never fits, smooths, or selects
 * families. The physical support interval is distinct from the outer knot means.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyGcVariancePrior{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Copies a versioned table, retaining its derivation label without inferring biology. */
	public FamilyGcVariancePrior(final String id_, final String derivation_,
			final int minimumAa_, final int maximumAa_,
			final double[] lengths_, final double[] variances_){
		require(token(id_) && token(derivation_), "Prior identity and derivation must be nonempty printable ASCII table tokens");
		require(minimumAa_>0 && maximumAa_>=minimumAa_, "Prior support must name a positive coding interval");
		require(lengths_!=null && variances_!=null && lengths_.length>0 && lengths_.length==variances_.length,
			"A variance prior requires paired nonempty length/variance knots");
		id=id_; derivation=derivation_; minimumAa=minimumAa_; maximumAa=maximumAa_;
		lengths=lengths_.clone(); variances=variances_.clone(); surface=null;
		shortFactors=tailFactors=null;
		for(int i=0; i<lengths.length; i++){
			require(Double.isFinite(lengths[i]) && lengths[i]>=minimumAa && lengths[i]<=maximumAa &&
				(i==0 || lengths[i]>lengths[i-1]),
				"Prior knot lengths must increase strictly inside the declared support interval");
			require(Double.isFinite(variances[i]) && variances[i]>=0 && variances[i]<=.5+1e-12,
				"Prior sample variances of GC fractions in [0,1] lie in [0,0.5], not SD or percentage units");
		}
	}

	/** Distinct SD representation; old variance knots keep their original arithmetic and bytes. */
	public static FamilyGcVariancePrior separable(final String id, final String derivation,
			final SdSurface surface){
		return new FamilyGcVariancePrior(id, derivation, surface, null, null);
	}

	/** The versioned surface separates SHORT support from the exact length100 curve. */
	private FamilyGcVariancePrior(final String id_, final String derivation_, final SdSurface surface_,
			final Path shortFactors_, final Path tailFactors_){
		require(token(id_) && token(derivation_) && surface_!=null,
			"A separable prior needs printable identity/derivation and complete SD factors");
		id=id_; derivation=derivation_; surface=surface_;
		minimumAa=40; maximumAa=100;
		lengths=variances=null;
		shortFactors=shortFactors_; tailFactors=tailFactors_;
	}

	/** Loads the two supplied plaintext factors once; levels and GC coordinates are
	 * percentage points in the files and fractions in memory. Shape is dimensionless.
	 * The caller retains the same tracker through its final input-stability check.
	 */
	public static FamilyGcVariancePrior readFactors(final String id, final String derivation,
			final Path shortPath, final Path tailPath, final double floor, final StructuralInputs tracked)throws IOException{
		require(tracked!=null, "Factor loading needs the caller's input-stability tracker");
		final Path shortFile=tracked.track(shortPath), tailFile=tracked.track(tailPath);
		require(!shortFile.equals(tailFile) && token(shortFile.toString()) && token(tailFile.toString()),
			"SHORT and TAILS factors require distinct printable file paths");
		final Curve[] shortCurves=readFactors(shortFile, false), tailCurves=readFactors(tailFile, true);
		final SdSurface surface=new SdSurface(shortCurves[0], shortCurves[1], tailCurves[0], floor);
		tracked.verify();
		return new FamilyGcVariancePrior(id, derivation, surface, shortFile, tailFile);
	}

	/** Exact column names and row kinds define the external factor schema. Values
	 * are already smoothed by the producer; runtime never refits or smooths again.
	 */
	private static Curve[] readFactors(final Path path, final boolean tails){
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t');
		final DoubleList[] coordinates={new DoubleList(), new DoubleList()};
		final DoubleList[] values={new DoubleList(), new DoubleList()};
		boolean header=false;
		try{
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				if(line.length==0 || line[0]=='#'){continue;}
				if(!header){
					require(Arrays.equals(line, FACTOR_COLUMNS), "Unsupported GC factor columns: "+path);
					header=true; continue;
				}
				parser.set(line);
				require(parser.terms()==6, "Each GC factor row requires six declared columns: "+path);
				final boolean shape=parser.termEquals("length_shape", 0);
				require(tails ? parser.termEquals("tails_gc", 0) : shape || parser.termEquals("short_gc", 0),
					"GC factor row kind differs from its SHORT/TAILS file: "+path);
				final double low=number(parser, 1), centre=number(parser, 2);
				final double raw=number(parser, 4), smoothed=number(parser, 5);
				final long families=parser.parseLong(3);
				require(families>=20 && low>=0 && low<=centre && centre<=(shape ? 99 : 100) &&
					(!shape || low>=40) && raw>=0 && smoothed>=0,
					"GC factors require supported bins (at least20 families), valid coordinates and nonnegative SD/shape: "+path);
				final int group=shape || tails ? 0 : 1;
				coordinates[group].add(shape ? centre : centre/100);
				values[group].add(shape ? smoothed : smoothed/100);
			}
		}finally{require(!input.close(), "Could not completely read GC factors: "+path);}
		require(header, "GC factor file has no declared columns: "+path);
		final Curve[] result=new Curve[tails ? 1 : 2];
		for(int i=0; i<result.length; i++){
			result[i]=new Curve(coordinates[i].toArray(), values[i].toArray());
		}
		return result;
	}

	/** Preserve decimal precision and reject missing/nonfinite values before interpolation. */
	private static double number(final LineParser1 parser, final int field){
		assert(field>0 && field<parser.terms()) : "Factor row shape is checked before numeric conversion";
		parser.setBounds(field);
		final double value=Parse.parseDoubleSlow(parser.line(), parser.a(), parser.b());
		require(Double.isFinite(value), "GC factor coordinates and values must be finite");
		return value;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Evaluation          ----------------*/
	/*--------------------------------------------------------------*/

	/** Evaluates one supplied table; endpoint behavior is explicit and independent of bin width. */
	public double variance(final double length, final Endpoints endpoints){
		require(surface==null, "A length-by-GC surface requires measured family mean GC");
		require(Double.isFinite(length) && length>=minimumAa && length<=maximumAa,
			"Family mean length must remain within the prior's declared coding interval");
		require(endpoints!=null, "Prior evaluation requires an explicit endpoint policy");
		final int last=lengths.length-1;
		if(length<lengths[0]){return outside(length, 0, endpoints);}
		if(length>lengths[last]){return outside(length, last, endpoints);}
		final int found=Arrays.binarySearch(lengths, length);
		if(found>=0){return variances[found];}
		final int upper=-found-1;
		return between(length, upper-1, upper);
	}

	/** Evaluates fraction-SD first and squares once at the shared variance-blend boundary. */
	public double variance(final double length, final double meanGc, final Endpoints endpoints){
		require(Double.isFinite(meanGc) && meanGc>=0 && meanGc<=1,
			"The prior GC coordinate must be a measured family mean fraction in [0,1]");
		if(surface==null){return variance(length, endpoints);}
		require(endpoints==Endpoints.CLAMP, "Separable SD surfaces require supported-knot clamping");
		final double sd=surface.sd(length, meanGc);
		return sd*sd;
	}

	/** Clamping, rejection, and linear continuation are policies, never hidden fallbacks. */
	private double outside(final double length, final int edge, final Endpoints endpoints){
		assert(edge==0 || edge==lengths.length-1) : "Endpoint evaluation must use an outer knot";
		if(endpoints==Endpoints.CLAMP){return variances[edge];}
		require(endpoints==Endpoints.LINEAR,
			"Family mean length lies outside the knot means under the rejecting endpoint policy");
		require(lengths.length>=2, "Linear continuation needs two knots; a singleton table has no slope");
		return edge==0 ? between(length, 0, 1) : between(length, edge-1, edge);
	}

	/** Linear arithmetic preserves exact knot values through variance's explicit equality branch. */
	private double between(final double length, final int lower, final int upper){
		assert(lower>=0 && upper==lower+1 && upper<lengths.length) :
			"Interpolation and continuation require adjacent ordered knot indices";
		final double fraction=(length-lengths[lower])/(lengths[upper]-lengths[lower]);
		final double value=variances[lower]+fraction*(variances[upper]-variances[lower]);
		require(Double.isFinite(value) && value>=0 && value<=.5+1e-12,
			"The selected endpoint continuation must not produce an invalid GC variance");
		return value;
	}

	/** Full table identity prevents an unchanged label from concealing swapped values. */
	public boolean same(final FamilyGcVariancePrior other){
		return this==other || other!=null && id.equals(other.id) && derivation.equals(other.derivation) &&
			minimumAa==other.minimumAa && maximumAa==other.maximumAa &&
			Objects.equals(shortFactors, other.shortFactors) && Objects.equals(tailFactors, other.tailFactors) &&
			(surface==other.surface || surface!=null && surface.same(other.surface)) &&
			Arrays.equals(lengths, other.lengths) && Arrays.equals(variances, other.variances);
	}

	/** Table writers borrow primitive values, never mutable backing arrays. */
	public int knots(){require(surface==null, "An SD surface has factors rather than variance knots"); return lengths.length;}
	/** Returns the actual mean length of an explicitly indexed knot. */
	public double lengthAt(final int index){checkIndex(index); return lengths[index];}
	/** Returns the supplied variance, without converting it to SD. */
	public double varianceAt(final int index){checkIndex(index); return variances[index];}

	/*--------------------------------------------------------------*/
	/*----------------            Checks            ----------------*/
	/*--------------------------------------------------------------*/

	/** Out-of-range indices indicate a table-reader/writer contract error. */
	private void checkIndex(final int index){
		require(surface==null && index>=0 && index<lengths.length, "Prior knot index is outside the immutable table");
	}

	/*--------------------------------------------------------------*/
	/*----------------       Separable SD model      ----------------*/
	/*--------------------------------------------------------------*/

	/** Immutable linear factor over explicitly stored knots. Its interval continuously
	 * spans interior gaps; outside coordinates clamp to the nearest supported knot.
	 * Fitting, normalization and smoothing belong to the builder, not candidate scoring.
	 */
	public static final class Curve{

		/** Copies finite strictly ordered coordinates and nonnegative factor values. */
		public Curve(final double[] coordinates, final double[] values){
			require(coordinates!=null && values!=null && coordinates.length>0 && coordinates.length==values.length,
				"A surface factor requires paired nonempty coordinates and values");
			x=coordinates.clone(); y=values.clone();
			for(int i=0; i<x.length; i++){
				require(Double.isFinite(x[i]) && (i==0 || x[i]>x[i-1]) && Double.isFinite(y[i]) && y[i]>=0,
					"Surface knots must be finite and strictly ordered with nonnegative factor values");
			}
		}

		/** Uses only explicit supported knots, with exact equality at an observed knot. */
		public double at(final double coordinate){
			require(Double.isFinite(coordinate), "Surface interpolation requires a finite coordinate");
			if(coordinate<=x[0]){return y[0];}
			final int last=x.length-1;
			if(coordinate>=x[last]){return y[last];}
			final int found=Arrays.binarySearch(x, coordinate);
			if(found>=0){return y[found];}
			final int upper=-found-1, lower=upper-1;
			assert(lower>=0 && upper<x.length) : "Clamped endpoints leave only adjacent interior knots";
			final double fraction=(coordinate-x[lower])/(x[upper]-x[lower]);
			return y[lower]+fraction*(y[upper]-y[lower]);
		}

		/** Number of explicit supported knots. */
		public int size(){return x.length;}
		/** Borrow one coordinate without exposing a mutable backing array. */
		public double coordinateAt(final int i){checkIndex(i); return x[i];}
		/** Borrow one supplied factor value without changing its units. */
		public double valueAt(final int i){checkIndex(i); return y[i];}

		/** Full factor identity includes every support coordinate and value. */
		public boolean same(final Curve other){
			return this==other || other!=null && Arrays.equals(x, other.x) && Arrays.equals(y, other.y);
		}

		/** Accessors accept only indices inside the immutable paired arrays. */
		private void checkIndex(final int i){
			require(i>=0 && i<x.length, "Surface factor index is outside its immutable knots");
		}
		private final double[] x, y;
	}

	/** Fraction-SD surface with independent SHORT and exact length100 components.
	 * A floor constrains the prior only, never a well-measured family's blended SD.
	 */
	public static final class SdSurface{

		/** Stores complete factors; the builder supplies normalized shape and fitted levels. */
		public SdSurface(final Curve lengthShape_, final Curve shortLevel_, final Curve tailLevel_,
				final double floor_){
			require(lengthShape_!=null && shortLevel_!=null && tailLevel_!=null,
				"A separable prior requires SHORT length/GC factors and a separate length100 GC curve");
			require(Double.isFinite(floor_) && floor_>0 && floor_*floor_<=.5,
				"The positive SD floor must be in fraction units with variance at most one half");
			final double shapeMax=checkCurve(lengthShape_, 40, 99);
			final double shortMax=checkCurve(shortLevel_, 0, 1);
			final double tailMax=checkCurve(tailLevel_, 0, 1);
			final double maximum=Math.max(shapeMax*shortMax, tailMax);
			require(Double.isFinite(maximum) && maximum*maximum<=.5+1e-12,
				"Every clamped/interpolated surface SD must produce a valid GC sample variance");
			lengthShape=lengthShape_; shortLevel=shortLevel_; tailLevel=tailLevel_; floor=floor_;
		}

		/**
		 * SHORT is continuous40..99; no interpolation bridges to the distinct length100 model.
		 * Multiplies the length and GC factors over SHORT support. Length 100 uses its own
		 * GC curve; lengths strictly between 99 and 100 are rejected.
		 */
		public double sd(final double length, final double meanGc){
			require(Double.isFinite(length) && (length>=40 && length<=99 || length==100),
				"Surface length must be within SHORT40..99 or exactly100 for the tail curve");
			require(Double.isFinite(meanGc) && meanGc>=0 && meanGc<=1,
				"Surface GC must be a measured fraction in [0,1]");
			final double value=length==100 ? tailLevel.at(meanGc) : lengthShape.at(length)*shortLevel.at(meanGc);
			return Math.max(floor, value);
		}

		/** Validating rectangular bounds once avoids candidate-time population scans. */
		private static double checkCurve(final Curve curve, final double minimum, final double maximum){
			double largest=0;
			for(int i=0; i<curve.size(); i++){
				require(curve.coordinateAt(i)>=minimum && curve.coordinateAt(i)<=maximum,
					"Surface factor support differs from its declared coordinate");
				largest=Math.max(largest, curve.valueAt(i));
			}
			return largest;
		}

		/** A same-label table replacement must still compare factors, supports and floor. */
		public boolean same(final SdSurface other){
			return this==other || other!=null && Double.doubleToLongBits(floor)==Double.doubleToLongBits(other.floor) &&
				lengthShape.same(other.lengthShape) && shortLevel.same(other.shortLevel) && tailLevel.same(other.tailLevel);
		}
		public final Curve lengthShape, shortLevel, tailLevel;
		public final double floor;
	}
	private static boolean token(final String value){
		if(value==null || value.isEmpty()){return false;}
		for(int i=0; i<value.length(); i++){
			final char c=value.charAt(i);
			if(c<32 || c>126){return false;}
		}
		return true;
	}
	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}

	/*--------------------------------------------------------------*/
	/*----------------             State            ----------------*/
	/*--------------------------------------------------------------*/

	/** Endpoint choice applies beyond the outer knot means, not beyond physical support. */
	public enum Endpoints{CLAMP, REJECT, LINEAR}
	public final String id, derivation;
	public final int minimumAa, maximumAa;
	/** Null identifies the unchanged historical one-dimensional variance representation. */
	public final SdSurface surface;
	/** Explicit resource references for the small policy-file route; absent for in-memory fixtures. */
	public final Path shortFactors, tailFactors;
	private static final byte[] FACTOR_COLUMNS=("row\tbin_low\tbin_centre\tfamilies\tvalue_unsmoothed\tvalue_smoothed")
		.getBytes(StandardCharsets.US_ASCII);
	private final double[] lengths, variances;
}
