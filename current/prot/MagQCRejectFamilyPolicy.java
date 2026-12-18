package prot;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.HashMap;
import java.util.Map;

import fileIO.ByteFile;
import parse.LineParser1;

/**
 * Loads permanent family exemptions and the input transform fitted on retained training rows.
 *
 * Loading maps each permanent ID into the active roster. The scaler uses model
 * input column order.
 *
 * @author Collei
 */
public final class MagQCRejectFamilyPolicy{
	private static final String SCALE_HEADER="column\tmean\tinverse_sample_sd";
	private static final byte[] EXEMPT_HEADER="family_id".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] SCALE_HEADER_BYTES=SCALE_HEADER.getBytes(StandardCharsets.US_ASCII);

	/**
	 * Loads an ASCII table with a {@code family_id} header and one permanent
	 * integer ID per row. Both the active roster and the exemption rows must
	 * have unique IDs. Every exempt ID must occur in the active roster.
	 * @param path Exemption table to read
	 * @param familyIds Active permanent IDs in current rank order
	 * @return Caller-owned exemption flags indexed by active rank
	 * @throws IllegalArgumentException If an ID, row or header is invalid
	 */
	public static boolean[] load(Path path, int[] familyIds) throws IOException{
		final Map<Integer, Integer> ranks=new HashMap<>();
		for(int rank=0; rank<familyIds.length; rank++){
			require(ranks.put(familyIds[rank], rank)==null, "Repeated active family "+familyIds[rank]);
		}
		final boolean[] exempt=new boolean[familyIds.length];
		final ByteFile reader=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t');
		try{
			require(Arrays.equals(EXEMPT_HEADER, reader.nextLine()), "Expected family_id header in "+path);
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				parser.set(line);
				require(parser.terms()==1, "Expected one exempt family field in "+path);
				// Checked parsing prevents an overflowing ID from aliasing another family.
				final int familyId=Integer.parseInt(parser.parseString(0));
				final Integer rank=ranks.get(familyId);
				require(rank!=null && !exempt[rank], "Unknown or repeated exempt family "+familyId+" in "+path);
				exempt[rank]=true;
			}
		}finally{
			require(!reader.close(), "Failed closing reject exemptions "+path);
		}
		return exempt;
	}

	/** Fitted means and inverse sample standard deviations in model column order. Application reads these statistics. */
	public static final class Scaler{
		private final double[] mean, inverseSd;

		private Scaler(int width){
			mean=new double[width];
			inverseSd=new double[width];
		}

		/**
		 * Reads the tab-separated {@code column}, {@code mean}, and {@code inverse_sample_sd}
		 * table. It must contain exactly one row per column in zero-based order,
		 * with a finite mean and a finite positive inverse scale.
		 * @param file Fitted scaler table to read
		 * @param width Number of inputs in the bound model
		 * @return Scaler owning the loaded values
		 * @throws IllegalArgumentException If the header, row count, order or fitted values are invalid
		 */
		public static Scaler load(Path file, int width) throws IOException{
			final ByteFile reader=ByteFile.makeByteFile1(file.toString(), false);
			final LineParser1 parser=new LineParser1('\t');
			final Scaler scaler=new Scaler(width);
			try{
				require(Arrays.equals(SCALE_HEADER_BYTES, reader.nextLine()), "Invalid input scaler "+file);
				for(int col=0; col<width; col++){
					final byte[] line=reader.nextLine();
					require(line!=null, "Invalid input scaler "+file);
					parser.set(line);
					require(parser.terms()==3 && Integer.parseInt(parser.parseString(0))==col, "Invalid scaler column "+col);
					scaler.mean[col]=Double.parseDouble(parser.parseString(1));
					scaler.inverseSd[col]=Double.parseDouble(parser.parseString(2));
					require(Double.isFinite(scaler.mean[col]) && Double.isFinite(scaler.inverseSd[col])
							&& scaler.inverseSd[col]>0, "Invalid scaler values at column "+col);
				}
				require(reader.nextLine()==null, "Invalid input scaler "+file);
			}finally{
				require(!reader.close(), "Failed closing input scaler "+file);
			}
			return scaler;
		}

		/**
		 * Updates the first fitted-width entries of the caller's array with
		 * {@code (value - mean) * inverseSd}, evaluated in double precision
		 * and stored as float.
		 * @param values Caller-owned input array with at least the fitted width
		 */
		public void apply(float[] values){
			for(int col=0; col<mean.length; col++){
				values[col]=(float)((values[col]-mean[col])*inverseSd[col]);
			}
		}
	}

	/**
	 * Fits the scaler from the training rows using sample variance. Constant
	 * columns get inverse scale one. Writes the scaler first, then applies
	 * it to the training and monitor rows in separate output files. Both
	 * input files require a matching {@code #dims} header and one binary
	 * label per row. A failure can leave the scaler or partial output files.
	 * @param args Width, training TSV, monitor TSV, scaler output TSV and fresh
	 *       scaled-output directory, in that order
	 * @throws IOException If a file or output directory cannot be read or written
	 */
	public static void main(String[] args) throws IOException{
		require(args.length==5, "Use width train.tsv monitor.tsv scaler.tsv scaled_output_directory");
		final int width=Integer.parseInt(args[0]);
		final Path train=Paths.get(args[1]), monitor=Paths.get(args[2]), scale=Paths.get(args[3]);
		final Scaler scaler=new Scaler(width);
		final double[] m2=new double[width];
		final String dims="#dims\t"+width+"\t1";
		long count=0;
		try(BufferedReader in=Files.newBufferedReader(train, StandardCharsets.US_ASCII)){
			require(dims.equals(in.readLine()), "Fitting width mismatch in "+train);
			for(String line; (line=in.readLine())!=null;){
				final String[] fields=line.split("\t", -1);
				require(fields.length==width+1, "Wrong fitting row width in "+train);
				count++;
				for(int col=0; col<width; col++){
					final float value=Float.parseFloat(fields[col]);
					require(Float.isFinite(value), "Non-finite fitting value at column "+col);
					final double delta=value-scaler.mean[col];
					scaler.mean[col]+=delta/count;
					m2[col]+=delta*(value-scaler.mean[col]);
				}
			}
		}
		require(count>1, "Too few retained rows to fit scaler");
		try(BufferedWriter out=Files.newBufferedWriter(scale, StandardCharsets.US_ASCII)){
			out.write(SCALE_HEADER);
			out.newLine();
			for(int col=0; col<width; col++){
				scaler.inverseSd[col]=m2[col]>0 ? Math.sqrt((count-1)/m2[col]) : 1;
				out.write(col+"\t"+scaler.mean[col]+"\t"+scaler.inverseSd[col]);
				out.newLine();
			}
		}
		final Path out=Files.createDirectory(Paths.get(args[4]));
		transform(train, out.resolve("train.tsv"), dims, scaler);
		transform(monitor, out.resolve("monitor.tsv"), dims, scaler);
		System.out.println("scaler_fit_rows\t"+count);
	}

	/** Applies one fitted scaler in input order and writes each original binary label. */
	private static void transform(Path input, Path output, String dims, Scaler scaler) throws IOException{
		final float[] values=new float[scaler.mean.length];
		try(BufferedReader in=Files.newBufferedReader(input, StandardCharsets.US_ASCII);
				BufferedWriter out=Files.newBufferedWriter(output, StandardCharsets.US_ASCII)){
			require(dims.equals(in.readLine()), "Input width mismatch in "+input);
			out.write(dims);
			out.newLine();
			for(String line; (line=in.readLine())!=null;){
				final String[] fields=line.split("\t", -1);
				require(fields.length==values.length+1, "Wrong row width in "+input);
				for(int col=0; col<values.length; col++){values[col]=Float.parseFloat(fields[col]);}
				scaler.apply(values);
				for(float value : values){
					require(Float.isFinite(value), "Non-finite scaled input in "+input);
					out.write(Float.toString(value));
					out.write('\t');
				}
				require(fields[values.length].equals("0") || fields[values.length].equals("1"),
						"Invalid row label in "+input);
				out.write(fields[values.length]);
				out.newLine();
			}
		}
	}

	private static void require(boolean condition, String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}
}
