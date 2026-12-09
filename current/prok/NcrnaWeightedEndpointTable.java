package prok;

import fileIO.ByteFile;
import prok.NcrnaSignedEndpointErrors.Distribution;
import prok.NcrnaTextIO.Input;
import prok.NcrnaTextIO.Output;
import prok.RrnaPositionalKmerTable.Table;
import parse.LineParser1;
import parse.Parse;
import shared.Tools;
import structures.ByteBuilder;
import structures.DoubleList;
import structures.IntList;
import structures.LongList;
import structures.UnsignedFloat;

/** Optional exact signed-error background for an existing positional geometry.
 * The borrowed table still owns the correction radius and in-window counts.
 * Additional observed error offsets own dense primitive rows; overlapping rows
 * alias the borrowed table and are never counted twice. Count on one worker,
 * finish after the borrowed table, then share immutable scores/counts. Training
 * workers own separate leave-one-locus-out views. This changes no legacy table.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaWeightedEndpointTable{

	/** Binds one member/end's complete signed histogram to one unfinalized table. */
	public NcrnaWeightedEndpointTable(final Table geometry_, final NcrnaSignedEndpointErrors errors){
		require(geometry_!=null && geometry_.counts!=null && !geometry_.finished
			&& errors!=null && geometry_.model.equals(errors.member),
			"Weighted background requires an unfinalized counted table and its exact member's signed errors");
		geometry=geometry_;
		final Distribution distribution=errors.distribution(geometry.end.equals("5prime") ? 0 : 1);
		require(distribution.incorrect()>0, "A wrong-end background needs observed nonzero errors, never a uniform fallback");
		final int size=distribution.size()+(distribution.zero==0 ? 1 : 0);
		offsets=new int[size];
		observed=new long[size];
		weights=new double[size];
		counts=new long[size][];
		valid=new long[size];
		clipped=new long[size];
		ambiguous=new long[size];
		int next=0, zero=-1;
		for(int bin=0; bin<distribution.size(); bin++){
			final int offset=distribution.offset(bin);
			if(offset>0 && zero<0){zero=next++;}
			if(offset==0){zero=next;}
			offsets[next]=offset;
			observed[next]=distribution.count(bin);
			weights[next]=distribution.backgroundWeight(bin);
			next++;
		}
		if(zero<0){zero=next++;}
		anchor=zero;
		require(next==size && offsets[anchor]==0 && weights[anchor]==0,
			"Measured background support must include one distinct positive anchor with zero wrong-end weight");
		for(int bin=0; bin<size; bin++){
			final int offset=offsets[bin];
			counts[bin]=inCorrectionWindow(offset) ? geometry.counts[offset+geometry.radius] : new long[geometry.space];
		}
	}

	/** Takes validated saved metadata and scores, without any training-count rows. */
	private NcrnaWeightedEndpointTable(final Table geometry_, final int[] offsets_, final long[] observed_,
			final double[] weights_, final long[] valid_, final long[] clipped_, final long[] ambiguous_,
			final int anchor_, final double[] scores_){
		assert(geometry_.counts==null && geometry_.records>0 && scores_.length==geometry_.space)
			: "The signed-score reader publishes a complete inference-only key space, never reconstructed training counts";
		geometry=geometry_;
		offsets=offsets_;
		observed=observed_;
		weights=weights_;
		valid=valid_;
		clipped=clipped_;
		ambiguous=ambiguous_;
		anchor=anchor_;
		counts=null;
		records=geometry.records;
		scores=scores_;
		finished=true;
		geometry.scores=scores;
		geometry.finished=true;
	}

	/** Reads the exact dense signed-background format written by writeScores().
	 * Keeps one double score per key and small signed-bin metadata. Histogram counts
	 * describe caller matches; table_loci describes teaching loci, so those totals
	 * deliberately need not agree. Each offset's observation accounting must agree
	 * with table_loci. Saved doubles use an exact cold-path decimal round trip.
	 */
	public static NcrnaWeightedEndpointTable loadScores(final String path, final String member){
		return loadScores(path, member, true, true);
	}

	/** Reads a legacy decimal score table. */
	public static NcrnaWeightedEndpointTable loadDecimalScores(final String path, final String member){
		return loadScores(path, member, false, false);
	}

	/** Reads keyed decimal or A48 log scores and implicit-order A48 log scores. */
	public static NcrnaWeightedEndpointTable loadLogScores(final String path, final String member){
		return loadScores(path, member, false, true);
	}

	private static NcrnaWeightedEndpointTable loadScores(final String path, final String member,
			final boolean allowEnrichment, final boolean allowA48){
		final LineParser1 parser=new LineParser1('\t');
		try(Input input=new Input(path)){
			fields(parser, input.reader.nextLine(), 1);
			final boolean compact=parser.termEquals("#NCRNA_SIGNED_BACKGROUND_ENRICHMENT_A48_V1", 0);
			require(compact || parser.termEquals("#NCRNA_SIGNED_BACKGROUND_SCORES_V1", 0),
				"Weighted endpoint input must declare the legacy dense scores or compact enrichment schema");
			require(allowEnrichment || !compact, "This weighted endpoint package requires signed log scores");
			RrnaResourceIO.header(input.reader, "member\tend\tk\tradius_bp\tprobe_offset_bp\talpha_per_key\ttable_loci", path);
			fields(parser, input.reader.nextLine(), 7);
			require(member!=null && parser.termEquals(member, 0), "Signed scores must name the requested exact member");
			final Table table=RrnaPositionalKmerTable.inferenceGeometry(parser.parseString(0), parser.parseString(1),
				parser.parseInt(2), parser.parseInt(4), exactDouble(parser, 5), parser.parseInt(3));
			table.records=parser.parseLong(6);
			require(table.records>1, "Signed scores require the producer's nonempty teaching population");
			RrnaResourceIO.header(input.reader, "#offset_bp\tobserved_errors\tbackground_weight\tvalid\tclipped\tambiguous", path);
			final IntList offsets=new IntList();
			final DoubleList weights=new DoubleList();
			final LongList observed=new LongList(), valid=new LongList(), clipped=new LongList(), ambiguous=new LongList();
			int anchor=-1, previous=0;
			long incorrect=0;
			byte[] row=input.reader.nextLine();
			while(row!=null && row.length>0 && row[0]=='#' && !Tools.startsWith(row, IMPLICIT_SCORE_PREFIX)){
				fields(parser, row, 6);
				parser.setBounds(0);
				require(parser.length(0)>1, "A signed-background bin needs its integer offset after '#'");
				final int offset=Parse.parseInt(row, parser.a()+1, parser.b());
				final long count=parser.parseLong(1), usable=parser.parseLong(3), cut=parser.parseLong(4), bad=parser.parseLong(5);
				final double weight=exactDouble(parser, 2);
				require((offsets.size==0 || offset>previous) && count>=0 && usable>0 && cut>=0 && bad>=0
					&& Double.isFinite(weight) && weight>=0
					&& Math.addExact(Math.addExact(usable, cut), bad)==table.records,
					"Signed bins must be ordered, unique, nonnegative and account for every teaching locus");
				if(offset==0){
					anchor=offsets.size;
					require(weight==0, "The positive anchor has zero wrong-end background weight");
				}else{
					require(count>0, "Every nonzero signed offset must have measured error support");
					incorrect=Math.addExact(incorrect, count);
				}
				offsets.add(offset);
				observed.add(count);
				weights.add(weight);
				valid.add(usable);
				clipped.add(cut);
				ambiguous.add(bad);
				previous=offset;
				row=input.reader.nextLine();
			}
			require(anchor>=0 && incorrect>0, "Signed scores require a positive anchor and a measured nonzero-error distribution");
			final double[] savedWeights=weights.toArray();
			final long[] savedObserved=observed.toArray();
			for(int bin=0; bin<savedWeights.length; bin++){
				final double expected=bin==anchor ? 0 : savedObserved[bin]/(double)incorrect;
				require(savedWeights[bin]==expected, "Saved background weights must match Distribution.backgroundWeight's nonzero-conditioned counts");
			}
			if(compact){
				fields(parser, row, 4);
				require(parser.termEquals("enrichment_a48", 0) && parser.parseInt(1)==12 && parser.parseInt(2)==32,
					"Compact enrichment V1 fixes unsigned6+6 precision and exponent bias32 before decoding any key");
				final NcrnaEnrichmentEncoding encoding=new NcrnaEnrichmentEncoding(12, parser.parseInt(3));
				RrnaResourceIO.header(input.reader, "dense_packed_keys", path);
				final double[] scores=new double[table.space];
				int keys=0;
				for(row=input.reader.nextLine(); row!=null; row=input.reader.nextLine()){
					require(row.length>0 && (row.length&1)==0 && row.length/2<=scores.length-keys,
						"Dense A48 rows need complete two-symbol fields and cannot exceed the declared key space");
					for(int from=0; from<row.length; from+=2){
						scores[keys++]=encoding.scoreCode(encoding.format.read(row, from));
					}
				}
				require(keys==table.space, "Dense compact enrichment must include every packed key; missing rows have no implicit evidence");
				final NcrnaWeightedEndpointTable result=new NcrnaWeightedEndpointTable(table, offsets.toArray(), savedObserved,
					savedWeights, valid.toArray(), clipped.toArray(), ambiguous.toArray(), anchor, scores);
				result.enrichment=encoding;
				return result;
			}
			final double[] scores=row!=null && Tools.startsWith(row, IMPLICIT_SCORE_PREFIX)
				? readImplicitScores(input.reader, parser, row, table, allowA48)
				: readKeyedScores(input.reader, parser, row, table, allowA48);
			return new NcrnaWeightedEndpointTable(table, offsets.toArray(), savedObserved, savedWeights,
				valid.toArray(), clipped.toArray(), ambiguous.toArray(), anchor, scores);
		}
	}

	private static double[] readKeyedScores(final ByteFile input, final LineParser1 parser,
			final byte[] header, final Table table, final boolean allowA48){
		fields(parser, header, 2);
		require(parser.termEquals("kmer", 0), "Missing signed-score key header");
		final int scoreBits=scoreBits(parser, allowA48);
		final double[] scores=new double[table.space];
		final boolean[] seen=new boolean[table.space];
		int keys=0;
		for(byte[] row=input.nextLine(); row!=null; row=input.nextLine()){
			fields(parser, row, 2);
			parser.setBounds(0);
			require(parser.length(0)==table.k, "Signed-score keys must have the declared word length");
			final int word=RrnaPositionalKmerTable.encode(row, parser.a(), table.k);
			require(word>=0 && !seen[word], "Invalid or duplicate signed-score key");
			final double value=scoreBits==0 ? exactDouble(parser, 1) : parser.parseFloatA48(1, scoreBits);
			require(Double.isFinite(value), "Nonfinite signed score would corrupt caller inputs");
			seen[word]=true;
			scores[word]=value;
			keys++;
		}
		require(keys==table.space, "Signed-score format writes every key; no uniform or neutral omitted-key fallback is valid");
		return scores;
	}

	/** Dense positions are implicit packed keys; fixed fields may wrap only between values. */
	private static double[] readImplicitScores(final ByteFile input, final LineParser1 parser,
			final byte[] header, final Table table, final boolean allowA48){
		fields(parser, header, 5);
		require(allowA48 && parser.termEquals("k="+table.k, 1) && parser.termEquals("count="+table.space, 2),
			"Implicit A48 scores must match the declared key geometry and an A48-capable reader");
		final int bits;
		if(parser.termEquals("bits=32", 3)){bits=32;}
		else{
			require(parser.termEquals("bits=24", 3), "Implicit A48 scores require 24 or 32 bits");
			bits=24;
		}
		final boolean fixed=parser.termEquals("framing=fixed", 4);
		require(fixed || parser.termEquals("framing=lines", 4), "Implicit A48 scores require fixed or line framing");
		final int digits=(bits+5)/6;
		final double[] scores=new double[table.space];
		int keys=0;
		for(byte[] row=input.nextLine(); row!=null; row=input.nextLine()){
			final int step=fixed ? digits : row.length;
			require(row.length>0 && row.length%step==0 && row.length/step<=scores.length-keys,
				"Implicit A48 score rows must contain complete fields within the declared count");
			for(int from=0; from<row.length; from+=step){
				final float value=Parse.parseFloatA48(row, from, from+step, bits);
				require(Float.isFinite(value), "Nonfinite signed score would corrupt caller inputs");
				scores[keys++]=value;
			}
		}
		require(keys==table.space, "Implicit A48 scores must include every packed key");
		return scores;
	}

	private static int scoreBits(final LineParser1 parser, final boolean allowA48){
		if(parser.termEquals(DECIMAL_SCORE, 1)){return 0;}
		if(allowA48 && parser.termEquals(A48_32_SCORE, 1)){return 32;}
		if(allowA48 && parser.termEquals(A48_24_SCORE, 1)){return 24;}
		if(allowA48 && parser.termEquals(A48_18_SCORE, 1)){return 18;}
		throw new IllegalArgumentException("Unsupported signed log score column: "+parser.parseString(1));
	}

	private static String scoreColumn(final int scoreBits){
		if(scoreBits==0){return DECIMAL_SCORE;}
		if(scoreBits==32){return A48_32_SCORE;}
		if(scoreBits==24){return A48_24_SCORE;}
		if(scoreBits==18){return A48_18_SCORE;}
		throw new IllegalArgumentException("Signed log scores require decimal, A48-32, A48-24 or A48-18");
	}

	/** Empty fields must not become numeric zeros in saved model metadata or scores. */
	private static void fields(final LineParser1 parser, final byte[] row, final int count){
		require(row!=null, "Signed-score file ended before a required record");
		parser.set(row);
		require(parser.terms()==count, "Signed-score record has the wrong field count");
		for(int field=0; field<count; field++){
			require(parser.length(field)>0, "Signed-score fields must be nonempty");
		}
	}

	/** Exact parsing is confined to resource loading, never the per-call feature path. */
	private static double exactDouble(final LineParser1 parser, final int term){
		parser.setBounds(term);
		return Parse.parseDoubleSlow(parser.line(), parser.a(), parser.b());
	}

	/** Call once per same locus AFTER the borrowed correction table counts it. */
	public void add(final byte[] bases, final int trueEnd){
		require(!finished && bases!=null && trueEnd>=0 && trueEnd<bases.length,
			"Count only real sense-oriented endpoints before weighted finalization");
		records++;
		for(int bin=0; bin<offsets.length; bin++){
			if(inCorrectionWindow(offsets[bin])){continue;}
			final long position=(long)trueEnd+geometry.offset+offsets[bin];
			if(position<0 || position+geometry.k>bases.length){
				clipped[bin]++;
				continue;
			}
			final int word=RrnaPositionalKmerTable.encode(bases, (int)position, geometry.k);
			if(word<0){ambiguous[bin]++;}
			else{
				counts[bin][word]++;
				valid[bin]++;
			}
		}
	}

	/** Counts/denominators are checked before exact nonzero-conditioned scores open. */
	public void finish(){
		require(!finished && geometry.finished && records==geometry.records && records>1,
			"Finalize the same nonempty correction population before its weighted background");
		for(int bin=0; bin<offsets.length; bin++){
			if(inCorrectionWindow(offsets[bin])){
				final int site=offsets[bin]+geometry.radius;
				valid[bin]=geometry.valid[site];
				clipped[bin]=geometry.clipped[site];
				ambiguous[bin]=geometry.ambiguous[site];
			}
			long sum=0;
			for(final long count:counts[bin]){
				require(count>=0, "Count overflow cannot define a weighted endpoint frequency");
				sum=Math.addExact(sum, count);
			}
			require(sum==valid[bin] && valid[bin]+clipped[bin]+ambiguous[bin]==records,
				"Each measured offset must account for every locus as valid, clipped or ambiguous");
			require(valid[bin]>0, "A positively weighted signed offset or anchor has no observed words; do not omit or renormalize it");
		}
		scores=new double[geometry.space];
		for(int word=0; word<scores.length; word++){scores[word]=computeScore(word, null, null);}
		finished=true;
	}

	/** Scores use each error offset's own denominator; zero never enters background. */
	private double computeScore(final int word, final int[] own, final double[] remaining){
		assert(word>=0 && word<geometry.space) : "Weighted table lookup must name a valid packed key";
		final double prior=geometry.alpha*geometry.space;
		final double numerator=(counts[anchor][word]-(own!=null && own[anchor]==word ? 1 : 0)+geometry.alpha)
			/(remaining==null ? valid[anchor]+prior : remaining[anchor]);
		double background=0;
		for(int bin=0; bin<offsets.length; bin++){
			if(bin==anchor){continue;}
			final double frequency=(counts[bin][word]-(own!=null && own[bin]==word ? 1 : 0)+geometry.alpha)
				/(remaining==null ? valid[bin]+prior : remaining[bin]);
			background+=weights[bin]*frequency;
		}
		require(numerator>0 && background>0 && Double.isFinite(numerator) && Double.isFinite(background),
			"Separate smoothed anchor/background frequencies must remain finite and positive");
		final double score=Math.log(numerator/background);
		require(Double.isFinite(score), "Finite positive measured frequencies must yield a finite log enrichment");
		return score;
	}

	public double scoreKey(final int word){
		require(finished && word>=0 && word<scores.length, "Use a finalized weighted table and valid packed key");
		return scores[word];
	}

	/** Explicit changed-input experiment, configured once before sharing with workers.
	 * Cache decoded float-log values now; inference lookup never exp/logs or allocates.
	 * Counts stay exact so training can subtract a whole locus BEFORE quantization.
	 */
	public void encodeEnrichment(){
		require(finished && counts!=null && enrichment==null,
			"Compact training tables require finalized original counts and exactly one pre-worker quantization");
		final UnsignedFloat format=UnsignedFloat.forBits(12);
		enrichment=new NcrnaEnrichmentEncoding(12, format.encode(1));
		for(int word=0; word<scores.length; word++){scores[word]=enrichment.score((float)scores[word]);}
	}

	/** Unsmoothed raw occurrences over this table's distinct counted offsets,
	 * including its true anchor once. These are observed word/position events,
	 * not distinct loci or weighted effective background counts. The caller owns
	 * the new array; build once for offline evidence pruning, never per lookup.
	 * Score-only resources cannot reconstruct this evidence.
	 */
	public long[] totalOccurrences(){
		require(finished && counts!=null, "Raw occurrence totals require actual finalized training rows, never a saved score-only resource");
		final long[] total=new long[geometry.space];
		for(final long[] row:counts){
			for(int word=0; word<total.length; word++){total[word]=Math.addExact(total[word], row[word]);}
		}
		return total;
	}

	/** Exposes observed count quantities for a compact producer, never inventing
	 * counts from an inference resource. One owner prepares this view before
	 * sharing it; its arrays borrow finalized data and must never be modified.
	 * With D=anchorValid+prior and D_i the wrong-offset denominators, background
	 * holds D*sum_i(weight_i*count_i/D_i), and backgroundPrior holds
	 * D*sum_i(weight_i*alpha/D_i). Thus the mathematical score is
	 * log((anchor+alpha)/(background+backgroundPrior)). This reassociation alone
	 * does not claim old floating-point bit identity.
	 */
	public CountData countData(){
		require(finished && counts!=null, "Observed endpoint counts require the real finalized training population, never a score-only file");
		if(countData!=null){return countData;}
		final double prior=geometry.alpha*geometry.space;
		final double anchorDenominator=valid[anchor]+prior;
		double backgroundPrior=0;
		for(int bin=0; bin<offsets.length; bin++){
			if(bin!=anchor){backgroundPrior+=weights[bin]*(geometry.alpha/(valid[bin]+prior));}
		}
		backgroundPrior*=anchorDenominator;
		require(Double.isFinite(backgroundPrior) && backgroundPrior>0,
			"Count-space wrong-offset smoothing must remain positive for omitted words");
		final double[] background=new double[geometry.space];
		for(int word=0; word<background.length; word++){
			double observed=0;
			for(int bin=0; bin<offsets.length; bin++){
				if(bin!=anchor){observed+=weights[bin]*(counts[bin][word]/(valid[bin]+prior));}
			}
			background[word]=observed*anchorDenominator;
			require(Double.isFinite(background[word]) && background[word]>=0,
				"Positive observed offset counts and finite denominators must produce nonnegative effective background counts");
		}
		countData=new CountData(counts[anchor], background, backgroundPrior);
		return countData;
	}

	/** Borrowed immutable-after-finish raw quantities, retaining fractional background. */
	public static final class CountData{
		private CountData(final long[] anchor_, final double[] background_, final double backgroundPrior_){
			assert(anchor_.length==background_.length && backgroundPrior_>0)
				: "Every packed endpoint word needs its true count and same-axis weighted background";
			anchor=anchor_;
			background=background_;
			backgroundPrior=backgroundPrior_;
		}
		public final long[] anchor;
		public final double[] background;
		public final double backgroundPrior;
	}

	/** Correction width is unchanged even when background errors extend far away.
	 * False means a clipped/ambiguous word; the incomplete output must not be used.
	 * A computed nonfinite score is an error, never missing-word state.
	 */
	public boolean scoreWindow(final byte[] bases, final int candidateEnd, final float[] output, final int from){
		require(finished && bases!=null && output!=null && from>=0 && from<=output.length-geometry.sites,
			"Provide the complete correction window for finalized weighted scores");
		for(int site=0; site<geometry.sites; site++){
			final int word=wordAt(bases, (long)candidateEnd+geometry.offset+site-geometry.radius);
			if(word<0){return false;}
			final float value=(float)scores[word];
			require(Float.isFinite(value), "A measured weighted score must fit the finite neural input domain");
			output[from+site]=value;
		}
		return true;
	}

	/** Experimental score-only schema explicitly identifies the changed background.
	 * Training counts remain in memory for LOO; the recorded producer regenerates them.
	 * This format is not accepted by the legacy uniform-background resource loader.
	 */
	public void writeScores(final String path){
		writeScores(path, 0);
	}

	/** Writes decimal scores for zero bits, or signed A48 floats at 32, 24 or 18 bits. */
	public void writeScores(final String path, final int scoreBits){
		writeScores(path, scoreBits, null);
	}

	/** Writes signed A48 scores in consecutive packed-key order with no key columns. */
	public void writeImplicitA48Scores(final String path, final int bits, final boolean fixedWidth){
		require(bits==24 || bits==32, "Implicit A48 scores require 24 or 32 bits");
		writeScores(path, bits, fixedWidth ? "fixed" : "lines");
	}

	private void writeScores(final String path, final int scoreBits, final String framing){
		require(finished, "Write weighted scores only after all counted offsets have been validated");
		final String column=scoreColumn(scoreBits);
		require(enrichment==null || scoreBits==0, "Unsigned enrichment cannot be written as signed A48 floats");
		try(Output output=new Output(path)){
			final ByteBuilder buffer=new ByteBuilder();
			output.writer.println(enrichment==null ? "#NCRNA_SIGNED_BACKGROUND_SCORES_V1" : "#NCRNA_SIGNED_BACKGROUND_ENRICHMENT_A48_V1");
			output.writer.println("member\tend\tk\tradius_bp\tprobe_offset_bp\talpha_per_key\ttable_loci");
			output.writer.print(buffer.append(geometry.model).tab().append(geometry.end).tab().append(geometry.k)
				.tab().append(geometry.radius).tab().append(geometry.offset).tab().append(Double.toString(geometry.alpha)).tab().append(records).nl());
			output.writer.println("#offset_bp\tobserved_errors\tbackground_weight\tvalid\tclipped\tambiguous");
			for(int bin=0; bin<offsets.length; bin++){
				output.writer.print(buffer.clear().append('#').append(offsets[bin]).tab().append(observed[bin])
					.tab().append(Double.toString(weights[bin])).tab().append(valid[bin]).tab().append(clipped[bin]).tab().append(ambiguous[bin]).nl());
			}
			if(enrichment!=null){
				output.writer.print(buffer.clear().append("enrichment_a48\t12\t32\t").append(enrichment.defaultCode).nl());
				output.writer.println("dense_packed_keys");
				buffer.clear();
				for(int word=0; word<scores.length; word++){
					enrichment.format.append(buffer, enrichment.fileCode((float)scores[word]));
					if(buffer.length()>=2048){
						output.writer.print(buffer.nl());
						buffer.clear();
					}
				}
				if(buffer.length()>0){output.writer.print(buffer.nl());}
				return;
			}
			if(framing!=null){
				writeImplicitScores(output, buffer, scoreBits, framing);
				return;
			}
			output.writer.println(buffer.clear().append("kmer\t").append(column));
			for(int word=0; word<scores.length; word++){
				buffer.clear();
				RrnaPositionalKmerTable.appendKmer(buffer, word, geometry.k);
				buffer.tab();
				if(scoreBits==0){
					buffer.append(Double.toString(scores[word]));
				}else{
					final float value=(float)scores[word];
					require(Float.isFinite(value), "A48 endpoint scores must fit the finite neural input domain");
					buffer.appendFloatA48(value, scoreBits);
				}
				output.writer.print(buffer.nl());
			}
		}
	}

	private void writeImplicitScores(final Output output, final ByteBuilder buffer, final int bits, final String framing){
		output.writer.println(buffer.clear().append(IMPLICIT_SCORE_PREFIX).append("k=").append(geometry.k)
			.append("\tcount=").append(scores.length).append("\tbits=").append(bits).append("\tframing=").append(framing));
		buffer.clear();
		final boolean fixed=framing.equals("fixed");
		final int digits=(bits+5)/6;
		final ByteBuilder field=new ByteBuilder(digits);
		for(final double score:scores){
			final float value=(float)score;
			require(Float.isFinite(value), "A48 endpoint scores must fit the finite neural input domain");
			field.clear().appendFloatA48(value, bits);
			if(fixed){
				for(int i=field.length(); i<digits; i++){buffer.append('0');}
				buffer.append(field);
			}else{buffer.append(field).nl();}
			if(buffer.length()>=8192){
				output.writer.print(buffer);
				buffer.clear();
			}
		}
		if(buffer.length()>0){output.writer.print(buffer);}
	}

	/** Independent worker state for exact literal omitted-locus normalization. */
	public final class View{
		private View(){
			require(finished && counts!=null, "Training views require immutable training counts; score-only serving tables cannot omit a locus");
			own=new int[offsets.length];
			remaining=new double[offsets.length];
		}
		/** Binds only counted words; a failed binding invalidates the prior locus. */
		public void set(final byte[] bases, final int trueEnd){
			ready=false;
			require(bases!=null && trueEnd>=0 && trueEnd<bases.length, "Bind a real counted sense endpoint before weighted LOO");
			final double prior=geometry.alpha*geometry.space;
			for(int bin=0; bin<offsets.length; bin++){
				final int word=wordAt(bases, (long)trueEnd+geometry.offset+offsets[bin]);
				own[bin]=word;
				require(word<0 || counts[bin][word]>0, "An omitted locus must have contributed each of its valid weighted words");
				final long observations=valid[bin]-(word>=0 ? 1 : 0);
				require(observations>0, "Removing this locus leaves an unsupported measured offset; do not renormalize background weights");
				remaining[bin]=observations+prior;
			}
			ready=true;
		}
		public double scoreKey(final int word){
			require(ready && word>=0 && word<geometry.space, "Bind a counted locus before weighted leave-one-out key lookup");
			return computeScore(word, own, remaining);
		}
		/** Shared training conversion follows exact whole-locus subtraction, not before it. */
		public float neuralScoreKey(final int word){
			final float value=(float)scoreKey(word);
			return enrichment==null ? value : enrichment.score(value);
		}
		private final int[] own;
		private final double[] remaining;
		private boolean ready;
	}

	public View leaveOneOut(){return new View();}
	private boolean inCorrectionWindow(final int offset){return offset>=-geometry.radius && offset<=geometry.radius;}
	private int wordAt(final byte[] bases, final long position){
		return position<0 || position+geometry.k>bases.length ? -1
			: RrnaPositionalKmerTable.encode(bases, (int)position, geometry.k);
	}
	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}
	public final Table geometry;
	private final int[] offsets;
	private final long[] observed, valid, clipped, ambiguous;
	private static final String DECIMAL_SCORE="log_score";
	private static final String A48_32_SCORE="log_score_a48_32";
	private static final String A48_24_SCORE="log_score_a48_24";
	private static final String A48_18_SCORE="log_score_a48_18";
	private static final String IMPLICIT_SCORE_PREFIX="#implicit_a48_log_scores\t";

	private final double[] weights;
	private final long[][] counts;
	private final int anchor;
	private long records;
	private double[] scores;
	private boolean finished;
	private CountData countData;
	/** Set only before worker creation; loaded compact tables already contain decoded inputs. */
	private NcrnaEnrichmentEncoding enrichment;
}
