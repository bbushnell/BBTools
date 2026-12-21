package ddl;

import java.util.Arrays;

import dna.AminoAcid;

/** Direct all-position diagonal rows for compact ordered-dimer protein keys.
 * Rows are sorted by dense key and then by one-based distance from the sequence
 * end. Scoring compares query/reference positions that share a key. The legacy
 * mode counts every Cartesian pair; other modes retain the first pair per key.
 * Input rows are borrowed read-only. Each scoring worker needs its own mutable
 * {@link Workspace} and {@link DDLFamilySearch.DiagonalResult}.
 */
public final class DDLDimerDiagonal{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	private DDLDimerDiagonal(){}

	/** Default absolute-offset bounds: 3+position/20 and 2+position/25. */
	public static final GraduatedParameters DEFAULT_GRADUATED=
		new GraduatedParameters(3, 20, 2, 25);

	/*--------------------------------------------------------------*/
	/*----------------        Row construction      ----------------*/
	/*--------------------------------------------------------------*/

	/** Returns a sorted packed row for every valid stop-relative K4 word in this sequence.
	 * Each packed int stores denseKey in the high 16 bits and stop-relative
	 * 1-based coordinate in the low 16 bits.
	 */
	public static int[] makeRow(final byte[] sequence, final ProteinKmerGeometry geometry){
		final Workspace work=new Workspace();
		final int size=fillRow(sequence, geometry, work);
		return Arrays.copyOf(work.entries, size);
	}

	/** Returns a sorted packed row for every valid stop-relative K5 word in this sequence.
	 * Each packed long stores denseKey in the high bits and stop-relative
	 * 1-based coordinate in the low 16 bits.
	 */
	public static long[] makeRowLong(final byte[] sequence, final ProteinKmerGeometry geometry){
		final Workspace work=new Workspace();
		final int size=fillRowLong(sequence, geometry, work);
		return Arrays.copyOf(work.longEntries, size);
	}

	/** Fills {@code work.entries[0..size)} with sorted packed dense-key/position pairs.
	 * Invalid residues break the rolling word; repeated words are retained once per
	 * position so later scoring can emit all query/reference offset pairs. Only the
	 * returned prefix is valid; a short sequence returns zero without clearing scratch.
	 */
	public static int fillRow(final byte[] sequence, final ProteinKmerGeometry geometry,
			final Workspace work){
		if(sequence==null || geometry==null || work==null){
			throw new IllegalArgumentException("Dimer diagonal rows require sequence, geometry and workspace");
		}
		final int keySpace=geometry.denseDimerKeySpace();
		if(keySpace>32768){
			throw new IllegalArgumentException("Dense dimer key space exceeds signed packed-key sorting: "+keySpace);
		}
		final int lastStart=sequence.length-geometry.span();
		if(lastStart<0){return 0;}
		work.ensureEntries(lastStart+1);
		final long mask=geometry.rollingMask();
		long word=0;
		int valid=0, size=0;
		for(int pos=0; pos<sequence.length; pos++){
			final int aa=residue(sequence[pos]);
			if(aa<0){word=0; valid=0; continue;}
			word=((word<<5)|aa)&mask;
			if(++valid<geometry.span()){continue;}
			final int start=pos-geometry.span()+1;
			final int stopRelative=sequence.length-start;
			if(stopRelative>65535){
				throw new IllegalArgumentException("Dimer diagonal coordinate exceeds uint16 packing: "+
					stopRelative);
			}
			work.entries[size++]=(geometry.denseDimerWord(word)<<16)|stopRelative;
		}
		Arrays.sort(work.entries, 0, size);
		return size;
	}

	/** Fills {@code work.longEntries[0..size)} with sorted packed dense-key/position pairs.
	 * The return value is the prefix length; unused scratch entries are not cleared.
	 */
	public static int fillRowLong(final byte[] sequence, final ProteinKmerGeometry geometry,
			final Workspace work){
		if(sequence==null || geometry==null || work==null){
			throw new IllegalArgumentException("Dimer diagonal rows require sequence, geometry and workspace");
		}
		geometry.denseDimerKeySpace();
		final int lastStart=sequence.length-geometry.span();
		if(lastStart<0){return 0;}
		work.ensureLongEntries(lastStart+1);
		final long mask=geometry.rollingMask();
		long word=0;
		int valid=0, size=0;
		for(int pos=0; pos<sequence.length; pos++){
			final int aa=residue(sequence[pos]);
			if(aa<0){word=0; valid=0; continue;}
			word=((word<<5)|aa)&mask;
			if(++valid<geometry.span()){continue;}
			final int start=pos-geometry.span()+1;
			final int stopRelative=sequence.length-start;
			if(stopRelative>65535){
				throw new IllegalArgumentException("Dimer diagonal coordinate exceeds uint16 packing: "+
					stopRelative);
			}
			work.longEntries[size++]=(((long)geometry.denseDimerWord(word))<<16)|stopRelative;
		}
		Arrays.sort(work.longEntries, 0, size);
		return size;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Diagonal scoring      ----------------*/
	/*--------------------------------------------------------------*/

	/** Scores two sorted packed rows and writes exact all-pairs diagonal evidence.
	 * The query row may be a prefix of {@code query} with length {@code querySize};
	 * each equal dense key contributes every Cartesian query/reference offset.
	 */
	public static DDLFamilySearch.DiagonalResult score(final int[] query, final int querySize,
			final int[] reference, final int filterSpan, final Workspace work,
			final DDLFamilySearch.DiagonalResult out){
		return score(query, querySize, reference, filterSpan, Mode.GRADED_ALL_PAIRS, 0,
			DEFAULT_GRADUATED, work, out);
	}

	/** Scores two sorted packed rows with the requested direct-row diagonal mode. */
	public static DDLFamilySearch.DiagonalResult score(final int[] query, final int querySize,
			final int[] reference, final int filterSpan, final Mode mode, final int absolutePin,
			final Workspace work, final DDLFamilySearch.DiagonalResult out){
		return score(query, querySize, reference, filterSpan, mode, absolutePin, DEFAULT_GRADUATED, work, out);
	}

	/** Scores two sorted packed rows with explicit graduated absolute thresholds. */
	public static DDLFamilySearch.DiagonalResult score(final int[] query, final int querySize,
			final int[] reference, final int filterSpan, final Mode mode, final int absolutePin,
			final GraduatedParameters graduated, final Workspace work, final DDLFamilySearch.DiagonalResult out){
		if(query==null || querySize<0 || querySize>query.length || reference==null ||
				filterSpan<0 || mode==null || graduated==null || work==null || out==null){
			throw new IllegalArgumentException("Dimer diagonal scoring requires sorted rows, a span and workspace");
		}
		int q=0, r=0, hits=0;
		while(q<querySize && r<reference.length){
			final int qKey=query[q]>>>16, rKey=reference[r]>>>16;
			if(qKey<rKey){q=nextKey(query, q, querySize);}
			else if(qKey>rKey){r=nextKey(reference, r, reference.length);}
			else{
				final int qEnd=nextKey(query, q, querySize);
				final int rEnd=nextKey(reference, r, reference.length);
				if(mode==Mode.GRADED_ALL_PAIRS){
					final long needed=(long)(qEnd-q)*(rEnd-r);
					if(needed>Integer.MAX_VALUE-hits){
						throw new IllegalArgumentException("Dimer diagonal all-pairs offsets exceed array capacity");
					}
					work.ensureOffsets(hits+(int)needed);
					for(int qi=q; qi<qEnd; qi++){
						final int qPos=query[qi]&65535;
						for(int ri=r; ri<rEnd; ri++){
							work.offsets[hits++]=qPos-(reference[ri]&65535);
						}
					}
				}else{
					work.ensureOffsets(hits+1);
					work.ensurePositions(hits+1);
					final int qPos=query[q]&65535;
					work.offsets[hits]=qPos-(reference[r]&65535);
					work.positions[hits++]=qPos;
				}
				q=qEnd;
				r=rEnd;
			}
		}
		return fillResult(work.offsets, work.positions, hits, filterSpan, mode, absolutePin, graduated, out);
	}

	/** Preserves the adopted K4 all-pairs ranking score while measuring a distinct-key gate.
	 * Only scratch offsets change between passes; query/reference rows and their order survive.
	 */
	public static DDLFamilySearch.DiagonalResult scoreWithLegacySort(final int[] query, final int querySize,
			final int[] reference, final int filterSpan, final Mode mode, final int absolutePin,
			final GraduatedParameters graduated, final Workspace work, final DDLFamilySearch.DiagonalResult out){
		if(mode==null || mode==Mode.GRADED_ALL_PAIRS){
			throw new IllegalArgumentException("Mixed K4 scoring requires an explicit distinct-key gate");
		}
		final double legacyScore=score(query, querySize, reference, filterSpan, work, out).score;
		score(query, querySize, reference, filterSpan, mode, absolutePin, graduated, work, out);
		out.score=legacyScore;
		return out;
	}

	/** Scores two sorted long rows and writes exact all-pairs diagonal evidence. */
	public static DDLFamilySearch.DiagonalResult score(final long[] query, final int querySize,
			final long[] reference, final int filterSpan, final Workspace work,
			final DDLFamilySearch.DiagonalResult out){
		return score(query, querySize, reference, filterSpan, Mode.GRADED_ALL_PAIRS, 0,
			DEFAULT_GRADUATED, work, out);
	}

	/** Scores two sorted long rows with the requested direct-row diagonal mode. */
	public static DDLFamilySearch.DiagonalResult score(final long[] query, final int querySize,
			final long[] reference, final int filterSpan, final Mode mode, final int absolutePin,
			final Workspace work, final DDLFamilySearch.DiagonalResult out){
		return score(query, querySize, reference, filterSpan, mode, absolutePin, DEFAULT_GRADUATED, work, out);
	}

	/** Scores two sorted long rows with explicit graduated absolute thresholds. */
	public static DDLFamilySearch.DiagonalResult score(final long[] query, final int querySize,
			final long[] reference, final int filterSpan, final Mode mode, final int absolutePin,
			final GraduatedParameters graduated, final Workspace work, final DDLFamilySearch.DiagonalResult out){
		if(query==null || querySize<0 || querySize>query.length || reference==null ||
				filterSpan<0 || mode==null || graduated==null || work==null || out==null){
			throw new IllegalArgumentException("Dimer diagonal scoring requires sorted rows, a span and workspace");
		}
		int q=0, r=0, hits=0;
		while(q<querySize && r<reference.length){
			final long qKey=query[q]>>>16, rKey=reference[r]>>>16;
			if(qKey<rKey){q=nextKey(query, q, querySize);}
			else if(qKey>rKey){r=nextKey(reference, r, reference.length);}
			else{
				final int qEnd=nextKey(query, q, querySize);
				final int rEnd=nextKey(reference, r, reference.length);
				if(mode==Mode.GRADED_ALL_PAIRS){
					final long needed=(long)(qEnd-q)*(rEnd-r);
					if(needed>Integer.MAX_VALUE-hits){
						throw new IllegalArgumentException("Dimer diagonal all-pairs offsets exceed array capacity");
					}
					work.ensureOffsets(hits+(int)needed);
					for(int qi=q; qi<qEnd; qi++){
						final int qPos=(int)(query[qi]&65535);
						for(int ri=r; ri<rEnd; ri++){
							work.offsets[hits++]=qPos-(int)(reference[ri]&65535);
						}
					}
				}else{
					work.ensureOffsets(hits+1);
					work.ensurePositions(hits+1);
					final int qPos=(int)(query[q]&65535);
					work.offsets[hits]=qPos-(int)(reference[r]&65535);
					work.positions[hits++]=qPos;
				}
				q=qEnd;
				r=rEnd;
			}
		}
		return fillResult(work.offsets, work.positions, hits, filterSpan, mode, absolutePin, graduated, out);
	}

	/** Reduces scratch offsets into the requested gate counts and overwrites the result.
	 * The legacy branch delegates its weighted score; other modes set score to zero
	 * and expose explicit relative, absolute and graduated counts. Offsets are sorted
	 * in place after the position-dependent graduated counts have been computed.
	 */
	private static DDLFamilySearch.DiagonalResult fillResult(final int[] offsets, final int[] positions,
			final int hits, final int filterSpan, final Mode mode, final int absolutePin,
			final GraduatedParameters graduated, final DDLFamilySearch.DiagonalResult out){
		if(mode==Mode.GRADED_ALL_PAIRS){
			Arrays.sort(offsets, 0, hits);
			return DDLFamilySearch.fillGradedDiagonalResult(offsets, hits, filterSpan, out);
		}
		final int absoluteY0=absoluteCount(offsets, hits, 0, absolutePin);
		final int absoluteY1=absoluteCount(offsets, hits, 1, absolutePin);
		final int absoluteY3=absoluteCount(offsets, hits, 3, absolutePin);
		final int graduated3_20=graduated.firstCount(offsets, positions, hits);
		final int graduated2_25=graduated.secondCount(offsets, positions, hits);
		Arrays.sort(offsets, 0, hits);
		final int adjacentY1=adjacentCountSorted(offsets, hits, 1);
		final int adjacentY3=adjacentCountSorted(offsets, hits, 3);
		final int adjacentY6=adjacentCountSorted(offsets, hits, 6);
		final int relativeY0=relativeCountSorted(offsets, hits, 0);
		final int relativeY1=relativeCountSorted(offsets, hits, 1);
		final int relativeY3=relativeCountSorted(offsets, hits, 3);
		final int count=mode==Mode.GRADUATED_3_20 ? graduated3_20 :
			mode==Mode.GRADUATED_2_25 ? graduated2_25 :
			mode==Mode.ABSOLUTE_PIN ? absoluteCount(offsets, hits, filterSpan, absolutePin) :
			relativeCountSorted(offsets, hits, filterSpan);
		out.matches=hits;
		out.countY1=adjacentY1;
		out.countY3=adjacentY3;
		out.countY6=adjacentY6;
		out.filterHits=count;
		out.score=0;
		out.relativeY0=relativeY0;
		out.relativeY1=relativeY1;
		out.relativeY3=relativeY3;
		out.absoluteY0=absoluteY0;
		out.absoluteY1=absoluteY1;
		out.absoluteY3=absoluteY3;
		out.graduated3_20=graduated3_20;
		out.graduated2_25=graduated2_25;
		out.explicitCounts=true;
		return out;
	}

	/** Finds the largest sorted-offset window whose total width is at most span. */
	private static int relativeCountSorted(final int[] offsets, final int hits, final int span){
		if(hits<2){return hits;}
		int best=1, left=0;
		for(int right=1; right<hits; right++){
			while(offsets[right]-offsets[left]>span){left++;}
			best=Math.max(best, right-left+1);
		}
		return best;
	}

	/** Counts the first hit and every subsequent hit within span of its predecessor. */
	private static int adjacentCountSorted(final int[] offsets, final int hits, final int span){
		int count=hits>0 ? 1 : 0;
		for(int i=1; i<hits; i++){if(offsets[i]-offsets[i-1]<=span){count++;}}
		return count;
	}

	/** Counts offsets within the inclusive absolute-distance bound around pin. */
	private static int absoluteCount(final int[] offsets, final int hits, final int span, final int pin){
		int count=0;
		for(int i=0; i<hits; i++){if(Math.abs((long)offsets[i]-pin)<=span){count++;}}
		return count;
	}

	/** Counts offsets within intercept+position/divisor, using integer division. */
	private static int graduatedCount(final int[] offsets, final int[] positions, final int hits,
			final int intercept, final int divisor){
		int count=0;
		for(int i=0; i<hits; i++){
			if(Math.abs(offsets[i])<=(long)intercept+positions[i]/divisor){count++;}
		}
		return count;
	}

	/** Returns the first index after this equal-key run in an int-packed row. */
	private static int nextKey(final int[] entries, final int start, final int limit){
		final int key=entries[start]>>>16;
		int next=start+1;
		while(next<limit && (entries[next]>>>16)==key){next++;}
		return next;
	}

	/** Returns the first index after this equal-key run in a long-packed row. */
	private static int nextKey(final long[] entries, final int start, final int limit){
		final long key=entries[start]>>>16;
		int next=start+1;
		while(next<limit && (entries[next]>>>16)==key){next++;}
		return next;
	}

	/** Maps a sequence byte to its non-stop amino-acid code, or returns the invalid sentinel. */
	private static int residue(final byte symbol){
		return symbol>=0 && symbol<AminoAcid.acidToNumberNoStops.length ?
			AminoAcid.acidToNumberNoStops[symbol] : -1;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Reusable scratch       ----------------*/
	/*--------------------------------------------------------------*/

	/** Grow-only worker scratch; buffers may be replaced when capacity increases.
	 * A fill/score call owns the buffers until it returns. Sharing a workspace
	 * between concurrent calls is unsupported.
	 */
	public static final class Workspace{
		/** Ensures {@link #entries} can hold a direct row of this size. */
		public void ensureEntries(final int needed){
			if(entries.length<needed){
				entries=Arrays.copyOf(entries, Math.max(needed, entries.length*2+16));
			}
		}

		/** Ensures {@link #longEntries} can hold a direct row of this size. */
		public void ensureLongEntries(final int needed){
			if(longEntries.length<needed){
				longEntries=Arrays.copyOf(longEntries, Math.max(needed, longEntries.length*2+16));
			}
		}

		/** Ensures {@link #offsets} can hold the all-pairs offsets for one scored family. */
		public void ensureOffsets(final int needed){
			if(offsets.length<needed){
				offsets=Arrays.copyOf(offsets, Math.max(needed, offsets.length*2+16));
			}
		}

		/** Ensures {@link #positions} can hold the query positions for one distinct-key comparison. */
		public void ensurePositions(final int needed){
			if(positions.length<needed){
				positions=Arrays.copyOf(positions, Math.max(needed, positions.length*2+16));
			}
		}

		/** Packed K4 row and scoring scratch; only caller-supplied prefix lengths are valid. */
		public int[] entries=new int[128],
			offsets=new int[128],
			positions=new int[128];
		/** Packed K5 row; only the prefix returned by fillRowLong is valid. */
		public long[] longEntries=new long[128];
	}

	/*--------------------------------------------------------------*/
	/*----------------        Scoring policies      ----------------*/
	/*--------------------------------------------------------------*/

	/** Offset-counting policy used after equal-key query/reference matching. */
	public enum Mode{
		GRADED_ALL_PAIRS,
		RELATIVE_SPAN,
		ABSOLUTE_PIN,
		GRADUATED_3_20,
		GRADUATED_2_25;

		/** Parses existing case-insensitive aliases; null selects legacy all-pairs scoring. */
		public static Mode parse(final String value){
			if(value==null || value.equalsIgnoreCase("graded") ||
					value.equalsIgnoreCase("allpairs") || value.equalsIgnoreCase("old")){
				return GRADED_ALL_PAIRS;
			}
			if(value.equalsIgnoreCase("relative") || value.equalsIgnoreCase("span")){
				return RELATIVE_SPAN;
			}
			if(value.equalsIgnoreCase("absolute") || value.equalsIgnoreCase("pin")){
				return ABSOLUTE_PIN;
			}
			if(value.equalsIgnoreCase("graduated1") || value.equalsIgnoreCase("graduatedfirst") ||
					value.equalsIgnoreCase("graduated3_20") || value.equalsIgnoreCase("grad3_20")){
				return GRADUATED_3_20;
			}
			if(value.equalsIgnoreCase("graduated2") || value.equalsIgnoreCase("graduatedsecond") ||
					value.equalsIgnoreCase("graduated2_25") || value.equalsIgnoreCase("grad2_25")){
				return GRADUATED_2_25;
			}
			throw new IllegalArgumentException(
				"diagonalstreak must be graded, relative, absolute, graduated1, or graduated2");
		}
	}

	/** Two immutable absolute-offset bounds in residue coordinates.
	 * Each bound is intercept+queryPosition/divisor with integer division.
	 */
	public static final class GraduatedParameters{
		/** Binds two nonnegative intercepts and strictly positive divisors. */
		public GraduatedParameters(final int intercept1_, final int divisor1_,
				final int intercept2_, final int divisor2_){
			validate(intercept1_, divisor1_);
			validate(intercept2_, divisor2_);
			intercept1=intercept1_;
			divisor1=divisor1_;
			intercept2=intercept2_;
			divisor2=divisor2_;
		}

		/** Counts hits satisfying the first bound without reordering scratch. */
		public int firstCount(final int[] offsets, final int[] positions, final int hits){
			return graduatedCount(offsets, positions, hits, intercept1, divisor1);
		}

		/** Counts hits satisfying the second bound without reordering scratch. */
		public int secondCount(final int[] offsets, final int[] positions, final int hits){
			return graduatedCount(offsets, positions, hits, intercept2, divisor2);
		}

		/** Parses two semicolon-separated intercept,divisor pairs; null/empty uses the defaults. */
		public static GraduatedParameters parse(final String value){
			if(value==null || value.isEmpty() || value.equals(DEFAULT_GRADUATED.toString())){
				return DEFAULT_GRADUATED;
			}
			final String[] split=value.split(";", -1);
			if(split.length!=2){
				throw new IllegalArgumentException(
					"diagonalgraduated must be intercept,divisor;intercept,divisor");
			}
			final int[] first=parsePair(split[0]), second=parsePair(split[1]);
			return new GraduatedParameters(first[0], first[1], second[0], second[1]);
		}

		/** Parses exactly two comma-separated integer values. */
		private static int[] parsePair(final String pair){
			final String[] split=pair.split(",", -1);
			if(split.length!=2){
				throw new IllegalArgumentException("diagonalgraduated pairs must be comma-separated");
			}
			return new int[] {Integer.parseInt(split[0]), Integer.parseInt(split[1])};
		}

		/** Rejects bounds that could be negative or divide by zero. */
		private static void validate(final int intercept, final int divisor){
			if(intercept<0 || divisor<=0){
				throw new IllegalArgumentException("Graduated diagonal bounds need intercept>=0 and divisor>0");
			}
		}

		/** Returns the exact pair syntax accepted by parse. */
		@Override
		public String toString(){
			return intercept1+","+divisor1+";"+intercept2+","+divisor2;
		}

		public final int intercept1, divisor1,
			intercept2, divisor2;
	}
}
