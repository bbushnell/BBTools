package test.ddl;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import ddl.DDLDimerDiagonal;
import ddl.DDLDimerDiagonal.GraduatedParameters;
import ddl.DDLDimerDiagonal.Mode;
import ddl.DDLDimerDiagonal.Workspace;
import ddl.DDLFamilySearch.DiagonalResult;

/** Checks packed numeric rows against a direct equality scan and offset counts. */
public final class DDLDimerDiagonalScoreTest {
	private static final long RADIX=65536;
	private static final GraduatedParameters DEFAULTS=new GraduatedParameters(3, 20, 2, 25);
	private static final GraduatedParameters CUSTOM=new GraduatedParameters(1, 4, 4, 9);

	public static void main(String[] args){
		final ScoreCheck check=new ScoreCheck();
		check.extremeBounds();
		if(args.length>0 && args[0].equals("extreme-bounds")){
			return;
		}
		final long[] query={
			pack(0, 1), pack(0, 65535), pack(1, 5), pack(1, 6), pack(7, 20), pack(7, 25),
			pack(13, 3), pack(32767, 32768), pack(32767, 65535)
		};
		final long[] reference={
			pack(0, 1), pack(0, 65535), pack(1, 4), pack(1, 5), pack(7, 17), pack(7, 22),
			pack(16, 3), pack(32767, 32767), pack(32767, 65534)
		};
		check.suite(query, query.length, reference, true);
		check.suite(query, query.length-1, reference, true);
		check.suite(reference, reference.length, query, true);
		check.suite(new long[]{pack(1, 65535)}, 1, new long[]{pack(2, 65535)}, true);

		final long[] repeatedQuery=new long[13], repeatedReference=new long[12];
		for(int i=0; i<repeatedQuery.length; i++){repeatedQuery[i]=pack(17, 5+i*3);}
		for(int i=0; i<repeatedReference.length; i++){repeatedReference[i]=pack(17, 5+i*2);}
		check.suite(repeatedQuery, repeatedQuery.length, repeatedReference, true);
		require(check.work.offsets.length>=156, "Scratch did not grow for repeated keys");
		check.suite(query, 0, reference, true);
		check.suite(query, query.length, new long[0], true);
		check.suite(new long[0], 0, new long[0], true);
		check.suite(new long[]{pack(32768, 1), pack(65536, 32768), pack(65536, 65535)}, 3,
				new long[]{pack(0, 1), pack(32768, 65535), pack(65536, 32769)}, false);
		System.out.println("DDL_DIMER_DIAGONAL_SCORE_TEST_PASS comparisons="+check.comparisons);
	}

	private static long pack(long key, int position){return key*RADIX+position;}

	private static int[] intRow(long[] packed){
		final int[] ints=new int[packed.length];
		for(int i=0; i<ints.length; i++){ints[i]=(int)packed[i];}
		return ints;
	}

	private static DiagonalResult reference(long[] query, int size, long[] target, int span, Mode mode,
			int pin, GraduatedParameters bounds){
		final List<Integer> offsets=new ArrayList<>();
		final Set<Long> visited=new HashSet<>();
		final boolean allPairs=mode==Mode.GRADED_ALL_PAIRS;
		int graduatedFirst=0, graduatedSecond=0;
		for(int i=0; i<size; i++){
			final long word=query[i]/RADIX, qPosition=query[i]%RADIX;
			for(long packed : target){
				if(packed/RADIX!=word || (!allPairs && !visited.add(word))){continue;}
				final int offset=(int)(qPosition-packed%RADIX);
				offsets.add(offset);
				if(Math.abs((long)offset)<=bounds.intercept1+qPosition/bounds.divisor1){graduatedFirst++;}
				if(Math.abs((long)offset)<=bounds.intercept2+qPosition/bounds.divisor2){graduatedSecond++;}
			}
		}
		offsets.sort(Integer::compare);
		final DiagonalResult result=new DiagonalResult();
		result.matches=offsets.size();
		result.countY1=adjacent(offsets, 1);
		result.countY3=adjacent(offsets, 3);
		result.countY6=adjacent(offsets, 6);
		if(allPairs){
			result.filterHits=adjacent(offsets, span);
			result.score=offsets.isEmpty() ? 0d : 1d;
			for(int i=1; i<offsets.size(); i++){
				final long gap=(long)offsets.get(i)-offsets.get(i-1);
				result.score+=4.0/(4+gap);
			}
			result.relativeY0=result.relativeY1=result.relativeY3=-1;
			result.absoluteY0=result.absoluteY1=result.absoluteY3=-1;
			result.graduated3_20=result.graduated2_25=-1;
		}else{
			result.explicitCounts=true;
			result.relativeY0=relative(offsets, 0);
			result.relativeY1=relative(offsets, 1);
			result.relativeY3=relative(offsets, 3);
			result.absoluteY0=absolute(offsets, pin, 0);
			result.absoluteY1=absolute(offsets, pin, 1);
			result.absoluteY3=absolute(offsets, pin, 3);
			result.graduated3_20=graduatedFirst;
			result.graduated2_25=graduatedSecond;
			switch(mode){
				case RELATIVE_SPAN: result.filterHits=relative(offsets, span); break;
				case ABSOLUTE_PIN: result.filterHits=absolute(offsets, pin, span); break;
				case GRADUATED_3_20: result.filterHits=graduatedFirst; break;
				case GRADUATED_2_25: result.filterHits=graduatedSecond; break;
				default: throw new AssertionError(mode);
			}
		}
		return result;
	}

	private static int adjacent(List<Integer> offsets, int span){
		int count=offsets.isEmpty() ? 0 : 1;
		for(int i=1; i<offsets.size(); i++){
			if((long)offsets.get(i)-offsets.get(i-1)<=span){count++;}
		}
		return count;
	}

	private static int relative(List<Integer> offsets, int span){
		int best=0;
		for(int start : offsets){
			int count=0;
			for(int value : offsets){if(value>=start && value<=(long)start+span){count++;}}
			best=Math.max(best, count);
		}
		return best;
	}

	private static int absolute(List<Integer> offsets, int pin, int span){
		int count=0;
		for(int value : offsets){if(Math.abs((long)value-pin)<=span){count++;}}
		return count;
	}

	private static int[] counts(DiagonalResult d){
		return new int[]{d.matches, d.countY1, d.countY3, d.countY6, d.filterHits,
				d.relativeY0, d.relativeY1, d.relativeY3, d.absoluteY0, d.absoluteY1, d.absoluteY3,
				d.graduated3_20, d.graduated2_25};
	}

	private static void require(boolean ok, String message){
		if(!ok){throw new AssertionError(message);}
	}

	private static final class ScoreCheck {
		void suite(long[] query, int size, long[] target, boolean alsoInt){
			final long[] queryBefore=query.clone(), targetBefore=target.clone();
			final int[] intQuery=alsoInt ? intRow(query) : null;
			final int[] intTarget=alsoInt ? intRow(target) : null;
			for(Mode mode : Mode.values()){
				for(int span : new int[]{0, 1, 3, 7, 131068}){
					for(int pin : new int[]{-65534, -1, 0, 65534}){
						for(GraduatedParameters bounds : new GraduatedParameters[]{DEFAULTS, CUSTOM}){
							final DiagonalResult expected=reference(query, size, target, span, mode, pin, bounds);
							verify(DDLDimerDiagonal.score(query, size, target, span, mode, pin, bounds, work, out),
									expected, mode+" long");
							if(alsoInt){
								verify(DDLDimerDiagonal.score(intQuery, size, intTarget, span, mode, pin, bounds,
										work, out), expected, mode+" int");
								if(mode!=Mode.GRADED_ALL_PAIRS){
									expected.score=reference(query, size, target, span, Mode.GRADED_ALL_PAIRS,
											pin, bounds).score;
									verify(DDLDimerDiagonal.scoreWithLegacySort(intQuery, size, intTarget, span,
											mode, pin, bounds, work, out), expected, mode+" mixed");
								}
							}
						}
					}
				}
			}
			require(Arrays.equals(query, queryBefore) && Arrays.equals(target, targetBefore), "Changed borrowed long row");
			if(alsoInt){
				require(Arrays.equals(intQuery, intRow(queryBefore)) && Arrays.equals(intTarget, intRow(targetBefore)),
						"Changed borrowed int row");
			}
		}

		void verify(DiagonalResult actual, DiagonalResult expected, String label){
			require(actual==out, "Unexpected output object");
			if(actual.score!=expected.score || actual.explicitCounts!=expected.explicitCounts ||
					!Arrays.equals(counts(actual), counts(expected))){
				throw new AssertionError(label+" expected "+expected.score+" "+Arrays.toString(counts(expected))+
						", observed "+actual.score+" "+Arrays.toString(counts(actual)));
			}
			comparisons++;
		}

		void extremeBounds(){
			final long[] query={pack(1, 5)}, below={pack(1, 6)};
			final GraduatedParameters max=new GraduatedParameters(Integer.MAX_VALUE, 1, Integer.MAX_VALUE, 1);
			int mismatches=0;
			for(boolean ints : new boolean[]{true, false}){
				mismatches+=extreme(ints, query, query, Mode.ABSOLUTE_PIN, Integer.MIN_VALUE, DEFAULTS);
				mismatches+=extreme(ints, query, below, Mode.ABSOLUTE_PIN, Integer.MAX_VALUE, DEFAULTS);
				mismatches+=extreme(ints, query, query, Mode.GRADUATED_3_20, 0, max);
				mismatches+=extreme(ints, query, query, Mode.GRADUATED_2_25, 0, max);
			}
			require(mismatches==0, "Extreme scoring bounds differed in "+mismatches+" checks");
		}

		int extreme(boolean ints, long[] query, long[] target, Mode mode, int pin, GraduatedParameters bounds){
			final DiagonalResult expected=reference(query, query.length, target, 0, mode, pin, bounds);
			final DiagonalResult actual=ints
					? DDLDimerDiagonal.score(intRow(query), query.length, intRow(target), 0, mode, pin, bounds, work, out)
					: DDLDimerDiagonal.score(query, query.length, target, 0, mode, pin, bounds, work, out);
			System.out.println((ints ? "int" : "long")+" "+mode+" pin="+pin+" bounds="+bounds+
					" expected_filter_hits="+expected.filterHits+" observed_filter_hits="+actual.filterHits);
			return Arrays.equals(counts(actual), counts(expected)) ? 0 : 1;
		}

		final Workspace work=new Workspace();
		final DiagonalResult out=new DiagonalResult();
		int comparisons;
	}
}
