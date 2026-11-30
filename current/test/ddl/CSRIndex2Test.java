package test.ddl;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Random;
import java.lang.reflect.Field;

import cardinality.DynamicDemiLog;
import ddl.CSRIndex2;
import ddl.CSRLine;
import ddl.DDLIndex;
import ddl.DDLLoaderMT;
import ddl.DDLRecord;
import parse.Parse;

/** Exact scalar/matrix witnesses for tiled packed-index construction.
 * These finite fixtures make no performance or biological accuracy claim.
 * @author Brian Bushnell, Yoimiya */
public final class CSRIndex2Test{

	public static void main(String[] args){
		if(args.length>0){benchmark(args);return;}
		for(int buckets:new int[]{4,32,64,128}){
			for(int threads:new int[]{1,3}){verify(buckets,threads,false);}
		}
		verify(8,6,false);//Four nonempty worker ranges and two empty trailing ranges.
		verify(64,3,true);
		System.out.println("CSR_INDEX2_TEST_PASS cases=10 packed_offsets ordered_postings scalar_counts matrix_counts ranking tile_tails empty_workers unsigned_values");
	}

	private static void verify(final int buckets,final int threads,final boolean empty){
		final Random random=new Random(20261130L+buckets);
		final char[][] values=new char[73][buckets];
		final ArrayList<DDLRecord> records=new ArrayList<DDLRecord>();
		final DDLIndex matrix=new DDLIndex(buckets);
		for(int id=0; id<values.length; id++){
			for(int b=0; b<buckets; b++){
				values[id][b]=empty || (id+b)%5==0 ? 0 :
					(char)((id+b)%3==0 ? 65535 : (id+b)%3==1 ? 32768 : 1+random.nextInt(65535));
			}
			final DynamicDemiLog ddl=DynamicDemiLog.fromArray(values[id],id,null,7,-1);
			records.add(new DDLRecord(ddl));
			matrix.add(id,values[id],ddl.filledBuckets());
		}
		final CSRIndex2 packed=new CSRIndex2(buckets);
		packed.addAll(records,threads);
		verifyPostings(packed, values);
		check(packed.populatedCells()==matrix.populatedCells(),"Packed/matrix populated cells differ at width="+buckets);
		for(int q=0; q<12; q++){
			final char[] query=values[q].clone();
			if(q==0){Arrays.fill(query,(char)0);}
			else if(q==1){Arrays.fill(query,(char)65535);query[0]=0;}
			final int[] expected=new int[values.length];
			for(int id=0; id<values.length; id++){
				for(int b=0; b<buckets; b++){
					if(query[b]!=0 && query[b]==values[id][b]){expected[id]++;}
				}
			}
			check(Arrays.equals(packed.query(query),expected) && Arrays.equals(matrix.query(query),expected),
				"Every nonempty equal bucket must contribute exactly once; width="+buckets+", threads="+threads+", query="+q);
			final DynamicDemiLog ddl=DynamicDemiLog.fromArray(query,-1,null,7,-1);
			check(Arrays.deepEquals(packed.topHits(ddl,10),matrix.topHits(ddl,10)),
				"Packed construction changed ranked IDs or ties; width="+buckets+", threads="+threads);
		}
	}

	/** Checks every packed word against the original two-pass bucket traversal.
	 * Reflection stays in this fixture so testing adds no public mutable index API. */
	private static void verifyPostings(final CSRIndex2 packed, final char[][] rows){
		final CSRLine[] lines=(CSRLine[])field(CSRIndex2.class, packed, "lines");
		check(rows.length>0 && rows[0].length==lines.length, "Fixture width must match every packed bucket");
		final int[] counts=new int[65536], offsets=new int[65537];
		for(int b=0; b<lines.length; b++){
			Arrays.fill(counts, 0);
			int total=0;
			for(int id=0; id<rows.length; id++){
				final int v=rows[id][b];
				if(v!=0){counts[v]++; total++;}
			}
			offsets[0]=0;
			for(int v=0; v<counts.length; v++){offsets[v+1]=offsets[v]+counts[v];}
			final long[] expectedOffsets=new long[(offsets.length+2)/3];
			for(int v=0; v<offsets.length; v++){
				expectedOffsets[v/3]|=((long)offsets[v])<<(21*(v%3));
			}
			final long[] expectedIds=new long[(total+2)/3];
			Arrays.fill(counts, 0);
			for(int id=0; id<rows.length; id++){
				final int v=rows[id][b];
				if(v!=0){
					final int slot=offsets[v]+counts[v]++;
					expectedIds[slot/3]|=((long)id)<<(21*(slot%3));
				}
			}
			check(Arrays.equals(expectedOffsets, (long[])field(CSRLine.class, lines[b], "packedOffsets")),
				"Original per-value offsets must match every packed word; bucket="+b);
			check(Arrays.equals(expectedIds, (long[])field(CSRLine.class, lines[b], "packedIDs")),
				"Original ascending record order must match every packed posting; bucket="+b);
		}
	}

	private static Object field(final Class<?> type, final Object object, final String name){
		check(object!=null, "Packed-index fixture must not inspect an unpublished/null row: "+name);
		try{
			final Field field=type.getDeclaredField(name);
			field.setAccessible(true);
			return field.get(object);
		}catch(ReflectiveOperationException e){throw new AssertionError("Packed-index test layout changed: "+name, e);}
	}

	/** Times the existing loader and actual production builder separately on a real
	 * reference. A bucket prefix bounds the baseline; it is not a biological grade. */
	private static void benchmark(final String[] args){
		String input=null;
		int threads=1, buckets=4096;
		for(String arg:args){
			final int eq=arg.indexOf('=');
			check(eq>0, "Benchmark arguments must use flag=value: "+arg);
			final String key=arg.substring(0, eq), value=arg.substring(eq+1);
			if(key.equalsIgnoreCase("in")){input=value;}
			else if(key.equalsIgnoreCase("t")){threads=Parse.parseIntKMG(value);}
			else if(key.equalsIgnoreCase("buckets")){buckets=Parse.parseIntKMG(value);}
			else{throw new IllegalArgumentException("Unknown benchmark argument: "+arg);}
		}
		check(input!=null && threads>0 && buckets>0, "Real-reference build benchmark needs in, positive t and buckets");
		final long loadStart=System.nanoTime();
		final ArrayList<DDLRecord> records=DDLLoaderMT.loadFile(input, 25, threads);
		check(!records.isEmpty(), "Real-reference build benchmark must load records");
		Collections.sort(records);//CladeIndex.finishSketches uses the same reference order.
		for(DDLRecord record:records){
			check(record.ddl.maxArray().length>=buckets, "Benchmark prefix exceeds source sketch width");
		}
		final long loadEnd=System.nanoTime();
		final CSRIndex2 index=new CSRIndex2(buckets);
		index.addAll(records, threads);
		final long buildEnd=System.nanoTime();
		check(index.numClades()==records.size(), "Every source record must be represented in the built index");
		System.out.println("records\t"+records.size()+"\nbuckets\t"+buckets+"\nthreads\t"+threads+
			"\nload_seconds\t"+((loadEnd-loadStart)*1e-9)+"\nbuild_seconds\t"+((buildEnd-loadEnd)*1e-9)+
			"\npopulated_cells\t"+index.populatedCells());
		System.out.println("CSR_INDEX2_BUILD_BENCHMARK_PASS");
	}

	private static void check(final boolean condition,final String reason){
		if(!condition){throw new AssertionError(reason);}
	}
}
