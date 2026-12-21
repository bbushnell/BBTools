package test.ddl;

import java.lang.reflect.Constructor;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;

import cardinality.DynamicDemiLog;
import ddl.CSRIndex2;
import ddl.CSRLine;
import ddl.DDLRecord;
import ddl.MapStressTest;
import map.IntHashSet;
import map.LongObjectMap;

/** Independent small storage witnesses without external reference data. */
public final class DDLStorageControl {

	public static void main(String[] args) throws Exception{
		String mode=(args.length==0 ? "all" : args[0]);
		switch(mode){
			case "all": checkPacked(); checkMap(); checkGenerator(); break;
			case "packed": checkPacked(); break;
			case "map": checkMap(); break;
			case "generator": checkGenerator(); break;
			case "oversize": checkOversize(); break;
			default: throw new IllegalArgumentException(mode);
		}
		System.out.println("DDL_STORAGE_CONTROL_PASS "+mode);
	}

	private static void checkPacked() throws Exception{
		int[] offsets={0, 0, 3, 5, 5, 7, 9, 9};
		Constructor<CSRLine> constructor=CSRLine.class.getDeclaredConstructor(int[].class, int.class, int.class);
		constructor.setAccessible(true);
		CSRLine line=constructor.newInstance(offsets, 9, 7);
		Method offset=method(CSRLine.class, "offsetAt", int.class);
		Method set=method(CSRLine.class, "setID", int.class, int.class);
		Method accumulate=method(CSRLine.class, "accumulate", int.class, int[].class);
		int[] ids={0, 4, 7, 1, 4, 2, 4, 0, 8};
		for(int i=0; i<ids.length; i++){set.invoke(line, i, ids[i]);}
		for(int i=0; i<offsets.length; i++){
			check((int)offset.invoke(line, i)==offsets[i], "Wrong packed offset at "+i);
		}
		int[] counts={0, 0, 0, 0, 1, 0, 0, 0, 0};
		check((long)accumulate.invoke(line, 1, counts)==3, "First run has three postings");
		check((long)accumulate.invoke(line, 3, counts)==0, "Empty run contributed work");
		check((long)accumulate.invoke(line, 4, counts)==2, "Fourth run has two postings");
		check(Arrays.equals(counts, new int[]{1, 0, 1, 0, 3, 0, 0, 1, 0}), "Wrong posting accumulation");
		check((long)method(CSRLine.class, "populatedCells").invoke(line)==4, "Wrong occupied-cell count");

		char[][] refs={{32768,0,4,0}, {7,1,4,0}, {32768,1,0,0}};
		ArrayList<DDLRecord> records=new ArrayList<>();
		for(char[] row : refs){records.add(new DDLRecord(DynamicDemiLog.fromArray(row, -1, null, 25)));}
		for(int threads : new int[]{1, 3}){
			CSRIndex2 index=new CSRIndex2(4);
			index.addAll(records, threads);
			check(Arrays.equals(index.query(new char[]{32768,1,4,0}), new int[]{2,2,2}), "Wrong index counts");
			check(index.populatedCells()==4 && index.totalIndexWork()==6 && index.totalCandidates()==3,
				"Wrong index accounting");
		}
	}

	private static void checkMap(){
		LongObjectMap<IntHashSet> map=new LongObjectMap<>(4, IntHashSet.class);
		long[] keys={Long.MIN_VALUE, -1, 0, 1, 31, 32, 33, 64, Long.MAX_VALUE};
		for(int i=0; i<keys.length; i++){
			IntHashSet members=new IntHashSet(4);
			members.add(i);
			members.add(i+100);
			members.add(i);
			check(map.put(keys[i], members)==null, "New key overwrote a value");
		}
		check(map.size()==keys.length, "Map lost keys");
		for(int i=0; i<keys.length; i++){
			IntHashSet members=map.get(keys[i]);
			check(members!=null && members.size()==2 && members.contains(i) && members.contains(i+100),
				"Set members differ for key "+keys[i]);
		}
		IntHashSet replacement=new IntHashSet(4);
		replacement.add(42);
		check(map.put(0, replacement).contains(2) && map.get(0)==replacement, "Replacement did not keep its key");
		check(map.remove(0)==replacement && !map.contains(0) && map.size()==keys.length-1, "Removal did not keep the other keys");
		for(long key : keys){if(key!=0){check(map.contains(key), "Removal lost key "+key);}}
	}

	private static void checkGenerator() throws Exception{
		Method size=method(MapStressTest.class, "setSize", long.class, int.class);
		Method key=method(MapStressTest.class, "key", long.class);
		HashSet<Long> keys=new HashSet<>();
		boolean even=false, odd=false;
		for(long i=0; i<1200; i++){
			int members=(int)size.invoke(null, i, 2);
			check(members>=1 && members<=2, "Set size exceeds its cap at row "+i);
			long value=(long)key.invoke(null, i);
			check(keys.add(value), "Repeated generated key");
			if((value&1)==0){even=true;}else{odd=true;}
		}
		check(even && odd, "The generator discarded a key bit");
		method(MapStressTest.class, "run", long.class, int.class).invoke(null, 1200L, 2);
		reject(() -> MapStressTest.main(new String[]{"0", "0"}));
		reject(() -> MapStressTest.main(new String[]{Long.toString(1L<<60), "1"}));
	}

	private static void checkOversize(){
		ArrayList<DDLRecord> reportedSize=new ArrayList<DDLRecord>(){
			@Override public int size(){return 1<<21;}
		};
		new CSRIndex2(4, 32).addAll(reportedSize, 1);
		throw new AssertionError("Oversized packed storage was accepted");
	}

	private static void reject(Runnable runnable){
		try{
			runnable.run();
			throw new AssertionError("Invalid stress-test bounds were accepted");
		}catch(IllegalArgumentException expected){}
	}

	private static Method method(Class<?> type, String name, Class<?>... parameters) throws Exception{
		Method method=type.getDeclaredMethod(name, parameters);
		method.setAccessible(true);
		return method;
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}
}
