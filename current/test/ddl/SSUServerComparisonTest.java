package test.ddl;

import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;

import cardinality.DynamicDemiLog;
import ddl.DDLFormatter;
import ddl.DDLIndexBase;
import ddl.DDLRecord;
import ddl.SSUServer;

/** A failed request worker must not publish a partial report or affect the next request. */
public final class SSUServerComparisonTest{
	public static void main(String[] args) throws Exception{
		Method compare=SSUServer.class.getDeclaredMethod("compareAndFormat",ArrayList.class,DDLFormatter.class,
				boolean.class,int.class,int.class,int.class);
		compare.setAccessible(true);
		testHitLimits(compare);
		for(int threads : new int[]{1,2}){
			SSUServer server=new SSUServer(new String[]{"t="+threads});
			ArrayList<DDLRecord> refs=new ArrayList<>(Arrays.asList(record("reference")));
			DDLIndexBase index=DDLIndexBase.create(4);
			index.addAll(refs,threads);
			set(server,"refs",refs);
			set(server,"nRefs",1);
			set(server,"index",index);
			ArrayList<DDLRecord> queries=new ArrayList<>(Arrays.asList(record("first"),record("second")));
			RuntimeException failure=new IllegalStateException("fixture comparison failure");
			ArrayList<DDLRecord> failing=new ArrayList<DDLRecord>(queries){
				private static final long serialVersionUID=1L;
				@Override public DDLRecord get(int i){
					if(i==1){throw failure;}
					return super.get(i);
				}
			};
			for(boolean json : new boolean[]{false,true}){
				String good=report(compare,server,queries,json);
				if(!good.contains("first") || !good.contains("second")){throw new AssertionError(good);}
				try{
					String partial=report(compare,server,failing,json);
					throw new AssertionError("Worker failure returned a report: "+partial);
				}catch(InvocationTargetException e){
					if(!(e.getCause() instanceof IllegalStateException) || e.getCause().getCause()!=failure){throw e;}
				}
				String next=report(compare,server,queries,json);
				if(!next.contains("first") || !next.contains("second")){throw new AssertionError(next);}
				if(!json && !good.equals(next)){throw new AssertionError("TSV changed after the failed request");}
			}
		}
		for(int threads : new int[]{0,-1}){
			try{
				new SSUServer(new String[]{"threads="+threads});
				throw new AssertionError("Accepted "+threads+" comparison threads");
			}catch(IllegalArgumentException e){if(!e.getMessage().contains("threads")){throw e;}}
		}
	}

	private static void testHitLimits(Method compare) throws Exception{
		SSUServer server=new SSUServer(new String[]{"t=1"});
		char[] query=new char[64];
		Arrays.fill(query,(char)100);
		ArrayList<DDLRecord> queries=new ArrayList<>();
		queries.add(new DDLRecord(DynamicDemiLog.fromArray(query,1,"query",19),1,-1,"query"));
		ArrayList<DDLRecord> refs=new ArrayList<>();
		for(int i=0; i<26; i++){
			boolean eligible=i>=24;
			String name=(eligible ? "eligible-" : "below-")+i;
			char[] registers=new char[64];
			Arrays.fill(registers,(char)99);
			Arrays.fill(registers,0,eligible ? 10 : 9,(char)100);
			if(eligible){Arrays.fill(registers,37,64,(char)101);}
			refs.add(new DDLRecord(DynamicDemiLog.fromArray(registers,i,name,19),i,-1,name));
		}
		DDLIndexBase index=DDLIndexBase.create(64);
		index.addAll(refs,1);
		set(server,"refs",refs);
		set(server,"nRefs",refs.size());
		set(server,"index",index);
		for(int buffer : new int[]{0,40}){
			for(int limit : new int[]{0,1,2,3}){
				byte[] bytes=(byte[])compare.invoke(server,queries,new DDLFormatter(),false,limit,10,buffer);
				String output=new String(bytes,StandardCharsets.UTF_8);
				String[] lines=output.split("\n");
				if(lines.length!=1+Math.min(limit,2) || output.contains("below-")){throw new AssertionError(output);}
				if(limit>=2 && !(output.contains("eligible-24") && output.contains("eligible-25"))){
					throw new AssertionError("Lost a tied eligible hit: "+output);
				}
			}
		}
	}

	private static DDLRecord record(String name){
		return new DDLRecord(DynamicDemiLog.fromArray(new char[]{0,1,2,3},1,name,19),1,-1,name);
	}

	private static void set(SSUServer server,String name,Object value) throws Exception{
		Field field=SSUServer.class.getDeclaredField(name);
		field.setAccessible(true);
		field.set(server,value);
	}

	private static String report(Method compare, SSUServer server, ArrayList<DDLRecord> queries, boolean json) throws Exception{
		DDLFormatter format=new DDLFormatter();
		format.printQueryName=true;
		if(json){format.format=DDLFormatter.FORMAT_JSON;}
		byte[] bytes=(byte[])compare.invoke(server,queries,format,json,1,1,0);
		return new String(bytes,StandardCharsets.UTF_8);
	}
}
