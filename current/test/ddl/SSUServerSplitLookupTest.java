package test.ddl;

import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

import ddl.SSUServer;
import json.JsonObject;
import json.JsonParser;
import map.IntObjectMap;
import structures.ByteBuilder;

/** A split reference declares the marker independently of optional sequence-map coverage. */
public final class SSUServerSplitLookupTest{
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ssu-split-lookup-");
		Path small=dir.resolve("small.tsv"),large=dir.resolve("large.tsv");
		try{
			for(Path path : Arrays.asList(small,large)){
				Files.write(path,Arrays.asList("#k\t19","#exponent\t4","#tid\t71","#name\tShared alpha","0\t1\t2\t3",
					"#tid\t72","#name\tShared beta","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			}
			SSUServer server=new SSUServer(new String[]{"t=1","buckets=4","ref16s="+small,"ref18s="+large});
			IntObjectMap<byte[]> map16=new IntObjectMap<>(2,byte[].class), map18=new IntObjectMap<>(2,byte[].class);
			map16.put(71,new byte[]{'A','A','A','A'});
			map18.put(72,new byte[]{'C','C','C','C'});
			set(server,"maps",new IntObjectMap<?>[]{map16,map18});
			for(String method : new String[]{"loadReferenceIndex","buildLookupMaps"}){
				Method m=SSUServer.class.getDeclaredMethod(method);
				m.setAccessible(true);
				m.invoke(server);
			}
			set(server,"nRefs",4);
			Class<?> handlerClass=Class.forName("ddl.SSUServer$UniversalHandler");
			Constructor<?> constructor=handlerClass.getDeclaredConstructor(SSUServer.class);
			constructor.setAccessible(true);
			Object handler=constructor.newInstance(server);
			Method response=handlerClass.getDeclaredMethod("getResponse",ByteBuilder.class);
			response.setAccessible(true);
			for(boolean json : new boolean[]{false,true}){
				check(handler,response,json,"//tid=71\n","71\t16S\tShared alpha\tAAAA","71\t18S\tShared alpha\t-");
				check(handler,response,json,"//name=Shared alpha\n//18s\n","71\t18S\tShared alpha\t-");
				check(handler,response,json,"//name=S.beta\n//16s\n","72\t16S\tShared beta\t-");
				check(handler,response,json,"//tid=72\n//ssu\n","72\t16S\tShared beta\t-","72\t18S\tShared beta\tCCCC");
				check(handler,response,json,"//tid=71\n//its\n");
				checkComparisons(handler,response,json);
			}
		}finally{
			for(Path p : Arrays.asList(small,large,dir)){Files.deleteIfExists(p);}
		}
	}

	private static void checkComparisons(Object handler,Method response,boolean json) throws Exception{
		ByteBuilder body=new ByteBuilder();
		if(json){body.append("//json\n");}
		body.append("//records=4\n//minhits=0\n//sequence=t\n//literal=");
		for(int i=0;i<16;i++){body.append("ACGT");}
		body.nl();
		String text=new String((byte[])response.invoke(handler,body),StandardCharsets.UTF_8);
		HashSet<String> wanted=new HashSet<>(Arrays.asList("71:16S","71:18S","72:16S","72:18S"));
		if(json){
			Object[] rows=new JsonParser().parseJsonObject(text).getArray("results");
			for(Object item : rows){
				JsonObject row=(JsonObject)item;
				String key=row.getInt("TaxID")+":"+row.getString("Type");
				String sequence=expectedSequence(key);
				if(!wanted.remove(key) || !sequence.equals(row.getString("Sequence")) ||
						!Integer.valueOf(64).equals(row.getInt("qLen")) ||
						!Integer.valueOf(sequence.equals("-") ? 0 : sequence.length()).equals(row.getInt("rLen"))){
					throw new AssertionError(text);
				}
			}
		}else{
			String[] lines=text.split("\n");
			List<String> columns=Arrays.asList(lines[0].split("\t"));
			for(int i=1;i<lines.length;i++){
				String[] fields=lines[i].split("\t");
				String key=fields[columns.indexOf("TID")]+":"+fields[columns.indexOf("Type")];
				String sequence=expectedSequence(key);
				if(!wanted.remove(key) || !sequence.equals(fields[columns.indexOf("Sequence")])){throw new AssertionError(text);}
				if(sequence.equals("-") && (!fields[columns.indexOf("rLen")].equals("0") || !fields[columns.indexOf("ANI")].equals("-"))){
					throw new AssertionError(text);
				}
			}
		}
		if(!wanted.isEmpty()){throw new AssertionError(text);}
	}

	private static String expectedSequence(String key){
		return key.equals("71:16S") ? "AAAA" : key.equals("72:18S") ? "CCCC" : "-";
	}

	private static void set(SSUServer server,String name,Object value) throws Exception{
		Field field=SSUServer.class.getDeclaredField(name);
		field.setAccessible(true);
		field.set(server,value);
	}

	private static void check(Object handler,Method response,boolean json,String query,String... expected) throws Exception{
		ByteBuilder body=new ByteBuilder();
		if(json){body.append("//json\n");}
		body.append(query);
		String text=new String((byte[])response.invoke(handler,body),StandardCharsets.UTF_8);
		if(json){
			JsonObject report=new JsonParser().parseJsonObject(text);
			Object[] rows=report.getArray("results");
			if(report.getInt("match_count")!=expected.length || rows.length!=expected.length){throw new AssertionError(text);}
			for(int i=0;i<rows.length;i++){
				JsonObject row=(JsonObject)rows[i];
				String actual=row.getInt("TaxID")+"\t"+row.getString("Type")+"\t"+row.getString("Name")+"\t"+row.getString("Sequence");
				if(!expected[i].equals(actual)){throw new AssertionError(text);}
			}
		}else{
			String[] lines=text.split("\n");
			if(!Arrays.equals(Arrays.copyOfRange(lines,1,lines.length),expected)){throw new AssertionError(text);}
		}
	}
}
