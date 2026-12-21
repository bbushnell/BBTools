package test.ddl;

import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.SSUServer;

/** Exercises reference startup without opening an HTTP listener. */
public final class SSUServerReferenceTest{
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ssu-server-refs-");
		Path zero=dir.resolve("zero.tsv"), headers=dir.resolve("headers.tsv");
		Path ref=dir.resolve("named=one.tsv"), prefix=dir.resolve("named");
		try{
			Files.createFile(zero);
			Files.write(headers,Arrays.asList("#k\t19","#exponent\t4"),StandardCharsets.US_ASCII);
			Files.write(ref,Arrays.asList("#k\t19","#exponent\t4","#name\tone","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			Files.write(prefix,Arrays.asList("#k\t19","#exponent\t4","#name\tone","0\t1\t2\t3","#name\ttwo","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			loadOne("ref="+ref,"t=1");
			loadOne("ref16s="+zero,"ref18s="+ref,"t=2");
			loadOne("ref16s="+ref,"ref18s="+headers,"t=1");
			rejectEmpty(new Path[]{zero},"ref="+zero,"t=1");
			rejectEmpty(new Path[]{headers},"ref="+headers,"t=2");
			rejectEmpty(new Path[]{zero,headers},"ref16s="+zero,"ref18s="+headers,"t=2");
		}finally{
			for(Path path : Arrays.asList(zero,headers,ref,prefix,dir)){Files.deleteIfExists(path);}
		}
	}

	private static SSUServer load(String[] args) throws Exception{
		SSUServer server=new SSUServer(args);
		Method method=SSUServer.class.getDeclaredMethod("loadReferences");
		method.setAccessible(true);
		method.invoke(server);
		return server;
	}

	private static void loadOne(String... args) throws Exception{
		SSUServer server=load(args);
		Field count=SSUServer.class.getDeclaredField("nRefs");
		count.setAccessible(true);
		if(count.getInt(server)!=1){throw new AssertionError("Expected one loaded reference for "+Arrays.toString(args));}
	}

	private static void rejectEmpty(Path[] paths, String... args) throws Exception{
		try{load(args);}
		catch(InvocationTargetException e){
			Throwable cause=e.getCause();
			if(!(cause instanceof IllegalArgumentException) || !cause.getMessage().contains("No reference sketches")){throw e;}
			for(Path p : paths){if(!cause.getMessage().contains(p.toString())){throw new AssertionError("Missing path "+p,cause);}}
			return;
		}
		throw new AssertionError("Accepted an empty reference set: "+Arrays.toString(args));
	}
}
