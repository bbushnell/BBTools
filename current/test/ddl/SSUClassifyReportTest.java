package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;

import ddl.SSUClassifyTest;
import stream.Read;

/** Checks that reported counts come from completed work, including empty categories. */
public final class SSUClassifyReportTest {
	public static void main(String[] args) throws Exception{
		Method classify=SSUClassifyTest.class.getDeclaredMethod("classifyAll", ArrayList.class,
			byte[].class, byte[].class, byte[][].class, byte[][].class, int.class);
		classify.setAccessible(true);
		byte[] a=new byte[100], c=new byte[100];
		Arrays.fill(a, (byte)'A');
		Arrays.fill(c, (byte)'C');
		ArrayList<Read> reads=new ArrayList<>();
		reads.add(new Read(a, null, 0)); reads.add(new Read(c, null, 1));
		Object[] input={reads, a, c, new byte[][]{a}, new byte[][]{c}, 1};
		for(int workers : new int[]{1,2,8}){
			input[5]=workers;
			int[] got=(int[])classify.invoke(null, input);
			if(!Arrays.equals(got, new int[]{0,1})){throw new AssertionError(Arrays.toString(got));}
		}
		input[5]=0;
		expectFailure(classify, input, IllegalArgumentException.class);
		reads.set(1,null);
		input[5]=2;
		Throwable failure=expectFailure(classify, input, IllegalStateException.class);
		if(!(failure.getCause() instanceof NullPointerException)){throw new AssertionError(failure);}
		reads.clear();
		if(((int[])classify.invoke(null,input)).length!=0){throw new AssertionError("Empty input produced results");}

		Method report=SSUClassifyTest.class.getDeclaredMethod("printResults", int[].class, int[].class, int[].class);
		report.setAccessible(true);
		ByteArrayOutputStream buffer=new ByteArrayOutputStream();
		PrintStream old=System.err;
		try(PrintStream capture=new PrintStream(buffer)){
			System.setErr(capture);
			report.invoke(null, new int[]{0,1}, new int[]{1}, new int[0]);
		}finally{System.setErr(old);}
		String text=buffer.toString("UTF-8");
		if(!text.matches("(?s).*ITS\\s+0\\s+N/A\\s+N/A\\s+N/A\\s+N/A\\s*") ||
			text.contains("NaN") || !text.matches("(?s).*16S\\s+2\\s+1\\s+1\\s+0\\s+0\\s+18S.*")){
			throw new AssertionError(text);
		}
	}

	private static Throwable expectFailure(Method method, Object[] args, Class<? extends Throwable> type) throws Exception{
		try{method.invoke(null,args);}
		catch(InvocationTargetException e){
			if(type.isInstance(e.getCause())){return e.getCause();}
			throw e;
		}
		throw new AssertionError("Classification returned a result after a failure");
	}
}
