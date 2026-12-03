package test.jgi;

import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;

import dna.Data;
import fileIO.PipeThread;
import fileIO.ReadWrite;
import shared.Shared;

/**
 * Diagnostic byte-copy experiment that mixes status messages with input bytes on stdout.
 * The main entry point selects input differently on Windows and other platforms.
 * This is not a clean-output decompression interface or a child-process success check.
 *
 * @author Brian Bushnell
 * @date Jan 22, 2013
 *
 */
public class RedirectTest{

	/**
	 * Prints diagnostics and copies input bytes to stdout until a read is nonpositive.
	 * Windows delegates input selection to ReadWrite with both flags false; other platforms
	 * execute the literal gunzip command and start a thread forwarding stderr.
	 * When reached, cleanup closes input and child stderr, then flushes borrowed stdout
	 * through ReadWrite.close; its error flag is ignored. No child-status wait or stderr
	 * thread join occurs, and exceptions can skip subsequent cleanup.
	 * @param args First argument is the input path; no usage validation is performed
	 * @throws IOException If process startup or propagated stream operations fail
	 */
	public static void main(String[] args) throws IOException{
		String fin=args[0];
//		String fout=args[1];

		System.out.println("fin="+fin);

		InputStream in=null;
		final OutputStream os=System.out;
		InputStream es=null;
		Process p=null;

		System.out.println("Samtools="+Data.SAMTOOLS());
		System.out.println("Gzip="+Data.GZIP());
		System.out.println("Pigz="+Data.PIGZ());
		System.out.println("Gunzip="+Data.GUNZIP());

		if(Shared.WINDOWS){
			System.out.println("WINDOWS");
			in=ReadWrite.getInputStream(fin, false, false);
		}else{
			System.out.println("LINUX");
			p=Runtime.getRuntime().exec("gunzip -c -d "+fin);
			in=p.getInputStream();
			es=p.getErrorStream();
			assert(es!=null);
			PipeThread et=new PipeThread(es, System.err);
			et.start();
			System.out.println(p);
		}

		final byte[] buf=new byte[4096];
		for(int len=in.read(buf); len>0; len=in.read(buf)){os.write(buf, 0, len);}

		in.close();
		if(es!=null){es.close();}
		ReadWrite.close(os);
	}

	/**
	 * Alternate copy experiment, not the JVM entry point. Selects input through ReadWrite
	 * and copies to stdout until a read is nonpositive, without explicit close or flush.
	 * @param args Requires an input path and a second argument that is read but unused
	 * @throws IOException If propagated stream operations fail
	 */
	public static void main_0(String[] args) throws IOException{
		String fin=args[0];
		String fout=args[1];

		InputStream in=ReadWrite.getInputStream(fin, false, false);
		OutputStream os=System.out;
		byte[] buf=new byte[4096];

		for(int len=in.read(buf); len>0; len=in.read(buf)){os.write(buf, 0, len);}
	}
}
