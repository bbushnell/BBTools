package idaligner;

import simd.Vector;

/** Portable, guarded entry point for the unchanged 128-bit diagonal kernel.
 * No scalar replacement is implied for this explicitly SIMD-only algorithm.
 * @author Ganyu
 */
public class DiagonalAligner implements IDAligner{
	public DiagonalAligner(){
		engine=Vector.createDiagonalAligner();
		assert(engine!=null) : "simd.Vector must check capability before initializing the diagonal kernel";
	}

	public static <C extends IDAligner> void main(String[] args) throws Exception{
		final StackTraceElement[] stackTrace=Thread.currentThread().getStackTrace();
		@SuppressWarnings("unchecked")
		final Class<C> c=(Class<C>)Class.forName(stackTrace[(stackTrace.length<3 ? 1 : 2)].getClassName());
		Test.testAndPrint(c, args);
	}

	@Override public String name(){return engine.name();}
	@Override public float align(byte[] query, byte[] ref){return engine.align(query, ref);}
	@Override public float align(byte[] query, byte[] ref, int[] pos){return engine.align(query, ref, pos);}
	@Override public float align(byte[] query, byte[] ref, int[] pos, int minScore){return engine.align(query, ref, pos, minScore);}
	@Override public float align(byte[] query, byte[] ref, int[] pos, int start, int stop){return engine.align(query, ref, pos, start, stop);}
	@Override public long loops(){return engine.loops();}
	@Override public void setLoops(long value){engine.setLoops(value);}

	private final IDAligner engine;
}
