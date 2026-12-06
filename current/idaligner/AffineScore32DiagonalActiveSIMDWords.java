package idaligner;

import simd.Vector;

/** Portable entry point for the unchanged vector kernel in simd.
 * Explicit SIMD construction fails clearly when disabled or unavailable.
 * One instance owns reusable worker state and is not thread-safe.
 * @author Ganyu
 */
public final class AffineScore32DiagonalActiveSIMDWords{

	public AffineScore32DiagonalActiveSIMDWords(int match, int substitution, int ambiguity, int insertionOpen, int insertionExtend, int deletionOpen, int deletionExtend){
		this(match, substitution, ambiguity, insertionOpen, insertionExtend, deletionOpen, deletionExtend, false);
	}

	/** FORCE_SIMD may override the user switch, never the capability probe. */
	AffineScore32DiagonalActiveSIMDWords(int match, int substitution, int ambiguity, int insertionOpen, int insertionExtend, int deletionOpen, int deletionExtend, boolean force){
		engine=Vector.createAffineActive(match, substitution, ambiguity, insertionOpen, insertionExtend, deletionOpen, deletionExtend, force);
		assert(engine!=null) : "simd.Vector must provide the validated backend before any score call";
	}

	public static AffineScore32DiagonalActiveSIMDWords msaLike(){
		return new AffineScore32DiagonalActiveSIMDWords(100, -127, 0, -395, -39, -472, -33);
	}

	public int score(byte[] query, byte[] ref, int incumbent){
		return engine.score(query, ref, incumbent);
	}

	public int score(byte[] query, byte[] ref, int refStart, int refEnd, int incumbent){
		return engine.score(query, ref, refStart, refEnd, incumbent);
	}

	long lastDenseCells(){
		return engine.lastDenseCells();
	}

	long lastProcessedCells(){
		return engine.lastProcessedCells();
	}

	long lastVectorChunks(){
		return engine.lastVectorChunks();
	}

	long lastVectorCells(){
		return engine.lastVectorCells();
	}

	static int vectorWidth(){return 8;}
	private final Vector.AffineActive engine;
}
