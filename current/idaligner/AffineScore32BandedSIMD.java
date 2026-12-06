package idaligner;

import simd.Vector;

/** Portable entry point for the unchanged vector kernel in simd.
 * Explicit SIMD construction fails clearly when disabled or unavailable.
 * One instance owns reusable worker state and is not thread-safe.
 * @author Ganyu
 */
public final class AffineScore32BandedSIMD{

	public AffineScore32BandedSIMD(int match, int substitution, int ambiguity, int insertionOpen, int insertionExtend, int deletionOpen, int deletionExtend){
		this(match, substitution, ambiguity, insertionOpen, insertionExtend, deletionOpen, deletionExtend, false);
	}

	/** FORCE_SIMD may override the user switch, never the capability probe. */
	AffineScore32BandedSIMD(int match, int substitution, int ambiguity, int insertionOpen, int insertionExtend, int deletionOpen, int deletionExtend, boolean force){
		engine=Vector.createAffineBanded(match, substitution, ambiguity, insertionOpen, insertionExtend, deletionOpen, deletionExtend, force);
		assert(engine!=null) : "simd.Vector must provide the validated backend before any score call";
	}

	public static AffineScore32BandedSIMD msaLike(){
		return new AffineScore32BandedSIMD(100, -127, 0, -395, -39, -472, -33);
	}

	public int score(byte[] query, byte[] ref, int centerDiagonal, int halfWidth){
		return engine.score(query, ref, centerDiagonal, halfWidth);
	}

	public int score(byte[] query, byte[] ref, int refStart, int refEnd, int centerDiagonal, int halfWidth){
		return engine.score(query, ref, refStart, refEnd, centerDiagonal, halfWidth);
	}

	public int scoreWithEndpoint(byte[] query, byte[] ref, int centerDiagonal, int halfWidth, int[] result){
		return engine.scoreWithEndpoint(query, ref, centerDiagonal, halfWidth, result);
	}

	public int scoreWithEndpoint(byte[] query, byte[] ref, int refStart, int refEnd, int centerDiagonal, int halfWidth, int[] result){
		return engine.scoreWithEndpoint(query, ref, refStart, refEnd, centerDiagonal, halfWidth, result);
	}

	long lastDenseCells(){
		return engine.lastDenseCells();
	}

	long lastVisitedCells(){
		return engine.lastVisitedCells();
	}

	long lastVectorChunks(){
		return engine.lastVectorChunks();
	}

	long lastVectorCells(){
		return engine.lastVectorCells();
	}

	int lastBestColumn(){
		return engine.lastBestColumn();
	}

	int lastBestRefStop(){
		return engine.lastBestRefStop();
	}

	int lastBestState(){
		return engine.lastBestState();
	}

	public boolean lastBestOnCorridorEdge(){
		return engine.lastBestOnCorridorEdge();
	}

	static int vectorWidth(){return 8;}
	static int scoreArrayCount(){return 9;}
	public static final int MATCH_STATE=0;
	public static final int DELETION_STATE=1;
	public static final int INSERTION_STATE=2;
	private final Vector.AffineBanded engine;
}
