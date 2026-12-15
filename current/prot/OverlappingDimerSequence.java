package prot;

/** Ordered overlapping dimers from one explicit contiguous standard-residue interval.
 * Symbol coordinates and original residue coordinates are separate. Ambiguity/gaps
 * are errors inside the interval, never silently removed or bridged.
 * @author Qiqi
 */
public final class OverlappingDimerSequence{

	private OverlappingDimerSequence(char[] symbols_, int start_, int end_){
		symbols=symbols_;residueStart=start_;residueEndExclusive=end_;
		state=symbols.length==0 ? State.INPUT_TOO_SHORT : State.READY;
	}

	/** Encodes {@code [from,toExclusive)} in an already encoded protein; outside residues are not selected.
	 * Each adjacent pair within the interval yields one symbol. A valid interval of zero
	 * or one residue yields {@link State#INPUT_TOO_SHORT}. */
	public static OverlappingDimerSequence fromEncoded(byte[] residues, int from, int toExclusive){
		require(residues!=null && from>=0 && toExclusive>=from && toExclusive<=residues.length,
			"Dimer interval must be explicit and within its encoded residue array");
		final char[] out=new char[Math.max(0,toExclusive-from-1)];
		encodeInto(residues,from,toExclusive,out);
		return new OverlappingDimerSequence(out,from,toExclusive);
	}

	/** Allocation-free encoding into caller scratch. Returns active token count; trailing capacity
	 * is untouched. Validate the complete interval before writing, including a single residue.
	 */
	public static int encodeInto(byte[] residues,int from,int toExclusive,char[] out){
		require(residues!=null && from>=0 && toExclusive>=from && toExclusive<=residues.length,
			"Dimer interval must be explicit and within its encoded residue array");
		final int count=Math.max(0,toExclusive-from-1);
		require(out!=null && out.length>=count,"Dimer output scratch is smaller than the selected interval");
		for(int i=from; i<toExclusive; i++){
			if(!Blosum62.isStandard(residues[i])){
				throw new IllegalArgumentException("Dimer interval contains ambiguity, stop, gap or invalid code at residue "+i+": "+residues[i]);
			}
		}
		for(int i=0;i<count;i++){out[i]=(char)(20*residues[from+i]+residues[from+i+1]);}
		return count;
	}
	/** Reduced bytes retain unsigned codes; original tokens remain available for exact-dimer identity. */
	public static int reduceInto(char[] original,int count,DimerSubstitutionMatrix matrix,byte[] out){
		require(original!=null && count>=0 && count<=original.length && out!=null && out.length>=count,
			"Explicit original-token count and sufficient reduced scratch required");
		require(matrix!=null && matrix.reduced() && matrix.alphabetSize<=256,"Explicit byte-sized reduction required");
		for(int i=0;i<count;i++){require(original[i]<400,"Original dimer code outside400-symbol alphabet");}
		for(int i=0;i<count;i++){out[i]=(byte)matrix.mappedSymbol(original[i]);}
		return count;
	}

	/** ProteinSequence owns the existing raw-input convention, including one removable terminal stop. */
	public static OverlappingDimerSequence fromProtein(ProteinSequence sequence, int from, int toExclusive){
		require(sequence!=null, "Dimer encoding requires an explicit protein");
		return fromEncoded(sequence.enc, from, toExclusive);
	}

	/** Caller-owned packed classes, always decoded with {@code b&255}. Boundary state stays on this interval.
	 * The new byte array contains reduced class indices in symbol order.
	 * The original interval retains its residue bounds. */
	public byte[] reducedSymbols(DimerSubstitutionMatrix matrix){
		if(matrix==null || !matrix.reduced()){throw new IllegalArgumentException("Explicit reduced dimer matrix required");}
		final byte[] out=new byte[symbols.length];
		reduceInto(symbols,symbols.length,matrix,out);
		return out;
	}

	public int symbolCount(){return symbols.length;}
	public char symbolAt(int index){checkSymbol(index);return symbols[index];}
	/** Returns a caller-owned copy; the encoder's coordinate mapping remains immutable. */
	public char[] copySymbols(){return symbols.clone();}
	/** First residue covered by a symbol, in original zero-based coordinates. */
	public int residueStart(int symbolIndex){checkSymbol(symbolIndex);return residueStart+symbolIndex;}
	/** One past the last residue covered by a symbol, in original coordinates. */
	public int residueEndExclusive(int symbolIndex){checkSymbol(symbolIndex);return residueStart+symbolIndex+2;}

	private void checkSymbol(int index){require(index>=0 && index<symbols.length, "Dimer coordinate requires an existing symbol");}
	private static void require(boolean ok, String why){if(!ok){throw new IllegalArgumentException(why);}}
	public enum State{READY, INPUT_TOO_SHORT}
	public final State state;
	public final int residueStart, residueEndExclusive;
	// Package consumers borrow read-only; public access either reads one symbol or copies.
	final char[] symbols;
}
