package prok;

import dna.AminoAcid;
import tracker.KmerTracker;

/**
 * Reusable per-worker measurements of one called CDS, in either orientation.
 * The inclusive span includes any called terminal stop; protein length is supplied
 * from the actual normalized translation, not inferred from nucleotide length.
 *
 * The worker owns the unsynchronized scratch object. Read its result after
 * a successful measurement and before reusing it.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class GeneSequenceMetrics{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Allocates one reusable dimer tracker; zero-initialized fields do not yet describe a gene. */
	public GeneSequenceMetrics(){}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * The caller retains ownership of bases; no sequence or per-gene object is allocated.
	 *
	 * Reads in array order without changing, copying, retaining or reverse-complementing
	 * the bases. A/C/G/T/U in either case count as valid. Other ASCII bytes break a
	 * dimer. Each measurement clears the reused counters first, and it does not
	 * translate or verify the reading frame.
	 *
	 * @param bases Borrowed ASCII nucleotide array; the caller must keep it stable during the call
	 * @param start Zero-based inclusive first base
	 * @param stop Zero-based inclusive last base, at least start and below bases.length
	 * @param normalizedAaLength Positive length supplied from the already normalized translation
	 * @throws IllegalArgumentException If the array/span is invalid, the AA length is nonpositive,
	 * or a span byte is outside the nucleotide lookup table's ASCII range
	 */
	public void measure(final byte[] bases, final int start, final int stop, final int normalizedAaLength){
		if(bases==null || start<0 || stop<start || stop>=bases.length || normalizedAaLength<1){
			throw new IllegalArgumentException("Gene metrics require an in-bounds inclusive CDS and a nonempty normalized translation");
		}
		dimers.clearAll();
		long gcBases=0;
		for(int i=start; i<=stop; i++){
			final byte b=bases[i];
			if(b<0 || b>=AminoAcid.baseToNumber.length){
				throw new IllegalArgumentException("Gene metrics require ASCII nucleotide bytes at offset "+i);
			}
			dimers.add(b);
			final int x=AminoAcid.baseToNumber[b];
			if(x==1 || x==2){gcBases++;}
		}
		aminoAcids=normalizedAaLength;validBases=dimers.count();
		gc=validBases==0 ? 0 : (double)gcBases/validBases;
		hh=dimers.HH();caga=dimers.CAGA();
		assert(gc>=0 && gc<=1 && hh>=0 && hh<=1 && caga>=0 && caga<=1) :
			"Gene metrics feed family moments as fractions; raw KmerTracker.HH/CAGA must remain bounded";
	}

	/** Tests whether the measurement has a valid nucleotide denominator.
	 * False means GC is undefined; gc's inactive zero must never enter family moments.
	 * @return True if validBases is positive; initially false, before any measurement */
	public boolean hasGc(){return validBases>0;}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Caller-supplied normalized protein length, in amino acids; not inferred from the span. */
	public int aminoAcids;
	/** Recognized A/C/G/T/U bases in the interval, not the number of emitted dimers. */
	public long validBases;
	/** C/G bases divided by validBases; inactive zero when {@link #hasGc()} is false. */
	public double gc;
	/** AA+CC+GG+TT fraction among zero- or two-GC dimers; zero when that denominator is empty. */
	public float hh;
	/** Raw {@link KmerTracker#CAGA()} value: {@code 0.5*(1+(CA+TG-GA-TC)/D)},
	 * where D counts all one-GC dimers. Returns 0.5 for an empty denominator. */
	public float caga;
	/** Instance-owned unlimited k=2 counter, reset for each interval. */
	private final KmerTracker dimers=new KmerTracker(2);
}
