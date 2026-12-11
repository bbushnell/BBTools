package prok;

import dna.AminoAcid;
import tracker.KmerTracker;

/** Reusable per-worker measurements of one called CDS, in either orientation.
 * The inclusive span includes any called terminal stop; protein length is supplied
 * from the actual normalized translation, not inferred from nucleotide length.
 * @author Brian Bushnell, Yoimiya */
public final class GeneSequenceMetrics{

	public GeneSequenceMetrics(){}

	/** The caller retains ownership of bases; no sequence or per-gene object is allocated. */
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

	/** False means GC is undefined; gc's inactive zero must never enter family moments. */
	public boolean hasGc(){return validBases>0;}

	public int aminoAcids;
	public long validBases;
	public double gc;
	public float hh,caga;
	private final KmerTracker dimers=new KmerTracker(2);
}
