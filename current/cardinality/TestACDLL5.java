package cardinality;

/**
 * Quick test: verify ACDLL5 word packing round-trips and history preservation.
 * Compares read/write consistency, selective field updates, and bucket-level
 * agreement between CDLL5 and ACDLL5 after hashing identical values.
 */
public class TestACDLL5{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final ArithmeticCompressedDynamicLogLog5 a=new ArithmeticCompressedDynamicLogLog5(64, 31, -1, 0);

		// Test 1: write and read back all 6 positions in a word
		System.out.println("=== Test 1: Read/Write round-trip ===");
		for(int pos=0; pos<6; pos++){
			final int bucket=pos; // all in word 0
			a.writeBucket(bucket, pos+1, pos%4);
		}
		for(int pos=0; pos<6; pos++){
			final int bucket=pos;
			final int exp=a.readExponent(bucket);
			final int hist=a.readHistory(bucket);
			System.out.printf("  bucket %d: exp=%d (expect %d), hist=%d (expect %d) %s%n",
				bucket, exp, pos+1, hist, pos%4,
				(exp==pos+1 && hist==pos%4) ? "OK" : "FAIL");
		}

		// Test 2: write exponent without clobbering history
		System.out.println("=== Test 2: writeExponent preserves history ===");
		final ArithmeticCompressedDynamicLogLog5 b=new ArithmeticCompressedDynamicLogLog5(64, 31, -1, 0);
		b.writeBucket(0, 3, 2); // exp=3, hist=2
		b.writeExponent(0, 5);  // change exp to 5, should keep hist=2
		final int hist=b.readHistory(0);
		System.out.printf("  After writeExponent: exp=%d hist=%d (expect 5, 2) %s%n",
			b.readExponent(0), hist, (b.readExponent(0)==5 && hist==2) ? "OK" : "FAIL");

		// Test 3: writeHistory preserves exponent
		b.writeHistory(0, 3); // change hist to 3, should keep exp=5
		System.out.printf("  After writeHistory: exp=%d hist=%d (expect 5, 3) %s%n",
			b.readExponent(0), b.readHistory(0),
			(b.readExponent(0)==5 && b.readHistory(0)==3) ? "OK" : "FAIL");

		// Test 4: public hash path advances the floor and preserves history agreement
		System.out.println("=== Test 4: hashAndStore floor advance preserves history ===");
		final CompressedDynamicLogLog5 c=new CompressedDynamicLogLog5(64, 31, 42, 0);
		final ArithmeticCompressedDynamicLogLog5 ac=new ArithmeticCompressedDynamicLogLog5(64, 31, 42, 0);
		final int startMinZeros=ac.getMinZeros();
		long floorHashes=0;
		while(ac.getMinZeros()==startMinZeros && floorHashes<1000000){
			c.hashAndStore(floorHashes);
			ac.hashAndStore(floorHashes);
			floorHashes++;
		}
		final int floorMismatches=compareBuckets(c, ac, 64, 20);
		System.out.printf("  After %,d hashes: mismatches=%d minZeros: CDLL5=%d ACDLL5=%d%n",
			floorHashes, floorMismatches, c.getMinZeros(), ac.getMinZeros());
		assert(ac.getMinZeros()>startMinZeros) : "hashAndStore did not advance ACDLL5 floor";
		assert(c.getMinZeros()==ac.getMinZeros()) : "CDLL5 minZeros="+c.getMinZeros()+
			" != ACDLL5 minZeros="+ac.getMinZeros();
		assert(floorMismatches==0) : "Mismatches after floor advance: "+floorMismatches;

		// Test 5: Hash many values, compare CDLL5 vs ACDLL5 bucket states
		System.out.println("=== Test 5: CDLL5 vs ACDLL5 bucket comparison ===");
		final CompressedDynamicLogLog5 cdll5=new CompressedDynamicLogLog5(64, 31, 42, 0);
		final ArithmeticCompressedDynamicLogLog5 acdll5=new ArithmeticCompressedDynamicLogLog5(64, 31, 42, 0);

		for(long i=0; i<10000; i++){
			cdll5.hashAndStore(i);
			acdll5.hashAndStore(i);
		}

		final int mismatches=compareBuckets(cdll5, acdll5, 64, 20);
		System.out.printf("  Total mismatches: %d / 64 buckets (minZeros: CDLL5=%d ACDLL5=%d)%n",
			mismatches, cdll5.getMinZeros(), acdll5.getMinZeros());
		if(mismatches>0){
			System.out.println("  NOTE: ACDLL5 has 10 exponent states; CDLL5 saturates tierPart at 7.");
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Count and print CDLL5/ACDLL5 packed-state mismatches. */
	private static int compareBuckets(final CompressedDynamicLogLog5 cdll5,
		final ArithmeticCompressedDynamicLogLog5 acdll5, final int buckets, final int maxPrint){
		int mismatches=0;
		for(int i=0; i<buckets; i++){
			final int cReg=cdll5.readBucket(i);
			final int cExp=(cReg>>>2)&0x7;
			final int cHist=cReg&0x3;
			final int aExp=acdll5.readExponent(i);
			final int aHist=acdll5.readHistory(i);
			if(cExp!=aExp || cHist!=aHist){
				mismatches++;
				if(mismatches<=maxPrint){
					System.out.printf("  MISMATCH bucket %d: CDLL5(exp=%d,hist=%d) ACDLL5(exp=%d,hist=%d)%n",
						i, cExp, cHist, aExp, aHist);
				}
			}
		}
		return mismatches;
	}

}
