package prot;

import java.util.Locale;

/** Two explicit occupancy rules for unweighted member-plus-consensus admission.
 * Floors are derived once from the same rows used to build both lookup indexes.
 * No query outcomes, fitted family parameters, or external floor table enter the rule.
 * @author Brian Bushnell, Fischl
 */
public final class FamilySumAdmission{

	/*--------------------------------------------------------------*/
	/*----------------          Construction        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Bind immutable derived floors before discarding the temporary index rows.
	 * Counts occupied member and consensus registers and caches the required hits for each family.
	 */
	public static FamilySumAdmission fromRows(final Policy policy, final char[][] member,
			final char[][] consensus){
		require(policy!=null && policy!=Policy.OFF,
			"Only an explicit summed admission policy derives family floors");
		require(member!=null && consensus!=null && member.length>0 && member.length==consensus.length,
			"Summed admission needs matching nonempty member and consensus rosters");
		final byte[] floors=new byte[member.length];
		int minimum=5, maximum=3;
		for(int f=0; f<floors.length; f++){
			require(member[f]!=null && consensus[f]!=null &&
				member[f].length==WIDTH && consensus[f].length==WIDTH,
				"Summed admission is defined for width-512 rows; family ordinal="+f);
			int m=0, c=0, s=0;
			for(int b=0; b<WIDTH; b++){
				if(member[f][b]!=0){m++;}
				if(consensus[f][b]!=0){
					c++;
					if(consensus[f][b]==member[f][b]){s++;}
				}
			}
			final int floor=policy.floor(m, c, s);
			floors[f]=(byte)floor;
			minimum=Math.min(minimum, floor); maximum=Math.max(maximum, floor);
		}
		return new FamilySumAdmission(policy, floors, minimum, maximum);
	}

	private FamilySumAdmission(final Policy policy_, final byte[] floors_,
			final int minimum_, final int maximum_){
		assert(policy_!=null && floors_.length>0 && minimum_>=3 && maximum_<=5 && minimum_<=maximum_) :
			"Derived floors must retain the declared three/four/five-hit rule";
		policy=policy_; floors=floors_; minimum=minimum_; maximum=maximum_;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Access            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * The cache contains only the public occupancy formula, never fitted thresholds.
	 * Returns the required hit count for a zero-based family ordinal in the live roster.
	 */
	public int floorAt(final int family){
		require(family>=0 && family<floors.length,"Summed admission needs a live-family ordinal");
		return floors[family];
	}

	public int size(){return floors.length;}

	/*--------------------------------------------------------------*/
	/*----------------             Policy           ----------------*/
	/*--------------------------------------------------------------*/

	public enum Policy{
		OFF("off", 0),
		SENSITIVITY32("sensitivity32", 32),
		WORK24("work24", 24);

		private Policy(final String label_, final int threshold_){
			label=label_; consensusOnlyThreshold=threshold_;
		}

		/** Absence preserves ordinary admission; unknown selectors fail before loading data. */
		public static Policy parse(final String value){
			if(value==null){return OFF;}
			final String key=value.toLowerCase(Locale.ROOT);
			for(Policy policy:values()){
				if(policy.label.equals(key)){return policy;}
			}
			throw new IllegalArgumentException("sumadmission must be off, sensitivity32, or work24: "+value);
		}

		/** Shared keys match at the same register; a different occupied key is consensus-only.
		 * All legal occupancies are defined, including those absent from the measured histograms.
		 */
		public int floor(final int memberKeys, final int consensusKeys, final int sharedKeys){
			require(this!=OFF,"Off uses the classifier existing floor, not a summed occupancy rule");
			require(memberKeys>=0 && memberKeys<=WIDTH && consensusKeys>=0 && consensusKeys<=WIDTH &&
				sharedKeys>=0 && sharedKeys<=memberKeys && sharedKeys<=consensusKeys,
				"Width-512 occupancy requires 0<=m,c<=512 and 0<=shared<=min(m,c)");
			if(memberKeys<312){return 3;}
			return consensusKeys-sharedKeys<consensusOnlyThreshold ? 4 : 5;
		}

		public final String label;
		public final int consensusOnlyThreshold;
	}

	private static void require(final boolean valid, final String reason){
		if(!valid){throw new IllegalArgumentException(reason);}
	}

	/*--------------------------------------------------------------*/
	/*----------------             Fields           ----------------*/
	/*--------------------------------------------------------------*/

	public final Policy policy;
	/** Range across the configured live roster, not the floor of one query. */
	public final int minimum, maximum;
	private final byte[] floors;
	public static final int WIDTH=512;
}
