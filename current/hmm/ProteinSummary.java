package hmm;

import java.util.HashMap;

/**
 * Tracks protein sequence hit lengths across HMM search results.
 * Maintains a mapping of reference model names to their maximum target sequence lengths,
 * allowing tracking of best protein sequence matches for a query.
 * @author Brian Bushnell
 */
public class ProteinSummary{
	
	/** Creates a protein summary for tracking hits against a named query sequence.
	 * @param name target protein identifier */
	public ProteinSummary(String name){
		this.name=name;
	}
	
	/** Returns true if anything changed */
	public boolean add(HMMSearchLine line){
		Integer old=map.get(line.hmmName);
		if(old==null || old<line.length){
			map.put(line.hmmName, line.length);
			return true;
		}
		return false;
	}
	
	/** Name of the target protein */
	public final String name;
	
	//This could alternatively be a map of names to lines, to include all data
	/** Map of reference model name to maximum target sequence length */
	public HashMap<String, Integer> map=new HashMap<String, Integer>();
	
}
