package driver;

import java.util.HashSet;

import fileIO.TextFile;

/**
 * Extracts unique sequence prefixes from FASTA files.
 * Reads a FASTA file and outputs the first header and prefix for each distinct prefix.
 * Useful for generating non-redundant sequence datasets based on initial subsequences.
 * @author Brian Bushnell
 */
public class GetUniquePrefixes {
	
	/**
	 * Program entry point for extracting unique sequence prefixes.
	 * Processes a FASTA file and outputs distinct prefixes in input order.
	 * @param args Command-line arguments: [0] input FASTA filename, [1] prefix length
	 */
	public static void main(String[] args){
		String fname=args[0];
		int prefix=Integer.parseInt(args[1]);
		TextFile tf=new TextFile(fname);
		HashSet<String> set=new HashSet<String>();
		String header=null;
		StringBuilder sequence=new StringBuilder();
		try{
			for(String line=tf.nextLine(); line!=null; line=tf.nextLine()){
				if(line.startsWith(">")){
					emitPrefix(header, sequence, prefix, set);
					sequence.setLength(0);
					header=line;
				}else{
					sequence.append(line);
				}
			}
			emitPrefix(header, sequence, prefix, set);
		}finally{
			tf.close();
		}
	}

	private static void emitPrefix(String header, StringBuilder sequence, int prefix, HashSet<String> seen){
		if(header==null || sequence.length()==0){return;}
		final String value=sequence.substring(0, Math.min(sequence.length(), prefix));
		if(seen.add(value)){System.out.println(header+"\n"+value);}
	}
}
