package driver;

import java.util.Arrays;
import java.util.HashSet;
import java.util.Hashtable;

import fileIO.TextFile;

/**
 * Utility class for merging two tab-delimited text files based on common keys.
 * Reads two files, joins them on specified columns, and outputs a merged table
 * with all unique keys from both files. Missing values are handled gracefully.
 * @author Brian Bushnell
 */
public class MergeTextFiles {
	
	/**
	 * Program entry point for command-line usage.
	 * Merges two files using first columns as keys and prints result.
	 * @param args Command-line arguments: [file1] [file2]
	 */
	public static void main(String[] args){
		//NOTE: MergeTextFiles2.java is a line-for-line LOGIC DUPLICATE of this class (only javadoc differs) — dedup candidate.
		if(args.length<2){throw new IllegalArgumentException("Usage: MergeTextFiles <file1> <file2>");}
		CharSequence sb=mergeWithHeader(args[0], args[1], 0, 1);
		System.out.println(sb);
	}
	
	/**
	 * Merges two tab-delimited text files based on specified key columns.
	 * Reads both files, creates lookup tables using specified columns as keys,
	 * and generates a merged output with headers preserved. All unique keys
	 * from both files are included in the output.
	 *
	 * @param fname1 Path to the first input file
	 * @param fname2 Path to the second input file
	 * @param col1 Column index to use as key in first file (0-based)
	 * @param col2 Column index to use as key in second file (0-based)
	 * @return StringBuilder containing the merged table with tab-delimited format
	 */
	public static StringBuilder mergeWithHeader(String fname1, String fname2, int col1, int col2){

		String[][] lines1=loadRows(fname1, col1);
		String[][] lines2=loadRows(fname2, col2);

		int maxWidth1=findMaxWidth(lines1);
		int maxWidth2=findMaxWidth(lines2);
		
		Hashtable<String, String[]> table1=makeTable(lines1, col1, 1);
		Hashtable<String, String[]> table2=makeTable(lines2, col2, 1);
		
		HashSet<String> keySet=new HashSet<String>();
		keySet.addAll(table1.keySet());
		keySet.addAll(table2.keySet());
		String[] keys=keySet.toArray(new String[0]);
		Arrays.sort(keys);
		
		StringBuilder sb=new StringBuilder();
		sb.append(toString(lines1[0], lines2[0], maxWidth1, maxWidth2));
		sb.append('\n');
		
		for(String key : keys){
			String[] line1=table1.get(key);
			String[] line2=table2.get(key);
			
			//n Asymmetric-but-safe: line1==null (key only in file2) synthesizes a stub so the key echoes into file1's col1;
			//n line2==null (key only in file1) gets NO stub, but toString null-guards `b` so it just prints blanks for file2
			//n (the key still shows via the real line1). line2[col2] here is safe: line1==null ⇒ key∈table2 ⇒ line2!=null, and
			//n line2 was keyed at col2 in makeTable so it has length>col2. Cosmetic key-echo asymmetry, not a bug.
			if(line1==null){
				line1=new String[col1+1];
				line1[col1]=line2[col2];
			}
			
			sb.append(toString(line1, line2, maxWidth1, maxWidth2));
			sb.append('\n');
		}
		
		return sb;
	}

	/** Loads the existing tabular format and checks data rows before joining. */
	static String[][] loadRows(String fname, int keyColumn){
		if(keyColumn<0){throw new IllegalArgumentException("Key column cannot be negative: "+keyColumn);}
		TextFile tf=new TextFile(fname, false);
		String[][] rows;
		try{rows=TextFile.doublesplitTab(tf.toStringLines(), false);}
		finally{tf.close();}
		if(rows.length==0){throw new IllegalArgumentException("Missing header in "+fname);}
		for(int row=1; row<rows.length; row++){
			if(rows[row]==null || rows[row].length<=keyColumn){
				throw new IllegalArgumentException("Missing key column "+(keyColumn+1)
						+" in nonblank row "+(row+1)+" of "+fname);
			}
		}
		return rows;
	}
	
	/**
	 * Converts two string arrays to a single tab-delimited line.
	 * Safely handles null arrays and null elements within arrays.
	 *
	 * @param a First string array (may be null)
	 * @param b Second string array (may be null)
	 * @param alen Maximum width to output from first array
	 * @param blen Maximum width to output from second array
	 * @return StringBuilder containing tab-delimited concatenation
	 */
	private static StringBuilder toString(String[] a, String[] b, int alen, int blen){
		StringBuilder sb=new StringBuilder();
		for(int i=0; i<alen; i++){
			if(a!=null && a.length>i && a[i]!=null){
				sb.append(a[i]);
			}
			sb.append('\t');
		}
		for(int i=0; i<blen; i++){
			if(b!=null && b.length>i && b[i]!=null){
				sb.append(b[i]);
			}
			sb.append('\t');
		}
		return sb;
	}

	/**
	 * Creates a lookup table from a 2D string array using specified column as key.
	 * Maps values in the specified column to their corresponding full rows.
	 *
	 * @param lines 2D array of strings representing parsed file content
	 * @param col Column index to use as key (0-based)
	 * @param firstLine Starting line index to begin processing (0-based)
	 * @return Hashtable mapping key values to their complete row arrays
	 */
	private static Hashtable<String, String[]> makeTable(String[][] lines, int col, int firstLine) {
		Hashtable<String, String[]> table=new Hashtable<String, String[]>();
		for(int i=firstLine; i<lines.length; i++){
			String[] line=lines[i];
			table.put(line[col], line);
		}
		return table;
	}
	
	/**
	 * Finds the maximum row length in a 2D string array.
	 * Used to determine column count for formatting merged output.
	 * @param matrix 2D string array to analyze
	 * @return Maximum length of any row in the matrix, or 0 if all rows are null
	 */
	private static int findMaxWidth(String[][] matrix){
		int max=0;
		for(String[] line : matrix){
			if(line!=null && max<line.length){max=line.length;}
		}
		return max;
	}
	
}
