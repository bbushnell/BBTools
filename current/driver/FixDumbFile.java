package driver;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Set;

import fileIO.ReadWrite;
import fileIO.TextFile;

/**
 * Transforms and consolidates tabular data files by reorganizing entries based on unique keys.
 * Processes tab-separated input files, groups entries by first column, and generates
 * a restructured output file with reorganized data columns.
 *
 * @author Brian Bushnell
 * @date May 15, 2014
 */
public class FixDumbFile {
	
	public static void main(String[] args){
		
		if(args.length<2){throw new IllegalArgumentException("Usage: FixDumbFile <input> <output>");}
		String in=args[0];
		String out=args[1];
		
		TextFile tf=new TextFile(in);
		
		LinkedHashMap<String, ArrayList<String[]>> map=new LinkedHashMap<String, ArrayList<String[]>>();
		
		try{
			for(String s=tf.nextLine(); s!=null; s=tf.nextLine()){
				if(!s.startsWith("library_name")){
					String[] line=s.split("\t", -1);
					if(line.length<4){
						throw new IllegalArgumentException("Expected four columns at "+in+":"+(tf.lineNum+1));
					}
					String key=line[0];
					ArrayList<String[]> list=map.get(key);
					if(list==null){
						list=new ArrayList<String[]>();
						map.put(key, list);
					}
					list.add(line);
				}
			}
		}finally{
			tf.close();
		}
		if(map.isEmpty()){throw new IllegalArgumentException("No data rows in "+in);}
		
		StringBuilder sb=new StringBuilder();
		sb.append("library_name\trun_date");
		Set<String> keys=map.keySet();
		String key0=keys.iterator().next();
		ArrayList<String[]> columns=map.get(key0);
		for(String[] term : columns){
			sb.append('\t').append(term[2]);
		}
		sb.append('\n');
		
		for(String key : keys){
			ArrayList<String[]> list=map.get(key);
			String[] term0=list.get(0);
			HashMap<String, String> fields=new HashMap<String, String>();
			for(String[] term : list){
				if(fields.putIfAbsent(term[2], term[3])!=null){
					throw new IllegalArgumentException("Duplicate field "+term[2]+" for library "+key+" in "+in);
				}
			}
			sb.append(term0[0]);
			sb.append('\t').append(term0[1]);
			for(String[] column : columns){
				String value=fields.remove(column[2]);
				if(value==null){
					throw new IllegalArgumentException("Missing field "+column[2]+" for library "+key+" in "+in);
				}
				sb.append('\t').append(value);
			}
			if(!fields.isEmpty()){
				throw new IllegalArgumentException("Unexpected fields "+fields.keySet()+" for library "+key+" in "+in);
			}
			sb.append('\n');
		}
		
		ReadWrite.writeString(sb, out);
		
	}
	
}
