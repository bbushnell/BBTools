package bin;

import fileIO.ReadWrite;
import shared.Tools;

/** Resolves the bin filenames used by both FASTA writers and the summary report. */
final class BinOutputPaths {

	BinOutputPaths(String argument){
		String path=argument==null ? "" : argument.replace('\\', '/');
		int start=path.lastIndexOf('/')+1;
		String name=path.substring(start);
		if(name.indexOf('%')<0 && name.indexOf('#')>=0){
			name=Tools.replaceLastInstanceOf(name, '#', '%');
		}
		int dot=name.lastIndexOf('.');
		boolean hasExtension=dot>0 && dot<name.length()-1;
		if(argument!=null && name.indexOf('%')<0 && !hasExtension){
			path=path.endsWith("/") ? path : path+"/";
			start=path.length();
			name="bin_%.fa";
		}
		if(argument!=null && gzipBins && !ReadWrite.isCompressed(name)){name+=".gz";}
		directory=path.substring(0, start);
		basename=name;
		marker=name.indexOf('%');
		pattern=argument==null ? null : directory+name;
	}

	boolean perBin(){return marker>=0;}

	String binName(int index, float contamination, float completeness){
		if(!perBin()){return basename;}
		String name=basename.substring(0, marker)+index+basename.substring(marker+1);
		if(name.contains("%contam")){name=name.replaceFirst("%contam", String.format("con%.4f", contamination));}
		else if(name.contains("contam%")){name=name.replaceFirst("contam%", String.format("con%.4f", contamination));}
		if(name.contains("%comp")){name=name.replaceFirst("%comp", String.format("com%.4f", completeness));}
		else if(name.contains("comp%")){name=name.replaceFirst("comp%", String.format("com%.4f", completeness));}
		return name;
	}

	String chaffName(){
		String name=basename.substring(0, marker)+"chaff"+basename.substring(marker+1);
		if(chaffExt!=null){
			String raw=name;
			while(ReadWrite.isCompressed(raw)){raw=raw.substring(0, raw.lastIndexOf('.'));}
			int dot=raw.lastIndexOf('.');
			if(dot>=0){
				String suffix=raw.substring(dot);
				if(suffix.equalsIgnoreCase(".fa") || suffix.equalsIgnoreCase(".fna") || suffix.equalsIgnoreCase(".fasta")){
					String ext=chaffExt.startsWith(".") ? chaffExt : "."+chaffExt;
					name=raw.substring(0, dot)+ext+name.substring(raw.length());
				}
			}
		}
		if(gzipChaff && !ReadWrite.isCompressed(name)){name+=".gz";}
		return name;
	}

	final String pattern;
	final String directory;
	private final String basename;
	private final int marker;
	static String chaffExt=".foosta";
	static boolean gzipBins=false;
	static boolean gzipChaff=true;
}
