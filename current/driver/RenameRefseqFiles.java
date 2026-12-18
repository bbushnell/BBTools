package driver;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import tax.TaxNode;
import tax.TaxTree;

/**
 * Utility for standardizing RefSeq genome file naming conventions.
 * Renames RefSeq genome files by prefixing with "refseq_" and taxonomy ID.
 * @author Brian Bushnell
 */
public class RenameRefseqFiles {
	
	/**
	 * Renames RefSeq genome files by adding "refseq_" prefix to existing files.
	 * Loads taxonomy tree from default file, iterates through all taxonomy nodes,
	 * and renames files from "[id].fa.gz" to "refseq_[id].fa.gz" format.
	 * @param args Command-line arguments where args[0] is the base directory path
	 */
	public static void main(String[] args){
		if(args.length<1){throw new IllegalArgumentException("A base directory is required.");}
		TaxTree tree=TaxTree.loadTaxTree(System.err, false, false);
		for(TaxNode tn : tree.nodes){
			if(tn!=null){
				String dir=tree.toDir(tn, args[0]);
				Path source=Paths.get(dir, tn.id+".fa.gz");
				if(Files.notExists(source)){continue;}
				Path destination=Paths.get(dir, "refseq_"+tn.id+".fa.gz");
				try{Files.move(source, destination);}
				catch(IOException e){
					throw new UncheckedIOException("Could not move "+source+" to "+destination, e);
				}
			}
		}
	}
	
}
