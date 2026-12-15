package fun;

import java.io.File;
import java.io.IOException;
import java.util.Scanner;

/**
 * File size aggregation utility for processing file metadata from a
 * pipe-delimited input file. Calculates total size of files matching
 * specific criteria and reports the result in bytes and whole tebibytes.
 * Filters files containing 'F' in the 7th column of the metadata.
 *
 * @author Brian Bushnell
 */
public class Crunch {

	/**
	 * Program entry point that processes a pipe-delimited file to calculate
	 * total size of files matching filtering criteria.
	 * Reads file metadata from pipe-delimited text file, filters files
	 * containing 'F' in the 7th column, aggregates total file size across
	 * matching files, and reports the total.
	 *
	 * @param args Command-line arguments where args[0] is the input file path
	 */
	public static void main(String[] args) throws IOException {
		long total=0;
		try(Scanner scanner=new Scanner(new File(args[0]))){

			while (scanner.hasNextLine()) {
				String line = scanner.nextLine();
				String[] splitLine = line.split("\\|");
				if(!splitLine[6].contains("F")) {
					continue;
				}
				total+=Long.parseLong(splitLine[3]);
			}
			if(scanner.ioException()!=null){throw scanner.ioException();}
		}
		System.out.printf("Total Size: %d TiB = %d bytes%n", total/(1L<<40), total);
	}

}
