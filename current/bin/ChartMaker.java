package bin;

import java.util.ArrayList;
import java.util.Collections;

import fileIO.ByteStreamWriter;

/**
 * Utility class for generating chart data files from bin statistics.
 * Creates tab-separated output files suitable for plotting bin size distributions,
 * contamination vs completeness plots, and contamination histograms.
 * @author Brian Bushnell
 */
public class ChartMaker {
	//=== Eru review 2026-06-20 (V3) === chart-data generators from BinStats; called by GradeBins when the
	//  hist/ccplot/contamHist output flags are set. The first two share a sorted copy; the contamination histogram needs no sort.
	//VERIFIED SAFE [traced — considered AIOOBE, REFUTED]: writeContamHist indexes count/size[1001] by (int)(b.contam*1000)
	//  with NO clamp, but Bin.contam=(sum-maxSize)/sum is in [0,1] (maxSize<=sum) -> index in [0,1000], and the arrays are
	//  sized 1001 EXACTLY for that -> no out-of-bounds. (NaN at sum==0 -> (int)NaN=0 -> bin 0, also safe.)

	/** Writes the requested charts while preserving the bin order for the main report. */
	static void writeCharts(ArrayList<BinStats> bins, String hist, String ccplot, String contamHist) {
		if(hist!=null || ccplot!=null) {
			ArrayList<BinStats> sorted=new ArrayList<BinStats>(bins);
			Collections.sort(sorted, new BinStatsComparator());
			if(hist!=null) {makeChartFromBinStats(hist, sorted);}
			if(ccplot!=null) {writeCCPlot(ccplot, sorted);}
		}
		if(contamHist!=null) {writeContamHist(contamHist, bins);}
	}

	/**
	 * Generates cumulative bin size chart data sorted by contamination.
	 * Creates a tab-separated file with cumulative size, clean bases, and dirty bases.
	 * Bins are sorted by contamination level using BinStatsComparator.
	 *
	 * @param fname Output filename for the chart data
	 * @param list List of BinStats to process
	 */
	private static void makeChartFromBinStats(String fname, ArrayList<BinStats> list) {
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, false);
		bsw.start();
		bsw.print("#Bin\tSize\tClean\tDirty\n");
		long size=0, dirty=0;
		int i=0;
		for(BinStats b : list) {
			size+=b.size;
			dirty+=Math.round((double)Math.max(0f, b.contam)*b.size);
			bsw.print(i).tab().print(size).tab().print(size-dirty).tab().print(dirty).println();
			i++;
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing chart "+fname);}
	}
	
	/**
	 * Generates completeness vs contamination plot data.
	 * Creates a tab-separated file with bin index, completeness, contamination, and size.
	 * Bins are sorted by contamination level for consistent ordering.
	 *
	 * @param fname Output filename for the plot data
	 * @param list List of BinStats to process
	 */
	private static void writeCCPlot(String fname, ArrayList<BinStats> list) {
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, false);
		bsw.start();
		bsw.print("#Bin\tComplt\tContam\tSize\n");
		int i=0;
		for(BinStats b : list) {
			bsw.print(i).tab();
			if(Float.isFinite(b.complt)){bsw.print(b.complt, 4);}else{bsw.print("NA");}
			bsw.tab().print(b.contam, 4).tab().print(b.size).println();
			i++;
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing chart "+fname);}
	}
	
	/**
	 * Generates contamination histogram data.
	 * Creates a tab-separated file with contamination level (0.1% increments),
	 * bin count, and total size for each contamination level.
	 *
	 * @param fname Output filename for the histogram data
	 * @param list List of BinStats to process
	 */
	private static void writeContamHist(String fname, ArrayList<BinStats> list) {
		int[] count=new int[1001];
		long[] size=new long[1001];
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, false);
		bsw.start();
		bsw.print("#Contam\tCount\tSize\n");
		int max=0;
		for(BinStats b : list) {
			int contam=(int)(b.contam*1000);
			count[contam]++;
			size[contam]+=b.size;
			max=Math.max(contam, max);
		}
		for(int contam=0; contam<=max; contam++) {
			bsw.print(contam*0.1f, 1).tab().print(count[contam]).tab().print(size[contam]).println();
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing chart "+fname);}
	}
	
}
