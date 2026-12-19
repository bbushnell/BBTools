package prok;

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.Map;
import java.util.TreeMap;

import fileIO.ByteStreamWriter;
import structures.ByteBuilder;

/** Optional pre-report selected-path evidence. Borrows the caller's native writer.
 * All coordinates are genomic, zero-based inclusive. P rows preserve every selected
 * feature, including multiplicity and path bounds; their local indices are not
 * across-run identities. Q rows compare the same objects in both geometries.
 * No scoring, selection, source mutation or sequence retention occurs here.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaSelectionTrace{

	/** Called before report application, while predecessor links still describe the selected chain.
	 * Target-vs-all inspection costs O(R*N), for R moved target RNAs and N selected
	 * features. It creates no per-pair objects and emits each unordered pair once.
	 */
	public static void write(final ByteStreamWriter output, final ByteBuilder b, final int ordinal,
			final long readID, final String contig, final String target, final ArrayList<Orf> path,
			final int sameCap, final int oppositeCap){
		if(output==null){return;}
		require(b!=null && ordinal>=0 && readID>=0 && path!=null && sameCap>=0 && oppositeCap>=0,
			"Selection evidence requires the actual input/contig, completed path and caller overlap limits");
		b.clear();
		int pairs=0;
		for(int i=0; i<path.size(); i++){
			final Orf orf=path.get(i);
			require(orf.start>=0 && orf.stop>=orf.start && orf.stop<orf.scaflen,
				"Selected path evidence must precede physical report application");
			prefix(b, 'P', ordinal, readID, contig).tab().append(i).tab().append(orf.strand).tab()
				.append(orf.type).tab().append(orf.frame).tab().append(orf.ncrnaFamily==null ? "." : orf.ncrnaFamily).tab()
				.append(orf.trnaModel==null ? "." : orf.trnaModel).tab()
				.append(orf.start).tab().append(orf.stop).tab().append(reportStart(orf)).tab().append(reportStop(orf)).tab()
				.append(Float.floatToIntBits(orf.orfScore)).nl();
		}
		for(int i=0; i<path.size(); i++){
			final Orf a=path.get(i);
			if(!movedTarget(a, target)){continue;}
			for(int j=0; j<path.size(); j++){
				final Orf c=path.get(j);
				if(i==j || j<i && movedTarget(c, target)){continue;}
				final boolean edge=a.prev()==c || c.prev()==a;
				final int before=overlap(a.start, a.stop, c.start, c.stop);
				final int after=overlap(reportStart(a), reportStop(a), reportStart(c), reportStop(c));
				if(!edge && before==0 && after==0){continue;}
				pairs++;
				prefix(b, 'Q', ordinal, readID, contig).tab().append(i).tab().append(j).tab().append(edge ? 1 : 0).tab()
					.append(a.strand==c.strand ? 1 : 0).tab().append(c.type).tab().append(before).tab().append(after).tab()
					.append(a.strand==c.strand ? sameCap : oppositeCap).tab()
					.append(order(a.start, a.stop, c.start, c.stop)).tab()
					.append(order(reportStart(a), reportStop(a), reportStart(c), reportStop(c))).tab()
					.append(containment(a.start, a.stop, c.start, c.stop)).tab()
					.append(containment(reportStart(a), reportStop(a), reportStart(c), reportStop(c))).nl();
			}
		}
		prefix(b, 'T', ordinal, readID, contig).tab().append(path.size()).tab().append(pairs).nl();
		synchronized(output){output.print(b);}
	}

	/** Observe original DP links and final report order without changing either list. */
	static void writeExempt(final ByteStreamWriter output, final ByteBuilder b, final int ordinal,
			final long readID, final String contig, final String target, final ArrayList<Orf> normalPath,
			final ArrayList<Orf> selected, final int sameCap, final int oppositeCap,
			final NcrnaExemptRnaSelection.Result selection, final NcrnaExemptCdsStarts cdsStarts){
		require(output!=null, "Post-path geometry needs an owned output stream");
		renderExempt(b, ordinal, readID, contig, target, normalPath, selected, sameCap, oppositeCap, selection, cdsStarts);
		synchronized(output){output.print(b);}
	}

	static void renderExempt(final ByteBuilder b, final int ordinal, final long readID, final String contig,
			final String target, final ArrayList<Orf> normalPath, final ArrayList<Orf> selected, final int sameCap,
			final int oppositeCap, final NcrnaExemptRnaSelection.Result selection, final NcrnaExemptCdsStarts cdsStarts){
		require(b!=null && ordinal>=0 && readID>=0 && normalPath!=null && selected!=null && sameCap>=0 && oppositeCap>=0,
			"Post-path geometry needs the actual caller identity, overlap limits and both selection phases");
		final ArrayList<Orf> nodes=new ArrayList<>(normalPath);
		if(selection!=null){nodes.addAll(selection.additions);}
		final IdentityHashMap<Orf, Integer> ids=index(nodes);
		final ArrayList<Orf> finalOrder=new ArrayList<>(selected);
		finalOrder.sort((a, c)->order(reportStart(a), reportStop(a), reportStart(c), reportStop(c)));
		final IdentityHashMap<Orf, Integer> finalIndices=index(finalOrder);
		final TreeMap<Long, Integer> pairs=new TreeMap<>();
		b.clear();
		for(int i=0; i<nodes.size(); i++){
			final Orf orf=nodes.get(i);
			final boolean normal=i<normalPath.size();
			final int previous=normal ? indexOf(ids, orf.prev()) : -1;
			if(previous>=0){pair(pairs, i, previous, 1);}
			prefix(b, 'P', ordinal, readID, contig).tab().append(i).tab().append(normal ? i : -1).tab()
				.append(indexOf(finalIndices, orf)).tab().append(normal ? indexOf(ids, orf.prevPlus) : -1).tab()
				.append(normal ? indexOf(ids, orf.prevMinus) : -1).tab().append(orf.strand).tab().append(orf.type).tab()
				.append(orf.frame).tab().append(label(orf.ncrnaFamily)).tab()
				.append(label(orf.cdsOverlapGrant==null ? orf.trnaModel : orf.cdsOverlapGrant.model)).tab()
				.append(orf.start).tab().append(orf.stop).tab().append(reportStart(orf)).tab().append(reportStop(orf)).tab()
				.append(Float.floatToIntBits(orf.orfScore)).nl();
		}
		for(int i=1; i<finalOrder.size(); i++){
			pair(pairs, ids.get(finalOrder.get(i-1)), ids.get(finalOrder.get(i)), 2);
		}
		for(Orf orf : finalOrder){
			if(orf.cdsOverlapGrant==null && !movedTarget(orf, target)){continue;}
			final int first=ids.get(orf);
			for(Orf other : finalOrder){
				if(orf!=other && (overlap(orf.start, orf.stop, other.start, other.stop)>0 ||
						overlap(reportStart(orf), reportStop(orf), reportStart(other), reportStop(other))>0)){
					pair(pairs, first, ids.get(other), 0);
				}
			}
		}
		for(Map.Entry<Long, Integer> pair : pairs.entrySet()){
			final long key=pair.getKey();
			final int i=(int)(key>>>32), j=(int)key, flags=pair.getValue();
			final Orf a=nodes.get(i), c=nodes.get(j);
			prefix(b, 'Q', ordinal, readID, contig).tab().append(i).tab().append(j).tab()
				.append(flags&1).tab().append((flags>>>1)&1).tab().append(a.strand==c.strand ? 1 : 0).tab()
				.append(overlap(a.start, a.stop, c.start, c.stop)).tab()
				.append(overlap(reportStart(a), reportStop(a), reportStart(c), reportStop(c))).tab()
				.append(a.strand==c.strand ? sameCap : oppositeCap).nl();
		}
		int compatible=0, compatibleInDp=0, unobserved=0;
		if(selection!=null){
			for(Orf orf : normalPath){
				final NcrnaExemptRnaSelection.Eviction eviction=selection.evictions.get(orf);
				if(eviction==null){continue;}
				prefix(b, 'E', ordinal, readID, contig).tab().append(ids.get(orf).intValue()).tab()
					.append(ids.get(eviction.rna).intValue()).tab().append(eviction.rna.cdsOverlapGrant.policy.toString()).tab()
					.append(eviction.reason.name()).tab();
				final NcrnaExemptCdsStarts.Counts starts=cdsStarts==null ? null : cdsStarts.alternatives(eviction, selection.additions);
				if(starts==null){
					b.append("not_observed\t.\t.\t.\t.\t.");
					unobserved++;
				}else{
					b.append("observed").tab().append(starts.admitted).tab().append(starts.triggerCompatible).tab()
						.append(starts.triggerCompatibleInDp).tab().append(starts.allCompatible).tab().append(starts.allCompatibleInDp);
					if(starts.allCompatible>0){compatible++;}
					if(starts.allCompatibleInDp>0){compatibleInDp++;}
				}
				b.nl();
			}
			for(NcrnaExemptRnaSelection.Rejection rejection : selection.rejections){
				final Orf rna=rejection.rna;
				prefix(b, 'R', ordinal, readID, contig).tab().append(rna.ncrnaFamily).tab().append(rna.cdsOverlapGrant.model).tab()
					.append(rna.strand).tab().append(reportStart(rna)).tab().append(reportStop(rna)).tab()
					.append(ids.get(rejection.blocker).intValue()).nl();
			}
		}
		prefix(b, 'T', ordinal, readID, contig).tab().append(normalPath.size()).tab().append(selected.size()).tab()
			.append(pairs.size()).tab().append(selection==null ? 0 : selection.evictions.size()).tab()
			.append(compatible).tab().append(compatibleInDp).tab().append(unobserved).nl();
	}

	private static IdentityHashMap<Orf, Integer> index(final ArrayList<Orf> path){
		final IdentityHashMap<Orf, Integer> indices=new IdentityHashMap<>();
		for(int i=0; i<path.size(); i++){
			require(indices.put(path.get(i), i)==null, "Each geometry phase must own a distinct feature per row");
		}
		return indices;
	}

	private static int indexOf(final IdentityHashMap<Orf, Integer> ids, final Orf feature){
		final Integer found=ids.get(feature);
		return found==null ? -1 : found;
	}

	private static void pair(final TreeMap<Long, Integer> pairs, final int a, final int c, final int flags){
		assert(a>=0 && c>=0 && a!=c) : "A geometry pair links distinct feature indices in the same contig";
		final long key=((long)Math.min(a, c)<<32)|Math.max(a, c);
		pairs.merge(key, flags, (oldFlags, newFlags)->oldFlags|newFlags);
	}

	private static String label(final String text){return text==null ? "." : text;}

	private static ByteBuilder prefix(final ByteBuilder b, final char kind, final int ordinal,
			final long readID, final String contig){return b.append(kind).tab().append(ordinal).tab().append(readID).tab().append(contig);}
	private static int reportStart(final Orf orf){return orf instanceof NcrnaReportedOrf ? ((NcrnaReportedOrf)orf).reportStart() : orf.start;}
	private static int reportStop(final Orf orf){return orf instanceof NcrnaReportedOrf ? ((NcrnaReportedOrf)orf).reportStop() : orf.stop;}
	private static boolean movedTarget(final Orf orf, final String target){
		return orf.ncrnaFamily!=null && (orf.ncrnaFamily.equals(target) || orf.ncrnaFamily.length()>target.length()
			&& orf.ncrnaFamily.startsWith(target) && orf.ncrnaFamily.charAt(target.length())=='_')
			&& (orf.start!=reportStart(orf) || orf.stop!=reportStop(orf));
	}
	private static int overlap(final int a, final int b, final int c, final int d){return Math.max(0, Math.min(b, d)-Math.max(a, c)+1);}
	/** Same stop-then-start order used by PFeature, including exact ties. */
	private static int order(final int a, final int b, final int c, final int d){return b==d ? Integer.compare(a, c) : Integer.compare(b, d);}
	/** 0=neither contains;1=first contains;2=second contains;3=equal spans. */
	private static int containment(final int a, final int b, final int c, final int d){return (a<=c && b>=d ? 1 : 0)|(c<=a && d>=b ? 2 : 0);}
	private static void require(final boolean valid, final String why){if(!valid){throw new IllegalStateException(why);}}

	public static final String HEADER="#ncrna_selected_geometry\t1\n"
		+"#Coordinates: zero-based inclusive genomic. Compare path identity with multiplicity; report endpoints intentionally differ.\n"
		+"#I\tinput_ordinal0\tassembly\n"
		+"#P\tinput_ordinal0\tread_id0\tcontig\tlocal_index0\tstrand\ttype\tframe\tfamily\tmodel\tpath_start0\tpath_stop0\treport_start0\treport_stop0\tscore_bits\n"
		+"#Q\tinput_ordinal0\tread_id0\tcontig\tfirst_index0\tsecond_index0\tselected_edge\tsame_strand\tsecond_type\tpath_overlap\treport_overlap\toverlap_cap\tpath_order\treport_order\tpath_containment\treport_containment\n"
		+"#T\tinput_ordinal0\tread_id0\tcontig\tselected_features\tpair_rows\n";

	static final String EXEMPT_HEADER="#ncrna_selected_geometry\t2\n"
		+"#Coordinates: zero-based inclusive genomic. -1 denotes a missing feature index in that phase.\n"
		+"#I\tinput_ordinal0\tassembly\n"
		+"#P\tinput_ordinal0\tread_id0\tcontig\tindex0\tnormal_dp_index0\tfinal_index0\tnormal_plus_prev_index0\tnormal_minus_prev_index0\tstrand\ttype\tframe\tfamily\tmodel\tpath_start0\tpath_stop0\treport_start0\treport_stop0\tscore_bits\n"
		+"#Q\tinput_ordinal0\tread_id0\tcontig\tfirst_index0\tsecond_index0\tnormal_dp_edge\tfinal_list_adjacent\tsame_strand\tpath_overlap\treport_overlap\tnormal_dp_overlap_cap\n"
		+"#E\tinput_ordinal0\tread_id0\tcontig\tcds_index0\trna_index0\tpolicy\treason\tstarts_observed\talternatives_admitted\ttrigger_compatible\ttrigger_compatible_in_dp\tall_rnas_compatible\tall_rnas_compatible_in_dp\n"
		+"#R\tinput_ordinal0\tread_id0\tcontig\tfamily\tmodel\tstrand\treport_start0\treport_stop0\tblocking_rna_index0\n"
		+"#T\tinput_ordinal0\tread_id0\tcontig\tnormal_dp_features\tfinal_features\tpair_rows\tevicted_cds\tevictions_with_compatible_alternative\tevictions_with_compatible_dp_alternative\tevictions_without_start_observation\n";
}
