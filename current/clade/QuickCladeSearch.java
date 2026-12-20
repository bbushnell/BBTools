package clade;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.FutureTask;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import idaligner.IDAligner;
import structures.ByteBuilder;

/** The common structured classification path used by the local API and HTTP. */
final class QuickCladeSearch {

	static QuickCladeResult classify(List<Clade> queries, CladeIndex index, CladeContext options, int threads){
		if(queries==null || options==null){throw new IllegalArgumentException("Queries and options are required");}
		if(options.hits<0 || options.caprecords<0){throw new IllegalArgumentException("Hit counts must be nonnegative");}
		final QuickCladeResult.Reference reference=index.structuredReference;
		if(reference==null){throw new IllegalStateException("QuickClade structured reference provenance is unavailable");}
		final int buckets=index.refDDLBuckets();
		for(Clade query : queries){
			if(query==null || !query.finished()){throw new IllegalArgumentException("Structured QuickClade requires finished queries");}
			if(query.ddl!=null && buckets>0 && query.ddl.buckets<buckets){
				throw new IllegalArgumentException("Query sketch has "+query.ddl.buckets+" buckets; the reference requires "+buckets);
			}
		}
		final QuickCladeResult.Query[] results=new QuickCladeResult.Query[queries.size()];
		final int workers=Math.min(threads, queries.size());
		if(workers==1){
			search(queries, index, options, results, 0, 1);
		}else if(workers>1){
			final StartupJoin join=new StartupJoin();
			final ArrayList<FutureTask<Void>> jobs=new ArrayList<>(workers);
			for(int i=0; i<workers; i++){
				final int ordinal=i;
				jobs.add(join.start("QuickClade-structured-"+i, () -> {
					search(queries, index.clone(), options, results, ordinal, workers);
					return null;
				}));
			}
			for(FutureTask<Void> job : jobs){join.await(job);}
			join.finish();
		}
		return new QuickCladeResult(reference, Arrays.asList(results));
	}

	private static void search(List<Clade> queries, CladeIndex index, CladeContext options,
			QuickCladeResult.Query[] results, int first, int step){
		final QuickCladeAlt.Workspace scratch=new QuickCladeAlt.Workspace();
		final IDAligner aligner=Clade.callSSU ? idaligner.Factory.makeIDAligner() : null;
		for(int q=first; q<results.length; q+=step){
			results[q]=QueryResult.structured(queries.get(q), q+1, index, options, index.structuredTree, aligner, scratch);
		}
	}

	static void write(FileFormat file, QuickCladeResult result, boolean json){
		if(file==null){return;}
		final ByteStreamWriter writer=ByteStreamWriter.makeBSW(file);
		writer.print(new ByteBuilder(QuickCladeCodec.encode(result, json)));
		if(writer.poisonAndWait()){throw new IllegalStateException("Could not write structured QuickClade response");}
	}

	private QuickCladeSearch(){}
}

