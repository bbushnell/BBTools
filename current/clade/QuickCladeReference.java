package clade;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Objects;

import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.Sha80;
import parse.LineParser1;
import tax.TaxTree;

/** Captures ordered load inputs, then verifies their stored bytes once per completed index. */
final class QuickCladeReference {

	QuickCladeReference(Collection<String> spectraPaths, String taxonomyRelease_){
		taxonomyRelease=taxonomyRelease_;
		for(String path : spectraPaths){spectra.add(new Input(path));}
		if(CladeLoader.ddlFile!=null){addSketch(CladeLoader.ddlFile);}
		tree=CladeObject.useTree && CladeObject.tree==null && TaxTree.treeFile!=null ?
				new Input(TaxTree.treeFile) : null;
	}

	void addSketch(String path){sketches.add(new Input(path));}

	void finish(CladeIndex index){
		final List<QuickCladeResult.Source> spectraSources=sources(spectra);
		final List<QuickCladeResult.Source> sketchSources=sources(sketches);
		Long seed=null;
		boolean known=!sketches.isEmpty();
		for(Input source : sketches){
			final Long value=source.declaredSeed();
			if(value==null || (seed!=null && !seed.equals(value))){
				known=false;
			}else{
				seed=value;
			}
		}
		final TaxTree selectedTree=CladeObject.useTree ? CladeObject.tree : null;
		final String treeSha=tree!=null && selectedTree!=null ? tree.storedDigest() : null;
		final SsuCandidateIndex ssu=index.ssuIndex();
		index.structuredReference=new QuickCladeResult.Reference(spectraSources, sketchSources,
				identifier("spectra", spectraSources), identifier("genome", sketchSources),
				index.refDDLK(), index.refDDLBuckets(), known && seed!=null ? seed.longValue() : -1,
				taxonomyRelease, treeSha, ssu==null ? -1 : ssu.size(), ssu==null ? -1 : ssu.size16(),
				ssu==null ? -1 : ssu.size18());
		index.structuredTree=selectedTree;
	}

	private static List<QuickCladeResult.Source> sources(List<Input> inputs){
		final ArrayList<QuickCladeResult.Source> sources=new ArrayList<>(inputs.size());
		for(Input in : inputs){sources.add(new QuickCladeResult.Source(in.label, in.storedDigest()));}
		return sources;
	}

	private static String identifier(String kind, List<QuickCladeResult.Source> sources){
		if(sources.isEmpty()){return null;}
		if(sources.size()==1){return sources.get(0).storedSha80;}
		final StringBuilder canonical=new StringBuilder("quickclade_reference_sources_v1\n").append(kind).append('\n');
		for(QuickCladeResult.Source source : sources){
			if(source.storedSha80==null){return null;}
			canonical.append(source.path.getBytes(StandardCharsets.UTF_8).length).append(':')
					.append(source.path).append('\t').append(source.storedSha80).append('\n');
		}
		return Sha80.bytes(canonical.toString().getBytes(StandardCharsets.UTF_8));
	}

	private static final class Input {
		Input(String label_){
			label=label_;
			Path path=Paths.get(label);
			path=Files.isRegularFile(path) ? path.toAbsolutePath().normalize() : null;
			file=path;
			before=file==null ? null : attributes();
		}

		String storedDigest(){
			if(file==null){return null;}
			verify();
			final String digest=Sha80.file(file.toString());
			verify();
			return digest;
		}

		Long declaredSeed(){
			if(file==null){return null;}
			verify();
			final FileFormat format=FileFormat.testInput(file.toString(), FileFormat.TEXT, null, false, true);
			final ByteFile reader=ByteFile.makeByteFile(format, 1);
			try{
				final LineParser1 parser=new LineParser1('\t');
				for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
					if(line.length==0){continue;}
					if(line[0]!='#'){break;}
					parser.set(line);
					if(parser.termEquals("#id", 0) || parser.termEquals("#tid", 0)){break;}
					if(parser.termEquals("#seed", 0) && parser.terms()>1){return parser.parseLong(1);}
				}
				return null;
			}finally{
				if(reader.close()){throw new IllegalStateException("Cannot read sketch provenance for "+label);}
				verify();
			}
		}

		private void verify(){
			final BasicFileAttributes after=attributes();
			if(!after.isRegularFile() || before.size()!=after.size() ||
					!before.lastModifiedTime().equals(after.lastModifiedTime()) ||
					!Objects.equals(before.fileKey(), after.fileKey())){
				throw new IllegalStateException("Reference input changed while loading "+label);
			}
		}

		private BasicFileAttributes attributes(){
			try{return Files.readAttributes(file, BasicFileAttributes.class);}
			catch(IOException e){throw new IllegalStateException("Cannot identify reference input "+label, e);}
		}

		final String label;
		private final Path file;
		private final BasicFileAttributes before;
	}

	private final List<Input> spectra=new ArrayList<>(), sketches=new ArrayList<>();
	private final Input tree;
	private final String taxonomyRelease;
}

