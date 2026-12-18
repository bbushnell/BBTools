package prok;

import java.io.File;
import dna.Data;

/** Sole owner of family-directory and member paths. I/O starts on resolution or explicit root binding.
 * Loose files only; a future jar backend must supply reader capabilities explicitly.
 * @author Brian, Raiden */
public final class FamilyResourceResolver {

	/** Bind an explicitly selected family directory before resolving any payload overrides.
	 * Group members name the group directory, whose manifest declares every member.
	 * This reads and caches only the manifest; payload loading remains lazy.
	 */
	public void bindRoot(String familyId, String root){
		require(root!=null && !root.isEmpty(), "An explicit family root requires a directory");
		loadManifest(NcrnaFamilyRegistry.get(familyId), new File(root, "manifest.tsv").toString());
	}

	/** Canonical group origin for policies spanning several member directories. */
	String root(final String familyId, final Overrides overrides){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		final String selected=overrides==null ? null : overrides.root;
		loadManifest(family, selected==null ? Data.findPath("?"+family.directory+"/manifest.tsv", false)
			: new File(selected, "manifest.tsv").getPath());
		try{return new File(manifest.source).getCanonicalFile().getParent();}
		catch(java.io.IOException failure){throw new IllegalArgumentException("Cannot resolve the resource group origin: "+manifest.source, failure);}
	}

	/** Installed bindings for an export, excluding legacy working-directory overrides. */
	FamilyResourceManifest installedManifest(String familyId){
		return exportManifest(familyId, null);
	}

	/** Explicit export origins preserve the selected manifest's sibling and cutoff bindings.
	 * A null root retains installed-resource lookup; missing or malformed origins fail.
	 */
	FamilyResourceManifest exportManifest(String familyId, String root){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		loadManifest(family, root==null ? Data.findPath("?"+family.directory+"/manifest.tsv", false)
			: new File(root, "manifest.tsv").getPath());
		return manifest;
	}

	/** Resolves one already parsed binding; it neither reparses nor validates stored-byte metadata. */
	Handle manifestPayload(String familyId, FamilyResourceManifest source, FamilyResourceManifest.Entry entry){
		assert(source!=null && entry!=null) : "Manifest payload paths require an existing parsed binding";
		File directory=new File(source.source).getParentFile();
		if(!entry.member.isEmpty() && !entry.member.equals(".")){directory=new File(directory, entry.member);}
		return checked(familyId, entry.role, new File(directory, entry.path).toString(), false);
	}

	/** Retain a declared private local reference for legacy tools; published installs
	 * use the canonical family consensus. The production family loader never calls this. */
	public Handle legacyConsensus(String familyId){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		if(family.privateLegacyConsensus!=null){
			final File local=new File(Data.RESOURCES(), family.privateLegacyConsensus);
			if(local.isFile()){return checked(family.id, "consensus", local.toString(), false);}
		}return resolve(family.id, family.legacyConsensusRole, null);
	}
	/** Explicit historical tRNA K values retain their flat compatibility resources. */
	Handle seeds(String familyId, int k, Overrides overrides){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		if(k==family.seedK){return resolve(family.id, "seeds", overrides);}
		require(k>0 && k<=31 && family.boundary!=null && family.boundary.trna,
			"Only the independent tRNA caller supports explicit legacy seed K: "+familyId+"/"+k);
		if(overrides!=null && overrides.seeds!=null){return checked(family.id, "seeds", overrides.seeds, false);}
		final String stem=family.id+'_'+k+"mers.fa";
		String path=Data.findPath("?"+stem, false);
		if(path==null){path=Data.findPath("?"+stem+".gz", false);}
		require(path!=null, "Missing explicit legacy "+family.id+" seeds: "+stem);
		return checked(family.id, "seeds", path, false);
	}

	public Handle resolve(String familyId, String role, Overrides overrides){
		final Handle h=resolve(familyId, role, ".", ".", overrides);
		if(role.equals("tables")){h.resolver=this;h.overrides=overrides;}return h;
	}
	/** Only an absent registered optional entry returns null. A declared missing,
	 * malformed or incomplete payload still fails, including explicit overrides. */
	public Handle optional(String familyId, String role, Overrides overrides){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		require(role.equals("length_bounds") || role.equals("boundary_config") || role.equals("positional_config") || role.equals("key_bounds")
			|| family.group!=null && family.group.optional(role),
			"Optional resolution cannot weaken required family resources: "+family.id+"/"+role);
		return resolve(familyId, role, ".", ".", overrides, false);
	}
	private Handle resolve(String familyId, String role, String model, String end, Overrides overrides){
		return resolve(familyId, role, model, end, overrides, true);
	}
	/** A declared binding wins; otherwise one canonical raw or gzip table enables per-key windows. */
	public Handle optionalKeyBounds(final String familyId, final Overrides overrides){
		return optionalTable(familyId, "key_bounds", overrides);
	}
	/** Optional serving tables share family/group roots and raw/gzip ambiguity checks. */
	public Handle optionalTable(final String familyId, final String role, final Overrides overrides){
		require(role.equals("key_bounds") || role.equals("ddl_profiles") || role.equals("ddl_policy"),
			"Automatic discovery is limited to declared optional serving tables: "+role);
		final Handle declared=resolve(familyId, role, ".", ".", overrides, false);
		if(declared!=null){return declared;}
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		final String root=overrides==null ? null : overrides.root;
		final String path=root==null ? Data.findPath("?"+family.directory+"/manifest.tsv", false)
			: new File(root, "manifest.tsv").getPath();
		if(path==null || !new File(path).isFile()){return null;}
		loadManifest(family, path);
		File directory=new File(manifest.source).getParentFile();
		if(family.group!=null){directory=new File(directory, family.member);}
		final File raw=new File(directory, role+".tsv"), gzip=new File(directory, role+".tsv.gz");
		require(!(raw.exists() && gzip.exists()), "One canonical table is required; raw and gzip files cannot both select "+role+": "+directory);
		final File selected=raw.exists() ? raw : gzip.exists() ? gzip : null;
		return selected==null ? null : checked(family.id, role, selected.getPath(), false);
	}
	private Handle resolve(String familyId, String role, String model, String end, Overrides overrides, boolean required){
		final NcrnaFamilyRegistry.Entry family=NcrnaFamilyRegistry.get(familyId);
		final Overrides o=overrides==null ? new Overrides() : overrides;
		final String override=o.path(role);
		if(override!=null){
			// Modern18S historically accepted literal paths and resource-relative names.
			final String chosen=family.resources!=null && family.resources.cwdName(role)!=null
				&& !new File(override).isFile() && !override.startsWith("?") ? "?"+override : override;
			return checked(family.id, role, chosen, role.equals("endpoints"));
		}
		if(o.root==null && family.resources!=null){
			final String legacy=family.resources.cwdName(role);
			if(legacy!=null && new File(legacy).isFile()){return checked(family.id, role, legacy, false);}
		}
		// The old generic factories explicitly preferred a literal CWD consensus/plain HBM.
		// Explicit roots and overrides bypass this compatibility lookup entirely.
		if(o.root==null && family.boundary!=null){
			final String legacy=role.equals("consensus") ? family.boundary.consensus : role.equals("models") ? family.boundary.models : null;
			if(legacy!=null && new File(legacy).isFile()){return checked(family.id, role, legacy, false);}
		}
		if(role.equals("table") && o.tables!=null){return checked(family.id, role, new File(o.tables, model+'.'+end+".tsv.gz").toString(), false);}
		final String manifestPath=o.root==null ? Data.findPath("?"+family.directory+"/manifest.tsv", false) : new File(o.root, "manifest.tsv").toString();
		// Fully explicit legacy resource overrides may never need a manifest.
		// An optional new length profile must not add that requirement.
		if(!required && (role.equals("length_bounds") || role.equals("boundary_config") || role.equals("positional_config")
				|| role.equals("caller_policy") || role.equals("ddl_profiles") || role.equals("ddl_policy") || role.equals("key_bounds")
				|| role.equals("path_policy") || role.equals("acceptance_policy"))
				&& (manifestPath==null || !new File(manifestPath).isFile())){return null;}
		loadManifest(family, manifestPath);
		final String member=family.group!=null && family.group.shared(role) ? "." : family.member;
		final FamilyResourceManifest.Entry entry=required ? manifest.get(member, role, model, end) : manifest.optional(member, role, model, end);
		if(entry==null){return null;}
		return manifestPayload(family.id, manifest, entry);
	}
	/** Reuse a manifest only for the same path and registered family/group identity. */
	private void loadManifest(NcrnaFamilyRegistry.Entry family, String path){
		assert(family!=null) : "Manifest headers are interpreted against a registered family or group";
		path=requiredPath(family.id, "manifest", path==null ? "?"+family.directory+"/manifest.tsv" : path);
		require(new File(path).isFile(),
			"Missing required "+family.id+" manifest: "+path+" ("+family.directory+")");
		final String identity=family.group==null ? "1:"+family.id : "2:"+family.group.id;
		if(!path.equals(cachedPath) || !identity.equals(cachedIdentity)){
			recordResolution(path);
			manifest=new FamilyResourceManifest(path, family);
			cachedPath=path;
			cachedIdentity=identity;
		}
	}
	public Handle tables(String familyId, Overrides overrides){
		return resolve(familyId, "tables", overrides);
	}
	/** Config-owned payloads remain relative to that config's member directory.
	 * The resolver alone constructs paths; parent traversal and absolute payloads
	 * are rejected by the same rule as ordinary manifest entries.
	 */
	Handle configPayload(final String family, final String config, final String role, final String relative){
		FamilyResourceManifest.validateRelative(relative);
		return checked(family, role, new File(new File(config).getAbsoluteFile().getParentFile(), relative).getPath(), false);
	}
	/** Explicit resources keep their paths; no fallback to a different installation. */
	private static Handle checked(String family, String role, String path, boolean directoryAllowed){
		final String resolved=requiredPath(family, role, path);
		final boolean regular=resolved!=null && new File(resolved).isFile();
		require(regular || resolved!=null && directoryAllowed && new File(resolved).isDirectory(),
			"Missing required "+family+" resource "+role+": "+path);
		if(regular){recordResolution(resolved);}
		return new Handle(family, role, resolved);
	}
	/** Retains the caller's family/role context and invalid-input exception contract. */
	private static String requiredPath(final String family, final String role, final String path){
		assert(family!=null && role!=null) : "Resource errors must identify the family and required payload role";
		try{return shared.Resources.findOrThrow(path);}
		catch(shared.Resources.MissingResourceException failure){
			throw new IllegalArgumentException("Missing required "+family+" resource "+role+": "+path+"\n"+failure.getMessage(), failure);
		}
	}
	private static void recordResolution(final String path){
		final ResolutionTrace trace=ACTIVE_TRACE.get();
		if(trace!=null){trace.paths.add(new File(path).getAbsoluteFile().toPath().normalize().toString());}
	}

	/**
	 * Records actual startup resolutions, including explicit/legacy overrides, without changing lookup.
	 * Resolution and parsing happen serially before worker startup. No trace is enabled by default.
	 *
	 * Starts recording file paths resolved on the calling thread during startup.
	 * The trace includes explicit and legacy overrides used by the resolver and
	 * manifest files opened while tracing. Lookups keep their usual precedence.
	 * Only one trace may be active per thread.
	 * Tracing is disabled by default. Start it during setup before launching
	 * the workers.
	 */
	public static ResolutionTrace traceResolutions(){
		if(ACTIVE_TRACE.get()!=null){throw new IllegalStateException("Family resource resolution tracing is already active");}
		final ResolutionTrace trace=new ResolutionTrace(); ACTIVE_TRACE.set(trace); return trace;
	}
	/** Owns the startup trace on the thread that started it. */
	public static final class ResolutionTrace implements AutoCloseable{
		private ResolutionTrace(){owner=Thread.currentThread();}
		/** Returns a new array of unique, sorted, absolute and normalized file paths. */
		public String[] paths(){
			if(Thread.currentThread()!=owner){throw new IllegalStateException("Read the serial resource trace on its owning thread");}
			return paths.toArray(new String[paths.size()]);
		}
		/** Stops this active trace on its owning thread. */
		@Override
		public void close(){
			if(Thread.currentThread()!=owner || ACTIVE_TRACE.get()!=this){
				throw new IllegalStateException("Close the active resource trace on its owning thread");
			}
			ACTIVE_TRACE.remove();
		}
		private final Thread owner;
		private final java.util.TreeSet<String> paths=new java.util.TreeSet<String>();
	}
	private static final ThreadLocal<ResolutionTrace> ACTIVE_TRACE=new ThreadLocal<ResolutionTrace>();
	public static final class Overrides {
		/** Root names one family directory (the group root for grouped members), not the global resources directory. */
		public String root, consensus, models, seeds, tables, endpoints, cutoffs;
		public String boundary, boundary3, boundaryStart, boundaryStop;
		public String voteOffsets, joinedModelPositions, lengthBounds;
		private String path(String role){
			if(role.equals("consensus")){return consensus;}if(role.equals("models")){return models;}
			if(role.equals("seeds")){return seeds;}if(role.equals("endpoints")){return endpoints;}
			if(role.equals("cutoffs")){return cutoffs;}
			if(role.equals("length_bounds")){return lengthBounds;}
			if(role.equals("vote_offsets")){return voteOffsets;}
			if(role.equals("joined_model_positions")){return joinedModelPositions;}
			if(role.equals("boundary")){return boundary;}
			if(role.equals("boundary_start")){return boundaryStart;}
			if(role.equals("boundary_stop")){return boundaryStop;}
			if(role.equals("tables") && tables!=null){return new File(tables, "TABLES.tsv").toString();}return null;
		}
	}
	public static final class Handle {
		private Handle(String family_, String role_, String path_){family=family_;role=role_;path=path_;}
		public final String family, role, path;
		public boolean isFile(){return new File(path).isFile();}
		String table(String model, String end){
			assert(resolver!=null && role.equals("tables")) : "Table children must resolve through their family manifest";
			return resolver.resolve(family, "table", model, end, overrides).path;
		}
		String child(String relative){
			FamilyResourceManifest.validateRelative(relative);
			return checked(family, role, new File(path, relative).toString(), false).path;
		}
		String optionalChild(String relative){
			FamilyResourceManifest.validateRelative(relative);
			final String value=new File(path, relative).toString();
			if(!new File(value).isFile()){return null;}
			recordResolution(value);return value;
		}
		private FamilyResourceResolver resolver;
		private Overrides overrides;
	}
	private static void require(boolean ok, String why){FamilyResourceManifest.require(ok, why);}
	private String cachedPath, cachedIdentity;
	private FamilyResourceManifest manifest;
}
