package prok;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.Locale;
import java.util.Map;

import dna.Data;
import fileIO.ByteFile;
import parse.Parse;
import shared.Resources;
import shared.Tools;

/** Expands mode defaults after config expansion, before ordinary caller parsing.
 * Native off needs no family resources; omitted modes with legacy annotation retain their original argv.
 * Release constants follow the accepted full-rescue002 recipe and LOG400 chooser recipe;
 * explicit arguments retain their original order and are never duplicated by defaults.
 * Explicit arguments suppress matching defaults, including aliases recognized by the caller.
 * The public expansion API accepts prospective package locations; the caller's
 * overload additionally checks the directories needed by the selected mode.
 * @author Brian Bushnell, Keqing, Ayaka
 */
public final class FamilyModeOptions{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	private FamilyModeOptions(){}

	/** Release presets; enabling HEADS also enables TAILS. */
	public enum Mode{
		OFF, TAILS, HEADS_TAILS
	}

	/*--------------------------------------------------------------*/
	/*----------------      Argument expansion      ----------------*/
	/*--------------------------------------------------------------*/

	/** Accepts PreParser's already expanded arguments; does not expand config files again.
	 * Expands defaults without requiring installed package directories.
	 * @param expanded arguments already expanded by PreParser
	 * @return selected mode, expanded arguments and resource-route metadata
	 */
	public static Selection prepare(final String[] expanded){
		return prepare(expanded, false);
	}

	/** The caller checks installed directories; expansion alone also supports prospective installs.
	 * Expands once, checking only non-overridden package roles when installation is required.
	 * Config files have already been expanded; ordinary caller parsing still follows.
	 */
	static Selection prepare(final String[] expanded, final boolean requireInstalled){
		if(expanded==null){throw new IllegalArgumentException("Caller arguments are required");}
		final HashMap<String, String> explicit=new HashMap<String, String>();
		final ArrayList<String> retained=new ArrayList<String>(expanded.length);
		String selected=null, locator=null;
		boolean locatorSet=false;
		for(String arg:expanded){
			if(arg==null){throw new IllegalArgumentException("Expanded caller arguments must not contain null");}
			final int equal=arg.indexOf('=');
			final String key=canonical(equal<0 ? arg : arg.substring(0, equal));
			final String value=equal<0 ? null : arg.substring(equal+1);
			if(key.equals("familymode")){
				if(value==null || value.isEmpty()){throw new IllegalArgumentException("familymode requires off, tails or heads+tails");}
				selected=value;
			}else if(key.equals("familyreference")){
				if(value==null || value.isEmpty() || value.equalsIgnoreCase("null")){
					throw new IllegalArgumentException("familyreference requires a package locator file");
				}
				locator=value;
				locatorSet=true;
			}else{
				explicit.put(key, ordinaryValue(value));
				retained.add(arg);
			}
		}
		if(selected==null){
			if(locatorSet){throw new IllegalArgumentException("familyreference requires an enabled familymode");}
			final String annotation=explicit.get("annotation");
			if(explicit.containsKey("annotation") && !"off".equalsIgnoreCase(annotation) && !"f".equalsIgnoreCase(annotation)){
				return new Selection(Mode.OFF, expanded.clone(), null, false, false);
			}
		}
		final Mode mode=selected==null ? Mode.OFF : parseMode(selected);
		final LinkedHashMap<String, String> defaults=modeDefaults(mode, explicit);
		if(mode==Mode.OFF){
			if(locatorSet){throw new IllegalArgumentException("familymode=off does not consume familyreference");}
			final String annotation=explicit.get("annotation");
			if(explicit.containsKey("annotation") && !"off".equalsIgnoreCase(annotation) && !"f".equalsIgnoreCase(annotation)){
				throw new IllegalArgumentException("familymode=off conflicts with annotation="+annotation);
			}
			return new Selection(mode, arguments(defaults, explicit, retained), null, false, false);
		}
		if(explicit.containsKey("annotation") && !"tailcascade".equalsIgnoreCase(explicit.get("annotation"))){
			throw new IllegalArgumentException("Enabled familymode requires annotation=tailcascade when annotation is explicit");
		}
		add(defaults, "annotation", "tailcascade");
		formulaDefaults(defaults, explicit, mode);
		final LinkedHashMap<String, String> entries=new LinkedHashMap<String, String>();
		final boolean shortOnly=explicit.containsKey("tailshortonly") && packageBoolean("tailshortonly", explicit.get("tailshortonly"));
		final boolean paired=explicit.containsKey("tailpaired") ? packageBoolean("tailpaired", explicit.get("tailpaired")) : !shortOnly;
		if(paired && shortOnly){throw new IllegalArgumentException("Choose tailpaired or tailshortonly, never both");}
		if(paired){
			add(defaults, "tailpaired", "t", "tailmarginscale", "1", "tailshortmarginscale", "1");
			add(entries, "tailreference", "tails/classifier.config", "tailshortreference", "small/classifier.config");
		}else if(shortOnly){
			add(defaults, "tailmarginscale", "1");
			add(entries, "tailreference", "small/classifier.config");
		}
		boolean deployment=false;
		if(mode==Mode.HEADS_TAILS){
			add(defaults, "headbonus", "400", "headcombinedscale", "1", "headscoremode", "binary",
				"headfloor", "100", "headsuppression", "off", "r4startmode", "choose_start_only");
			add(entries, "headreference", "heads/classifier.config");
			final R4StartChooser.Mode chooser=explicit.containsKey("r4startmode")
				? R4StartChooser.Mode.parse(explicit.get("r4startmode")) : R4StartChooser.Mode.CHOOSE_START_ONLY;
			final R4StartChooser.Arm arm=explicit.containsKey("r4startarm")
				? R4StartChooser.Arm.parse(explicit.get("r4startarm")) : R4StartChooser.Arm.LOG_TIERS;
			if(chooser==R4StartChooser.Mode.CHOOSE_START_ONLY && arm==R4StartChooser.Arm.LOG_TIERS){
				deployment=true;
				add(defaults, "r4startarm", "log_tiers", "r4keepnative", "f");
				add(entries, "r4startmodel", "heads/chooser/MODELS.tsv",
					"r4startnormalizer", "heads/chooser/log.moments.tsv.gz", "r4bresources", "heads/chooser/r4b.config");
			}
		}else{add(defaults, "r4startmode", "off");}
		final LinkedHashSet<String> requiredRoles=new LinkedHashSet<String>();
		for(Map.Entry<String, String> entry:entries.entrySet()){
			if(!explicit.containsKey(entry.getKey())){
				final String path=entry.getValue();
				requiredRoles.add(path.substring(0, path.indexOf('/')));
			}
		}
		final PackageRoots roots=locatorSet || !requiredRoles.isEmpty()
			? readRoots(locatorSet ? locator : DEFAULT_LOCATOR, mode, requiredRoles, requireInstalled) : null;
		for(Map.Entry<String, String> entry:entries.entrySet()){
			if(!explicit.containsKey(entry.getKey())){
				assert(roots!=null) : "An omitted release resource needs the validated package locator";
				defaults.put(entry.getKey(), roots.entry(entry.getValue()));
			}
		}
		return new Selection(mode, arguments(defaults, explicit, retained), roots==null ? null : roots.manifest,
			deployment, paired || shortOnly);
	}

	/** Defaults precede the original argv, so clearcutoffs and repeated explicit flags keep parser ordering. */
	private static String[] arguments(final LinkedHashMap<String, String> defaults, final Map<String, String> explicit,
			final ArrayList<String> retained){
		assert(defaults!=null && explicit!=null && retained!=null) : "Mode preparation supplies defaults and the unchanged explicit argument sequence";
		final ArrayList<String> result=new ArrayList<String>(defaults.size()+retained.size());
		for(Map.Entry<String, String> entry:defaults.entrySet()){
			if(!explicit.containsKey(entry.getKey())){result.add(entry.getKey()+"="+entry.getValue());}
		}
		result.addAll(retained);
		return result.toArray(new String[result.size()]);
	}

	/** Independent mode blocks preserve W9/028 off and W9/030 family scoring.
	 * CDS-only overlap flags leave RNA edge limits at 80/110. An explicit generic overlap
	 * keeps its historical CDS fallback unless the user also supplied a CDS-specific override.
	 */
	private static LinkedHashMap<String, String> modeDefaults(final Mode mode, final Map<String, String> explicit){
		assert(mode!=null && explicit!=null) : "Every preset must select an explicit mode and its override keys before expansion";
		final LinkedHashMap<String, String> values=new LinkedHashMap<String, String>();
		switch(mode){
			case OFF:
				add(values, "e1", "0.25", "e2", "-0.1", "e3", "-0.01", "f1", "0.119375", "f2", "0.02", "f3", "0.09",
					"minorfscore", "48.75", "minstartscore", "-0.4", "minstopscore", "-0.5", "mininnerscore", "0.02", "minavgscore", "0.08",
					"minlen", "80", "maxoverlapss", "80", "maxoverlapos", "110", "maxcdscdsoverlapss", "80", "maxcdscdsoverlapos", "110",
					"cdscdsoverlaplengthpower", "2.5", "cdscdsoverlapoffset", "50", "cdscdsoverlappenaltypower", "2",
					"breaklimit", "36", "relorfscorefraction", "0.5", "relorfscoreoffset", "10", "relstartscoremargin", "0.55",
					"relstartcodingfactor", "1.1", "startrankfloor", "5", "startrankdivisor", "2");
				break;
			case TAILS:
				add(values, "e1", "0.28125", "e2", "-0.1", "e3", "-0.01", "f1", "0.119375", "f2", "0.02", "f3", "0.09",
					"minorfscore", "51.875", "minstartscore", "-0.4", "minstopscore", "-0.5", "mininnerscore", "0.02", "minavgscore", "0.0825",
					"minlen", "80", "maxoverlapss", "80", "maxoverlapos", "110", "maxcdscdsoverlapss", "80", "maxcdscdsoverlapos", "110",
					"cdscdsoverlaplengthpower", "2.5", "cdscdsoverlapoffset", "50", "cdscdsoverlappenaltypower", "2",
					"breaklimit", "36", "relorfscorefraction", "0.5", "relorfscoreoffset", "10", "relstartscoremargin", "0.55",
					"relstartcodingfactor", "1.1", "startrankfloor", "5", "startrankdivisor", "2", "passes", "2",
					"tailprotect", "t", "tailrawscorei0override", "f", "tailcascadeoppositepenalty", "0");
				break;
			case HEADS_TAILS:
				add(values, "e1", "0.28125", "e2", "-0.1", "e3", "-0.01", "f1", "0.119375", "f2", "0.02", "f3", "0.09",
					"minorfscore", "51.875", "minstartscore", "-0.4", "minstopscore", "-0.5", "mininnerscore", "0.02", "minavgscore", "0.0825",
					"minlen", "80", "maxoverlapss", "80", "maxoverlapos", "110", "maxcdscdsoverlapss", "240", "maxcdscdsoverlapos", "110",
					"cdscdsoverlaplengthpower", "2.5", "cdscdsoverlapoffset", "50", "cdscdsoverlappenaltypower", "2",
					"breaklimit", "36", "relorfscorefraction", "0.5", "relorfscoreoffset", "10", "relstartscoremargin", "0.55",
					"relstartcodingfactor", "1.1", "startrankfloor", "5", "startrankdivisor", "2", "passes", "2",
					"tailprotect", "t", "tailrawscorei0override", "f", "tailcascadeoppositepenalty", "0");
				break;
			default: throw new AssertionError("Unbound family mode: "+mode);
		}
		if(explicit.containsKey("maxoverlapss")){values.remove("maxcdscdsoverlapss");}
		if(explicit.containsKey("maxoverlapos")){values.remove("maxcdscdsoverlapos");}
		return values;
	}

	/** Formula alternatives keep their own required keys; BLOSUM-only defaults must not leak into them. */
	private static void formulaDefaults(final LinkedHashMap<String, String> defaults, final Map<String, String> explicit, final Mode mode){
		assert(defaults!=null && explicit!=null) : "Preset defaults must be filtered against expanded user keys";
		final LinkedHashMap<String, String> formula=new LinkedHashMap<String, String>();
		if(mode==Mode.TAILS){
			add(formula, "tailbonusmode", "formula", "tailform", "BLOSUMratio", "tailsignal", "blosum_raw",
				"taili0", "4", "tailouter", "1.7", "tailscale", "0.75", "taila", "0", "tailb", "0.15", "tailcap", "400",
				"tailformulalengthmode", "familyset_view_step", "tailshortouter", "0.4", "tailshortscale", "0.6",
				"tailshorta", "-20", "tailshortb", "0.075", "tailshortboost", "f", "tailbonuszerofloor", "f",
				"tailshortrescue", "40", "tailshortrescuefloor", "t", "tailshortrescuehalfwidth", "0.5");
		}else{
			assert(mode==Mode.HEADS_TAILS) : "Off mode never constructs a family bonus policy";
			add(formula, "tailbonusmode", "formula", "tailform", "BLOSUMratio", "tailsignal", "blosum_raw",
				"taili0", "4", "tailouter", "1.7", "tailscale", "0.75", "taila", "0", "tailb", "0.15", "tailcap", "400",
				"tailformulalengthmode", "familyset_view_step", "tailshortouter", "0.4", "tailshortscale", "0.6",
				"tailshorta", "-20", "tailshortb", "0.075", "tailshortboost", "f", "tailbonuszerofloor", "f",
				"tailshortrescue", "40", "tailshortrescuefloor", "t", "tailshortrescuehalfwidth", "0.5");
		}
		copy(defaults, formula, "tailbonusmode");
		if(explicit.containsKey("tailbonusmode") && !"formula".equalsIgnoreCase(explicit.get("tailbonusmode"))){return;}
		copy(defaults, formula, "tailform");
		if(explicit.containsKey("tailform") && !"BLOSUMratio".equalsIgnoreCase(explicit.get("tailform"))){return;}
		copy(defaults, formula, "tailsignal", "taili0", "tailouter", "tailscale", "taila", "tailb", "tailcap", "tailformulalengthmode");
		final String length=explicit.get("tailformulalengthmode");
		if(!explicit.containsKey("tailformulalengthmode") || !"off".equalsIgnoreCase(length) && !"none".equalsIgnoreCase(length)){
			copy(defaults, formula, "tailshortouter", "tailshortscale", "tailshorta", "tailshortb");
		}
		if(!explicit.containsKey("tailformulalengthmode") || viewStep(length)){
			copy(defaults, formula, "tailshortboost", "tailbonuszerofloor");
			final boolean alternate=explicit.containsKey("tailshortboost") && Parse.parseBoolean(explicit.get("tailshortboost"))
				|| explicit.containsKey("tailbonuszerofloor") && Parse.parseBoolean(explicit.get("tailbonuszerofloor"));
			if(!alternate){copy(defaults, formula, "tailshortrescue");}
			final boolean rescue=explicit.containsKey("tailshortrescue") ? positive(explicit.get("tailshortrescue")) : !alternate;
			if(rescue){
				copy(defaults, formula, "tailshortrescuefloor");
			}
			if(rescue && (!explicit.containsKey("tailshortrescueshape") || "triangle".equalsIgnoreCase(explicit.get("tailshortrescueshape")))){
				copy(defaults, formula, "tailshortrescuehalfwidth");
			}
		}
	}

	/** Malformed explicit numbers remain the ordinary formula parser's diagnostic responsibility. */
	private static boolean positive(final String value){
		try{return Double.parseDouble(value)>0;}
		catch(NumberFormatException|NullPointerException invalid){return false;}
	}
	/** These are the exact existing FamilyBonusFormula.LengthMode aliases for VIEW_STEP. */
	private static boolean viewStep(final String value){
		return "familyset_view_step".equalsIgnoreCase(value) || "view_step".equalsIgnoreCase(value) || "viewstep".equalsIgnoreCase(value);
	}
	/** Parses the three public mode names without accepting unrelated annotation aliases. */
	private static Mode parseMode(final String value){
		if(value.equalsIgnoreCase("off")){return Mode.OFF;}
		if(value.equalsIgnoreCase("tails")){return Mode.TAILS;}
		if(value.equalsIgnoreCase("heads+tails")){return Mode.HEADS_TAILS;}
		throw new IllegalArgumentException("familymode must be off, tails or heads+tails: "+value);
	}
	/** Match CallGenes.parse's empty/null normalization while leaving original argv bytes intact. */
	private static String ordinaryValue(final String value){
		return value==null || value.isEmpty() || value.equalsIgnoreCase("null") ? null : value;
	}
	/** TailCascadeOptions accepts only these explicit package-route booleans. */
	private static boolean packageBoolean(final String key, final String value){
		if("t".equalsIgnoreCase(value) || "true".equalsIgnoreCase(value)){return true;}
		if("f".equalsIgnoreCase(value) || "false".equalsIgnoreCase(value)){return false;}
		throw new IllegalArgumentException(key+" requires an explicit boolean");
	}
	/** Match the ordinary caller's aliases before deciding a mode default is absent. */
	private static String canonical(final String key){
		final String lower=key.toLowerCase(Locale.ROOT);
		if(lower.equals("minscore")){return "minorfscore";}
		if(lower.equals("minkmerscore")){return "mininnerscore";}
		if(lower.equals("minlength")){return "minlen";}
		if(lower.equals("overlapss") || lower.equals("overlapsamestrand") || lower.equals("moss") || lower.equals("maxoverlapsamestrand")){
			return "maxoverlapss";
		}
		if(lower.equals("overlapos") || lower.equals("overlapoppositestrand") || lower.equals("moos") || lower.equals("maxoverlapoppositestrand")){
			return "maxoverlapos";
		}
		return lower;
	}
	/** Copies only the formula keys admitted by the selected alternative and length/rescue policy. */
	private static void copy(final LinkedHashMap<String, String> target, final Map<String, String> source, final String... keys){
		for(String key:keys){
			final String value=source.get(key);
			assert(value!=null) : "Every conditional formula key must belong to its selected mode block: "+key;
			add(target, key, value);
		}
	}
	/** Appends ordered defaults and rejects duplicate keys within a preset block. */
	private static void add(final LinkedHashMap<String, String> target, final String... pairs){
		assert((pairs.length&1)==0) : "Each release default needs exactly one key and value";
		for(int i=0; i<pairs.length; i+=2){
			if(target.put(pairs[i], pairs[i+1])!=null){throw new IllegalStateException("Duplicate release default: "+pairs[i]);}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Package locations      ----------------*/
	/*--------------------------------------------------------------*/

	/** The tiny locator names only three roots; package-local formats retain all scientific metadata.
	 * Reads three relative roots beneath the real locator directory. All roles must be
	 * declared, but installed-directory checks cover only the required roles.
	 */
	private static PackageRoots readRoots(final String name, final Mode mode,
			final LinkedHashSet<String> requiredRoles, final boolean requireInstalled){
		final String found=Data.findPath(name, false);
		if(found==null || !Files.isRegularFile(Paths.get(found))){
			throw new IllegalArgumentException("Missing family package locator: "+name+
				". Restore the shipped bbgap/family.config or set familyreference=<locator>."+
				(requireInstalled && DEFAULT_LOCATOR.equals(name) ? downloadHelp(mode, requiredRoles) : ""));
		}
		try{
			final Path manifest=Paths.get(found).toRealPath(), parent=manifest.getParent();
			final HashMap<String, Path> roots=new HashMap<String, Path>();
			final ByteFile input=ByteFile.makeByteFile1(manifest.toString(), false);
			try{
				final byte[] first=input.nextLine();
				if(first==null || !HEADER.equals(new String(first, StandardCharsets.UTF_8))){
					throw new IllegalArgumentException("Wrong family package locator version: "+manifest);
				}
				for(byte[] bytes=input.nextLine(); bytes!=null; bytes=input.nextLine()){
					final String line=new String(bytes, StandardCharsets.UTF_8).trim();
					if(line.isEmpty() || line.startsWith("#")){continue;}
					final int equal=line.indexOf('=');
					if(equal<1){throw new IllegalArgumentException("Expected package=relative_directory in "+manifest);}
					final String role=line.substring(0, equal).trim(), value=line.substring(equal+1).trim();
					if(!role.equals("small") && !role.equals("tails") && !role.equals("heads")){
						throw new IllegalArgumentException("Unknown family package role: "+role);
					}
					final Path relative=Paths.get(value), resolved=parent.resolve(relative).normalize();
					if(value.isEmpty() || value.indexOf(':')>=0 || value.indexOf('\\')>=0 || relative.isAbsolute()
						|| !resolved.startsWith(parent) || resolved.equals(parent) || roots.put(role, resolved)!=null){
						throw new IllegalArgumentException("Each package needs one relative directory inside the locator root: "+line);
					}
				}
			}finally{
				if(input.close()){throw new IOException("Could not read family package locator: "+manifest);}
			}
			if(roots.size()!=3){throw new IllegalArgumentException("Family locator must name small, tails and heads: "+manifest);}
			if(requireInstalled){
				final LinkedHashSet<String> missing=new LinkedHashSet<String>();
				for(String role:requiredRoles){
					if(!Files.isDirectory(roots.get(role))){missing.add(role);}
				}
				if(!missing.isEmpty()){
					throw new IllegalArgumentException("Missing family package directories for "+manifest+downloadHelp(mode, missing));
				}
			}
			return new PackageRoots(manifest, roots);
		}catch(IOException e){throw new IllegalArgumentException("Could not read family package locator: "+name, e);}
	}

	/** Only list packages used by this mode and still needed after explicit resource overrides. */
	private static String downloadHelp(final Mode mode, final LinkedHashSet<String> roles){
		if(roles.isEmpty()){return "";}
		final StringBuilder message=new StringBuilder("\nFor familymode=");
		message.append(mode==Mode.TAILS ? "tails" : "heads+tails");
		message.append(", download and extract the following into BBTools/resources/:");
		for(String role:roles){
			final String archive="bbgap_"+(role.equals("small") ? "short" : role)+"_v3.tar";
			message.append("\n  ").append(archive).append("  ").append(Resources.downloadURL(archive));
		}
		return message.toString();
	}

	/** Validated locator and its three resolved package directories. */
	private static final class PackageRoots{
		PackageRoots(final Path manifest_, final HashMap<String, Path> roots_){
			manifest=manifest_;
			roots=roots_;
		}
		/** Resolves an internal role-relative filename against its validated root. */
		String entry(final String roleAndPath){
			final int slash=roleAndPath.indexOf('/');
			assert(slash>0 && roots.containsKey(roleAndPath.substring(0, slash))) : "Caller entries must use a declared package role";
			return roots.get(roleAndPath.substring(0, slash)).resolve(roleAndPath.substring(slash+1)).toString();
		}
		final Path manifest;
		final HashMap<String, Path> roots;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Selected preset       ----------------*/
	/*--------------------------------------------------------------*/

	/** Resolved argv and explicit policy selection; no classifier has been opened by this object.
	 * The argument array is private and callers receive a defensive copy.
	 */
	public static final class Selection{
		private Selection(final Mode mode_, final String[] args_, final Path manifest_, final boolean deployment_, final boolean rowScan_){
			mode=mode_;
			args=args_;
			manifest=manifest_;
			deployment=deployment_;
			rowScan=rowScan_;
		}
		/** Returns a copy for ordinary caller parsing. */
		public String[] arguments(){return args.clone();}
		/** Returns whether the selected preset enables family evidence. */
		public boolean enabled(){return mode!=Mode.OFF;}
		/** Paired and direct SHORT routes support the release scan; explicit legacy routes keep their stored policy. */
		public boolean rowScan(){return rowScan;}
		/** The released LOG preset uses global priors; explicit older arms retain their existing contract. */
		public boolean deploymentPriors(){return deployment;}
		/** Protect the locator itself as well as the package inputs protected by existing loaders.
		 * Rejects outputs that name the locator, including existing filesystem aliases.
		 * @param outputs prospective output filenames; null means no outputs to check
		 */
		public void protectOutputs(final String[] outputs){
			if(manifest==null || outputs==null){return;}
			try{
				for(String output:outputs){
					if(Tools.isOutputFileName(output)){
						final Path candidate=Paths.get(output).toAbsolutePath().normalize();
						if(candidate.equals(manifest) || Files.exists(candidate) && Files.isSameFile(candidate, manifest)){
							throw new IllegalArgumentException("An output would overwrite the family package locator: "+output);
						}
					}
				}
			}catch(IOException e){throw new IllegalArgumentException("Could not protect family package locator: "+manifest, e);}
		}
		/** Selected release preset, independent of any later ordinary argument parsing. */
		public final Mode mode;
		private final String[] args;
		private final Path manifest;
		private final boolean deployment, rowScan;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	/** Exact first line of a supported family-package locator. */
	public static final String HEADER="#BBGAP_FAMILY_PACKAGES_V1";
	/** Resource-search path used when enabled modes need an implicit package root. */
	public static final String DEFAULT_LOCATOR="?bbgap/family.config";
}
