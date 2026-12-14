package test.prok;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.lang.reflect.InvocationTargetException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;

import prok.FamilyModeOptions;
import prok.CallGenes;
import prok.GeneCaller;
import prok.Orf;
import prot.FamilyBonusFormula;

/** Finite preset, explicit-override and portable-locator tests; no biological accuracy claim.
 * Run on Dori with {@code -ea}, the Vector module and
 * {@code out=<fresh absolute directory>}. Parser cases require separate JVMs
 * because they inspect the caller's static settings.
 * @author Brian Bushnell, Keqing, Ayaka
 */
public final class FamilyModeOptionsTest{

	/*--------------------------------------------------------------*/
	/*----------------          Entry point         ----------------*/
	/*--------------------------------------------------------------*/

	/** Runs expansion checks or one real-parser case in a new fixture directory. */
	public static void main(final String[] args)throws Exception{
		check(FamilyModeOptionsTest.class.desiredAssertionStatus(), "Run mode checks with -ea");
		check((args.length==1 || args.length==2 && args[1].startsWith("parser=")) && args[0].startsWith("out="),
			"Expected out=<fresh absolute directory> [parser=off|tails|heads+tails|generic|specific|clear]");
		final Path root=Paths.get(args[0].substring(4));
		check(root.isAbsolute() && !Files.exists(root), "Fixture output must be a fresh absolute directory");
		Files.createDirectory(root);
		final Path locator=root.resolve("family.config");
		write(locator, validLocator());
		if(args.length==2){
			parsed(root, locator, args[1].substring(7));
			System.out.println("FAMILY_MODE_PARSER_PASS case="+args[1].substring(7)+" checks="+checks);
			return;
		}
		unchanged();
		presets(locator);
		modeBlocks(locator);
		overlapOverrides(locator);
		overrides(locator);
		alternatives(locator);
		locations(root, locator);
		System.out.println("FAMILY_MODE_OPTIONS_PASS checks="+checks);
	}

	/*--------------------------------------------------------------*/
	/*----------------      Real parser checks      ----------------*/
	/*--------------------------------------------------------------*/

	/** Each invocation is a fresh JVM. Initialize one resource-free native caller, then
	 * exercise its actual argument parser with the selected expansion; no family models
	 * are opened and no genome is called. The ordinary model.pgm locator must be installed.
	 */
	private static void parsed(final Path root, final Path locator, final String name)throws Exception{
		check(Arrays.asList("off","tails","heads+tails","generic","specific","clear").contains(name), "Unknown real-parser case");
		final Path input=root.resolve("input.fa");
		write(input,">mode-fixture\nATGAAATAA\n");
		final String mode=name.equals("off") || name.equals("tails") ? name : "heads+tails";
		final String[] extra=name.equals("generic") ? new String[]{"MOSS=42","MOOS=43","minlength=81"} :
			name.equals("specific") ? new String[]{"overlapss=42","overlapos=43","maxcdscdsoverlapss=99","maxcdscdsoverlapos=101",
				"cdscdsoverlapoffset=7","cdscdsoverlaplengthpower=2.25","cdscdsoverlappenaltypower=1.5"} :
			name.equals("clear") ? new String[]{"minScore=19","clearfilters=t","minStopScore=-0.7","minAvgScore=0.12","breaklimit=4","e1=0.6","e1=0.7"} : new String[0];
		final String[] expanded=mode.equals("off") ? FamilyModeOptions.prepare(new String[]{"familymode=off"}).arguments() : prepare(locator, mode, extra).arguments();
		// Explicit generic limits keep the initial CDS-only sentinels unset, as in a fresh caller before mode expansion.
		try(CallGenes caller=new CallGenes(new String[]{"in="+input,"out=null","cdsonly=t","trnaalign=f","trnaboundarynet=f",
				"tax=f","passes=1","annotation=off","t=1","maxoverlapss=80","maxoverlapos=110"})){
			final Method parse=CallGenes.class.getDeclaredMethod("parse", String[].class, boolean.class);
			parse.setAccessible(true);
			try{parse.invoke(caller, (Object)expanded, false);}
			catch(InvocationTargetException failure){
				final Throwable cause=failure.getCause();
				if(cause instanceof Error){throw (Error)cause;}
				if(cause instanceof Exception){throw (Exception)cause;}
				throw failure;
			}
			final boolean off=mode.equals("off"), heads=mode.equals("heads+tails"), clear=name.equals("clear");
			bits(Orf.class,"e1", clear ? .7f : off ? .25f : .28125f);
			bits(Orf.class,"f1", .119375f);
			bits(Orf.class,"e2", -.1f);
			bits(Orf.class,"e3", -.01f);
			bits(Orf.class,"f2", .02f);
			bits(Orf.class,"f3", .09f);
			bits(CallGenes.class,"minOrfScore", clear ? -9999f : off ? 48.75f : 51.875f);
			bits(CallGenes.class,"minStartScore", clear ? -9999f : -.4f);
			bits(CallGenes.class,"minStopScore", clear ? -.7f : -.5f);
			bits(CallGenes.class,"minKmerScore", clear ? -9999f : .02f);
			bits(CallGenes.class,"minAvgScore", clear ? .12f : off ? .08f : .0825f);
			final boolean generic=name.equals("generic"), specific=name.equals("specific");
			integer(CallGenes.class,"minLen", generic ? 81 : 80);
			integer(CallGenes.class,"maxOverlapSameStrand", generic || specific ? 42 : 80);
			integer(CallGenes.class,"maxOverlapOppositeStrand", generic || specific ? 43 : 110);
			integer(Orf.class,"maxCdsCdsOverlapSameStrand", generic ? -1 : specific ? 99 : heads ? 240 : 80);
			integer(Orf.class,"maxCdsCdsOverlapOppositeStrand", generic ? -1 : specific ? 101 : 110);
			integer(Orf.class,"cdsCdsOverlapOffset", specific ? 7 : 50);
			check(field(Orf.class,"cdsCdsOverlapLengthPower").getDouble(null)==(specific ? 2.25 : 2.5), "Parsed overlap length power differs");
			check(field(Orf.class,"cdsCdsOverlapPenaltyPower").getDouble(null)==(specific ? 1.5 : 2), "Parsed overlap penalty power differs");
			integer(GeneCaller.class,"breakLimit", clear ? 4 : 36);
			bits(GeneCaller.class,"relativeOrfScoreFraction", .5f);
			bits(GeneCaller.class,"relativeOrfScoreOffset", 10f);
			bits(GeneCaller.class,"relativeStartScoreMargin", .55f);
			bits(GeneCaller.class,"relativeStartCodingFactor", 1.1f);
			integer(GeneCaller.class,"startRankFloor", 5);
			integer(GeneCaller.class,"startRankDivisor", 2);
			final FamilyBonusFormula formula=(FamilyBonusFormula)field(CallGenes.class,"tailCascadeFormula").get(caller);
			check(off ? formula==null : formula!=null && formula.shortRescueEnabled() && formula.floorsShortRescue(),
				"Actual parser lost the selected family rescue or added one to off");
		}
	}
	/** Test-only reflection exercises the existing parser without adding a production diagnostics API. */
	private static Field field(final Class<?> owner, final String name)throws Exception{
		final Field result=owner.getDeclaredField(name);
		result.setAccessible(true);
		return result;
	}
	/** Compares exact float bits so parser rounding changes cannot hide in a tolerance. */
	private static void bits(final Class<?> owner, final String name, final float expected)throws Exception{
		check(Float.floatToRawIntBits(field(owner, name).getFloat(null))==Float.floatToRawIntBits(expected), "Parsed float differs: "+name);
	}
	/** Checks one static integer field set by the real caller parser. */
	private static void integer(final Class<?> owner, final String name, final int expected)throws Exception{
		check(field(owner, name).getInt(null)==expected, "Parsed integer differs: "+name);
	}

	/*--------------------------------------------------------------*/
	/*----------------       Expansion checks       ----------------*/
	/*--------------------------------------------------------------*/

	/** Native defaults precede unchanged explicit arguments; legacy annotation retains its exact argv. */
	private static void unchanged(){
		final String[] nativeArgs={"in=missing.fa", "minScore=27", "clearcutoffs=t", "minAvgScore=0.2"};
		final String[] nativeExpanded=FamilyModeOptions.prepare(nativeArgs).arguments();
		check(Arrays.equals(nativeArgs, Arrays.copyOfRange(nativeExpanded, nativeExpanded.length-nativeArgs.length, nativeExpanded.length)),
			"Omitted mode changes explicit native arguments or their ordering");
		check(!values(nativeExpanded).containsKey("minorfscore"), "Native score alias acquired a conflicting default");
		final String[] legacy={"annotation=tailcascade", "tailreference=does-not-exist", "tailbonus=100"};
		check(Arrays.equals(legacy, FamilyModeOptions.prepare(legacy).arguments()), "Omitted mode changes legacy annotation arguments");
		final FamilyModeOptions.Selection off=FamilyModeOptions.prepare(new String[]{"familymode=off", "in=missing.fa"});
		check(!off.enabled() && !off.rowScan() && !off.deploymentPriors()
			&& Arrays.equals(off.arguments(), FamilyModeOptions.prepare(new String[]{"in=missing.fa"}).arguments()),
			"Explicit and omitted native off must use the same block without family work");
		reject(new String[]{"familymode=unknown"}, "familymode must");
		reject(new String[]{"familymode="}, "familymode requires");
		reject(new String[]{"familyreference=absent"}, "familyreference requires");
		reject(new String[]{"familymode=off", "familyreference=absent"}, "does not consume");
		reject(new String[]{"familymode=off", "annotation=tailcascade"}, "conflicts with");
	}

	/** Accepted native/family recipes and the provisional CDS-only240 default are independent mode contracts. */
	private static void modeBlocks(final Path locator){
		for(String mode:new String[]{"off", "tails", "heads+tails"}){
			final FamilyModeOptions.Selection selection=mode.equals("off") ?
				FamilyModeOptions.prepare(new String[]{"familymode=off"}) : prepare(locator, mode);
			final Map<String, String> v=values(selection.arguments());
			final boolean off=mode.equals("off"), heads=mode.equals("heads+tails");
			check((off ? "0.25" : "0.28125").equals(v.get("e1")) && "0.119375".equals(v.get("f1")), "Wrong mode start-score constants");
			check((off ? "48.75" : "51.875").equals(v.get("minorfscore")) &&
				(off ? "0.08" : "0.0825").equals(v.get("minavgscore")), "Wrong mode score cutoffs");
			check("-0.4".equals(v.get("minstartscore")) && "-0.5".equals(v.get("minstopscore")) &&
				"0.02".equals(v.get("mininnerscore")), "Mode start/stop/inner cutoffs changed");
			check("-0.1".equals(v.get("e2")) && "-0.01".equals(v.get("e3")) &&
				"0.02".equals(v.get("f2")) && "0.09".equals(v.get("f3")), "Other native score terms changed");
			check("80".equals(v.get("maxoverlapss")) && "110".equals(v.get("maxoverlapos")), "Mode widened RNA overlap edges");
			check((heads ? "240" : "80").equals(v.get("maxcdscdsoverlapss")) &&
				"110".equals(v.get("maxcdscdsoverlapos")), "Wrong CDS-pair overlap limit");
			check("2.5".equals(v.get("cdscdsoverlaplengthpower")) && "50".equals(v.get("cdscdsoverlapoffset")) &&
				"2".equals(v.get("cdscdsoverlappenaltypower")), "Overlap scoring geometry changed");
			check("80".equals(v.get("minlen")) && "36".equals(v.get("breaklimit")) &&
				"0.5".equals(v.get("relorfscorefraction")) && "10".equals(v.get("relorfscoreoffset")) &&
				"0.55".equals(v.get("relstartscoremargin")) && "1.1".equals(v.get("relstartcodingfactor")) &&
				"5".equals(v.get("startrankfloor")) && "2".equals(v.get("startrankdivisor")), "W9 pre-DP filters changed");
			if(off){
				for(String key:v.keySet()){check(!key.startsWith("tail") && !key.startsWith("head") && !key.startsWith("r4"),
					"Native off acquired family work: "+key);}
			}else{
				check("40".equals(v.get("tailshortrescue")) && "0.5".equals(v.get("tailshortrescuehalfwidth")) &&
					"t".equals(v.get("tailshortrescuefloor")) && build(selection.arguments())!=null,
					"Selected family mode lost its accepted rescue/formula");
			}
			for(String key:new String[]{"e1", "e2", "e3", "f1", "f2", "f3", "minorfscore", "minstartscore", "minstopscore",
				"mininnerscore", "minavgscore", "minlen", "breaklimit", "relorfscorefraction", "relorfscoreoffset",
				"relstartscoremargin", "relstartcodingfactor", "startrankfloor", "startrankdivisor",
				"maxcdscdsoverlapss", "maxcdscdsoverlapos", "cdscdsoverlaplengthpower", "cdscdsoverlapoffset", "cdscdsoverlappenaltypower"}){
				final String[] args=off ? FamilyModeOptions.prepare(new String[]{"familymode=off", key+"=1"}).arguments() :
					prepare(locator, mode, key+"=1").arguments();
				check("1".equals(values(args).get(key)),"An explicit parameter lost to its mode block: "+mode+" "+key);
			}
		}
	}

	/** Generic overlap aliases retain the ordinary CDS fallback; a specific user override wins independently. */
	private static void overlapOverrides(final Path locator){
		final String[][] aliases={{"maxoverlapss","overlapss","overlapsamestrand","moss","maxOverlapSameStrand"},
			{"maxoverlapos","overlapos","overlapoppositestrand","moos","maxOverlapOppositeStrand"}};
		for(String mode:new String[]{"off","tails","heads+tails"}){
			for(int strand=0; strand<2; strand++){
				final String specific=strand==0 ? "maxcdscdsoverlapss" : "maxcdscdsoverlapos";
				final String generic=strand==0 ? "maxoverlapss" : "maxoverlapos";
				for(String alias:aliases[strand]){
					final String[] args=mode.equals("off") ? FamilyModeOptions.prepare(new String[]{"familymode=off", alias+"=42"}).arguments() :
						prepare(locator, mode, alias+"=42").arguments();
					final Map<String, String> v=values(args);
					check("42".equals(v.get(alias.toLowerCase(Locale.ROOT))) && !v.containsKey(specific),
						"Generic overlap alias was shadowed by a CDS mode default: "+mode+" "+alias);
					if(!alias.equals(generic)){check(!v.containsKey(generic),"Generic alias acquired a duplicate mode default");}
				}
			}
		}
		final String[] explicit={"overlapss=42","maxcdscdsoverlapss=99","clearfilters=t","minStopScore=-0.7","breaklimit=4","minlength=81"};
		final String[] args=prepare(locator,"heads+tails", explicit).arguments();
		check(Arrays.equals(explicit, Arrays.copyOfRange(args, args.length-explicit.length, args.length)),
			"Mode expansion changed explicit overlap/clearfilters ordering");
		final Map<String, String> v=values(args);
		check("99".equals(v.get("maxcdscdsoverlapss")) && !v.containsKey("maxoverlapss") && !v.containsKey("minlen"),
			"Explicit CDS overlap or minimum-length alias lost its intended precedence");
	}

	/** Defaults are tied to the selected release recipes, then validated by the real formula parser. */
	private static void presets(final Path locator){
		final FamilyModeOptions.Selection tails=prepare(locator, "tails");
		final Map<String, String> values=values(tails.arguments());
		check(tails.enabled() && !tails.deploymentPriors(), "TAILS selects the wrong prior policy");
		check("2".equals(values.get("passes")) && "0.28125".equals(values.get("e1"))
			&& "0.119375".equals(values.get("f1")) && "51.875".equals(values.get("minorfscore")), "Release TAILS constants changed");
		check("4".equals(values.get("taili0")) && "40".equals(values.get("tailshortrescue"))
			&& "0.5".equals(values.get("tailshortrescuehalfwidth")) && "t".equals(values.get("tailshortrescuefloor")),
			"Release formula normalization or triangle changed");
		check("f".equals(values.get("tailbonuszerofloor")) && !values.containsKey("tailbonus"),
			"Do not floor LONG or add a multiplier to the selected formula");
		check(!values.containsKey("headreference") && "off".equals(values.get("r4startmode")), "TAILS unexpectedly loads HEADS");
		check(build(tails.arguments())!=null, "Release formula must pass its actual Builder contract");
		final FamilyModeOptions.Selection heads=prepare(locator, "HEADS+TAILS");
		final Map<String, String> headValues=values(heads.arguments());
		check(heads.deploymentPriors() && "400".equals(headValues.get("headbonus"))
			&& "log_tiers".equals(headValues.get("r4startarm")) && "f".equals(headValues.get("r4keepnative")),
			"HEADS+LOG preset differs from the selected recipe");
		check(!headValues.containsKey("r4genomegc"), "A preset must not replace actual whole-genome GC");
		check(headValues.get("r4bresources").equals(locator.getParent().resolve("heads/chooser/r4b.config").toString()),
			"Deployment priors do not resolve through the HEADS package");
		check(headValues.get("r4startnormalizer").equals(locator.getParent().resolve("heads/chooser/log.moments.tsv.gz").toString()),
			"The release chooser must resolve the compressed normalization file emitted by the v3 exporter");
	}

	/** Duplicated defaults would fail the actual Builder; aliases and clearcutoffs must retain order. */
	private static void overrides(final Path locator){
		final String[] user={"TAILSCALE=0.9", "minScore=19", "minKmerScore=0.3", "clearcutoffs=t", "minAvgScore=0.12"};
		final String[] expanded=prepare(locator, "tails", user).arguments();
		check(Arrays.equals(Arrays.copyOfRange(expanded, expanded.length-user.length, expanded.length), user),
			"Explicit expanded arguments changed order or spelling");
		final Map<String, String> values=values(expanded);
		check("0.9".equals(values.get("tailscale")) && !values.containsKey("minorfscore")
			&& !values.containsKey("mininnerscore"), "Threshold aliases acquired conflicting defaults");
		check(build(expanded)!=null, "Explicit formula setting must not acquire a duplicate normalized default");
		final Map<String, String> disabled=values(prepare(locator, "heads+tails", "r4startmode=off", "headbonus=0").arguments());
		check("0".equals(disabled.get("headbonus")) && !disabled.containsKey("r4bresources")
			&& !disabled.containsKey("r4startmodel") && !disabled.containsKey("r4startnormalizer"),
			"Disabling the chooser must not force its resource defaults");
		check(!values(prepare(locator, "heads+tails", "r4startmode=f").arguments()).containsKey("r4startmodel"),
			"The existing false alias must disable chooser defaults");
		for(String off:new String[]{"r4startmode=null", "r4startmode=", "r4startmode"}){
			check(!values(prepare(locator, "heads+tails", off).arguments()).containsKey("r4bresources"),
				"Ordinary null normalization must disable chooser defaults: "+off);
		}
		check(!prepare(locator, "heads+tails", "r4startarm=null").deploymentPriors(),
			"Ordinary null arm means SCALAR66, not LOG deployment");
		final FamilyModeOptions.Selection rank=prepare(locator, "heads+tails", "r4startmode=rank_only");
		check(!rank.deploymentPriors() && !values(rank.arguments()).containsKey("r4startmodel"),
			"Rank-only selection inherited a tier network or deployment binding");
		final FamilyModeOptions.Selection legacy=prepare(locator, "heads+tails", "r4startarm=plain_tiers", "r4startmodel=custom.tsv");
		check(!legacy.deploymentPriors() && !values(legacy.arguments()).containsKey("r4startnormalizer")
			&& !values(legacy.arguments()).containsKey("r4bresources"), "Explicit older arms inherited incompatible LOG bindings");
		final FamilyModeOptions.Selection explicit=FamilyModeOptions.prepare(new String[]{"familymode=tails",
			"tailreference=/explicit/long.config", "tailshortreference=/explicit/short.config"});
		check("/explicit/long.config".equals(values(explicit.arguments()).get("tailreference")),
			"Complete explicit package paths must not need the default locator");
		check("legacy/log.moments.tsv".equals(values(prepare(locator, "heads+tails",
			"r4startnormalizer=legacy/log.moments.tsv").arguments()).get("r4startnormalizer")),
			"An explicit older normalization file must retain its original path");
		final FamilyModeOptions.Selection unpaired=prepare(locator, "tails", "tailpaired=f", "tailreference=legacy.tsv");
		check(!unpaired.rowScan() && !values(unpaired.arguments()).containsKey("tailshortreference")
			&& !values(unpaired.arguments()).containsKey("tailmarginscale"), "Legacy route inherited paired-only settings");
		validatePackages(unpaired.arguments());
		final FamilyModeOptions.Selection shortOnly=prepare(locator, "tails", "tailshortonly=t");
		check(shortOnly.rowScan() && !values(shortOnly.arguments()).containsKey("tailpaired")
			&& !values(shortOnly.arguments()).containsKey("tailshortreference")
			&& values(shortOnly.arguments()).get("tailreference").equals(locator.getParent().resolve("small/classifier.config").toString()),
			"Explicit SHORT-only route inherited the LONG root or paired settings");
		validatePackages(shortOnly.arguments());
	}

	/** Valid alternative formulas and disabled rescue retain the existing formula parser's semantics. */
	private static void alternatives(final Path locator){
		final String[] binary=prepare(locator, "tails", "tailbonusmode=binary", "tailbonus=7").arguments();
		check(build(binary)==null && !values(binary).containsKey("tailform"), "Binary override inherited formula keys");
		final String[] linear=prepare(locator, "tails", "tailform=AXplusB", "taila=2", "tailb=3").arguments();
		check(build(linear)!=null && !values(linear).containsKey("tailshortrescue"), "Alternative formula inherited BLOSUM-only keys");
		final String[] flat=prepare(locator, "tails", "tailformulalengthmode=off").arguments();
		check(build(flat)!=null && !values(flat).containsKey("tailshorta") && !values(flat).containsKey("tailshortrescue"),
			"Disabled length policy inherited SHORT endpoints or rescue");
		final String[] noRescue=prepare(locator, "tails", "tailshortrescue=0").arguments();
		check(build(noRescue)!=null && !values(noRescue).containsKey("tailshortrescuefloor"),
			"Disabled rescue inherited an enabled rescue floor");
		final String[] zeroFloor=prepare(locator, "tails", "tailbonuszerofloor=t").arguments();
		check(build(zeroFloor)!=null && !values(zeroFloor).containsKey("tailshortrescue"),
			"Explicit alternative floor inherited incompatible rescue defaults");
		final String[] alias=prepare(locator, "tails", "tailformulalengthmode=viewstep").arguments();
		check(build(alias)!=null && "40".equals(values(alias).get("tailshortrescue")),
			"An equivalent length-mode alias changed the release rescue default");
		final String[] invalid=prepare(locator, "tails", "tailshortboost=null").arguments();
		check(!values(invalid).containsKey("tailshortrescue"), "Null policy decision inherited incompatible rescue");
		try{
			build(invalid);
			throw new AssertionError("The actual formula parser accepted a null explicit value");
		}
		catch(IllegalArgumentException expected){check(expected.getMessage().contains("explicit value"), "Wrong null formula diagnostic");}
	}

	/** Relocation changes only resolved paths; malformed roles and output aliases fail clearly. */
	private static void locations(final Path root, final Path locator)throws Exception{
		final Path moved=root.resolve("moved");
		Files.createDirectory(moved);
		final Path relocated=moved.resolve("family.config");
		write(relocated, validLocator());
		check(values(prepare(relocated, "tails").arguments()).get("tailreference")
			.equals(moved.resolve("tails/classifier.config").toString()), "Locator relocation kept an original absolute path");
		final FamilyModeOptions.Selection selected=prepare(locator, "tails");
		try{
			selected.protectOutputs(new String[]{locator.toString()});
			throw new AssertionError("Locator output overwrite allowed");
		}
		catch(IllegalArgumentException expected){check(expected.getMessage().contains("overwrite"), "Wrong overwrite diagnostic");}
		final Path alias=root.resolve("locator-alias");
		Files.createSymbolicLink(alias, locator);
		try{
			selected.protectOutputs(new String[]{alias.toString()});
			throw new AssertionError("Locator alias overwrite allowed");
		}
		catch(IllegalArgumentException expected){check(expected.getMessage().contains("overwrite"), "Wrong alias diagnostic");}
		final Path invalid=root.resolve("invalid.config");
		write(invalid, FamilyModeOptions.HEADER+"\nsmall=small\ntails=tails\nsmall=again\nheads=heads\n");
		reject(new String[]{"familymode=tails", "familyreference="+invalid}, "one relative directory");
		write(invalid, FamilyModeOptions.HEADER+"\nsmall=../escape\ntails=tails\nheads=heads\n");
		reject(new String[]{"familymode=tails", "familyreference="+invalid}, "one relative directory");
		write(invalid, "#wrong\nsmall=small\ntails=tails\nheads=heads\n");
		reject(new String[]{"familymode=tails", "familyreference="+invalid}, "Wrong family package locator version");
	}

	/*--------------------------------------------------------------*/
	/*----------------        Fixture helpers       ----------------*/
	/*--------------------------------------------------------------*/

	/** Supplies the fixture locator while preserving the order of extra user arguments. */
	private static FamilyModeOptions.Selection prepare(final Path locator, final String mode, final String... extra){
		final ArrayList<String> args=new ArrayList<String>(Arrays.asList("familymode="+mode, "familyreference="+locator));
		args.addAll(Arrays.asList(extra));
		return FamilyModeOptions.prepare(args.toArray(new String[args.size()]));
	}
	/** Indexes expanded arguments and fails if a normalized key appears twice. */
	private static Map<String, String> values(final String[] args){
		final HashMap<String, String> values=new HashMap<String, String>();
		for(String arg:args){
			final int equal=arg.indexOf('=');
			final String key=(equal<0 ? arg : arg.substring(0, equal)).toLowerCase(Locale.ROOT);
			check(!values.containsKey(key), "Unexpected duplicate argument: "+key);
			values.put(key, equal<0 ? null : arg.substring(equal+1));
		}
		return values;
	}
	/** Feeds tail arguments through the production formula builder. */
	private static FamilyBonusFormula build(final String[] args){
		final FamilyBonusFormula.Builder builder=new FamilyBonusFormula.Builder();
		for(String arg:args){
			final int equal=arg.indexOf('=');
			final String key=equal<0 ? arg : arg.substring(0, equal);
			if(key.toLowerCase(Locale.ROOT).startsWith("tail")){
				builder.parse(key, ordinaryValue(equal<0 ? null : arg.substring(equal+1)));
			}
		}
		return builder.build();
	}
	/** Exercise the actual resource-option contract rather than only inspecting the expanded list. */
	private static void validatePackages(final String[] args){
		final CallGenes.TailCascadeOptions options=new CallGenes.TailCascadeOptions();
		for(String arg:args){
			final int equal=arg.indexOf('=');
			final String key=equal<0 ? arg : arg.substring(0, equal);
			options.parse(key.toLowerCase(Locale.ROOT), ordinaryValue(equal<0 ? null : arg.substring(equal+1)));
		}
		options.validate("tailcascade");
		checks++;
	}
	/** Mirrors the ordinary parser's null/empty argument-value normalization. */
	private static String ordinaryValue(final String value){return value==null || value.isEmpty() || value.equalsIgnoreCase("null") ? null : value;}
	/** Requires rejection by the public expansion API with the expected diagnostic. */
	private static void reject(final String[] args, final String fragment){
		try{
			FamilyModeOptions.prepare(args);
			throw new AssertionError("Invalid preset accepted: "+Arrays.toString(args));
		}
		catch(IllegalArgumentException expected){check(expected.getMessage().contains(fragment), "Wrong rejection: "+expected);}
	}
	/** Returns the smallest valid portable locator used by the expansion fixtures. */
	private static String validLocator(){return FamilyModeOptions.HEADER+"\nsmall=small\ntails=tails\nheads=heads\n";}
	/** Writes one UTF-8 fixture file. */
	private static void write(final Path path, final String text)throws Exception{Files.write(path, text.getBytes(StandardCharsets.UTF_8));}
	/** Counts successful checks and stops immediately on a mismatched contract. */
	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
		checks++;
	}
	private static int checks;
}
