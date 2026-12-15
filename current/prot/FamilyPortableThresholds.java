package prot;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Base64;
import java.util.HashMap;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.LineParser2;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;
import prot.FamilyProfileA48.Row;

/** Relocates an already fitted buffered direct classifier without recalibrating its gates.
 * Resource roles bind relative paths, declared formats, parsed headers and byte sizes.
 * Transient file stamps detect observable changes during a load. These are structural
 * checks, not authentication of arbitrary same-size/same-header replacement payloads.
 * The ordinary direct reference, PODSUM, ranking and assignment readers are reused.
 * @author Brian Bushnell, Ayaka, Yelan
 */
public final class FamilyPortableThresholds{

	private FamilyPortableThresholds(){}

	/** Uses the existing BBTools parser and stream lifecycle; no payload hashing is performed.
	 * Optional referencefile= binds an exactly equivalent raw64 A48 reference in encoding=a48 mode.
	 */
	public static void main(String[] args)throws Exception{
		final PreParser pre=new PreParser(args,FamilyPortableThresholds.class,false);
		final Parser parser=new Parser();parser.overwrite=false;
		String id=null;Path profileList=null,referenceFile=null;boolean a48=false,encodingSeen=false,
			scaled24Reference=false,referenceEncodingSeen=false;
		try{
			for(String arg:pre.args){
				final String[] pair=Parse.splitOnFirst(arg,'=');
				final String key=pair[0].toLowerCase(java.util.Locale.ROOT),value=pair.length==2 ? pair[1] : null;
				if(key.equals("recipeid")){require(id==null,"recipeid may occur only once");id=value;}
				else if(key.equals("profilelist")){
					require(profileList==null && value!=null && !value.isEmpty(),"profilelist requires one explicit replacement list");
					profileList=Paths.get(value);
				}
				else if(key.equals("referencefile")){
					require(referenceFile==null && value!=null && !value.isEmpty(),"referencefile requires one explicit replacement reference");
					referenceFile=Paths.get(value);
				}
				else if(key.equals("encoding")){
					require(!encodingSeen && ("legacy".equals(value) || "a48".equals(value)),"encoding must occur once as legacy or a48");
					encodingSeen=true;a48="a48".equals(value);
				}
				else if(key.equals("referenceencoding")){
					require(!referenceEncodingSeen && ("legacy".equals(value) || "scaled24".equals(value)),
						"referenceencoding must occur once as legacy or scaled24");
					referenceEncodingSeen=true;scaled24Reference="scaled24".equals(value);
				}
				else{require(parser.parse(arg,key,value),"Unknown portable export option: "+arg);}
			}
			require(parser.in1!=null && parser.out1!=null && !parser.overwrite && !parser.append,
				"Require in=fitted_classifier out=fresh_package recipeid=release_identity; never overwrite or append");
			export(Paths.get(parser.in1),Paths.get(parser.out1),id,Shared.threads(),a48,profileList,referenceFile,
				scaled24Reference);
			pre.outstream.println("FAMILY_PORTABLE_THRESHOLDS_EXPORT_PASS "+parser.out1);
		}finally{Shared.closeStream(pre.outstream);}
	}

	/** Copies one validated schema3 package. Existing compressed payloads are copied unchanged;
	 * the new threshold stream uses the established external BGZF level9 writer.
	 */
	public static void export(Path source,Path destination,String recipeId,int threads)throws Exception{
		export(source,destination,recipeId,threads,false,null,null,false);
	}

	/** Fresh A48 candidate: gate words and medians remain exact; member KD is
	 * explicitly narrowed to float32 and needs fixed-input caller validation.
	 * This does not change the legacy export or either existing reader format.
	 */
	public static void exportA48(Path source,Path destination,String recipeId,int threads)throws Exception{
		exportA48(source,destination,recipeId,threads,null);
	}

	/** Reuses already encoded profiles only after exact row and companion-summary comparison.
	 * The fitted source, references and gates remain authoritative; output is always fresh.
	 */
	public static void exportA48(Path source,Path destination,String recipeId,int threads,Path profileList)throws Exception{
		exportA48(source,destination,recipeId,threads,profileList,null);
	}

	/** Bind an existing raw64 reference only after exact header, physical roster and payload equality.
	 * The original fitted package is still loaded first; no fitted gate or scalar bound is recomputed.
	 */
	public static void exportA48(Path source,Path destination,String recipeId,int threads,Path profileList,Path referenceFile)throws Exception{
		export(source,destination,recipeId,threads,true,profileList,referenceFile,false);
	}

	private static void export(Path source,Path destination,String recipeId,int threads,boolean a48,
			Path profileList,Path referenceFile,boolean scaled24Reference)throws Exception{
		require(source!=null && destination!=null && threads>0,"Portable export needs source, destination and positive workers");
		require(profileList==null || a48,"Profile replacements require explicit encoding=a48");
		require(referenceFile==null || a48,"Reference replacements require explicit encoding=a48");
		require(!scaled24Reference || a48,"Scaled 24-bit references require explicit encoding=a48");
		require(!scaled24Reference || referenceFile==null,"Scaled 24-bit references must be generated from the loaded package");
		identifier(recipeId);
		final FamilyScoringPackage pack=new FamilyScoringPackage(source,FamilyCalibration.VerificationMode.STRUCTURAL);
		final HashMap<String,String> options=pack.resolvedOptions();
		require(pack.compactHeader()==null && options.containsKey(FamilyNegativePercentile.KEY),
			"Portable v1 exports the fitted direct classifier, not an unfitted or compact package");
		final Path original=Paths.get(options.get(FamilyNegativePercentile.KEY));
		rejectOtherPolicies(original,options);
		final FamilyTailCascade.LoadedClassifier loaded=pack.load(threads);
		final StructuralInputs tracker=new StructuralInputs();tracker.track(original);
		final Gates gates=readResearch(original,loaded);
		final float storedBeta=a48 ? beta24(gates.beta) : 0;
		final String view=view(options);
		final Path published=destination.toAbsolutePath().normalize();
		require(!Files.exists(published,LinkOption.NOFOLLOW_LINKS),"Portable destination must be fresh: "+published);
		final TreeMap<String,Path> inputs=resources(options,tracker);
		if(profileList!=null){replaceProfiles(inputs,options,profileList,tracker);}
		if(referenceFile!=null){replaceReference(inputs,referenceFile,tracker,threads);}
		final FamilyHeuristicMetadata metadata;
		if(a48 && (inputs.containsKey("lengthmedians") || inputs.containsKey("familyhydro"))){
			require(inputs.containsKey("lengthmedians"),"Hydrophobicity export requires its corresponding member median binding");
			final MemberLengthRange range=options.containsKey(MemberLengthRange.MIN_KEY) || options.containsKey(MemberLengthRange.MAX_KEY)
				? MemberLengthRange.from(options) : MemberLengthRange.LEGACY_CAPACITY;
			metadata=new FamilyHeuristicMetadata(loaded.config(),inputs.get("lengthmedians"),options.get("lengthmedianssha80"),
				inputs.get("familyhydro"),options.get("familyhydrosha80"),FamilyCalibration.VerificationMode.STRUCTURAL,range);
		}else{metadata=null;}
		for(Path path:inputs.values()){require(!path.startsWith(published),"Export cannot enclose an original input: "+path);}
		pack.verify();tracker.verify();
		Files.createDirectories(published.getParent());
		final Path root=Files.createTempDirectory(published.getParent(),"."+published.getFileName()+"-staging-");
		final TreeMap<String,Path> outputs=new TreeMap<String,Path>();
		for(Map.Entry<String,Path> entry:inputs.entrySet()){
			final String role=entry.getKey();
			if(role.equals("ddlprofiles")){continue;}
			// Retain the complete filename: the ordinary reader selects compression from its suffix.
			final boolean member=a48 && (role.equals("lengthmedians") || role.equals("familyhydro"));
			final boolean scaledReference=scaled24Reference && role.equals("familyreferences");
			final String filename=member ? role+".a48.tsv.gz" :
				scaledReference ? "references.scaled24.tsv.gz" : entry.getValue().getFileName().toString();
			final Path target=role.startsWith("ddlprofile.") ?
				root.resolve("resources/profiles/"+role.substring(11)+"/"+filename) :
				role.startsWith("ddlsummary.") ? root.resolve("resources/profiles/"+role.substring(11)+"/summary.tsv") :
				root.resolve("resources/"+role+"/"+filename);
			Files.createDirectories(target.getParent());
			if(scaledReference){loaded.writeScaled24References(target,Long.MAX_VALUE);}
			else if(member){metadata.writePortable(target,role.equals("familyhydro"));}
			else{Files.copy(entry.getValue(),target);}
			outputs.put(role,target);
		}
		if(inputs.containsKey("ddlprofiles")){
			final Path target=root.resolve("resources/ddlprofiles.tsv");
			final ByteBuilder list=new ByteBuilder();
			for(int i=0;outputs.containsKey("ddlprofile."+i);i++){
				list.append(target.getParent().relativize(outputs.get("ddlprofile."+i)).toString())
					.append("\tunmeasured\tunmeasured\n");
			}
			write(target,list);outputs.put("ddlprofiles",target);
		}
		final HashMap<String,String> selected=new HashMap<String,String>(options);
		for(String role:PATHS){
			if(outputs.containsKey(role)){selected.put(role,outputs.get(role).toString());}
		}
		if(outputs.containsKey("ddlprofiles")){selected.put("ddlprofilessha80","unmeasured");}
		if(referenceFile!=null || scaled24Reference){selected.put("familyreferencessha80","unmeasured");}
		final Path threshold=root.resolve("negative_thresholds.tsv.gz");
		selected.put(FamilyNegativePercentile.KEY,threshold.toString());
		selected.put(FamilyNegativePercentile.KEY+"sha80","unmeasured");
		final GateScales scales=a48 ? GateScales.make(gates) : null;
		final ByteBuilder header=new ByteBuilder(a48 ? A48_MAGIC : MAGIC).nl().append("#package\t").append(recipeId).tab().append(view).nl()
			.append("#floors\t");
		if(a48){
			appendHigh24(header,Float.intBitsToFloat(gates.identityFloor),ROUND_DOWN).tab();
			appendHigh24(header,Float.intBitsToFloat(gates.scoreFloor),ROUND_DOWN);
		}
		else{header.append(gates.identityFloor).tab().append(gates.scoreFloor);}
		header.nl().append("#member_beta\t");
		// The explicit metadata conversion must preserve the beta==1 validation branch.
		if(a48){appendHigh24(header,storedBeta,ROUND_NEAREST);}else{header.append(Double.toString(gates.beta));}
		if(a48){header.nl().append("#gate_scales\t").append(scales.toString());}
		header.nl()
			.append("#scoring\t").append(loaded.alignmentScoring().binding()).tab().append(loaded.alignmentModeName())
			.tab().append(loaded.alignmentMinimumSpan()).tab().append(loaded.alignmentMinimumPaired()).nl();
		final TreeMap<String,String> policy=policy(selected,outputs);
		for(Map.Entry<String,String> entry:policy.entrySet()){
			header.append("#option\t").append(entry.getKey()).tab().append(entry.getValue()).nl();
		}
		for(Map.Entry<String,Path> entry:outputs.entrySet()){
			final byte[] first=firstLine(entry.getValue());
			header.append("#resource\t").append(entry.getKey()).tab().append(root.relativize(entry.getValue()).toString())
				.tab().append(Files.size(entry.getValue())).tab().append(format(entry.getKey(),first))
				.tab().append(Base64.getEncoder().encodeToString(first)).nl();
		}
		final ByteStreamWriter out=FamilyMemberRetention.bgzfWriter(threshold);out.start();
		final ByteBuilder row=new ByteBuilder();
		try{
			out.print(header.append(COLUMNS).nl());
			for(int i=0;i<loaded.familyCount();i++){
				row.clear().append(loaded.familyRankAt(i)).tab().append(loaded.familyIdAt(i)).tab().append(view);
				for(int g=0;g<4;g++){
					row.tab().append(GATE_ROLES[g]).append(':');
					if(a48){scales.append(row,g,Float.intBitsToFloat(gates.words[g][i]));}
					else{row.append(gates.words[g][i]);}
				}
				out.print(row.nl());
			}
		}finally{require(!out.poisonAndWait(),"Portable threshold output failed: "+threshold);}
		final ByteBuilder config=new ByteBuilder(CONFIG_MAGIC).tab().append(recipeId).tab().append(view)
			.append("\nverification=structural\n");
		for(String key:new TreeSet<String>(selected.keySet())){
			final String value=key.equals(FamilyNegativePercentile.KEY) ? root.relativize(threshold).toString() :
				outputs.containsKey(key) ? root.relativize(outputs.get(key)).toString() : selected.get(key);
			config.append(key).append('=').append(value).nl();
		}
		write(root.resolve("classifier.config"),config);
		pack.verify();tracker.verify();
		final FamilyScoringPackage portable=new FamilyScoringPackage(root,FamilyCalibration.VerificationMode.STRUCTURAL);
		final FamilyTailCascade.LoadedClassifier reread=portable.load(threads);
		compareLoaded(loaded,reread,!a48);
		if(metadata!=null){
			final FamilyHeuristicMetadata rereadMetadata=new FamilyHeuristicMetadata(reread.config(),outputs.get("lengthmedians"),"unmeasured",
				outputs.get("familyhydro"),outputs.containsKey("familyhydro") ? "unmeasured" : null,
				FamilyCalibration.VerificationMode.STRUCTURAL,metadata.memberRange);
			for(int i=0;i<metadata.families();i++){
				require(Double.doubleToRawLongBits(metadata.median(i))==Double.doubleToRawLongBits(rereadMetadata.median(i)),
					"A48 sidecar changed an exact length median");
				if(metadata.hasHydrophobicity()){
					require(Double.doubleToRawLongBits((double)(float)metadata.hydrophobicity(i))==Double.doubleToRawLongBits(rereadMetadata.hydrophobicity(i)),
						"A48 hydrophobicity must match the explicitly selected float32 candidate");
				}
			}
		}
		final Gates copied=readPortable(threshold,loaded,portable.resolvedOptions());
		if(!a48){
			for(int g=0;g<4;g++){require(Arrays.equals(gates.words[g],copied.words[g]),"Portable round trip changed gate words: "+GATE_ROLES[g]);}
		}
		portable.verify();pack.verify();tracker.verify();
		write(root.resolve("PASS"),new ByteBuilder("FAMILY_PORTABLE_THRESHOLDS_EXPORT_PASS\n"));
		// A failed export leaves its unpublished sibling for diagnosis; retry uses a different sibling.
		Files.move(root,published);
	}

	/** Compare the complete physical reference model, including empty rows and exact raw64 bounds. */
	private static void replaceReference(TreeMap<String,Path> inputs,Path referenceFile,
			StructuralInputs tracker,int threads)throws IOException{
		final Path original=inputs.get("familyreferences"),replacement=referenceFile.toAbsolutePath().normalize();
		require(original!=null,"A replacement reference cannot add a roster absent from the fitted source");
		tracker.track(replacement);
		require(REFERENCE_A48_FORMAT.equals(format("familyreferences",firstLine(replacement))),
			"Replacement reference must use the supported raw64 A48 format");
		final FamilyReferenceLoader.Loaded before=FamilyReferenceLoader.loadMetricBound(original.toString(),threads,1000000);
		final FamilyReferenceLoader.Loaded after=FamilyReferenceLoader.loadMetricBound(replacement.toString(),threads,before.all.length);
		FamilyReferenceA48.requireEquivalent(before,after);
		tracker.verify();
		inputs.put("familyreferences",replacement);
	}

	/** Match each replacement to the original list ordinal before changing any output binding. */
	private static void replaceProfiles(TreeMap<String,Path> inputs,HashMap<String,String> options,
			Path profileList,StructuralInputs tracker)throws IOException{
		require(inputs.containsKey("ddlprofiles"),"A replacement list cannot add profiles absent from the fitted source");
		final HashMap<String,String> replacementOptions=new HashMap<String,String>(options);
		replacementOptions.put("ddlprofiles",profileList.toAbsolutePath().normalize().toString());
		final TreeMap<String,Path> replacements=resources(replacementOptions,tracker);
		require(inputs.keySet().equals(replacements.keySet()),"Replacement list must retain every original profile and summary role");
		for(int i=0;inputs.containsKey("ddlprofile."+i);i++){
			compareProfiles(inputs.get("ddlprofile."+i),replacements.get("ddlprofile."+i));
			compareBytes(inputs.get("ddlsummary."+i),replacements.get("ddlsummary."+i));
		}
		tracker.verify();
		for(Map.Entry<String,Path> entry:replacements.entrySet()){
			if(entry.getKey().startsWith("ddlprofile") || entry.getKey().startsWith("ddlsummary.")){
				inputs.put(entry.getKey(),entry.getValue());
			}
		}
	}

	/** Decode with the product codec; compare the count-bearing fields unless v3 intentionally drops counts. */
	private static void compareProfiles(Path original,Path replacement)throws IOException{
		final String replacementFormat=format("ddlprofile.0",firstLine(replacement));
		if(replacementFormat.equals("family_profile_a48_keyblock_stream16_v1") ||
				replacementFormat.equals("family_profile_a48_keyblock_triplet_v1")){
			compareKeyProfiles(original,replacement);return;
		}
		try(FamilyProfileA48.Reader a=new FamilyProfileA48.Reader(original);
				FamilyProfileA48.Reader b=new FamilyProfileA48.Reader(replacement)){
			require(b.format().equals("family_profile_a48_v1") || b.format().equals("family_profile_a48_block_v1"),
				"Replacement profile must use a supported A48 schema: "+replacement);
			long rows=0;
			for(FamilyProfileA48.Row left=a.next(),right=b.next();left!=null || right!=null;left=a.next(),right=b.next()){
				require(left!=null && right!=null,"Replacement profile row count differs at ordinal "+rows);
				require(left.namespace.equals(right.namespace) && left.family.equals(right.family) &&
					left.width==right.width && left.members==right.members && left.residues==right.residues && left.words==right.words &&
					left.mode.equals(right.mode) && Arrays.equals(left.values,right.values) &&
					Arrays.equals(left.support,right.support) && Arrays.equals(left.occupancy,right.occupancy),
					"Replacement profile changed an original field or row order at ordinal "+rows);
				rows++;
			}
			require(rows>0,"An empty replacement profile cannot be published");
		}
	}

	/** Key-only blocks intentionally drop construction counts, retaining the runtime roster and modal row. */
	private static void compareKeyProfiles(Path original,Path replacement)throws IOException{
		try(FamilyProfileA48.Reader a=new FamilyProfileA48.Reader(original);
				FamilyProfileBlockA48.Reader b=new FamilyProfileBlockA48.Reader(replacement)){
			long rows=0;
			for(Row left=a.next(),right=b.next();left!=null || right!=null;left=a.next(),right=b.next()){
				require(left!=null && right!=null,"Key-only replacement profile row count differs at ordinal "+rows);
				require(left.family.equals(right.family) && left.width==right.width && left.mode.equals(right.mode) &&
					Arrays.equals(left.values,right.values),
					"Key-only replacement profile changed roster, width, mode or keys at ordinal "+rows);
				rows++;
			}
			require(rows>0,"An empty key-only replacement profile cannot be published");
		}
	}

	/** Summaries are small metadata, but compare with bounded buffers and exact EOF. */
	private static void compareBytes(Path original,Path replacement)throws IOException{
		try(InputStream a=new BufferedInputStream(Files.newInputStream(original));
				InputStream b=new BufferedInputStream(Files.newInputStream(replacement))){
			for(int x=a.read(),y=b.read();x!=-1 || y!=-1;x=a.read(),y=b.read()){
				require(x==y,"Replacement profile summary must retain the original bytes: "+replacement);
			}
		}
	}

	/** Dispatches only the new format family; unsupported versions must fail in its reader.
	 * Recognizes the portable threshold header prefix. */
	static boolean recognizes(byte[] first){
		return first!=null && new String(first, StandardCharsets.US_ASCII).startsWith("#family_portable_thresholds\t");
	}

	/** Applies immutable buffered gates at the same final boundary as the research reader. */
	static FamilyTailCascade.LoadedClassifier load(Path file, FamilyTailCascade.LoadedClassifier parent,
			HashMap<String, String> selected)throws Exception{
		final Gates gates=readPortable(file, parent, selected);
		return parent.withNegativePercentileGates(Float.intBitsToFloat(gates.identityFloor), gates.values(2), gates.values(0), gates.values(1));
	}

	/** Validate actual resources and effective policy before accepting any terminal thresholds.
	 * Checks the classifier binding, resource declarations against actual file headers and sizes,
	 * and family rows before returning gates. */
	private static Gates readPortable(Path file, FamilyTailCascade.LoadedClassifier parent,
			HashMap<String, String> selected)throws Exception{
		rejectOtherPolicies(file, selected);
		final Path root=file.toAbsolutePath().normalize().getParent();
		final StructuralInputs tracker=new StructuralInputs(); tracker.track(file);
		final Path config=root.resolve("classifier.config"); tracker.track(config);
		final LineParser1 configHeader=new LineParser1('\t'); configHeader.set(firstLine(config));
		require(configHeader.terms()==4 && configHeader.termEquals("#family_portable_classifier", 0) &&
			configHeader.termEquals("1", 1),"Portable thresholds require their versioned classifier binding");
		final String expectedId=configHeader.parseString(2), expectedView=configHeader.parseString(3); identifier(expectedId);
		final TreeMap<String, Path> actual=resources(selected, tracker), declared=new TreeMap<String, Path>();
		final TreeMap<String, String> recorded=new TreeMap<String, String>();
		final Gates gates=new Gates(parent.familyCount());
		final ByteFile in=ByteFile.makeByteFile1(file.toString(), false); final LineParser1 lp=new LineParser1('\t');
		String view=null; GateScales scales=null; boolean floors=false, beta=false, scoring=false, columns=false; int rows=0;
		try{
			final byte[] formatHeader=in.nextLine();
			final boolean scaledA48=Arrays.equals(formatHeader, A48_MAGIC.getBytes(StandardCharsets.US_ASCII));
			final boolean rawA48=Arrays.equals(formatHeader, A48_RAW_MAGIC.getBytes(StandardCharsets.US_ASCII));
			require(scaledA48 || rawA48 || Arrays.equals(formatHeader, MAGIC.getBytes(StandardCharsets.US_ASCII)),
				"Unsupported portable threshold version");
			for(byte[] line=in.nextLine(); line!=null; line=in.nextLine()){
				lp.set(line);
				if(!columns){
					if(lp.termEquals("#package", 0)){
						require(view==null && lp.terms()==3,"Portable package identity/view must occur once");
						identifier(lp.parseString(1)); view=lp.parseString(2);
						require(expectedId.equals(lp.parseString(1)),"Portable threshold recipe identity differs from classifier.config");
						require(view.equals(expectedView) && view.equals(view(selected)),"Portable thresholds belong to a different family view");
					}else if(lp.termEquals("#floors", 0)){
						require(!floors && lp.terms()==3,"Portable global floors must occur once"); floors=true;
						gates.identityFloor=scaledA48 ? Float.floatToRawIntBits(parseHigh24(lp, 1)) :
							word(lp, 1, 0, rawA48, false, null, 0);
						gates.scoreFloor=scaledA48 ? Float.floatToRawIntBits(parseHigh24(lp, 2)) :
							word(lp, 2, 0, rawA48, false, null, 0);
					}else if(lp.termEquals("#member_beta", 0)){
						require(!beta && lp.terms()==2,"Portable member beta must occur once"); beta=true;
						gates.beta=scaledA48 ? parseHigh24(lp, 1) :
							rawA48 ? Float.intBitsToFloat((int)FamilyHeuristicMetadata.a48(lp, 1, 0, 32)) :
							Double.parseDouble(lp.parseString(1));
						require(Double.isFinite(gates.beta) && gates.beta>=0 && gates.beta<=1,"Portable member beta outside [0,1]");
					}else if(lp.termEquals("#gate_scales", 0)){
						require(scaledA48 && scales==null && lp.terms()==2,"Scaled A48 gates require one scale field");
						scales=GateScales.parse(lp.parseString(1));
					}else if(lp.termEquals("#scoring", 0)){
						require(!scoring && lp.terms()==5,"Portable scorer binding must occur once"); scoring=true;
						require(parent.alignmentScoring().binding().equals(lp.parseString(1)) &&
							parent.alignmentModeName().equals(lp.parseString(2)) &&
							parent.alignmentMinimumSpan()==lp.parseInt(3) && parent.alignmentMinimumPaired()==lp.parseInt(4),
							"Portable gates differ from the effective scorer, alphabet, units or alignment geometry");
					}else if(lp.termEquals("#option", 0)){
						require(lp.terms()==3 && recorded.put(lp.parseString(1), lp.parseString(2))==null,"Duplicate/malformed portable policy");
					}else if(lp.termEquals("#resource", 0)){
						require(lp.terms()==6,"Portable resource requires role, relative path, bytes, format and parsed header");
						final String role=lp.parseString(1); final Path path=resolve(root, lp.parseString(2));
						require(declared.put(role, path)==null && actual.containsKey(role) && actual.get(role).equals(path),
							"Missing, duplicated or substituted portable resource role: "+role);
						final byte[] first=firstLine(path);
						require(Files.size(path)==lp.parseLong(3) && format(role, first).equals(lp.parseString(4)) &&
							Arrays.equals(first, Base64.getDecoder().decode(lp.parseString(5))),"Portable resource header/size differs: "+role);
					}else{
						require(Arrays.equals(line, COLUMNS.getBytes(StandardCharsets.US_ASCII)) && view!=null && floors && beta &&
							scoring && (!scaledA48 || scales!=null),
							"Incomplete or unknown portable header");
						require(actual.keySet().equals(declared.keySet()),"Portable header must cover every parsed resource, including nested profiles");
						require(recorded.equals(policy(selected, actual)),"Portable parent policy differs from its fitted settings");
						columns=true;
					}
					continue;
				}
				require(lp.terms()==7 && rows<parent.familyCount() && lp.parseInt(0)==parent.familyRankAt(rows) &&
					lp.termEquals(parent.familyIdAt(rows), 1) && lp.termEquals(view, 2),"Portable rows must retain ordered physical rank, live ID and view");
				for(int g=0; g<4; g++){
					lp.setBounds(g+3); final byte[] prefix=GATE_PREFIXES[g];
					require(lp.b()-lp.a()>prefix.length,"Missing named gate word");
					for(int k=0; k<prefix.length; k++){require(lp.line()[lp.a()+k]==prefix[k],"Portable gate role/column swap");}
					gates.words[g][rows]=word(lp, g+3, prefix.length, rawA48, scaledA48, scales, g);
				}
				if(scaledA48 && (gates.beta==1 || !parent.familyAlignmentEnabledAt(rows))){
					gates.words[2][rows]=gates.identityFloor;
					gates.words[3][rows]=gates.scoreFloor;
				}
				gates.validate(rows, parent); rows++;
			}
		}finally{require(!in.close(),"Portable threshold read failed");}
		require(columns && rows==parent.familyCount(),"Truncated portable gate roster"); tracker.verify(); return gates;
	}

	/** The ordinary research load has already validated provenance and policy; retain its four raw words. */
	private static Gates readResearch(Path file,FamilyTailCascade.LoadedClassifier loaded){
		final ByteFile in=ByteFile.makeByteFile1(file.toString(),false);final LineParser1 lp=new LineParser1('\t');
		final Gates gates=new Gates(loaded.familyCount());boolean columns=false,floors=false,beta=false;int rows=0;
		try{
			require(Arrays.equals(in.nextLine(),"#family_negative_percentile_thresholds\t3".getBytes(StandardCharsets.US_ASCII)),
				"Portable v1 supports buffered research schema3 only; other policies need explicit support");
			for(byte[] line=in.nextLine();line!=null;line=in.nextLine()){
				lp.set(line);
				if(!columns){
					if(lp.termEquals("#parameters",0)){
						require(!floors && lp.terms()==9,"Research floors must occur once");floors=true;
						gates.identityFloor=Float.floatToRawIntBits(Float.parseFloat(lp.parseString(3)));
						gates.scoreFloor=Float.floatToRawIntBits(Float.parseFloat(lp.parseString(4)));
					}else if(lp.termEquals("#member_buffer",0)){
						require(!beta && lp.terms()==4,"Research member beta must occur once");beta=true;gates.beta=Double.parseDouble(lp.parseString(1));
					}else if(line.length>0 && line[0]!='#'){
						require(Arrays.equals(line,RESEARCH_COLUMNS.getBytes(StandardCharsets.US_ASCII)) && floors && beta,"Unsupported research gate columns");columns=true;
					}
					continue;
				}
				require(lp.terms()==6 && rows<loaded.familyCount() && lp.parseInt(0)==loaded.familyRankAt(rows) &&
				lp.termEquals(loaded.familyIdAt(rows),1),"Research roster changed after loading");
				for(int g=0;g<4;g++){gates.words[g][rows]=integer(lp,g+2,0);}
				gates.validate(rows,loaded);
				require((double)Float.intBitsToFloat(gates.words[0][rows])==loaded.familyIdentityGateAt(rows) &&
					(double)Float.intBitsToFloat(gates.words[1][rows])==loaded.familyBlosumGateAt(rows) &&
					Float.intBitsToFloat(gates.words[2][rows])==loaded.familyEffectiveIdentityLowerAt(rows),"Research gate words differ from the loaded effective classifier");
				rows++;
			}
		}finally{require(!in.close(),"Research threshold read failed");}
		require(columns && rows==loaded.familyCount(),"Research gate roster incomplete");return gates;
	}

	/** Discover only runtime files, including every path read through the nested profile list. */
	private static TreeMap<String,Path> resources(HashMap<String,String> options,StructuralInputs tracker)throws IOException{
		final TreeMap<String,Path> result=new TreeMap<String,Path>();
		for(String role:PATHS){
			if(!options.containsKey(role)){continue;}
			final Path path=Paths.get(options.get(role)).toAbsolutePath().normalize();tracker.track(path);result.put(role,path);
		}
		if(result.containsKey("ddlprofiles")){
			final Path list=result.get("ddlprofiles");final ByteFile in=ByteFile.makeByteFile1(list.toString(),false);
			final LineParser1 lp=new LineParser1('\t');int index=0;
			try{
				for(byte[] line=in.nextLine();line!=null;line=in.nextLine()){
					lp.set(line);require(lp.terms()==3 && !lp.parseString(0).isEmpty(),"Profile list must retain three fields");
					final Path profile=list.getParent().resolve(lp.parseString(0)).normalize();
					final Path summary=profile.getParent().resolve("summary.tsv");
					tracker.track(profile);tracker.track(summary);
					result.put("ddlprofile."+index,profile);result.put("ddlsummary."+index,summary);index++;
				}
			}finally{require(!in.close(),"Profile-list read failed");}
			require(index>0,"Portable profile list cannot be empty");
		}
		require(result.containsKey("familyreferences"),"Portable package requires its actual reference roster");return result;
	}

	/** Normalize resource locators to roles; identity labels are inherited metadata, not scoring policy. */
	private static TreeMap<String,String> policy(HashMap<String,String> options,TreeMap<String,Path> resources){
		final TreeMap<String,String> result=new TreeMap<String,String>();
		for(Map.Entry<String,String> entry:options.entrySet()){
			final String key=entry.getKey(),value=entry.getValue();
			if(key.equals(FamilyNegativePercentile.KEY) || key.endsWith("sha80")){continue;}
			if(resources.containsKey(key)){result.put(key,"@"+key);}
			else{
				require(value.indexOf('\t')<0 && value.indexOf('\n')<0 && value.indexOf('\r')<0 && !absolutePolicyValue(value),
					"Portable policy must not contain an undeclared absolute resource or a row delimiter: "+key);
				result.put(key,value);
			}
		}
		return result;
	}

	/** Semantic score bindings contain colons and are not filesystem paths, especially on Windows. */
	private static boolean absolutePolicyValue(String value){
		assert(value!=null) : "Resolved classifier options require explicit nonnull values";
		return value.startsWith("/") || value.startsWith("\\") || value.length()>2 &&
			((value.charAt(0)>='A' && value.charAt(0)<='Z') || (value.charAt(0)>='a' && value.charAt(0)<='z')) &&
			value.charAt(1)==':' && (value.charAt(2)=='/' || value.charAt(2)=='\\');
	}

	/** View is inferred from the actual member/query policy, never a caller-supplied relabeling. */
	private static String view(HashMap<String,String> options){
		final String min=options.get("minqueryaa"),max=options.get("maxqueryaa");
		if("40".equals(min) && "99".equals(max)){return "short";}
		require("100".equals(min) && "100".equals(max),"Portable v1 needs the existing SHORT40..99 or100-aa view");
		return options.getOrDefault("alignmentmode","").startsWith("pin_left_") ? "heads" : "tails";
	}

	private static void rejectOtherPolicies(Path file,HashMap<String,String> options){
		require(!options.containsKey(FamilyNegativePercentile.BLEND_A) && !options.containsKey(FamilyNegativePercentile.BLEND_B),
			"Portable buffered v1 does not flatten negative blend policies");
		require(!Files.exists(file.toAbsolutePath().getParent().resolve("gate_mapping.tsv")),
			"Portable buffered v1 does not discard an optional gate comparison mapping");
	}

	/** Both syntactic traversal and an escaping symlink fail before any resource is accepted. */
	private static Path resolve(Path root,String relative)throws IOException{
		final Path local=Paths.get(relative);
		require(!relative.isEmpty() && !local.isAbsolute() && !relative.startsWith("?") && local.normalize().equals(local),"Resource paths must be normalized package-relative paths");
		final Path target=root.resolve(local).normalize();
		require(target.startsWith(root) && Files.isRegularFile(target,LinkOption.NOFOLLOW_LINKS) &&
			target.toRealPath().startsWith(root.toRealPath()),"Portable resource must remain a regular file inside the package root: "+relative);
		return target;
	}

	/** First records are structural schema declarations; the ordinary loaders validate remaining content. */
	private static byte[] firstLine(Path path){
		final ByteFile in=ByteFile.makeByteFile1(path.toString(),false);
		try{final byte[] line=in.nextLine();require(line!=null && line.length>0,"Empty portable dependency: "+path);return line.clone();}
		finally{require(!in.close(),"Dependency header read failed: "+path);}
	}
	private static String format(String role,byte[] header){
		if(role.equals("familyreferences")){
			final LineParser1 lp=new LineParser1('\t');lp.set(header);
			if(lp.termEquals("#family_reference_a48",0)){
				require(FamilyReferenceA48.recognizes(header),"Unsupported portable family reference version");
				return REFERENCE_A48_FORMAT;
			}
			require(lp.terms()>2 && lp.termEquals("#family_reference",0),"Missing versioned family reference header");return lp.parseString(1);
		}
		if(role.startsWith("ddlprofile.")){
			// These existing text schemas retain their ordinary loader and are not key-only replacements.
			if(Arrays.equals(header,DDLFamilyProfiles.HEADER16_CONSENSUS_BOUND.getBytes(StandardCharsets.US_ASCII)) ||
				Arrays.equals(header,DDLFamilyProfiles.HEADER16_POSITIONS.getBytes(StandardCharsets.US_ASCII)) ||
				Arrays.equals(header,DDLFamilyProfiles.HEADER32.getBytes(StandardCharsets.US_ASCII))){return "family_profile_tsv_v1";}
			final String text=new String(header,StandardCharsets.US_ASCII);
			if(FamilyProfileBlockA48.recognizes(text)){return FamilyProfileBlockA48.format(text);}
			return FamilyProfileA48.format(header);
		}
		if(role.startsWith("ddlsummary.")){return "family_profile_summary_v1";}
		return role+"_v1";
	}
	private static void identifier(String value){require(value!=null && value.matches("[A-Za-z0-9][A-Za-z0-9._-]{0,127}"),"recipeid must be an explicit version identity, not a path");}
	/** Beta records the fit policy; fitted gates are copied, never recomputed.
	 * Brian's 24-bit metadata choice cannot silently cross the beta==1 branch.
	 */
	private static float beta24(double value){
		final float stored=(float)value;
		require(Double.isFinite(value) && value>=0 && value<=1 && Float.isFinite(stored) && stored>=0 && stored<=1 &&
			(value==1)==(stored==1),"Float32 member beta must preserve its finite unit domain and beta==1 policy branch");
		final float encoded=decodeHigh24(high24(stored,ROUND_NEAREST));
		require((value==1)==(encoded==1),
			"24-bit member beta must preserve its beta==1 policy branch after encoding");
		return encoded;
	}
	private static int word(LineParser1 lp,int column,int skip,boolean rawA48,boolean scaledA48,GateScales scales,int gate){
		return scaledA48 ? Float.floatToRawIntBits(scales.parse(lp,column,skip,gate)) :
			rawA48 ? (int)FamilyHeuristicMetadata.a48(lp,column,skip,32) : integer(lp,column,skip);
	}
	private static int integer(LineParser1 lp,int column,int skip){
		lp.setBounds(column);final byte[] line=lp.line();int i=lp.a()+skip;final int end=lp.b();
		require(i<end,"Missing signed float word");final boolean negative=line[i]=='-';if(negative){i++;}
		require(i<end && end-i<=10 && (end-i==1 || line[i]!='0'),"Noncanonical signed float word");long value=0;
		for(;i<end;i++){require(line[i]>='0' && line[i]<='9',"Malformed signed float word");value=value*10+line[i]-'0';}
		require(value<=(negative ? 2147483648L : Integer.MAX_VALUE) && (!negative || value>0),"Signed float word overflow");return (int)(negative ? -value : value);
	}
	private static void compareLoaded(FamilyTailCascade.LoadedClassifier a,FamilyTailCascade.LoadedClassifier b,boolean exact){
		require(a.familyCount()==b.familyCount() && a.alignmentScoring().same(b.alignmentScoring()),"Portable reload changed family count or scorer");
		for(int i=0;i<a.familyCount();i++){
			require(a.familyRankAt(i)==b.familyRankAt(i) && a.familyIdAt(i).equals(b.familyIdAt(i)),
				"Portable reload changed ordered family identity at ordinal "+i);
			require(exact ?
				a.familyIdentityGateAt(i)==b.familyIdentityGateAt(i) && a.familyBlosumGateAt(i)==b.familyBlosumGateAt(i) &&
					Float.floatToRawIntBits(a.familyEffectiveIdentityLowerAt(i))==Float.floatToRawIntBits(b.familyEffectiveIdentityLowerAt(i)) :
				b.familyIdentityGateAt(i)>=a.familyIdentityGateAt(i) && b.familyBlosumGateAt(i)>=a.familyBlosumGateAt(i) &&
					b.familyEffectiveIdentityLowerAt(i)<=a.familyEffectiveIdentityLowerAt(i),
				"Portable reload changed ordered family identity or effective gates at ordinal "+i);
		}
	}
	private static void write(Path path,ByteBuilder text){
		final ByteStreamWriter out=new ByteStreamWriter(path.toString(),false,false,false);out.start();
		try{out.print(text);}finally{require(!out.poisonAndWait(),"Portable metadata write failed: "+path);}
	}
	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}

	private static final class GateScales{
		static GateScales make(Gates gates){
			final GateScaleAccumulator[] acc=GateScaleAccumulator.array(4);
			for(int g=0;g<acc.length;g++){
				for(int bits:gates.words[g]){acc[g].add(Float.intBitsToFloat(bits));}
			}
			return new GateScales(new GateScale[]{acc[0].scale(ROUND_UP),acc[1].scale(ROUND_UP),
				acc[2].scale(ROUND_DOWN),acc[3].scale(ROUND_DOWN)});
		}
		static GateScales parse(String text){
			require(text!=null,"Missing portable gate scales");
			final GateScale[] scales=new GateScale[4];
			int start=0;
			for(int i=0;i<scales.length;i++){
				final int end=text.indexOf('|',start)<0 ? text.length() : text.indexOf('|',start);
				final int comma=text.indexOf(',',start);
				if(comma>=start && comma<end){
					require(comma>start && comma<end-1,"Portable gate scale must have base and step");
					scales[i]=GateScale.linear(parseHigh24(text,start,comma),parseHigh24(text,comma+1,end));
				}else{scales[i]=GateScale.constant(parseHigh24(text,start,end));}
				start=end+1;
			}
			require(start==text.length()+1,"Wrong number of portable gate scales");
			return new GateScales(scales);
		}
		private GateScales(GateScale[] scales_){scales=scales_;}
		void append(ByteBuilder bb,int gate,float value){
			require(gate>=0 && gate<scales.length,"Portable gate scale index out of range");
			scales[gate].append(bb,value,gate==0 || gate==1 ? ROUND_UP : ROUND_DOWN);
		}
		float parse(LineParser1 lp,int column,int skip,int gate){
			require(gate>=0 && gate<scales.length,"Portable gate scale index out of range");
			return scales[gate].parse(lp,column,skip);
		}
		@Override
		public String toString(){
			final StringBuilder sb=new StringBuilder(64);
			for(int i=0;i<scales.length;i++){
				if(i>0){sb.append('|');}
				scales[i].appendTo(sb);
			}
			return sb.toString();
		}
		private final GateScale[] scales;
	}

	private static final class GateScale{
		static GateScale constant(int bits){return new GateScale(true,bits,decodeHigh24(bits),0,0,0,0);}
		static GateScale linear(int baseBits_,int stepBits_){
			final float base=decodeHigh24(baseBits_),step=decodeHigh24(stepBits_);
			require(Float.isFinite(base) && Float.isFinite(step) && step>0,"Invalid portable 24-bit gate scale");
			return new GateScale(false,0,0,baseBits_,base,stepBits_,step);
		}
		private GateScale(boolean constant_,int constantBits_,float constantValue_,int baseBits_,float base_,
				int stepBits_,float step_){
			constant=constant_; constantBits=constantBits_; constantValue=constantValue_;
			baseBits=baseBits_; base=base_; stepBits=stepBits_; step=step_;
		}
		void append(ByteBuilder bb,float value,int direction){
			if(constant){validateDecoded(value,direction,constantValue); bb.append('.'); return;}
			long code;
			final double raw=(value-(double)base)/(double)step;
			if(direction==ROUND_DOWN){
				code=(long)Math.floor(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
				code=floorCode(code,value);
			}else if(direction==ROUND_UP){
				code=(long)Math.ceil(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
				code=ceilCode(code,value);
			}else{
				code=Math.round(raw);
				if(code<0){code=0;}else if(code>MAX_UNSIGNED24){code=MAX_UNSIGNED24;}
			}
			final float decoded=decodeFloat(code);
			validateDecoded(value,direction,decoded);
			bb.appendA48(code);
		}
		private static void validateDecoded(float value,int direction,float decoded){
			require(Float.isFinite(value) && Float.isFinite(decoded) &&
				(direction==ROUND_NEAREST || (direction==ROUND_DOWN ? decoded<=value : decoded>=value)),
				"Scaled 24-bit portable gate cannot move outward with its finite scale");
		}
		private long floorCode(long code,float value){
			if(decodeFloat(code)>value){
				long low=0,high=code;
				while(low<high){
					final long mid=(low+high)>>>1;
					if(decodeFloat(mid)<=value){low=mid+1;}else{high=mid;}
				}
				return low==0 ? 0 : low-1;
			}
			long low=code+1,high=MAX_UNSIGNED24+1;
			while(low<high){
				final long mid=(low+high)>>>1;
				if(decodeFloat(mid)<=value){low=mid+1;}else{high=mid;}
			}
			return low-1;
		}
		private long ceilCode(long code,float value){
			if(decodeFloat(code)<value){
				long low=code+1,high=MAX_UNSIGNED24+1;
				while(low<high){
					final long mid=(low+high)>>>1;
					if(decodeFloat(mid)<value){low=mid+1;}else{high=mid;}
				}
				return low>MAX_UNSIGNED24 ? MAX_UNSIGNED24 : low;
			}
			long low=0,high=code;
			while(low<high){
				final long mid=(low+high)>>>1;
				if(decodeFloat(mid)<value){low=mid+1;}else{high=mid;}
			}
			return low;
		}
		float parse(LineParser1 lp,int column,int skip){
			if(constant){
				lp.setBounds(column);final int start=lp.a()+skip;
				require(lp.b()-start==1 && lp.line()[start]=='.',"Constant portable gate fields must omit row payloads");
				return constantValue;
			}
			return (float)decode(FamilyHeuristicMetadata.a48(lp,column,skip,24));
		}
		void appendTo(StringBuilder sb){
			appendA48(sb,constant ? constantBits : baseBits);
			if(!constant){sb.append(',');appendA48(sb,stepBits);}
		}
		private double decode(long code){return (double)base+(double)code*(double)step;}
		private float decodeFloat(long code){return (float)decode(code);}
		private final boolean constant;
		private final int constantBits;
		private final float constantValue;
		private final int baseBits,stepBits;
		private final float base,step;
	}

	private static final class GateScaleAccumulator{
		static GateScaleAccumulator[] array(int length){
			final GateScaleAccumulator[] acc=new GateScaleAccumulator[length];
			for(int i=0;i<acc.length;i++){acc[i]=new GateScaleAccumulator();}
			return acc;
		}
		void add(float value){
			require(Float.isFinite(value),"Portable scaled gate must be finite");
			if(!seen){min=max=value; seen=true;}
			else{min=Math.min(min,value); max=Math.max(max,value);}
		}
		GateScale scale(int direction){
			require(seen,"Portable gates cannot be empty");
			if(min==max){return GateScale.constant(high24(min,direction));}
			final int baseBits=high24Floor(min);
			final float base=decodeHigh24(baseBits);
			int stepBits=high24Ceil((max-(double)base)/(double)MAX_UNSIGNED24);
			while((double)base+(double)MAX_UNSIGNED24*(double)decodeHigh24(stepBits)<max){
				stepBits=nextHigherHigh24(stepBits);
			}
			return GateScale.linear(baseBits,stepBits);
		}
		private boolean seen;
		private float min,max;
	}

	private static ByteBuilder appendHigh24(ByteBuilder bb,float value,int direction){
		return bb.appendA48(high24(value,direction));
	}
	private static float parseHigh24(LineParser1 lp,int column){
		lp.setBounds(column);
		return LineParser2.parseFloatA48High24(lp.line(),lp.a(),lp.b());
	}
	private static int high24(double value,int direction){
		return direction==ROUND_DOWN ? high24Floor(value) : direction==ROUND_UP ? high24Ceil(value) : high24Nearest(value);
	}
	private static int high24Floor(double value){
		require(Double.isFinite(value) && value>=-Float.MAX_VALUE && value<=Float.MAX_VALUE,
			"24-bit portable gate floor is outside finite float32 range");
		if(value==0){return 0;}
		float f=(float)value;
		if((double)f>value){f=Math.nextDown(f);}
		int bits=Float.floatToRawIntBits(f)>>>8;
		while(decodeHigh24(bits)>value){bits=nextLowerHigh24(bits);}
		while(Float.isFinite(decodeHigh24(nextHigherHigh24(bits))) && decodeHigh24(nextHigherHigh24(bits))<=value){
			bits=nextHigherHigh24(bits);
		}
		require(Float.isFinite(decodeHigh24(bits)),"24-bit portable gate floor cannot be represented by a finite outward value");
		return bits;
	}
	private static int high24Ceil(double value){
		require(Double.isFinite(value) && value>=-Float.MAX_VALUE && value<=Float.MAX_VALUE,
			"24-bit portable gate ceiling is outside finite float32 range");
		if(value==0){return 0;}
		float f=(float)value;
		if((double)f<value){f=Math.nextUp(f);}
		int bits=Float.floatToRawIntBits(f)>>>8;
		while(decodeHigh24(bits)<value){bits=nextHigherHigh24(bits);}
		while(Float.isFinite(decodeHigh24(nextLowerHigh24(bits))) && decodeHigh24(nextLowerHigh24(bits))>=value){
			bits=nextLowerHigh24(bits);
		}
		require(Float.isFinite(decodeHigh24(bits)),"24-bit portable gate ceiling cannot be represented by a finite outward value");
		return bits;
	}
	private static int high24Nearest(double value){
		int best=0; double delta=Double.POSITIVE_INFINITY;
		try{
			final int floor=high24Floor(value);
			best=floor; delta=Math.abs((double)decodeHigh24(floor)-value);
		}catch(IllegalArgumentException ignored){}
		try{
			final int ceil=high24Ceil(value);
			final double ceilDelta=Math.abs((double)decodeHigh24(ceil)-value);
			if(ceilDelta<delta){best=ceil; delta=ceilDelta;}
		}catch(IllegalArgumentException ignored){}
		require(delta<Double.POSITIVE_INFINITY,"24-bit portable gate nearest cannot be represented by a finite value");
		return best;
	}
	private static int nextHigherHigh24(final int bits){return (bits&0x800000)==0 ? bits+1 : bits-1;}
	private static int nextLowerHigh24(final int bits){return (bits&0x800000)==0 ? bits-1 : bits+1;}
	private static float decodeHigh24(final int bits){return Float.intBitsToFloat(bits<<8);}
	private static int parseHigh24(String text,int start,int end){
		require(end>start && end-start<=4,"A 24-bit A48 scale token needs one to four symbols");
		require(end-start==1 || text.charAt(start)!='0',"Noncanonical 24-bit A48 scale token");
		int bits=0;
		for(int i=start;i<end;i++){
			final int symbol=text.charAt(i)-48;
			require(symbol>=0 && symbol<=63,"Invalid 24-bit A48 scale symbol");
			bits=(bits<<6)|symbol;
		}
		require(bits<=MAX_UNSIGNED24 && Float.isFinite(decodeHigh24(bits)),"Invalid 24-bit A48 scale float");
		return bits;
	}
	private static void appendA48(StringBuilder sb,int value){
		require(value>=0 && value<=MAX_UNSIGNED24,"24-bit A48 scale value out of range");
		if(value==0){sb.append('0'); return;}
		final int highBit=31-Integer.numberOfLeadingZeros(value),symbols=highBit/6+1;
		for(int shift=(symbols-1)*6;shift>=0;shift-=6){sb.append((char)(48+((value>>shift)&0x3F)));}
	}

	/** Preserve even scoreStart, which the legacy loader validates but does not apply at assignment. */
	private static final class Gates{
		Gates(int count){require(count>0,"Portable gates require live families");words=new int[4][count];}
		float[] values(int role){
			assert(role>=0 && role<words.length) : "The terminal loader selects one of the four validated gate roles";
			final float[] result=new float[words[role].length];
			for(int i=0;i<result.length;i++){result[i]=Float.intBitsToFloat(words[role][i]);}return result;
		}
		void validate(int row,FamilyTailCascade.LoadedClassifier parent){
			final float fi=Float.intBitsToFloat(identityFloor),fs=Float.intBitsToFloat(scoreFloor);
			final float i=Float.intBitsToFloat(words[0][row]),s=Float.intBitsToFloat(words[1][row]),
				is=Float.intBitsToFloat(words[2][row]),ss=Float.intBitsToFloat(words[3][row]);
			require(Float.isFinite(fi) && fi>=0 && fi<=100 && Float.isFinite(fs) && fs>=0 &&
				Float.isFinite(i) && Float.isFinite(s) && Float.isFinite(is) && Float.isFinite(ss) &&
				is>=fi && is<=100 && ss>=fs && i>=is && s>=ss,"Portable buffered gates violate finite domains/floors/order");
			if(beta==1 || !parent.familyAlignmentEnabledAt(row)){
				require(is==fi && ss==fs,"Global-only or unavailable families must retain exact global starts");
			}
		}
		final int[][] words;int identityFloor,scoreFloor;double beta;
	}
	private static final String MAGIC="#family_portable_thresholds\t1";
	private static final String A48_RAW_MAGIC="#family_portable_thresholds\t2";
	private static final String A48_MAGIC="#family_portable_thresholds\t3\tscaled24";
	private static final String CONFIG_MAGIC="#family_portable_classifier\t1";
	private static final String REFERENCE_A48_FORMAT="family_reference_a48_v2";
	private static final String COLUMNS="roster_rank\tfamily_id\tview\tidentity_final\tscore_final\tidentity_start\tscore_start";
	private static final String RESEARCH_COLUMNS="roster_rank\tfamily_id\tidentity_bits\tscore_bits\tidentity_start_bits\tscore_start_bits";
	private static final String[] GATE_ROLES={"identity_final","score_final","identity_start","score_start"};
	private static final byte[][] GATE_PREFIXES={"identity_final:".getBytes(StandardCharsets.US_ASCII),
		"score_final:".getBytes(StandardCharsets.US_ASCII),"identity_start:".getBytes(StandardCharsets.US_ASCII),
		"score_start:".getBytes(StandardCharsets.US_ASCII)};
	private static final String[] PATHS={"familyreferences","ddlprofiles","scalarbounds","blacklist","lengthmedians","familyhydro",
		"matrixfile","familygc","familygcmap","familygcpolicy"};
	private static final int ROUND_DOWN=-1,ROUND_NEAREST=0,ROUND_UP=1;
	private static final long MAX_UNSIGNED24=0xFFFFFFL;
}
