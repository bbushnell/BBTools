package test.prot;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.zip.GZIPOutputStream;

import ml.CellNet;
import ml.CellNetParser;
import prot.MagQCAssemblyBatch;
import prot.MagQCAssemblyInput;
import prot.MagQCAssemblyReportTest;
import prot.MagQCErrorCalibrationTest;
import prot.MagQCNetBundle;
import prot.MagQCWholeGeneAssigner;

/** Small public input/configuration fixtures, without network or biological model access.
 * @author Yoimiya */
public final class MagQCAssemblyBatchTest {

	/** Checks deterministic inputs, relocatable resource names and guarded public options. */
	public static void main(String[] args) throws Exception{
		if(args.length!=0){throw new IllegalArgumentException("Input-contract fixture accepts no arguments");}
		MagQCErrorCalibrationTest.main(new String[0]);
		checkCallerMode();
		checkMultiQueryParsing();
		checkNoncellularServerLineage();
		checkSearchOptions();
		checkCascadeOptions();
		checkMissingAssets();
		checkSharedResourceLookup();
		MagQCAssemblyReportTest.main(new String[0]);
		check(!MagQCAssemblyBatch.lockedMode("worker") && MagQCAssemblyBatch.lockedMode("locked"), "D240 comparison modes");
		reject("compositemode=automatic"); reject("subnetmode=shared");
		check(!MagQCAssemblyBatch.parallelMode("serial") && MagQCAssemblyBatch.parallelMode("parallel"), "Explicit resource loading modes");
		reject("loadmode=automatic");
		final Path root=Files.createTempDirectory("prokcc-input-contract-");
		final Path first=root.resolve("a.fa"), second=root.resolve("b.fna"), config=root.resolve("release.config"),
			configGz=root.resolve("release.config.gz"), duplicateConfig=root.resolve("duplicate.config");
		try{
			Files.write(first, ">a\nACGT\n".getBytes(StandardCharsets.US_ASCII));
			Files.write(second, ">b\nACGT\n".getBytes(StandardCharsets.US_ASCII));
			Files.write(config, "bundle=resources/subnets.bbnets\ncomperrormultiplier=2.0\nloadmode=overlap\n".getBytes(StandardCharsets.US_ASCII));
			final ArrayList<MagQCAssemblyBatch.Job> ordered=MagQCAssemblyBatch.inputs(root.toString());
			check(ordered.size()==2 && ordered.get(0).path.equals(first.toString()) && ordered.get(1).path.equals(second.toString()),
				"Directory enumeration must retain only FASTA inputs in stable order");
			final ArrayList<MagQCAssemblyBatch.Job> explicit=MagQCAssemblyBatch.inputs(second+","+first);
			check(explicit.get(0).path.equals(second.toString()), "An explicit batch must preserve requested order");
			boolean rejected=false;
			try{MagQCAssemblyBatch.inputs(first+","+first);}catch(IllegalArgumentException e){rejected=true;}
			check(rejected, "A repeated assembly must not produce duplicate bin rows");
			final HashMap<String,String> parsed=MagQCAssemblyBatch.parseOptions(new String[]{"config="+config, "in="+first, "out=stdout"});
			check(parsed.get("bundle").equals(root.resolve("resources/subnets.bbnets").toString()), "Relocated release config lost its resource base");
			check(MagQCAssemblyBatch.parseOptions(new String[]{"config="+config, "loadmode=serial"}).get("loadmode").equals("serial")
				&& MagQCAssemblyBatch.parseOptions(new String[]{"loadmode=serial", "config="+config}).get("loadmode").equals("serial"),
				"Explicit public options must override release-config defaults on either side of config=");
			writeGzip(configGz, "loadmode=serial\n");
			check(MagQCAssemblyBatch.parseOptions(new String[]{"config="+configGz}).get("loadmode").equals("serial"),
				"Release-config parsing must retain native compressed-config support");
			Files.write(duplicateConfig, "loadmode=serial\nloadmode=overlap\n".getBytes(StandardCharsets.US_ASCII));
			rejected=false;
			try{MagQCAssemblyBatch.parseOptions(new String[]{"config="+duplicateConfig});}catch(IllegalArgumentException e){rejected=true;}
			check(rejected, "Duplicate release-config keys must not silently change inference behavior");
			rejected=false;
			try{MagQCAssemblyBatch.parseOptions(new String[]{"t=1", "config="+config, "threads=2"});}catch(IllegalArgumentException e){rejected=true;}
			check(rejected, "Explicit duplicate aliases must not silently cross config= position");
			checkContigPgmProvenance(first);
			check(parsed.get("in").equals(first.toString()), "Release config must not relocate user inputs");
			final HashMap<String,String> positional=MagQCAssemblyBatch.parseOptions(new String[]{"config="+config, first.toString()});
			check(!positional.containsKey("out") && parsed.get("out").equals("stdout"),
				"Omitted out disables data output; explicit out=stdout retains pipeable TSV output");
			final HashMap<String,String> named=MagQCAssemblyBatch.parseOptions(new String[]{"config="+config, "in="+first});
			check(positional.equals(named), "Bare input after the wrapper's config must equal explicit in=");
			check(new MagQCAssemblyBatch(new String[]{first.toString(),"familyassigner=exhaustive"}).inputCount()==1
				&& new MagQCAssemblyBatch(new String[]{"in="+first,"familyassigner=exhaustive"}).inputCount()==1,
				"A single input must not require out= in either public syntax");
			for(String[] duplicate:new String[][]{{first.toString(), second.toString()},
				{first.toString(), "in="+second}, {"in="+first, second.toString()}}){
				rejected=false;
				try{MagQCAssemblyBatch.parseOptions(duplicate);}catch(IllegalArgumentException e){rejected=true;}
				check(rejected, "A positional argument must not silently replace or append another input");
			}
			reject(root.resolve("missing.fa").toString());
			check(MagQCAssemblyBatch.parseOptions(new String[]{"swapln=t"}).get("swapnl").equals("t")
				&& MagQCAssemblyBatch.parseOptions(new String[0]).get("swapnl").equals("f"),
				"The swapln alias and BBTools default must select the same N/L convention as stats.sh");
			rejected=false;
			try{MagQCAssemblyBatch.parseOptions(new String[]{"swapnl=t", "swapln=f"});}catch(IllegalArgumentException e){rejected=true;}
			check(rejected, "Conflicting N/L aliases must not silently override each other");
			check(parsed.get("compositemode").equals("locked") && parsed.get("subnetmode").equals("locked"), "Measured public defaults must share composite and subnet inference");
			check(parsed.get("policy").equals("BOUNDED_LOOKAHEAD") && parsed.get("lookahead").equals("4"), "Public release assignment defaults changed");
			check(parsed.get("errorfitset").equals("UNCALIBRATED") && parsed.get("contamerrormultiplier").equals("1.0"), "Error calibration was silently invented");
			check(MagQCAssemblyBatch.parseOptions(new String[]{"requiredness=req.tsv", "requirednesssha80=12345678901234567890",
				"sizemarkers=size.tsv", "sizemarkerssha80=abcdefabcdefabcdefab"}).get("sizemarkers").endsWith("size.tsv"),
				"V1.4 release feature resources were rejected");
			reject("requiredness=req.tsv");
			check(MagQCAssemblyBatch.multiplier(parsed.get("comperrormultiplier"))==2.0, "Explicit error factor lost");
			for(String invalid:new String[]{"0", "-1", "NaN", "Infinity"}){
				rejected=false;
				try{MagQCAssemblyBatch.multiplier(invalid);}catch(IllegalArgumentException e){rejected=true;}
				check(rejected, "Invalid error factor accepted: "+invalid);
			}
			reject("dummy=t"); reject("fasta=hidden.fa"); reject("unknown=value"); reject("taxphylum=a\tb");
			rejected=false;
			try{MagQCAssemblyBatch.parseOptions(new String[]{"t=1", "threads=2"});}catch(IllegalArgumentException e){rejected=true;}
			check(rejected, "Aliases must not hide duplicate worker settings");
			checkPartialStart(first, root.resolve("unused.tsv"));
			final Path occupied=root.resolve("existing.tsv");
			Files.write(occupied, "preserve".getBytes(StandardCharsets.US_ASCII));
			try{
				reject("outstream="+occupied);
				check(new String(Files.readAllBytes(occupied), StandardCharsets.US_ASCII).equals("preserve"),
					"Unsupported outstream must not truncate a file before public option validation");
				Files.write(config, ("outstream="+occupied+"\n").getBytes(StandardCharsets.US_ASCII));
				reject("config="+config);
				check(new String(Files.readAllBytes(occupied), StandardCharsets.US_ASCII).equals("preserve"),
					"Config-expanded outstream must be rejected without opening its destination");
				reject("metadatafile="+occupied);
				reject("proxyhost=unsupported");
				reject("bufferbf=f");
				rejected=false;
				try{new MagQCAssemblyBatch(new String[]{"in="+first, "out="+occupied, "ow=f", "familyassigner=exhaustive"});}catch(IllegalArgumentException e){rejected=true;}
				check(rejected && new String(Files.readAllBytes(occupied), StandardCharsets.US_ASCII).equals("preserve"),
					"ow=f must reject existing reports before resource loading and leave them untouched");
				new MagQCAssemblyBatch(new String[]{"in="+first, "out="+occupied, "familyassigner=exhaustive"});
				new MagQCAssemblyBatch(new String[]{"in="+first, "out=NuLl", "familyassigner=exhaustive"});
				check(new String(Files.readAllBytes(occupied), StandardCharsets.US_ASCII).equals("preserve"),
					"Default overwrite is allowed but output opens only after every bin succeeds");
				check(MagQCAssemblyBatch.parseOptions(new String[]{"overwrite=f"}).get("ow").equals("f"),
					"The standard overwrite alias must retain explicit false");
				rejected=false;
				try{new MagQCAssemblyBatch(new String[]{"in="+first, "out="+first, "familyassigner=exhaustive"});}catch(RuntimeException e){rejected=true;}
				check(rejected, "Standard duplicate-file checks must prevent overwriting the input assembly");
			}finally{Files.deleteIfExists(occupied);}
			System.out.println("MagQCAssemblyBatchTest PASS: input order, duplicate rejection, relocatable config, raw-error defaults and standard output handling");
		}finally{
			Files.deleteIfExists(first); Files.deleteIfExists(second); Files.deleteIfExists(configGz);
			Files.deleteIfExists(duplicateConfig); Files.deleteIfExists(config); Files.deleteIfExists(root);
		}
	}

	private static void writeGzip(Path path, String text)throws Exception{
		try(GZIPOutputStream out=new GZIPOutputStream(Files.newOutputStream(path))){
			out.write(text.getBytes(StandardCharsets.US_ASCII));
		}
	}

	/** Default cascade and explicit exhaustive selection preserve parsing and supplied inputs. */
	private static void checkCascadeOptions()throws Exception{
		final HashMap<String,String> defaults=MagQCAssemblyBatch.parseOptions(new String[0]);
		check(MagQCWholeGeneAssigner.CASCADE_MODE.equals(defaults.get(MagQCWholeGeneAssigner.MODE_KEY))
			&& MagQCWholeGeneAssigner.enabled(defaults),"Assembly and corpus parsing must select cascade by default");
		for(String mode:new String[]{"exhaustive","default"}){
			check(!MagQCWholeGeneAssigner.enabled(MagQCAssemblyBatch.parseOptions(new String[]{"familyassigner="+mode})),
				"Explicit exhaustive and its legacy alias must preserve the previous backend");
		}
		for(String[] selection:new String[][]{new String[0],new String[]{"familyassigner=cascade"}}){
			boolean rejected=false;
			try{new MagQCAssemblyBatch(selection);}
			catch(IllegalArgumentException expected){rejected=expected.getMessage().contains("Cascade assignment requires");}
			check(rejected,"Network-only options may parse without saved resources, but gene assignment must reject their absence");
		}
		reject("familyassigner=automatic");reject("familyresource=unused");
		final Path root=Files.createTempDirectory("prokcc-cascade-options-");
		final Path input=root.resolve("input.fa"),resource=root.resolve("resource"),policy=root.resolve("method.config");
		final Path payload=resource.resolve("families.tsv.gz"),config=root.resolve("release.config");
		final Path blacklist=root.resolve("blacklist.faa"),bounds=root.resolve("bounds.tsv");
		try{
			Files.createDirectory(resource);
			Files.write(input,">fixture\nACGT\n".getBytes(StandardCharsets.US_ASCII));
			Files.write(payload,"preserve payload".getBytes(StandardCharsets.US_ASCII));
			final String method="blacklist=blacklist.faa\nscalarbounds=bounds.tsv\n";
			Files.write(policy,method.getBytes(StandardCharsets.US_ASCII));
			Files.write(blacklist,"preserve blacklist".getBytes(StandardCharsets.US_ASCII));
			Files.write(bounds,"preserve bounds".getBytes(StandardCharsets.US_ASCII));
			Files.write(config,("familyresource=resource\nfamilyassignmentconfig=method.config\n"+
				"familyresourcesha80=01234567890123456789\nexpandedmodels=expanded\n"+
				"expandedmodelsha80=01234567890123456789\nexpandedidentitysha80=01234567890123456789\n").getBytes(StandardCharsets.US_ASCII));
			final HashMap<String,String> configured=MagQCAssemblyBatch.parseOptions(new String[]{"config="+config});
			check(MagQCWholeGeneAssigner.enabled(configured) && configured.get("familyresource").equals(resource.toString())
				&& configured.get("familyassignmentconfig").equals(policy.toString()),
				"Cascade package and method paths must relocate with the release configuration");
			for(String mode:new String[]{"cascade","exhaustive"}){
				for(String flag:new String[]{"out","summary"}){
					for(Path destination:new Path[]{payload,policy,blacklist,bounds}){
						boolean rejected=false;
						try{new MagQCAssemblyBatch(new String[]{"config="+config,"in="+input,flag+"="+destination,"familyassigner="+mode});}
						catch(IllegalArgumentException expected){rejected=expected.getMessage().contains("saved family input");}
						check(rejected,"Public reports must not overwrite the cascade package or its method settings");
					}
				}
			}
			check(new String(Files.readAllBytes(payload),StandardCharsets.US_ASCII).equals("preserve payload")
				&& new String(Files.readAllBytes(policy),StandardCharsets.US_ASCII).equals(method)
				&& new String(Files.readAllBytes(blacklist),StandardCharsets.US_ASCII).equals("preserve blacklist")
				&& new String(Files.readAllBytes(bounds),StandardCharsets.US_ASCII).equals("preserve bounds"),
				"Output rejection must happen before any configured input is changed");
		}finally{
			Files.deleteIfExists(config);Files.deleteIfExists(payload);Files.deleteIfExists(resource);
			Files.deleteIfExists(blacklist);Files.deleteIfExists(bounds);
			Files.deleteIfExists(policy);Files.deleteIfExists(input);Files.deleteIfExists(root);
		}
	}

	/** Public search defaults and the explicit legacy switch survive option parsing. */
	private static void checkSearchOptions(){
		final HashMap<String,String> normal=MagQCAssemblyBatch.parseOptions(new String[0]);
		final HashMap<String,String> legacy=MagQCAssemblyBatch.parseOptions(new String[]{"normalsearch=f"});
		check(MagQCAssemblyInput.normalSearch(normal) && !MagQCAssemblyInput.normalSearch(legacy),
			"Public taxonomy must default to normal search and retain an explicit legacy switch");
		boolean rejected=false;
		try{MagQCAssemblyBatch.parseOptions(new String[]{"normalsearch=t", "normalsearch=f"});}
		catch(IllegalArgumentException e){rejected=true;}
		check(rejected, "Duplicate search flags must not silently change inference behavior");
		reject("normalsearch=automatic"); reject("normalsearch=treu");
		final String row="#Query1\nmagqc_bin\t1\t10\t1\thit\t123\t1\t1\t1\t0\t0\t0\t0\t0\t0\t0\t0\tp__Bacillota\t0\t0\n";
		check(MagQCAssemblyInput.parseResponse(row, 10, 1, true).status.equals("unknown"),
			"Local whole-bin parsing must retain unknown when a display lineage lacks its domain");
	}

	/** Per-contig PGM routing knobs must be reported only when they affect caller selection. */
	private static void checkContigPgmProvenance(Path input) throws Exception{
		MagQCAssemblyBatch batch=new MagQCAssemblyBatch(new String[]{"in="+input, "profilesha80=fixture", "familyassigner=exhaustive"});
		structures.ByteBuilder header=new structures.ByteBuilder();
		batch.appendReportOptions(header);
		String text=header.toString();
		check(text.contains("#normalsearch\tt\n"), "Reports must identify the selected taxonomy search policy");
		check(!text.contains("pgmcontigmin") && !text.contains("pgmcontigbatchbp"),
			"Taxonomy/default report provenance must not gain contig-only PGM knobs");
		batch=new MagQCAssemblyBatch(new String[]{"in="+input, "profilesha80=fixture", "familyassigner=exhaustive", "pgmmode=contigtaxonomy",
			"pgmcontigmin=1234", "pgmcontigbatchbp=5678"});
		header=new structures.ByteBuilder();
		batch.appendReportOptions(header);
		text=header.toString();
		check(text.contains("#pgmmode\tcontigtaxonomy\n") && text.contains("#pgmcontigmin\t1234\n") &&
			text.contains("#pgmcontigbatchbp\t5678\n"), "Contig PGM knobs must be reported with their effective values");
	}

	/** Batched QuickClade responses must stay ordered and preserve bare-query no-hits. */
	private static void checkMultiQueryParsing(){
		final String response="#Query1\n"+quickCladeLine(111, "d__Bacteria;p__Bacillota")+
			"\n#Query2\n#Query3\n"+quickCladeLine(333, "d__Archaea;p__Thermoproteota")+
			"\n#Query4\n"+quickCladeLine(444, "p__Bacillota")+"\n";
		final MagQCAssemblyInput.Taxonomy[] tax=MagQCAssemblyInput.parseResponses(response,
			new long[]{111, 222, 333, 444}, new long[]{1, 1, 1, 1}, true);
		check(tax.length==4 && tax[0].phylum.equals("Bacillota") &&
			tax[1].status.equals("unknown") && tax[2].domain.equals("Archaea") &&
			tax[3].status.equals("unknown"),
			"Multi-query QuickClade parsing lost order, no-hit semantics, or lineage ranks");
		check(MagQCAssemblyInput.parseResponse("#Query1\n"+quickCladeLine(444, "p__Bacillota")+"\n",
			444, 1, true).phylum.equals("unknown"),
			"Local whole-bin QuickClade parsing must tolerate phylum-only display lineages");
		boolean rejected=false;
		try{MagQCAssemblyInput.parseResponses(response, new long[]{111, 222, 999, 444}, new long[]{1, 1, 1, 1}, true);}
		catch(IllegalArgumentException e){rejected=e.getMessage().contains("counts differ");}
		check(rejected, "Multi-query QuickClade parsing must verify echoed query counts");
	}

	/** The exact failing viral lineage must not invent cellular taxonomy or lose its match. */
	private static void checkNoncellularServerLineage(){
		final String name="Methanocaldococcus fervens tailed virus 1";
		final String lineage="k__Heunggongvirae;p__Uroviricota;c__Caudoviricetes;f__Fervensviridae;g__Deepoceanvirus;"+
			"s__Deepoceanvirus guaymasense;ss__Methanocaldococcus fervens tailed virus 1";
		// The lineage/name/taxid reproduce diagnostic28742422; the surrounding
		// numeric fields form a small valid machine-envelope fixture, not a server dump.
		final String response="#Query1\nmagqc_bin\t1\t10\t1\t"+name+
			"\t2759191\t1\t1\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0.9998\t0\t0\t0\t0\t0\t"+lineage+"\tgenus\t95.5\n";
		final MagQCAssemblyInput.Taxonomy tax=MagQCAssemblyInput.parseResponse(response, 10, 1, false);
		check(tax.status.equals("unknown") && tax.domain.equals("unknown") && tax.phylum.equals("unknown"),
			"A viral server hit lacks a cellular domain and must use all-zero taxonomy inputs");
		check(tax.name.equals(name) && tax.taxId==2759191 && tax.ani==0.9998,
			"Unknown feature taxonomy must retain the actual matched reference and ANI for reporting");
		final MagQCAssemblyInput.Taxonomy euk=MagQCAssemblyInput.parseResponse(
			"#Query1\n"+quickCladeLine(10, "d__Eukaryota;p__Ascomycota")+"\n", 10, 1, false);
		check(euk.status.equals("classified") && euk.domain.equals("Eukaryota") && euk.phylum.equals("Ascomycota"),
			"An explicit non-prokaryote domain must retain the existing other-domain/phylum feature behavior");
	}

	/** Minimal valid machine row with no optional metric columns before lineage. */
	private static String quickCladeLine(long bases, String lineage){
		final String[] fields=new String[20];
		java.util.Arrays.fill(fields, "0");
		fields[0]="magqc_bin"; fields[1]="1"; fields[2]=Long.toString(bases); fields[3]="1";
		fields[4]="hit"; fields[5]="123"; fields[6]="1"; fields[7]="1"; fields[8]="1";
		fields[17]=lineage;
		return String.join("\t", fields);
	}

	/** Missing optional downloads are reported together, without opening outputs or contacting services. */
	private static void checkMissingAssets() throws Exception{
		final Path root=Files.createTempDirectory("prokcc-missing-assets-");
		final HashMap<String,String> options=new HashMap<String,String>();
		options.put("net", root.resolve("magqc_composite_v1.4_shrunk_18bit.bbnet.gz").toString());
		options.put("bundle", root.resolve("magqc_subnets_v1.4_shrunk_18bit.bbnets.gz").toString());
		options.put("hbmbundle", root.resolve("magqc_hbm_v1.rare01.hbmt.gz").toString());
		options.put("sidecar", root.resolve("magqc_sidecar_v1.tsv.gz").toString());
		boolean rejected=false;
		try{MagQCAssemblyBatch.requireOptionalAssets(options);}
		catch(IllegalArgumentException e){
			final String message=e.getMessage();
			rejected=message.contains("magqc_composite_v1.4_shrunk_18bit.bbnet.gz") && message.contains("magqc_subnets_v1.4_shrunk_18bit.bbnets.gz")
				&& message.contains("magqc_hbm_v1.rare01.hbmt.gz") && message.contains("magqc_sidecar_v1.tsv.gz")
				&& message.contains("https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.5.tar")
				&& message.contains("Untar it in the BBTools resources/ directory to create resources/prokcc/")
				&& !message.contains("PROKCC_V1_TAG_PENDING");
		}
		check(rejected, "Missing assets must identify all four files and their download instructions");
		final String archive="https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.9.3.tar";
		final String v188Archive="https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.8.8.tar";
		final String previousArchive="https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.5.tar";
		rejected=false;
		try{prok.ProkCC.main(new String[]{"config="+root.resolve("missing.config")});}
		catch(IllegalArgumentException e){
			rejected=e.getMessage().contains(archive) && !e.getMessage().contains("Alternatively:")
				&& e.getMessage().contains("BBTools resources/ directory");
		}
		check(rejected, "Embedded ProkCC must report the SourceForge download and installation instructions before parsing a missing release config");
		check(archive.equals(shared.Resources.downloadURL("?prokcc/release.config"))
			&& archive.equals(shared.Resources.downloadURL("magqc_composite_v1.9.3_shrunk_13.878708pct_18bit.bbnet.gz"))
			&& archive.equals(shared.Resources.downloadURL("magqc_subnets_v1.9.3_corrected_rna_shrunk_99.600503pct_32bit.bbnets.gz"))
			&& archive.equals(shared.Resources.downloadURL("reject_2048_key14_20261206.bbnet")),
			"The default config and current models must resolve to the 1.9.3 manual archive");
		check(v188Archive.equals(shared.Resources.downloadURL("magqc_subnets_v1.8.8_32bit.bbnets"))
			&& v188Archive.equals(shared.Resources.downloadURL("magqc_composite_v1.8.8_shrunk_18bit.bbnet.gz"))
			&& v188Archive.equals(shared.Resources.downloadURL("magqc_hbm_v1.rare01.hbmt.gz"))
			&& v188Archive.equals(shared.Resources.downloadURL("magqc_sidecar_v1.tsv.gz")),
			"Explicit 1.8.8 model names must retain their matching manual archive");
		check(previousArchive.equals(shared.Resources.downloadURL("magqc_subnets_v1.4_shrunk_18bit.bbnets.gz"))
			&& previousArchive.equals(shared.Resources.downloadURL("magqc_composite_v1.5.graft")),
			"Explicit older model names must retain their matching 1.5 manual archive");
		check("https://sourceforge.net/projects/bbmap/files/Resources/".equals(shared.Resources.downloadURL("ssuSketchDDL.tsv.gz")),
			"Unrelated resources must retain their existing download location");
		final String legacy="https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.2.1.tar";
		for(String name:new String[]{"composite_v1.2.1_shrunk_0.8pct_18bit.bbnet.gz",
			"magqc_subnets_v1.2.1_shrunk_57.4pct_18bit.bbnets.gz"}){
			for(String prefix:new String[]{"", "?prokcc/", "/opt/BBTools/resources/prokcc/", "C:\\BBTools\\resources\\prokcc\\"}){
				check(legacy.equals(shared.Resources.downloadURL(prefix+name)),
					"Legacy resource must retain its matching archive: "+prefix+name);
			}
		}
		final java.io.ByteArrayOutputStream captured=new java.io.ByteArrayOutputStream();
		final java.io.PrintStream previous=System.err;
		try(java.io.PrintStream errors=new java.io.PrintStream(captured, true, "UTF-8")){
			System.setErr(errors);
			// '?' requests lookup; a literal path is intentionally returned unchecked by Data.findPath.
			check(shared.Resources.find("?"+root.resolve("composite_v1.2.1_shrunk_0.8pct_18bit.bbnet.gz").toString(), false)==null,
				"Missing legacy fixture must remain absent");
		}finally{System.setErr(previous);}
		final String instructions=captured.toString("UTF-8");
		check(instructions.contains(legacy) && instructions.contains("Untar it in the BBTools resources/ directory")
			&& !instructions.contains("Place it in BBTools/networks/"),
			"Missing legacy models require their matching archive extraction instructions");
		for(String path:options.values()){Files.write(java.nio.file.Paths.get(path), new byte[]{1});}
		MagQCAssemblyBatch.requireOptionalAssets(options);
		for(String path:options.values()){Files.delete(java.nio.file.Paths.get(path));}
		Files.delete(root);
	}

	/** Literal misses must give download guidance, and must not hide a later valid candidate. */
	private static void checkSharedResourceLookup() throws Exception{
		final Path root=Files.createTempDirectory("prokcc-resource-lookup-");
		final Path present=root.resolve("present.txt");
		final Path missing=root.resolve("magqc_composite_v1.4_shrunk_18bit.bbnet.gz");
		try{
			Files.write(present, new byte[]{1});
			check(shared.Resources.findOrThrow(present.toString()).equals(present.toString()),
				"An existing literal resource must retain its selected path");
			final ArrayList<String> candidates=new ArrayList<String>();
			candidates.add(missing.toString()); candidates.add(present.toString());
			check(present.toString().equals(shared.Resources.find(candidates, false)),
				"A missing literal must not prevent selection of a later existing resource");
			candidates.set(0, "https://invalid.example/not-a-readable-resource");
			check(present.toString().equals(shared.Resources.find(candidates, false)),
				"An unsupported input URI must not mask a later local resource");
			boolean rejected=false;
			try{shared.Resources.findOrThrow(missing.toString());}
			catch(shared.Resources.MissingResourceException expected){
				final String message=expected.getMessage();
				rejected=message.contains(missing.toString()) &&
					message.contains("https://sourceforge.net/projects/bbmap/files/Resources/prokcc_v1.5.tar") &&
					message.contains("Untar it in the BBTools resources/ directory");
			}
			check(rejected, "Library lookup must throw matching download instructions without exiting its JVM");
			rejected=false;
			try{prot.ProteinFamilyAssigner.load(root.resolve("missing-model-package"));}
			catch(shared.Resources.MissingResourceException expected){
				rejected=expected.getMessage().contains("missing-model-package") && expected.getMessage().contains("download");
			}
			check(rejected, "A missing expanded package must use shared download guidance before reading members");
			rejected=false;
			try{new prok.FamilyResourceResolver().bindRoot("5S", root.resolve("missing-rna-family").toString());}
			catch(IllegalArgumentException expected){
				rejected=expected.getMessage().contains("manifest") && expected.getMessage().contains("download") &&
					expected.getCause() instanceof shared.Resources.MissingResourceException;
			}
			check(rejected, "A missing RNA manifest must retain its role and shared download guidance");
			rejected=false;
			try{MagQCAssemblyBatch.parseOptions(new String[]{"config=jar:file:/missing.jar!/prokcc/release.config"});}
			catch(IllegalArgumentException expected){
				rejected=expected.getMessage().contains("filesystem directory") &&
					expected.getMessage().contains("Untar it in the BBTools resources/ directory");
			}
			check(rejected, "A JAR config must not turn its sibling resources into unrelated filesystem paths");
		}finally{Files.deleteIfExists(present); Files.deleteIfExists(root);}
	}

	/** Model loading must not change the mode used by a previously loaded legacy caller net. */
	private static void checkCallerMode() throws Exception{
		final String header="##bbnet\n#version 1\n#concise\n#coding decimal\n#seed 23\n#layers 2\n#blocksize 1\n#dims 3 1\n";
		final String dense=header+"#dense\nC4 LINEAR 0.25 0.5 0 -0.25\n";
		final String sparse=header+"#sparse\nI4 0 2\nC4 LINEAR 0.25 0.5 -0.25\n";
		final float[] input={2, 1, 4};
		for(boolean callerDense:new boolean[]{true, false}){
			final ArrayList<byte[]> lines=new ArrayList<byte[]>();
			for(String line:(callerDense ? dense : sparse).split("\n")){lines.add(line.getBytes(StandardCharsets.US_ASCII));}
			final CellNet caller=CellNetParser.loadFromLines(lines);
			caller.applyInput(input); final float expected=caller.feedForward();
			final MagQCNetBundle.InferenceModel model=MagQCNetBundle.parseInferenceModel(
				(callerDense ? sparse : dense).getBytes(StandardCharsets.US_ASCII), "opposite-mode fixture");
			check(caller.dense==callerDense, "Composite parsing changed the caller representation");
			final CellNet copy=caller.copy(false), worker=model.newWorker();
			copy.applyInput(input); worker.applyInput(input);
			check(copy.feedForward()==expected && worker.feedForward()==expected,
				"Legacy copy or instance-specific inference changed after an opposite-mode load");
			boolean rejected=false;
			try{
				MagQCNetBundle.parseInferenceModel((header+(callerDense ? "#sparse\nI99 0 2\n" : "#dense\n")+
					"C99 LINEAR 0.25 0.5 0 -0.25\n").getBytes(StandardCharsets.US_ASCII), "broken-mode fixture");
			}catch(java.io.IOException e){rejected=true;}
			check(rejected && caller.dense==callerDense && caller.applyInput(input).feedForward()==expected,
				"Failed master parsing changed the existing caller's representation or prediction");
		}
	}

	/** Injects failure on the second start while the first worker is still using its session. */
	private static void checkPartialStart(Path input, Path output) throws Exception{
		final MagQCAssemblyBatch batch=new MagQCAssemblyBatch(new String[]{"in="+input, "out="+output, "familyassigner=exhaustive"});
		final CountDownLatch entered=new CountDownLatch(1), release=new CountDownLatch(1);
		final AtomicBoolean finished=new AtomicBoolean();
		final Thread first=new Thread(){
			@Override public void run(){
				entered.countDown();
				try{release.await(); Thread.sleep(50); finished.set(true);}
				catch(InterruptedException e){throw new AssertionError(e);}
			}
		};
		final Thread second=new Thread(){
			@Override public synchronized void start(){
				try{entered.await();}catch(InterruptedException e){throw new AssertionError(e);}
				release.countDown();
				throw new OutOfMemoryError("Injected native-thread creation failure");
			}
		};
		final ArrayList<Thread> workers=new ArrayList<Thread>();
		workers.add(first); workers.add(second);
		boolean rejected=false;
		try{batch.startAndJoin(workers);}catch(RuntimeException e){rejected=e.getCause() instanceof OutOfMemoryError;}
		check(rejected && finished.get() && first.getState()==Thread.State.TERMINATED && second.getState()==Thread.State.NEW,
			"Partial thread startup must join every started worker before propagating failure");
	}

	/** Unknown/developer-only public arguments fail before resource or service access. */
	private static void reject(String arg){
		boolean rejected=false;
		try{MagQCAssemblyBatch.parseOptions(new String[]{arg});}catch(IllegalArgumentException e){rejected=true;}
		check(rejected, "Invalid public option accepted: "+arg);
	}

	/** Fixture checks remain active when testing caller rejection without JVM assertions. */
	private static void check(boolean condition, String message){if(!condition){throw new AssertionError(message);}}
}
