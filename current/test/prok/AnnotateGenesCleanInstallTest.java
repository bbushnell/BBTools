package test.prok;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;

import prot.ProteinFamilyPacks;
import shared.Resources;

/**
 * Runs the installed AnnotateGenes launcher against the published CallGenes and
 * B249 resources. Supply disposable loose-class and JAR installations with the
 * three CallGenes assets already installed, the trusted published B249 archive,
 * and a new output directory. The test adds B249 to both installations.
 * @author Yaoyao */
public final class AnnotateGenesCleanInstallTest {

	public static void main(final String[] args) throws Exception{
		check(args.length==4, "Usage: AnnotateGenesCleanInstallTest loose-install jar-install "+ARCHIVE+" new-output-dir");
		final Path loose=Paths.get(args[0]).toRealPath();
		final Path jar=Paths.get(args[1]).toRealPath();
		final Path archive=Paths.get(args[2]).toRealPath();
		check(!loose.startsWith(jar) && !jar.startsWith(loose), "Use two separate installations");
		check(Files.isRegularFile(archive), "Missing trusted B249 archive: "+archive);
		final Path looseRoot=inspect(loose, false);
		final Path jarRoot=inspect(jar, true);
		final Path output=Paths.get(args[3]).toAbsolutePath().normalize();
		check(!output.startsWith(loose) && !output.startsWith(jar), "Use an output directory outside the installations");
		Files.createDirectory(output);
		final Path fasta=output.resolve("fixture.fna");
		final Path gff=output.resolve("fixture.gff");
		final String noHit="ATG"+String.join("", Collections.nCopies(49, "GCT"))+"TAA";
		final String hit=encodeConsensus();
		final List<String> input=Arrays.asList("##gff-version 3", cds("synthetic", noHit.length()),
			cds("ribosomal_control", hit.length()));
		writeText(fasta, ">synthetic\n"+noHit+"\n>ribosomal_control\n"+hit+"\n");
		Files.write(gff, input);

		checkTypedMissing(looseRoot);
		checkTypedMissing(jarRoot);
		final Path looseMissing=launch(loose, output.resolve("loose-v3-only"), fasta, gff, false);
		final Path jarMissing=launch(jar, output.resolve("jar-v3-only"), fasta, gff, false);
		check(Files.notExists(looseMissing) && Files.notExists(jarMissing), "Missing reference wrote GFF");

		install(looseRoot, archive, output.resolve("loose-install-b249"));
		install(jarRoot, archive, output.resolve("jar-install-b249"));
		final Path looseGff=launch(loose, output.resolve("loose-v3-plus-b249"), fasta, gff, true);
		final Path jarGff=launch(jar, output.resolve("jar-v3-plus-b249"), fasta, gff, true);
		verifyGff(looseGff, input);
		verifyGff(jarGff, input);
		check(Arrays.equals(Files.readAllBytes(looseGff), Files.readAllBytes(jarGff)), "Loose-class and JAR GFF differ");
		System.out.println("PASS AnnotateGenes clean-install regression "+output);
	}

	private static Path inspect(final Path install, final boolean jar){
		check(Files.isExecutable(install.resolve("annotategenes.sh")), "Missing launcher in "+install);
		final Path packaged=install.resolve("bbtools.jar");
		final Path looseMain=install.resolve("current/prok/AnnotateGenes.class");
		check(jar ? Files.isRegularFile(packaged) && Files.notExists(looseMain)
			: Files.notExists(packaged) && Files.isRegularFile(looseMain), "Incorrect runtime layout at "+install);
		final Path root=install.resolve("resources/bbgap");
		for(String role : Arrays.asList("small", "tails", "heads")){
			check(Files.isDirectory(root.resolve(role)), "Missing CallGenes "+role+" at "+root);
		}
		for(String hbm : Arrays.asList("models", "labels", "packs")){
			check(Files.notExists(root.resolve(hbm), LinkOption.NOFOLLOW_LINKS), "Existing HBM resource at "+root.resolve(hbm));
		}
		return root;
	}

	private static void checkTypedMissing(final Path root) throws Exception{
		try{
			ProteinFamilyPacks.discover(root, false, true);
		}catch(Resources.MissingResourceException e){
			verifyGuidance(e.getMessage(), root);
			return;
		}
		throw new AssertionError("Expected typed missing HBM at "+root);
	}

	private static void verifyGuidance(final String message, final Path root){
		check(message.contains("Required AnnotateGenes HBM reference pack not found:") &&
			message.contains(root.toString()) && message.contains(URL) &&
			message.contains("BBTools/resources/") && message.contains("tar -"),
			"Incorrect missing HBM guidance for "+root+"\n"+message);
	}

	private static Path launch(final Path install, final Path logs, final Path fasta, final Path gff,
			final boolean installed) throws Exception{
		final Path out=logs.resolve("annotated.gff");
		final List<String> command=Arrays.asList(install.resolve("annotategenes.sh").toString(),
			fasta.toString(), gff.toString(), "out="+out, "t=1", "-Xmx4g");
		final int exit=run(command, install, logs);
		if(installed){
			check(exit==0 && Files.isRegularFile(out), "Launcher failed at "+logs+" with exit "+exit);
		}else{
			check(exit!=0, "Launcher accepted a missing B249 reference at "+logs);
			final String stderr=new String(Files.readAllBytes(logs.resolve("stderr.log")), StandardCharsets.UTF_8);
			verifyGuidance(stderr, install.resolve("resources/bbgap"));
		}
		return out;
	}

	private static void install(final Path root, final Path archive, final Path logs) throws Exception{
		final List<String> command=Arrays.asList("tar", "--keep-old-files", "-xzf",
			archive.toString(), "-C", root.getParent().toString());
		check(run(command, root, logs)==0, "Could not install the B249 archive. See "+logs);
		check(Files.isRegularFile(root.resolve("models/artifacts.tsv")) &&
			Files.isRegularFile(root.resolve("labels/family_labels.tsv.gz")), "Incomplete B249 install at "+root);
	}

	private static int run(final List<String> command, final Path cwd, final Path logs) throws Exception{
		Files.createDirectory(logs);
		Files.write(logs.resolve("argv.txt"), command);
		writeText(logs.resolve("cwd.txt"), cwd+"\n");
		final ProcessBuilder builder=new ProcessBuilder(command).directory(cwd.toFile())
			.redirectOutput(logs.resolve("stdout.log").toFile()).redirectError(logs.resolve("stderr.log").toFile());
		final Process process=builder.start();
		if(!process.waitFor(3, TimeUnit.MINUTES)){
			process.destroyForcibly();
			process.waitFor();
			throw new AssertionError("Timed out at "+logs);
		}
		final int status=process.exitValue();
		writeText(logs.resolve("exit.txt"), status+"\n");
		return status;
	}

	private static void verifyGff(final Path output, final List<String> original) throws Exception{
		final List<String> lines=Files.readAllLines(output);
		check(lines.size()==original.size() && lines.get(0).equals(original.get(0)), "GFF shape changed at "+output);
		final Map<String,String> noHit=attributes(lines.get(1), original.get(1));
		final Map<String,String> hit=attributes(lines.get(2), original.get(2));
		check("no_hit".equals(noHit.get("bbgap_status")) && !noHit.containsKey("bbgap_family_id"),
			"Expected a searched no_hit at "+output);
		check("assigned".equals(hit.get("bbgap_status")) && "24".equals(hit.get("bbgap_family_id")) &&
			REPRESENTATIVE.equals(hit.get("bbgap_rep_id")) && LABEL_VERSION.equals(hit.get("bbgap_label_version")) &&
			"50S%20ribosomal%20protein%20L7/L12".equals(hit.get("bbgap_product")), "Wrong family or label at "+output);
	}

	private static Map<String,String> attributes(final String line, final String original){
		check(line.startsWith(original+";"), "GFF input record changed: "+line);
		final Map<String,String> attributes=new HashMap<>();
		for(String field : line.substring(original.length()+1).split(";")){
			final int split=field.indexOf('=');
			check(split>0 && field.startsWith("bbgap_"), "Unrecognized attribute: "+field);
			check(attributes.put(field.substring(0, split), field.substring(split+1))==null, "Duplicate attribute: "+field);
		}
		return attributes;
	}

	private static String cds(final String name, final int length){
		return name+"\tfixture\tCDS\t1\t"+length+"\t.\t+\t0\tID="+name+"_cds";
	}

	private static void writeText(final Path path, final String text) throws Exception{
		Files.write(path, text.getBytes(StandardCharsets.UTF_8));
	}

	/** Encode the released family 24 housekeeping consensus with one codon per amino acid. */
	private static String encodeConsensus(){
		final String amino="ACDEFGHIKLMNPQRSTVWY";
		final String[] codons={"GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
			"ATG", "AAT", "CCT", "CAA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT"};
		final StringBuilder dna=new StringBuilder(3*(CONSENSUS.length()+1));
		for(int i=0; i<CONSENSUS.length(); i++){dna.append(codons[amino.indexOf(CONSENSUS.charAt(i))]);}
		return dna.append("TAA").toString();
	}

	private static void check(final boolean ok, final String reason){
		if(!ok){throw new AssertionError(reason);}
	}

	private static final String ARCHIVE="BBGAP_models_v1_20261016.tar.gz";
	private static final String URL="https://sourceforge.net/projects/bbmap/files/Resources/"+ARCHIVE+"/download";
	private static final String LABEL_VERSION="bbgap_labels_b249_families5531_608_824_7769_review_20261016";
	private static final String REPRESENTATIVE="NZ_FWXH01000037.1_tid_1121291_g5";
	private static final String CONSENSUS="MAKLTKEEILEALKELTVLELSELVKALEEKFGVSAAAPVAVAAGGAAGAAAA"
		+"EEKTEFDVILTSAGDKKINVIKVVREITGLGLKEAKDLVDGAPKPVKEGVSKEEAEKAKKKLEEAGAKVELK";
}
