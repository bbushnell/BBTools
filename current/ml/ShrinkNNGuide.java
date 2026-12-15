package ml;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Locale;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import structures.ByteBuilder;

/** Opt-in small-network nodes-then-edges shrinking, with optional paired gates.
 * Scientific acceptance uses fixed native monitor losses; exported 18-bit losses
 * and bytes are reported separately for downstream caller assessment.
 * @author Ganyu
 */
public final class ShrinkNNGuide{

	/** Last explicit guide flag wins; legacy CLI behavior remains the default. */
	public static boolean requested(final String[] args){
		boolean result=false;
		for(final String arg:args){
			final String[] pair=Parse.splitOnFirst(arg,'=');
			if(pair[0].equalsIgnoreCase("guide")){result=pair.length==1 || Parse.parseBoolean(pair[1]);}
		}
		return result;
	}

	public static void run(final String[] args, final PrintStream stream) throws Exception{
		require(requested(args),"Guide mode requires the final guide setting to be true");
		new ShrinkNNGuide(args,stream).run();
	}

	private ShrinkNNGuide(final String[] args, final PrintStream stream) throws IOException{
		log=stream;
		final Parser parser=new Parser();
		parser.overwrite=false;
		for(final String arg:args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			final String a=pair[0].toLowerCase(Locale.ROOT);
			final String b=pair.length>1 ? pair[1] : null;
			if(a.equals("guide")){continue;}// Already resolved by the entry point.
			if(a.equals("train") || a.equals("data")){members[0].train=b;}
			else if(a.equals("validate") || a.equals("valin")){members[0].monitor=b;}
			else if(a.equals("trainerconfig")){members[0].config=b;}
			else if(a.equals("train2")){members[1].train=b;}
			else if(a.equals("validate2") || a.equals("valin2")){members[1].monitor=b;}
			else if(a.equals("trainerconfig2")){members[1].config=b;}
			else if(a.equals("work")){work=b;}
			else if(a.equals("bbtools")){bbtools=b;}
			else if(a.equals("epochs")){epochs=Parse.parseIntKMG(b);}
			else if(a.equals("rounds") || a.equals("maxrounds")){maxRounds=Parse.parseIntKMG(b);}
			else if(a.equals("seed")){seed=Long.parseLong(b);}
			else if(a.equals("threads") || a.equals("t")){threads=Parse.parseIntKMG(b);}
			else if(a.equals("trainerheap")){heap=b;}
			else if(a.equals("rate")){rate=Double.parseDouble(b);}
			else if(a.equals("nodefraction")){nodeFraction=Double.parseDouble(b);}
			else if(a.equals("nodecount")){nodeCount=Parse.parseIntKMG(b);}
			else if(a.equals("edgebackoff")){edgeBackoff=Parse.parseBoolean(b);}
			else if(a.equals("edgefloor")){edgeFloor=Double.parseDouble(b);}
			else if(a.equals("proposalexports")){proposalExports=Parse.parseBoolean(b);}
			else if(a.equals("recoverygate")){recoveryGate=Double.parseDouble(b);}
			else if(a.equals("minedges")){minEdges=Parse.parseIntKMG(b);}
			else if(a.equals("minedgefraction")){minFraction=Double.parseDouble(b);}
			else if(a.equals("trainertype")){require("regressiontrainer".equals(b),"Guide recovery currently uses RegressionTrainer MSE for either source-network type");}
			else if(a.equals("metric")){require("mse".equals(b),"Guide acceptance requires native MSE");}
			else if(a.equals("in") || a.equals("in2") || a.equals("out") || a.equals("out2")
					|| a.equals("ow") || a.equals("overwrite")){
				parser.parse(arg, a, b);
			}else{throw new IllegalArgumentException("Unknown guide option: "+arg);}
		}
		require(!parser.overwrite, "ShrinkNN guide requires fresh output paths (ow=f)");
		members[0].source=parser.in1;
		members[0].output=parser.out1;
		members[1].source=parser.in2;
		members[1].output=parser.out2;
		require(epochs>0 && maxRounds>0 && threads>0 && seed>=0,"Positive recovery budget and nonnegative fixed seed required");
		require(Double.isFinite(rate) && rate>0 && rate<=.25,"Guide edge rate must be in (0,0.25]");
		require(Double.isFinite(nodeFraction) && nodeFraction>0 && nodeFraction<1,"Node fraction must be in (0,1)");
		require(nodeCount>=0,"nodecount must be nonnegative; zero retains fractional selection");
		require(Double.isFinite(recoveryGate) && recoveryGate>=FREE,"recoverygate must be finite and no stricter than the fixed free multiplier");
		require(Double.isFinite(edgeFloor) && edgeFloor>0 && edgeFloor<=.25 && (!edgeBackoff || edgeFloor<=rate),
			"edgefloor must be in (0,0.25] and no larger than the initial rate when backoff is enabled");
		require(minEdges>=1 && Double.isFinite(minFraction) && minFraction>=0 && minFraction<=1,"Invalid degree floor");
		require(heap.matches("[1-9][0-9]*[kKmMgG]?"),"trainerheap must be a JVM heap size");
		count=members[1].source==null ? 1 : 2;
		if(count==1){require(members[1].output==null && members[1].train==null && members[1].monitor==null && members[1].config==null,"Second-member arguments require in2");}
		else if(members[1].config==null){members[1].config=members[0].config;}
		for(int i=0; i<count; i++){
			final Member member=members[i];
			final String suffix=i==0 ? "" : "2";
			require(member.source!=null && member.output!=null && member.train!=null
				&& member.monitor!=null && member.config!=null,
				"Required guide paths: in"+suffix+"= out"+suffix+"= train"+suffix+"= validate"+suffix+"= trainerconfig=");
			member.source=inputPath(member.source);
			member.train=inputPath(member.train);
			member.monitor=inputPath(member.monitor);
			member.config=inputPath(member.config);
			member.output=path(member.output);
			require(!Files.exists(new File(member.output).toPath()),"Selected output must be fresh");
			require(!Files.isSameFile(new File(member.train).toPath(),new File(member.monitor).toPath()),"Training and monitoring inputs must be separate files");
		}
		bbtools=path(bbtools);
		require(new File(bbtools,"regressiontrainer.sh").isFile(),"Missing regression trainer launcher");
		work=path(work==null ? members[0].output+".work" : work);
		require(!new File(work).exists(),"Guide work directory must be fresh");
		for(int i=0; i<count; i++){
			require(!work.equals(members[i].output),"Output and work directory must differ");
			for(int j=0; j<i; j++){require(!members[i].output.equals(members[j].output),"Paired outputs must differ");}
		}
	}

	private void run() throws Exception{
		for(int i=0; i<count; i++){
			final Member member=members[i];
			member.parent=CellNetParser.load(member.source, false);
			validateGuideNetwork(member.parent, member.source);
		}
		final Path root=Files.createDirectory(new File(work).toPath());
		String phase="stuck";
		String stop="round_limit";
		int accepted=0;
		double edgeRate=rate;
		try(Text history=new Text(root.resolve("attempts.tsv")); Text exports=new Text(root.resolve("accepted.tsv"));
			Text measurements=proposalExports ? new Text(root.resolve("proposal_measurements.tsv")) : null){
			history.writer.println("attempt\tphase\tmember\tremoved\tparent_edges\tproposal_edges\tfloor_before\tfree_mse\trecovered_mse\tselected_mse\taccepted\tselection\tmodel");
			exports.writer.println(ACCEPTED_HEADER);
			if(measurements!=null){measurements.writer.println(PROPOSAL_HEADER);}
			final Path initial=Files.createDirectory(root.resolve("accepted000"));
			try(Text origin=proposalExports ? new Text(initial.resolve("origin_measurements.tsv")) : null){
				if(origin!=null){origin.writer.println(ACCEPTED_HEADER);}
				for(int i=0; i<count; i++){
					final Member member=members[i];
					member.path=initial.resolve("member"+i+".bbnet");
					ShrinkNN.writeNetwork(member.parent,member.path.toString(),member.parent.dense);
					member.floor=measure(member.path,member.monitor,initial.resolve("monitor"+i));
					member.loss=member.floor;
					final String row=writeAccepted(exports,initial,0,i,member,null);
					if(origin!=null){origin.writer.print(row);}
				}
			}
			if(proposalExports){
				try(Text complete=new Text(initial.resolve("origin_measurements.complete.txt"))){
					complete.writer.println("NATIVE_SHRINK_ORIGIN_MEASURED");
				}
			}
			for(int attempt=1; attempt<=maxRounds; attempt++){
				final Path dir=Files.createDirectory(root.resolve(String.format(Locale.ROOT,"attempt%03d",attempt)));
				final Proposal[] proposals=new Proposal[count];
				int changed=0;
				for(int i=0; i<count; i++){
					proposals[i]=propose(members[i],phase,dir.resolve("member"+i),edgeRate);
					changed+=proposals[i].removed;
				}
				if(changed==0){
					for(int i=0; i<count; i++){writeAttempt(history,attempt,phase,i,proposals[i],false,"no_removal");}
					if(measurements!=null){writeProposals(measurements,dir,attempt,phase,edgeRate,proposals,false,"no_removal");}
					if(phase.equals("edges")){
						stop="degree_floor_or_rounding";
						break;
					}
					if(phase.equals("stuck")){phase="variance";}
					else{
						phase="edges";
						freezeDegrees();
					}
					continue;
				}
				final double[] losses=new double[count];
				final double[] floors=new double[count];
				for(int i=0; i<count; i++){
					losses[i]=proposals[i].freeLoss;
					floors[i]=members[i].floor;
				}
				boolean pass=passes(losses,floors,FREE);
				String selection="free";
				if(!pass){
					selection="recovery";
					for(int i=0; i<count; i++){
						final Proposal proposal=proposals[i];
						if(proposal.removed>0){recover(members[i],proposal,dir.resolve("member"+i));}
						losses[i]=proposal.selectedLoss;
					}
					pass=passes(losses,floors,recoveryGate);
				}
				for(int i=0; i<count; i++){writeAttempt(history,attempt,phase,i,proposals[i],pass,selection);}
				if(measurements!=null){writeProposals(measurements,dir,attempt,phase,edgeRate,proposals,pass,selection);}
				if(!pass){
					log.println("Guide attempt "+attempt+": completed "+phase+" recovery did not pass every monitor gate");
					if(phase.equals("edges")){
						final double next=edgeBackoff ? nextEdgeRate(edgeRate,edgeFloor) : 0;
						if(next>0){
							log.println("Retrying edges from the unchanged accepted pair at fraction "+decimal(next));
							edgeRate=next;
							continue;
						}
						stop="edge_recovery_failed";
						break;
					}
					phase="edges";
					freezeDegrees();
					continue;
				}
				accepted++;
				final Path acceptedDir=Files.createDirectory(root.resolve(String.format(Locale.ROOT,"accepted%03d",accepted)));
				for(int i=0; i<count; i++){
					final Member member=members[i];
					member.parent=proposals[i].selected;
					member.loss=proposals[i].selectedLoss;
					member.floor=Math.min(member.floor,member.loss);
					member.path=acceptedDir.resolve("member"+i+".bbnet");
					Files.copy(proposals[i].selectedPath,member.path);
					writeAccepted(exports,acceptedDir,accepted,i,member,proposals[i].measured);
				}
				log.println("Guide attempt "+attempt+": accepted "+phase+" by "+selection+"; generation "+accepted);
				if(phase.equals("stuck")){phase="variance";}
			}
		}
		for(int i=0; i<count; i++){
			final Member member=members[i];
			if(ReadWrite.compressionType(member.output)==null){
				Files.copy(member.path, new File(member.output).toPath());
			}else{
				ShrinkNN.writeNetwork(member.parent, member.output, member.parent.dense);
			}
		}
		try(Text summary=new Text(root.resolve("selection.tsv"))){
			summary.writer.println("metric\tvalue");
			summary.writer.println("stop\t"+stop);
			summary.writer.println("accepted_generations\t"+accepted);
			summary.writer.println("selected_generation\t"+accepted);
			summary.writer.println("members\t"+count);
			if(nodeCount>0){summary.writer.println("node_count\t"+nodeCount);}
			if(edgeBackoff){summary.writer.println("last_edge_fraction\t"+decimal(edgeRate));}
			if(nodeCount>0 || edgeBackoff || proposalExports || recoveryGate!=RECOVERY){
				summary.writer.println("free_multiplier\t"+decimal(FREE));
				summary.writer.println("recovery_multiplier\t"+decimal(recoveryGate));
				summary.writer.println("gate_profile\t"+(recoveryGate==RECOVERY ? "GUIDE_DEFAULT" : "EXPLICIT_EXPERIMENTAL_OVERRIDE"));
			}
			summary.writer.println("caller_assessment\tPENDING_EXTERNAL_REPORTING_ONLY");
		}
		try(Text complete=new Text(root.resolve("complete.txt"))){complete.writer.println("NATIVE_SHRINK_CHAIN_COMPLETE_CALLER_ASSESSMENT_PENDING");}
	}

	/** The fold census and recovery require a verified, supported network before writing work. */
	private static void validateGuideNetwork(final CellNet net, final String path){
		try{
			ShrinkNNPruner.validate(net);
		}catch(IllegalArgumentException e){
			throw new IllegalArgumentException("Cannot shrink "+path+": "+e.getMessage(), e);
		}
		require(net.layers>=3, "Guide node folding requires at least one hidden layer: "+path);
		for(int layer=1; layer<net.layers; layer++){
			for(final Cell cell:net.net[layer]){
				final int type=cell.function.type();
				if(type!=Function.SIG && type!=Function.TANH && type!=Function.RSLOG && type!=Function.LINEAR){
					throw new IllegalArgumentException("Unsupported guide activation "+cell.function.name()
						+" in layer "+layer+" of "+path+". Folding supports sigmoid, tanh, rslog and linear.");
				}
			}
		}
	}

	/** Every member retains its own best accepted floor; an average cannot hide one failure. */
	public static boolean passes(final double[] losses, final double[] floors, final double multiplier){
		require(losses!=null && floors!=null && losses.length>0 && losses.length==floors.length
			&& Double.isFinite(multiplier) && multiplier>=1,"Gate requires matching nonempty axes and a finite multiplier");
		boolean pass=true;
		for(int i=0; i<losses.length; i++){
			require(Double.isFinite(losses[i]) && losses[i]>=0 && Double.isFinite(floors[i]) && floors[i]>=0,"Monitor losses and floors must be finite and nonnegative");
			pass&=losses[i]<=floors[i]*multiplier;
		}
		return pass;
	}

	/** A completed failed edge trial may halve its request, but never change the accepted parent. */
	public static double nextEdgeRate(final double current,final double floor){
		require(Double.isFinite(current) && current>0 && current<=.25 && Double.isFinite(floor)
			&& floor>0 && floor<=current,"A valid edge-backoff floor cannot exceed the current rate");
		return current<=floor ? 0 : Math.max(floor,current*.5);
	}

	private Proposal propose(final Member member, final String phase, final Path dir,final double edgeRate) throws Exception{
		final Proposal result=new Proposal();
		result.before=ShrinkNNPruner.countEdges(member.parent);
		if(phase.equals("edges")){
			assert(member.degreeOrigin!=null) : "The edge phase must freeze directional degree floors after node folding";
			final ShrinkNNPruner.Result cut=ShrinkNNPruner.pruneHiddenMagnitude(member.parent,member.degreeOrigin,edgeRate,minEdges,minFraction);
			result.removed=cut.removed;
			if(cut.removed==0){
				result.selected=member.parent;
				result.selectedPath=member.path;
				result.freeLoss=member.loss;
			}else{
				Files.createDirectory(dir);
				result.selected=cut.network;
				result.selectedPath=dir.resolve("proposal.bbnet");
				ShrinkNN.writeNetwork(cut.network,result.selectedPath.toString(),false);
				result.freeLoss=measure(result.selectedPath,member.monitor,dir.resolve("free_monitor"));
			}
		}else{
			Files.createDirectory(dir);
			final Path fold=dir.resolve("fold");
			final ArrayList<String> command=new ArrayList<String>();
			command.add("in="+member.path);
			command.add("valin="+member.monitor);
			command.add("out="+fold);
			command.add("mode="+phase);
			command.add("fraction="+decimal(nodeFraction));
			command.add("forceJavaParseDouble=t");
			command.add("ow=f");
			if(phase.equals("variance") && nodeCount>0){command.add("nodes="+nodeCount);}
			FoldNetworkNodes.main(command.toArray(new String[command.size()]));
			result.removed=(int)metric(fold.resolve("summary.tsv"),"removed_nodes");
			result.freeLoss=metric(fold.resolve("summary.tsv"),"child_mse_sum_outputs_per_row");
			result.selectedPath=fold.resolve("proposal.bbnet");
			result.selected=CellNetParser.load(result.selectedPath.toString(),false);
		}
		result.proposalEdges=ShrinkNNPruner.countEdges(result.selected);
		result.selectedLoss=result.freeLoss;
		return result;
	}

	private void recover(final Member member, final Proposal proposal, final Path dir) throws Exception{
		final Path recovered=dir.resolve("recovered.bbnet");
		final ArrayList<String> command=new ArrayList<String>();
		command.add("bash");
		command.add(new File(bbtools,"regressiontrainer.sh").getPath());
		command.add("config="+member.config);
		command.add("in="+member.train);
		command.add("valin="+member.monitor);
		command.add("netin="+proposal.selectedPath);
		command.add("out="+recovered);
		command.add("outmetrics="+dir.resolve("recovery.tsv"));
		command.add("epochs="+epochs);
		command.add("startepoch=1");
		command.add("seed="+seed);
		command.add("threads="+threads);
		command.add("preservenative=t");
		command.add("validatenative=t");
		command.add("initialcandidate=t");
		command.add("lrfloorfraction=.01");
		command.add("normalize=f");
		command.add("pad8=f");
		command.add("edgeblock=1");
		command.add("sort=f");
		command.add("vfraction=0");
		command.add("vsimd=f");
		command.add("forceJavaParseDouble=t");
		command.add("ow=f");
		command.add("-Xmx"+heap);
		command.add("-ea");
		try(Text argv=new Text(dir.resolve("command.txt"))){for(final String arg:command){argv.writer.println(arg);}}
		final long start=System.nanoTime();
		final Process process=new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(dir.resolve("trainer.log").toFile()).start();
		final int exit=process.waitFor();
		try(Text receipt=new Text(dir.resolve("trainer_exit.tsv"))){
			receipt.writer.println("exit\telapsed_seconds");
			receipt.writer.println(exit+"\t"+decimal((System.nanoTime()-start)/1000000000.0));
		}
		require(exit==0 && Files.isRegularFile(recovered),"Recovery execution failed; this is not a scientific gate failure: "+dir);
		final CellNet candidate=CellNetParser.load(recovered.toString(),false);
		ShrinkNNPruner.validate(candidate);
		// The proposal has already been compacted. Recovery itself never changes widths.
		ShrinkNNPruner.checkSubset(candidate,proposal.selected,true);
		proposal.selected=candidate;
		proposal.selectedPath=recovered;
		proposal.selectedLoss=measure(recovered,member.monitor,dir.resolve("recovered_monitor"));
		proposal.recovered=true;
	}

	private void freezeDegrees(){
		for(int i=0; i<count; i++){members[i].degreeOrigin=members[i].parent;}
	}

	private void writeAttempt(final Text table, final int attempt, final String phase, final int member,
			final Proposal proposal, final boolean accepted, final String selection){
		final ByteBuilder row=new ByteBuilder();
		row.append(attempt).tab().append(phase).tab().append(member).tab().append(proposal.removed).tab();
		row.append(proposal.before).tab().append(proposal.proposalEdges).tab().append(decimal(members[member].floor)).tab();
		row.append(decimal(proposal.freeLoss)).tab().append(proposal.recovered ? decimal(proposal.selectedLoss) : "NA").tab();
		row.append(decimal(proposal.selectedLoss)).tab().append(accepted).tab().append(selection).tab().append(proposal.selectedPath.toString()).nl();
		table.writer.print(row);
	}

	private String writeAccepted(final Text table, final Path dir, final int generation, final int index,
		final Member member,final Measured prior) throws Exception{
		final Path export=dir.resolve("member"+index+".18bit.bbnet");
		member.measured=prior==null ? measure18(member.parent,export,member.monitor,dir.resolve("monitor18_"+index)) : copyMeasured(prior,export);
		final Measured measured=member.measured;
		final ByteBuilder row=new ByteBuilder();
		row.append(generation).tab().append(index).tab().append(member.path.toString()).tab().append(decimal(member.loss)).tab();
		row.append(decimal(measured.loss)).tab().append(measured.edges).tab().append(measured.bytes).tab();
		row.append(export.toString()).append("\tPENDING_EXTERNAL_REPORTING_ONLY\n");
		table.writer.print(row);
		return row.toString();
	}

	private static Measured measure18(final CellNet model,final Path export,final String monitor,final Path report) throws Exception{
		write18(model,export);
		final CellNet rounded=CellNetParser.load(export.toString(),false);
		ShrinkNNPruner.checkSubset(rounded,model,true);
		require(rounded.weightBits()==18,"Stored-size and monitor measurements require actual 18-bit bytes");
		return new Measured(export,measure(export,monitor,report),ShrinkNNPruner.countEdges(rounded),Files.size(export));
	}

	private static Measured copyMeasured(final Measured prior,final Path export) throws IOException{
		require(prior!=null,"Only an already measured unchanged network can reuse its export");
		Files.copy(prior.export,export);
		require(Files.size(export)==prior.bytes,"A copied export must retain its measured byte count");
		return new Measured(export,prior.loss,prior.edges,prior.bytes);
	}

	/** Immutable per-attempt receipt permits caller assessment while later training continues. */
	private void writeProposals(final Text all,final Path dir,final int attempt,final String phase,final double edgeRate,
		final Proposal[] proposals,final boolean accepted,final String selection) throws Exception{
		assert(all!=null && proposals.length==count)
			: "The proposal measurements must contain a row for each member so both sides of the gate can be compared";
		try(Text table=new Text(dir.resolve("proposal_measurements.tsv"))){
			table.writer.println(PROPOSAL_HEADER);
			final ByteBuilder row=new ByteBuilder();
			for(int i=0; i<count; i++){
				final Proposal proposal=proposals[i];
				final Path memberDir=dir.resolve("member"+i);
				Files.createDirectories(memberDir);
				final Path exported=memberDir.resolve("proposal.18bit.bbnet");
				proposal.measured=proposal.removed==0 && !proposal.recovered ? copyMeasured(members[i].measured,exported)
					: measure18(proposal.selected,exported,members[i].monitor,memberDir.resolve("proposal_monitor18"));
				final Measured measured=proposal.measured;
				row.clear().append(attempt).tab().append(phase).tab().append(i).tab().append(accepted).tab().append(selection);
				row.tab().append(phase.equals("variance") && nodeCount>0 ? Integer.toString(nodeCount) : "NA");
				row.tab().append(phase.equals("variance") && nodeCount==0 ? decimal(nodeFraction) : "NA");
				row.tab().append(phase.equals("edges") ? decimal(edgeRate) : "NA");
				row.tab().append(proposal.selectedPath.toString()).tab().append(decimal(proposal.selectedLoss));
				row.tab().append(decimal(measured.loss)).tab().append(measured.edges).tab().append(measured.bytes);
				row.tab().append(exported.toString()).append("\tPENDING_EXTERNAL_REPORTING_ONLY");
				row.tab().append(decimal(FREE)).tab().append(decimal(recoveryGate)).nl();
				table.writer.print(row);
				all.writer.print(row);
			}
		}
		try(Text complete=new Text(dir.resolve("proposal_measurements.complete.txt"))){
			complete.writer.println("NATIVE_SHRINK_PROPOSAL_MEASURED");
		}
	}

	/** Explicit sparse output retains live zeros even when low-precision rounding creates more zeros. */
	public static void write18(final CellNet net, final Path output) throws IOException{
		final boolean dense=CellNet.OUT_DENSE;
		final boolean sparse=CellNet.OUT_SPARSE;
		final boolean a48=CellNet.codingA48Out;
		final int bits=net.weightBits();
		try{
			CellNet.OUT_DENSE=false;
			CellNet.OUT_SPARSE=true;
			CellNet.codingA48Out=true;
			net.setWeightBits(18);
			try(Text writer=new Text(output)){writer.writer.print(net.toBytes());}
		}finally{
			net.setWeightBits(bits);
			CellNet.OUT_DENSE=dense;
			CellNet.OUT_SPARSE=sparse;
			CellNet.codingA48Out=a48;
		}
	}

	private static double measure(final Path model, final String data, final Path output){
		FoldNetworkNodes.main(new String[]{"in="+model,"valin="+data,"out="+output,"mode=measure","forceJavaParseDouble=t","ow=f"});
		return metric(output.resolve("summary.tsv"),"parent_mse_sum_outputs_per_row");
	}

	private static double metric(final Path path, final String key){
		final ByteFile reader=ByteFile.makeByteFile(path.toString(),false);
		final LineParser1 parser=new LineParser1('\t');
		double result=0;
		boolean found=false;
		try{
			for(byte[] line=reader.nextLine(); line!=null; line=reader.nextLine()){
				parser.set(line);
				require(parser.terms()==2,"Malformed native metric row: "+path);
				if(parser.termEquals(key,0)){
					require(!found,"Duplicate native metric: "+key);
					result=Double.parseDouble(parser.parseString(1));
					found=true;
				}
			}
		}finally{require(!reader.close(),"Could not close native metric input: "+path);}
		require(found && Double.isFinite(result) && result>=0,"Missing or invalid native metric: "+key);
		return result;
	}

	private static String inputPath(final String value) throws IOException{
		final String result=path(value);
		require(new File(result).isFile(),"Missing input file: "+result);
		return result;
	}
	private static String path(final String value) throws IOException{
		require(value!=null && !value.trim().isEmpty() && value.indexOf('|')<0,"Required ordinary path is absent or contains a pipe alias");
		return new File(value.trim().replace('\\','/')).getCanonicalPath();
	}
	private static String decimal(final double value){
		require(Double.isFinite(value),"Cannot report a nonfinite measurement");
		return BigDecimal.valueOf(value).toPlainString();
	}
	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}
	private static final class Text implements AutoCloseable{
		Text(final Path path){
			writer=new ByteStreamWriter(FileFormat.testOutput(path.toString(),FileFormat.TXT,null,true,false,false,false));
			writer.start();
		}
		@Override public void close(){require(!writer.poisonAndWait(),"Could not complete guide report");}
		final ByteStreamWriter writer;
	}
	private static final class Member{
		String source, output, train, monitor, config;
		CellNet parent, degreeOrigin;
		Path path;
		double floor, loss;
		Measured measured;
	}
	private static final class Proposal{
		CellNet selected;
		Path selectedPath;
		double freeLoss, selectedLoss;
		int before, proposalEdges, removed;
		boolean recovered;
		Measured measured;
	}
	private static final class Measured{
		Measured(final Path export_,final double loss_,final int edges_,final long bytes_){
			export=export_;
			loss=loss_;
			edges=edges_;
			bytes=bytes_;
		}
		final Path export;
		final double loss;
		final int edges;
		final long bytes;
	}
	private final Member[] members={new Member(),new Member()};
	private final PrintStream log;
	private final int count;
	private String work, bbtools, heap="2g";
	private int epochs=800, maxRounds=100, threads=1, minEdges=5, nodeCount;
	private long seed=1;
	private double rate=.125, nodeFraction=.15, minFraction=.005, edgeFloor=.03125;
	private double recoveryGate=RECOVERY;
	private boolean edgeBackoff, proposalExports;
	private static final String ACCEPTED_HEADER="generation\tmember\taccepted_fp32\tmonitor_mse_fp32\tmonitor_mse_18bit\tlive_edges\tstored_bytes_18bit\texport_18bit\tcaller_assessment";
	private static final String PROPOSAL_HEADER="attempt\tphase\tmember\taccepted\tselection\trequested_node_count\trequested_node_fraction\trequested_edge_fraction\tsource_fp32\tmonitor_mse_fp32\tmonitor_mse_18bit\tlive_edges\tstored_bytes_18bit\texport_18bit\tcaller_assessment\tfree_multiplier\trecovery_multiplier";
	private static final double FREE=1.0035, RECOVERY=1.005;
}
