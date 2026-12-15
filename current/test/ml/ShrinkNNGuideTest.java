package test.ml;

import java.io.File;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Locale;

import ml.Cell;
import ml.CellNet;
import ml.CellNetParser;
import ml.Function;
import ml.FoldNetworkNodes;
import ml.ShrinkNN;
import ml.ShrinkNNGuide;
import ml.ShrinkNNPruner;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;

/** Independent guide gates, global ranking and actual node/recovery transition fixtures.
 * @author Ganyu
 */
public final class ShrinkNNGuideTest{
	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args,ShrinkNNGuideTest.class,false);
		try{
			final Parser parser=new Parser();
			parser.overwrite=false;
			String bbtools=null;
			for(final String arg:pp.args){
				final String[] pair=Parse.splitOnFirst(arg, '=');
				final String a=pair[0].toLowerCase(Locale.ROOT);
				final String b=pair.length>1 ? pair[1] : null;
				if(a.equals("bbtools")){bbtools=b;}
				else{require(parser.parse(arg, a, b), "Unknown fixture argument: "+arg);}
			}
			require(parser.out1!=null && bbtools!=null && parser.in1==null && parser.in2==null && parser.out2==null
				&& !parser.overwrite && !parser.append,"Use out=fresh_directory bbtools=runtime ow=f");
			final File root=new File(parser.out1);
			require(root.mkdir(),"Guide fixture root must be fresh");
			Shared.setThreads(1);
			gates();
			globalEdges();
			parameterizedExport(root);
			freePair(root,bbtools);
			unsupportedGuideInputs(root);
			failedNodeRecovery(root,bbtools);
			fixedNodeCount(root);
			failedEdgeBackoff(root,bbtools);
			experimentalRecoveryGate(root,bbtools);
			Files.write(new File(root,"small_steps.complete.txt").toPath(),Arrays.asList("SHRINK_FIXED_NODE_COUNT_EDGE_BACKOFF_AND_ALL_PROPOSALS_PASS"));
			Files.write(new File(root,"complete.txt").toPath(),Arrays.asList("SHRINK_GUIDE_GATES_GLOBAL_EDGES_FREE_PAIR_AND_FAILED_NODE_TRANSITION_PASS"));
		}finally{Shared.closeStream(pp.outstream);}
	}

	/** Serialization recreates parameterized functions; semantic identity is their full token. */
	private static void parameterizedExport(final File root) throws Exception{
		final CellNet original=network(new int[]{1,2,1});
		original.net[1][0].function=Function.parse("BSIG:0.02");
		original.net[1][1].function=Function.parse("BTANH:0.03");
		original.net[1][0].weights[0]=.125f;
		original.net[1][1].weights[0]=.25f;
		Arrays.fill(original.finalLayer[0].weights,.5f);
		original.makeWeightMatrices();
		final File output=new File(root,"parameterized.18bit.bbnet");
		ShrinkNNGuide.write18(original,output.toPath());
		final CellNet restored=CellNetParser.load(output.getPath(),false);
		require(original.net[1][0].function!=restored.net[1][0].function,"Fixture must reload a distinct parameterized function object");
		ShrinkNNPruner.checkSubset(restored,original,true);
		require(restored.weightBits()==18,"Guide export must use18-bit encoding");
		final ArrayList<String> rows=new ArrayList<String>();
		rows.add("#dims\t1\t1");
		for(final float x:new float[]{-1,0,1}){
			original.applyInput(new float[]{x}).feedForward();
			restored.applyInput(new float[]{x}).feedForward();
			require(original.getOutput(0)==restored.getOutput(0),"Exactly representable weights preserve parameterized-function predictions");
			rows.add(BigDecimal.valueOf(x).toPlainString()+"\t"+BigDecimal.valueOf((double)restored.getOutput(0)).toPlainString());
		}
		final File monitor=new File(root,"parameterized_monitor.tsv");
		Files.write(monitor.toPath(),rows);
		final File measurement=new File(root,"parameterized_measurement");
		FoldNetworkNodes.main(new String[]{"in="+output.getPath(),"valin="+monitor.getPath(),"out="+measurement.getPath(),
			"mode=measure","forceJavaParseDouble=t","ow=f"});
		require(read(new File(measurement,"summary.tsv")).contains("parent_mse_sum_outputs_per_row\t0.0\n"),
			"Native-only measurement must accept saved parameterized functions without requiring FP64 fold diagnostics");
		restored.net[1][0].function=Function.parse("BSIG:0.04");
		boolean rejected=false;
		try{ShrinkNNPruner.checkSubset(restored,original,true);}
		catch(IllegalArgumentException expected){rejected=expected.getMessage().contains("activation");}
		require(rejected,"A changed parameter with the same type must fail the guide mask/function check");
	}

	private static void gates(){
		require(ShrinkNNGuide.requested(new String[]{"guide=f","guide=t"})
			&& !ShrinkNNGuide.requested(new String[]{"guide=t","guide=f"}),"Last explicit guide setting must override a prior config value");
		require(ShrinkNNGuide.passes(new double[]{1.0035,2.007},new double[]{1,2},1.0035),"Both members exactly at their free bound pass");
		require(!ShrinkNNGuide.passes(new double[]{.5,2.011},new double[]{1,2},1.005),"A gain on one end cannot hide failure on the other");
		require(!ShrinkNNGuide.passes(new double[]{.9},new double[]{.8},1.005),"An improved accepted floor must replace the original loss floor");
		require(ShrinkNNGuide.passes(new double[]{0},new double[]{0},1.005)
			&& !ShrinkNNGuide.passes(new double[]{.00001},new double[]{0},1.005),"A zero floor permits only zero loss");
		require(ShrinkNNGuide.nextEdgeRate(.125,.03125)==.0625 && ShrinkNNGuide.nextEdgeRate(.0625,.03125)==.03125
			&& ShrinkNNGuide.nextEdgeRate(.03125,.03125)==0,"Backoff halves from one eighth through one thirty-second, then stops");
	}

	private static void globalEdges(){
		final CellNet parent=network(new int[]{8,8,8,2});
		for(int l=1; l<parent.layers; l++){
			for(int row=0; row<parent.dims[l]; row++){
				final Cell cell=parent.net[l][row];
				for(int col=0; col<cell.weights.length; col++){
					cell.weights[col]=l==1 ? 100+row+col : l==2 ? 1+row*8+col : 0;
				}
			}
		}
		parent.makeWeightMatrices();
		final ShrinkNNPruner.Result cut=ShrinkNNPruner.pruneHiddenMagnitude(parent,parent,.125,5,.005);
		require(cut.before==144 && cut.requested==18 && cut.removed==18,"Cut denominator includes all 144 edges, including protected outputs");
		int first=0, second=0, output=0;
		for(final Cell c:cut.network.net[1]){first+=c.weights.length;}
		for(final Cell c:cut.network.net[2]){second+=c.weights.length;}
		for(final Cell c:cut.network.net[3]){output+=c.weights.length;}
		require(first==64 && second==46 && output==16,"Raw global magnitude must cut only the smaller hidden-layer edges; zero output edges stay protected");
		CellNet current=cut.network;
		for(int i=0; i<30; i++){
			final ShrinkNNPruner.Result next=ShrinkNNPruner.pruneHiddenMagnitude(current,parent,.25,5,.005);
			for(int layer=1; layer<3; layer++){
				for(final Cell cell:next.network.net[layer]){require(cell.inputs.length>=5,"Incoming floors remain bound to the edge origin");}
			}
			if(next.removed==0){break;}
			current=next.network;
			require(i<29,"Degree floors must terminate this finite fixture");
		}
		current=parent;
		for(int i=0; i<30; i++){
			final ShrinkNNPruner.Result next=ShrinkNNPruner.pruneHiddenMagnitude(current,parent,.125,1,.75);
			for(int layer=1; layer<3; layer++){
				final int[] outgoing=new int[parent.dims[layer-1]];
				for(final Cell cell:next.network.net[layer]){
					require(cell.inputs.length>=6,"Fractional incoming floor must remain 75 percent of original degree eight");
					for(final int source:cell.inputs){outgoing[source]++;}
				}
				for(final int degree:outgoing){require(degree>=6,"Fractional outgoing floors must never reset to a later pruned parent");}
			}
			if(next.removed==0){break;}
			current=next.network;
			require(i<29,"Fractional-floor fixture must terminate");
		}
		boolean rejected=false;
		try{ShrinkNNPruner.pruneHiddenMagnitude(parent,parent,.26,5,.005);}
		catch(IllegalArgumentException expected){rejected=expected.getMessage().contains("25 percent");}
		require(rejected,"A guide cut above one quarter is rejected");
	}

	private static void freePair(final File root, final String bbtools) throws Exception{
		final File dir=new File(root,"free_pair");
		require(dir.mkdir(),"Fresh free-pair fixture directory");
		final CellNet parent=network(new int[]{1,3,1});
		for(final Cell cell:parent.net[1]){cell.function=Function.getFunction(Function.SIG);cell.setBias(20,true);}
		parent.finalLayer[0].function=Function.getFunction(Function.LINEAR);
		parent.finalLayer[0].setBias(1,true);
		parent.makeWeightMatrices();
		final String input=new File(dir,"parent.bbnet").getPath();
		ShrinkNN.writeNetwork(parent,input,true);
		final String train=new File(dir,"train.tsv").getPath();
		final String monitor=new File(dir,"monitor.tsv").getPath();
		Files.write(new File(train).toPath(),Arrays.asList("#dims\t1\t1\t0","0\t1","1\t1","2\t1"));
		Files.write(new File(monitor).toPath(),Arrays.asList("#dims\t1\t1\t0","0\t1","1\t1","2\t1"));
		final String config=config(dir);
		final String out=new File(dir,"selected.bbnet").getPath();
		final String out2=new File(dir,"selected2.bbnet").getPath();
		ShrinkNN.main(new String[]{"guide=f","guide=t","in="+input,"in2="+input,"out="+out,"out2="+out2,
			"train="+train,"train2="+train,"validate="+monitor,"validate2="+monitor,
			"trainerconfig="+config,"bbtools="+bbtools,"epochs=1","maxrounds=6"});
		for(final String path:new String[]{out,out2}){
			final CellNet selected=CellNetParser.load(path,false);
			require(Arrays.equals(selected.dims,new int[]{1,1,1}),"Free stuck fold retains one hidden node per member");
		}
		final File work=new File(out+".work");
		final String attempts=read(new File(work,"attempts.tsv"));
		require(!new File(work,"proposal_measurements.tsv").exists(),"Default guide must not enable optional all-proposal export");
		require(attempts.contains("\ttrue\tfree\t") && !attempts.contains("\ttrue\trecovery\t"),"Constant-node pair must be accepted without training");
		require(read(new File(work,"selection.tsv")).contains("stop\tdegree_floor_or_rounding"),"The free pair must stop at its degree floor");
		require(!new File(work,"attempt003/member0").exists() && !new File(work,"attempt003/member1").exists(),
			"A zero-edge cut must reuse the accepted paths and measured losses without another write or monitor pass");
		for(int i=0; i<2; i++){
			final CellNet reduced=CellNetParser.load(new File(work,"accepted001/member"+i+".18bit.bbnet").getPath(),false);
			require(reduced.weightBits()==18 && ShrinkNNPruner.countEdges(reduced)==2,"Actual18-bit exports preserve both surviving live zeros");
		}
	}

	/** Real serialized graphs for public-launcher input rejection checks. */
	private static void unsupportedGuideInputs(final File root){
		final File dir=new File(root, "free_pair");
		final CellNet noHidden=network(new int[]{1,1});
		ShrinkNN.writeNetwork(noHidden, new File(dir, "no_hidden.bbnet").getPath(), true);
		final CellNet unsupported=network(new int[]{1,2,1});
		unsupported.net[1][0].function=Function.getFunction(Function.RELU);
		ShrinkNN.writeNetwork(unsupported, new File(dir, "unsupported_activation.bbnet").getPath(), true);
		final CellNet partitioned=network(new int[]{1,2,1});
		partitioned.setTag("output_partition", "1");
		ShrinkNN.writeNetwork(partitioned, new File(dir, "partitioned.bbnet").getPath(), true);
		final CellNet blocked=network(new int[]{2,2,1}, 2);
		ShrinkNN.writeNetwork(blocked, new File(dir, "blocked.bbnet").getPath(), true);
	}

	/** Zero learning rate gives a completed, nonpassing recovery; then go to edges once. */
	private static void failedNodeRecovery(final File root, final String bbtools) throws Exception{
		final File dir=new File(root,"failed_node");
		require(dir.mkdir(),"Fresh failed-node fixture directory");
		final CellNet parent=network(new int[]{1,2,1});
		parent.net[1][0].function=Function.getFunction(Function.SIG);
		parent.net[1][0].weights[0]=1;
		parent.net[1][1].function=Function.getFunction(Function.TANH);
		parent.net[1][1].weights[0]=2;
		parent.finalLayer[0].function=Function.getFunction(Function.LINEAR);
		Arrays.fill(parent.finalLayer[0].weights,1);
		parent.makeWeightMatrices();
		final String input=new File(dir,"parent.bbnet").getPath();
		ShrinkNN.writeNetwork(parent,input,true);
		final ArrayList<String> rows=new ArrayList<String>();
		rows.add("#dims\t1\t1");
		for(final int x:new int[]{-1,0,1}){
			parent.applyInput(new float[]{x}).feedForward();
			rows.add(x+"\t"+BigDecimal.valueOf((double)parent.getOutput(0)).toPlainString());
		}
		final String train=new File(dir,"train.tsv").getPath();
		final String monitor=new File(dir,"monitor.tsv").getPath();
		Files.write(new File(train).toPath(),rows);
		Files.write(new File(monitor).toPath(),rows);
		final String out=new File(dir,"selected.bbnet").getPath();
		ShrinkNN.main(new String[]{"guide=t","in="+input,"out="+out,"train="+train,"validate="+monitor,
			"trainerconfig="+config(dir),"bbtools="+bbtools,"epochs=1","maxrounds=6"});
		final CellNet selected=CellNetParser.load(out,false);
		require(Arrays.equals(selected.dims,parent.dims),"Rejected node recovery must not become the selected parent");
		final File work=new File(out+".work");
		final String attempts=read(new File(work,"attempts.tsv"));
		int varianceRows=0;
		for(final String line:attempts.split("\n")){if(line.contains("\tvariance\t")){varianceRows++;}}
		require(varianceRows==1 && attempts.contains("\tfalse\trecovery\t") && attempts.contains("\tedges\t"),"First failed node recovery must move directly to edges without a smaller node retry");
		require(read(new File(work,"selection.tsv")).contains("accepted_generations\t0"),"No failed proposal may enter accepted history");
		final String command=read(new File(work,"attempt002/member0/command.txt"));
		require(command.contains("seed=1\n") && command.contains("preservenative=t\n")
			&& command.contains("initialcandidate=t\n") && command.contains("lrfloorfraction=.01\n"),"Recovery command must retain fixed seed, native structure, zero-update selection and decay");
	}

	/** Exact counts apply across all hidden layers, not once per layer. */
	private static void fixedNodeCount(final File root) throws Exception{
		final File dir=new File(root,"fixed_node_count");
		require(dir.mkdir(),"Fresh exact-node fixture directory");
		final CellNet parent=network(new int[]{1,3,3,1});
		parent.finalLayer[0].setBias(1,true);
		parent.makeWeightMatrices();
		final File input=new File(dir,"parent.bbnet");
		ShrinkNN.writeNetwork(parent,input.getPath(),true);
		final File monitor=new File(dir,"monitor.tsv");
		Files.write(monitor.toPath(),Arrays.asList("#dims\t1\t1","-1\t1","0\t1","1\t1"));
		final File out=new File(dir,"fold");
		FoldNetworkNodes.main(new String[]{"in="+input,"valin="+monitor,"out="+out,"mode=variance","fraction=.01","nodes=2","ow=f"});
		final CellNet child=CellNetParser.load(new File(out,"proposal.bbnet").getPath(),false);
		require(Arrays.equals(child.dims,new int[]{1,1,3,1}),"Two globally selected hidden nodes override a one-node fractional request; layer/node ties remain deterministic");
	}

	/** Zero-loss origin plus zero learning rate forces every real cut to fail scientifically. */
	private static void failedEdgeBackoff(final File root,final String bbtools) throws Exception{
		final File dir=new File(root,"edge_backoff");
		require(dir.mkdir(),"Fresh paired backoff fixture directory");
		final CellNet parent=network(new int[]{8,8,1});
		for(final Cell cell:parent.net[1]){Arrays.fill(cell.weights,.125f);}
		Arrays.fill(parent.finalLayer[0].weights,1);
		parent.makeWeightMatrices();
		final File input=new File(dir,"parent.bbnet");
		ShrinkNN.writeNetwork(parent,input.getPath(),true);
		final ArrayList<String> rows=new ArrayList<String>();
		rows.add("#dims\t8\t1");
		for(final int x:new int[]{-1,0,1}){
			final StringBuilder row=new StringBuilder();
			for(int i=0; i<8; i++){row.append(x).append('\t');}
			row.append(8*x);
			rows.add(row.toString());
		}
		final File train=new File(dir,"train.tsv");
		final File monitor=new File(dir,"monitor.tsv");
		Files.write(train.toPath(),rows);
		Files.write(monitor.toPath(),rows);
		final File out=new File(dir,"selected.bbnet");
		final File out2=new File(dir,"selected2.bbnet");
		ShrinkNN.main(new String[]{"guide=t","in="+input,"in2="+input,"out="+out,"out2="+out2,
			"train="+train,"train2="+train,"validate="+monitor,"validate2="+monitor,"trainerconfig="+config(dir),
			"bbtools="+bbtools,"epochs=1","maxrounds=8","nodecount=2","edgebackoff=t","edgefloor=.03125",
			"proposalexports=t","minedges=1","minedgefraction=0"});
		final File work=new File(out+".work");
		final String selection=read(new File(work,"selection.tsv"));
		require(read(new File(work,"accepted000/origin_measurements.complete.txt")).equals("NATIVE_SHRINK_ORIGIN_MEASURED\n"),
			"The original pair has its own closed measurement receipt for caller control jobs");
		require(selection.contains("stop\tedge_recovery_failed") && selection.contains("accepted_generations\t0"),
			"The failed minimum edge cut must stop with the original pair selected");
		for(final File selected:new File[]{out,out2}){
			final CellNet restored=CellNetParser.load(selected.getPath(),false);
			require(Arrays.equals(restored.dims,parent.dims) && ShrinkNNPruner.countEdges(restored)==72,
				"Backoff retries must not advance or shrink the rejected parent");
		}
		int edges=0;
		int variance=0;
		for(final String line:read(new File(work,"attempts.tsv")).split("\n")){
			final String[] fields=line.split("\t",-1);
			if(fields.length<3 || fields[0].equals("attempt")){continue;}
			if(fields[1].equals("variance")){
				variance++;
				require(fields[3].equals("2"),"Every member's variance request removes two nodes total");
			}
			if(fields[1].equals("edges")){
				final int attempt=Integer.parseInt(fields[0]);
				final int expected=attempt==3 ? 9 : attempt==4 ? 4 : attempt==5 ? 2 : -1;
				require(fields[4].equals("72") && Integer.parseInt(fields[3])==expected && fields[10].equals("false"),
					"All three edge rates retry from the same72-edge origin without accepting a failure");
				edges++;
			}
		}
		require(variance==2 && edges==6,"One paired node attempt and three paired edge attempts, without a smaller-node retry");
		int exports=0;
		for(final String line:read(new File(work,"proposal_measurements.tsv")).split("\n")){
			final String[] fields=line.split("\t",-1);
			if(fields[0].equals("attempt")){continue;}
			require(fields.length==17 && fields[3].equals("false"),"Every unaccepted outcome remains explicitly unaccepted");
			require(fields[15].equals("1.0035") && fields[16].equals("1.005"),"Default free and recovery multipliers remain explicit in proposal receipts");
			final CellNet exported=CellNetParser.load(fields[13],false);
			require(exported.weightBits()==18 && new File(fields[13]).length()==Long.parseLong(fields[12]),
				"Each rejected/no-removal member retains an actual measured18-bit export");
			if(fields[1].equals("edges")){
				final int attempt=Integer.parseInt(fields[0]);
				require(fields[7].equals(attempt==3 ? "0.125" : attempt==4 ? "0.0625" : "0.03125"),"Actual attempted edge rate is preserved");
			}
			exports++;
		}
		require(exports==10,"Both members of all five completed outcomes must be externally measurable");
		for(int attempt=1; attempt<=5; attempt++){
			final File receipt=new File(work,String.format(Locale.ROOT,"attempt%03d/proposal_measurements.complete.txt",attempt));
			require(read(receipt).equals("NATIVE_SHRINK_PROPOSAL_MEASURED\n"),"Caller readiness is a closed per-attempt receipt");
		}
	}

	/** The same child misses the guide gate but passes an explicitly relaxed experimental gate. */
	private static void experimentalRecoveryGate(final File root,final String bbtools) throws Exception{
		final File dir=new File(root,"experimental_gate");
		require(dir.mkdir(),"Fresh experimental-gate fixture directory");
		final CellNet parent=network(new int[]{8,8,1});
		for(final Cell cell:parent.net[1]){Arrays.fill(cell.weights,.01f);}
		Arrays.fill(parent.finalLayer[0].weights,1);
		parent.makeWeightMatrices();
		final File input=new File(dir,"parent.bbnet");
		ShrinkNN.writeNetwork(parent,input.getPath(),true);
		final ArrayList<String> rows=new ArrayList<String>();
		rows.add("#dims\t8\t1");
		for(final int x:new int[]{-1,0,1}){
			final StringBuilder row=new StringBuilder();
			for(int i=0; i<8; i++){row.append(x).append('\t');}
			row.append(x<0 ? "0.36" : x==0 ? "1" : "1.64");
			rows.add(row.toString());
		}
		final File train=new File(dir,"train.tsv");
		final File monitor=new File(dir,"monitor.tsv");
		Files.write(train.toPath(),rows);
		Files.write(monitor.toPath(),rows);
		final String config=config(dir);
		for(final String gate:new String[]{"1.005","1.025"}){
			final File selected=new File(dir,"selected_"+gate+".bbnet");
			ShrinkNN.main(new String[]{"guide=t","in="+input,"out="+selected,"train="+train,"validate="+monitor,
				"trainerconfig="+config,"bbtools="+bbtools,"epochs=1","maxrounds=2","nodecount=2","proposalexports=t","recoverygate="+gate});
			final CellNet result=CellNetParser.load(selected.getPath(),false);
			require(result.dims[1]==(gate.equals("1.005") ? 8 : 6),"Only the explicit experimental multiplier admits the same two-node fold");
			final File work=new File(selected.getPath()+".work");
			require(read(new File(work,"accepted000/origin_measurements.tsv")).split("\n").length==2,
				"The ready origin has its own complete header and member row while the chain table may still be open");
			require(!new File(work,"attempt001/member0/proposal_monitor18").exists(),
				"A no-removal proposal reuses its unchanged parent's measured export");
			if(gate.equals("1.025")){
				require(Arrays.equals(Files.readAllBytes(new File(work,"attempt002/member0/proposal.18bit.bbnet").toPath()),
					Files.readAllBytes(new File(work,"accepted001/member0.18bit.bbnet").toPath())),
					"Acceptance preserves the exact already measured proposal export");
				require(!new File(work,"accepted001/monitor18_0").exists(),"Acceptance must not repeat a completed proposal measurement");
			}
			final String summary=read(new File(work,"selection.tsv"));
			require(summary.contains("recovery_multiplier\t"+gate+"\n") && summary.contains("stop\tround_limit"),
				"The deliberately bounded fixture retains its actual gate and unfinished stopping state");
			for(final String line:read(new File(work,"attempts.tsv")).split("\n")){
				if(!line.contains("\tvariance\t")){continue;}
				final String[] fields=line.split("\t",-1);
				final double ratio=Double.parseDouble(fields[9])/Double.parseDouble(fields[6]);
				require(ratio>1.005 && ratio<1.025,"Independent fixture geometry places the child's loss strictly between the two gates");
			}
		}
	}

	private static String config(final File dir) throws Exception{
		final File file=new File(dir,"recovery.config");
		Files.write(file.toPath(),Arrays.asList("lr=0","wd=0","batch=3","simd=f"));
		return file.getPath();
	}
	private static CellNet network(final int[] dims){
		return network(dims, 1);
	}
	private static CellNet network(final int[] dims, final int edgeBlockSize){
		final CellNet result=new CellNet(dims, 1, 1, 0, edgeBlockSize, new ArrayList<String>(), true);
		result.setZeroAbsent(false);
		for(int layer=1; layer<result.layers; layer++){
			for(final Cell cell:result.net[layer]){
				cell.function=Function.getFunction(Function.LINEAR);
				cell.weights=new float[dims[layer-1]];
				cell.deltas=new float[cell.weights.length];
				cell.setBias(0,true);
			}
		}
		return result;
	}
	private static String read(final File path) throws Exception{return new String(Files.readAllBytes(path.toPath()),StandardCharsets.UTF_8);}
	private static void require(final boolean value, final String message){if(!value){throw new IllegalStateException(message);}}
}
