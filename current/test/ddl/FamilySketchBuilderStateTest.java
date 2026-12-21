package test.ddl;

import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.FutureTask;

import ddl.DDLFamilyProfiles;
import ddl.DDLKeyTieBreak;
import ddl.FamilySketchBuilder;
import ddl.ProteinKmerGeometry;
import ddl.ProteinPositionMode;
import prot.ProteinSequence;

/** Builder reuse and forked workers must keep each family's votes and consensus membership separate. */
public final class FamilySketchBuilderStateTest {
	private static final int WIDTH=128;
	private static final byte[] A="ACDEFGHIKLMNPQRSTVWY".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] B="YWVTSRQPNMLKIHGFEDCA".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] SHORT={'A'};

	public static void main(String[] args) throws Exception{
		String part=args.length==0 ? "all" : args[0];
		if(part.equals("all") || part.equals("identity")){
			ProteinKmerGeometry exact=ProteinKmerGeometry.exact(4), compact=exact.withKeyBits(14);
			FamilySketchBuilder builder=new FamilySketchBuilder(WIDTH,compact,0,ProteinPositionMode.PLAIN,4,2,null);
			check(builder.fork().matchesGeometry(WIDTH,compact,0,ProteinPositionMode.PLAIN,4,2,null),"fork lost its layout");
			check(!builder.matchesGeometry(WIDTH,exact,0,ProteinPositionMode.PLAIN,4,2,null),"different key widths reported compatible");
			check(!builder.matchesGeometry(WIDTH,ProteinKmerGeometry.forSketch(4,null,0,4).withKeyBits(14),0,
				ProteinPositionMode.PLAIN,4,2,null),"different border rules reported compatible");
		}
		for(int bits : new int[]{16,14}){
			for(DDLKeyTieBreak.Policy policy : new DDLKeyTieBreak.Policy[]{DDLKeyTieBreak.Policy.SMALLEST,
					DDLKeyTieBreak.Policy.CONSENSUS_DIVERSITY,DDLKeyTieBreak.Policy.CONSENSUS_LARGEST}){
				if(!part.equals("all") && !part.equals(bits+"-"+policy.label)){continue;}
				exercise(bits,policy);
			}
		}
		System.out.println("Builder state checks passed: "+part);
	}

	private static void exercise(int bits,DDLKeyTieBreak.Policy policy) throws Exception{
		ProteinKmerGeometry geometry=ProteinKmerGeometry.exact(4).withKeyBits(bits);
		DDLKeyTieBreak.PolicyContext context=new DDLKeyTieBreak.PolicyContext(policy,null,WIDTH,geometry,0,
			ProteinPositionMode.PLAIN,4,2,null,null);
		FamilySketchBuilder parent=new FamilySketchBuilder(WIDTH,geometry,0,ProteinPositionMode.PLAIN,4,2,null,
			policy==DDLKeyTieBreak.Policy.SMALLEST ? null : context);
		parent.addRaw(A);
		FamilySketchBuilder child=parent.fork();
		check(child.members()==0 && child.validWords()==0 && child.policyContext()==parent.policyContext(),"fork initialization");
		char[] pinned=new char[WIDTH];parent.writeProfile(pinned,"first",encoded(A));char[] saved=pinned.clone();
		parent.reset();check(parent.members()==0 && parent.validWords()==0,"reset counters");
		FutureTask<Void> worker=new FutureTask<>(()->{verifyFamily(child,geometry,policy,B,A);return null;});
		Thread thread=new Thread(worker);thread.start();
		try{verifyFamily(parent,geometry,policy,A,B);}
		finally{thread.join();}
		try{worker.get();}catch(ExecutionException e){throw new AssertionError("fork failed",e.getCause());}
		child.reset();child.addRaw(SHORT);char[] empty=new char[WIDTH];Arrays.fill(empty,(char)7);
		child.writeProfile(empty,"empty",encoded(SHORT));
		check(Arrays.equals(empty,new char[WIDTH]) && child.validWords()==0 && child.members()==1,"short member kept stale votes");
		check(parent.members()==2 && parent.validWords()==34 && Arrays.equals(saved,pinned),"state or caller output escaped isolation");
	}

	private static void verifyFamily(FamilySketchBuilder builder,ProteinKmerGeometry geometry,DDLKeyTieBreak.Policy policy,
			byte[] first,byte[] second){
		char[] a=new char[WIDTH], b=new char[WIDTH], actual=new char[WIDTH];
		DDLFamilyProfiles.sketch(first,geometry,0,a,null);DDLFamilyProfiles.sketch(second,geometry,0,b,null);
		byte[] input=first.clone();builder.addRaw(input);Arrays.fill(input,(byte)'X');
		input=encoded(second);builder.addEncoded(input);Arrays.fill(input,(byte)0);
		for(byte[] consensus : new byte[][]{first,second,SHORT}){
			DDLKeyTieBreak.KeySet keys=new DDLKeyTieBreak.KeySet(WIDTH,geometry.keyLayout());
			DDLFamilyProfiles.enumerateKeysEncoded(encoded(consensus),geometry,0,ProteinPositionMode.PLAIN,4,2,null,keys);
			char[] query=new char[WIDTH];builder.sketchRaw(first,query);
			check(Arrays.equals(query,a),"query sketch changed");
			Arrays.fill(actual,(char)12345);builder.writeProfile(actual,"family",encoded(consensus));
			for(int i=0;i<WIDTH;i++){
				int x=a[i], y=b[i], best;
				if(x==0 || y==0 || x==y){best=Math.max(x,y);}
				else if(policy==DDLKeyTieBreak.Policy.SMALLEST){best=Math.min(x,y);}
				else if(keys.contains(i,x)!=keys.contains(i,y)){best=keys.contains(i,x)?x:y;}
				else if(policy==DDLKeyTieBreak.Policy.CONSENSUS_LARGEST){best=Math.max(x,y);}
				else{
					long seed=DDLKeyTieBreak.familySeed("family");
					int sx=DDLKeyTieBreak.diversity(seed,x),sy=DDLKeyTieBreak.diversity(seed,y);
					best=sx==sy?Math.min(x,y):sx>sy?x:y;
				}
				check(actual[i]==best,"wrong winner at bucket "+i);
			}
			check(builder.members()==2 && builder.validWords()==34,"query or finalization changed family counters");
		}
	}
	private static byte[] encoded(byte[] raw){return new ProteinSequence("fixture",raw).enc;}
	private static void check(boolean ok,String message){if(!ok){throw new AssertionError(message);}}
}
