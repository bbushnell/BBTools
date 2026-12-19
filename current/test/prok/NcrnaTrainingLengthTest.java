package test.prok;

import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.CallGenes;
import prok.GeneCaller;
import prok.NcrnaFamily;
import prok.PackagedBoundaryConfig;
import shared.Shared;

/** Check the network's length feature through ordinary CallGenes startup with installed FMN resources. */
public final class NcrnaTrainingLengthTest {
	public static void main(String[] args) throws Exception {
		PreParser pp=new PreParser(args,NcrnaTrainingLengthTest.class,false);
		try {
			Parser p=new Parser();
			p.overwrite=false;
			int models=152,median=166,training=168;
			for(String arg:pp.args){
				String[] a=Parse.splitOnFirst(arg,'=');
				String key=a[0].toLowerCase(Locale.ROOT),value=a.length>1?a[1]:null;
				if(key.equals("models")){models=Integer.parseInt(value);}
				else if(key.equals("median")){median=Integer.parseInt(value);}
				else if(key.equals("training")){training=Integer.parseInt(value);}
				else if(!p.parse(arg,key,value)){throw new IllegalArgumentException("Unknown option: "+arg);}
			}
			if(p.in1==null || p.out1==null || p.append || p.overwrite || models<1 || training<1 || median<1){
				throw new IllegalArgumentException("Supply in=fixture.fa out=fresh_receipt and positive model, median and training counts");
			}
			try(CallGenes caller=new CallGenes(new String[]{"in="+p.in1,"out=null","callcds=t","ncrna=t","taxonomy=f","t=1"})){
				NcrnaFamily fmn=null;
				for(NcrnaFamily f:GeneCaller.ncrnaFamilies){
					if(f.name.equals("fmn")){
						if(fmn!=null){throw new AssertionError("Duplicate FMN family");}
						fmn=f;
					}
				}
				if(fmn==null || fmn.boundary5NetTemplate==null || fmn.boundary3NetTemplate==null ||
					fmn.library.length!=models || PackagedBoundaryConfig.upperMedianLength(fmn.library)!=median || fmn.boundaryMeanLen!=training){
					throw new AssertionError("Ordinary caller must load the expected FMN library and trained boundary length");
				}
				if(fmn.scoreA!=0f || fmn.scoreB!=2f){
					throw new AssertionError("Unexpected default FMN path score: A="+fmn.scoreA+", B="+fmn.scoreB);
				}
				List<String> lines=Arrays.asList("family\tmodels\tserving_median_bp\tloaded_training_bp","fmn\t"+models+"\t"+median+"\t"+training);
				Files.write(Paths.get(p.out1),lines,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW);
			}
		}finally{Shared.closeStream(pp.outstream);}
	}
	private NcrnaTrainingLengthTest(){}
}
