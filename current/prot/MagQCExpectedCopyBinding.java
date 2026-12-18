package prot;

import java.nio.charset.StandardCharsets;
import java.util.LinkedHashMap;
import fileIO.ByteFile;

/**
 * Binds one hash-verified {@link MagQCExpectedCopyTableTyped.Table} to one hash-verified
 * {@link MagQCNetBundle} through a synthetic declaration file that names, for each bundle
 * subnet, which table population ({@code global} or one {@code phylum}) supplies its frozen
 * expectations. The binding precompiles one {@link MagQCExpectedCopyFeatures.Mapping} per
 * bundle subnet, IN BUNDLE ORDER, once at {@link #bind} time; every later {@link #compute}
 * call only replays that frozen mapping.
 * The declaration rows and four declaration-related identities described
 * below apply only to legacy {@link #bind}. Schema 6 uses
 * {@link #bindV19(String,String,MagQCNetBundle)} and schema 7 uses
 * {@link #bindV193(String,String,MagQCNetBundle)}. Those native bindings
 * take the ordinary subnet population order from authenticated input metadata.
 *
 * <p>The binding never consults a bin's own phylum and never derives anything from a
 * subnet's name: the population a subnet draws from comes exclusively from the declaration
 * row keyed by the subnet's id. Two subnets with different names can be bound to the same
 * population, and one subnet's declared population can be swapped (declaration A vs B)
 * without touching the bundle, the table, or the subnet's name.
 *
 * <p>Retains four validated identities for downstream provenance: the verified table hash,
 * the verified declaration hash, the family-list hash shared by the table and the bundle,
 * and the release-manifest hash shared by the bundle and the declaration.
 */
public final class MagQCExpectedCopyBinding {

	private static final String DECLARATION_SCHEMA="subnet_population_declaration_v1";
	private static final String DECLARATION_COLUMNS="subnet_id\tpopulation_type\tpopulation_name";

	private final String tableSha256,declarationSha256,familyListSha256,releaseManifestSha256;
	private final int numFam, itemWidth;
	private final String[] subnetIds,populationTypes,populationNames;
	private final MagQCExpectedCopyFeatures.Mapping[] mappings;

	private MagQCExpectedCopyBinding(String tableSha256,String declarationSha256,String familyListSha256,
			String releaseManifestSha256,int numFam,int itemWidth,String[] subnetIds,String[] populationTypes,
			String[] populationNames,MagQCExpectedCopyFeatures.Mapping[] mappings){
		this.tableSha256=tableSha256;
		this.declarationSha256=declarationSha256;
		this.familyListSha256=familyListSha256;
		this.releaseManifestSha256=releaseManifestSha256;
		this.numFam=numFam;
		this.itemWidth=itemWidth;
		this.subnetIds=subnetIds.clone();
		this.populationTypes=populationTypes.clone();
		this.populationNames=populationNames.clone();
		this.mappings=mappings.clone();
	}

	/**
	 * Verifies the table hash, the family-list triangle, the canonical item order, the
	 * declaration hash and its release-manifest/id-set agreement with the bundle, then
	 * compiles one {@link MagQCExpectedCopyFeatures.Mapping} per bundle subnet in bundle
	 * order. Fails closed with {@link IllegalArgumentException} on the first violation.
	 */
	public static MagQCExpectedCopyBinding bind(String tablePath,String expectedTableSha256,MagQCNetBundle bundle,
			String declarationPath,String expectedDeclarationSha256,int numFam){
		if(bundle==null){fail("bundle is required");}
		rejectV193LegacyBind(bundle.metadata("schema_version"));
		if(numFam<=0){fail("numFam must be positive");}
		final MagQCExpectedCopyTableTyped.Table table=MagQCExpectedCopyTableTyped.open(tablePath,expectedTableSha256);

		final String fl=bundle.metadata("family_list_sha256");
		if(!matchesBundleDigest(bundle,fl,table.familyListHash)){fail("family list hash mismatch between table and bundle");}

		final int width=table.items.length, nonprotein=width-numFam;
		if(nonprotein!=MagQCObservationLayout.LEGACY_COUNT && nonprotein!=MagQCObservationLayout.EXTENDED_COUNT){
			fail("table item width must match numFam+5 or numFam+70");
		}
		for(int i=0;i<numFam;i++){
			final MagQCExpectedCopyTableTyped.Item it=table.items[i];
			if(!"P".equals(it.type)||!it.key.equals(Integer.toString(i))||it.ordinal!=i){
				fail("canonical item order mismatch at "+i);
			}
		}
		for(int i=numFam;i<table.items.length;i++){
			final MagQCExpectedCopyTableTyped.Item it=table.items[i];
			final String expectedKey=MagQCObservationLayout.nonproteinKey(i-numFam);
			if(!"N".equals(it.type)||!it.key.equals(expectedKey)||it.ordinal!=i){
				fail("canonical item order mismatch at "+i);
			}
		}

		if(!MagQCExpectedCopyTableTyped.validDigest(expectedDeclarationSha256)){
			fail("invalid expected declaration hash");
		}
		final String actualDeclarationSha256=HbmMemberIndexFormat.toHexLower(MagQCTextResource.digest(declarationPath));
		if(!MagQCExpectedCopyTableTyped.matchesDigest(expectedDeclarationSha256,actualDeclarationSha256)){
			fail("declaration hash mismatch");
		}
		final Declaration declaration=parseDeclaration(declarationPath);

		final String rm=bundle.metadata("3".equals(bundle.metadata("schema_version")) || bundle.eightFeatures() || bundle.v19Layout() || bundle.v193Layout() ?
			"ordinary_release_manifest_sha80" : "release_manifest_sha256");
		if(!matchesBundleDigest(bundle,rm,declaration.releaseManifestSha256)){
			fail("release manifest hash mismatch between bundle and declaration");
		}

		final int ordinary=bundle.ordinarySize();
		for(int i=0; i<ordinary; i++){
			final String id=bundle.subnet(i).id;
			if(!declaration.rows.containsKey(id)){fail("declaration missing subnet id "+id);}
		}
		if(declaration.rows.size()!=ordinary){
			for(String id:declaration.rows.keySet()){
				boolean found=false;
				for(int i=0; i<ordinary; i++){if(bundle.subnet(i).id.equals(id)){found=true;break;}}
				if(!found){fail("declaration has extra subnet id "+id);}
			}
			fail("declaration/bundle subnet id set mismatch");
		}

		final String[] subnetIds=new String[ordinary];
		final String[] populationTypes=new String[ordinary];
		final String[] populationNames=new String[ordinary];
		final MagQCExpectedCopyFeatures.Mapping[] mappings=new MagQCExpectedCopyFeatures.Mapping[ordinary];
		for(int i=0; i<ordinary; i++){
			final MagQCNetBundle.Subnet s=bundle.subnet(i);
			final DeclarationRow row=declaration.rows.get(s.id);
			final MagQCExpectedCopyTableTyped.Population pop=table.population(row.type,row.name);
			final int[] indexes;
			final int specialCount=MagQCObservationLayout.specialCount(s.type);
			if(specialCount>=0){
				if(s.familyRanks!=null || s.numObs!=specialCount){
					fail("special subnet observation layout mismatch: "+s.id+" type="+s.type);
				}
				final int offset="trna_anticodon".equals(s.type) ? MagQCObservationLayout.LEGACY_COUNT : 0;
				if(offset+specialCount>nonprotein){fail("trna_anticodon subnet requires an extended expected-copy table: "+s.id);}
				indexes=new int[specialCount];
				for(int j=0; j<indexes.length; j++){indexes[j]=numFam+offset+j;}
			}else{
				if(s.familyRanks==null){fail("famset subnet requires family ranks: "+s.id);}
				if(s.familyRanks.length!=s.numObs){fail("family rank count does not match numObs: "+s.id);}
				for(int r:s.familyRanks){
					if(r<0||r>=numFam){fail("family rank out of range: "+s.id+" rank "+r);}
				}
				indexes=s.familyRanks.clone();
			}
			mappings[i]=MagQCExpectedCopyFeatures.compileMapping(width,indexes,pop.means());
			subnetIds[i]=s.id;
			populationTypes[i]=row.type;
			populationNames[i]=row.name;
		}

		return new MagQCExpectedCopyBinding(expectedTableSha256,expectedDeclarationSha256,fl,rm,numFam,width,
				subnetIds,populationTypes,populationNames,mappings);
	}

	private static void rejectV193LegacyBind(final String schemaVersion){
		if("7".equals(schemaVersion)){fail("V19.3 bundles require bindV193");}
	}

	/** Trained schema6 reuses the same native-v2 mapping and embedded population order as training. */
	public static MagQCExpectedCopyBinding bindV19(final String tablePath,final String tablePin,
			final MagQCNetBundle bundle){
		if(bundle==null){throw new IllegalArgumentException("Native expected-copy binding requires a V19 bundle");}
		try{return bindV19(tablePath,tablePin,bundle.v19Inputs());}
		catch(java.io.IOException e){throw new IllegalArgumentException("Invalid trained V19 input metadata",e);}
	}

	/** Trained schema7 binds a V19.3 table with the thirteen appended generic RNA items. */
	public static MagQCExpectedCopyBinding bindV193(final String tablePath,final String tablePin,
			final MagQCNetBundle bundle){
		if(bundle==null){throw new IllegalArgumentException("Native expected-copy binding requires a V19.3 bundle");}
		try{return bindV193(tablePath,tablePin,bundle.v19Inputs());}
		catch(java.io.IOException e){throw new IllegalArgumentException("Invalid trained V19.3 input metadata",e);}
	}

	/**
	 * Binds native means to the already authenticated ordinary population manifest.
	 * No trained bundle or fabricated legacy declaration/source identity is needed.
	 *
	 * This overload binds schema 6 means.
	 */
	public static MagQCExpectedCopyBinding bindV19(final String tablePath, final String tablePin,
			final MagQCNetBundle.V19Inputs inputs){
		return bindV19(tablePath,tablePin,inputs,false);
	}

	/**
	 * Binds V19.3 native means to the widened RNA input manifest.
	 *
	 * Also checks the capture-index and recall-roster bindings for schema 7.
	 */
	public static MagQCExpectedCopyBinding bindV193(final String tablePath, final String tablePin,
			final MagQCNetBundle.V19Inputs inputs){
		return bindV19(tablePath,tablePin,inputs,true);
	}

	private static MagQCExpectedCopyBinding bindV19(final String tablePath, final String tablePin,
			final MagQCNetBundle.V19Inputs inputs, final boolean v193){
		if(inputs==null || tablePin==null || !tablePin.matches("[0-9a-f]{20}")){
			throw new IllegalArgumentException("Expanded training needs validated inputs and a sha80 expected-copy pin");
		}
		final MagQCExpectedCopyTableTyped.Table table=MagQCExpectedCopyTableTyped.open(tablePath, tablePin);
		if(inputs.v193Layout()!=v193){fail(v193 ? "V19.3 expected-copy binding requires schema7 inputs" :
			"V19 expected-copy binding requires schema6 inputs");}
		final int families=inputs.familyCount(), width=families+(v193 ? MagQCObservationLayout.V193_COUNT :
			MagQCObservationLayout.EXTENDED_COUNT);
		final String familyPin=inputs.metadata("family_list_sha256");
		if(!table.nativeTable || !familyPin.equals(table.familyListHash) || table.items.length!=width ||
				!inputs.projectionPin().equals(table.nativeFamilyProjectionHash)){
			fail("Expanded training requires the native full-family expected-copy resource and all "+(v193 ? "eighty-three" : "seventy")+" RNA items");
		}
		if(v193){
			if(!matches(table.nativeCaptureIndex, inputs.metadata("v193_captureindex_path")) ||
					!matches(table.nativeCaptureIndexHash, inputs.metadata("v193_captureindex_sha80")) ||
					!matches(table.nativeRecallRoster, inputs.metadata("v193_recallroster_path")) ||
					!matches(table.nativeRecallRosterHash, inputs.metadata("v193_recallroster_sha80"))){
				fail("V19.3 expected-copy table must bind the authenticated capture index and recall roster");
			}
		}else if(!inputs.metadata("taxonomy_source_sha80").equals(table.labelsHash)){
			fail("Expanded training requires the native full-family expected-copy resource and all seventy RNA items");
		}
		for(int i=0; i<width; i++){
			final MagQCExpectedCopyTableTyped.Item item=table.items[i];
			if(item.ordinal!=i || (i<families ? !"P".equals(item.type) || !Integer.toString(i).equals(item.key) ||
					!Integer.toString(inputs.familyId(i)).equals(item.familyId) :
					!"N".equals(item.type) || !MagQCObservationLayout.nonproteinKey(i-families).equals(item.key) || !"-".equals(item.familyId))){
				fail("Expanded expected-copy item identity/order differs at "+i);
			}
		}
		final int ordinary=inputs.ordinarySize();
		final String[] ids=new String[ordinary], types=new String[ordinary], names=new String[ordinary];
		final MagQCExpectedCopyFeatures.Mapping[] mappings=new MagQCExpectedCopyFeatures.Mapping[ordinary];
		for(int i=0; i<ordinary; i++){
			ids[i]=inputs.id(i); types[i]=inputs.populationType(i); names[i]=inputs.populationName(i);
			final MagQCExpectedCopyTableTyped.Population population=table.population(types[i], names[i]);
			final int[] indexes;
			if("famset".equals(inputs.type(i))){indexes=inputs.familyRanks(i);}
			else{
				indexes=new int[inputs.observations(i)];
				final String type=inputs.type(i);
				for(int j=0; j<indexes.length; j++){
					indexes[j]=specialExpectedCopyIndex(type,j,families);
				}
			}
			mappings[i]=MagQCExpectedCopyFeatures.compileMapping(width, indexes, population.means());
		}
		return new MagQCExpectedCopyBinding(tablePin, inputs.metadata("ordinary_population_manifest_sha80"), familyPin,
			inputs.metadata("ordinary_release_manifest_sha80"), families, width, ids, types, names, mappings);
	}

	static int specialExpectedCopyIndex(final String type, final int item, final int families){
		if(families<0){fail("family count must be nonnegative");}
		final int count=MagQCObservationLayout.specialCount(type);
		if(count<0 || item<0 || item>=count){fail("special expected-copy item is outside "+type+": "+item);}
		return families+("rna_v193".equals(type) ? MagQCObservationLayout.rnaV193Index(item) :
			("trna_anticodon".equals(type) ? MagQCObservationLayout.LEGACY_COUNT : 0)+item);
	}

	private static boolean matches(final String a, final String b){return a!=null && b!=null && !a.isEmpty() && !b.isEmpty() && a.equals(b);}

	/**
	 * Compares a verified legacy artifact's full digest using the bundle's declared algorithm.
	 * The table/declaration byte checks retain all their original digest bits. Only this
	 * cross-format comparison projects a full digest to sha80, and only for a sha80 bundle.
	 */
	private static boolean matchesBundleDigest(MagQCNetBundle bundle,String stored,String legacy){
		assert(bundle!=null) : "Digest comparison requires the validated bundle's hash algorithm";
		if(!MagQCExpectedCopyTableTyped.validDigest(legacy)){fail("invalid artifact digest");}
		final String algorithm=bundle.metadata("hash_algorithm");
		if("SHA-256".equals(algorithm)){
			if(stored==null || !stored.matches("[0-9a-f]{64}")){fail("invalid full bundle digest");}
			return stored.equals(legacy);
		}
		if("SHA-256/80".equals(algorithm)){
			if(stored==null || !stored.matches("[0-9a-f]{20}")){fail("invalid sha80 bundle digest");}
			return stored.equals(legacy.substring(legacy.length()-20));
		}
		fail("unsupported bundle hash algorithm");
		return false;
	}

	public int size(){return mappings.length;}
	public int numFam(){return numFam;}
	/** Returns the bound table's actual width, including its legacy or extended N block. */
	public int itemWidth(){return itemWidth;}
	public String subnetId(int order){checkOrder(order);return subnetIds[order];}
	public String populationType(int order){checkOrder(order);return populationTypes[order];}
	public String populationName(int order){checkOrder(order);return populationNames[order];}
	public String tableSha256(){return tableSha256;}
	public String declarationSha256(){return declarationSha256;}
	public String familyListSha256(){return familyListSha256;}
	public String releaseManifestSha256(){return releaseManifestSha256;}

	/**
	 * Pins the actual compiled item/expectation operands, avoiding whole-table false matches.
	 *
	 * Uses the full protein dictionary in physical-rank order.
	 */
	public String semanticSha80(final int order, final int[] familyIds){
		checkOrder(order);
		if(familyIds==null || familyIds.length!=numFam){fail("Expected-copy identity requires the bound full protein dictionary");}
		return mappings[order].semanticSha80(familyIds);
	}

	/** Computes this subnet's frozen features from whole-bin observations. */
	public MagQCExpectedCopyFeatures.Result compute(int order,int[] observedByItem){
		checkOrder(order);
		return mappings[order].compute(observedByItem);
	}

	private void checkOrder(int order){if(order<0||order>=mappings.length){fail("subnet order out of range: "+order);}}

	private static final class DeclarationRow{final String type,name;DeclarationRow(String t,String n){type=t;name=n;}}
	private static final class Declaration{final String releaseManifestSha256;final LinkedHashMap<String,DeclarationRow> rows;
		Declaration(String r,LinkedHashMap<String,DeclarationRow> w){releaseManifestSha256=r;rows=w;}}

	/** Parses the synthetic {@code subnet_population_declaration_v1} format (see the design brief §2). */
	private static Declaration parseDeclaration(String file){
		String schema=null,releaseHash=null,columns=null;
		final LinkedHashMap<String,DeclarationRow> rows=new LinkedHashMap<String,DeclarationRow>();
		boolean sawData=false;
		final ByteFile input=ByteFile.makeByteFile(file,false);
		try{
			for(byte[] raw=input.nextLine();raw!=null;raw=input.nextLine()){
				final String line=new String(raw,StandardCharsets.UTF_8);
				if(line.length()==0){continue;}
				if(line.charAt(0)=='#'){
					if(sawData){fail("declaration metadata after data");}
					if(line.startsWith("#schema_version\t")){
						final String[] p=line.split("\t",-1);
						if(p.length!=2||schema!=null||!DECLARATION_SCHEMA.equals(p[1])){fail("invalid declaration schema");}
						schema=p[1];
					}else if(line.startsWith("#release_manifest_sha256\t")){
						final String[] p=line.split("\t",-1);
						if(p.length!=2||releaseHash!=null||!MagQCExpectedCopyTableTyped.validDigest(p[1])){fail("invalid declaration release manifest metadata");}
						releaseHash=p[1];
					}else if(line.startsWith("#columns\t")){
						final String c=line.substring(9);
						if(columns!=null||!DECLARATION_COLUMNS.equals(c)){fail("invalid declaration columns");}
						columns=c;
					}else{
						fail("unknown declaration metadata");
					}
				}else{
					sawData=true;
					final String[] p=line.split("\t",-1);
					if(p.length!=3){fail("invalid declaration row field count");}
					final String id=p[0],type=p[1],name=p[2];
					if(!id.matches("[A-Za-z0-9_.-]+")){fail("invalid declaration subnet id "+id);}
					if(!"global".equals(type)&&!"phylum".equals(type)){fail("invalid declaration population type "+type);}
					if("global".equals(type)){
						if(!"-".equals(name)){fail("declaration global row requires name '-': "+id);}
					}else{
						if(name.length()==0||"-".equals(name)||name.indexOf('\t')>=0||name.indexOf('\r')>=0||name.indexOf('\n')>=0){
							fail("invalid declaration phylum name for "+id);
						}
					}
					if(rows.put(id,new DeclarationRow(type,name))!=null){fail("duplicate declaration subnet id "+id);}
				}
			}
		}finally{if(input.close()){fail("I/O error reading population declarations: "+file);}}
		if(schema==null||releaseHash==null||columns==null){fail("incomplete declaration headers");}
		if(rows.isEmpty()){fail("empty declaration");}
		return new Declaration(releaseHash,rows);
	}

	private static void fail(String message){throw new IllegalArgumentException(message);}
}
