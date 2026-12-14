package prok;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;

import prot.DigestSuffix;
import prot.FamilyReferenceSnapshot;

/**
 * Versioned stop-tail family ID catalog for GFF output.
 * One catalog owns the combined public ID space; worker slots only point at
 * already-declared views and never imply range order.
 *
 * @author Yelan
 */
public final class TailFamilyOutputCatalog{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public TailFamilyOutputCatalog(final FamilyReferenceSnapshot root, final FamilyReferenceSnapshot short40,
			final FamilyReferenceSnapshot short100, final FamilyReferenceSnapshot short150,
			final int rootCount, final int short40Count, final int short100Count, final int short150Count,
			final boolean aliasShort100, final boolean aliasShort150){
		this(root, short40, short100, short150, rootCount, short40Count, short100Count, short150Count,
			aliasShort100, aliasShort150, false, false);
	}

	public TailFamilyOutputCatalog(final FamilyReferenceSnapshot root, final FamilyReferenceSnapshot short40,
			final FamilyReferenceSnapshot short100, final FamilyReferenceSnapshot short150,
			final int rootCount, final int short40Count, final int short100Count, final int short150Count,
			final boolean aliasShort100, final boolean aliasShort150, final boolean rootShort,
			final boolean shortOnlyWorker){
		this(root, short40, short100, short150, rootCount, short40Count, short100Count, short150Count,
			aliasShort100, aliasShort150, !aliasShort100, rootShort, shortOnlyWorker);
	}

	public TailFamilyOutputCatalog(final FamilyReferenceSnapshot root, final FamilyReferenceSnapshot short40,
			final FamilyReferenceSnapshot short100, final FamilyReferenceSnapshot short150,
			final int rootCount, final int short40Count, final int short100Count, final int short150Count,
			final boolean aliasShort100, final boolean aliasShort150, final boolean short100Short,
			final boolean rootShort, final boolean shortOnlyWorker){
		final Snapshot[] snapshots=new Snapshot[]{
			wrap("root", root, rootCount), wrap("short40", short40, short40Count),
			wrap("short100", short100, short100Count), wrap("short150", short150, short150Count)};
		final Collection[] bySlot=new Collection[snapshots.length];
		final ArrayList<Collection> declared=new ArrayList<Collection>(snapshots.length);
		long next=1;
		for(int i=0; i<snapshots.length; i++){
			final Snapshot snapshot=snapshots[i];
			if(snapshot==null){continue;}
			Collection collection=null;
			if(i==SHORT100 && aliasShort100 || i==SHORT150 && aliasShort150){
				if(root==null){throw new IllegalArgumentException(snapshot.key+" cannot alias a missing root collection");}
				collection=bySlot[ROOT];
				if(collection==null || !collection.roster.equals(snapshot.roster)){
					throw new IllegalArgumentException(snapshot.key+" must exactly share the root ordered roster");
				}
			}
			if(collection==null){
				final long last=next+snapshot.count-1;
				if(last>Integer.MAX_VALUE){
					throw new IllegalArgumentException("Combined tail-family catalog exceeds signed integer IDs");
				}
				collection=new Collection(snapshot.key, snapshot.count<1 ? 0 : (int)next,
					snapshot.count, snapshot.roster);
				if(snapshot.count>0){next=last+1;}
				declared.add(collection);
			}
			bySlot[i]=collection;
		}
		collections=declared.toArray(new Collection[declared.size()]);
		bindings=new ViewBinding[snapshots.length];
		for(int i=0; i<snapshots.length; i++){
			final Snapshot snapshot=snapshots[i];
			bindings[i]=snapshot==null ? null :
				new ViewBinding(snapshot.key, i==ROOT && rootShort || i==SHORT40 ||
					i==SHORT100 && short100Short ? "SHORT" : "LONG", bySlot[i], snapshot.snapshot);
		}
		text=buildText();
		workerBindings=shortOnlyWorker ?
			new ViewBinding[]{null, null, null, bindings[ROOT]} :
			new ViewBinding[]{bindings[ROOT], bindings[SHORT100], bindings[SHORT150], bindings[SHORT40]};
	}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	public ViewBinding[] workerBindings(){
		return workerBindings.clone();
	}

	public String text(){return text;}

	public String[] lines(){return text.substring(0, text.length()-1).split("\n");}

	public Output output(final ViewBinding binding, final int liveFamilyOrdinal){
		if(binding==null){throw new IllegalArgumentException("Cannot map an unbound stop-tail worker");}
		return binding.output(liveFamilyOrdinal);
	}

	public void requireSame(final ArrayList<String> observed, final String path){
		if(observed==null || observed.isEmpty()){
			throw new IllegalArgumentException("Appending cataloged tail-family GFF requires an existing catalog: "+path);
		}
		final String[] expected=lines();
		if(observed.size()!=expected.length){
			throw new IllegalArgumentException("Existing GFF has a duplicate, missing or malformed family catalog: "+path);
		}
		for(int i=0; i<expected.length; i++){
			if(!expected[i].equals(observed.get(i))){
				throw new IllegalArgumentException("Existing GFF family catalog differs at line "+(i+1)+": "+path);
			}
		}
	}

	private String buildText(){
		final StringBuilder body=new StringBuilder(256+collections.length*128+bindings.length*128);
		body.append(DOMAIN).append('\n');
		for(final Collection collection:collections){
			body.append("##bbgap-family-collection key=").append(collection.key)
				.append(" first=").append(collection.first)
				.append(" count=").append(collection.count)
				.append(" roster=").append(collection.roster).append('\n');
		}
		for(final ViewBinding binding:bindings){
			if(binding!=null){
				body.append("##bbgap-family-view slot=").append(binding.slot)
					.append(" role=").append(binding.role)
					.append(" collection=").append(binding.collection.key)
					.append(" snapshot=").append(binding.snapshot).append('\n');
			}
		}
		final String digest=DigestSuffix.bytes(body.toString().getBytes(StandardCharsets.US_ASCII));
		return "##bbgap-family-catalog schema=1 sha80="+digest+" basis=live0\n"+
			body.substring(DOMAIN.length()+1);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	private static Snapshot wrap(final String key, final FamilyReferenceSnapshot snapshot, final int count){
		return snapshot==null ? null : new Snapshot(key, snapshot.snapshotIdentity(),
			snapshot.rosterIdentity(), count);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	private static final class Snapshot{
		Snapshot(final String key_, final String snapshot_, final String roster_, final int count_){
			if(snapshot_==null || roster_==null || count_<0){
				throw new IllegalArgumentException("Family snapshot must have identities and a nonnegative count: "+key_);
			}
			key=key_; snapshot=snapshot_; roster=roster_; count=count_;
		}
		final String key, snapshot, roster;
		final int count;
	}

	private static final class Collection{
		Collection(final String key_, final int first_, final int count_, final String roster_){
			key=key_; first=first_; count=count_; roster=roster_;
		}
		final String key, roster;
		final int first, count;
	}

	public static final class ViewBinding{
		private ViewBinding(final String slot_, final String role_, final Collection collection_,
				final String snapshot_){
			slot=slot_; role=role_; collection=collection_; snapshot=snapshot_;
		}
		private Output output(final int liveFamilyOrdinal){
			if(liveFamilyOrdinal<0 || liveFamilyOrdinal>=collection.count){
				throw new IllegalArgumentException("Live family ordinal "+liveFamilyOrdinal+
					" is outside catalog collection "+collection.key);
			}
			return new Output(collection.first+liveFamilyOrdinal);
		}
		final String slot, role, snapshot;
		final Collection collection;
	}

	public static final class Output{
		private Output(final int familyId_){familyId=familyId_;}
		public int familyId(){return familyId;}
		private final int familyId;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	private static final int ROOT=0, SHORT40=1, SHORT100=2, SHORT150=3;
	private static final String DOMAIN="bbgap-family-catalog-v1";

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final Collection[] collections;
	private final ViewBinding[] bindings;
	private final ViewBinding[] workerBindings;
	private final String text;
}
