package test.ddl;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import ddl.MemberSketchIndex;
import ddl.MemberSketchIndex.Workspace;

/** Compares neighbor results against a direct scan of copied register rows. */
public final class MemberSketchIndexScanTest {

	public static void main(String[] args){
		checkEmptyPayload();
		if(args.length>0 && args[0].equals("empty-payload")){
			return;
		}
		final char[] twin={1, 17, 0, 0};
		final char[][] rows={
			{1, 17, 32768, Character.MAX_VALUE},
			twin,
			{1, 0, 32768, 0},
			{0, 0, 32768, Character.MAX_VALUE},
			twin,
			{0, 0, 0, 0},
			{17, 0, 0, 0},
			{1, 17, 32768, Character.MAX_VALUE}
		};
		final int[] ordinals={101, 999, 5, 60, 3, 1000, 7, 9};
		final ScanCheck check=new ScanCheck();

		final MemberSketchIndex empty=new MemberSketchIndex(4, new int[0], new char[0][], 3);
		require(empty.size()==0 && empty.width()==4 && empty.postingCount()==0, "Incorrect empty index");
		requireInvalid(() -> empty.topNeighbors(0, 0, 1, check.ids, check.hits, check.work));
		requireInvalid(() -> empty.memberOrdinal(0));
		requireInvalid(() -> empty.sharedHits(0, 0));

		for(int threads : new int[]{1, 3, 9}){
			final char[][] supplied=new char[rows.length][];
			for(int member=0; member<rows.length; member++){supplied[member]=rows[member].clone();}
			supplied[4]=supplied[1];
			final int[] suppliedOrdinals=ordinals.clone();
			final MemberSketchIndex index=new MemberSketchIndex(4, suppliedOrdinals, supplied, threads);
			require(Arrays.deepEquals(supplied, rows), "Construction modified caller rows");
			require(Arrays.equals(suppliedOrdinals, ordinals), "Construction modified caller ordinals");
			check.compare(index, rows, ordinals, 0, 3, 1);
			for(char[] row : supplied){Arrays.fill(row, (char)42);}
			Arrays.fill(supplied, null);
			Arrays.fill(suppliedOrdinals, -1);
			check.all(index, rows, ordinals);
		}

		final char[][] widthOne={{0}, {32768}, {32768}, {Character.MAX_VALUE}, {Character.MAX_VALUE}};
		final int[] widthOneOrdinals={100, 51, 3, 0, Integer.MAX_VALUE};
		check.all(new MemberSketchIndex(1, widthOneOrdinals, widthOne, 3), widthOne, widthOneOrdinals);
		final char[][] singleton={{32768}};
		final int[] singletonOrdinal={126};
		check.all(new MemberSketchIndex(1, singletonOrdinal, singleton, 1), singleton, singletonOrdinal);
		final char[][] allZero=new char[2][4];
		final int[] allZeroOrdinals={99, 1};
		final MemberSketchIndex zeroIndex=new MemberSketchIndex(4, allZeroOrdinals, allZero, 3);
		check.all(zeroIndex, allZero, allZeroOrdinals);
		requireInvalid(() -> zeroIndex.topNeighbors(-1, 1, 1, check.ids, check.hits, check.work));
		requireInvalid(() -> zeroIndex.topNeighbors(0, -1, 1, check.ids, check.hits, check.work));
		requireInvalid(() -> zeroIndex.topNeighbors(0, 1, 0, check.ids, check.hits, check.work));
		requireInvalid(() -> zeroIndex.topNeighbors(0, 1, 1, check.ids, check.ids, check.work));
		requireInvalid(() -> new MemberSketchIndex(4, new int[]{9, 9}, allZero, 1));
		check.compare(zeroIndex, allZero, allZeroOrdinals, 0, 5, 1);
		System.out.println("MEMBER_SKETCH_INDEX_SCAN_TEST_PASS rankings="+check.rankings+" pairs="+check.pairs);
	}

	private static void checkEmptyPayload(){
		boolean mismatched=false;
		for(int width : new int[]{1, 4, 8}){
			final MemberSketchIndex empty=new MemberSketchIndex(width, new int[0], new char[0][], 1);
			final long payload=empty.primitiveBytes();
			System.out.println("empty width="+width+" reported_bytes="+payload+" shared_offset_bytes="+Integer.BYTES);
			mismatched|=(payload!=Integer.BYTES);
		}
		final MemberSketchIndex allZero=new MemberSketchIndex(4, new int[]{0, 1}, new char[2][4], 1);
		System.out.println("two zero rows width=4 reported_bytes="+allZero.primitiveBytes());
		require(allZero.primitiveBytes()==40, "Two zero rows have distinct one-element offset arrays");
		require(!mismatched, "Empty bins share one int[1] offset array");
	}

	private static void requireInvalid(Runnable call){
		try{call.run();}
		catch(IllegalArgumentException expected){return;}
		throw new AssertionError("Expected IllegalArgumentException");
	}

	private static int shared(char[] first, char[] second){
		int count=0;
		for(int bin=0; bin<first.length; bin++){
			if(first[bin]!=0 && first[bin]==second[bin]){count++;}
		}
		return count;
	}

	private static void require(boolean ok, String message){
		if(!ok){throw new AssertionError(message);}
	}

	private static final class ScanCheck {
		void all(MemberSketchIndex index, char[][] rows, int[] ordinals){
			require(index.size()==rows.length && index.width()==rows[0].length, "Incorrect dimensions");
			long postings=0;
			for(int a=0; a<rows.length; a++){
				require(index.memberOrdinal(a)==ordinals[a], "Incorrect original ordinal");
				for(int b=0; b<rows.length; b++){
					require(index.sharedHits(a, b)==shared(rows[a], rows[b]), "Incorrect pair score");
					pairs++;
				}
				postings+=shared(rows[a], rows[a]);
				for(int floor=1; floor<=rows[a].length+1; floor++){
					for(int limit : new int[]{0, 1, 2, 3, 5, 8, 12}){compare(index, rows, ordinals, a, limit, floor);}
				}
			}
			require(index.postingCount()==postings, "Incorrect nonzero posting count");
		}

		void compare(MemberSketchIndex index, char[][] rows, int[] ordinals, int member, int limit, int floor){
			final List<Integer> expected=new ArrayList<>();
			final int[] counts=new int[rows.length];
			long visited=0;
			for(int id=0; id<rows.length; id++){
				counts[id]=shared(rows[member], rows[id]);
				visited+=counts[id];
				if(id!=member && counts[id]>=floor){expected.add(id);}
			}
			expected.sort((a, b) -> {
				final int byHits=Integer.compare(counts[b], counts[a]);
				return byHits!=0 ? byHits : Integer.compare(ordinals[a], ordinals[b]);
			});
			Arrays.fill(ids, -33);
			Arrays.fill(hits, -71);
			final int found=index.topNeighbors(member, limit, floor, ids, hits, work);
			require(found==Math.min(limit, expected.size()), "Wrong result count for member "+member);
			for(int i=0; i<found; i++){
				final int id=expected.get(i);
				require(ids[i]==id && hits[i]==counts[id], "Wrong neighbor or tie order at position "+i);
			}
			for(int i=found; i<ids.length; i++){require(ids[i]==-33 && hits[i]==-71, "Changed unused output slot");}
			if(limit==0 || rows.length<2 || floor>index.width()){visited=0;}
			require(work.postingsVisited()==visited, "Incorrect posting visits");
			rankings++;
		}

		final Workspace work=new Workspace();
		final int[] ids=new int[12], hits=new int[12];
		int rankings, pairs;
	}
}
