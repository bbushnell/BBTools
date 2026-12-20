package clade;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import tax.TaxNode;
import tax.TaxTree;

/** Positive rank assignments for structured output and alternative eligibility. */
final class QuickCladeTaxonomy {

	QuickCladeTaxonomy(Clade ref, TaxTree tree){
		final TaxNode node=tree==null || ref.taxID<=0 ? null : tree.getNode(ref.taxID, true);
		if(node!=null){
			for(TaxNode parent=node; parent!=null; parent=tree.getNode(parent.pid, true)){
				final int rank=parent.level;
				if(rank>=TaxTree.SUBSPECIES && rank<=TaxTree.DOMAIN &&
						parent.levelExtended==TaxTree.levelToExtended(rank) && named(parent.name) && nodes[rank]==null){
					nodes[rank]=parent;
				}
				if(parent.pid==parent.id){break;}
			}
		}

		final String text=ref.lineage!=null ? ref.lineage : node==null ? null : Clade.lineage(node.id, tree).toString();
		if(named(text) && !text.equals("NA")){
			final boolean[] ambiguous=new boolean[TaxTree.DOMAIN+1];
			for(String token : text.split(";")){
				if(token.isEmpty()){continue;}
				final int separator=token.indexOf("__");
				final String label=separator<0 ? null : token.substring(0, separator);
				final String name=separator<0 ? token : token.substring(separator+2);
				final int rank=level(label);
				final String rankName=rank>=0 ? TaxTree.levelToString(rank) : "st".equals(label) ? "strain" : label;
				final TaxNode matched=rank<0 ? null : nodes[rank];
				final int id=matched!=null && matched.name.equals(name) ? matched.id : -1;
				lineage.add(new QuickCladeResult.Taxon(rankName, name, id));
				if(rank<0 || !named(name) || ambiguous[rank]){continue;}
				if(rank!=TaxTree.SUBSPECIES && cached[rank]!=null && !cached[rank].name.equals(name)){
					ambiguous[rank]=true;
					cached[rank]=null;
				}else{
					cached[rank]=new QuickCladeResult.Taxon(rankName, name, id);
				}
			}
		}
		for(int rank=TaxTree.SUBSPECIES; rank<=TaxTree.DOMAIN; rank++){
			final String name=TaxTree.levelToString(rank);
			final TaxNode ranked=nodes[rank];
			assigned[rank]=node==null ? cached[rank] : ranked==null ? null :
					new QuickCladeResult.Taxon(name, ranked.name, ranked.id);
			ranks.put(name, assigned[rank]);
		}
	}

	/** Low six bits prove divergence; the next six indicate unresolved rank relationships. */
	int relation(QuickCladeTaxonomy other){
		int result=0;
		for(int rank=TaxTree.SPECIES; rank<=TaxTree.PHYLUM; rank++){
			final int bit=1<<(rank-TaxTree.SPECIES);
			if(assigned[rank]==null || other.assigned[rank]==null){
				result|=bit<<RANKS;
			}else if(nodes[rank]!=null && other.nodes[rank]!=null){
				if(nodes[rank].id!=other.nodes[rank].id){result|=bit;}
			}else{
				boolean divergence=false, sharedAncestor=false, incomplete=false;
				for(int level=rank; level<=TaxTree.DOMAIN; level++){
					final QuickCladeResult.Taxon a=assigned[level], b=other.assigned[level];
					if(a!=null && b!=null){
						if(!a.name.equals(b.name)){divergence=true; break;}
						if(level>rank){sharedAncestor=true;}
					}else if(a!=b){incomplete=true;}
				}
				if(divergence){result|=bit;}
				else if(!sharedAncestor || incomplete){result|=bit<<RANKS;}
			}
		}
		return result;
	}

	/** Broadest rank with conflicting assigned taxa. Missing assignments are inconclusive. */
	int broadestDifference(QuickCladeTaxonomy other){
		for(int rank=TaxTree.DOMAIN; rank>=TaxTree.SUBSPECIES; rank--){
			final QuickCladeResult.Taxon a=assigned[rank], b=other.assigned[rank];
			if(a!=null && b!=null){
				final boolean different=a.taxId>0 && b.taxId>0 ? a.taxId!=b.taxId : !a.name.equals(b.name);
				if(different){return rank;}
			}
		}
		return TaxTree.NO_RANK;
	}

	boolean assigned(int rank){return assigned[rank]!=null;}

	private static boolean named(String s){return s!=null && !s.isEmpty();}

	private static int level(String label){
		if(label==null){return -1;}
		switch(label){
			case "ss": return TaxTree.SUBSPECIES;
			case "s": return TaxTree.SPECIES;
			case "g": return TaxTree.GENUS;
			case "f": return TaxTree.FAMILY;
			case "o": return TaxTree.ORDER;
			case "c": return TaxTree.CLASS;
			case "p": return TaxTree.PHYLUM;
			case "k": return TaxTree.KINGDOM;
			case "sk": return TaxTree.SUPERKINGDOM;
			case "d": return TaxTree.DOMAIN;
			default: return -1;
		}
	}

	final List<QuickCladeResult.Taxon> lineage=new ArrayList<>();
	final Map<String, QuickCladeResult.Taxon> ranks=new LinkedHashMap<>();
	private final TaxNode[] nodes=new TaxNode[TaxTree.DOMAIN+1];
	private final QuickCladeResult.Taxon[] cached=new QuickCladeResult.Taxon[TaxTree.DOMAIN+1];
	private final QuickCladeResult.Taxon[] assigned=new QuickCladeResult.Taxon[TaxTree.DOMAIN+1];
	private static final int RANKS=TaxTree.PHYLUM-TaxTree.SPECIES+1;
}

