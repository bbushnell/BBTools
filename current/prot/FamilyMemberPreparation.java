package prot;

import java.util.Arrays;

import ddl.DDLFamilyProfiles;
import ddl.DDLKeyTieBreak;
import ddl.DDLPentamerBlacklist;
import ddl.ProteinKmerGeometry;
import ddl.ProteinPositionMode;
import structures.ByteBuilder;

/** Prepares one family's member-derived payload without intermediate files or negative calibration.
 * A worker is single-threaded; parallel callers each own one worker. Members must be supplied in
 * canonical order and remain unchanged during the call. Results retain no member arrays or worker scratch.
 * @author Keqing
 */
public final class FamilyMemberPreparation{

	public FamilyMemberPreparation(int partitions_, int overlap_, DDLPentamerBlacklist blacklist_,
			FamilyCalibration.MemberRetention retention_){
		this(partitions_, overlap_, blacklist_, retention_, false);
	}

	public FamilyMemberPreparation(int partitions_, int overlap_, DDLPentamerBlacklist blacklist_,
			FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_){
		this(ProteinKmerGeometry.exact(5), partitions_, overlap_, blacklist_, retention_, retainProfileRows_);
	}

	public FamilyMemberPreparation(ProteinKmerGeometry geometry_, int partitions_, int overlap_,
			DDLPentamerBlacklist blacklist_, FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_){
		this(geometry_, partitions_, overlap_, blacklist_, retention_, retainProfileRows_, MemberLengthRange.LEGACY);
	}

	public FamilyMemberPreparation(ProteinKmerGeometry geometry_, int partitions_, int overlap_,
			DDLPentamerBlacklist blacklist_, FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_, MemberLengthRange memberRange_){
		this(geometry_, partitions_, overlap_, blacklist_, retention_, retainProfileRows_, memberRange_, ProteinPositionMode.FIXED);
	}

	/** One coordinate rule governs every retained member; the plain reference row is also retained. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_, int partitions_, int overlap_,
			DDLPentamerBlacklist blacklist_, FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_,
			MemberLengthRange memberRange_, ProteinPositionMode positionMode_){
		this(geometry_, partitions_, overlap_, blacklist_, retention_, retainProfileRows_, memberRange_, positionMode_, FamilyAlignmentMetric.LEGACY);
	}

	/** Explicit metric selection requires matching negative calibration and export before publication. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_, int partitions_, int overlap_,
			DDLPentamerBlacklist blacklist_, FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_,
			MemberLengthRange memberRange_, ProteinPositionMode positionMode_, FamilyAlignmentMetric alignmentMetric_){
		this(geometry_, partitions_, overlap_, blacklist_, retention_, retainProfileRows_, memberRange_, positionMode_, alignmentMetric_, 1024);
	}

	/** Explicit width applies before member voting; folding an already merged profile would change its modal keys. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_, int partitions_, int overlap_,
			DDLPentamerBlacklist blacklist_, FamilyCalibration.MemberRetention retention_, boolean retainProfileRows_,
			MemberLengthRange memberRange_, ProteinPositionMode positionMode_, FamilyAlignmentMetric alignmentMetric_, int width_){
		this(geometry_,partitions_,overlap_,blacklist_,retention_,retainProfileRows_,memberRange_,positionMode_,alignmentMetric_,width_,null);
	}

	/** Only the selected positional row uses this context; scalar/alignment measurements are unchanged. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_,int partitions_,int overlap_,
			DDLPentamerBlacklist blacklist_,FamilyCalibration.MemberRetention retention_,boolean retainProfileRows_,
			MemberLengthRange memberRange_,ProteinPositionMode positionMode_,FamilyAlignmentMetric alignmentMetric_,int width_,
			DDLKeyTieBreak.PolicyContext keyPolicy_){
		this(geometry_,partitions_,overlap_,blacklist_,retention_,retainProfileRows_,memberRange_,positionMode_,
			alignmentMetric_,width_,keyPolicy_,false);
	}

	/** Exclusion changes only selection from the existing member votes, never their population.
	 * Brian, December2,2026: suppression is allowed only with an enabled second
	 * lookup sketch containing consensus keys. Single-sketch defaults remain unsuppressed. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_,int partitions_,int overlap_,
			DDLPentamerBlacklist blacklist_,FamilyCalibration.MemberRetention retention_,boolean retainProfileRows_,
			MemberLengthRange memberRange_,ProteinPositionMode positionMode_,FamilyAlignmentMetric alignmentMetric_,int width_,
			DDLKeyTieBreak.PolicyContext keyPolicy_,boolean suppressConsensus_){
		this(geometry_,partitions_,overlap_,blacklist_,retention_,retainProfileRows_,memberRange_,positionMode_,
			alignmentMetric_,width_,keyPolicy_,suppressConsensus_,1000);
	}

	/** Explicit reference capacity is independent of original-member and runtime-query bounds. */
	public FamilyMemberPreparation(ProteinKmerGeometry geometry_,int partitions_,int overlap_,
			DDLPentamerBlacklist blacklist_,FamilyCalibration.MemberRetention retention_,boolean retainProfileRows_,
			MemberLengthRange memberRange_,ProteinPositionMode positionMode_,FamilyAlignmentMetric alignmentMetric_,int width_,
			DDLKeyTieBreak.PolicyContext keyPolicy_,boolean suppressConsensus_,int maxReferenceAa_){
		require(DDLFamilyProfiles.validProfileWidth(width_), "Member preparation requires power-of-two width128.."+DDLFamilyProfiles.MAX_BUCKETS);
		require(maxReferenceAa_>0 && maxReferenceAa_<=Integer.MAX_VALUE-8,
			"Consensus capacity must be positive and fit its byte array");
		maxReferenceAa=maxReferenceAa_;
		width=width_; sketch=new char[width];
		require(alignmentMetric_!=null, "Member preparation must name the alignment contract used by its lower gates");
		alignmentMetric=alignmentMetric_;
		alignmentWorker=alignmentMetric.same(FamilyAlignmentMetric.LEGACY) ? null : alignmentMetric.newWorker();
		require(memberRange_!=null, "Member preparation requires an explicit length contract");
		require(positionMode_!=null, "Member preparation requires an explicit position mode");
		memberRange=memberRange_;
		memberLengths=new int[memberRange.max+1];
		buffers=new FamilyCalibration.Buffers(memberRange);
		positionMode=positionMode_;
		if(geometry_==null){throw new IllegalArgumentException("Member preparation requires a protein k-mer geometry");}
		if(positionMode.positional()){DDLFamilyProfiles.validatePositionalLayout(partitions_, overlap_, geometry_,positionMode_);}
		require(retention_!=null, "Member preparation requires an explicit lower-retention policy");
		geometry=geometry_; partitions=partitions_; overlap=overlap_; blacklist=ddl.ProteinBlacklistPolicy.resolve(geometry_,blacklist_); retention=retention_;
		FamilyBlacklistBinding.validateGeometry(blacklist,geometry);
		blacklistSha80=blacklist==null ? "none" : blacklist.sha80();
		retainProfileRows=retainProfileRows_;
		keyPolicy=keyPolicy_==null && suppressConsensus_ ? new DDLKeyTieBreak.PolicyContext(
			DDLKeyTieBreak.Policy.SMALLEST,null,width,geometry,0,positionMode,partitions,overlap,
			blacklist==null ? null : blacklist.sha80(),null) : keyPolicy_;
		require(!suppressConsensus_ || keyPolicy.consensusMemberBonus==0,
			"Retained consensus exclusion requires zero consensus bonus");
		suppressConsensus=suppressConsensus_;
		excludedConsensus=suppressConsensus ? new char[width] : null;
		if(keyPolicy!=null){
			keyPolicy.requireGeometry(width,geometry,0,positionMode,partitions,overlap,blacklist==null ? null : blacklist.sha80());
			require(positionMode.positional() || keyPolicy.consensusMemberBonus==0,
				"Position-free preparation supports tie policies but not a positive consensus member bonus");
		}
		keyScratch=keyPolicy==null ? null : new DDLKeyTieBreak.Workspace(width);
		// Consensus membership uses the same stored-key layout as the member geometry.
		// Enumeration rejects a legacy/compact mismatch before registering any keys.
		consensusKeys=keyPolicy!=null && (keyPolicy.policy.needsConsensusMembership() || keyPolicy.consensusMemberBonus>0) ?
			new DDLKeyTieBreak.KeySet(width,geometry.keyLayout()) : null;
	}

	/** Two in-memory passes preserve scalar order and score every member against the complete dimer aggregate.
	 * Members obey their configured range (default100..200); consensus capacity defaults to1000.
	 * Empty families have no fitted payload and are explicit through members==0 and null payload fields.
	 */
	public Prepared prepare(int rank, String id, byte[][] members, byte[] consensus){
		return (Prepared)prepare(rank,id,members,consensus,true);
	}

	/** Member-only structure, without alignment, score arrays or fitted-cutoff claims.
	 * The same voting order and consensus exclusion serve calibrated preparation.
	 * Supported ambiguous residues retain their positions and full member length;
	 * native sketches/spectra break words there and scalars use known residues.
	 * Every member must still have all five scalars defined; nothing is imputed. */
	public Structural prepareStructural(int rank,String id,byte[][] members,byte[] consensus){
		return prepare(rank,id,members,consensus,false);
	}

	private Structural prepare(int rank,String id,byte[][] members,byte[] consensus,boolean fit){
		require(rank>=0 && id!=null && id.matches("[A-Za-z0-9_.-]+") && members!=null,
			"Member preparation requires a canonical family identity and member array");
		require(consensus!=null && consensus.length>0 && consensus.length<=maxReferenceAa,
			"Fixed consensus must contain1.."+maxReferenceAa+" residues");
		Arrays.fill(memberLengths,0);
		final int n=members.length;
		if(n==0){
			// members==0 is the absence state; private inactive metadata storage is never read.
			if(!fit){return new Structural(rank,id,0,0,0,null,null,null,null,null,null,null,null,
				geometry.profileGeometryName(),partitions,overlap,blacklistSha80,positionMode,width,blacklist,
				suppressConsensus,0,0,0,0,0,0,0);}
			return new Prepared(rank, id, 0, 0, 0, null, null, null, null, null, null, null, null, null, geometry.profileGeometryName(), partitions, overlap, blacklistSha80, positionMode, alignmentMetric, null, null, width, blacklist,suppressConsensus,0,0,0,0,0,0,0);
		}
		final ProteinSequence reference=new ProteinSequence(id, consensus);
		require(reference.length()==consensus.length, "Prepared consensus must not contain a terminal stop marker");
		final DDLFamilyProfiles.Profile votes=new DDLFamilyProfiles.Profile(width);
		final ProteinSpectrum.Spectrum spectrum=new ProteinSpectrum.Spectrum(2);
		final FamilyMemberScalars.Moments moments=new FamilyMemberScalars.Moments(1);
		long residues=0, words=0;
		for(byte[] member:members){
			if(member==null || !memberRange.contains(member.length)){
				throw new IllegalArgumentException("Original member length must be in "+memberRange+": "+id);
			}
			final int valid=ConsensusScalars.computeScalars(member, member.length, scalars, 0, scalarMask);
			// MemberInputs permits B/Z/J/X. Reuse its alphabet check for direct structural
			// callers too; ConsensusScalars already excludes unknowns from scalar denominators.
			if(!fit && valid!=member.length){buffers.validate(member);}
			require(valid>0 && (!fit || valid==member.length) && scalarMask[0]==ConsensusScalars.ALL_DEFINED,
				"Member statistics require five defined scalars over known residues; fitted members also require canonical amino acids: "+
				id+" length="+member.length+" valid="+valid+" scalarMask="+scalarMask[0]+" fitted="+fit);
			memberLengths[member.length]=Math.addExact(memberLengths[member.length],1);
			moments.add(0, scalars); spectrum.add(member);
			residues=Math.addExact(residues, member.length);
			words=Math.addExact(words, DDLFamilyProfiles.sketch(member, geometry, 0, sketch, blacklist)); votes.add(sketch);
		}
		spectrum.validate();
		require(spectrum.records==n && moments.n[0]==n && spectrum.residues==residues, "Every member must contribute to the same family population");
		final ProfileRow plain=modal(votes, n, false);
		votes.clear();
		final double norm=ProteinSpectrum.norm(spectrum);
		final double[][] scores=fit ? new double[3][n] : null;
		final int[] alignmentCounts=fit ? new int[ALIGNMENT_STATES] : null;
		int measured=0;
		long positionalWords=0;
		for(int i=0; i<n; i++){
			final byte[] member=members[i];
			positionalWords=Math.addExact(positionalWords, positionMode.positional() ?
				DDLFamilyProfiles.sketchPositional(member, geometry, 0, partitions, overlap, positionMode, sketch, blacklist) :
				DDLFamilyProfiles.sketch(member, geometry, 0, sketch, blacklist));
			votes.add(sketch);
			if(!fit){continue;}
			querySpectrum.clear(); querySpectrum.add(member);
			final ProteinSequence query=buffers.encode(member);
			if(alignmentWorker==null){
				// Keep the historical arithmetic and full-member score arrays byte-compatible.
				FamilyCalibration.measure(query, querySpectrum, reference, spectrum, norm, metrics);
				scores[0][i]=metrics.cosine; scores[1][measured]=metrics.identityPct; scores[2][measured++]=metrics.blosum;
				alignmentCounts[FamilyAlignmentMetric.State.MEASURED.ordinal()]++;
			}else{
				final double cosine=ProteinSpectrum.cosine(querySpectrum, spectrum, ProteinSpectrum.norm(querySpectrum), norm);
				require(Double.isFinite(cosine) && cosine>=0 && cosine<=1, "Member cosine remains a measured full-sequence metric");
				scores[0][i]=cosine;
				alignmentWorker.measure(query, reference, ProteinSearcher.selfScore(query), alignment);
				alignmentCounts[alignment.state.ordinal()]++;
				if(alignment.measured()){
					scores[1][measured]=alignment.identityPct(); scores[2][measured++]=alignment.blosum();
				}
			}
		}
		require(positionalWords==words, "Plain and positional profiles must count the same original valid K5 windows");
		final ProfileRow positional=modal(votes, n, retainProfileRows);
		if(keyPolicy!=null){
			if(consensusKeys!=null){
				DDLFamilyProfiles.enumerateKeysEncoded(reference.enc,geometry,0,positionMode,partitions,overlap,blacklist,consensusKeys);
			}
			final boolean hash=keyPolicy.policy.needsFamilySeed();
			if(suppressConsensus){
				if(positionMode.positional()){
					DDLFamilyProfiles.sketchPositional(consensus,geometry,0,partitions,overlap,positionMode,excludedConsensus,blacklist);
				}else{DDLFamilyProfiles.sketch(consensus,geometry,0,excludedConsensus,blacklist);}
			}
			votes.writePackedValues(keyPolicy,hash ? DDLKeyTieBreak.familySeed(id) : 0,consensusKeys,keyScratch,null,
				excludedConsensus,positional.values);
			if((suppressConsensus || keyPolicy.consensusMemberBonus>0) && positional.support!=null){
				for(int bucket=0;bucket<width;bucket++){
					final int key=positional.values[bucket];
					positional.support[bucket]=key==0 ? 0 : votes.memberSupport(bucket,key);
				}
			}
		}
		final FamilyCalibration.Quantile[] lower=fit && alignmentWorker==null ? FamilyCalibration.memberCutoffs(scores, retention, null) : null;
		final FamilyCalibration.MemberCutoff[] measuredLower=!fit || alignmentWorker==null ? null :
			FamilyCalibration.measuredMemberCutoffs(scores, new int[]{n, measured, measured}, n, retention);
		final double[] statistics=new double[20]; moments.exportStatistics(0, statistics, decimal);
		final double median=FamilyHeuristicMetadata.lengthQuantile(memberLengths,n,50,memberRange);
		final double p10=FamilyHeuristicMetadata.lengthQuantile(memberLengths,n,10,memberRange);
		final double p90=FamilyHeuristicMetadata.lengthQuantile(memberLengths,n,90,memberRange);
		int under200=0;
		for(int length=memberRange.min;length<=Math.min(199,memberRange.max);length++){
			under200=Math.addExact(under200,memberLengths[length]);
		}
		final double rankingKd=FamilyHeuristicMetadata.rankingHydrophobicity(moments.mean[ConsensusScalars.HYDRO],decimal);
		if(!fit){return new Structural(rank,id,n,residues,words,Arrays.copyOf(consensus,consensus.length),reference,
			plain.values,positional.values,positional.support,positional.occupancy,spectrum,statistics,
			geometry.profileGeometryName(),partitions,overlap,blacklistSha80,positionMode,width,blacklist,suppressConsensus,
			suppressConsensus ? DDLFamilyProfiles.consensusKeyCount(excludedConsensus) : 0,
			suppressConsensus ? DDLFamilyProfiles.consensusKeySignatureV1(excludedConsensus) : 0,
			median,rankingKd,p10,p90,under200);}
		return new Prepared(rank, id, n, residues, words, Arrays.copyOf(consensus, consensus.length), reference,
			plain.values, positional.values, positional.support, positional.occupancy, spectrum, lower, statistics, geometry.profileGeometryName(), partitions, overlap, blacklistSha80, positionMode,
			alignmentMetric, measuredLower, alignmentCounts, width, blacklist,suppressConsensus,
			suppressConsensus ? DDLFamilyProfiles.consensusKeyCount(excludedConsensus) : 0,
			suppressConsensus ? DDLFamilyProfiles.consensusKeySignatureV1(excludedConsensus) : 0,median,rankingKd,p10,p90,under200);
	}

	private ProfileRow modal(DDLFamilyProfiles.Profile votes, int members, boolean retain){
		require(votes.members()==members && votes.buckets()==width,
			"Modal votes must include every original member exactly once at the worker's declared width");
		final char[] values=new char[width];
		final int[] support=retain ? new int[width] : null, occupancy=retain ? new int[width] : null;
		for(int i=0; i<values.length; i++){
			values[i]=votes.value(i, false);
			if(retain){support[i]=votes.votes(i, false); occupancy[i]=votes.occupied(i);}
		}
		return new ProfileRow(values, support, occupancy);
	}

	/** Detached member structure, with no alignment measurement or fitted-cutoff claim.
	 * Arrays are transferred read-only; the fitted subtype reuses them without copying.
	 * The private constructor prevents external subclasses from weakening this contract. */
	public static class Structural{
		private Structural(int rank_, String id_, int members_, long residues_, long words_, byte[] raw_, ProteinSequence consensus_,
				char[] plain_, char[] positional_, int[] positionalSupport_, int[] positionalOccupancy_, ProteinSpectrum.Spectrum spectrum_,
				double[] statistics_, String geometry_, int partitions_, int overlap_, String blacklistSha80_,
				ProteinPositionMode positionMode_, int width_, DDLPentamerBlacklist blacklist_,
				boolean consensusSuppressed_,int consensusKeyCount_,long consensusKeySignatureV1_,
				final double memberLengthMedian_,final double rankingHydrophobicity_,
				final double memberLengthP10_,final double memberLengthP90_,final int membersUnder200_){
			assert(DDLFamilyProfiles.validProfileWidth(width_)) : "Prepared profile width must fit the validated member-sketch/index range";
			assert(members_==0 ? plain_==null && positional_==null :
				plain_!=null && positional_!=null && plain_.length==width_ && positional_.length==width_) :
				"Downstream calibration requires both modal profiles at the declared width, or neither for an empty family";
			assert(members_==0 ? spectrum_==null && statistics_==null :
				spectrum_!=null && statistics_!=null && statistics_.length==20) :
				"Structural rows retain measured member spectrum/statistics or an explicit empty family";
			assert((positionalSupport_==null)==(positionalOccupancy_==null)) :
				"Positional DDL profile rows require real support and occupancy arrays or neither";
			assert(positionalSupport_==null || positionalSupport_.length==width_ && positionalOccupancy_.length==width_) :
				"Serialized modal support and occupancy must cover exactly the declared profile width";
			rank=rank_; id=id_; members=members_; residues=residues_; validWords=words_; consensusRaw=raw_; consensus=consensus_;
			plain=plain_; positional=positional_; positionalSupport=positionalSupport_; positionalOccupancy=positionalOccupancy_;
			spectrum=spectrum_; statistics=statistics_;
			geometry=geometry_; partitions=partitions_; overlap=overlap_; blacklistSha80=blacklistSha80_;
			blacklist=blacklist_;
			require(blacklistSha80.equals(blacklist==null ? "none" : blacklist.sha80()),
				"Prepared profile identity must describe the filter instance used for member sketches");
			positionMode=positionMode_;
			width=width_;
			consensusSuppressed=consensusSuppressed_;consensusKeyCount=consensusKeyCount_;
			consensusKeySignatureV1=consensusKeySignatureV1_;
			memberLengthMedian=memberLengthMedian_;rankingHydrophobicity=rankingHydrophobicity_;
			memberLengthP10=memberLengthP10_;memberLengthP90=memberLengthP90_;membersUnder200=membersUnder200_;
		}

		/** Empty physical families have no measured member-length median. */
		public double memberLengthMedian(){
			require(members>0,"An empty family has no measured member-length median");
			return memberLengthMedian;
		}
		/** Same member order as preparation; exact hydro-table parity is the one-b00 scope. */
		public double rankingHydrophobicity(){
			require(members>0,"An empty family has no measured ranking hydrophobicity");
			return rankingHydrophobicity;
		}
		/** Existing nearest-rank census deciles; absent for empty physical rows. */
		public double memberLengthP10(){require(members>0,"An empty family has no measured lower decile");return memberLengthP10;}
		public double memberLengthP90(){require(members>0,"An empty family has no measured upper decile");return memberLengthP90;}
		/** Strict length&lt;200 census; an empty population has a real count of zero. */
		public int membersUnder200(){return membersUnder200;}
		private final double memberLengthMedian,rankingHydrophobicity,memberLengthP10,memberLengthP90;
		private final int membersUnder200;

		/** Appends the selected replacement-profile row without clearing; false for empty families.
		 * The historical method name also covers the explicit position-free control.
		 */
		public boolean appendPositionalProfile(ByteBuilder line){
			if(members==0){return false;}
			require(positional!=null && positionalSupport!=null && positionalOccupancy!=null,
				"Positional profile output requires opt-in support and occupancy retention");
			line.append("tail\t").append(id).tab().append(width).tab().append(members).tab().append(residues).tab().append(validWords).append("\tnonempty");
			append(line, positional); append(line, positionalSupport); append(line, positionalOccupancy);
			if(consensusSuppressed){line.tab().append(consensusKeyCount).tab().append(Long.toHexString(consensusKeySignatureV1));}
			return true;
		}

		/** Resident loading checks the same retained-consensus binding as file-backed loading.
		 * The caller reuses one width-sized scratch row across the existing roster loop.
		 */
		public void verifyConsensusBinding(FamilyReference family,ProteinKmerGeometry geometry_,
				ProteinPositionMode mode,int partitions_,int overlap_,char[] scratch){
			if(!consensusSuppressed || members==0){return;}
			require(family!=null && rank==family.rank && id.equals(family.id) && family.consensusRaw!=null &&
				geometry_!=null && geometry.equals(geometry_.profileGeometryName()) && positionMode==mode &&
				partitions==partitions_ && overlap==overlap_ && scratch!=null && scratch.length==width &&
				scratch!=plain && scratch!=positional && scratch!=family.ddl,
				"Resident consensus binding requires matching family/geometry and independent width-sized scratch: "+id);
			if(mode.positional()){
				DDLFamilyProfiles.sketchPositional(family.consensusRaw,geometry_,0,partitions_,overlap_,mode,scratch,blacklist);
			}else{DDLFamilyProfiles.sketch(family.consensusRaw,geometry_,0,scratch,blacklist);}
			require(consensusKeyCount==DDLFamilyProfiles.consensusKeyCount(scratch) &&
				consensusKeySignatureV1==DDLFamilyProfiles.consensusKeySignatureV1(scratch),
				"Prepared member profile no longer matches the runtime retained consensus: "+id);
		}

		/** A direct resident handoff shares the object; only measured legacy reloads may use an equivalent instance. */
		public void verifyBlacklist(DDLPentamerBlacklist expected,boolean direct){
			if(blacklist==expected){return;}
			require(!direct && blacklist!=null && expected!=null && !expected.sha80().equals("unmeasured") &&
				blacklistSha80.equals(expected.sha80()) && blacklist.wordLength()==expected.wordLength() &&
				blacklist.matchMode()==expected.matchMode() && blacklist.size()==expected.size() &&
				blacklist.provenance().equals(expected.provenance()),
				"Prepared members and resident queries must share the same unmeasured filter object: "+id);
		}

		public final int rank, members;
		public final String id;
		/** Both modal rows share this geometry and blacklist; only the positional row uses the layout. */
		public final String geometry, blacklistSha80;
		/** Shared immutable filter; an unmeasured label cannot identify its word set. */
		public final DDLPentamerBlacklist blacklist;
		public final ProteinPositionMode positionMode;
		public final int partitions, overlap, width;
		/** Binding exists only when selection excluded the exact retained consensus row. */
		public final boolean consensusSuppressed;
		public final int consensusKeyCount;
		public final long consensusKeySignatureV1;
		public final long residues, validWords;
		public final byte[] consensusRaw;
		public final ProteinSequence consensus;
		/** positional carries the selected replacement layout identified by positionMode. */
		public final char[] plain, positional;
		public final int[] positionalSupport, positionalOccupancy;
		public final ProteinSpectrum.Spectrum spectrum;
		public final double[] statistics;
	}

	/** Fitted preparation retains its original public fields and complete measurement contract.
	 * Inherited structural arrays are the same objects consumed by the resident index. */
	public static final class Prepared extends Structural{
		private Prepared(int rank_,String id_,int members_,long residues_,long words_,byte[] raw_,ProteinSequence consensus_,
				char[] plain_,char[] positional_,int[] positionalSupport_,int[] positionalOccupancy_,ProteinSpectrum.Spectrum spectrum_,
				FamilyCalibration.Quantile[] lower_,double[] statistics_,String geometry_,int partitions_,int overlap_,String blacklistSha80_,
				ProteinPositionMode positionMode_,FamilyAlignmentMetric alignmentMetric_,
				FamilyCalibration.MemberCutoff[] measuredLower_,int[] alignmentCounts_,int width_,DDLPentamerBlacklist blacklist_,
				boolean consensusSuppressed_,int consensusKeyCount_,long consensusKeySignatureV1_,
				final double memberLengthMedian_,final double rankingHydrophobicity_,
				final double memberLengthP10_,final double memberLengthP90_,final int membersUnder200_){
			super(rank_,id_,members_,residues_,words_,raw_,consensus_,plain_,positional_,positionalSupport_,positionalOccupancy_,
				spectrum_,statistics_,geometry_,partitions_,overlap_,blacklistSha80_,positionMode_,width_,blacklist_,
				consensusSuppressed_,consensusKeyCount_,consensusKeySignatureV1_,memberLengthMedian_,rankingHydrophobicity_,
				memberLengthP10_,memberLengthP90_,membersUnder200_);
			assert(alignmentMetric_!=null) : "Prepared gates must retain their exact metric descriptor";
			assert(members_==0 ? lower_==null && measuredLower_==null :
				alignmentMetric_.same(FamilyAlignmentMetric.LEGACY) ? lower_!=null && lower_.length==3 && measuredLower_==null :
				lower_==null && measuredLower_!=null && measuredLower_.length==3) :
				"Downstream calibration needs real fitted cutoffs or an explicit empty family";
			if(members_>0){
				require(alignmentCounts_!=null && alignmentCounts_.length==ALIGNMENT_STATES,
					"Each original member needs exactly one explicit alignment outcome");
				int total=0;for(int count:alignmentCounts_){require(count>=0,"Alignment outcome counts cannot be negative");total=Math.addExact(total,count);}
				require(total==members_,"Alignment outcomes must conserve the full member population");
			}
			lower=lower_;measuredLower=measuredLower_;alignmentMetric=alignmentMetric_;alignmentCounts=alignmentCounts_;
		}
		public final FamilyCalibration.Quantile[] lower;
		/** Explicit metrics retain assigned/failed counts and unavailable fitted-cutoff state. */
		public final FamilyCalibration.MemberCutoff[] measuredLower;
		public final FamilyAlignmentMetric alignmentMetric;
		/** Counts by alignment-state ordinal; null only for a zero-member family. */
		public final int[] alignmentCounts;
	}

	private static void append(ByteBuilder line, char[] values){
		line.tab(); for(int i=0; i<values.length; i++){if(i>0){line.append(',');} line.append((int)values[i]);}
	}

	private static void append(ByteBuilder line, int[] values){
		line.tab(); for(int i=0; i<values.length; i++){if(i>0){line.append(',');} line.append(values[i]);}
	}

	private static final class ProfileRow{
		private ProfileRow(char[] values_, int[] support_, int[] occupancy_){
			values=values_; support=support_; occupancy=occupancy_;
		}
		final char[] values;
		final int[] support, occupancy;
	}

	private static void require(boolean condition, String reason){if(!condition){throw new IllegalArgumentException(reason);}}
	private final DDLKeyTieBreak.PolicyContext keyPolicy;
	private final DDLKeyTieBreak.Workspace keyScratch;
	private final DDLKeyTieBreak.KeySet consensusKeys;
	private final ProteinKmerGeometry geometry;
	private final ProteinPositionMode positionMode;
	private final MemberLengthRange memberRange;
	private final int partitions, overlap, width,maxReferenceAa;
	private final DDLPentamerBlacklist blacklist;
	private final String blacklistSha80;
	private final FamilyCalibration.MemberRetention retention;
	private final FamilyAlignmentMetric alignmentMetric;
	private final FamilyAlignmentMetric.Worker alignmentWorker;
	private final FamilyAlignmentMetric.Observation alignment=new FamilyAlignmentMetric.Observation();
	private final boolean retainProfileRows;
	private final boolean suppressConsensus;
	private final char[] excludedConsensus;
	private final FamilyCalibration.Buffers buffers;
	private final ProteinSpectrum.Spectrum querySpectrum=new ProteinSpectrum.Spectrum(2);
	private final FamilyCalibration.Metrics metrics=new FamilyCalibration.Metrics();
	private final char[] sketch;
	private final double[] scalars=new double[5];
	private final int[] scalarMask=new int[1];
	private final int[] memberLengths;
	private final ByteBuilder decimal=new ByteBuilder();
	private static final int ALIGNMENT_STATES=FamilyAlignmentMetric.State.values().length;
}
