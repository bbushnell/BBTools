package prot;

import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;

/**
 * Versioned identities of a decoded immutable reference model and its live numbering.
 * This is not a file checksum, training-membership proof or runtime-policy identity.
 * No paths, caller overrides or supplementary member-statistics tables enter either token.
 * Arrays are borrowed only during construction; the result retains two immutable strings.
 *
 * The snapshot identity covers the typed header, physical records and live-to-physical map.
 * The roster identity covers only the ordered live family IDs.
 * @author Fischl
 */
public final class FamilyReferenceSnapshot{

	private FamilyReferenceSnapshot(final String snapshot, final String roster){
		snapshotIdentity=snapshot;
		rosterIdentity=roster;
	}

	public String snapshotIdentity(){return snapshotIdentity;}
	public String rosterIdentity(){return rosterIdentity;}

	/** Computes identities from the loader's typed header, physical records and live map.
	 * Call once on demand at package load, before caller overrides, never per worker or output row.
	 * Inputs obey FamilyReference's transferred-immutable-array contract. Empty physical entries
	 * participate in the model token but never consume a live ordinal. This checks map/census/width
	 * concordance; the original loader remains responsible for complete package validation.
	 */
	public static FamilyReferenceSnapshot fromReferences(final FamilyReferenceCodec.Header header,
			final FamilyReference[] physical, final int[] liveToPhysical){
		require(header!=null && physical!=null && liveToPhysical!=null,
			"Snapshot identity requires an actual decoded header, reference roster and live map");
		require(header.totalFamilies==physical.length && header.liveFamilies==liveToPhysical.length,
			"Snapshot census must match the loader's physical and live rosters");
		final Encoder model=new Encoder(), roster=new Encoder();
		model.text(SNAPSHOT_DOMAIN);
		writeHeader(model, header);
		model.text("physical-references");
		model.integer(physical.length);
		int live=0;
		for(int slot=0; slot<physical.length; slot++){
			final FamilyReference family=physical[slot];
			if(family==null){throw new IllegalArgumentException("Snapshot physical roster contains a missing family at slot "+slot);}
			if(family.members>0){
				if(live>=liveToPhysical.length || liveToPhysical[live]!=slot){
					throw new IllegalArgumentException("Snapshot live ordinals must follow the actual nonempty physical roster at slot "+slot);
				}
				if(family.ddl.length!=header.width || family.spectrum.length!=header.spectrumWidth){
					throw new IllegalArgumentException("Snapshot payload dimensions differ from their typed header at slot "+slot);
				}
				live++;
			}
			writeFamily(model, family);
		}
		require(live==liveToPhysical.length && physical.length-live==header.emptyFamilies,
			"Snapshot live map must contain every nonempty family exactly once");
		model.text("ordered-live-map");
		model.integer(live);
		roster.text(ROSTER_DOMAIN);
		roster.integer(live);
		for(int ordinal=0; ordinal<live; ordinal++){
			final int slot=liveToPhysical[ordinal];
			final String id=physical[slot].id;
			model.integer(ordinal);
			model.integer(slot);
			model.text(id);
			roster.integer(ordinal);
			roster.text(id);
		}
		return new FamilyReferenceSnapshot(SNAPSHOT_DOMAIN+":"+model.finish(), ROSTER_DOMAIN+":"+roster.finish());
	}

	/**
	 * V1 field order is fixed here. Numeric values use big-endian integers/raw IEEE bits.
	 * Header schema/formula/encoding, geometry, census, scalar policy and calibrated score identity
	 * are semantic loaded-model fields. Effective SearchConfig policy is deliberately absent.
	 * The calibrated scoring definition comes from the decoded header before any caller overrides.
	 */
	private static void writeHeader(final Encoder out, final FamilyReferenceCodec.Header h){
		assert(h.alignmentMetric!=null) : "Reference header construction must bind the calibration metric";
		out.text("reference-header");
		out.text(h.schema);
		out.text(h.formulaVersion);
		out.text(h.spectrumEncoding);
		out.integer(h.k);
		out.integer(h.width);
		out.integer(h.spectrumWidth);
		out.longInteger(h.seed);
		out.integer(h.totalFamilies);
		out.integer(h.liveFamilies);
		out.integer(h.emptyFamilies);
		out.real(h.scalarZ);
		final FamilyAlignmentMetric metric=h.alignmentMetric;
		out.text(metric.mode.label);
		out.integer(metric.minimumSpan);
		out.integer(metric.minimumPaired);
		writeScoring(out, metric.scoring);
	}

	/** Stream actual matrix scores and symbol mapping; no path or large textual matrix copy. */
	private static void writeScoring(final Encoder out, final FamilyAlignmentScoring scoring){
		assert(scoring!=null) : "A typed metric must carry its calibrated matrix and token units";
		out.text("alignment-scoring");
		out.text(scoring.kind.name());
		out.integer(scoring.gap);
		out.text(scoring.identityUnit.label);
		out.text(scoring.spanUnit.label);
		out.text(scoring.ambiguityPolicy.label);
		if(scoring.kind==FamilyAlignmentScoring.Kind.RESIDUE20){
			final ProteinSubstitutionMatrix matrix=scoring.residueMatrix;
			out.text(matrix.name);
			out.integer(matrix.scale);
			out.integer(matrix.linearGap);
			out.integer(20);
			for(byte i=0; i<20; i++){
				for(byte j=0; j<20; j++){out.integer(matrix.score(i, j));}
			}
			// X scores are fixed by ProteinSubstitutionMatrix's scale and residue-X policy.
		}else{
			assert(scoring.kind==FamilyAlignmentScoring.Kind.PODSUM) : "New score kinds require a versioned snapshot serializer";
			final DimerSubstitutionMatrix matrix=scoring.dimerMatrix;
			out.integer(matrix.alphabetSize);
			out.text(matrix.linkage);
			out.text(matrix.metric);
			out.real(matrix.referenceLambda);
			out.integer(DimerSubstitutionMatrix.SYMBOLS);
			for(int i=0; i<DimerSubstitutionMatrix.SYMBOLS; i++){out.integer(matrix.mappedSymbol(i));}
			for(int i=0; i<matrix.alphabetSize; i++){
				for(int j=0; j<matrix.alphabetSize; j++){out.integer(matrix.score(i, j));}
			}
		}
	}

	/** V1 includes every physical record, availability state, raw consensus and numeric payload.
	 * Encoded consensus is validated against raw bytes by FamilyReference. The explicit-state
	 * wire flags describe serialization history, not a second calibration-availability channel.
	 */
	private static void writeFamily(final Encoder out, final FamilyReference family){
		assert(family.alignmentCalibration!=null && family.cosineCalibration!=null) :
			"Reference construction must distinguish unavailable gates from measured zero gates";
		out.text("family-reference");
		out.text(family.id);
		out.integer(family.rank);
		out.longInteger(family.members);
		out.longInteger(family.residues);
		out.longInteger(family.validWords);
		out.integer(family.members>0 ? 1 : 0);
		out.bytes(family.consensusRaw);
		out.characters(family.ddl);
		out.floats(family.spectrum);
		out.floating(family.spectrumNorm);
		out.integer(family.scalarMask);
		out.doubles(family.scalarBounds);
		out.text(family.alignmentCalibration.label);
		out.text(family.cosineCalibration.label);
		out.floating(family.cosineLower);
		out.floating(family.identityLower);
		out.floating(family.blosumLower);
		out.floating(family.cosineAccept);
		out.floating(family.identityUpper);
		out.floating(family.blosumFinal);
	}

	/** Bounded streaming serializer. Strings use UTF-8 with an int32 byte length; null is -1.
	 * Arrays have int32 element counts (null=-1), char elements are unsigned BE16,
	 * and other primitive widths are BE32/BE64. No allocation per field or primitive.
	 */
	private static final class Encoder{
		Encoder(){
			try{digest=MessageDigest.getInstance("SHA-256");}
			catch(NoSuchAlgorithmException e){throw new IllegalStateException("Snapshot identity requires SHA-256", e);}
		}

		private void octet(final int value){
			assert(value>=0 && value<=255) : "Snapshot byte encoder must not silently discard high bits";
			buffer[used++]=(byte)value;
			if(used==buffer.length){
				digest.update(buffer);
				used=0;
			}
		}
		void integer(final int value){
			for(int shift=24; shift>=0; shift-=8){octet((value>>>shift)&255);}
		}
		void longInteger(final long value){
			for(int shift=56; shift>=0; shift-=8){octet((int)(value>>>shift)&255);}
		}
		void floating(final float value){integer(Float.floatToRawIntBits(value));}
		void real(final double value){longInteger(Double.doubleToRawLongBits(value));}

		/** Count then encode UTF-8 without allocating a byte array for every family ID. */
		void text(final String value){
			if(value==null){
				integer(-1);
				return;
			}
			long length=0;
			for(int i=0; i<value.length(); i++){
				final char c=value.charAt(i);
				if(c<128){length++;}
				else if(c<2048){length+=2;}
				else if(Character.isSurrogate(c)){
					require(Character.isHighSurrogate(c) && i+1<value.length() && Character.isLowSurrogate(value.charAt(i+1)),
						"Snapshot text must be valid Unicode; replacement encoding would conflate distinct identities");
					length+=4;
					i++;
				}else{length+=3;}
			}
			require(length<=Integer.MAX_VALUE, "Snapshot UTF-8 field exceeds its signed int32 length");
			integer((int)length);
			for(int i=0; i<value.length(); i++){
				int c=value.charAt(i);
				if(c<128){octet(c);}
				else if(c<2048){
					octet(192|(c>>>6));
					octet(128|(c&63));
				}
				else if(Character.isHighSurrogate((char)c)){
					c=Character.toCodePoint((char)c, value.charAt(++i));
					octet(240|(c>>>18));
					octet(128|((c>>>12)&63));
					octet(128|((c>>>6)&63));
					octet(128|(c&63));
				}else{
					octet(224|(c>>>12));
					octet(128|((c>>>6)&63));
					octet(128|(c&63));
				}
			}
		}

		void bytes(final byte[] values){
			integer(values==null ? -1 : values.length);
			if(values!=null){for(byte value:values){octet(value&255);}}
		}
		void characters(final char[] values){
			integer(values==null ? -1 : values.length);
			if(values!=null){for(char value:values){octet(value>>>8); octet(value&255);}}
		}
		void floats(final float[] values){
			integer(values==null ? -1 : values.length);
			if(values!=null){for(float value:values){floating(value);}}
		}
		void doubles(final double[] values){
			integer(values==null ? -1 : values.length);
			if(values!=null){for(double value:values){real(value);}}
		}
		String finish(){
			digest.update(buffer, 0, used);
			final byte[] bytes=digest.digest();
			assert(bytes.length==32) : "Snapshot sha80 is the final ten bytes of a SHA-256 digest";
			return DigestSuffix.fromDigest(bytes);
		}

		private final MessageDigest digest;
		private final byte[] buffer=new byte[8192];
		private int used;
	}

	private static void require(final boolean valid, final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	private final String snapshotIdentity;
	private final String rosterIdentity;
	private static final String SNAPSHOT_DOMAIN="family-set-snapshot-v1";
	private static final String ROSTER_DOMAIN="live-roster-v1";
}
