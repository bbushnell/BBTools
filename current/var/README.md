# Legacy variant records and PacBio read correction

The `var` package supported an experimental workflow that used Illumina reads and BBMapPacBioSkimmer alignments to correct PacBio reads. The workflow never entered production. The current variant caller, `var2.CallVariants`, was developed independently and is available through `callvariants.sh`.

## From alignments to a corrected reference

1. `bbmapskimmer.sh` runs the mapper, `align2.BBMapPacBioSkimmer`. The three `GenerateVarlets` programs consume BBTools' mapped-read text format. They call `align2.TranslateColorspaceRead.toVars()` to turn differences in a read alignment into per-read variant records.
2. `GenerateVarlets` writes one file per chromosome. `GenerateVarlets2` partitions records by chromosome and genomic block. `GenerateVarlets3` also supports loading a sorted site list incrementally. The block-based generators use a numeric genome build and a filename pattern for block output.
3. `StackVariations` and `StackVariations2` combine observations of the same allele and filter the accumulated evidence. The first reads chromosome files. The second reads genomic blocks and writes chromosome files.
4. `GenerateConsensusVariations` filters ordered calls against coverage and resolves overlapping candidates by score. `ApplyVarsToReference` applies the retained calls to BBTools chromosome arrays to produce an output genome build. Its optional N-block regeneration adjusts gaps and terminal padding.

## Records and coordinates

- `Variation` stores a chromosome, zero-based inclusive coordinates, variant type, and alleles. Insertions and reference points consume zero reference bases. Its dbSNP helpers parse rsID cross-references.
- `VarLine` reads legacy tabular genotype records with ploidy and haplotype. Its source-format coordinates are half-open. It reads two historical score layouts and writes the older layout.
- `Varlet` adds read and alignment evidence, including a long read ID, read ends, quality scores, strand counts, and paired support. The generators write 29 tab-separated columns, with a period for an absent allele. The reader also accepts the older layout with an extra field after read length.
