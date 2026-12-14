# HMM search domain reports

`runhmm.sh` reads a HMMER `hmmsearch --domtblout` domain table. It accepts space- or tab-separated columns, ignores blanks and comment lines, and preserves the optional free-text target description in each parsed record.

```sh
runhmm.sh in=domains.tbl out=hits.tsv
```

Each result row contains the target protein name, target length and query model name, separated by tabs. Domains are emitted in input order, including repeat hits. With no output file, the tool prints the rows to its diagnostic stream (stderr by default).

Java callers can use `HMMSearchLine` to parse an individual row. `HMMSearchReport.map` groups hits by target name. Each `ProteinSummary` records the largest reported target length encountered for each model that hit that target. The length is the full target length from the domain table.
