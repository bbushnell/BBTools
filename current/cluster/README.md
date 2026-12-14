# Cluster package

`cluster.MergeReadHeaders` replaces FASTA or FASTQ read identifiers with successive nonblank lines from a text file. It consumes one header for each read, including each mate. For paired files the order is read 1, mate 1, read 2, mate 2. Sequences and qualities are preserved. A short header file is an error; extra headers after the last input read are ignored.

From a compiled BBTools distribution:

```sh
java -ea -cp current cluster.MergeReadHeaders in=reads.fq header=names.txt out=renamed.fq
```

`cluster.ReclusterByKmer` is an unfinished prototype. Its command-line path reads, counts and optionally copies the input. It does not assign cluster IDs. It has no dedicated launcher.

`Cluster`, `ReadTag` and `ClusterTools` belong to the unfinished clustering implementation. Its scoring, header parsing and reassignment paths are incomplete; the pass-through command does not call them.
