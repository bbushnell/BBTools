# Coverage summaries

`summarizecoverage.sh` produces one tab-separated row per base-coverage file in input order. It reads per-base depth from the last column of each data row; blank lines and comment lines beginning with `#` do not contribute to the histogram. It works on base-coverage tables from any reference.

```sh
summarizecoverage.sh in=sample1_basecov.txt sample2_basecov.txt out=summary.tsv
```

The output columns are the sample name, mean depth, and the percentage of reference bases with depth at least 1, 2, 3, 4, 5, 10 and 20. Each data row represents one base. By default the denominator is the number of data rows for that sample. Set `reflen=` to a larger reference length when omitted positions have zero coverage. An explicitly smaller length is an error.

Use per-position input (`delta=f`). A change-only depth file (`delta=t`) omits the run lengths needed by this reader. Use a header beginning with `#` or no header; a bare `headerpound=f` header is interpreted as data. For sparse per-position files, specify the full reference length with `reflen=`. The optional `lines=` limit counts nonempty lines across all inputs, including headers. Once it is reached, later samples still receive their summary row with zero observed depth.
