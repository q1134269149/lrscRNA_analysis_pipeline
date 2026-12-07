# Quantification reproducibility

The default `quantification.engine: legacy` runs the original, unchanged `quant_tr.py`. The adapter `workflow/scripts/quantify_legacy.py` verifies its SHA-256 (`4661a875dba32a74109822cd155601b8b3c0dee469390265907f9196c06f7dae`) before execution and converts the original count TSV to Matrix Market without reassigning reads, deduplicating UMIs, changing IDs, or changing counts. Keep original line endings: changing them changes the checksum.

The original CLI defaults are `--min_sup_reads 5`, `--min_tr_coverage 0.4`, and `--min_read_coverage 0.4`; the YAML defaults match. Its support test is **strictly greater than** 5 alignments, support coverage is **strictly greater than** 0.9, the ambiguous branch checks **strictly greater than** 0.8, and UMI merging uses `editdistance.eval(...) < 2` with `has_UMI=True`. These embedded constants remain in the source. The `legacy.hardcoded` YAML block is read-only documentation, and changing it raises an error. The 0.4 read coverage check remains in its original branches, including the original MAPQ behavior.

Upstream options also affect counts. In particular, `alignment.secondary: false` corresponds to `--secondary=no`, and the assembled catalogue retains the original transcript alignment exclusion mask `-F 2324`. Keep study-specific genome, GTF, whitelist, FASTQ, FLAIR and SQANTI settings consistent with the historical run. This package pins SQANTI3 6.0.2; the original script used 5.5.2, so this package does not claim identical full-pipeline output without validating that difference.

The `optimized` engine is a separate implementation for new analyses. Its support, ambiguity, barcode, and UMI methods differ from the paper quantifier. Do not use it to reproduce the historical count matrix.
