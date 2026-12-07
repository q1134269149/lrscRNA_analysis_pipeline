# Long-read single-cell RNA-seq pipeline (v4)

Snakemake workflow from Nanopore FASTQ to transcript-by-cell count matrices, with optional sashimi plots of coverage and splice junctions. It performs barcode extraction, genome alignment, per-sample FLAIR assembly, cohort isoform merging, SQANTI3 quality control and filtering, then quantifies reference and assembled transcript catalogues. The default `legacy` quantifier executes the unchanged `quant_tr.py` from the original analysis. This v4 package has no Cell Ranger or R-analysis dependency.

![Workflow schematic](docs/Figure1_pipeline_v4.svg)

## Requirements and installation

- Linux x86-64 or WSL2, Conda/Mamba, enough disk space for FASTQ/BAM and temporary sorting.
- Create the Snakemake controller environment, then let Snakemake build isolated rule environments (Blaze, alignment, FLAIR, SQANTI3, quantification, sashimi):

```bash
conda env create -f environment.yaml
conda activate lrsc-pipeline
snakemake --profile profiles/local --conda-create-envs-only
```

The rule environments are in `workflow/envs/`; separate environments avoid conflicts among the scientific packages. `environment.yaml` alone installs the controller, not every analysis tool. Versions and channels are pinned in the individual files. Check the platform-specific compatibility before generating publication results.

## Configure and run

1. Put one Nanopore FASTQ or FASTQ.gz path per row in `config/samples.tsv`. Required columns: `sample`, `fastq`. Optional `expect_cells` overrides the default Blaze estimate. Use distinct safe sample IDs.
2. Edit `config/config.yaml`: reference genome FASTA, matching annotation GTF, complete 10x barcode whitelist, paths and resources. Paths are relative to the project root unless absolute.
3. Validate inputs and run:

```bash
python workflow/scripts/validate_inputs.py --check-files
snakemake --profile profiles/local --dry-run
snakemake --profile profiles/local
```

`config/config.yaml` documents upstream parameters and points to `config/sashimi.yaml`, which documents all plotting parameters. Important groups are `reference`, `blaze`, `alignment`, `flair`, `sqanti`, `quantification`, `sashimi`, and `resources`. The default `quantification.engine: legacy` is for paper reproducibility; `optimized` is a different counting algorithm and must be chosen explicitly. See [quantification reproducibility](docs/quantification_reproducibility.md).

## Optional sashimi plots without R

Set `enabled: true` in `config/sashimi.yaml` and define one or more named `plots` using the commented example. Each plot specifies `mode: gene` or `mode: transcript`, an exact `target` ID present in the SQANTI-filtered GTF, and groups with `label`, `samples`, and `color`. Samples must exist in `config/samples.tsv`. `gene` mode uses genome BAMs and the filtered GTF; `transcript` mode also uses the assembled-transcript BAMs to select reads before drawing genomic coverage. No R outputs are read. Results appear in `results/sashimi/{plot}/`.

For cell-type tracks, provide an **external** tab-separated file in `cells_tsv` with columns `sample`, `barcode`, `celltype`, and add `cell_types` to the desired groups. Without this file, use sample-level groups and omit `cell_types`. The plotting script counts aligned reads for coverage and junction arcs, not UMI-collapsed transcript molecules; transcript-mode read selection is a visualization filter and does not reproduce `quant_tr.py` assignment decisions. `coverage_mode: mean` divides by the number of samples, not sequencing depth. See the figure caption in `docs/`.

## Processing and outputs

| Stage | Main output under `results/` |
| --- | --- |
| Reference preparation | `reference/` genome index, transcript FASTA, junction BED |
| Barcode extraction | `blaze/{sample}/matched_reads.fastq.gz` |
| Genome alignment | `align/genome/{sample}.bam` and index |
| FLAIR assembly and merge | `flair/samples/`, `flair/combine/isoforms.*` |
| SQANTI3 QC and filtering | `sqanti/qc/`, `sqanti/filter/isoforms.filtered.*` |
| Transcriptome alignment and counting | `align/{library}/{sample}.bam`, `quant/{library}/{sample}/` |
| Optional sashimi visualization | `sashimi/{plot}/plot.svg`, `plot.pdf`, `plot.png`, `junctions.tsv`, `summary.json` (per configured formats) |
| Provenance | `provenance/config.json`, copied `samples.tsv`, and `logs/` |

The libraries are `reference` (annotated transcripts), `assembled` (SQANTI-filtered FLAIR transcripts), and optionally `flair_all` (unfiltered merged FLAIR transcripts; enabled by default). Each quantification folder contains `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`, `transcript_gene.tsv`, and `qc.json`. In `legacy` mode it also retains `{sample}_transcript_count.tsv.gz`, the unmodified quantifier's original count table. The Matrix Market conversion preserves integer counts and row/column order.

The reference FASTA and GTF must use the same genome assembly. SQANTI3 optional CAGE/poly(A)/junction evidence is configured in `sqanti`; absent evidence stays absent. SQANTI3 6.0.2 is pinned here, whereas the original shell analysis used 5.5.2, so full end-to-end equivalence to historical runs is not claimed. The unchanged quantifier and its thresholds are checksum guarded; see the reproducibility note for exact limits.

## Repository contents

`Snakefile`, `config/`, `workflow/`, `environment.yaml`, `quant_tr.py`, `profiles/`, `docs/`, and `tests/` are source files to keep in GitHub. Do not commit raw FASTQ, reference downloads, BAM, `results/`, or `.snakemake/`. The workflow figure source is `docs/draw_workflow.py`; rerun it to regenerate the SVG.

## Tests

```bash
pytest -q tests
```

These tests check dispatch and quantifier conversion/behavior with small fixtures. They do not replace a biological validation run on study data.
