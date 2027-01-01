# E. coli test data

Example data from a T4 phage infection time-course experiment on wild-type
*E. coli* K-12 at 15 minutes post-infection. `bcerror_summary.rds` compares
uninfected wild-type and TruB-deletion cells instead. Data were generated with
the [aa-tRNA-seq-pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline).

## Samples

Pipeline output is included for 6 samples (3 biological replicates per condition):

| Sample | Condition |
|--------|-----------|
| wt-15-ctl-01, wt-15-ctl-02, wt-15-ctl-03 | Uninfected control |
| wt-15-inf-01, wt-15-inf-02, wt-15-inf-03 | T4-infected |

## Files

### Pipeline output (`summary/tables/{sample}/`)

These files are used by `create_clover()` to demonstrate the data-loading
workflow. The bcerror files hold 5 host tRNAs, the odds ratio files 7 host
tRNAs, and the charging files all 95 tRNAs (87 host, 8 phage).

- `{sample}.bcerror.tsv.gz` -- per-position base-calling error rates, with one
  entry per tRNA. `Position` is 1-based and counts from the first tRNA
  nucleotide, without adapters. `data-raw/ecoli-bcerror.R` converted these
  files from adapted reference positions (24 nt before the tRNA, 40 nt after)
  and combined the two entries (`X` and `X-uncharged`) that each tRNA had in
  the pipeline output.
- `{sample}.charging.cpm.tsv.gz` -- charged and uncharged read counts, and
  counts per million, with one entry per tRNA. `data-raw/ecoli-charging.R`
  added up the two entries that each tRNA had in the pipeline output.
- `{sample}.odds_ratios_filtered.tsv.gz` -- pairwise modification co-occurrence (BH-filtered)
- `{sample}.align_stats.tsv.gz` -- alignment statistics

### Preprocessed data

- **`bcerror_summary.rds`** -- Preprocessed bcerror data for 10 host tRNAs in
  wild-type (`wt`) and TruB-deletion (`tb`) cells, 3 uninfected replicates
  each. Positions count from the first tRNA nucleotide. Used by the vignettes
  for the `plot_mod_heatmap()` and `plot_mod_landscape()` examples. Contains a
  list with two tibbles:
  - `bcerror_charged`: per-sample error rates (ref, pos, error_rate, mis,
    condition, sample_id)
  - `bcerror_summary`: mean error rates across replicates (ref, pos,
    condition, mean_error, mean_mis)

  The tRNAs are Asn-GTT, Glu-TTC, Gly-CCC, Ile-GAT, Leu-CAG, Phe-GAA, Ser-GCT,
  Thr-TGT, Trp-CCA and Tyr-GTA, all copy 1-1.

### Minimal example files

Small example files used in roxygen `@examples`:

- `counts.tsv` -- 3-row counts file for `read_counts()`
- `mod_annotations.tsv` -- 3-row modification annotations for `read_mod_annotations()`
- `mod_calls.tsv.gz` -- synthetic mod calls (15 reads, 1 tRNA) for `compute_odds_ratios()`
  and `summarize_mod_calls()`

### Other files

- `config.yaml` -- pipeline configuration file (used by `create_clover()`)
- `samples.tsv` -- sample sheet
- `validated.fa.gz` -- reference sequences with adapters (190 entries: 95 tRNAs,
  each with and without `-uncharged`)
- `trna_only.fa.gz` -- the same 95 tRNAs without adapters

## Provenance

Source data: `/beevol/home/jhessel/devel/rnabioco/2026-phage-infection/results/`

The bcerror and odds ratio files were created by filtering the full output to
a few tRNAs. The `bcerror_summary.rds` was created by reading the full bcerror
TSVs for 10 tRNAs, filtering to charged species, and summarizing mean
error rates per position per condition across the 3 replicates.

The bcerror files were converted to tRNA-only positions on 2026-12-26 by
`data-raw/ecoli-bcerror.R`, from the files in commit 184caa1. The adapter
lengths were checked against `validated.fa.gz` (MD5
26918a989b490ca6c870d4cbeef809cc) and `trna_only.fa.gz` (MD5
19b0b523401b4e85794efdd77ec5e090). Error rates were not recomputed from reads.

On 2026-12-27 the same script also combined the two entries of each tRNA, by
adding up the reads behind each rate. `MeanQual` is averaged with
`Bases_Mapped` as the weight, which assumes the pipeline averages quality over
mapped bases.

The charging files were converted to one entry per tRNA on 2026-12-27 by
`data-raw/ecoli-charging.R`, from the files in commit 184caa1. All 6,025,147
reads are kept. Both entries of each tRNA have the same sequence in
`validated.fa.gz` apart from the 3' adapter. Reads were not realigned.
`validated.fa.gz` is the reference used for the alignment, so it still has both
entries.
