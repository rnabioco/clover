# Create a SummarizedExperiment from pipeline output.

Read a pipeline configuration file and load all result types into a
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
object. The returned object contains count matrices as assays, tRNA
metadata as rowData, and sample metadata as colData.

## Usage

``` r
create_clover(
  config_path,
  types = c("charging", "bcerror", "odds_ratios"),
  sample_info = NULL,
  min_count = 10,
  reference_table = NULL
)
```

## Arguments

- config_path:

  Path to a pipeline `config.yaml` file.

- types:

  Character vector of result types to load. Valid values: `"charging"`,
  `"bcerror"`, `"odds_ratios"`.

- sample_info:

  An optional data frame with a `sample_id` column and additional
  experimental factor columns (e.g., `condition`, `replicate`). If
  `NULL`, a minimal colData is created from sample names. Every sample
  in the pipeline output must have a row, or the function stops with an
  error. Rows can be in any order, and rows for other samples are
  ignored.

- min_count:

  Minimum total count across all samples for a tRNA to be retained in
  count matrices. Default `10`.

- reference_table:

  What each entry in the alignment reference is: a table from
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  or
  [`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md),
  or a path to a saved one. If `NULL`, clover works out what it can from
  the names and the config's FASTA. `organism` is then always `NA`.

## Value

A
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with:

- **assay "counts"**: abundance count matrix (charged + uncharged)

- **colData**: sample metadata

- **rowData**: what each tRNA is, from the reference table (see
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  for the columns), and `seq_length`, the length of its entry in the
  FASTA, including any adapters

- **metadata**: list with `$config`, `$reference_table`, `$charging`,
  `$bcerror`, `$odds_ratios`, `$fasta` as available

## Details

If a sample has no charging file and other samples do, the function
warns, names the sample and the file, and leaves the sample out of the
counts. See
[`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
for how the other result types are handled.

## See also

[`create_clover_from_tables()`](https://rnabioco.github.io/clover/reference/create_clover_from_tables.md)
for data generated without the pipeline.

## Examples

``` r
se <- create_clover(clover_example("ecoli/config.yaml"))
SummarizedExperiment::assay(se, "counts")[1:3, ]
#>                       wt-15-ctl-01 wt-15-ctl-02 wt-15-ctl-03 wt-15-inf-01
#> host-tRNA-Ala-GGC-1-1         4691         5411          996         3829
#> host-tRNA-Ala-GGC-1-2         6016         6636         1127         4936
#> host-tRNA-Ala-TGC-1-1         4303         5689         1211         3234
#>                       wt-15-inf-02 wt-15-inf-03
#> host-tRNA-Ala-GGC-1-1         7480        14090
#> host-tRNA-Ala-GGC-1-2         9268        17001
#> host-tRNA-Ala-TGC-1-1         7857        14661
SummarizedExperiment::colData(se)
#> DataFrame with 6 rows and 1 column
#>                 sample_id
#>               <character>
#> wt-15-ctl-01 wt-15-ctl-01
#> wt-15-ctl-02 wt-15-ctl-02
#> wt-15-ctl-03 wt-15-ctl-03
#> wt-15-inf-01 wt-15-inf-01
#> wt-15-inf-02 wt-15-inf-02
#> wt-15-inf-03 wt-15-inf-03
SummarizedExperiment::rowData(se)
#> DataFrame with 95 rows and 11 columns
#>                                         ref                name    organism
#>                                 <character>         <character> <character>
#> host-tRNA-Ala-GGC-1-1 host-tRNA-Ala-GGC-1-1    tRNA-Ala-GGC-1-1          NA
#> host-tRNA-Ala-GGC-1-2 host-tRNA-Ala-GGC-1-2    tRNA-Ala-GGC-1-2          NA
#> host-tRNA-Ala-TGC-1-1 host-tRNA-Ala-TGC-1-1    tRNA-Ala-TGC-1-1          NA
#> host-tRNA-Ala-TGC-1-2 host-tRNA-Ala-TGC-1-2    tRNA-Ala-TGC-1-2          NA
#> host-tRNA-Ala-TGC-1-3 host-tRNA-Ala-TGC-1-3    tRNA-Ala-TGC-1-3          NA
#> ...                                     ...                 ...         ...
#> phage-tRNA-Ile2-CAT     phage-tRNA-Ile2-CAT phage-tRNA-Ile2-CAT          NA
#> phage-tRNA-Leu-TAA       phage-tRNA-Leu-TAA  phage-tRNA-Leu-TAA          NA
#> phage-tRNA-Pro-TGG       phage-tRNA-Pro-TGG  phage-tRNA-Pro-TGG          NA
#> phage-tRNA-Ser-TGA       phage-tRNA-Ser-TGA  phage-tRNA-Ser-TGA          NA
#> phage-tRNA-Thr-TGT       phage-tRNA-Thr-TGT  phage-tRNA-Thr-TGT          NA
#>                            genome  amino_acid   anticodon   reference
#>                       <character> <character> <character> <character>
#> host-tRNA-Ala-GGC-1-1        host         Ala         GGC     charged
#> host-tRNA-Ala-GGC-1-2        host         Ala         GGC     charged
#> host-tRNA-Ala-TGC-1-1        host         Ala         TGC     charged
#> host-tRNA-Ala-TGC-1-2        host         Ala         TGC     charged
#> host-tRNA-Ala-TGC-1-3        host         Ala         TGC     charged
#> ...                           ...         ...         ...         ...
#> phage-tRNA-Ile2-CAT         phage        Ile2         CAT     charged
#> phage-tRNA-Leu-TAA          phage         Leu         TAA     charged
#> phage-tRNA-Pro-TGG          phage         Pro         TGG     charged
#> phage-tRNA-Ser-TGA          phage         Ser         TGA     charged
#> phage-tRNA-Thr-TGT          phage         Thr         TGT     charged
#>                       bases_before bases_after bounds_from seq_length
#>                          <integer>   <integer> <character>  <integer>
#> host-tRNA-Ala-GGC-1-1           24          40    sequence        140
#> host-tRNA-Ala-GGC-1-2           24          40    sequence        140
#> host-tRNA-Ala-TGC-1-1           24          40    sequence        140
#> host-tRNA-Ala-TGC-1-2           24          40    sequence        140
#> host-tRNA-Ala-TGC-1-3           24          40    sequence        140
#> ...                            ...         ...         ...        ...
#> phage-tRNA-Ile2-CAT             24          40    sequence        141
#> phage-tRNA-Leu-TAA              24          40    sequence        151
#> phage-tRNA-Pro-TGG              24          40    sequence        142
#> phage-tRNA-Ser-TGA              24          40    sequence        154
#> phage-tRNA-Thr-TGT              24          40    sequence        140
```
