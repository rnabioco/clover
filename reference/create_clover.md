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
#>                                 wt-15-ctl-01 wt-15-ctl-02 wt-15-ctl-03
#> host-tRNA-Ala-GGC-1-1                    298          397          113
#> host-tRNA-Ala-GGC-1-1-uncharged         4393         5014          883
#> host-tRNA-Ala-GGC-1-2                   1625         1506          265
#>                                 wt-15-inf-01 wt-15-inf-02 wt-15-inf-03
#> host-tRNA-Ala-GGC-1-1                    189          347         1253
#> host-tRNA-Ala-GGC-1-1-uncharged         3640         7133        12837
#> host-tRNA-Ala-GGC-1-2                   1299         1857         4409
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
#> DataFrame with 190 rows and 11 columns
#>                                                    ref               name
#>                                            <character>        <character>
#> host-tRNA-Ala-GGC-1-1            host-tRNA-Ala-GGC-1-1   tRNA-Ala-GGC-1-1
#> host-tRNA-Ala-GGC-1-1-uncharged host-tRNA-Ala-GGC-1-..   tRNA-Ala-GGC-1-1
#> host-tRNA-Ala-GGC-1-2            host-tRNA-Ala-GGC-1-2   tRNA-Ala-GGC-1-2
#> host-tRNA-Ala-GGC-1-2-uncharged host-tRNA-Ala-GGC-1-..   tRNA-Ala-GGC-1-2
#> host-tRNA-Ala-TGC-1-1            host-tRNA-Ala-TGC-1-1   tRNA-Ala-TGC-1-1
#> ...                                                ...                ...
#> phage-tRNA-Pro-TGG-uncharged    phage-tRNA-Pro-TGG-u.. phage-tRNA-Pro-TGG
#> phage-tRNA-Ser-TGA                  phage-tRNA-Ser-TGA phage-tRNA-Ser-TGA
#> phage-tRNA-Ser-TGA-uncharged    phage-tRNA-Ser-TGA-u.. phage-tRNA-Ser-TGA
#> phage-tRNA-Thr-TGT                  phage-tRNA-Thr-TGT phage-tRNA-Thr-TGT
#> phage-tRNA-Thr-TGT-uncharged    phage-tRNA-Thr-TGT-u.. phage-tRNA-Thr-TGT
#>                                    organism      genome  amino_acid   anticodon
#>                                 <character> <character> <character> <character>
#> host-tRNA-Ala-GGC-1-1                    NA        host         Ala         GGC
#> host-tRNA-Ala-GGC-1-1-uncharged          NA        host         Ala         GGC
#> host-tRNA-Ala-GGC-1-2                    NA        host         Ala         GGC
#> host-tRNA-Ala-GGC-1-2-uncharged          NA        host         Ala         GGC
#> host-tRNA-Ala-TGC-1-1                    NA        host         Ala         TGC
#> ...                                     ...         ...         ...         ...
#> phage-tRNA-Pro-TGG-uncharged             NA       phage         Pro         TGG
#> phage-tRNA-Ser-TGA                       NA       phage         Ser         TGA
#> phage-tRNA-Ser-TGA-uncharged             NA       phage         Ser         TGA
#> phage-tRNA-Thr-TGT                       NA       phage         Thr         TGT
#> phage-tRNA-Thr-TGT-uncharged             NA       phage         Thr         TGT
#>                                   reference bases_before bases_after
#>                                 <character>    <integer>   <integer>
#> host-tRNA-Ala-GGC-1-1               charged           24          40
#> host-tRNA-Ala-GGC-1-1-uncharged   uncharged           24          40
#> host-tRNA-Ala-GGC-1-2               charged           24          40
#> host-tRNA-Ala-GGC-1-2-uncharged   uncharged           24          40
#> host-tRNA-Ala-TGC-1-1               charged           24          40
#> ...                                     ...          ...         ...
#> phage-tRNA-Pro-TGG-uncharged      uncharged           24          40
#> phage-tRNA-Ser-TGA                  charged           24          40
#> phage-tRNA-Ser-TGA-uncharged      uncharged           24          40
#> phage-tRNA-Thr-TGT                  charged           24          40
#> phage-tRNA-Thr-TGT-uncharged      uncharged           24          40
#>                                 bounds_from seq_length
#>                                 <character>  <integer>
#> host-tRNA-Ala-GGC-1-1              sequence        140
#> host-tRNA-Ala-GGC-1-1-uncharged    sequence        140
#> host-tRNA-Ala-GGC-1-2              sequence        140
#> host-tRNA-Ala-GGC-1-2-uncharged    sequence        140
#> host-tRNA-Ala-TGC-1-1              sequence        140
#> ...                                     ...        ...
#> phage-tRNA-Pro-TGG-uncharged       sequence        142
#> phage-tRNA-Ser-TGA                 sequence        154
#> phage-tRNA-Ser-TGA-uncharged       sequence        154
#> phage-tRNA-Thr-TGT                 sequence        140
#> phage-tRNA-Thr-TGT-uncharged       sequence        140
```
