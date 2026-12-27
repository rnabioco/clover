# Run DESeq2 differential analysis.

Wrapper around
[`DESeq2::DESeqDataSetFromMatrix()`](https://rdrr.io/pkg/DESeq2/man/DESeqDataSet.html)
and [`DESeq2::DESeq()`](https://rdrr.io/pkg/DESeq2/man/DESeq.html) for
tRNA abundance or charging data.

## Usage

``` r
run_deseq(count_matrix, coldata, design, ...)
```

## Arguments

- count_matrix:

  An integer count matrix (from
  [`abundance_count_matrix()`](https://rnabioco.github.io/clover/reference/abundance_count_matrix.md)
  or
  [`charging_count_matrix()`](https://rnabioco.github.io/clover/reference/charging_count_matrix.md)).

- coldata:

  A data frame of sample metadata (from
  [`build_coldata()`](https://rnabioco.github.io/clover/reference/build_coldata.md)).

- design:

  A formula specifying the design (e.g., `~ condition`). To test
  charging, use
  [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md):
  with DESeq2's default scaling, the design
  `~ condition + charge_status + condition:charge_status` misses a
  change in charging that all tRNAs share.

- ...:

  Additional arguments passed to
  [`DESeq2::DESeq()`](https://rdrr.io/pkg/DESeq2/man/DESeq.html).

## Value

A `DESeqDataSet` object.

## Examples

``` r
# \donttest{
se <- create_clover(clover_example("ecoli/config.yaml"))
counts <- SummarizedExperiment::assay(se, "counts")
coldata <- as.data.frame(SummarizedExperiment::colData(se))
coldata$condition <- ifelse(
  grepl("ctl", coldata$sample_id), "ctl", "inf"
)
dds <- run_deseq(counts, coldata, design = ~condition)
#> Warning: some variables in design formula are characters, converting to factors
#> estimating size factors
#> estimating dispersions
#> gene-wise dispersion estimates
#> mean-dispersion relationship
#> final dispersion estimates
#> fitting model and testing
#> Warning: the software is identifying the data as having many outliers.
#>   This dataset has 4 of 190 non-zero rows (2.1%) with large Cook's distance
#>   (more than DESeq argument 'warnOutliersFraction' = 0.01, see vignette for definition).
#>   You need to either identify issues with particular samples
#>   (see the 'note on many outliers' in the vignette), or switch
#>   to a different statistical model that is more robust to outliers.
# }
```
