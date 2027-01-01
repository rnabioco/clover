# Tidy DESeq2 results into a tibble.

Extract results from a DESeq2 analysis and return a tidy tibble with
tRNA identifiers and significance flags.

## Usage

``` r
tidy_deseq_results(dds, contrast = NULL, name = NULL, padj_cutoff = 0.05)
```

## Arguments

- dds:

  A `DESeqDataSet` object (from
  [`run_deseq()`](https://rnabioco.github.io/clover/reference/run_deseq.md)).

- contrast:

  A contrast specification: either a character vector of length 3 (e.g.,
  `c("condition", "mutant", "wildtype")`) or a list for
  coefficient-based contrasts.

- name:

  Name of a single model coefficient to extract, as returned by
  [`DESeq2::resultsNames()`](https://rdrr.io/pkg/DESeq2/man/results.html).
  Use this for interaction terms.

- padj_cutoff:

  Adjusted p-value threshold for significance. Default `0.05`.

## Value

A tibble with columns: `ref`, `log2FoldChange`, `lfcSE`, `pvalue`,
`padj`, and `significant` (logical).

## Details

Give either `contrast` or `name`, not both. A contrast compares two
levels of one factor. A name addresses a single model coefficient, which
is the only way to reach an interaction term: in a design such as
`~ genotype + charge_status + genotype:charge_status`, the interaction
coefficient is what carries differential charging, and no `contrast`
specification refers to it. Use
[`DESeq2::resultsNames()`](https://rdrr.io/pkg/DESeq2/man/results.html)
to list the available coefficients.

## See also

[`run_deseq()`](https://rnabioco.github.io/clover/reference/run_deseq.md),
[`charging_count_matrix()`](https://rnabioco.github.io/clover/reference/charging_count_matrix.md)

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
tidy_deseq_results(dds, contrast = c("condition", "inf", "ctl"))
#> # A tibble: 95 × 6
#>    ref                   log2FoldChange lfcSE pvalue  padj significant
#>    <chr>                          <dbl> <dbl>  <dbl> <dbl> <lgl>      
#>  1 host-tRNA-Ala-GGC-1-1      0.0292    0.286  0.919 0.949 FALSE      
#>  2 host-tRNA-Ala-GGC-1-2      0.0557    0.327  0.865 0.923 FALSE      
#>  3 host-tRNA-Ala-TGC-1-1     -0.0747    0.175  0.670 0.916 FALSE      
#>  4 host-tRNA-Ala-TGC-1-2      0.133     0.442  0.763 0.916 FALSE      
#>  5 host-tRNA-Ala-TGC-1-3     -0.0000776 0.263  1.000 1.000 FALSE      
#>  6 host-tRNA-Arg-ACG-1-1      0.0653    0.248  0.793 0.918 FALSE      
#>  7 host-tRNA-Arg-ACG-1-2      0.0528    0.252  0.834 0.921 FALSE      
#>  8 host-tRNA-Arg-ACG-1-3      0.247     0.251  0.325 0.805 FALSE      
#>  9 host-tRNA-Arg-ACG-1-4      0.0928    0.244  0.704 0.916 FALSE      
#> 10 host-tRNA-Arg-CCG-1-1      0.0762    0.225  0.735 0.916 FALSE      
#> # ℹ 85 more rows

# An interaction coefficient, by name
DESeq2::resultsNames(dds)
#> [1] "Intercept"            "condition_inf_vs_ctl"
tidy_deseq_results(dds, name = "condition_inf_vs_ctl")
#> # A tibble: 95 × 6
#>    ref                   log2FoldChange lfcSE pvalue  padj significant
#>    <chr>                          <dbl> <dbl>  <dbl> <dbl> <lgl>      
#>  1 host-tRNA-Ala-GGC-1-1      0.0292    0.286  0.919 0.949 FALSE      
#>  2 host-tRNA-Ala-GGC-1-2      0.0557    0.327  0.865 0.923 FALSE      
#>  3 host-tRNA-Ala-TGC-1-1     -0.0747    0.175  0.670 0.916 FALSE      
#>  4 host-tRNA-Ala-TGC-1-2      0.133     0.442  0.763 0.916 FALSE      
#>  5 host-tRNA-Ala-TGC-1-3     -0.0000776 0.263  1.000 1.000 FALSE      
#>  6 host-tRNA-Arg-ACG-1-1      0.0653    0.248  0.793 0.918 FALSE      
#>  7 host-tRNA-Arg-ACG-1-2      0.0528    0.252  0.834 0.921 FALSE      
#>  8 host-tRNA-Arg-ACG-1-3      0.247     0.251  0.325 0.805 FALSE      
#>  9 host-tRNA-Arg-ACG-1-4      0.0928    0.244  0.704 0.916 FALSE      
#> 10 host-tRNA-Arg-CCG-1-1      0.0762    0.225  0.735 0.916 FALSE      
#> # ℹ 85 more rows
# }
```
