# Add reference metadata to a table of results.

Look up each row's `ref` in a reference table and add what the table
says about it: `name`, `organism`, `genome`, `amino_acid`, `anticodon`
and `reference`.
[`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
and
[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
do this for you. Use this function for files read one at a time, such as
with
[`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md)
or
[`read_bedmethyl()`](https://rnabioco.github.io/clover/reference/read_bedmethyl.md).

## Usage

``` r
add_reference_info(data, reference_table)
```

## Arguments

- data:

  A data frame with a `ref` column holding names as the aligner reports
  them.

- reference_table:

  A table from
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  or
  [`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md),
  or a path to a saved one.

## Value

`data` with the metadata columns added at the end. Rows and their order
do not change. Columns of the same names already in `data` are replaced,
so a corrected table can be added again. Rows whose `ref` is not in the
table get `NA`, with a warning.

## Examples

``` r
tbl <- create_reference_table(
  clover_example("ecoli/validated.fa.gz"),
  organism = c(host = "Escherichia coli", phage = "T4 phage")
)
path <- "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.bcerror.tsv.gz"
read_bcerror(clover_example(path)) |>
  add_reference_info(tbl)
#> # A tibble: 382 × 18
#>    ref         pos   cov  a_freq  t_freq  g_freq  c_freq     mis     ins     del
#>    <chr>     <int> <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>
#>  1 host-tRN…     1  6957 0.0124  1.59e-3 9.85e-1 1.30e-3 0.0153  3.75e-3 2.73e-3
#>  2 host-tRN…     2  7045 0.00895 8.53e-4 9.86e-1 4.55e-3 0.0135  1.42e-3 9.94e-4
#>  3 host-tRN…     3  7114 0.995   1.13e-3 3.38e-3 8.45e-4 0.00507 6.90e-3 1.69e-3
#>  4 host-tRN…     4  7153 0.00715 8.42e-4 9.91e-1 5.61e-4 0.00856 4.21e-4 3.50e-3
#>  5 host-tRN…     5  7159 0.00546 9.39e-3 9.81e-4 9.84e-1 0.0158  8.41e-4 2.93e-3
#>  6 host-tRN…     6  7212 0.173   3.08e-3 8.23e-1 8.39e-4 0.176   6.57e-3 8.18e-3
#>  7 host-tRN…     7  7249 0.00418 9.76e-4 9.94e-1 8.36e-4 0.00599 3.07e-3 1.03e-2
#>  8 host-tRN…     8  7264 0.00475 9.84e-1 2.66e-3 9.08e-3 0.0163  2.38e-3 1.49e-2
#>  9 host-tRN…     9  7284 0.959   8.16e-3 3.22e-2 9.85e-4 0.0397  5.21e-3 2.47e-2
#> 10 host-tRN…    10  7286 0.00264 4.30e-3 9.91e-1 2.22e-3 0.00888 1.80e-3 1.13e-2
#> # ℹ 372 more rows
#> # ℹ 8 more variables: error_rate <dbl>, mean_qual <dbl>, name <chr>,
#> #   organism <chr>, genome <chr>, amino_acid <chr>, anticodon <chr>,
#> #   reference <chr>
```
