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
#> # A tibble: 764 × 18
#>    ref         pos   cov  a_freq  t_freq  g_freq  c_freq     mis     ins     del
#>    <chr>     <int> <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>
#>  1 host-tRN…     1  1259 0.00718 7.98e-4 9.92e-1 0       0.00798 9.58e-3 0.00477
#>  2 host-tRN…     2  1275 0.00943 2.36e-3 9.82e-1 6.28e-3 0.0181  7.86e-4 0.00157
#>  3 host-tRN…     3  1285 0.991   2.34e-3 3.90e-3 2.34e-3 0.00702 1.01e-2 0.00233
#>  4 host-tRN…     4  1292 0.00855 0       9.90e-1 1.56e-3 0.0101  0       0.00464
#>  5 host-tRN…     5  1293 0.00699 1.32e-2 1.55e-3 9.78e-1 0.0217  0       0.00387
#>  6 host-tRN…     6  1310 0.164   3.08e-3 8.32e-1 7.70e-4 0.168   6.16e-3 0.00840
#>  7 host-tRN…     7  1318 0.00382 7.65e-4 9.95e-1 0       0.00459 5.35e-3 0.00759
#>  8 host-tRN…     8  1324 0.00382 9.89e-1 7.63e-4 6.87e-3 0.0115  1.53e-3 0.0106 
#>  9 host-tRN…     9  1331 0.959   6.12e-3 3.37e-2 1.53e-3 0.0406  3.06e-3 0.0180 
#> 10 host-tRN…    10  1332 0.00378 4.54e-3 9.89e-1 3.03e-3 0.0106  2.27e-3 0.00751
#> # ℹ 754 more rows
#> # ℹ 8 more variables: error_rate <dbl>, mean_qual <dbl>, name <chr>,
#> #   organism <chr>, genome <chr>, amino_acid <chr>, anticodon <chr>,
#> #   reference <chr>
```
