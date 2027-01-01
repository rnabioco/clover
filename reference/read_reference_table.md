# Read a saved reference table.

Read a table made by
[`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
and saved as a TSV file, for example after correcting it by hand.

## Usage

``` r
read_reference_table(path)
```

## Arguments

- path:

  Path to a TSV file. It needs a `ref` column with one row per entry in
  the alignment reference. Any other column that
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  makes is filled with `NA` if it is missing, and extra columns are
  kept.

## Value

A tibble with the columns described in
[`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md).

## Examples

``` r
tbl <- create_reference_table(
  clover_example("ecoli/validated.fa.gz"),
  organism = c(host = "Escherichia coli", phage = "T4 phage")
)
path <- tempfile(fileext = ".tsv")
readr::write_tsv(tbl, path)
read_reference_table(path)
#> # A tibble: 190 × 10
#>    ref         name  organism genome amino_acid anticodon reference bases_before
#>    <chr>       <chr> <chr>    <chr>  <chr>      <chr>     <chr>            <int>
#>  1 host-tRNA-… tRNA… Escheri… host   Ile        GAT       charged             24
#>  2 host-tRNA-… tRNA… Escheri… host   Ile        GAT       uncharged           24
#>  3 host-tRNA-… tRNA… Escheri… host   Ala        TGC       charged             24
#>  4 host-tRNA-… tRNA… Escheri… host   Ala        TGC       uncharged           24
#>  5 host-tRNA-… tRNA… Escheri… host   Asp        GTC       charged             24
#>  6 host-tRNA-… tRNA… Escheri… host   Asp        GTC       uncharged           24
#>  7 host-tRNA-… tRNA… Escheri… host   Asp        GTC       charged             24
#>  8 host-tRNA-… tRNA… Escheri… host   Asp        GTC       uncharged           24
#>  9 host-tRNA-… tRNA… Escheri… host   Thr        CGT       charged             24
#> 10 host-tRNA-… tRNA… Escheri… host   Thr        CGT       uncharged           24
#> # ℹ 180 more rows
#> # ℹ 2 more variables: bases_after <int>, bounds_from <chr>
```
