# Read a counts TSV file.

**\[deprecated\]**

This function is deprecated and will be removed in a future release. The
pipeline no longer writes a counts file. Use
[`read_charging()`](https://rnabioco.github.io/clover/reference/read_charging.md)
for its per-tRNA counts, or
[`readr::read_tsv()`](https://readr.tidyverse.org/reference/read_delim.html)
for your own table.

Read a per-tRNA counts file produced by the tRNA sequencing pipeline.

## Usage

``` r
read_counts(path)
```

## Arguments

- path:

  Path to a counts TSV file (may be gzipped).

## Value

A tibble.

## Examples

``` r
read_counts(clover_example("ecoli/counts.tsv"))
#> Warning: `read_counts()` was deprecated in clover 0.3.0.
#> ℹ Please use `readr::read_tsv()` instead.
#> # A tibble: 3 × 2
#>   ref                   count
#>   <chr>                 <dbl>
#> 1 host-tRNA-Glu-TTC-1-1  1542
#> 2 host-tRNA-Ala-GGC-1-1    89
#> 3 host-tRNA-Phe-GAA-1-1   723
```
