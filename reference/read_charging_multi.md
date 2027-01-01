# Read charging CPM files for multiple samples.

Read and combine charging CPM files from multiple samples into a single
tibble with a `sample_id` column.

## Usage

``` r
read_charging_multi(paths)
```

## Arguments

- paths:

  A named character vector of file paths. Names are used as sample
  identifiers.

## Value

A tibble with all samples combined and a `sample_id` column.

## Examples

``` r
paths <- c(
  "wt-15-ctl-01" = clover_example(
    "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz"
  ),
  "wt-15-ctl-02" = clover_example(
    "ecoli/summary/tables/wt-15-ctl-02/wt-15-ctl-02.charging.cpm.tsv.gz"
  )
)
read_charging_multi(paths)
#> # A tibble: 190 × 6
#>    sample_id    ref    counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>        <chr>           <dbl>            <dbl>       <dbl>         <dbl>
#>  1 wt-15-ctl-01 host-…           1347             3344       2094.         5199.
#>  2 wt-15-ctl-01 host-…           2023             3993       3145.         6207.
#>  3 wt-15-ctl-01 host-…           1741             2562       2707.         3983.
#>  4 wt-15-ctl-01 host-…           5354            13417       8323.        20858.
#>  5 wt-15-ctl-01 host-…           2488             3492       3868.         5429.
#>  6 wt-15-ctl-01 host-…           4899             6913       7616.        10747.
#>  7 wt-15-ctl-01 host-…           5724             6926       8898.        10767.
#>  8 wt-15-ctl-01 host-…           5145             9109       7998.        14161.
#>  9 wt-15-ctl-01 host-…           5048             6778       7848.        10537.
#> 10 wt-15-ctl-01 host-…            635             1113        987.         1730.
#> # ℹ 180 more rows
```
