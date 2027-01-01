# Read a charging CPM file.

Read a per-tRNA charging CPM file produced by the tRNA sequencing
pipeline. These files contain counts and CPM values for charged and
uncharged reads. The function stops if the file lacks the columns
`tRNA`, `counts_charged` or `counts_uncharged`.

## Usage

``` r
read_charging(path)
```

## Arguments

- path:

  Path to a `{sample}.charging.cpm.tsv.gz` file.

## Value

A tibble with columns including `ref`, `counts_charged`,
`counts_uncharged`, `cpm_charged`, and `cpm_uncharged`.

## Examples

``` r
path <- clover_example(
  "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz"
)
read_charging(path)
#> # A tibble: 95 × 5
#>    ref                 counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>                        <dbl>            <dbl>       <dbl>         <dbl>
#>  1 host-tRNA-Ala-GGC-…           1347             3344       2094.         5199.
#>  2 host-tRNA-Ala-GGC-…           2023             3993       3145.         6207.
#>  3 host-tRNA-Ala-TGC-…           1741             2562       2707.         3983.
#>  4 host-tRNA-Ala-TGC-…           5354            13417       8323.        20858.
#>  5 host-tRNA-Ala-TGC-…           2488             3492       3868.         5429.
#>  6 host-tRNA-Arg-ACG-…           4899             6913       7616.        10747.
#>  7 host-tRNA-Arg-ACG-…           5724             6926       8898.        10767.
#>  8 host-tRNA-Arg-ACG-…           5145             9109       7998.        14161.
#>  9 host-tRNA-Arg-ACG-…           5048             6778       7848.        10537.
#> 10 host-tRNA-Arg-CCG-…            635             1113        987.         1730.
#> # ℹ 85 more rows
```
