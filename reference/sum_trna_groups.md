# Add up charging counts within groups of tRNAs.

The result has the same columns as charging data for single tRNAs, with
the group in `ref`, so it can go straight into
[`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md),
[`abundance_count_matrix()`](https://rnabioco.github.io/clover/reference/abundance_count_matrix.md)
or
[`charging_count_matrix()`](https://rnabioco.github.io/clover/reference/charging_count_matrix.md).

## Usage

``` r
sum_trna_groups(
  charging_data,
  level = c("anticodon", "isodecoder", "amino_acid", "gene")
)
```

## Arguments

- charging_data:

  Charging data for one or more samples, from
  [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
  or
  [`read_charging_multi()`](https://rnabioco.github.io/clover/reference/read_charging_multi.md).

- level:

  How far to group. See
  [`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md).

## Value

A tibble with one row per sample and group: every column of
`charging_data` that has a single value within each group, the summed
count and CPM columns, and `n_trnas`, the number of tRNAs added up.

## Details

Older references have a second, `-uncharged` entry for each tRNA. Its
counts stay separate, as they are for single tRNAs.

## How well reads separate similar tRNAs

It is not known how reliably nanopore reads align to the right one of
several nearly identical references. Read differences between members of
a group with care. Use
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
to list tRNAs that are close to one in another group, where a misplaced
read would also change the group's total.

## See also

[`find_split_groups()`](https://rnabioco.github.io/clover/reference/find_split_groups.md)
to find groups whose tRNAs change in opposite directions, which a sum
hides.

## Examples

``` r
charging <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "charging"
)$charging
sum_trna_groups(charging)
#> # A tibble: 300 × 12
#>    sample_id    ref    counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>        <chr>           <dbl>            <dbl>       <dbl>         <dbl>
#>  1 wt-15-ctl-01 tRNA-…           3370             7337       5239.        11406.
#>  2 wt-15-ctl-01 tRNA-…           9583            19471      14898.        30269.
#>  3 wt-15-ctl-01 tRNA-…          20816            29726      32360.        46212.
#>  4 wt-15-ctl-01 tRNA-…            635             1113        987.         1730.
#>  5 wt-15-ctl-01 tRNA-…            417              367        648.          571.
#>  6 wt-15-ctl-01 tRNA-…           1006             1746       1564.         2714.
#>  7 wt-15-ctl-01 tRNA-…           2640            22463       4104.        34921.
#>  8 wt-15-ctl-01 tRNA-…          11176            15244      17374.        23698.
#>  9 wt-15-ctl-01 tRNA-…           3019             7777       4693.        12090.
#> 10 wt-15-ctl-01 tRNA-…           5364             8498       8339.        13211.
#> # ℹ 290 more rows
#> # ℹ 6 more variables: n_trnas <int>, organism <chr>, genome <chr>,
#> #   amino_acid <chr>, anticodon <chr>, reference <chr>
```
