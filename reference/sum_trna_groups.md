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
#> # A tibble: 600 × 12
#>    sample_id    ref    counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>        <chr>           <dbl>            <dbl>       <dbl>         <dbl>
#>  1 wt-15-ctl-01 tRNA-…            992              931       1542.        1447. 
#>  2 wt-15-ctl-01 tRNA-…           2378             6406       3697.        9959. 
#>  3 wt-15-ctl-01 tRNA-…           2133             1543       3316.        2399. 
#>  4 wt-15-ctl-01 tRNA-…           7450            17928      11582.       27871. 
#>  5 wt-15-ctl-01 tRNA-…           5249             1710       8160.        2658. 
#>  6 wt-15-ctl-01 tRNA-…          15567            28016      24200.       43553. 
#>  7 wt-15-ctl-01 tRNA-…            137              128        213.         199. 
#>  8 wt-15-ctl-01 tRNA-…            498              985        774.        1531. 
#>  9 wt-15-ctl-01 tRNA-…            141               42        219.          65.3
#> 10 wt-15-ctl-01 tRNA-…            276              325        429.         505. 
#> # ℹ 590 more rows
#> # ℹ 6 more variables: n_trnas <int>, organism <chr>, genome <chr>,
#> #   amino_acid <chr>, anticodon <chr>, reference <chr>
```
