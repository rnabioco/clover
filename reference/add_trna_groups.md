# Add a column that groups similar tRNAs.

Eukaryotic genomes hold hundreds of tRNA genes, and many differ by a
base or two. `add_trna_groups()` says which group each row belongs to,
so that a figure can start with one row per anticodon and a group can
then be opened with
[`dplyr::filter()`](https://dplyr.tidyverse.org/reference/filter.html).

## Usage

``` r
add_trna_groups(
  data,
  level = c("anticodon", "isodecoder", "amino_acid", "gene")
)
```

## Arguments

- data:

  A data frame with a `ref` column, such as results from
  [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md),
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
  or
  [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md).
  A `name` column from a reference table is used if there is one.
  Otherwise the tRNA is read from `ref`.

- level:

  How far to group:

  - `"anticodon"` (default): `tRNA-Ala-AGC`

  - `"isodecoder"`: `tRNA-Ala-AGC-1`, genes with the same number after
    the anticodon. In GtRNAdb names these usually share a mature
    sequence.

  - `"amino_acid"`: `tRNA-Ala`

  - `"gene"`: `tRNA-Ala-AGC-1-1`, no grouping

## Value

`data` with a `group` column. Rows whose name is not understood are
their own group.

## Details

Nuclear, mitochondrial, chloroplast, host and phage tRNAs are never put
in one group: `mito-`, `cp-` and `phage-` stay in the group's name.

## How well reads separate similar tRNAs

It is not known how reliably nanopore reads align to the right one of
several nearly identical references. Read differences between members of
a group with care. Use
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
to list tRNAs that are close to one in another group, where a misplaced
read would also change the group's total.

## Examples

``` r
charging <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "charging"
)$charging
grouped <- add_trna_groups(charging)

# Open one group into its tRNAs
dplyr::filter(grouped, group == "tRNA-Ala-GGC")
#> # A tibble: 12 × 13
#>    sample_id    ref    counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>        <chr>           <dbl>            <dbl>       <dbl>         <dbl>
#>  1 wt-15-ctl-01 host-…           1347             3344       2094.         5199.
#>  2 wt-15-ctl-01 host-…           2023             3993       3145.         6207.
#>  3 wt-15-ctl-02 host-…           1656             3755       1989.         4510.
#>  4 wt-15-ctl-02 host-…           2372             4264       2849.         5122.
#>  5 wt-15-ctl-03 host-…            405              591       1269.         1852.
#>  6 wt-15-ctl-03 host-…            434              693       1360.         2172.
#>  7 wt-15-inf-01 host-…            829             3000       1650.         5971.
#>  8 wt-15-inf-01 host-…           1202             3734       2392.         7432.
#>  9 wt-15-inf-02 host-…           2032             5448       1394.         3738.
#> 10 wt-15-inf-02 host-…           2664             6604       1828.         4531.
#> 11 wt-15-inf-03 host-…           4687             9403       2064.         4141.
#> 12 wt-15-inf-03 host-…           6290            10711       2770.         4717.
#> # ℹ 7 more variables: name <chr>, organism <chr>, genome <chr>,
#> #   amino_acid <chr>, anticodon <chr>, reference <chr>, group <chr>
```
