# Summarize charging or abundance for nuclear and mitochondrial tRNAs.

Nuclear and mitochondrial tRNAs are mostly charged by different enzymes,
so it matters whether a change happens in one set, the other or both.
`summarize_by_genome()` gives one value per sample, genome and group of
tRNAs, and
[`plot_by_genome()`](https://rnabioco.github.io/clover/reference/plot_by_genome.md)
draws them side by side.

## Usage

``` r
summarize_by_genome(
  charging_data,
  measure = c("charging", "abundance"),
  level = c("anticodon", "isodecoder", "amino_acid", "gene"),
  min_count = 50,
  entries = NULL
)
```

## Arguments

- charging_data:

  Charging data with `sample_id` and `genome` columns, from
  [`read_pipeline_results()`](https://rnabioco.github.io/clover/reference/read_pipeline_results.md)
  or
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md).
  When entry names do not say which tRNAs are nuclear, supply a
  reference table made with
  `create_reference_table(genome = "nuclear")`.

- measure:

  `"charging"` for the share of a group's reads that are charged, or
  `"abundance"` for the group's reads as a percentage of all nuclear and
  mitochondrial tRNA reads in the sample.

- level:

  How far to group. See
  [`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md).

- min_count:

  Leave out a group in a sample with fewer reads than this. Default
  `50`.

- entries:

  Only matters for older references, which have a second, `-uncharged`
  entry for each tRNA. The default follows the rest of clover:
  `"charged"` for charging, as in
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md),
  and `"all"` for abundance. Many reads can sit on the uncharged
  entries, so check how the choice affects your data.

## Value

A tibble with `sample_id`, `genome`, `group`, `amino_acid`, `label` (the
group without `mito-` and `tRNA-`, the same in both genomes), `n_trnas`,
`reads`, `value`, and any column of `charging_data` with one value per
sample, such as `condition`.

## What abundance means here

The library captures tRNAs with a mature 3' end, so abundance is the
share of that pool, not of all tRNA in the cell. It is also relative: if
nuclear tRNAs go up, mitochondrial ones go down even when their number
is unchanged.

## How well reads separate similar tRNAs

It is not known how reliably nanopore reads align to the right one of
several nearly identical references. Read differences between members of
a group with care. Use
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
to list tRNAs that are close to one in another group, where a misplaced
read would also change the group's total.

## Examples

``` r
charging <- tibble::tibble(
  sample_id = "s1",
  ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1", "mito-tRNA-Ala-TGC"),
  genome = c("nuclear", "nuclear", "mitochondrial"),
  counts_charged = c(80, 60, 30),
  counts_uncharged = c(20, 40, 70)
)
summarize_by_genome(charging)
#> # A tibble: 2 × 8
#>   sample_id genome        group             amino_acid label n_trnas reads value
#>   <chr>     <fct>         <chr>             <chr>      <chr>   <int> <dbl> <dbl>
#> 1 s1        nuclear       tRNA-Ala-AGC      Ala        Ala-…       2   200   0.7
#> 2 s1        mitochondrial mito-tRNA-Ala-TGC Ala        Ala-…       1   100   0.3
```
