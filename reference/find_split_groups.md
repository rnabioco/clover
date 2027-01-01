# Find groups whose tRNAs change in opposite directions.

When one tRNA in a group goes up and another goes down, their sum can
look unchanged. `find_split_groups()` finds those groups from the
changes of the single tRNAs.

## Usage

``` r
find_split_groups(
  changes,
  level = c("anticodon", "isodecoder", "amino_acid"),
  min_change = NULL,
  min_se = 2
)
```

## Arguments

- changes:

  A data frame with one row per tRNA, from
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
  or
  [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md).

- level:

  How far to group. See
  [`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md).

- min_change:

  Smallest change that counts, in the units of `changes`. The default is
  0.05 for charging ratios and 0.5 for log2 fold changes.

- min_se:

  A change must also be at least this many standard errors from zero.
  Default `2`.

## Value

A tibble with one row per group:

- `group`, `n_trnas`

- `n_up`, `n_down`: tRNAs that go up or down by enough to count

- `n_unclear`: tRNAs with no change or no standard error, for example
  because a condition has one sample

- `split`: `TRUE` when some go up and others go down

- `lowest`, `highest`: the smallest and largest change in the group

`split = FALSE` does not show that the members agree. The change may be
too small or too variable to call.

## How well reads separate similar tRNAs

It is not known how reliably nanopore reads align to the right one of
several nearly identical references. Read differences between members of
a group with care. Use
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
to list tRNAs that are close to one in another group, where a misplaced
read would also change the group's total.

## Examples

``` r
changes <- tibble::tibble(
  ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1", "tRNA-Gly-GCC-1-1"),
  diff = c(0.2, -0.2, 0.1),
  se_diff = 0.02
)
find_split_groups(changes)
#> # A tibble: 2 × 8
#>   group        n_trnas  n_up n_down n_unclear split lowest highest
#>   <chr>          <int> <int>  <int>     <int> <lgl>  <dbl>   <dbl>
#> 1 tRNA-Ala-AGC       2     1      1         0 TRUE    -0.2     0.2
#> 2 tRNA-Gly-GCC       1     1      0         0 FALSE    0.1     0.1
```
