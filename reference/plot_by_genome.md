# Plot nuclear and mitochondrial tRNAs side by side.

Each row is a group of tRNAs, with nuclear tRNAs in the left panel and
mitochondrial tRNAs in the right. Small points are samples and large
points are means. A row with points in one panel only means that the
other genome has no such tRNA, or too few reads.

## Usage

``` r
plot_by_genome(
  data,
  condition_col = "condition",
  colors = NULL,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- data:

  Output of
  [`summarize_by_genome()`](https://rnabioco.github.io/clover/reference/summarize_by_genome.md).

- condition_col:

  Column with the condition to color by, or `NULL`. Default
  `"condition"`.

- colors:

  Colors for the conditions. The default is the Okabe-Ito palette.

- show_left_out:

  Logical; if `TRUE` (default), say below the plot what was left out.
  Nothing is added when nothing was left out.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

## Value

A ggplot object.

## Data shown

Charged and uncharged read counts for each tRNA. It starts from the
`charging.cpm` files of the pipeline. See [What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## What abundance means here

The library captures tRNAs with a mature 3' end, so abundance is the
share of that pool, not of all tRNA in the cell. It is also relative: if
nuclear tRNAs go up, mitochondrial ones go down even when their number
is unchanged.

## Examples

``` r
charging <- tibble::tibble(
  sample_id = rep(c("ctl_1", "trt_1"), each = 3),
  condition = rep(c("control", "treated"), each = 3),
  ref = rep(c("tRNA-Ala-AGC-1-1", "tRNA-Gly-GCC-1-1", "mito-tRNA-Ala-TGC"), 2),
  genome = rep(c("nuclear", "nuclear", "mitochondrial"), 2),
  counts_charged = c(80, 60, 70, 78, 62, 30),
  counts_uncharged = c(20, 40, 30, 22, 38, 70)
)
plot_by_genome(summarize_by_genome(charging))
```
