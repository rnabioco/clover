# Plot per-tRNA charging ratios.

Create a box-and-jitter plot of raw charging ratios grouped by
condition.

## Usage

``` r
plot_charging_ratios(
  data,
  group_col = "condition",
  facet_col = NULL,
  shorten = TRUE,
  point_size = 0.8,
  point_alpha = 0.4,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- data:

  A tibble with at least `ref`, `charging_ratio`, and the column named
  by `group_col`. Compute `charging_ratio` from
  [`read_charging()`](https://rnabioco.github.io/clover/reference/read_charging.md)
  output as `counts_charged / (counts_charged + counts_uncharged)`.

- group_col:

  Column name (string) for the x-axis grouping variable (e.g.,
  `"condition"`). Default `"condition"`.

- facet_col:

  Optional column name (string) for faceting (e.g., `"strain"`). Default
  `NULL`.

- shorten:

  Logical; if `TRUE` (default), shorten tRNA names in panel titles, such
  as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that would share a label
  keep more of their name, so each has its own.

- point_size:

  Numeric size for
  [`ggplot2::geom_jitter()`](https://ggplot2.tidyverse.org/reference/geom_jitter.html).
  Default `0.8`.

- point_alpha:

  Numeric alpha for jittered points. Default `0.4`.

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

## Examples

``` r
df <- tibble::tibble(
  ref = rep(paste0("tRNA-Ala-AGC-", 1:3, "-1"), each = 6),
  condition = rep(c("ctl", "inf"), each = 3, times = 3),
  charging_ratio = runif(18, 0.3, 0.9)
)
plot_charging_ratios(df)
```
