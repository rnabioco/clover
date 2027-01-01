# Plot per-tRNA charging ratio differences.

Create a dot plot with error bars showing the difference in charging
ratio between two conditions for each tRNA. Consumes the tibble returned
by
[`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md).

## Usage

``` r
plot_charging_diffs(
  data,
  point_size = 2.5,
  source_col = NULL,
  label_col = "ref",
  shorten = TRUE,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- data:

  A tibble from
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
  with at least `ref` (factor), `diff`, and `se_diff` columns.

- point_size:

  Numeric size for
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html).
  Default `2.5`.

- source_col:

  Optional column name (string) for faceting, e.g., `"source"` to
  separate host and phage tRNAs. Default `NULL`.

- label_col:

  Column name (string) to use for y-axis labels. Default `"ref"`.

- shorten:

  Logical; if `TRUE` (default), shorten tRNA names on the y-axis, such
  as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that would share a label
  keep more of their name, so each has its own.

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
  ref = forcats::fct_inorder(paste0("tRNA-", 1:5)),
  diff = c(-0.1, -0.05, 0.02, 0.08, 0.15),
  se_diff = rep(0.03, 5)
)
plot_charging_diffs(df)
```
