# Plot per-position base-calling error profiles.

Create a line plot of per-position base-calling error rates, faceted by
tRNA and colored by condition. Optionally overlay vertical dashed lines
at known modification positions.

## Usage

``` r
plot_bcerror_profile(
  data,
  refs = NULL,
  mods = NULL,
  colors = c(ctl = "#0072B2", inf = "#D55E00"),
  ncol = 1,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- data:

  A summarized bcerror tibble with columns `ref`, `pos`, `condition`,
  and `mean_error`.

- refs:

  Character vector of tRNA names to plot (filters `data$ref`). If `NULL`
  (default), all tRNAs are plotted.

- mods:

  Optional tibble with `ref` and `pos` columns marking modification
  positions (e.g., from
  [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)).

- colors:

  Named character vector of colors for conditions. Default
  `c(ctl = "#0072B2", inf = "#D55E00")`. Conditions without a named
  color get one from a colorblind-friendly palette.

- ncol:

  Number of columns for
  [`ggplot2::facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html).
  Default `1`.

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

Base-calling error at each position, averaged over replicates. It starts
from the `bcerror` files of the pipeline. See [What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## Examples

``` r
df <- tidyr::expand_grid(
  ref = c("tRNA-Ala", "tRNA-Gly"),
  pos = 1:20,
  condition = c("ctl", "inf")
)
df$mean_error <- runif(nrow(df), 0, 0.3)
plot_bcerror_profile(df)
```
