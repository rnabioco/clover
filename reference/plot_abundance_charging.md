# Plot abundance changes versus charging ratio changes.

Creates a scatter plot comparing tRNA abundance changes (from DESeq2)
with charging ratio changes on a single plot. The color and shape of a
point say which of the two changed significantly: abundance, charging,
both or neither. tRNAs with a significant change are labeled with
[`ggrepel::geom_text_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html).

## Usage

``` r
plot_abundance_charging(
  deseq_res,
  charging_diffs,
  lab_col = "ref",
  padj_cutoff = 0.05,
  max_overlaps = 20,
  point_size = 2,
  label_size = 3,
  shorten = TRUE,
  source_col = NULL,
  error_bars = TRUE,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- deseq_res:

  A tibble from
  [`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md)
  with at least `ref`, `log2FoldChange`, and `padj` columns. When
  `error_bars` is `TRUE`, an `lfcSE` column is also expected.

- charging_diffs:

  The `per_trna` tibble from
  [`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md),
  or a tibble from
  [`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md).
  Needs `ref` and `diff` columns, and a `padj` column to show which
  charging changes are significant.

- lab_col:

  Column name (string) used for point labels. Default `"ref"`.

- padj_cutoff:

  Numeric; significance threshold for `padj`, used for both abundance
  and charging. Default `0.05`.

- max_overlaps:

  Maximum number of overlapping labels passed to
  [`ggrepel::geom_text_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html).
  Default `20`.

- point_size:

  Numeric size for
  [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html).
  Default `2`.

- label_size:

  Numeric size for
  [`ggrepel::geom_text_repel()`](https://ggrepel.slowkow.com/reference/geom_text_repel.html).
  Default `3`.

- shorten:

  Logical; if `TRUE` (default), shorten tRNA names in point labels, such
  as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that would share a label
  keep more of their name, so each has its own.

- source_col:

  Optional column name (string) for faceting, e.g., `"source"` to
  separate host and phage tRNAs. When provided, the column must exist in
  `deseq_res`. Default `NULL`.

- error_bars:

  Logical; if `TRUE` (default), draw horizontal error bars for the
  abundance change (`lfcSE`) on labeled points. Requires an `lfcSE`
  column in `deseq_res`.

- show_left_out:

  Logical; if `TRUE` (default), say below the plot what was left out.
  Nothing is added when nothing was left out.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

## Value

A ggplot object.

## Details

Showing which charging changes are significant takes adjusted p-values,
which
[`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md)
calculates and
[`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md)
does not. Without them, the points show abundance changes only, and a
line under the plot says that charging was not tested.

## Data shown

Charged and uncharged read counts for each tRNA. It starts from the
`charging.cpm` files of the pipeline. See [What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## Examples

``` r
deseq_res <- tibble::tibble(
  ref = paste0("tRNA-", 1:6),
  log2FoldChange = c(1, -1, 0.5, -0.5, 2, -2),
  padj = c(0.01, 0.02, 0.5, 0.6, 0.001, 0.003)
)
charging_diffs <- tibble::tibble(
  ref = paste0("tRNA-", 1:6),
  diff = c(0.1, -0.02, 0.05, -0.3, -0.2, 0.15),
  padj = c(0.03, 0.7, 0.4, 0.001, 0.01, 0.02)
)
plot_abundance_charging(deseq_res, charging_diffs)
```
