# Plot identity elements for multiple tRNAs in a grid

Generates a combined SVG showing tRNA cloverleaf structures arranged in
a grid, each annotated with aminoacylation identity elements. Inspired
by Figure 2 of Giege & Eriani (2023).

## Usage

``` r
plot_identity_panel(
  trnas,
  organism,
  sprinzl_coords,
  output = NULL,
  outline_palette = NULL,
  ncol = NULL,
  gap = 20,
  source_note = NULL,
  ...
)
```

## Arguments

- trnas:

  Character vector of tRNA identifiers (e.g.,
  `c("tRNA-Ala-AGC", "tRNA-Phe-GAA")`).

- organism:

  Character string specifying the organism name.

- sprinzl_coords:

  A tibble of Sprinzl coordinates as returned by
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md).

- output:

  Path for the output SVG file. If `NULL` (default), writes to a
  temporary file.

- outline_palette:

  Named character vector of colors keyed by strength. Default uses red
  for strong and blue for weak.

- ncol:

  Number of columns in the panel grid. If `NULL` (default), all tRNAs
  are placed in a single row.

- gap:

  Gap in SVG units between panels. Default 20.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

- ...:

  Additional arguments passed to
  [`plot_identity_structure()`](https://rnabioco.github.io/clover/reference/plot_identity_structure.md).

## Value

The path to the combined SVG file (invisibly).

## Data shown

Published identity elements, from Giegé and Eriani (2023). See [What
clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## Examples

``` r
# \donttest{
coords <- read_sprinzl_coords(
  clover_example("sprinzl/sacCer_global_coords.tsv.gz")
)
plot_identity_panel(
  c("tRNA-Ala-AGC", "tRNA-Asp-GTC"),
  "Saccharomyces cerevisiae",
  coords
)
# }
```
