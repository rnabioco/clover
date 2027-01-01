# Plot tRNA structure with identity element overlays

Generates a tRNA cloverleaf structure SVG with aminoacylation identity
elements highlighted as colored outlines. Strong determinants are shown
in red, weak determinants in blue.

## Usage

``` r
plot_identity_structure(
  trna,
  organism,
  sprinzl_coords,
  trna_id = NULL,
  amino_acid = NULL,
  outline_palette = NULL,
  show_left_out = TRUE,
  source_note = NULL,
  ...
)
```

## Arguments

- trna:

  Character string identifying the tRNA (e.g., `"tRNA-Ala-AGC"`). Use
  [`structure_trnas()`](https://rnabioco.github.io/clover/reference/structure_trnas.md)
  to list available tRNAs.

- organism:

  Character string specifying the organism name (e.g.,
  `"Saccharomyces cerevisiae"`).

- sprinzl_coords:

  A tibble of Sprinzl coordinates as returned by
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md).

- trna_id:

  Character string identifying the tRNA in `sprinzl_coords` (e.g.,
  `"tRNA-Ala-AGC-1-1"`). If `NULL` (default), auto-detected from `trna`
  by converting the anticodon to RNA (T to U) and matching the first
  Sprinzl entry.

- amino_acid:

  Optional 3-letter amino acid code. If `NULL` (default), extracted from
  the `trna` name.

- outline_palette:

  Named character vector of colors keyed by strength (`"strong"`,
  `"weak"`). Default uses red for strong and blue for weak determinants.

- show_left_out:

  Logical; if `TRUE` (default), say below the plot what was left out.
  Nothing is added when nothing was left out.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

- ...:

  Additional arguments passed to
  [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md).

## Value

The path to the annotated SVG file (invisibly).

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
plot_identity_structure(
  "tRNA-Ala-AGC", "Saccharomyces cerevisiae", coords
)
# }
```
