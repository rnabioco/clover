# Plot a query tRNA on a reference cloverleaf, highlighting differences

Draws the bundled cloverleaf for a reference tRNA and overlays how a
query tRNA differs from it, so that several queries share one layout.
Positions are matched through Sprinzl labels (see
[`diff_sprinzl()`](https://rnabioco.github.io/clover/reference/diff_sprinzl.md)):

## Usage

``` r
plot_tRNA_diff(
  trna,
  organism,
  reference_coords,
  reference_id,
  query_coords,
  query_id,
  modifications = NULL,
  output = NULL,
  mod_palette = NULL,
  position_markers = TRUE,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- trna, organism:

  The bundled reference structure, as in
  [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md).

- reference_coords, query_coords:

  Tibbles of Sprinzl coordinates as returned by
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md).
  The reference positions must correspond to the nucleotides of the
  bundled structure.

- reference_id, query_id:

  The `trna_id` of the reference and query tRNA within their coordinate
  tables.

- modifications:

  A tibble with columns `pos` (1-based position in the **query** tRNA
  sequence) and `mod1` (short modification name), such as
  [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
  output filtered to the query tRNA. The positions are translated to the
  reference layout.

- output:

  Path for the output SVG file. If `NULL` (default), writes to a
  temporary file.

- mod_palette:

  Named character vector of colors keyed by modification short name. If
  `NULL`, uses a default palette.

- position_markers:

  Logical; if `TRUE` (default), draw small grey numbers at Sprinzl
  positions 10, 20, 30, ... Unlike
  [`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md),
  these are Sprinzl labels, not sequence indices.

- show_left_out:

  Logical; if `TRUE` (default), say below the plot what was left out.
  Nothing is added when nothing was left out.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

## Value

The path to the annotated SVG file (invisibly).

## Details

- A reference position missing from the query is drawn as an empty grey
  circle with no letter.

- A position with a different base shows the query base, outlined.

- A query base with no reference position cannot sit in the reference
  layout, so it is marked by a small dot on the backbone and listed in
  the legend. Inserted bases at the 5' end are placed at the first
  nucleotide and those at the 3' end at the last.

Nothing in the reference layout moves; bases that match are drawn as in
[`plot_tRNA_structure()`](https://rnabioco.github.io/clover/reference/plot_tRNA_structure.md).

Modifications of the query are carried onto the reference layout through
the same Sprinzl matching. A modified query base that has no reference
position (an insertion) cannot be drawn and is reported in a message.

## Data shown

Two tRNA sequences, from tables of Sprinzl positions that come with
clover. See [What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## Examples

``` r
# \donttest{
ecoli <- read_sprinzl_coords(
  clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
)
t4 <- read_sprinzl_coords(
  clover_example("sprinzl/phageT4_global_coords.tsv.gz")
)
plot_tRNA_diff(
  "tRNA-Gly-TCC",
  "Escherichia coli",
  reference_coords = ecoli,
  reference_id = "tRNA-Gly-UCC-1-1",
  query_coords = t4,
  query_id = "tRNA-Gly-UCC"
)
# }
```
