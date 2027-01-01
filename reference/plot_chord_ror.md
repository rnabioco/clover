# Plot a chord diagram of modification rewiring between conditions.

Display a circlize chord diagram showing position pairs where
modification co-occurrence has changed between two conditions, based on
the ratio of odds ratios (ROR). Chords are colored by direction: gained
dependencies (positive log ROR) vs. lost dependencies (negative log
ROR).

## Usage

``` r
plot_chord_ror(
  ror_data,
  ror_cutoff = 0.5,
  gained_color = "#D55E00",
  lost_color = "#0072B2",
  sprinzl_coords = NULL,
  mods = NULL,
  title = NULL,
  transparency = 0.4,
  show_left_out = TRUE,
  source_note = NULL
)
```

## Arguments

- ror_data:

  A tibble from
  [`compute_ror_isodecoder()`](https://rnabioco.github.io/clover/reference/compute_ror_isodecoder.md)
  with columns `pos1`, `pos2`, and `log_ror`. Filter it to one
  isodecoder first, as positions from different tRNAs are otherwise
  drawn together.

- ror_cutoff:

  Minimum absolute value of `log_ror` for a chord to be drawn. Default
  `0.5`.

- gained_color:

  Color for gained dependencies (positive log ROR). Default `"#D55E00"`
  (vermillion).

- lost_color:

  Color for lost dependencies (negative log ROR). Default `"#0072B2"`
  (blue).

- sprinzl_coords:

  An optional tibble from
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md)
  used to order sectors and color by structural region.

- mods:

  An optional tibble of modification annotations (e.g., from
  [`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md))
  with columns `pos` and `mod1`. When provided along with
  `sprinzl_coords`, modification positions are highlighted as an
  annotation ring.

- title:

  Optional plot title.

- transparency:

  Transparency for chord colors. Default `0.4`.

- show_left_out:

  Logical; if `TRUE` (default), say below the plot what was left out.
  Nothing is added when nothing was left out.

- source_note:

  How much the line under the plot says about the data: `"short"`
  (default), `"full"` or `"none"`. See
  [`set_data_source()`](https://rnabioco.github.io/clover/reference/set_data_source.md).

## Value

`invisible(NULL)`. Called for its side effect of producing a base
graphics plot.

## Data shown

Changes between conditions in the odds ratios of modification calls. It
starts from the `odds_ratios_filtered` files of the pipeline. See [What
clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) for every
file and calculation.

## Examples

``` r
# \donttest{
results <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "odds_ratios"
)
or_data <- clean_odds_ratios(results$odds_ratios)
is_ctl <- grepl("ctl", or_data$sample_id)
ror <- compute_ror_isodecoder(
  aggregate_or_isodecoder(or_data[!is_ctl, ]),
  aggregate_or_isodecoder(or_data[is_ctl, ])
)
plot_chord_ror(ror[grepl("Glu-TTC", ror$isodecoder), ])

# }
```
