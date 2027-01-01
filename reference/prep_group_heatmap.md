# Prepare a position heatmap with one row per group of tRNAs.

[`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
gives one row per tRNA, which is too many to read for most eukaryotes.
`prep_group_heatmap()` gives one row per anticodon, or another level,
for
[`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md).
It also marks positions where the tRNAs in a group are not alike.

## Usage

``` r
prep_group_heatmap(
  data,
  sprinzl_coords,
  value_col = "delta",
  level = c("anticodon", "isodecoder", "amino_acid", "gene"),
  weight_col = NULL,
  bases = c("auto", "standard", "all")
)
```

## Arguments

- data:

  A data frame with `ref`, `pos` and a value column, such as the output
  of
  [`compute_bcerror_delta()`](https://rnabioco.github.io/clover/reference/compute_bcerror_delta.md),
  with one row per tRNA and position. Rows for `-uncharged` entries are
  left out.

- sprinzl_coords:

  Sprinzl coordinates from
  [`read_sprinzl_coords()`](https://rnabioco.github.io/clover/reference/read_sprinzl_coords.md),
  including the `residue` column. To show nuclear and mitochondrial
  tRNAs together, combine their tables with
  [`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html).

- value_col:

  Column with the value to show. Default `"delta"`.

- level:

  How far to group. See
  [`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md).

- weight_col:

  Column with a weight for each row, such as the number of reads at that
  position over all samples. The default, `NULL`, counts each tRNA
  equally. See below.

- bases:

  Which bases to show. Some tRNAs have bases that Sprinzl numbering has
  no number for. `"standard"` leaves them out and names them in a
  message. `"all"` gives each its own column beside the base it follows,
  named like `"20b+1"`. Two tRNAs in the same such column both have an
  extra base there, but the two bases may not match. `"auto"` (default)
  shows all bases when every tRNA is for the same amino acid.

## Value

A tibble with one row per group and position:

- `group`, and `sprinzl_label` as a factor ordered from 5' to 3'

- the value column, named as in `data`

- `n_trnas`: tRNAs in the group

- `n_lacking`: tRNAs in the group that do not have this position

- `n_used`: tRNAs that went into the value

- `bases`: the bases at this position with the number of tRNAs that have
  each, such as `"A:7 G:3"`

- `mixed`: `TRUE` when the tRNAs have different bases here, or when some
  lack the position

- `lowest`, `highest`: the smallest and largest value of a single tRNA

## How a group's value is computed

The value is the mean over the tRNAs that have the position, whichever
base they have. A tRNA that lacks the position is left out, not counted
as zero. If only some tRNAs carry the modified base, the mean is
therefore smaller than the change in those tRNAs, and if some go up and
others go down, the mean can be near zero. Look at `mixed`, `bases`,
`lowest` and `highest`, or open the group with
[`add_trna_groups()`](https://rnabioco.github.io/clover/reference/add_trna_groups.md),
before reading a pale cell as no change.

[`plot_mod_heatmap()`](https://rnabioco.github.io/clover/reference/plot_mod_heatmap.md)
draws a gray cell both where no tRNA in the group has the position and
where none has a usable value. `n_used` is 0 for the second.

Without `weight_col`, a tRNA with few reads counts as much as one with
many, and the pipeline reports an error rate of 0 for a tRNA with no
reads. Filter out positions with few reads first, or give the reads as
weights. Rows with a missing value, or a missing or zero weight, are not
used. Take the difference between conditions for each tRNA first, as
[`compute_bcerror_delta()`](https://rnabioco.github.io/clover/reference/compute_bcerror_delta.md)
does. If the reads were pooled first, a change in which tRNA is abundant
would look like a change in modification.

## How well reads separate similar tRNAs

It is not known how reliably nanopore reads align to the right one of
several nearly identical references. Read differences between members of
a group with care. Use
[`find_similar_trnas()`](https://rnabioco.github.io/clover/reference/find_similar_trnas.md)
to list tRNAs that are close to one in another group, where a misplaced
read would also change the group's total.

## Examples

``` r
coords <- read_sprinzl_coords(
  clover_example("sprinzl/hg38_global_coords.tsv.gz")
)
ala <- dplyr::filter(coords, grepl("^tRNA-Ala", trna_id))
# Made-up values
changes <- tibble::tibble(
  ref = ala$trna_id,
  pos = ala$pos,
  delta = ifelse(ala$sprinzl_label == "34", 0.2, 0)
)
heatmap <- prep_group_heatmap(changes, coords)

# Dots mark positions where the tRNAs in a group are not alike
plot_mod_heatmap(
  heatmap,
  value_col = "delta",
  ref_col = "group",
  cluster = FALSE,
  highlight_col = "mixed"
)
```
