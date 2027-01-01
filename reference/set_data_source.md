# Say where the data in a table came from

Every clover plot has a line under it that says what data it shows, such
as "Data: base-calling error, wt - tb". The clover functions that read
and compare data record this in the table. Use `set_data_source()` for a
table made without them, or after a step that drops the record, such as
[`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html).

## Usage

``` r
set_data_source(data, type, compared = NULL)
```

## Arguments

- data:

  A table to plot.

- type:

  What was measured, such as `"base-calling error"` or
  `"modification calls"`.

- compared:

  The conditions, such as `"wt - tb"` for a difference, or the one
  condition or sample that the table is about.

## Value

`data`, with its source recorded.

## The line under a plot

The `source_note` argument of each plot sets how much the line says:
`"short"` names the data and the conditions, samples or tRNAs, `"full"`
adds cutoffs, what the marks mean and software versions, and `"none"`
leaves the line out. `options(clover.source_note = "full")` sets it for
a whole session.

If the source was not recorded, the line gives the column name and says
"source not recorded".

## See also

[What clover reads and
makes](https://rnabioco.github.io/clover/articles/data.html) lists the
files that clover reads and what each plot shows.

## Examples

``` r
changes <- tibble::tibble(
  ref = "tRNA-Ala-GGC-1-1",
  diff = 0.1,
  se_diff = 0.02
)
changes <- set_data_source(changes, "acid northern blots", "wt - mutant")
plot_charging_diffs(changes)
```
