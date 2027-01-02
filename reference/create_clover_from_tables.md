# Create a clover object from your own tables.

Make the same kind of object as
[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
from tables of data, so that you can use tRNA counts from any method or
lab. You need two tables: read counts and samples. For output of the
aa-tRNA-seq pipeline, use
[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md),
which finds and reads the files for you.

## Usage

``` r
create_clover_from_tables(
  counts,
  sample_info,
  charging = NULL,
  bcerror = NULL,
  odds_ratios = NULL,
  min_count = 10,
  reference_table = NULL
)
```

## Arguments

- counts:

  A data frame of read counts, with one row per tRNA and sample.

- sample_info:

  A data frame of samples, with one row per sample. The object keeps the
  samples in this order.

- charging, bcerror, odds_ratios:

  Optional data frames. Any that you leave out are absent from the
  object.

- min_count:

  Minimum total count across all samples for a tRNA to be kept in the
  count matrix. Default `10`. A message names the tRNAs left out.

- reference_table:

  Optional table that says what each tRNA is, such as its organism,
  genome and a name to use in plots: a data frame with a `ref` column,
  or a path to one.
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  makes one from the sequences that reads were aligned to. You can also
  write your own with any of its columns.

## Value

A
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with:

- **assay "counts"**: count matrix, one row per tRNA and one column per
  sample

- **colData**: `sample_info`

- **rowData**: the tRNA names, in `ref`, and the columns of
  `reference_table` if you supplied one

- **metadata**: list with `$charging`, `$bcerror`, `$odds_ratios` and
  `$reference_table`, for the tables you supplied. The first three also
  get the columns that
  [`add_reference_info()`](https://rnabioco.github.io/clover/reference/add_reference_info.md)
  adds

## Columns to supply

Every table can have more columns than these. In all of them, `ref` is
the tRNA name and `sample_id` is the sample name.

|  |  |  |  |
|----|----|----|----|
| Table | Needed? | One row per | Columns |
| `counts` | Yes | tRNA and sample | `ref`, `sample_id`, `count` (number of reads) |
| `sample_info` | Yes | sample | `sample_id`, and any columns that describe the sample, such as `condition` |
| `charging` | No | tRNA and sample | `ref`, `sample_id`, `counts_charged`, `counts_uncharged` (reads with and without an amino acid) |
| `bcerror` | No | tRNA, sample and position | `ref`, `sample_id`, `pos`, `error_rate` (fraction of reads with a base-calling error) |
| `odds_ratios` | No | tRNA, sample and pair of positions | `ref`, `sample_id`, `pos1`, `pos2`, `odds_ratio`, `log_odds_ratio`, `p_value`, `total_obs` (reads covering both positions) |

Count positions from 1 at the first base of the tRNA, leaving out
adapters.
[`filter_linkages()`](https://rnabioco.github.io/clover/reference/filter_linkages.md)
also needs a `p_adjusted` column in `odds_ratios`.

## If your counts are laid out differently

- **Each sample has its own column:** reshape the table with
  [`tidyr::pivot_longer()`](https://tidyr.tidyverse.org/reference/pivot_longer.html),
  as in the second example.

- **Each sample has its own file:** read the files into a list named by
  sample, then join them with
  `dplyr::bind_rows(tables, .id = "sample_id")`.

- **The table also has other RNAs, such as mRNA:** remove those rows
  first. The function treats every row as a tRNA.

## Checks

The function stops and names the problem if a column is missing, if
`counts` and `sample_info` have different samples, if a tRNA has two
counts for one sample, or if a count is missing or negative. It warns if
an optional table lacks some of the samples, or has tRNAs that are not
in `counts`.

A tRNA with no row for a sample gets a count of 0 in that sample. Counts
are rounded to whole numbers, because
[`run_deseq()`](https://rnabioco.github.io/clover/reference/run_deseq.md)
needs them, with a message if any count changes. Supply read counts, not
normalized values such as counts per million.

## See also

[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
for output of the aa-tRNA-seq pipeline.

## Examples

``` r
counts <- data.frame(
  ref = rep(c("tRNA-Ala-GGC-1-1", "tRNA-Glu-TTC-1-1"), each = 4),
  sample_id = rep(c("ctl-1", "ctl-2", "inf-1", "inf-2"), times = 2),
  count = c(120, 135, 60, 72, 300, 280, 310, 295)
)
samples <- data.frame(
  sample_id = c("ctl-1", "ctl-2", "inf-1", "inf-2"),
  condition = c("ctl", "ctl", "inf", "inf")
)

se <- create_clover_from_tables(counts, sample_info = samples)
SummarizedExperiment::assay(se, "counts")
#>                  ctl-1 ctl-2 inf-1 inf-2
#> tRNA-Ala-GGC-1-1   120   135    60    72
#> tRNA-Glu-TTC-1-1   300   280   310   295
SummarizedExperiment::colData(se)
#> DataFrame with 4 rows and 2 columns
#>         sample_id   condition
#>       <character> <character>
#> ctl-1       ctl-1         ctl
#> ctl-2       ctl-2         ctl
#> inf-1       inf-1         inf
#> inf-2       inf-2         inf

# A table with one column per sample
wide <- data.frame(
  tRNA = c("tRNA-Ala-GGC-1-1", "tRNA-Glu-TTC-1-1"),
  "ctl-1" = c(120, 300),
  "ctl-2" = c(135, 280),
  "inf-1" = c(60, 310),
  "inf-2" = c(72, 295),
  check.names = FALSE
)
counts <- wide |>
  dplyr::rename(ref = tRNA) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(samples$sample_id),
    names_to = "sample_id",
    values_to = "count"
  )
create_clover_from_tables(counts, sample_info = samples)
#> class: SummarizedExperiment 
#> dim: 2 4 
#> metadata(0):
#> assays(1): counts
#> rownames(2): tRNA-Ala-GGC-1-1 tRNA-Glu-TTC-1-1
#> rowData names(1): ref
#> colnames(4): ctl-1 ctl-2 inf-1 inf-2
#> colData names(2): sample_id condition
```
