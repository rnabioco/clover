# Rename tRNAs without aligning again.

tRNA names come from the reference that reads were aligned to.
`rename_trnas()` gives tRNAs new names in a clover object, or in a
single table, so that they match another table or read the way you want
in a plot.

## Usage

``` r
rename_trnas(x, names = NULL, pattern = NULL, replacement = NULL)
```

## Arguments

- x:

  A clover object from
  [`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
  or
  [`create_clover_from_tables()`](https://rnabioco.github.io/clover/reference/create_clover_from_tables.md),
  or a data frame with a `ref` column, such as a reference table or the
  output of
  [`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md).

- names:

  Old and new names: a data frame with the columns `old` and `new`, or a
  character vector of new names, named by the old ones. An old name can
  be the aligned name or the current `name`. tRNAs that are not listed
  keep their names.

- pattern, replacement:

  Instead of `names`, a regular expression to find in each name and the
  text to put in its place, as in
  [`sub()`](https://rdrr.io/r/base/grep.html). The pattern is looked for
  in the current `name`, and then in the aligned name if the current one
  doesn't have it.

## Value

`x` with the new names. In a clover object, they are in the row data,
the reference table and every table in the metadata.

The function stops if two different tRNAs would get the same name. Older
references list each tRNA twice, as `X` and `X-uncharged`. Those two
entries are one tRNA and share its name.

## Details

The new names go in the `name` column. `ref` and the row names of the
count matrix keep the names from the alignment, so every result can be
traced back to it, and code that looks up rows by those names keeps
working. Plots, groups and
[`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
use `name` when a table has it.

## What renaming can't do

It can't add a tRNA that the reference lacked, or separate identical
tRNAs that were merged before alignment. Those need a new alignment.

## Tables made outside the object

Some steps return tables with only the aligned names, such as
[`tidy_deseq_results()`](https://rnabioco.github.io/clover/reference/tidy_deseq_results.md),
or your own
[`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
by `ref`. To put the new names back, call `rename_trnas()` on the
result, or
[`add_reference_info()`](https://rnabioco.github.io/clover/reference/add_reference_info.md)
with the object's table, `S4Vectors::metadata(se)$reference_table`.

## See also

[`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md),
whose `name` column you can also edit before loading data.

## Examples

``` r
se <- create_clover(clover_example("ecoli/config.yaml"))

# One tRNA
renamed <- rename_trnas(se, c("host-tRNA-Glu-TTC-1-1" = "Glu2"))

# Every name that starts with "phage-"
renamed <- rename_trnas(se, pattern = "^phage-", replacement = "phageT4-")
info <- SummarizedExperiment::rowData(renamed)
tail(info[c("ref", "name")], 3)
#> DataFrame with 3 rows and 2 columns
#>                                   ref                 name
#>                           <character>          <character>
#> phage-tRNA-Pro-TGG phage-tRNA-Pro-TGG phageT4-tRNA-Pro-TGG
#> phage-tRNA-Ser-TGA phage-tRNA-Ser-TGA phageT4-tRNA-Ser-TGA
#> phage-tRNA-Thr-TGT phage-tRNA-Thr-TGT phageT4-tRNA-Thr-TGT
```
