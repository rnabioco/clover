# Find tRNAs that are nearly the same as another in the reference.

List pairs of tRNAs whose sequences, without adapters, differ by only a
few bases. By default only pairs with different anticodons are listed:
if reads from one were placed on the other, grouping by anticodon would
not hide it.

## Usage

``` r
find_similar_trnas(
  fasta,
  reference_table,
  max_bases = 2,
  different_anticodon = TRUE
)
```

## Arguments

- fasta:

  The alignment reference: a path to a FASTA file or a
  [Biostrings::DNAStringSet](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html).

- reference_table:

  Its table, from
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  or
  [`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md),
  or a path to a saved one. It says where the tRNA is in each entry.

- max_bases:

  Largest number of bases that may differ. A changed, a missing and an
  extra base each count as one. Default `2`.

- different_anticodon:

  If `TRUE` (default), list only pairs with different anticodons. If
  `FALSE`, list all pairs. With `max_bases = 0`, that gives the tRNAs
  with identical sequences.

## Value

A tibble with `name`, `anticodon`, `similar_to`, `similar_anticodon` and
`n_bases`, the number of bases that differ. Each pair appears twice,
once for each tRNA. Entries whose tRNA has no known start and end are
left out, with a warning.

## Details

The list describes the reference, not the data. It does not show that
reads are misplaced.

## Examples

``` r
fasta <- clover_example("ecoli/validated.fa.gz")
tbl <- create_reference_table(
  fasta,
  organism = c(host = "Escherichia coli", phage = "T4 phage")
)
find_similar_trnas(fasta, tbl)
#> # A tibble: 0 × 5
#> # ℹ 5 variables: name <chr>, anticodon <chr>, similar_to <chr>,
#> #   similar_anticodon <chr>, n_bases <int>
```
