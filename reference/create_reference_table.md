# Describe every entry in an alignment reference.

Nanopore tRNA reads are aligned to one FASTA that describes every tRNA
in the sample: host and phage, nuclear and mitochondrial, and in older
references a second, `-uncharged` entry for each tRNA.
`create_reference_table()` makes a table with one row per FASTA entry,
so that these facts can be read from columns instead of from the entry
names. It works on any reference, whichever adapters it was built with,
including one without adapters.

## Usage

``` r
create_reference_table(
  fasta,
  sequences = NULL,
  bases_before = NULL,
  bases_after = NULL,
  organism = NULL,
  genome = NULL
)
```

## Arguments

- fasta:

  Path to a FASTA file, or a
  [Biostrings::DNAStringSet](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html).
  As in an aligner, an entry's name ends at the first space.

- sequences:

  tRNA sequences without adapters, used to find the tRNA in each entry:
  a path to a FASTA file, a
  [Biostrings::DNAStringSet](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html)
  or a character vector. The default, `NULL`, uses the tRNAs in clover's
  bundled Sprinzl tables. Supply your own for an organism that clover
  does not bundle.

- bases_before, bases_after:

  Number of bases before and after the tRNA, if you know them. Give one
  number for the whole reference, or a vector named by entry for some or
  all entries. Supply both or neither.

- organism, genome:

  Values for entries whose name does not give them. Give one string for
  the whole reference, or a vector named by entry. `organism` can also
  be named by genome, for example
  `c(host = "Escherichia coli", phage = "T4 phage")`. A genome given in
  the entry's name is kept. Names give it with `nuc-`, `mito-` or `mt-`,
  `cp-` for chloroplasts, `host-` or `phage-`. For names without one of
  these, such as `tRNA-Ala-TGC-1-1`, give `genome` too, for example
  `genome = "nuclear"`.

## Value

A tibble with one row per FASTA entry, in FASTA order:

- `ref`: the entry's name, exactly as the aligner reports it

- `name`: the tRNA the entry represents. In older references with a
  second, `-uncharged` entry for each tRNA, both share a name. `host-`,
  `nuc-`, a genome build such as `hg38-`, `-adapted` and `-uncharged`
  are removed, the anticodon is written with T, and `mito-`, `cp-` and
  `phage-` are kept

- `organism`

- `genome`: `"nuclear"`, `"mitochondrial"`, `"chloroplast"`, `"host"` or
  `"phage"`

- `amino_acid`, `anticodon`

- `reference`: `NA` when each tRNA has one entry. In older references
  with two, `"uncharged"` for the entries named `-uncharged` and
  `"charged"` for the others. This describes the entry, not the reads

- `bases_before`, `bases_after`: number of bases on each side of the
  tRNA

- `bounds_from`: `"supplied"`, `"sequence"` or `"adapter"`

## Details

Anything that cannot be worked out is left as `NA` and reported in a
warning. Correct the table where needed, save it with
[`readr::write_tsv()`](https://readr.tidyverse.org/reference/write_delim.html),
and keep it with the FASTA. Load it again with
[`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md).

## Where the tRNA starts and ends

No adapter sequence or length is assumed. For each entry, the first of
these that gives an answer is used, and `bounds_from` records which one
it was:

1.  `"supplied"`: the lengths in `bases_before` and `bases_after`.

2.  `"sequence"`: the entry contains exactly one of the tRNAs in
    `sequences`, in one place. A CCA that follows the match counts as
    part of the tRNA.

3.  `"adapter"`: the entry starts and ends with the same adapters as an
    entry that was placed by sequence. Both adapters must be at least 8
    bases long.

`bases_before` counts everything ahead of the first tRNA base, including
any extra base between the adapter and the tRNA.

## Examples

``` r
create_reference_table(
  clover_example("ecoli/validated.fa.gz"),
  organism = c(host = "Escherichia coli", phage = "T4 phage")
)
#> # A tibble: 190 × 10
#>    ref         name  organism genome amino_acid anticodon reference bases_before
#>    <chr>       <chr> <chr>    <chr>  <chr>      <chr>     <chr>            <int>
#>  1 host-tRNA-… tRNA… Escheri… host   Ile        GAT       charged             24
#>  2 host-tRNA-… tRNA… Escheri… host   Ile        GAT       uncharged           24
#>  3 host-tRNA-… tRNA… Escheri… host   Ala        TGC       charged             24
#>  4 host-tRNA-… tRNA… Escheri… host   Ala        TGC       uncharged           24
#>  5 host-tRNA-… tRNA… Escheri… host   Asp        GTC       charged             24
#>  6 host-tRNA-… tRNA… Escheri… host   Asp        GTC       uncharged           24
#>  7 host-tRNA-… tRNA… Escheri… host   Asp        GTC       charged             24
#>  8 host-tRNA-… tRNA… Escheri… host   Asp        GTC       uncharged           24
#>  9 host-tRNA-… tRNA… Escheri… host   Thr        CGT       charged             24
#> 10 host-tRNA-… tRNA… Escheri… host   Thr        CGT       uncharged           24
#> # ℹ 180 more rows
#> # ℹ 2 more variables: bases_after <int>, bounds_from <chr>
```
