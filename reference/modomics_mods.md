# Map cached MODOMICS modifications onto reference sequences

Uses bundled MODOMICS data to map known tRNA modification positions onto
user-provided reference sequences using pairwise alignment. No internet
connection is required for organisms included in the package (see
[`modomics_organisms()`](https://rnabioco.github.io/clover/reference/modomics_organisms.md)).
For other organisms, falls back to
[`fetch_modomics_mods()`](https://rnabioco.github.io/clover/reference/fetch_modomics_mods.md).

## Usage

``` r
modomics_mods(fasta, organism, min_identity = 0.7)
```

## Arguments

- fasta:

  Path to a FASTA file or a
  [Biostrings::DNAStringSet](https://rdrr.io/pkg/Biostrings/man/XStringSet-class.html)
  object containing reference tRNA sequences.

- organism:

  Character string specifying the organism name as used in MODOMICS
  (e.g., `"Saccharomyces cerevisiae"`, `"Escherichia coli"`).

- min_identity:

  Minimum alignment identity (0–1) required to accept a match between a
  MODOMICS sequence and a reference sequence. Default `0.7`.

## Value

A tibble with columns:

- `ref`: reference sequence name from the FASTA

- `pos`: 1-based position in the reference sequence

- `mod_full`: full modification name (e.g., "1-methyladenosine")

- `mod1`: short modification name (e.g., "m1A")

## Modifications left out

clover gives the modifications of each MODOMICS sequence to the most
similar tRNA in the FASTA with the same amino acid. The alignment must
cover at least 80% of the MODOMICS sequence, with at least
`min_identity` identical bases. Sequences that match no tRNA this well
are left out, and one warning says how many and names up to 10. This
happens when the FASTA lacks the tRNA, for example a mitochondrial one,
or when MODOMICS lists a sequence under another amino acid. Identical
annotations are reported once.

MODOMICS writes `.` for a base that nobody has identified. clover leaves
these bases out, says how many there are, and counts them neither as a
match nor as a mismatch.

## Modifications on a different base

The matched tRNA can have another base where MODOMICS has a
modification, such as a C where MODOMICS has a modified U. clover keeps
these modifications and one warning names up to 10 of them, so you can
check them before you use them.

## Examples

``` r
# \donttest{
fa <- clover_example("ecoli/trna_only.fa.gz")
modomics_mods(fa, "Escherichia coli")
#> Processing 182 MODOMICS sequences.
#> Matching MODOMICS sequences to reference FASTA.
#> Warning: ! Left out 102 MODOMICS sequences with 561 modifications: no tRNA of the same
#>   amino acid in the FASTA matches.
#> • Best match for each: Val-CAU (13% aligned, 100% identical), Thr-UGU (15%
#>   aligned, 100% identical), Ile-CAU (25% aligned, 100% identical), Tyr-AUA (14%
#>   aligned, 91% identical), Phe-GAA (25% aligned, 89% identical), Lys-UUU (8%
#>   aligned, 100% identical), Trp-CCA (8% aligned, 100% identical), Arg-ACG (28%
#>   aligned, 100% identical), Sec-UCA (15% aligned, 100% identical), Ile-AAU (28%
#>   aligned, 100% identical), and 3 more.
#> ℹ A match needs 80% of the sequence aligned and 70% of the aligned bases
#>   identical.
#> ℹ The FASTA may lack these tRNAs, such as mitochondrial ones, or MODOMICS may
#>   list them under another amino acid.
#> Warning: ! Found 1 modification on a base that can't carry it.
#> • D on C19 of host-tRNA-Ser-GGA-1-1.
#> ℹ The tRNA in the FASTA has another base there than the MODOMICS sequence.
#>   Check before you use it.
#> Found 339 modification annotations.
#> # A tibble: 339 × 4
#>    ref                     pos mod_full                 mod1 
#>    <chr>                 <int> <chr>                    <chr>
#>  1 host-tRNA-Ala-TGC-1-1    17 dihydrouridine           D    
#>  2 host-tRNA-Ala-TGC-1-1    34 uridine 5-oxyacetic acid cmo5U
#>  3 host-tRNA-Ala-TGC-1-1    46 7-methylguanosine        m7G  
#>  4 host-tRNA-Ala-TGC-1-1    54 5-methyluridine          m5U  
#>  5 host-tRNA-Ala-TGC-1-1    55 pseudouridine            Y    
#>  6 host-tRNA-Ala-GGC-1-1    17 dihydrouridine           D    
#>  7 host-tRNA-Ala-GGC-1-1    46 7-methylguanosine        m7G  
#>  8 host-tRNA-Ala-GGC-1-1    54 5-methyluridine          m5U  
#>  9 host-tRNA-Ala-GGC-1-1    55 pseudouridine            Y    
#> 10 host-tRNA-Arg-ACG-1-1     8 4-thiouridine            s4U  
#> # ℹ 329 more rows
# }
```
