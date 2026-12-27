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

## Alignment warnings

If a MODOMICS sequence is named-matched to candidate reference tRNAs but
no candidate alignment reaches `min_identity`, a warning is emitted
naming the subtype, anticodon, MODOMICS sequence length, and best
observed identity and coverage. A match must also cover at least 80% of
the MODOMICS sequence, so a short local fragment cannot assign
modifications to the wrong tRNA. Identical annotations are reported
once. This surfaces silent skips (e.g., for non-canonical tRNAs or
curated references that diverge from MODOMICS) so they are visible
rather than dropped without notice.

## Examples

``` r
# \donttest{
fa <- clover_example("ecoli/trna_only.fa.gz")
modomics_mods(fa, "Escherichia coli")
#> Processing 182 MODOMICS sequences.
#> Matching MODOMICS sequences to reference FASTA.
#> Warning: ! No reference matched MODOMICS "Ini-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Ini-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Val-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.13.
#> Warning: ! No reference matched MODOMICS "Thr-UʆU" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Thr-UʆU" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Tyr-AUA" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Tyr-AUA" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Phe-GAA" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Lys-UUU" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.08.
#> Warning: ! No reference matched MODOMICS "Trp-CCA" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.08.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Arg-ICG" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.27.
#> Warning: ! No reference matched MODOMICS "Arg-ICG" (length 72) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.28.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Phe-#AA" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.89 and best coverage was 0.24.
#> Warning: ! No reference matched MODOMICS "Sec-UCA" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.28.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.28.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.28.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 74) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.28.
#> Warning: ! No reference matched MODOMICS "Ile-*AP" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.12.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Met-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Met-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Glu-UUC" (length 77) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.93 and best coverage was 0.19.
#> Warning: ! No reference matched MODOMICS "Glu-UUC" (length 78) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.93 and best coverage was 0.19.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Met-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 0.91 and best coverage was 0.14.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Gly-CCC" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Gly-CCC" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Gly-CCC" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Gly-CCC" (length 73) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.15.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 75) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Warning: ! No reference matched MODOMICS "Ile-CAU" (length 76) at min_identity = 0.7 and
#>   min_coverage = 0.8; best identity was 1 and best coverage was 0.25.
#> Found 328 modification annotations.
#> # A tibble: 328 × 4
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
#> # ℹ 318 more rows
# }
```
