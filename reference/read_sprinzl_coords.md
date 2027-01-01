# Read Sprinzl coordinates from a TSV file.

Read a coordinate file and return a tibble with standardized column
names. These files map each position of each tRNA to its Sprinzl
numbering, structural region, and alignment column.

## Usage

``` r
read_sprinzl_coords(path)
```

## Arguments

- path:

  Path to a coordinate TSV file (may be gzipped).

## Value

A tibble with columns:

- `trna_id`: tRNA identifier (e.g., `tRNA-Ala-AGC-1-1`)

- `pos`: 1-based position in tRNA body

- `sprinzl_label`: Sprinzl position (character: "1", "20a", "e11", etc.)

- `global_index`: alignment column. The same Sprinzl label can have
  different values in different tRNAs, so compare tRNAs by
  `sprinzl_label` instead

- `region`: structural region (acceptor-stem, D-stem, D-loop, etc.)

- `residue`: reference nucleotide

## Bundled files

Open a file with
`clover_example("sprinzl/<file>_global_coords.tsv.gz")`.

|                      |                                |        |
|----------------------|--------------------------------|--------|
| File                 | tRNAs                          | Status |
| `ecoliK12`           | *E. coli*                      |        |
| `phageT4`, `phageT5` | T4 and T5 phage                |        |
| `hg38`               | 432 human nuclear              |        |
| `sacCer`             | 275 budding yeast nuclear      |        |
| `dm6`                | 290 fly nuclear                |        |
| `hg38_mito`          | 22 human mitochondrial         | draft  |
| `sacCer_mito_draft`  | 24 budding yeast mitochondrial | draft  |
| `dm6_mito_draft`     | 22 fly mitochondrial           | draft  |
| `sacCer_mito`        | 18 budding yeast mitochondrial | older  |

All but the last are made by aligning each tRNA to a tRNAscan-SE
covariance model with Infernal. Nuclear sequences come from GtRNAdb.
Positions in the draft files may change, because the choice of models is
not final.

For yeast mitochondrial tRNAs, use `sacCer_mito_draft`. The older file
comes from [tRNAs-in-space](https://github.com/lkwhite/tRNAs-in-space).
It lacks the tRNAs for Asn, Gln, Pro and Trp, the initiator Met and
Thr-TAG, and some of its positions are shifted by a base or two.

## Examples

``` r
path <- clover_example("sprinzl/sacCer_global_coords.tsv.gz")
coords <- read_sprinzl_coords(path)
coords
#> # A tibble: 21,196 × 6
#>    trna_id            pos sprinzl_label global_index region        residue
#>    <chr>            <dbl> <chr>                <dbl> <chr>         <chr>  
#>  1 tRNA-Ala-AGC-1-1     1 1                        1 acceptor-stem G      
#>  2 tRNA-Ala-AGC-1-1     2 2                        2 acceptor-stem G      
#>  3 tRNA-Ala-AGC-1-1     3 3                        3 acceptor-stem G      
#>  4 tRNA-Ala-AGC-1-1     4 4                        4 acceptor-stem C      
#>  5 tRNA-Ala-AGC-1-1     5 5                        5 acceptor-stem G      
#>  6 tRNA-Ala-AGC-1-1     6 6                        6 acceptor-stem T      
#>  7 tRNA-Ala-AGC-1-1     7 7                        7 acceptor-stem G      
#>  8 tRNA-Ala-AGC-1-1     8 8                        8 unknown       T      
#>  9 tRNA-Ala-AGC-1-1     9 9                        9 unknown       G      
#> 10 tRNA-Ala-AGC-1-1    10 10                      10 D-stem        G      
#> # ℹ 21,186 more rows
```
