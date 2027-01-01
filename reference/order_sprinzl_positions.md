# Order Sprinzl position labels.

Create an ordered factor from Sprinzl position labels, in the order the
positions occur along a tRNA from 5' to 3'. Lettered insertions follow
their number (e.g., "20", "20a", "20b", "21"). Variable arm positions
sit between 45 and 46 as "e11" to "e17", "e1" to "e5", then "e27" to
"e21": the 3' strand of the arm counts down so that paired positions
share a last digit. A base without a number, named after the base before
it by
[`prep_mod_heatmap()`](https://rnabioco.github.io/clover/reference/prep_mod_heatmap.md)
(e.g., "20b+1"), follows that base.

## Usage

``` r
order_sprinzl_positions(labels)
```

## Arguments

- labels:

  Character vector of Sprinzl labels.

## Value

A factor with levels ordered from 5' to 3'.

## Examples

``` r
order_sprinzl_positions(c("20a", "20", "1", "21"))
#> [1] 20a 20  1   21 
#> Levels: 1 20 20a 21
order_sprinzl_positions(c("46", "e21", "e22", "e1", "e11", "45"))
#> [1] 46  e21 e22 e1  e11 45 
#> Levels: 45 e11 e1 e22 e21 46
```
