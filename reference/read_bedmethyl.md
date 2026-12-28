# Read a bedMethyl file from modkit pileup

Read per-position modification percentages from a bedMethyl file
produced by `modkit pileup`. The 18-column bedMethyl format includes
per-position counts and percentages for each modification type. The
function stops if the file has fewer than 18 columns separated by tabs.

## Usage

``` r
read_bedmethyl(path, min_cov = 1)
```

## Arguments

- path:

  Path to a bedMethyl file (may be gzipped).

- min_cov:

  Minimum valid coverage to retain a position. Default `1`.

## Value

A tibble with columns: `ref`, `pos` (1-based), `strand`, `mod_code`,
`n_valid`, `percent_mod`, `n_mod`, `n_canonical`.

## Details

bedMethyl counts positions from 0. `pos` is converted to count from 1,
like
[`read_bcerror()`](https://rnabioco.github.io/clover/reference/read_bcerror.md),
[`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md)
and the Sprinzl coordinates, so it can be joined to them directly.
clover 0.1.0, and development versions before issue 65 was fixed,
returned `pos` counted from 0. Remove any step that adds 1 to `pos` in a
script written for those versions. A message says so once per session.

## Examples

``` r
# read_bedmethyl("sample.bedmethyl.gz")
```
