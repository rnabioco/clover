# Get the path to a clover example file.

Get the path to a clover example file.

## Usage

``` r
clover_example(path)
```

## Arguments

- path:

  path to the file, relative to `inst/extdata`

## Value

A string with the path to the example file.

## Examples

``` r
clover_example("ecoli/config.yaml")
#> [1] "/home/runner/work/_temp/Library/clover/extdata/ecoli/config.yaml"
```
