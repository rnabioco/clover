# Read pipeline results for all samples.

Convenience function that reads a pipeline config, discovers output
files, and loads data for the requested result types. Each result type
is returned as a combined tibble with a `sample_id` column.

## Usage

``` r
read_pipeline_results(
  config_path,
  types = c("charging", "bcerror", "odds_ratios"),
  reference_table = NULL
)
```

## Arguments

- config_path:

  Path to a Snakemake `config.yaml` file.

- types:

  Character vector of result types to load. Valid values: `"charging"`,
  `"bcerror"`, `"odds_ratios"`.

- reference_table:

  What each entry in the alignment reference is: a table from
  [`create_reference_table()`](https://rnabioco.github.io/clover/reference/create_reference_table.md)
  or
  [`read_reference_table()`](https://rnabioco.github.io/clover/reference/read_reference_table.md),
  or a path to a saved one. If `NULL`, clover works out what it can from
  the names and the config's FASTA. `organism` is then always `NA`.

## Value

A named list of tibbles, one per requested type. Each tibble includes a
`sample_id` column identifying the source sample, and the columns
`name`, `organism`, `genome`, `amino_acid`, `anticodon` and `reference`
from the reference table (see
[`add_reference_info()`](https://rnabioco.github.io/clover/reference/add_reference_info.md)).

## Details

If some samples have a file for a result type and others don't, the
function warns, names each missing file and its sample, and returns that
result type for the remaining samples. If no sample has a file for a
result type, that element of the list is `NULL`.

## Examples

``` r
results <- read_pipeline_results(clover_example("ecoli/config.yaml"))
results$charging
#> # A tibble: 570 × 12
#>    sample_id    ref    counts_charged counts_uncharged cpm_charged cpm_uncharged
#>    <chr>        <chr>           <dbl>            <dbl>       <dbl>         <dbl>
#>  1 wt-15-ctl-01 host-…           1347             3344       2094.         5199.
#>  2 wt-15-ctl-01 host-…           2023             3993       3145.         6207.
#>  3 wt-15-ctl-01 host-…           1741             2562       2707.         3983.
#>  4 wt-15-ctl-01 host-…           5354            13417       8323.        20858.
#>  5 wt-15-ctl-01 host-…           2488             3492       3868.         5429.
#>  6 wt-15-ctl-01 host-…           4899             6913       7616.        10747.
#>  7 wt-15-ctl-01 host-…           5724             6926       8898.        10767.
#>  8 wt-15-ctl-01 host-…           5145             9109       7998.        14161.
#>  9 wt-15-ctl-01 host-…           5048             6778       7848.        10537.
#> 10 wt-15-ctl-01 host-…            635             1113        987.         1730.
#> # ℹ 560 more rows
#> # ℹ 6 more variables: name <chr>, organism <chr>, genome <chr>,
#> #   amino_acid <chr>, anticodon <chr>, reference <chr>
results$odds_ratios
#> # A tibble: 5,432 × 23
#>    sample_id    ref     pos1  pos2    n00   n01   n10   n11 total_obs odds_ratio
#>    <chr>        <chr>   <chr> <chr> <dbl> <dbl> <dbl> <dbl>     <dbl>      <dbl>
#>  1 wt-15-ctl-01 host-t… 1     2      1345    36    34     7      1422       7.69
#>  2 wt-15-ctl-01 host-t… 2     3      1477    12    40     5      1534      15.4 
#>  3 wt-15-ctl-01 host-t… 3     4      1577    14    12     7      1610      65.7 
#>  4 wt-15-ctl-01 host-t… 4     6      1504     8    15     3      1530      37.6 
#>  5 wt-15-ctl-01 host-t… 6     7      1298    25     0     3      1326     356.  
#>  6 wt-15-ctl-01 host-t… 10    11     1511     7    11     3      1532      58.9 
#>  7 wt-15-ctl-01 host-t… 11    58     1417     2     8     2      1429     177.  
#>  8 wt-15-ctl-01 host-t… 15    16      685    33   290    48      1056       3.44
#>  9 wt-15-ctl-01 host-t… 18    45     1006   728    73   125      1932       2.37
#> 10 wt-15-ctl-01 host-t… 24    25     1852    25    73     8      1958       8.12
#> # ℹ 5,422 more rows
#> # ℹ 13 more variables: log_odds_ratio <dbl>, se_log_or <dbl>, ci_lower <dbl>,
#> #   ci_upper <dbl>, fisher_or <dbl>, p_value <dbl>, p_adjusted <dbl>,
#> #   name <chr>, organism <chr>, genome <chr>, amino_acid <chr>,
#> #   anticodon <chr>, reference <chr>
```
