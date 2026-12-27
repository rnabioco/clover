# Test charging changes between two conditions.

Test whether charging changed between two conditions, for each tRNA and
across all tRNAs together. A change that every tRNA shares, such as the
drop in charging that starvation can cause, is kept and reported.

## Usage

``` r
test_charging_diffs(
  charging_data,
  condition_col = "condition",
  numerator,
  denominator,
  pair_col = NULL,
  min_count = 50
)
```

## Arguments

- charging_data:

  A tibble from
  [`read_charging_multi()`](https://rnabioco.github.io/clover/reference/read_charging_multi.md)
  with an added condition column. Must contain `ref`, `counts_charged`,
  `counts_uncharged`, `sample_id`, and the column named by
  `condition_col`.

- condition_col:

  Column name (string) for condition labels. Default `"condition"`.

- numerator:

  Value of `condition_col` for the numerator condition.

- denominator:

  Value of `condition_col` for the denominator condition.

- pair_col:

  Column name (string) that says which samples were collected as a pair,
  for example two halves of one culture. Each pair needs one sample per
  condition. Default `NULL` treats all samples as independent.

- min_count:

  Minimum reads (charged + uncharged) that a tRNA needs in every sample
  to be tested. A message names the tRNAs left out. Default `50`.

## Value

A list of two tibbles. A positive change means more charging in the
`numerator` condition.

`overall` has one row, for the typical (median) tRNA:

- n_trna:

  Number of tRNAs tested.

- ratio_numerator, ratio_denominator:

  Charging ratio in each condition.

- diff, diff_low, diff_high:

  Change in charging ratio and its interval.

- pvalue:

  P-value of the overall change.

`per_trna` has one row per tRNA:

- ref:

  tRNA identifier.

- ratio_numerator, ratio_denominator:

  Charging ratio in each condition.

- diff, diff_low, diff_high:

  Total change in charging ratio and its interval, including any change
  that all tRNAs share.

- pvalue, padj:

  P-value and adjusted p-value of the total change.

- relative_diff, relative_low, relative_high:

  Change beyond that of the typical tRNA, and its interval: the
  `numerator` ratio minus the ratio this tRNA would have if its log odds
  had moved with the median.

- relative_pvalue, relative_padj:

  P-value and adjusted p-value of the relative change.

## Details

For each tRNA in each sample, the test takes the log odds of charging:
the log of charged reads over uncharged reads. Each sample counts once,
however many reads it has. Per-tRNA tests use
[`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html) and
[`limma::eBayes()`](https://rdrr.io/pkg/limma/man/ebayes.html), and
p-values are adjusted within each set of tests by the Benjamini-Hochberg
method. The overall test compares one number per sample, the median log
odds across tRNAs, between the conditions with a t-test.

Results are converted from log odds back to charging ratios (charged /
total reads, from 0 to 1). The ratios can differ slightly from those of
[`compute_charging_diffs()`](https://rnabioco.github.io/clover/reference/compute_charging_diffs.md),
which averages the ratios themselves. Each interval is a 95% confidence
interval for the change, taking the ratio in the `denominator` condition
as given.

The reference must list each tRNA once. If it lists a tRNA twice, as `X`
and `X-uncharged`, the function stops, because the reads of that tRNA
are split between two entries.

## Examples

``` r
results <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "charging"
)
# The example data lists each tRNA twice, so add its reads up first
charging <- results$charging |>
  dplyr::mutate(
    ref = sub("-uncharged$", "", ref),
    condition = ifelse(grepl("ctl", sample_id), "ctl", "inf")
  ) |>
  dplyr::summarise(
    counts_charged = sum(counts_charged),
    counts_uncharged = sum(counts_uncharged),
    .by = c(ref, sample_id, condition)
  )
res <- test_charging_diffs(
  charging,
  numerator = "inf",
  denominator = "ctl"
)
res$overall
#> # A tibble: 1 × 7
#>   n_trna ratio_numerator ratio_denominator   diff diff_low diff_high pvalue
#>    <int>           <dbl>             <dbl>  <dbl>    <dbl>     <dbl>  <dbl>
#> 1     95           0.343             0.463 -0.120   -0.258    0.0515  0.121
res$per_trna
#> # A tibble: 95 × 13
#>    ref      ratio_numerator ratio_denominator    diff diff_low diff_high  pvalue
#>    <chr>              <dbl>             <dbl>   <dbl>    <dbl>     <dbl>   <dbl>
#>  1 phage-t…          0.347              0.703 -0.356    -0.494  -0.186   0.00122
#>  2 phage-t…          0.433              0.663 -0.229    -0.355  -0.0944  0.00402
#>  3 phage-t…          0.130              0.362 -0.232    -0.298  -0.115   0.00458
#>  4 phage-t…          0.412              0.687 -0.275    -0.427  -0.105   0.00520
#>  5 phage-t…          0.409              0.595 -0.186    -0.290  -0.0729  0.00533
#>  6 host-tR…          0.0888             0.184 -0.0956   -0.137  -0.0250  0.0196 
#>  7 host-tR…          0.433              0.613 -0.180    -0.332  -0.0137  0.0368 
#>  8 host-tR…          0.147              0.235 -0.0873   -0.143  -0.00584 0.0403 
#>  9 host-tR…          0.416              0.591 -0.175    -0.323  -0.00926 0.0408 
#> 10 host-tR…          0.144              0.228 -0.0836   -0.138  -0.00524 0.0408 
#> # ℹ 85 more rows
#> # ℹ 6 more variables: padj <dbl>, relative_diff <dbl>, relative_low <dbl>,
#> #   relative_high <dbl>, relative_pvalue <dbl>, relative_padj <dbl>
```
