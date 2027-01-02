# Compute charging ratio differences between conditions.

Compare per-tRNA charging ratios (charged / total) between two
conditions, summarizing replicates with mean and standard error and
computing the between-condition difference with propagated SE.

## Usage

``` r
compute_charging_diffs(
  charging_data,
  condition_col = "condition",
  numerator,
  denominator,
  min_count = 50,
  n_top = NULL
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

- min_count:

  Minimum total reads (charged + uncharged) per tRNA per sample to
  include. Default `50`.

- n_top:

  If non-`NULL`, keep only the top `n_top` tRNAs by total abundance
  across all samples. Default `NULL` (keep all).

## Value

A tibble with columns:

- ref:

  tRNA identifier (factor ordered by `diff`).

- ratio_numerator:

  Mean charging ratio for the numerator condition.

- ratio_denominator:

  Mean charging ratio for the denominator condition.

- se_numerator:

  Standard error of the numerator ratio.

- se_denominator:

  Standard error of the denominator ratio.

- diff:

  Difference: `ratio_numerator - ratio_denominator`.

- se_diff:

  Propagated SE: `sqrt(se_numerator^2 + se_denominator^2)`.

- name:

  The tRNA's `name`, if `charging_data` has that column.

## Details

The reference must list each tRNA once. If it lists a tRNA twice, as `X`
and `X-uncharged`, the function stops, because the reads of that tRNA
are split between two entries.

## Examples

``` r
config_path <- clover_example("ecoli/config.yaml")
results <- read_pipeline_results(config_path, types = "charging")
charging <- results$charging
charging$condition <- ifelse(
  grepl("ctl", charging$sample_id), "ctl", "inf"
)
compute_charging_diffs(
  charging,
  numerator = "inf",
  denominator = "ctl"
)
#> # A tibble: 95 × 8
#>    ref     ratio_numerator ratio_denominator se_numerator se_denominator    diff
#>    <fct>             <dbl>             <dbl>        <dbl>          <dbl>   <dbl>
#>  1 host-t…           0.274             0.333       0.0335        0.0371  -0.0597
#>  2 host-t…           0.300             0.360       0.0371        0.0141  -0.0593
#>  3 host-t…           0.309             0.397       0.0398        0.0125  -0.0879
#>  4 host-t…           0.260             0.296       0.0280        0.0112  -0.0353
#>  5 host-t…           0.345             0.411       0.0364        0.00371 -0.0662
#>  6 host-t…           0.268             0.376       0.0521        0.0266  -0.108 
#>  7 host-t…           0.286             0.396       0.0519        0.0317  -0.109 
#>  8 host-t…           0.221             0.330       0.0427        0.0301  -0.110 
#>  9 host-t…           0.277             0.385       0.0498        0.0278  -0.108 
#> 10 host-t…           0.244             0.320       0.0307        0.0216  -0.0759
#> # ℹ 85 more rows
#> # ℹ 2 more variables: se_diff <dbl>, name <chr>
```
