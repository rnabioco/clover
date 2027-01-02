# compute_ror is deprecated

    Code
      . <- compute_ror(or_data, numerator = "inf", denominator = "ctl")
    Condition
      Warning:
      `compute_ror()` was deprecated in clover 0.3.0.
      i Please use `test_odds_ratio_diffs()` instead.

# compute_ror_isodecoder is deprecated

    Code
      . <- compute_ror_isodecoder(change, change)
    Condition
      Warning:
      `compute_ror_isodecoder()` was deprecated in clover 0.4.0.
      i Please use `test_odds_ratio_diffs()` instead.

# test_odds_ratio_diffs says which pairs it leaves out

    Code
      result <- test_pairs(pairs)
    Message
      ! Left out 4 of 10 pairs of positions:
      * 2 not listed in every sample
      * 1 with fewer than 100 reads in at least one sample
      * 1 with a missing or infinite log odds ratio

# test_odds_ratio_diffs warns about filtered tables

    Code
      . <- test_pairs(pairs)
    Condition
      Warning in `test_odds_ratio_diffs()`:
      `odds_data` looks filtered: every p_adjusted is below 0.05.
      x Pairs whose link is weak in some samples are missing, so the results are incomplete and the changes can be biased.
      i Load the unfiltered files with `read_pipeline_results(types = "odds_ratios_unfiltered")`.

# test_odds_ratio_diffs stops when it can't test

    Code
      test_pairs(pairs[pairs$sample_id %in% c("ctl-1", "trt-1", "trt-2"), ])
    Condition
      Error in `test_odds_ratio_diffs()`:
      ! Each condition needs at least 2 samples.
      x Condition "ctl" has 1.
    Code
      test_pairs(dplyr::bind_rows(pairs, pairs[1, ]))
    Condition
      Error in `test_odds_ratio_diffs()`:
      ! `odds_data` must have one row per tRNA, pair of positions and sample.
    Code
      test_pairs(pairs[pairs$pos1 < 3, ])
    Condition
      Error in `test_odds_ratio_diffs()`:
      ! At least 3 pairs of positions need 100 reads in every sample.
      x 2 pairs have enough reads.
    Code
      test_pairs(pairs[names(pairs) != "total_obs"])
    Condition
      Error in `test_odds_ratio_diffs()`:
      ! Column "total_obs" not found in `odds_data`.

