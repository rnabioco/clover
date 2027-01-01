# read_charging_multi errors on unnamed paths

    Code
      read_charging_multi(c("/fake/path1", "/fake/path2"))
    Condition
      Error in `read_multi()`:
      ! `paths` must be a named character vector.

# read_odds_ratios_multi errors on unnamed paths

    Code
      read_odds_ratios_multi(c("/fake/path1"))
    Condition
      Error in `read_multi()`:
      ! `paths` must be a named character vector.

# compute_charging_diffs stops when a tRNA has two entries

    Code
      compute_charging_diffs(doubled, numerator = "inf", denominator = "ctl")
    Condition
      Error in `compute_charging_diffs()`:
      ! `charging_data` must have one entry per tRNA.
      x 1 name ends in "-uncharged", such as "tRNA-Ala-AGC-1-uncharged".
      i The reads of each tRNA are split between two entries. Add the counts of the two entries together first.

# compute_charging_diffs errors when condition column missing

    Code
      compute_charging_diffs(charging, numerator = "a", denominator = "b")
    Condition
      Error in `compute_charging_diffs()`:
      ! Column "condition" not found in `charging_data`.

# test_charging_diffs names the tRNAs it leaves out

    Code
      result <- test_charging_diffs(charging, numerator = "treated", denominator = "control")
    Message
      ! Left out 1 of 30 tRNAs with fewer than 50 reads in at least one sample: tRNA-4.

# test_charging_diffs explains input it can't use

    Code
      run(charging, pair_col = "flask")
    Condition
      Error in `test_charging_diffs()`:
      ! Column "flask" not found in `charging_data`.
    Code
      run(charging, numerator = "starved")
    Condition
      Error in `test_charging_diffs()`:
      ! Each condition needs at least 2 samples.
      x Condition "starved" has 0.
    Code
      run(dplyr::filter(charging, sample_id != "control-3"), pair_col = "culture")
    Condition
      Error in `test_charging_diffs()`:
      ! Each pair in `pair_col` needs one sample per condition.
      i Leave `pair_col` out if the samples weren't paired.
    Code
      run(dplyr::mutate(charging, sample_id = "one"))
    Condition
      Error in `test_charging_diffs()`:
      ! Sample "one" must have a single condition and pair.
    Code
      run(dplyr::filter(charging, ref %in% c("tRNA-1", "tRNA-2")))
    Condition
      Error in `test_charging_diffs()`:
      ! At least 3 tRNAs need 50 reads in every sample.
      x 2 tRNAs have enough reads.
    Code
      run(dplyr::mutate(charging, ref = sub("-1$", "-1-uncharged", ref)))
    Condition
      Error in `test_charging_diffs()`:
      ! `charging_data` must have one entry per tRNA.
      x 1 name ends in "-uncharged", such as "tRNA-1-uncharged".
      i The reads of each tRNA are split between two entries. Add the counts of the two entries together first.

