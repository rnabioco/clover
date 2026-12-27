# messages say which counts are changed or left out

    Code
      se <- create_clover_from_tables(counts, small_samples())
    Message
      i Rounded 1 count to whole numbers. `counts` should hold read counts, not normalized values.
      i Left out 1 tRNA with fewer than 10 reads in total: "tRNA-Ala".

# missing columns are named

    Code
      create_clover_from_tables(as.matrix(counts), samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` must be a data frame, not a character matrix.
    Code
      create_clover_from_tables(dplyr::rename(counts, tRNA = ref), samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` is missing column ref.
      i It has tRNA, sample_id, and count.
    Code
      create_clover_from_tables(counts, dplyr::rename(samples, id = sample_id))
    Condition
      Error in `create_clover_from_tables()`:
      ! `sample_info` is missing column sample_id.
      i It has id and condition.
    Code
      create_clover_from_tables(counts, samples, charging = counts)
    Condition
      Error in `create_clover_from_tables()`:
      ! `charging` is missing columns counts_charged and counts_uncharged.
      i It has ref, sample_id, and count.
    Code
      create_clover_from_tables(counts, samples, bcerror = counts)
    Condition
      Error in `create_clover_from_tables()`:
      ! `bcerror` is missing columns pos and error_rate.
      i It has ref, sample_id, and count.
    Code
      create_clover_from_tables(counts, samples, odds_ratios = counts)
    Condition
      Error in `create_clover_from_tables()`:
      ! `odds_ratios` is missing columns pos1, pos2, odds_ratio, log_odds_ratio, p_value, and total_obs.
      i It has ref, sample_id, and count.

# a table with one column per sample gets advice on reshaping

    Code
      create_clover_from_tables(wide, small_samples())
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` is missing columns sample_id and count.
      i It has ref, s1, and s2.
      i If each sample has its own column, reshape the table with `tidyr::pivot_longer()`. `?create_clover_from_tables` has an example.

# samples that do not match are named

    Code
      create_clover_from_tables(counts, samples[1, ])
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` and `sample_info` must have the same samples.
      x Only in `counts`: "s2".
    Code
      create_clover_from_tables(counts, data.frame(sample_id = c("s1", "S2", "s3")))
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` and `sample_info` must have the same samples.
      x Only in `counts`: "s2".
      x Only in `sample_info`: "S2" and "s3".
    Code
      create_clover_from_tables(counts, samples[c(1, 2, 2), ])
    Condition
      Error in `create_clover_from_tables()`:
      ! `sample_info` must have one row per sample.
      x Repeated: "s2".
    Code
      create_clover_from_tables(counts, samples, charging = charging)
    Condition
      Error in `create_clover_from_tables()`:
      ! `charging` has samples that are not in `counts`.
      x Not in `counts`: "s3".

# counts that cannot be used are errors

    Code
      create_clover_from_tables(negative, samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! Every count in `counts` must be 0 or more.
      x 2 are missing, negative or infinite. The first is "tRNA-Ala" in sample "s2".
    Code
      create_clover_from_tables(text, samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! Column count of `counts` must be numeric, not a character vector.
    Code
      create_clover_from_tables(no_name, samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! Column ref of `counts` has missing values.
    Code
      create_clover_from_tables(counts[0, ], samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` has no rows.
    Code
      create_clover_from_tables(counts[c(1:4, 2), ], samples)
    Condition
      Error in `create_clover_from_tables()`:
      ! `counts` must have one row per tRNA and sample.
      x 1 row repeats a tRNA and sample. The first is "tRNA-Ala" in sample "s2".
    Code
      create_clover_from_tables(counts, samples, min_count = 1e+06)
    Condition
      Error in `create_clover_from_tables()`:
      ! No tRNA has 1e+06 or more reads in total. Check `counts`, or lower `min_count`.

# gaps in an optional table are warnings

    Code
      se <- create_clover_from_tables(small_counts(), small_samples(), charging = charging)
    Condition
      Warning in `create_clover_from_tables()`:
      `charging` has no rows for 1 sample: "s2".
      Warning in `create_clover_from_tables()`:
      `charging` has 1 tRNA not in `counts`: "tRNA-Gly".

