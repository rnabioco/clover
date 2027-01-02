test_that("clean_odds_ratios caps positive infinite values", {
  df <- tibble::tibble(
    ref = rep("tRNA-Ala-AGC-1-1", 3),
    pos1 = c(20, 34, 10),
    pos2 = c(34, 58, 20),
    odds_ratio = c(2.5, Inf, 0.5),
    log_odds_ratio = c(0.92, Inf, -0.69),
    p_value = c(0.001, 0.01, 0.05),
    total_obs = c(200, 150, 100)
  )
  result <- clean_odds_ratios(df)
  expect_true("log_or_clean" %in% names(result))
  expect_true(all(is.finite(result$log_or_clean)))
  expect_gt(
    result$log_or_clean[2],
    max(df$log_odds_ratio[is.finite(df$log_odds_ratio)])
  )
})

test_that("clean_odds_ratios caps negative infinite values", {
  df <- tibble::tibble(
    ref = rep("tRNA-Ala-AGC-1-1", 2),
    pos1 = c(20, 34),
    pos2 = c(34, 58),
    odds_ratio = c(2.5, 0),
    log_odds_ratio = c(0.92, -Inf),
    p_value = c(0.001, 0.01),
    total_obs = c(200, 150)
  )
  result <- clean_odds_ratios(df)
  expect_true(all(is.finite(result$log_or_clean)))
  expect_lt(
    result$log_or_clean[2],
    min(df$log_odds_ratio[is.finite(df$log_odds_ratio)])
  )
})

test_that("clean_odds_ratios preserves finite values", {
  df <- tibble::tibble(
    ref = "tRNA-Ala-AGC-1-1",
    pos1 = 20,
    pos2 = 34,
    odds_ratio = 2.5,
    log_odds_ratio = 0.92,
    p_value = 0.001,
    total_obs = 200
  )
  result <- clean_odds_ratios(df)
  expect_equal(result$log_or_clean, 0.92)
})

test_that("filter_linkages applies all filters", {
  df <- tibble::tibble(
    pos1 = c(20, 34, 10),
    pos2 = c(34, 58, 45),
    odds_ratio = c(4.0, 0.3, 1.1),
    log_odds_ratio = c(1.4, -1.2, 0.1),
    p_adjusted = c(0.001, 0.005, 0.5),
    total_obs = c(200, 150, 50)
  )
  result <- filter_linkages(df)
  expect_equal(nrow(result), 2)
  expect_named(result, c("pos1", "pos2", "value"))
  expect_equal(result$value, c(1.4, -1.2))
})

test_that("filter_linkages respects custom thresholds", {
  df <- tibble::tibble(
    pos1 = c(20, 34),
    pos2 = c(34, 58),
    odds_ratio = c(4.0, 0.3),
    log_odds_ratio = c(1.4, -1.2),
    p_adjusted = c(0.001, 0.005),
    total_obs = c(200, 150)
  )
  result <- filter_linkages(df, max_p = 0.002, min_obs = 100, min_lor = 1.0)
  expect_equal(nrow(result), 1)
  expect_equal(result$pos1, 20)
})

test_that("aggregate_or_isodecoder collapses gene copies", {
  df <- tibble::tibble(
    ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1"),
    pos1 = c(20, 20),
    pos2 = c(34, 34),
    odds_ratio = c(2.0, 4.0),
    log_or_clean = c(0.69, 1.39),
    p_value = c(0.001, 0.01),
    total_obs = c(200, 100)
  )
  result <- aggregate_or_isodecoder(df)
  expect_equal(nrow(result), 1)
  expect_equal(result$isodecoder, "tRNA-Ala-AGC")
  expect_equal(result$n_copies, 2)
  expect_equal(result$mean_or, 3.0)
  expect_equal(result$total_reads, 300)
})

test_that("aggregate_or_isodecoder respects custom pattern", {
  df <- tibble::tibble(
    ref = c("Ala-AGC-copy1", "Ala-AGC-copy2"),
    pos1 = c(20, 20),
    pos2 = c(34, 34),
    odds_ratio = c(2.0, 4.0),
    log_or_clean = c(0.69, 1.39),
    p_value = c(0.001, 0.01),
    total_obs = c(200, 100)
  )
  result <- aggregate_or_isodecoder(df, pattern = "-copy\\d+$")
  expect_equal(result$isodecoder, "Ala-AGC")
})

test_that("compute_ror_isodecoder computes correct ROR", {
  withr::local_options(lifecycle_verbosity = "quiet")
  num <- tibble::tibble(
    isodecoder = "tRNA-Ala",
    pos1 = 20,
    pos2 = 34,
    mean_or = 3.0,
    mean_log_or = 1.0,
    sd_log_or = 0.2,
    min_pval = 0.001,
    total_reads = 500,
    n_copies = 2
  )
  den <- tibble::tibble(
    isodecoder = "tRNA-Ala",
    pos1 = 20,
    pos2 = 34,
    mean_or = 1.5,
    mean_log_or = 0.4,
    sd_log_or = 0.15,
    min_pval = 0.01,
    total_reads = 400,
    n_copies = 2
  )
  result <- compute_ror_isodecoder(num, den)
  expect_equal(nrow(result), 1)
  expect_equal(result$ror, 0.6, tolerance = 1e-10)
  expect_equal(result$log_ror, result$ror)
  expect_equal(result$ror_se, sqrt(0.2^2 + 0.15^2), tolerance = 1e-10)
  expect_true("z_score" %in% names(result))
  expect_true("p_adj" %in% names(result))
  expect_true("significant" %in% names(result))
})

test_that("compute_ror_isodecoder caps extreme values", {
  withr::local_options(lifecycle_verbosity = "quiet")
  num <- tibble::tibble(
    isodecoder = "tRNA-Ala",
    pos1 = 20,
    pos2 = 34,
    mean_or = 100,
    mean_log_or = 15,
    sd_log_or = 0.1,
    min_pval = 0.001,
    total_reads = 500,
    n_copies = 2
  )
  den <- tibble::tibble(
    isodecoder = "tRNA-Ala",
    pos1 = 20,
    pos2 = 34,
    mean_or = 0.01,
    mean_log_or = -5,
    sd_log_or = 0.1,
    min_pval = 0.001,
    total_reads = 500,
    n_copies = 2
  )
  result <- compute_ror_isodecoder(num, den, ror_cap = 10)
  expect_equal(result$ror, 10)
})

test_that("compute_ror computes basic two-condition ROR", {
  withr::local_options(lifecycle_verbosity = "quiet")
  or_data <- tibble::tibble(
    condition = rep(c("ctl", "inf"), each = 2),
    sample_id = c("s1", "s2", "s3", "s4"),
    pos1 = rep("20", 4),
    pos2 = rep("34", 4),
    log_odds_ratio = c(1.0, 1.2, 2.0, 2.4),
    total_obs = rep(200, 4)
  )
  result <- compute_ror(or_data, numerator = "inf", denominator = "ctl")

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 1)
  expect_named(
    result,
    c("pos1", "pos2", "or_numerator", "or_denominator", "log_ror", "ror")
  )
  expect_equal(result$or_numerator, mean(c(2.0, 2.4)))
  expect_equal(result$or_denominator, mean(c(1.0, 1.2)))
})

test_that("compute_ror filters by min_obs", {
  withr::local_options(lifecycle_verbosity = "quiet")
  or_data <- tibble::tibble(
    condition = c("ctl", "inf"),
    sample_id = c("s1", "s2"),
    pos1 = c("20", "20"),
    pos2 = c("34", "34"),
    log_odds_ratio = c(1.0, 2.0),
    total_obs = c(50, 50)
  )
  result <- compute_ror(
    or_data,
    numerator = "inf",
    denominator = "ctl",
    min_obs = 100
  )
  expect_equal(nrow(result), 0)
})

test_that("compute_ror is deprecated", {
  or_data <- tibble::tibble(
    condition = c("ctl", "inf"),
    pos1 = "20",
    pos2 = "34",
    log_odds_ratio = c(1, 2),
    total_obs = 200
  )
  expect_snapshot(
    . <- compute_ror(or_data, numerator = "inf", denominator = "ctl")
  )
})

test_that("compute_ror_isodecoder is deprecated", {
  change <- tibble::tibble(
    isodecoder = "tRNA-Ala-AGC",
    pos1 = "20",
    pos2 = "34",
    mean_log_or = 1,
    sd_log_or = 0.2
  )
  expect_snapshot(. <- compute_ror_isodecoder(change, change))
})

# Made-up log odds ratios: samples differ by sd 1, gene copies of one sample
# by sd 0.1. The first `n_changed` pairs change by 8.
made_up_pairs <- function(
  n_pairs = 200,
  n_samples = 3,
  n_copies = 1,
  n_changed = 0
) {
  tidyr::expand_grid(
    pos1 = seq_len(n_pairs),
    pos2 = 999,
    condition = c("ctl", "trt"),
    replicate = seq_len(n_samples)
  ) |>
    dplyr::mutate(
      sample_id = paste0(condition, "-", replicate),
      value = rnorm(dplyr::n()) +
        ifelse(pos1 <= n_changed & condition == "trt", 8, 0)
    ) |>
    tidyr::expand_grid(copy = seq_len(n_copies)) |>
    dplyr::mutate(
      ref = paste0("tRNA-Ala-AGC-", copy, "-1"),
      log_odds_ratio = value + rnorm(dplyr::n(), sd = 0.1),
      total_obs = 500
    )
}

test_pairs <- function(data, ...) {
  test_odds_ratio_diffs(data, numerator = "trt", denominator = "ctl", ...)
}

test_that("test_odds_ratio_diffs finds the pairs that change", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  result <- test_pairs(made_up_pairs(n_changed = 5))
  expect_setequal(result$pos1[result$p_adj < 0.05], 1:5)
  expect_equal(result$significant, result$p_adj < 0.05)
  expect_equal(mean(result$log_ror[result$significant]), 8, tolerance = 0.1)
  expect_equal(unique(result$n_samples_num), 3)
  expect_equal(unique(result$n_samples_den), 3)
  expect_equal(unique(result$n_copies), 1)
})

test_that("test_odds_ratio_diffs does not count gene copies as samples", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  one <- made_up_pairs(n_changed = 5)
  two <- dplyr::bind_rows(one, dplyr::mutate(one, ref = "tRNA-Ala-AGC-2-1"))
  expected <- test_pairs(one)
  result <- test_pairs(two)
  expect_equal(unique(result$n_copies), 2)
  expect_equal(
    dplyr::select(result, -n_copies),
    dplyr::select(expected, -n_copies)
  )
})

test_that("test_odds_ratio_diffs gives p < 0.05 in 5% of unchanged pairs", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  share <- function(n_samples, n_copies) {
    pairs <- made_up_pairs(5000, n_samples, n_copies)
    mean(test_pairs(pairs)$p_value < 0.05)
  }
  expect_equal(share(2, 1), 0.05, tolerance = 0.2)
  expect_equal(share(3, 1), 0.05, tolerance = 0.2)
  expect_equal(share(3, 4), 0.05, tolerance = 0.2)
})

test_that("test_odds_ratio_diffs compares matched samples as pairs", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  shift <- c(-10, 0, 10)
  pairs <- made_up_pairs(n_changed = 5) |>
    dplyr::mutate(log_odds_ratio = log_odds_ratio + shift[replicate])
  expect_equal(sum(test_pairs(pairs)$significant), 0)
  matched <- test_pairs(pairs, pair_col = "replicate")
  expect_setequal(matched$pos1[matched$p_adj < 0.05], 1:5)
})

test_that("test_odds_ratio_diffs says which pairs it leaves out", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  pairs <- made_up_pairs(n_pairs = 10)
  first <- pairs$sample_id == "ctl-1"
  pairs$total_obs[first & pairs$pos1 == 1] <- 20
  pairs$log_odds_ratio[first & pairs$pos1 == 2] <- Inf
  pairs <- pairs[!(first & pairs$pos1 %in% 3:4), ]
  expect_snapshot(result <- test_pairs(pairs))
  expect_setequal(result$pos1, 5:10)
})

test_that("test_odds_ratio_diffs warns about filtered tables", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  pairs <- made_up_pairs(n_pairs = 10)
  pairs$p_adjusted <- 0.001
  expect_snapshot(. <- test_pairs(pairs))
  pairs$p_adjusted[1] <- 0.8
  expect_no_warning(test_pairs(pairs))
})

test_that("test_odds_ratio_diffs stops when it can't test", {
  skip_if_not_installed("limma")
  withr::local_seed(1)
  pairs <- made_up_pairs(n_pairs = 10)
  expect_snapshot(error = TRUE, {
    test_pairs(pairs[pairs$sample_id %in% c("ctl-1", "trt-1", "trt-2"), ])
    test_pairs(dplyr::bind_rows(pairs, pairs[1, ]))
    test_pairs(pairs[pairs$pos1 < 3, ])
    test_pairs(pairs[names(pairs) != "total_obs"])
  })
})
