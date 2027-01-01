test_that("read_charging reads a TSV file", {
  tmp <- withr::local_tempfile(fileext = ".tsv")
  writeLines(
    c(
      "tRNA\tcounts_charged\tcounts_uncharged\tcpm_charged\tcpm_uncharged",
      "tRNA-Ala-AGC-1\t100\t50\t666.7\t333.3",
      "tRNA-Gly-GCC-1\t200\t80\t714.3\t285.7"
    ),
    tmp
  )

  result <- read_charging(tmp)

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 2)
  expect_true(all(
    c("ref", "counts_charged", "counts_uncharged") %in% names(result)
  ))
  expect_equal(result$counts_charged, c(100, 200))
})

test_that("read_odds_ratios reads a TSV file", {
  path <- clover_example(
    "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
  )
  result <- read_odds_ratios(path)

  expect_s3_class(result, "tbl_df")
  expect_true(nrow(result) > 0)
  expect_true(all(
    c("ref", "pos1", "pos2", "odds_ratio", "log_odds_ratio", "p_adjusted") %in%
      names(result)
  ))
})

test_that("read_charging_multi combines samples", {
  tmp1 <- withr::local_tempfile(fileext = ".tsv")
  tmp2 <- withr::local_tempfile(fileext = ".tsv")

  header <- "tRNA\tcounts_charged\tcounts_uncharged"
  writeLines(c(header, "tRNA-Ala\t100\t50"), tmp1)
  writeLines(c(header, "tRNA-Ala\t120\t60"), tmp2)

  paths <- c(sample1 = tmp1, sample2 = tmp2)
  result <- read_charging_multi(paths)

  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 2)
  expect_true("sample_id" %in% names(result))
  expect_equal(sort(unique(result$sample_id)), c("sample1", "sample2"))
})

test_that("read_charging_multi errors on unnamed paths", {
  expect_snapshot(
    read_charging_multi(c("/fake/path1", "/fake/path2")),
    error = TRUE
  )
})

test_that("read_odds_ratios_multi combines samples", {
  paths <- c(
    ctl = clover_example(
      "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
    ),
    inf = clover_example(
      "ecoli/summary/tables/wt-15-inf-01/wt-15-inf-01.odds_ratios_filtered.tsv.gz"
    )
  )
  result <- read_odds_ratios_multi(paths)

  expect_s3_class(result, "tbl_df")
  expect_true(nrow(result) > 0)
  expect_true("sample_id" %in% names(result))
  expect_equal(sort(unique(result$sample_id)), c("ctl", "inf"))
})

test_that("read_odds_ratios_multi errors on unnamed paths", {
  expect_snapshot(
    read_odds_ratios_multi(c("/fake/path1")),
    error = TRUE
  )
})

test_that("read_charging works with ecoli test data", {
  path <- clover_example(
    "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz"
  )
  result <- read_charging(path)

  expect_s3_class(result, "tbl_df")
  expect_true(nrow(result) > 0)
  expect_true(all(
    c("ref", "counts_charged", "counts_uncharged") %in% names(result)
  ))
})

test_that("compute_charging_diffs returns expected columns", {
  config_path <- clover_example("ecoli/config.yaml")
  config <- read_pipeline_config(config_path)
  files <- list_pipeline_files(config, types = "charging")
  paths <- setNames(files$path, files$sample_id)
  charging <- read_charging_multi(paths)
  charging$condition <- ifelse(grepl("ctl", charging$sample_id), "ctl", "inf")

  result <- compute_charging_diffs(
    charging,
    numerator = "inf",
    denominator = "ctl",
    min_count = 50
  )

  expect_s3_class(result, "tbl_df")
  expect_named(
    result,
    c(
      "ref",
      "ratio_numerator",
      "ratio_denominator",
      "se_numerator",
      "se_denominator",
      "diff",
      "se_diff"
    )
  )
  expect_true(nrow(result) > 0)
  expect_s3_class(result$ref, "factor")
})

# Control is 66% and 74% charged (mean 70%), infected is 27% and 33% (mean 30%).
# With two samples, the standard error is half the gap between them.
charging_by_hand <- function() {
  tibble::tibble(
    sample_id = c("ctl-1", "ctl-2", "inf-1", "inf-2"),
    condition = c("ctl", "ctl", "inf", "inf"),
    ref = "tRNA-Ala-AGC-1",
    counts_charged = c(66, 74, 27, 33),
    counts_uncharged = c(34, 26, 73, 67)
  )
}

test_that("compute_charging_diffs subtracts denominator from numerator", {
  result <- compute_charging_diffs(
    charging_by_hand(),
    numerator = "inf",
    denominator = "ctl"
  )

  expect_equal(result$ratio_numerator, 0.30)
  expect_equal(result$ratio_denominator, 0.70)
  expect_equal(result$diff, -0.40)
})

test_that("compute_charging_diffs returns standard errors", {
  result <- compute_charging_diffs(
    charging_by_hand(),
    numerator = "inf",
    denominator = "ctl"
  )

  expect_equal(result$se_numerator, 0.03)
  expect_equal(result$se_denominator, 0.04)
  expect_equal(result$se_diff, 0.05)
})

test_that("compute_charging_diffs n_top limits rows", {
  config_path <- clover_example("ecoli/config.yaml")
  config <- read_pipeline_config(config_path)
  files <- list_pipeline_files(config, types = "charging")
  paths <- setNames(files$path, files$sample_id)
  charging <- read_charging_multi(paths)
  charging$condition <- ifelse(grepl("ctl", charging$sample_id), "ctl", "inf")

  result <- compute_charging_diffs(
    charging,
    numerator = "inf",
    denominator = "ctl",
    n_top = 5
  )

  expect_lte(nrow(result), 5)
})

test_that("compute_charging_diffs stops when a tRNA has two entries", {
  charging <- charging_by_hand()
  doubled <- dplyr::bind_rows(
    charging,
    dplyr::mutate(charging, ref = paste0(ref, "-uncharged"))
  )
  expect_snapshot(
    error = TRUE,
    compute_charging_diffs(doubled, numerator = "inf", denominator = "ctl")
  )
})

test_that("bundled charging tables have one entry per tRNA", {
  paths <- list.files(
    clover_example("ecoli/summary/tables"),
    pattern = "charging\\.cpm\\.tsv\\.gz$",
    recursive = TRUE,
    full.names = TRUE
  )
  expect_length(paths, 6)
  trna <- names(read_fasta(clover_example("ecoli/trna_only.fa.gz")))

  reads <- 0
  for (path in paths) {
    charging <- read_charging(path)
    expect_setequal(charging$ref, trna)
    expect_equal(anyDuplicated(charging$ref), 0)
    counts <- c(charging$counts_charged, charging$counts_uncharged)
    expect_equal(
      c(charging$cpm_charged, charging$cpm_uncharged),
      counts / sum(counts) * 1e6
    )
    reads <- reads + sum(counts)
  }
  # Every read of the original tables is kept
  expect_equal(reads, 6025147)
})

test_that("compute_charging_diffs errors when condition column missing", {
  charging <- tibble::tibble(
    ref = "tRNA-Ala-AGC-1",
    counts_charged = 100,
    counts_uncharged = 50,
    sample_id = "s1"
  )

  expect_snapshot(
    compute_charging_diffs(charging, numerator = "a", denominator = "b"),
    error = TRUE
  )
})

test_that("pairwise_fisher_exact returns correct structure", {
  mat <- matrix(
    c(1L, 1L, 0L, 0L, 1L, 0L, 1L, 0L, 1L, 0L, 0L, 1L),
    nrow = 6,
    ncol = 2
  )

  result <- pairwise_fisher_exact(mat)

  expect_s3_class(result, "data.frame")
  expect_named(
    result,
    c("pos1", "pos2", "odds_ratio", "log_odds_ratio", "p_value", "total_obs")
  )
  expect_equal(nrow(result), 1)
  expect_equal(result$pos1, 1L)
  expect_equal(result$pos2, 2L)
  expect_equal(result$total_obs, 6L)
})

test_that("pairwise_fisher_exact p-values match fisher.test", {
  mat <- matrix(
    c(
      1L,
      1L,
      1L,
      1L,
      1L,
      0L,
      0L,
      0L,
      0L,
      0L,
      1L,
      1L,
      1L,
      1L,
      0L,
      1L,
      0L,
      0L,
      0L,
      0L
    ),
    nrow = 10,
    ncol = 2
  )

  result <- pairwise_fisher_exact(mat)

  tbl <- table(
    factor(mat[, 1], levels = c(0, 1)),
    factor(mat[, 2], levels = c(0, 1))
  )
  ft <- fisher.test(tbl)

  expect_equal(result$p_value, ft$p.value, tolerance = 1e-6)
  expect_equal(result$odds_ratio, 16)
  expect_equal(result$log_odds_ratio, log(16))
})

test_that("pairwise_fisher_exact handles multiple column pairs", {
  mat <- matrix(
    c(1L, 1L, 0L, 0L, 0L, 0L, 1L, 0L, 1L, 0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L, 0L),
    nrow = 6,
    ncol = 3
  )

  result <- pairwise_fisher_exact(mat)

  expect_equal(nrow(result), 3)
  expect_equal(result$pos1, c(1L, 1L, 2L))
  expect_equal(result$pos2, c(2L, 3L, 3L))
})

test_that("pairwise_fisher_exact skips zero-marginal pairs", {
  mat <- matrix(
    c(0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L, 0L, 0L, 0L, 0L),
    nrow = 6,
    ncol = 2
  )

  result <- pairwise_fisher_exact(mat)

  expect_equal(nrow(result), 0)
})

test_that("pairwise_fisher_exact uses Haldane correction for zero cells", {
  # a=3, b=0, c=2, d=5 -> one cell is zero, Haldane correction applies
  mat <- matrix(
    c(
      1L,
      1L,
      1L,
      0L,
      0L,
      0L,
      0L,
      0L,
      0L,
      0L,
      1L,
      1L,
      1L,
      0L,
      0L,
      1L,
      1L,
      0L,
      0L,
      0L
    ),
    nrow = 10,
    ncol = 2
  )

  result <- pairwise_fisher_exact(mat)

  expected_or <- (3 + 0.5) * (5 + 0.5) / ((0 + 0.5) * (2 + 0.5))
  expect_equal(result$odds_ratio, expected_or)
})

# Made-up reads for 30 tRNAs and three samples per condition. `change` is the
# true change in log odds of charging in the treated samples.
made_up_charging <- function(change, pair_effect = c(0, 0, 0)) {
  withr::local_seed(1)
  baseline <- seq(-1, 1, length.out = 30)
  samples <- expand.grid(
    culture = 1:3,
    condition = c("control", "treated"),
    stringsAsFactors = FALSE
  )
  purrr::pmap(samples, \(culture, condition) {
    log_odds <- baseline +
      pair_effect[culture] +
      (condition == "treated") * change +
      rnorm(30, sd = 0.05)
    tibble::tibble(
      ref = paste0("tRNA-", 1:30),
      sample_id = paste(condition, culture, sep = "-"),
      condition = condition,
      culture = culture,
      counts_charged = 1000 * plogis(log_odds),
      counts_uncharged = 1000 * plogis(-log_odds)
    )
  }) |>
    dplyr::bind_rows()
}

test_that("test_charging_diffs reports a drop that all tRNAs share", {
  skip_if_not_installed("limma")
  result <- test_charging_diffs(
    made_up_charging(change = -1.5),
    numerator = "treated",
    denominator = "control"
  )

  expect_equal(result$overall$n_trna, 30)
  expect_lt(result$overall$pvalue, 0.001)
  expect_equal(result$overall$diff, plogis(-1.5) - plogis(0), tolerance = 0.05)
  expect_equal(sum(result$per_trna$padj < 0.05), 30)
  expect_equal(sum(result$per_trna$relative_padj < 0.05), 0)
})

test_that("test_charging_diffs separates a few tRNAs from the rest", {
  skip_if_not_installed("limma")
  result <- test_charging_diffs(
    made_up_charging(change = c(rep(-1.5, 3), rep(0, 27))),
    numerator = "treated",
    denominator = "control"
  )
  changed <- paste0("tRNA-", 1:3)
  per_trna <- result$per_trna

  expect_gt(result$overall$pvalue, 0.05)
  expect_setequal(per_trna$ref[per_trna$padj < 0.05], changed)
  expect_setequal(per_trna$ref[per_trna$relative_padj < 0.05], changed)
})

test_that("test_charging_diffs calls nothing when nothing changed", {
  skip_if_not_installed("limma")
  result <- test_charging_diffs(
    made_up_charging(change = 0),
    numerator = "treated",
    denominator = "control"
  )

  expect_gt(result$overall$pvalue, 0.05)
  expect_equal(sum(result$per_trna$padj < 0.05), 0)
  expect_equal(sum(result$per_trna$relative_padj < 0.05), 0)
})

test_that("test_charging_diffs reports the shared drop DESeq2 scales away", {
  skip_if_not_installed("limma")
  skip_if_not_installed("DESeq2")
  control <- read_pipeline_results(
    clover_example("ecoli/config.yaml"),
    types = "charging"
  )$charging |>
    dplyr::filter(grepl("ctl", sample_id)) |>
    dplyr::mutate(condition = "control")
  # Half of the charged reads of every tRNA become uncharged
  treated <- control |>
    dplyr::mutate(
      sample_id = sub("ctl", "trt", sample_id),
      condition = "treated",
      counts_uncharged = counts_uncharged + counts_charged / 2,
      counts_charged = counts_charged / 2
    )
  charging <- dplyr::bind_rows(control, treated)

  result <- test_charging_diffs(
    charging,
    numerator = "treated",
    denominator = "control"
  )
  expect_lt(result$overall$pvalue, 0.05)
  expect_equal(
    result$overall$ratio_numerator / result$overall$ratio_denominator,
    0.5,
    tolerance = 0.02
  )

  mat <- charging_count_matrix(charging)
  info <- dplyr::distinct(charging, sample_id, condition)
  dds <- suppressMessages(suppressWarnings(run_deseq(
    mat,
    build_coldata(mat, info),
    design = ~ condition + charge_status + condition:charge_status
  )))
  deseq <- DESeq2::results(
    dds,
    name = "conditiontreated.charge_statuscharged"
  )
  expect_equal(sum(deseq$padj < 0.05, na.rm = TRUE), 0)
})

test_that("test_charging_diffs overall test is a t-test on sample medians", {
  skip_if_not_installed("limma")
  charging <- made_up_charging(change = -0.2, pair_effect = c(-0.5, 0, 0.5))
  medians <- charging |>
    dplyr::summarise(
      log_odds = median(log((counts_charged + 0.5) / (counts_uncharged + 0.5))),
      .by = c("condition", "culture")
    )
  treated <- medians$log_odds[medians$condition == "treated"]
  control <- medians$log_odds[medians$condition == "control"]

  unpaired <- test_charging_diffs(
    charging,
    numerator = "treated",
    denominator = "control"
  )
  by_hand <- t.test(treated, control, var.equal = TRUE)
  expect_equal(unpaired$overall$pvalue, by_hand$p.value)
  expect_equal(unpaired$overall$ratio_numerator, plogis(mean(treated)))
  expect_equal(
    unpaired$overall$diff_low,
    plogis(mean(control) + by_hand$conf.int[1]) - plogis(mean(control))
  )

  paired <- test_charging_diffs(
    charging,
    numerator = "treated",
    denominator = "control",
    pair_col = "culture"
  )
  by_hand <- t.test(treated, control, paired = TRUE)
  expect_equal(paired$overall$pvalue, by_hand$p.value)
  expect_equal(paired$overall$diff, unpaired$overall$diff)
  expect_lt(paired$overall$pvalue, unpaired$overall$pvalue)
})

test_that("test_charging_diffs gives the opposite sign when swapped", {
  skip_if_not_installed("limma")
  charging <- made_up_charging(change = -1.5)
  down <- test_charging_diffs(
    charging,
    numerator = "treated",
    denominator = "control"
  )
  up <- test_charging_diffs(
    charging,
    numerator = "control",
    denominator = "treated"
  )

  expect_lt(down$overall$diff, 0)
  expect_equal(up$overall$diff, -down$overall$diff)
  expect_equal(up$overall$pvalue, down$overall$pvalue)
})

test_that("test_charging_diffs names the tRNAs it leaves out", {
  skip_if_not_installed("limma")
  charging <- made_up_charging(change = 0) |>
    dplyr::filter(!(ref == "tRNA-4" & sample_id == "control-2"))

  expect_snapshot(
    result <- test_charging_diffs(
      charging,
      numerator = "treated",
      denominator = "control"
    )
  )
  expect_equal(result$overall$n_trna, 29)
})

test_that("test_charging_diffs explains input it can't use", {
  skip_if_not_installed("limma")
  charging <- made_up_charging(change = 0)
  run <- function(data, numerator = "treated", ...) {
    test_charging_diffs(
      data,
      numerator = numerator,
      denominator = "control",
      ...
    )
  }

  expect_snapshot(error = TRUE, {
    run(charging, pair_col = "flask")
    run(charging, numerator = "starved")
    run(dplyr::filter(charging, sample_id != "control-3"), pair_col = "culture")
    run(dplyr::mutate(charging, sample_id = "one"))
    run(dplyr::filter(charging, ref %in% c("tRNA-1", "tRNA-2")))
    run(dplyr::mutate(charging, ref = sub("-1$", "-1-uncharged", ref)))
  })
})
