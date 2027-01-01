ecoli_errors <- function() {
  readRDS(clover_example("ecoli/bcerror_summary.rds"))$bcerror_summary
}

ecoli_coords <- function() {
  read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
}

caption <- function(p) p$labels$caption

test_that("a heatmap says what was measured and compared", {
  changes <- compute_bcerror_delta(ecoli_errors(), delta = wt - tb)
  data <- suppressMessages(
    prep_mod_heatmap(changes, sprinzl_coords = ecoli_coords())
  )
  p <- plot_mod_heatmap(data, "delta", "trna_label", show_left_out = FALSE)
  expect_equal(caption(p), "Data: base-calling error, wt - tb")
  expect_equal(
    p$scales$get_scales("fill")$name,
    "Difference in base-calling error"
  )

  # One condition of the same table, and a column that clover did not make
  one <- plot_mod_heatmap(data, "wt", show_left_out = FALSE)
  expect_equal(caption(one), "Data: base-calling error, wt")
  data$score <- data$delta
  other <- plot_mod_heatmap(data, "score", show_left_out = FALSE)
  expect_equal(caption(other), "Data: score (source not recorded)")

  grouped <- suppressMessages(prep_group_heatmap(changes, ecoli_coords()))
  p <- plot_mod_heatmap(grouped, "delta", "group", show_left_out = FALSE)
  expect_equal(caption(p), "Data: base-calling error, wt - tb")
})

test_that("data made from a Sprinzl table don't take its name", {
  data <- ecoli_coords()
  data$ref <- data$trna_id
  data$delta <- 0.1
  expect_equal(
    describe_source(data, "delta"),
    "delta (source not recorded)"
  )
})

test_that("modification calls are told from base-calling error", {
  calls <- tibble::tibble(
    ref = "a",
    pos = c(1, 1),
    condition = c("wt", "mut"),
    mod_freq = c(0.5, 0.1)
  )
  changes <- compute_bcerror_delta(
    calls,
    delta = wt - mut,
    value_col = "mod_freq"
  )
  expect_equal(
    describe_source(changes, "delta"),
    c("modification calls", "wt - mut")
  )
})

test_that("the full note has cutoffs, marks and versions", {
  data <- tibble::tibble(
    ref = "a",
    sprinzl_label = c("1", "2"),
    value = 1:2,
    known = TRUE
  ) |>
    set_data_source("made-up values", "wt - tb")
  p <- plot_mod_heatmap(
    data,
    color_limits = c(-0.1, 0.1),
    highlight_col = "known",
    source_note = "full"
  )
  text <- gsub("\n", " ", caption(p))
  expect_match(text, "Data: made-up values, wt - tb. Dots: ", fixed = TRUE)
  expect_match(text, "Gray: no data. Colors stop at -0.1 and 0.1. clover ")
  expect_match(text, as.character(utils::packageVersion("clover")))
})

test_that("an option sets the length of the note", {
  data <- tibble::tibble(ref = "a", diff = 0.1, se_diff = 0.1) |>
    set_data_source("reads", "a - b")
  expect_equal(caption(plot_charging_diffs(data)), "Data: reads, a - b")
  withr::local_options(clover.source_note = "none")
  expect_null(caption(plot_charging_diffs(data)))
  expect_equal(
    caption(plot_charging_diffs(data, source_note = "short")),
    "Data: reads, a - b"
  )
  expect_snapshot(error = TRUE, {
    plot_charging_diffs(data, source_note = "long")
  })
})

test_that("joined tables lose the comparison of the first one", {
  data <- tibble::tibble(ref = "a", diff = 0.1, se_diff = 0.1)
  first <- set_data_source(data, "reads", "a - b")
  second <- set_data_source(data, "reads", "a - c")
  expect_equal(
    caption(plot_charging_diffs(dplyr::bind_rows(first, second))),
    "Data: reads, conditions not recorded"
  )
})

test_that("the source follows charging and odds ratios to their plots", {
  results <- read_pipeline_results(clover_example("ecoli/config.yaml"))
  charging <- results$charging
  charging$condition <- sub(".*-(ctl|inf)-.*", "\\1", charging$sample_id)
  diffs <- compute_charging_diffs(
    charging,
    numerator = "inf",
    denominator = "ctl"
  )
  expect_equal(
    caption(plot_charging_diffs(diffs)),
    "Data: charged and uncharged reads, inf - ctl"
  )

  pairs <- clean_odds_ratios(results$odds_ratios)
  pairs$condition <- sub(".*-(ctl|inf)-.*", "\\1", pairs$sample_id)
  by_condition <- lapply(
    split(pairs, pairs$condition),
    aggregate_or_isodecoder
  )
  change <- compute_ror_isodecoder(by_condition$inf, by_condition$ctl)
  shown <- c("modification calls", "inf - ctl")
  expect_equal(describe_source(change), shown)
  scores <- change |>
    prepare_rewiring_matrix(sig_only = FALSE) |>
    calculate_rewiring_scores()
  expect_equal(describe_source(scores), shown)
  links <- filter_linkages(pairs[pairs$sample_id == "wt-15-ctl-01", ])
  expect_equal(
    describe_source(links),
    c("modification calls", "wt-15-ctl-01")
  )
})

test_that("only versions are read from the pipeline's manifest", {
  dir <- withr::local_tempdir()
  expect_null(read_manifest_versions(dir))
  writeLines(
    '{
      "pipeline": {"git_commit": "0123456789", "git_tag": null},
      "execution": {"user": "someone", "hostname": "machine"},
      "config": {"base_calling_model": "/home/someone/rna004_sup@v5"},
      "tools": {"dorado": "1.3.1"}
    }',
    file.path(dir, "manifest.json")
  )
  expect_equal(
    read_manifest_versions(dir),
    c(
      `aa-tRNA-seq-pipeline` = "0123456",
      dorado = "1.3.1",
      model = "rna004_sup@v5"
    )
  )
  writeLines("{", file.path(dir, "manifest.json"))
  expect_message(expect_null(read_manifest_versions(dir)), "Could not read")
})

test_that("chord plots name charging and the direction of a change", {
  skip_if_not_installed("circlize")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  sectors <- NULL
  legend <- NULL
  local_mocked_bindings(
    add_sector_labels = \() sectors <<- circlize::get.all.sector.index(),
    add_chord_legend = \(labels, colors) legend <<- labels
  )
  pairs <- tibble::tibble(
    pos1 = c(8, 20),
    pos2 = c(999, 30),
    log_odds_ratio = 2,
    log_ror = 2,
    p_value = 0.001,
    total_obs = 500
  )
  plot_chord_or(pairs)
  expect_equal(sectors, c("8", "20", "30", "charging"))
  plot_chord_ror(pairs)
  expect_equal(legend, c("More together", "Less together"))
  plot_chord_ror(set_data_source(pairs, "modification calls", "inf - ctl"))
  expect_equal(legend, c("More together in inf", "Less together in inf"))
})
