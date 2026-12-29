test_that("read_charging needs only the tRNA name and the two counts", {
  tmp <- withr::local_tempfile(
    lines = c("tRNA\tcounts_charged\tcounts_uncharged", "tRNA-Ala\t100\t50"),
    fileext = ".tsv"
  )
  expect_named(
    read_charging(tmp),
    c("ref", "counts_charged", "counts_uncharged")
  )
})

test_that("read_charging explains a file it can't use", {
  withr::local_dir(withr::local_tempdir())
  writeLines(c("tRNA\tcharged\tuncharged", "tRNA-Ala\t100\t50"), "names.tsv")
  writeLines(
    c("tRNA\tcounts_charged\tcounts_uncharged", "tRNA-Ala\tmany\t50"),
    "text.tsv"
  )
  file.create("empty.tsv")

  expect_snapshot(error = TRUE, {
    read_charging("names.tsv")
    read_charging("text.tsv")
    read_charging("empty.tsv")
  })
})

test_that("read_charging_multi names the file with the wrong columns", {
  withr::local_dir(withr::local_tempdir())
  header <- "tRNA\tcounts_charged\tcounts_uncharged"
  writeLines(c(header, "tRNA-Ala\t100\t50"), "good.tsv")
  writeLines(c("tRNA\tcharged", "tRNA-Ala\t100"), "bad.tsv")

  expect_snapshot(
    read_charging_multi(c(s1 = "good.tsv", s2 = "bad.tsv")),
    error = TRUE
  )
})

test_that("read_odds_ratios explains a file it can't use", {
  withr::local_dir(withr::local_tempdir())
  # Columns of the odds ratio tables from nanoseq-analysis
  writeLines(
    c(
      paste(
        c(
          "trna_id",
          "comparison",
          "OR",
          "fisher_or",
          "corrected_p_value",
          "both_modified",
          "total_reads"
        ),
        collapse = "\t"
      ),
      "tRNA-Ala-GGC-1-1\t8_34\t2\t2\t0.01\t10\t100"
    ),
    "combined_sig_ors_mapped.tsv"
  )
  expect_snapshot(
    read_odds_ratios("combined_sig_ors_mapped.tsv"),
    error = TRUE
  )
})

test_that("read_odds_ratios reads a file with no rows", {
  path <- clover_example(
    "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
  )
  tmp <- withr::local_tempfile(lines = readLines(path, n = 1))

  result <- read_odds_ratios(tmp)
  expect_equal(nrow(result), 0)
  expect_type(result$log_odds_ratio, "double")
})

test_that("read_odds_ratios reads a saved compute_odds_ratios() table", {
  tmp <- withr::local_tempfile(fileext = ".tsv")
  saved <- tibble::tibble(
    ref = "tRNA-Ala",
    pos1 = "8",
    pos2 = "34",
    odds_ratio = 2,
    log_odds_ratio = log(2),
    p_value = 0.01,
    total_obs = 100
  )
  readr::write_tsv(saved, tmp)

  expect_no_warning(result <- read_odds_ratios(tmp))
  expect_named(result, names(saved))
})

test_that("read_bcerror explains a file it can't use", {
  path <- clover_example(
    "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.bcerror.tsv.gz"
  )
  raw <- readr::read_tsv(path, n_max = 3, show_col_types = FALSE)
  withr::local_dir(withr::local_tempdir())

  # Columns that nanopore-trna-mods adds
  raw |>
    dplyr::mutate(BCErrorFreq_IVT = 0, BCErrorFreq_resid = 0) |>
    readr::write_tsv("full_ivt_residuals.tsv")
  raw |>
    dplyr::select(-"BCErrorFreq", -"MeanQual") |>
    readr::write_tsv("incomplete.tsv")

  expect_snapshot(error = TRUE, {
    read_bcerror("full_ivt_residuals.tsv")
    read_bcerror("incomplete.tsv")
  })
})

test_that("read_bedmethyl and summarize_mod_calls explain files they can't use", {
  withr::local_dir(withr::local_tempdir())
  # modkit pileup --mixed-delim puts spaces between the last nine columns
  writeLines(
    "tRNA-Glu\t10\t11\tm\t50\t+\t10\t11\t255,0,0\t50 40.0 20 30 0 0 0 0 0",
    "mixed.bed"
  )
  writeLines(c("read_id\tref_position", "read_1\t34"), "calls.tsv")

  expect_snapshot(error = TRUE, {
    read_bedmethyl("mixed.bed")
    summarize_mod_calls("calls.tsv")
    compute_odds_ratios("calls.tsv")
  })
})

test_that("read_sprinzl_coords names the missing columns", {
  withr::local_dir(withr::local_tempdir())
  writeLines(c("trna_id\tpos\tresidue", "tRNA-Ala\t1\tG"), "coords.tsv")
  expect_snapshot(read_sprinzl_coords("coords.tsv"), error = TRUE)
})
