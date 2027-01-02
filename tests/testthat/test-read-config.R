test_that("read_pipeline_config parses YAML with inline samples", {
  tmp <- normalizePath(withr::local_tempdir())

  config_text <- paste(
    "samples:",
    "  sample1: data/sample1.pod5",
    "  sample2: data/sample2.pod5",
    "output_dir: results",
    "fasta: ref/trna.fa",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  cfg <- read_pipeline_config(config_path)

  expect_type(cfg, "list")
  expect_named(cfg, c("samples", "output_dir", "fasta", "config_dir"))
  expect_s3_class(cfg$samples, "tbl_df")
  expect_equal(nrow(cfg$samples), 2)
  expect_named(cfg$samples, c("sample_id", "data_path"))
  expect_equal(cfg$samples$sample_id, c("sample1", "sample2"))

  # Paths should be resolved relative to config dir
  expect_true(startsWith(cfg$output_dir, tmp))
  expect_true(startsWith(cfg$fasta, tmp))
})

test_that("read_pipeline_config parses YAML with TSV sample file (headered)", {
  tmp <- withr::local_tempdir()

  # Create a samples TSV with header
  samples_tsv <- file.path(tmp, "samples.tsv")
  writeLines(
    c("sample_id\tdata_path", "s1\tdata/s1.pod5", "s2\tdata/s2.pod5"),
    samples_tsv
  )

  config_text <- paste(
    "samples: samples.tsv",
    "output_dir: results",
    "fasta: ref/trna.fa",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  cfg <- read_pipeline_config(config_path)

  expect_s3_class(cfg$samples, "tbl_df")
  expect_equal(nrow(cfg$samples), 2)
  expect_true("sample_id" %in% names(cfg$samples))
})

test_that("read_pipeline_config handles headerless samples.tsv", {
  tmp <- withr::local_tempdir()

  # Create a headerless samples TSV (real pipeline format)
  samples_tsv <- file.path(tmp, "samples.tsv")
  writeLines(
    c("s1\t/data/s1.pod5", "s2\t/data/s2.pod5"),
    samples_tsv
  )

  config_text <- paste(
    "samples: samples.tsv",
    "output_dir: results",
    "fasta: ref/trna.fa",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  cfg <- read_pipeline_config(config_path)

  expect_s3_class(cfg$samples, "tbl_df")
  expect_equal(nrow(cfg$samples), 2)
  expect_named(cfg$samples, c("sample_id", "data_path"))
  expect_equal(cfg$samples$sample_id, c("s1", "s2"))
})

test_that("read_pipeline_config supports output_directory key", {
  tmp <- normalizePath(withr::local_tempdir())

  config_text <- paste(
    "samples:",
    "  sample1: data/s1.pod5",
    "output_directory: results",
    "fasta: ref/trna.fa",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  cfg <- read_pipeline_config(config_path)

  expect_true(startsWith(cfg$output_dir, tmp))
  expect_true(grepl("results$", cfg$output_dir))
})

test_that("read_pipeline_config resolves absolute paths correctly", {
  tmp <- withr::local_tempdir()

  config_text <- paste(
    "samples:",
    "  sample1: data/s1.pod5",
    "output_dir: /absolute/path/results",
    "fasta: ref/trna.fa",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  cfg <- read_pipeline_config(config_path)

  expect_equal(cfg$output_dir, "/absolute/path/results")
})

test_that("read_pipeline_config works with ecoli test data", {
  config_path <- clover_example("ecoli/config.yaml")
  cfg <- read_pipeline_config(config_path)

  expect_type(cfg, "list")
  expect_equal(nrow(cfg$samples), 6)
  expect_true(all(grepl("^wt-15-", cfg$samples$sample_id)))
})

test_that("list_pipeline_files constructs correct paths", {
  config <- list(
    samples = tibble::tibble(
      sample_id = c("s1", "s2"),
      data_path = c("/data/s1.pod5", "/data/s2.pod5")
    ),
    output_dir = "/out"
  )

  files <- list_pipeline_files(config, types = c("charging", "bcerror"))

  expect_s3_class(files, "tbl_df")
  expect_named(files, c("sample_id", "type", "path"))
  expect_equal(nrow(files), 4) # 2 samples x 2 types

  # Check charging path format
  charging_files <- files[files$type == "charging", ]
  expect_true(all(grepl("charging\\.cpm\\.tsv\\.gz$", charging_files$path)))

  # Check bcerror path format
  bcerror_files <- files[files$type == "bcerror", ]
  expect_true(all(grepl("bcerror\\.tsv\\.gz$", bcerror_files$path)))
})

test_that("read_pipeline_results reads the unfiltered odds ratios", {
  dir <- withr::local_tempdir()
  file.copy(clover_example("ecoli"), dir, recursive = TRUE)
  config_path <- file.path(dir, "ecoli", "config.yaml")
  config <- read_pipeline_config(config_path)
  filtered <- list_pipeline_files(config, types = "odds_ratios")$path
  unfiltered <- list_pipeline_files(config, types = "odds_ratios_unfiltered")
  expect_equal(
    basename(unfiltered$path[1]),
    "wt-15-ctl-01.odds_ratios.tsv.gz"
  )
  file.rename(filtered, unfiltered$path)
  results <- read_pipeline_results(
    config_path,
    types = "odds_ratios_unfiltered"
  )
  expect_named(results, "odds_ratios_unfiltered")
  expect_equal(
    unique(results$odds_ratios_unfiltered$sample_id),
    config$samples$sample_id
  )
})

test_that("list_pipeline_files validates types", {
  config <- list(
    samples = tibble::tibble(sample_id = "s1", data_path = "/d/s1"),
    output_dir = "/out"
  )

  expect_snapshot(
    list_pipeline_files(config, types = "invalid_type"),
    error = TRUE
  )
})

test_that("read_pipeline_results loads charging data", {
  config_path <- clover_example("ecoli/config.yaml")
  results <- read_pipeline_results(config_path, types = "charging")

  expect_type(results, "list")
  expect_s3_class(results$charging, "tbl_df")
  expect_true(nrow(results$charging) > 0)
  expect_true("sample_id" %in% names(results$charging))
})

test_that("read_pipeline_results returns NULL for missing types", {
  tmp <- withr::local_tempdir()
  config_text <- paste(
    "samples:",
    "  s1: data/s1.pod5",
    "output_dir: results",
    sep = "\n"
  )
  config_path <- file.path(tmp, "config.yaml")
  writeLines(config_text, config_path)

  results <- read_pipeline_results(config_path, types = "charging")

  expect_type(results, "list")
  expect_null(results$charging)
})

local_ecoli_copy <- function(remove, env = parent.frame()) {
  tmp <- withr::local_tempdir(.local_envir = env)
  file.copy(clover_example("ecoli"), tmp, recursive = TRUE)
  tables <- file.path(tmp, "ecoli", "summary", "tables")
  file.remove(file.path(tables, dirname(remove), basename(remove)))
  file.path(tmp, "ecoli", "config.yaml")
}

hide_tmp <- function(x) {
  gsub("'[^']*/summary/tables/", "'<output_dir>/summary/tables/", x)
}

test_that("read_pipeline_results names each missing file and its sample", {
  config_path <- local_ecoli_copy(c(
    "wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz",
    "wt-15-inf-02/wt-15-inf-02.charging.cpm.tsv.gz",
    "wt-15-inf-02/wt-15-inf-02.bcerror.tsv.gz"
  ))

  expect_snapshot(
    results <- read_pipeline_results(config_path),
    transform = hide_tmp
  )

  full <- read_pipeline_results(clover_example("ecoli/config.yaml"))
  gone <- list(
    charging = c("wt-15-ctl-01", "wt-15-inf-02"),
    bcerror = "wt-15-inf-02",
    odds_ratios = character()
  )
  for (type in names(gone)) {
    expected <- full[[type]][!full[[type]]$sample_id %in% gone[[type]], ]
    expect_equal(results[[type]], expected, ignore_attr = TRUE)
  }
})

test_that("read_pipeline_results is quiet when every file is present", {
  expect_no_warning(read_pipeline_results(clover_example("ecoli/config.yaml")))
})

test_that("read_pipeline_results is quiet when no sample has a result type", {
  samples <- read_pipeline_config(clover_example("ecoli/config.yaml"))$samples
  ids <- samples$sample_id
  config_path <- local_ecoli_copy(
    file.path(ids, paste0(ids, ".odds_ratios_filtered.tsv.gz"))
  )

  expect_no_warning(results <- read_pipeline_results(config_path))
  expect_null(results$odds_ratios)
  expect_setequal(results$charging$sample_id, ids)
})

test_that("read_pipeline_results prints braces in a missing path literally", {
  files <- tibble::tibble(
    sample_id = c("s{1}", "s2"),
    type = "charging",
    path = c("/out/{run}/s1.tsv.gz", "/out/{run}/s2.tsv.gz"),
    exists = c(FALSE, TRUE)
  )

  expect_snapshot(warn_missing_files(files, call = NULL))
})
