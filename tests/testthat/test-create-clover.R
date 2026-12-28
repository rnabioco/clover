test_that("read_fasta returns DNAStringSet with correct names", {
  fa <- clover_example("ecoli/trna_only.fa.gz")
  result <- read_fasta(fa)

  expect_s4_class(result, "DNAStringSet")
  expect_true(length(result) > 0)
  expect_true(all(nchar(as.character(result)) > 0))
})

test_that("read_mod_annotations returns tibble with expected columns", {
  withr::local_options(lifecycle_verbosity = "quiet")
  tmp <- withr::local_tempfile(fileext = ".tsv")
  writeLines(
    c("ref\tpos\tmod_full\tmod1", "tRNA-Ala\t20\t1-methyladenosine\tm1A"),
    tmp
  )
  result <- read_mod_annotations(tmp)

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("ref", "pos", "mod_full", "mod1"))
  expect_equal(nrow(result), 1)
})

test_that("create_clover builds SE from ecoli test data", {
  config_path <- clover_example("ecoli/config.yaml")

  se <- create_clover(config_path, types = c("charging", "bcerror"))

  expect_s4_class(se, "SummarizedExperiment")

  # Check counts assay exists and has correct dimensions
  counts <- SummarizedExperiment::assay(se, "counts")
  expect_true(is.matrix(counts))
  expect_equal(ncol(counts), 6) # 6 samples
  expect_true(nrow(counts) > 0)

  # Column names should be sample IDs
  expect_true(all(grepl("^wt-15-", colnames(counts))))

  # Check colData
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  expect_true("sample_id" %in% names(cd))
  expect_equal(nrow(cd), 6)

  # Check metadata has charging and bcerror
  meta <- S4Vectors::metadata(se)
  expect_true("config" %in% names(meta))
  expect_s3_class(meta$charging, "tbl_df")
  expect_true(nrow(meta$charging) > 0)
  expect_s3_class(meta$bcerror, "tbl_df")
  expect_true(nrow(meta$bcerror) > 0)

  # Check rowData
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  expect_true("ref" %in% names(rd))
})

test_that("create_clover with sample_info merges metadata", {
  config_path <- clover_example("ecoli/config.yaml")

  sample_info <- data.frame(
    sample_id = c(
      "wt-15-ctl-01",
      "wt-15-ctl-02",
      "wt-15-ctl-03",
      "wt-15-inf-01",
      "wt-15-inf-02",
      "wt-15-inf-03"
    ),
    condition = rep(c("ctl", "inf"), each = 3)
  )

  se <- create_clover(
    config_path,
    types = "charging",
    sample_info = sample_info
  )

  cd <- as.data.frame(SummarizedExperiment::colData(se))
  expect_true("condition" %in% names(cd))
  expect_equal(sort(unique(cd$condition)), c("ctl", "inf"))
})

test_that("create_clover errors when sample_info is missing a sample", {
  sample_info <- data.frame(
    sample_id = c(
      "wt-15-ctl-02",
      "wt-15-ctl-03",
      "wt-15-inf-01",
      "wt-15-inf-02",
      "wt-15-inf-03"
    ),
    condition = c("ctl", "ctl", "inf", "inf", "inf")
  )

  expect_snapshot(
    create_clover(
      clover_example("ecoli/config.yaml"),
      types = "charging",
      sample_info = sample_info
    ),
    error = TRUE
  )
})

test_that("create_clover without charging data points to the table function", {
  expect_snapshot(
    create_clover(clover_example("ecoli/config.yaml"), types = "bcerror"),
    error = TRUE
  )
})

test_that("create_clover loads FASTA into metadata", {
  config_path <- clover_example("ecoli/config.yaml")

  se <- create_clover(config_path, types = "charging")

  meta <- S4Vectors::metadata(se)
  expect_true("fasta" %in% names(meta))
  expect_s4_class(meta$fasta, "DNAStringSet")
})

test_that("create_clover() describes each tRNA in rowData", {
  config_path <- clover_example("ecoli/config.yaml")
  expect_no_warning(se <- create_clover(config_path))

  rd <- SummarizedExperiment::rowData(se)
  expect_equal(rownames(rd), rownames(se))
  expect_equal(rd$ref, rownames(se))
  phage <- startsWith(rd$ref, "phage-")
  expect_equal(rd$genome, ifelse(phage, "phage", "host"))
  expect_equal(unique(rd$bases_before), 24L)

  for (type in c("charging", "bcerror", "odds_ratios")) {
    data <- S4Vectors::metadata(se)[[type]]
    expect_equal(sum(is.na(data$name)), 0, info = type)
  }
})

test_that("create_clover() uses a supplied reference table", {
  tbl <- create_reference_table(
    clover_example("ecoli/validated.fa.gz"),
    organism = c(host = "Escherichia coli", phage = "T4 phage")
  )
  path <- withr::local_tempfile(fileext = ".tsv")
  readr::write_tsv(tbl, path)

  se <- create_clover(
    clover_example("ecoli/config.yaml"),
    types = "charging",
    reference_table = path
  )
  rd <- SummarizedExperiment::rowData(se)
  expect_equal(rd$organism, tbl$organism[match(rd$ref, tbl$ref)])
  expect_equal(S4Vectors::metadata(se)$reference_table, tbl)
})

test_that("read_mod_annotations is deprecated", {
  path <- clover_example("ecoli/mod_annotations.tsv")
  expect_snapshot(. <- read_mod_annotations(path))
})

test_that("create_clover keeps conditions right when a counts file is missing", {
  tmp <- withr::local_tempdir()
  file.copy(clover_example("ecoli"), tmp, recursive = TRUE)
  config_path <- file.path(tmp, "ecoli", "config.yaml")
  sample_info <- read_pipeline_config(config_path)$samples["sample_id"]
  sample_info$condition <- substr(sample_info$sample_id, 7, 9)
  file.remove(list_pipeline_files(
    read_pipeline_config(config_path),
    types = "charging"
  )$path[[1]])

  expect_warning(
    se <- create_clover(config_path, sample_info = sample_info),
    sample_info$sample_id[[1]],
    fixed = TRUE
  )

  expect_equal(colnames(se), sort(sample_info$sample_id[-1]))
  expect_equal(se$condition, substr(colnames(se), 7, 9))
})

test_that("loading says when the genome of tRNAs is not known", {
  sequences <- c(
    "tRNA-Ala-TGC-1-1" = strrep("ACGT", 18),
    "tRNA-Phe-GAA-1-1" = strrep("GCAT", 18),
    "mito-tRNA-Phe-GAA" = strrep("TTAC", 18)
  )
  config <- local_pipeline_run(sequences)
  expect_snapshot({
    results <- read_pipeline_results(config, types = "charging")
    se <- create_clover(config, types = "charging")
  })
  expect_equal(results$charging$genome, c(NA, NA, "mitochondrial"))

  table <- tibble::tibble(
    ref = names(sequences),
    genome = c("nuclear", "nuclear", "mitochondrial")
  )
  expect_no_message(
    create_clover(config, types = "charging", reference_table = table)
  )
})
