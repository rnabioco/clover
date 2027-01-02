ecoli_tables <- function() {
  results <- read_pipeline_results(clover_example("ecoli/config.yaml"))
  sample_id <- unique(results$charging$sample_id)
  list(
    counts = dplyr::transmute(
      results$charging,
      ref,
      sample_id,
      count = counts_charged + counts_uncharged
    ),
    samples = data.frame(
      sample_id = sample_id,
      condition = substr(sample_id, 7, 9)
    ),
    results = results
  )
}

small_counts <- function() {
  data.frame(
    ref = rep(c("tRNA-Ala", "tRNA-Glu"), each = 2),
    sample_id = rep(c("s1", "s2"), times = 2),
    count = c(100, 200, 300, 400)
  )
}

small_samples <- function() {
  data.frame(sample_id = c("s1", "s2"), condition = c("ctl", "inf"))
}

test_that("a counts table gives the same counts as the pipeline's files", {
  tables <- ecoli_tables()
  se <- create_clover_from_tables(tables$counts, tables$samples)
  pipeline <- create_clover(
    clover_example("ecoli/config.yaml"),
    sample_info = tables$samples
  )

  # Only the pipeline's counts carry a record of where they came from
  expect_equal(
    SummarizedExperiment::assay(se, "counts"),
    SummarizedExperiment::assay(pipeline, "counts"),
    ignore_attr = "clover_source"
  )
  expect_equal(
    SummarizedExperiment::colData(se),
    SummarizedExperiment::colData(pipeline)
  )
  expect_equal(SummarizedExperiment::assayNames(se), "counts")
  expect_length(S4Vectors::metadata(se), 0)
})

test_that("optional tables are kept as supplied", {
  tables <- ecoli_tables()
  results <- tables$results

  expect_no_warning(
    se <- create_clover_from_tables(
      tables$counts,
      tables$samples,
      charging = results$charging,
      bcerror = results$bcerror,
      odds_ratios = results$odds_ratios
    )
  )
  meta <- S4Vectors::metadata(se)
  expect_named(meta, c("charging", "bcerror", "odds_ratios"))
  for (type in names(meta)) {
    expect_equal(meta[[type]], results[[type]], ignore_attr = TRUE)
  }

  se <- create_clover_from_tables(
    tables$counts,
    tables$samples,
    bcerror = results$bcerror
  )
  expect_named(S4Vectors::metadata(se), "bcerror")
})

test_that("samples are matched by name and keep the order of sample_info", {
  counts <- small_counts()
  counts$sample_id <- factor(counts$sample_id)
  samples <- small_samples()[2:1, 2:1]
  se <- create_clover_from_tables(counts, samples)

  expect_equal(colnames(se), c("s2", "s1"))
  expect_equal(se$condition, c("inf", "ctl"))
  expect_equal(
    SummarizedExperiment::assay(se, "counts")["tRNA-Ala", ],
    c(s2 = 200L, s1 = 100L)
  )
})

test_that("sample names can end in _charged", {
  counts <- small_counts()
  samples <- small_samples()
  counts$sample_id <- paste0(counts$sample_id, "_charged")
  samples$sample_id <- paste0(samples$sample_id, "_charged")
  se <- create_clover_from_tables(counts, samples)

  expect_equal(se$sample_id, c("s1_charged", "s2_charged"))
  expect_equal(se$condition, c("ctl", "inf"))
})

test_that("a tRNA with no row for a sample gets a count of 0", {
  se <- create_clover_from_tables(small_counts()[-1, ], small_samples())
  expect_equal(
    SummarizedExperiment::assay(se, "counts")["tRNA-Ala", ],
    c(s1 = 0L, s2 = 200L)
  )
})

test_that("messages say which counts are changed or left out", {
  counts <- small_counts()
  counts$count <- c(1, 2, 300.4, 400)
  expect_snapshot(
    se <- create_clover_from_tables(counts, small_samples())
  )
  expect_equal(rownames(se), "tRNA-Glu")
})

test_that("missing columns are named", {
  counts <- small_counts()
  samples <- small_samples()
  expect_snapshot(error = TRUE, {
    create_clover_from_tables(as.matrix(counts), samples)
    create_clover_from_tables(dplyr::rename(counts, tRNA = ref), samples)
    create_clover_from_tables(counts, dplyr::rename(samples, id = sample_id))
    create_clover_from_tables(counts, samples, charging = counts)
    create_clover_from_tables(counts, samples, bcerror = counts)
    create_clover_from_tables(counts, samples, odds_ratios = counts)
  })
})

test_that("a table with one column per sample gets advice on reshaping", {
  wide <- tidyr::pivot_wider(
    small_counts(),
    names_from = "sample_id",
    values_from = "count"
  )
  expect_snapshot(
    create_clover_from_tables(wide, small_samples()),
    error = TRUE
  )
})

test_that("samples that do not match are named", {
  counts <- small_counts()
  samples <- small_samples()
  charging <- data.frame(
    ref = "tRNA-Ala",
    sample_id = "s3",
    counts_charged = 1,
    counts_uncharged = 1
  )
  expect_snapshot(error = TRUE, {
    create_clover_from_tables(counts, samples[1, ])
    create_clover_from_tables(
      counts,
      data.frame(sample_id = c("s1", "S2", "s3"))
    )
    create_clover_from_tables(counts, samples[c(1, 2, 2), ])
    create_clover_from_tables(counts, samples, charging = charging)
  })
})

test_that("counts that cannot be used are errors", {
  counts <- small_counts()
  samples <- small_samples()
  negative <- dplyr::mutate(counts, count = c(1, -1, NA, 1))
  text <- dplyr::mutate(counts, count = as.character(count))
  no_name <- dplyr::mutate(counts, ref = c(NA, ref[-1]))
  expect_snapshot(error = TRUE, {
    create_clover_from_tables(negative, samples)
    create_clover_from_tables(text, samples)
    create_clover_from_tables(no_name, samples)
    create_clover_from_tables(counts[0, ], samples)
    create_clover_from_tables(counts[c(1:4, 2), ], samples)
    create_clover_from_tables(counts, samples, min_count = 1e6)
  })
})

test_that("gaps in an optional table are warnings", {
  charging <- data.frame(
    ref = c("tRNA-Ala", "tRNA-Gly"),
    sample_id = "s1",
    counts_charged = 1,
    counts_uncharged = 1
  )
  expect_snapshot(
    se <- create_clover_from_tables(
      small_counts(),
      small_samples(),
      charging = charging
    )
  )
})

test_that("a reference table says what each tRNA is", {
  counts <- small_counts()
  charging <- dplyr::transmute(
    counts,
    ref,
    sample_id,
    counts_charged = count,
    counts_uncharged = 0
  )
  table <- data.frame(
    ref = c("tRNA-Ala", "tRNA-Glu"),
    name = c("tRNA-Ala", "mito-tRNA-Glu"),
    genome = c("nuclear", "mitochondrial")
  )
  se <- create_clover_from_tables(
    counts,
    small_samples(),
    charging = charging,
    reference_table = table
  )

  info <- SummarizedExperiment::rowData(se)
  expect_equal(info$ref, rownames(se))
  expect_equal(info$name, table$name)
  expect_equal(info$genome, table$genome)
  expect_equal(
    S4Vectors::metadata(se)$charging$genome,
    rep(table$genome, each = 2)
  )

  renamed <- rename_trnas(se, c("tRNA-Ala" = "A"))
  expect_equal(
    SummarizedExperiment::rowData(renamed)$name,
    c("A", "mito-tRNA-Glu")
  )
})
