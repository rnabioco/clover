test_that("add_trna_groups() groups at each level and keeps genomes apart", {
  ref <- c(
    "nuc-tRNA-Ala-UGC-2-1",
    "host-tRNA-Ala-TGC-1-3-uncharged",
    "mito-tRNA-Ala-TGC",
    "phage-tRNA-Ala-TGC",
    "spike"
  )
  groups <- \(level) add_trna_groups(data.frame(ref = ref), level)$group
  expect_equal(
    groups("anticodon"),
    c(
      rep("tRNA-Ala-TGC", 2),
      paste0(c("mito", "phage"), "-tRNA-Ala-TGC"),
      ref[5]
    )
  )
  expect_equal(
    groups("isodecoder")[1:3],
    c("tRNA-Ala-TGC-2", "tRNA-Ala-TGC-1", ref[3])
  )
  expect_equal(groups("amino_acid")[c(1, 3)], c("tRNA-Ala", "mito-tRNA-Ala"))
  expect_equal(groups("gene")[2], "tRNA-Ala-TGC-1-3")

  data <- data.frame(ref = "x", name = "tRNA-Gly-GCC-1-1")
  expect_equal(add_trna_groups(data)$group, "tRNA-Gly-GCC")
})

test_that("sum_trna_groups() keeps every read and works downstream", {
  charging <- read_pipeline_results(
    clover_example("ecoli/config.yaml"),
    types = "charging"
  )$charging
  charging$condition <- ifelse(grepl("ctl", charging$sample_id), "ctl", "inf")

  grouped <- sum_trna_groups(charging)
  expect_equal(anyDuplicated(grouped[c("sample_id", "ref")]), 0)
  for (col in c("counts_charged", "counts_uncharged")) {
    expect_equal(sum(grouped[[col]]), sum(charging[[col]]))
  }
  expect_equal(sum(grouped$n_trnas), nrow(charging))
  expect_contains(names(grouped), c("condition", "genome", "anticodon"))

  # Without grouping, results match those for single tRNAs
  diffs <- \(x) {
    d <- compute_charging_diffs(x, numerator = "inf", denominator = "ctl")
    d$ref <- sub("^host-", "", d$ref)
    as.data.frame(d[order(d$ref), ])
  }
  expect_equal(
    diffs(sum_trna_groups(charging, "gene")),
    diffs(charging),
    ignore_attr = TRUE
  )
})

test_that("sum_trna_groups() does not mix organisms", {
  charging <- tibble::tibble(
    sample_id = "s1",
    ref = c("a", "b"),
    name = "tRNA-Ala-AGC-1-1",
    organism = c("one", "two"),
    counts_charged = 1,
    counts_uncharged = 1
  )
  expect_snapshot(sum_trna_groups(charging), error = TRUE)
})

test_that("find_split_groups() finds members that move in opposite directions", {
  changes <- tibble::tibble(
    ref = paste0(
      "tRNA-",
      rep(c("Ala-AGC", "Gly-GCC", "Val-CAC"), each = 2),
      "-",
      1:2,
      "-1"
    ),
    diff = c(0.2, -0.2, 0.2, -0.01, 0.2, -0.2),
    se_diff = c(0.02, 0.02, 0.02, 0.001, 0.02, NA)
  )
  result <- find_split_groups(changes)
  expect_equal(result$group, c("tRNA-Ala-AGC", "tRNA-Gly-GCC", "tRNA-Val-CAC"))
  expect_equal(result$split, c(TRUE, FALSE, FALSE))
  expect_equal(result$n_unclear, c(0, 0, 1))
  expect_equal(result$lowest, c(-0.2, -0.01, -0.2))

  names(changes)[2:3] <- c("log2FoldChange", "lfcSE")
  expect_equal(sum(find_split_groups(changes)$split), 0)
  expect_equal(sum(find_split_groups(changes, min_change = 0.1)$split), 1)
  expect_snapshot(find_split_groups(data.frame(ref = "a")), error = TRUE)
})

test_that("find_similar_trnas() counts changed, missing and extra bases", {
  base <- strrep("ACGTTGCA", 9)
  changed <- sub("^A", "T", base)
  shorter <- substr(base, 3, nchar(base))
  fasta <- paste0("GGGG", c(base, changed, shorter, base), "TTTTT")
  names(fasta) <- c(
    "tRNA-Val-AAC-1-1",
    "tRNA-Val-CAC-1-1",
    "tRNA-Val-TAC-1-1",
    "tRNA-Val-AAC-1-2"
  )
  fasta <- Biostrings::DNAStringSet(fasta)
  table <- suppressWarnings(
    create_reference_table(fasta, bases_before = 4, bases_after = 5)
  )

  near <- find_similar_trnas(fasta, table, max_bases = 1)
  expect_setequal(near$name, names(fasta)[c(1, 2, 4)])
  expect_equal(unique(near$n_bases), 1L)
  expect_contains(find_similar_trnas(fasta, table)$name, names(fasta)[3])

  same <- find_similar_trnas(fasta, table, 0, different_anticodon = FALSE)
  expect_equal(same$name, names(fasta)[c(1, 4)])

  table$bases_before[1] <- NA
  expect_snapshot(near <- find_similar_trnas(fasta, table))
})

genome_example <- function() {
  tibble::tibble(
    sample_id = rep(c("c1", "t1"), each = 4),
    condition = rep(c("control", "treated"), each = 4),
    ref = rep(
      c(
        "tRNA-Ala-TGC-1-1",
        "tRNA-Ala-TGC-2-1",
        "mito-tRNA-Ala-TGC",
        "mito-tRNA-Ala-TGC-uncharged"
      ),
      2
    ),
    genome = rep(rep(c("nuclear", "mitochondrial"), each = 2), 2),
    counts_charged = c(60, 20, 30, 0, 60, 20, 10, 0),
    counts_uncharged = c(40, 80, 70, 100, 40, 80, 90, 100)
  )
}

test_that("summarize_by_genome() gives charging and abundance", {
  charging <- summarize_by_genome(genome_example())
  expect_equal(charging$value, c(0.4, 0.3, 0.4, 0.1))
  expect_equal(charging$label, rep("Ala-TGC", 4))
  expect_equal(charging$n_trnas, c(2, 1, 2, 1))
  expect_equal(charging$condition, rep(c("control", "treated"), each = 2))

  all <- summarize_by_genome(genome_example(), entries = "all")
  expect_equal(all$value, c(0.4, 0.15, 0.4, 0.05))

  abundance <- summarize_by_genome(genome_example(), "abundance")
  expect_equal(abundance$value, rep(50, 4))
  expect_equal(abundance$n_trnas, c(2, 1, 2, 1))
})

test_that("summarize_by_genome() needs the genome", {
  data <- genome_example()
  expect_snapshot(error = TRUE, {
    summarize_by_genome(data["ref"])
    summarize_by_genome(transform(data, genome = NA))
    summarize_by_genome(transform(data, genome = "host"))
  })
})

test_that("plot_by_genome() puts nuclear left and mitochondrial right", {
  for (measure in c("charging", "abundance")) {
    p <- plot_by_genome(summarize_by_genome(genome_example(), measure))
    built <- ggplot2::ggplot_build(p)
    expect_equal(
      as.character(built$layout$layout$genome),
      c("nuclear", "mitochondrial")
    )
    expect_equal(nrow(built$data[[1]]), 4)
  }
  p <- plot_by_genome(summarize_by_genome(genome_example()), NULL)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_snapshot(error = TRUE, {
    plot_by_genome(data.frame(x = 1))
    plot_by_genome(summarize_by_genome(genome_example()), "dose")
  })
})
