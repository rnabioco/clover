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
    d$name <- NULL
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

group_heatmap_example <- function() {
  coords <- tibble::tibble(
    trna_id = rep(paste0("tRNA-Ala-AGC-", 1:3, "-1"), c(3, 3, 2)),
    pos = c(1:3, 1:3, 1:2),
    sprinzl_label = c("9", "17", "17a", "9", "17", "17a", "9", "17"),
    residue = c("A", "U", "G", "G", "T", "G", "A", "U")
  )
  data <- tibble::tibble(
    ref = coords$trna_id,
    pos = coords$pos,
    delta = c(0.3, 0.1, 0.2, 0, 0.1, 0.4, 0, -0.2),
    reads = c(10, 10, 10, 30, 10, 0, 0, 10)
  )
  list(data = data, coords = coords)
}

test_that("prep_group_heatmap() averages a group and marks unlike positions", {
  x <- group_heatmap_example()
  result <- prep_group_heatmap(x$data, x$coords)

  expect_equal(as.character(result$sprinzl_label), c("9", "17", "17a"))
  expect_equal(result$delta, c(0.1, 0, 0.3))
  expect_equal(result$bases, c("A:2 G:1", "U:3", "G:2"))
  expect_equal(result$n_lacking, c(0, 0, 1))
  expect_equal(result$mixed, c(TRUE, FALSE, TRUE))
  expect_equal(result$lowest, c(0, -0.2, 0.2))
  expect_equal(result$highest, c(0.3, 0.1, 0.4))
})

test_that("prep_group_heatmap() weights by reads and tells no reads from no position", {
  x <- group_heatmap_example()
  result <- prep_group_heatmap(x$data, x$coords, weight_col = "reads")
  expect_equal(result$delta, c(0.075, 0, 0.2))
  expect_equal(result$n_used, c(2, 3, 1))
  expect_equal(result$n_lacking, c(0, 0, 1))

  x$data$delta[x$data$pos == 3] <- NA
  result <- prep_group_heatmap(x$data, x$coords)
  expect_equal(result$delta[3], NA_real_)
  expect_equal(result$n_used[3], 0)
})

test_that("prep_group_heatmap() at gene level matches prep_mod_heatmap()", {
  bcerror <- readRDS(clover_example("ecoli/bcerror_summary.rds"))
  delta <- compute_bcerror_delta(bcerror$bcerror_summary, delta = wt - tb)
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  one <- prep_mod_heatmap(delta, sprinzl_coords = coords)
  one <- one[!is.na(one$delta), ]
  suppressWarnings(
    grouped <- prep_group_heatmap(delta, coords, level = "gene")
  )
  key <- \(ref, label) paste(dna_to_rna_anticodon(ref), label)
  found <- match(
    key(one$ref, one$sprinzl_label),
    key(grouped$group, grouped$sprinzl_label)
  )
  expect_gt(nrow(one), 500)
  expect_equal(grouped$delta[found], one$delta)
  expect_equal(sum(grouped$mixed), 0)
})

test_that("prep_group_heatmap() keeps genomes apart and draws", {
  read <- \(x) {
    read_sprinzl_coords(
      clover_example(paste0("sprinzl/", x, "_global_coords.tsv.gz"))
    )
  }
  coords <- dplyr::bind_rows(read("hg38"), read("hg38_mito"))
  data <- tibble::tibble(
    ref = coords$trna_id,
    pos = coords$pos,
    delta = 0.1
  )
  data <- data[data$ref != "mito-tRNA-Ser-GCT", ]
  result <- prep_group_heatmap(data, coords)
  expect_equal(anyDuplicated(result[c("group", "sprinzl_label")]), 0)
  expect_contains(result$group, c("tRNA-Ala-TGC", "mito-tRNA-Ala-TGC"))
  expect_equal(range(result$delta), c(0.1, 0.1))
  expect_equal(result$n_used + result$n_lacking, result$n_trnas)

  p <- plot_mod_heatmap(
    result,
    value_col = "delta",
    ref_col = "group",
    cluster = FALSE,
    highlight_col = "mixed"
  )
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[2]]), sum(result$mixed))
})

test_that("prep_group_heatmap() places mitochondrial tRNAs named mt-", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_mito_global_coords.tsv.gz")
  )
  coords <- coords[coords$trna_id != "mito-tRNA-Ser-GCT", ]
  data <- tibble::tibble(ref = coords$trna_id, pos = coords$pos, delta = 0.1)
  renamed <- dplyr::mutate(
    data,
    ref = paste0(sub("^mito-", "mt-", ref), "-1-1")
  )
  result <- suppressMessages(prep_group_heatmap(renamed, coords))
  expected <- suppressMessages(prep_group_heatmap(data, coords))
  expect_equal(
    as.data.frame(result),
    as.data.frame(expected),
    ignore_attr = TRUE
  )
})

test_that("prep_group_heatmap() explains what it cannot use", {
  x <- group_heatmap_example()
  extra <- dplyr::add_row(
    x$data,
    ref = "tRNA-SeC-TCA-1-1",
    pos = 1,
    delta = 0
  )
  expect_snapshot(result <- prep_group_heatmap(extra, x$coords))
  expect_snapshot(error = TRUE, {
    prep_group_heatmap(x$data, x$coords, value_col = "change")
    prep_group_heatmap(x$data, x$coords["trna_id"])
    prep_group_heatmap(rbind(x$data, x$data), x$coords)
    prep_group_heatmap(
      transform(x$data, reads = -1),
      x$coords,
      weight_col = "reads"
    )
  })
})
