ecoli <- function(...) {
  create_clover(clover_example("ecoli/config.yaml"), ...)
}

row_names <- function(se) {
  info <- SummarizedExperiment::rowData(se)
  stats::setNames(info$name, info$ref)
}

test_that("a pattern renames tRNAs in every table of a clover object", {
  se <- ecoli()
  renamed <- rename_trnas(
    se,
    pattern = "^phage-",
    replacement = "phageT4-"
  )

  expect_equal(rownames(renamed), rownames(se))
  expect_equal(
    SummarizedExperiment::assay(renamed),
    SummarizedExperiment::assay(se)
  )
  expect_equal(row_names(renamed), sub("^phage-", "phageT4-", row_names(se)))

  before <- S4Vectors::metadata(se)
  after <- S4Vectors::metadata(renamed)
  tables <- c("reference_table", "charging", "bcerror", "odds_ratios")
  for (type in tables) {
    expected <- before[[type]]
    expected$name <- sub("^phage-", "phageT4-", expected$name)
    expect_equal(after[[type]], expected, info = type)
  }
})

test_that("new names reach a heatmap drawn from a finished clover object", {
  # A reference that spells names in a way clover's tables don't
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  trnas <- c("tRNA-Glu-TTC-1-1", "tRNA-Phe-GAA-1-1")
  sequences <- vapply(
    trnas,
    \(x) {
      rows <- coords[anticodon_to_rna(coords$trna_id) == anticodon_to_rna(x), ]
      chartr("U", "T", paste(rows$residue[order(rows$pos)], collapse = ""))
    },
    ""
  )
  names(sequences) <- c("trnE", "trnF")
  config <- local_pipeline_run(sequences)
  se <- suppressMessages(create_clover(config))
  delta <- function(se) {
    dplyr::mutate(S4Vectors::metadata(se)$bcerror, delta = error_rate)
  }
  expect_error(prep_mod_heatmap(delta(se), sprinzl_coords = coords), "matches")

  renamed <- rename_trnas(se, data.frame(old = names(sequences), new = trnas))
  heatmap <- suppressMessages(
    prep_mod_heatmap(delta(renamed), sprinzl_coords = coords)
  )
  expect_setequal(heatmap$ref, c("trnE", "trnF"))
  expect_setequal(heatmap$trna_label, c("Glu-TTC", "Phe-GAA"))

  plot <- plot_mod_heatmap(heatmap, value_col = "delta")
  expect_setequal(levels(plot$data$ref), trnas)
})

test_that("old names can be aligned names or current names", {
  data <- tibble::tibble(ref = c("mt-tRNA-Phe-GAA-1-1", "tRNA-Ala-TGC-1-1"))
  new <- c("mito-tRNA-Phe-GAA", "tRNA-Ala-TGC-1-1")

  once <- rename_trnas(data, c("mt-tRNA-Phe-GAA-1-1" = new[1]))
  expect_equal(once, tibble::tibble(ref = data$ref, name = new))
  twice <- rename_trnas(once, c("mito-tRNA-Phe-GAA" = "mtF"))
  expect_equal(twice$name, c("mtF", new[2]))

  # "^mt-" is only in the aligned name
  pattern <- rename_trnas(data, pattern = "^mt-", replacement = "M-")
  expect_equal(pattern$name, c("M-tRNA-Phe-GAA-1-1", new[2]))
  # A second pattern builds on the first
  again <- rename_trnas(pattern, pattern = "-1-1$", replacement = "")
  expect_equal(again$name, c("M-tRNA-Phe-GAA", "tRNA-Ala-TGC"))
})

test_that("an entry and its -uncharged copy are renamed together", {
  data <- tibble::tibble(
    ref = c("host-tRNA-Glu-TTC-1-1", "host-tRNA-Glu-TTC-1-1-uncharged")
  )
  renamed <- rename_trnas(data, c("host-tRNA-Glu-TTC-1-1" = "E1"))
  expect_equal(renamed$name, c("E1", "E1"))
  expect_equal(shown_names(renamed), c("E1", "E1-uncharged"))
  pattern <- rename_trnas(data, pattern = "^host-", replacement = "K12-")
  expect_equal(pattern$name, rep("K12-tRNA-Glu-TTC-1-1", 2))
})

test_that("rename_trnas() keeps the record of where data came from", {
  charging <- S4Vectors::metadata(ecoli(types = "charging"))$charging
  renamed <- rename_trnas(charging, c("host-tRNA-Glu-TTC-1-1" = "E1"))
  expect_equal(get_source(renamed), get_source(charging))
})

test_that("rename_trnas() stops or warns when names don't fit", {
  data <- tibble::tibble(ref = c("tRNA-Ala-TGC-1-1", "tRNA-Glu-TTC-1-1"))
  expect_snapshot(error = TRUE, {
    rename_trnas(data, c("tRNA-Ala-TGC-1-1" = "A", "tRNA-Glu-TTC-1-1" = "A"))
    rename_trnas(data, c("tRNA-Ala-TGC-1-1" = "tRNA-Glu-TTC-1-1"))
    rename_trnas(data, c(x = "y"))
    rename_trnas(data, pattern = "^mt-", replacement = "mito-")
    rename_trnas(data, c("A", "B"))
    rename_trnas(data, data.frame(old = c("x", "x"), new = c("y", "z")))
    rename_trnas(data)
    rename_trnas(data, pattern = "^tRNA-")
    rename_trnas("tRNA-Ala-TGC-1-1", c(x = "y"))
  })
  expect_snapshot(
    . <- rename_trnas(data, c("tRNA-Ala-TGC-1-1" = "A", x = "y"))
  )
})

test_that("a reference table can't give different tRNAs one name", {
  table <- create_reference_table(
    clover_example("ecoli/validated.fa.gz"),
    organism = c(host = "Escherichia coli", phage = "T4 phage")
  )
  # Each tRNA is listed twice, as X and X-uncharged, which is fine
  expect_no_error(check_shared_names(table))

  table$name[table$genome == "phage"] <- "tRNA-Gln-TTG-1-1"
  expect_snapshot(ecoli(reference_table = table), error = TRUE)
  data <- tibble::tibble(ref = "phage-tRNA-Gln-TTG")
  expect_error(add_reference_info(data, table), "different names")
})

test_that("summaries keep new names, and plots show them", {
  charging <- S4Vectors::metadata(ecoli(types = "charging"))$charging
  charging$condition <- substr(charging$sample_id, 7, 9)
  charging$charging_ratio <- charging$counts_charged /
    (charging$counts_charged + charging$counts_uncharged)
  new <- c("host-tRNA-Glu-TTC-1-1" = "E1")
  renamed <- rename_trnas(charging, new)

  diffs <- compute_charging_diffs(
    renamed,
    numerator = "inf",
    denominator = "ctl"
  )
  old <- compute_charging_diffs(
    charging,
    numerator = "inf",
    denominator = "ctl"
  )
  expect_equal(
    diffs[names(diffs) != "name"],
    old[names(old) != "name"],
    ignore_attr = TRUE
  )
  expect_equal(diffs$name[diffs$ref == names(new)], "E1")

  labels <- function(plot) as.character(plot$data$.plot_label)
  expect_in("E1", labels(plot_charging_diffs(diffs)))
  expect_in("E1", labels(plot_charging_ratios(renamed)))
  expect_in("E1", labels(plot_charging_ratios(renamed, shorten = FALSE)))

  deseq <- tibble::tibble(
    ref = as.character(diffs$ref),
    log2FoldChange = 1,
    padj = 0.01,
    significant = TRUE
  )
  expect_in("E1", labels(plot_abundance_charging(deseq, diffs)))
  volcano <- plot_volcano(rename_trnas(deseq, new))
  expect_in("E1", volcano$data$ref)
})

test_that("labels stay the same when nothing is renamed", {
  charging <- S4Vectors::metadata(ecoli(types = "charging"))$charging
  expect_equal(shown_names(charging), charging$ref)
  bare <- charging[names(charging) != "name"]
  expect_equal(shown_names(bare), charging$ref)
})

test_that("plots never use a name that different tRNAs share", {
  data <- tibble::tibble(ref = c("a", "b", "c"), name = c("x", "x", "y"))
  expect_equal(shown_names(data), c("a", "b", "y"))
  # A `name` that isn't the tRNA's
  other <- tibble::tibble(ref = c("a", "a"), name = c("s1", "s2"))
  expect_equal(shown_names(other), c("a", "a"))
})

test_that("plot_bcerror_profile() finds tRNAs by new or aligned name", {
  data <- tibble::tibble(
    ref = rep(c("trnE", "trnF"), each = 3),
    name = rep(c("Glu", "Phe"), each = 3),
    pos = rep(1:3, 2),
    condition = "ctl",
    mean_error = 0.1
  )
  mods <- tibble::tibble(ref = "trnE", pos = 2)
  by_new <- plot_bcerror_profile(data, refs = "Glu", mods = mods)
  by_old <- plot_bcerror_profile(data, refs = "trnE", mods = mods)
  expect_equal(by_new$data, by_old$data)
  expect_equal(unique(by_new$data$.trna), "Glu")
  expect_equal(by_new$layers[[3]]$data$.trna, "Glu")
})

test_that("a cloverleaf drawing matches modifications by new name", {
  mods <- tibble::tibble(ref = "trnE", pos = 34, mod1 = "U")
  mods <- rename_trnas(mods, c(trnE = "tRNA-Phe-GAA-1-1"))
  expect_message(
    plot_tRNA_structure(
      "tRNA-Glu-TTC",
      "Escherichia coli",
      modifications = mods
    ),
    "Skipped 1 modification"
  )
})
