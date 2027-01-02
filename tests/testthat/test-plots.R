test_that("prep_mod_heatmap joins sprinzl coords and orders labels", {
  data <- tibble::tibble(
    ref = rep("host-tRNA-Glu-TTC-1-1", 3),
    pos = c(1L, 2L, 3L),
    delta = c(0.1, -0.05, 0.2)
  )
  sprinzl <- tibble::tibble(
    trna_id = rep("tRNA-Glu-UUC-1-1", 3),
    pos = c(1L, 2L, 3L),
    sprinzl_label = c("1", "2", "3"),
    global_index = c(1L, 2L, 3L)
  )

  result <- prep_mod_heatmap(data, sprinzl_coords = sprinzl)

  expect_s3_class(result, "tbl_df")
  expect_true("sprinzl_label" %in% names(result))
  expect_true(is.factor(result$sprinzl_label))
  expect_true("trna_label" %in% names(result))
  expect_equal(result$trna_label[1], "Glu-TTC")
  # ref should have prefix stripped

  expect_equal(result$ref[1], "tRNA-Glu-TTC-1-1")
})

test_that("prep_mod_heatmap matches tables with T or U anticodons", {
  data <- tibble::tibble(ref = "tRNA-Glu-TTC-1-1", pos = 1L, delta = 0.1)
  sprinzl <- function(id) {
    tibble::tibble(
      trna_id = id,
      pos = 1L,
      sprinzl_label = "1",
      global_index = 1L
    )
  }

  with_t <- prep_mod_heatmap(data, sprinzl_coords = sprinzl("tRNA-Glu-TTC-1-1"))
  with_u <- prep_mod_heatmap(data, sprinzl_coords = sprinzl("tRNA-Glu-UUC-1-1"))
  expect_equal(nrow(with_t), 1)
  expect_equal(with_t, with_u)
})

test_that("prep_mod_heatmap matches old yeast names that start with nuc-", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  )
  data <- tibble::tibble(ref = coords$trna_id, pos = coords$pos, delta = 0.1)
  old <- dplyr::mutate(data, ref = paste0("nuc-", dna_to_rna_anticodon(ref)))

  new_names <- prep_mod_heatmap(data, sprinzl_coords = coords)
  old_names <- prep_mod_heatmap(old, sprinzl_coords = coords)
  expect_equal(nrow(old_names), nrow(new_names))
  expect_setequal(old_names$ref, old$ref)

  # Tables with the old names still work, with either spelling in the data
  old_coords <- dplyr::mutate(coords, trna_id = paste0("nuc-", trna_id))
  for (x in list(data, old)) {
    result <- prep_mod_heatmap(x, sprinzl_coords = old_coords)
    expect_equal(nrow(result), nrow(new_names))
  }

  # A mitochondrial name never matches a nuclear tRNA
  mito <- dplyr::mutate(data, ref = paste0("mito-", ref))
  both <- suppressWarnings(
    prep_mod_heatmap(rbind(mito, old), sprinzl_coords = coords)
  )
  expect_equal(both$ref, old_names$ref)
})

mito_example <- function(table, rename) {
  coords <- read_sprinzl_coords(
    clover_example(paste0("sprinzl/", table, "_global_coords.tsv.gz"))
  )
  short <- sub("^mito-tRNA-", "", chartr("U", "T", coords$trna_id))
  list(
    coords = coords,
    data = tibble::tibble(ref = rename(short), pos = coords$pos, delta = 0.1)
  )
}

test_that("prep_mod_heatmap places mitochondrial tRNAs named mt-", {
  tables <- c("hg38_mito", "dm6_mito_draft", "sacCer_mito_draft", "sacCer_mito")
  spellings <- list(
    \(x) paste0("mt-tRNA-", x, "-1-1"),
    \(x) paste0("mt-", x),
    \(x) paste0("mito-tRNA-", x, "-1-1"),
    \(x) paste0("mito-tRNA-", x)
  )
  for (table in tables) {
    for (rename in spellings) {
      x <- mito_example(table, rename)
      result <- suppressMessages(suppressWarnings(
        prep_mod_heatmap(x$data, sprinzl_coords = x$coords)
      ))
      # Ser-GCT without a D arm has no positions to place it at
      numbered <- !is.na(x$coords$sprinzl_label) & x$coords$sprinzl_label != ""
      expect_setequal(result$ref, x$data$ref[numbered])
    }
  }
})

test_that("prep_mod_heatmap never matches mitochondrial and nuclear tRNAs", {
  nuclear <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  nuclear_data <- tibble::tibble(
    ref = nuclear$trna_id,
    pos = nuclear$pos,
    delta = 0.1
  )
  mito <- mito_example("hg38_mito", \(x) paste0("mt-tRNA-", x, "-1-1"))

  # Each set against the other's table
  expect_error(prep_mod_heatmap(mito$data, sprinzl_coords = nuclear))
  expect_error(prep_mod_heatmap(nuclear_data, sprinzl_coords = mito$coords))

  # Both together
  result <- suppressMessages(suppressWarnings(prep_mod_heatmap(
    rbind(nuclear_data, mito$data),
    sprinzl_coords = rbind(nuclear, mito$coords)
  )))
  expect_equal(
    startsWith(result$ref, "mt-"),
    startsWith(result$trna_id, "mito-")
  )
  expect_equal(dplyr::n_distinct(result$ref[startsWith(result$ref, "mt-")]), 21)
})

test_that("prep_mod_heatmap orders bundled E. coli positions 5' to 3'", {
  bcerror <- readRDS(clover_example("ecoli/bcerror_summary.rds"))
  delta <- compute_bcerror_delta(bcerror$bcerror_summary, delta = wt - tb)
  sprinzl <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  result <- prep_mod_heatmap(delta, sprinzl_coords = sprinzl) |>
    dplyr::arrange(.data$ref, .data$pos)

  levels <- levels(result$sprinzl_label)
  expect_equal(
    levels[match("20", levels) + 0:4],
    c("20", "20a", "20b", "21", "22")
  )
  rank <- split(as.integer(result$sprinzl_label), result$ref)
  expect_equal(names(which(vapply(rank, is.unsorted, logical(1)))), character())
})

test_that("prep_mod_heatmap annotates modifications", {
  data <- tibble::tibble(
    ref = rep("host-tRNA-Glu-TTC-1-1", 2),
    pos = c(1L, 2L),
    delta = c(0.1, -0.05)
  )
  sprinzl <- tibble::tibble(
    trna_id = rep("tRNA-Glu-UUC-1-1", 2),
    pos = c(1L, 2L),
    sprinzl_label = c("1", "2"),
    global_index = c(1L, 2L)
  )
  mods <- tibble::tibble(
    ref = "host-tRNA-Glu-TTC-1-1",
    pos = 1L
  )

  result <- prep_mod_heatmap(data, sprinzl_coords = sprinzl, mods = mods)

  expect_true("has_mod" %in% names(result))
  expect_equal(result$has_mod, c(TRUE, FALSE))
})

test_that("prep_mod_heatmap filters positions without sprinzl labels", {
  data <- tibble::tibble(
    ref = rep("host-tRNA-Glu-TTC-1-1", 3),
    pos = c(1L, 2L, 99L),
    delta = c(0.1, -0.05, 0.3)
  )
  sprinzl <- tibble::tibble(
    trna_id = rep("tRNA-Glu-UUC-1-1", 2),
    pos = c(1L, 2L),
    sprinzl_label = c("1", "2"),
    global_index = c(1L, 2L)
  )

  result <- prep_mod_heatmap(data, sprinzl_coords = sprinzl)
  expect_equal(nrow(result), 2)
})

test_that("prep_mod_heatmap works without label shortening", {
  data <- tibble::tibble(
    ref = rep("host-tRNA-Glu-TTC-1-1", 2),
    pos = c(1L, 2L),
    delta = c(0.1, -0.05)
  )
  sprinzl <- tibble::tibble(
    trna_id = rep("tRNA-Glu-UUC-1-1", 2),
    pos = c(1L, 2L),
    sprinzl_label = c("1", "2"),
    global_index = c(1L, 2L)
  )

  result <- prep_mod_heatmap(
    data,
    sprinzl_coords = sprinzl,
    shorten_labels = FALSE
  )
  expect_false("trna_label" %in% names(result))
})

test_that("plot_mod_heatmap returns a ggplot object", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:10)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)

  p <- plot_mod_heatmap(df)
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap works with custom column names", {
  df <- tidyr::expand_grid(
    family = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$delta <- rnorm(nrow(df), sd = 0.1)

  p <- plot_mod_heatmap(df, value_col = "delta", ref_col = "family")
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap works without clustering", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)

  p <- plot_mod_heatmap(df, cluster = FALSE)
  expect_s3_class(p, "ggplot")
})

test_that("plot_volcano returns a ggplot object", {
  res <- tibble::tibble(
    ref = paste0("tRNA-", 1:10),
    log2FoldChange = rnorm(10),
    pvalue = c(rep(0.001, 3), rep(0.5, 7)),
    padj = c(rep(0.01, 3), rep(0.8, 7)),
    significant = c(rep(TRUE, 3), rep(FALSE, 7))
  )
  p <- plot_volcano(res)
  expect_s3_class(p, "ggplot")
})

test_that("plot_volcano labels the adjusted p-values it plots", {
  res <- tibble::tibble(
    ref = c("tRNA-1", "tRNA-2"),
    log2FoldChange = c(1, -1),
    pvalue = c(0.001, 0.01),
    padj = c(0.01, 0.1),
    significant = c(TRUE, FALSE)
  )
  p <- plot_volcano(res)
  expect_equal(ggplot2::layer_data(p, 1)$y, -log10(res$padj))
  expect_match(p$labels$y, "adjusted p-value", fixed = TRUE)
})

test_that("plot_volcano works with custom lab_col", {
  res <- tibble::tibble(
    gene = paste0("gene-", 1:5),
    log2FoldChange = rnorm(5),
    pvalue = c(0.001, 0.5, 0.5, 0.5, 0.5),
    padj = c(0.01, 0.8, 0.8, 0.8, 0.8),
    significant = c(TRUE, FALSE, FALSE, FALSE, FALSE)
  )
  p <- plot_volcano(res, lab_col = "gene")
  expect_s3_class(p, "ggplot")
})

test_that("plot_volcano works with no significant points", {
  res <- tibble::tibble(
    ref = paste0("tRNA-", 1:5),
    log2FoldChange = rnorm(5),
    pvalue = rep(0.5, 5),
    padj = rep(0.8, 5),
    significant = rep(FALSE, 5)
  )
  p <- plot_volcano(res)
  expect_s3_class(p, "ggplot")
})

test_that("plot_abundance_charging returns a ggplot object", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:6),
    log2FoldChange = c(1, -1, 0.5, -0.5, 2, -2),
    padj = c(0.01, 0.02, 0.5, 0.6, 0.001, 0.003)
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("tRNA-", 1:6),
    diff = c(0.1, -0.1, 0.05, -0.05, -0.2, 0.15),
    se_diff = rep(0.03, 6)
  )
  p <- plot_abundance_charging(deseq_res, charging_diffs)
  expect_s3_class(p, "ggplot")
})

test_that("plot_abundance_charging handles no significant points", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:5),
    log2FoldChange = rnorm(5),
    padj = rep(0.8, 5)
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("tRNA-", 1:5),
    diff = rnorm(5, sd = 0.1),
    se_diff = rep(0.03, 5)
  )
  p <- plot_abundance_charging(deseq_res, charging_diffs)
  expect_s3_class(p, "ggplot")
})

test_that("plot_abundance_charging respects custom padj_cutoff", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:5),
    log2FoldChange = c(1, -1, 0.5, -0.5, 2),
    padj = c(0.005, 0.02, 0.05, 0.1, 0.001)
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("tRNA-", 1:5),
    diff = c(0.1, -0.1, 0.05, -0.05, -0.2),
    se_diff = rep(0.03, 5)
  )
  p_strict <- plot_abundance_charging(
    deseq_res,
    charging_diffs,
    padj_cutoff = 0.01
  )
  sig_strict <- sum(p_strict$data$significant)
  p_loose <- plot_abundance_charging(
    deseq_res,
    charging_diffs,
    padj_cutoff = 0.1
  )
  sig_loose <- sum(p_loose$data$significant)
  expect_gt(sig_loose, sig_strict)
})

test_that("plot_abundance_charging shows which of the two changed", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:4),
    log2FoldChange = c(2, 0.1, -2, 0.2),
    lfcSE = 0.3,
    padj = c(0.001, 0.8, 0.002, NA)
  )
  charging_diffs <- tibble::tibble(
    ref = factor(paste0("tRNA-", 4:1)),
    diff = c(0.02, -0.3, -0.4, 0.01),
    padj = c(0.9, 0.01, 0.001, 0.7)
  )
  p <- plot_abundance_charging(deseq_res, charging_diffs)
  expect_equal(p$data$change, c("abundance", "charging", "both", "neither"))
  expect_equal(p$data$padj, deseq_res$padj)
  expect_no_match(p$labels$caption, "not tested")

  built <- ggplot2::ggplot_build(p)
  points <- built$data[[4]]
  expect_equal(length(unique(points$colour)), 4)
  expect_equal(length(unique(points$shape)), 4)
  expect_setequal(built$data[[5]]$label, c("1", "2", "3"))
})

test_that("plot_abundance_charging says when charging was not tested", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:2),
    log2FoldChange = c(2, 0.1),
    padj = c(0.001, 0.8)
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("tRNA-", 1:2),
    diff = c(0.02, -0.4),
    se_diff = 0.03
  )
  p <- plot_abundance_charging(deseq_res, charging_diffs)
  expect_equal(p$data$change, c("abundance", "neither"))
  expect_match(p$labels$caption, "^Charging changes were not tested.\nData: ")
})

test_that("plot_abundance_charging error bars have no end caps", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:2),
    log2FoldChange = c(2, -2),
    lfcSE = 0.3,
    padj = 0.001
  )
  charging_diffs <- tibble::tibble(ref = deseq_res$ref, diff = c(0.2, -0.4))
  bars <- ggplot2::layer_data(
    plot_abundance_charging(deseq_res, charging_diffs),
    3
  )
  expect_equal(bars$ymin, bars$ymax)
})

test_that("plot_charging_diffs returns a ggplot object", {
  df <- tibble::tibble(
    ref = forcats::fct_inorder(paste0("tRNA-", 1:5)),
    diff = c(-0.1, -0.05, 0.02, 0.08, 0.15),
    se_diff = rep(0.03, 5)
  )
  p <- plot_charging_diffs(df)
  expect_s3_class(p, "ggplot")
})

test_that("plot_charging_diffs respects point_size", {
  df <- tibble::tibble(
    ref = forcats::fct_inorder(paste0("tRNA-", 1:3)),
    diff = c(-0.1, 0.0, 0.1),
    se_diff = rep(0.02, 3)
  )
  p <- plot_charging_diffs(df, point_size = 4)
  expect_s3_class(p, "ggplot")
})

test_that("plot_charging_diffs shortens labels by default", {
  df <- tibble::tibble(
    ref = paste0("host-tRNA-", c("Ala-AGC-1-1", "Gly-GCC-2-1")),
    diff = c(-0.1, 0.1),
    se_diff = rep(0.03, 2)
  )
  p <- plot_charging_diffs(df)
  expect_s3_class(p, "ggplot")
  # Labels should be shortened
  expect_true(all(grepl("^[A-Z][a-z]+-[A-Z]+$", p$data$.plot_label)))
})

test_that("plot_charging_diffs supports source_col faceting", {
  df <- tibble::tibble(
    ref = paste0("tRNA-", 1:4),
    diff = c(-0.1, 0.05, 0.1, -0.05),
    se_diff = rep(0.03, 4),
    source = c("Host", "Host", "Phage", "Phage")
  )
  p <- plot_charging_diffs(df, source_col = "source")
  expect_s3_class(p, "ggplot")
  expect_true("FacetWrap" %in% class(p$facet))
})

test_that("plot_charging_ratios returns a ggplot object", {
  df <- tibble::tibble(
    ref = rep(paste0("tRNA-Ala-AGC-", 1:3, "-1"), each = 6),
    condition = rep(c("ctl", "inf"), each = 3, times = 3),
    charging_ratio = runif(18, 0.3, 0.9)
  )
  p <- plot_charging_ratios(df)
  expect_s3_class(p, "ggplot")
})

test_that("plot_charging_ratios shortens labels", {
  df <- tibble::tibble(
    ref = rep("host-tRNA-Ala-AGC-1-1", 6),
    condition = rep(c("ctl", "inf"), 3),
    charging_ratio = runif(6, 0.3, 0.9)
  )
  p <- plot_charging_ratios(df)
  expect_s3_class(p, "ggplot")
  expect_equal(unique(p$data$.plot_label), "Ala-AGC")
})

test_that("plot_abundance_charging supports shorten and error_bars", {
  deseq_res <- tibble::tibble(
    ref = paste0("host-tRNA-", c("Ala-AGC-1-1", "Gly-GCC-2-1")),
    log2FoldChange = c(1, -1),
    lfcSE = c(0.3, 0.4),
    padj = c(0.01, 0.02)
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("host-tRNA-", c("Ala-AGC-1-1", "Gly-GCC-2-1")),
    diff = c(0.1, -0.1),
    se_diff = rep(0.03, 2)
  )
  p <- plot_abundance_charging(
    deseq_res,
    charging_diffs,
    shorten = TRUE,
    error_bars = TRUE
  )
  expect_s3_class(p, "ggplot")
  expect_true(all(grepl("^[A-Z][a-z]+-[A-Z]+$", p$data$.plot_label)))
  # Should have error bar layer
  layer_types <- vapply(
    p$layers,
    function(l) class(l$geom)[1],
    character(1)
  )
  expect_true("GeomErrorbar" %in% layer_types)
})

test_that("plot_abundance_charging supports source_col faceting", {
  deseq_res <- tibble::tibble(
    ref = paste0("tRNA-", 1:4),
    log2FoldChange = c(1, -1, 0.5, -0.5),
    padj = c(0.01, 0.02, 0.5, 0.6),
    source = c("Host", "Host", "Phage", "Phage")
  )
  charging_diffs <- tibble::tibble(
    ref = paste0("tRNA-", 1:4),
    diff = c(0.1, -0.1, 0.05, -0.05),
    se_diff = rep(0.03, 4)
  )
  p <- plot_abundance_charging(
    deseq_res,
    charging_diffs,
    source_col = "source"
  )
  expect_s3_class(p, "ggplot")
  expect_true("FacetWrap" %in% class(p$facet))
})

test_that("plot_bcerror_profile returns a ggplot object", {
  df <- tidyr::expand_grid(
    ref = c("tRNA-Ala", "tRNA-Gly"),
    pos = 1:20,
    condition = c("ctl", "inf")
  )
  df$mean_error <- runif(nrow(df), 0, 0.3)
  p <- plot_bcerror_profile(df)
  expect_s3_class(p, "ggplot")
})

test_that("plot_bcerror_profile colors conditions not named ctl and inf", {
  df <- tidyr::expand_grid(
    ref = "tRNA-Ala",
    pos = 1:3,
    condition = c("wt", "tb")
  )
  df$mean_error <- 0.1

  drawn <- ggplot2::layer_data(plot_bcerror_profile(df), 1)$colour
  expect_setequal(drawn, c("#0072B2", "#D55E00"))
})

test_that("fill_condition_colors keeps named colors and fills the rest", {
  defaults <- c(ctl = "#0072B2", inf = "#D55E00")
  expect_equal(fill_condition_colors(defaults, c("ctl", "inf")), defaults)
  expect_equal(
    fill_condition_colors(defaults, c("ctl", "mut"))[["mut"]],
    "#D55E00"
  )
  expect_equal(fill_condition_colors(c("red", "blue"), "wt"), c("red", "blue"))
  many <- fill_condition_colors(defaults, paste0("c", 1:12))
  expect_equal(anyDuplicated(many[paste0("c", 1:12)]), 0L)
})

test_that("plot_bcerror_profile filters by refs", {
  df <- tidyr::expand_grid(
    ref = c("tRNA-Ala", "tRNA-Gly", "tRNA-Ser"),
    pos = 1:10,
    condition = c("ctl", "inf")
  )
  df$mean_error <- runif(nrow(df), 0, 0.3)
  p <- plot_bcerror_profile(df, refs = c("tRNA-Ala", "tRNA-Gly"))
  expect_s3_class(p, "ggplot")
  expect_equal(length(unique(p$data$ref)), 2)
})

test_that("plot_bcerror_profile overlays modification positions", {
  df <- tidyr::expand_grid(
    ref = "tRNA-Ala",
    pos = 1:20,
    condition = c("ctl", "inf")
  )
  df$mean_error <- runif(nrow(df), 0, 0.3)
  mods <- tibble::tibble(ref = "tRNA-Ala", pos = c(5, 10, 15))
  p <- plot_bcerror_profile(df, mods = mods)
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap works with a single row", {
  df <- data.frame(
    ref = rep("tRNA-Ala", 5),
    sprinzl_label = as.character(1:5),
    value = rnorm(5, sd = 0.1)
  )

  p <- plot_mod_heatmap(df, cluster = TRUE)
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap adds text labels", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- c(0.2, 0.01, -0.15, 0.03, -0.3, 0.1, -0.02, 0.25, -0.04, 0.18)
  df$nuc <- rep(c("A", "U", "G", "C", "A"), 2)

  p <- plot_mod_heatmap(df, label_col = "nuc", label_min = 0.05)
  expect_s3_class(p, "ggplot")
  # geom_text layer should be present (tile + text = at least 2 layers)
  layer_types <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomText" %in% layer_types)
})

test_that("plot_mod_heatmap adds highlight dots", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)
  df$is_mod <- c(
    TRUE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    TRUE,
    FALSE,
    FALSE,
    FALSE
  )

  p <- plot_mod_heatmap(df, highlight_col = "is_mod")
  expect_s3_class(p, "ggplot")
  layer_types <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomPoint" %in% layer_types)
})

test_that("plot_mod_heatmap does group-aware clustering", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser", "Leu")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)
  df$compartment <- rep(c("nuclear", "nuclear", "mito", "mito"), each = 5)

  p <- plot_mod_heatmap(df, group_col = "compartment")
  expect_s3_class(p, "ggplot")
  # Should have a divider line (geom_hline)
  layer_types <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomHline" %in% layer_types)
})

test_that("plot_mod_heatmap adds caption", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)

  p <- plot_mod_heatmap(df, caption = "Test caption")
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$caption, "^Test caption\nData: value")
})

test_that("compute_text_color returns correct colors", {
  values <- c(0.01, -0.01, 0.2, -0.2, NA)
  colors <- compute_text_color(values, c(-0.25, 0.25))
  expect_equal(colors, c("black", "black", "white", "white", "black"))
})

test_that("cluster_refs with threshold filters noisy positions", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:5)
  )
  # Most values are tiny noise, one position has large signal
  df$value <- 0.001
  df$value[df$sprinzl_label == "3"] <- c(0.2, -0.1, 0.15)
  df$sprinzl_label <- order_sprinzl_positions(df$sprinzl_label)

  result <- cluster_refs(df, "ref", "value", threshold = 0.01)
  expect_length(result, 3)
  expect_setequal(result, paste0("tRNA-", c("Ala", "Gly", "Ser")))
})

test_that("cluster_refs threshold falls back when nothing passes", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.001)
  df$sprinzl_label <- order_sprinzl_positions(df$sprinzl_label)

  result <- cluster_refs(df, "ref", "value", threshold = 1.0)
  expect_length(result, 3)
  expect_setequal(result, paste0("tRNA-", c("Ala", "Gly", "Ser")))
})

test_that("plot_mod_heatmap respects cluster_threshold", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:10)
  )
  df$value <- 0.001
  df$value[df$sprinzl_label == "5"] <- c(0.2, -0.15, 0.1)

  p <- plot_mod_heatmap(df, cluster_threshold = 0.01)
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap cluster_threshold falls back with extreme threshold", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.001)

  p <- plot_mod_heatmap(df, cluster_threshold = 1.0)
  expect_s3_class(p, "ggplot")
})

test_that("plot_mod_heatmap accepts fill_name and fill_breaks", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)

  p <- plot_mod_heatmap(
    df,
    fill_name = "Delta BCError",
    fill_breaks = c(-0.2, -0.1, 0, 0.1, 0.2)
  )
  expect_s3_class(p, "ggplot")
})

test_that("cluster_refs returns ordered refs", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)
  df$sprinzl_label <- order_sprinzl_positions(df$sprinzl_label)

  result <- cluster_refs(df, "ref", "value")
  expect_length(result, 3)
  expect_setequal(result, paste0("tRNA-", c("Ala", "Gly", "Ser")))
})

test_that("cluster_refs_by_group clusters within groups", {
  df <- tidyr::expand_grid(
    ref = paste0("tRNA-", c("Ala", "Gly", "Ser", "Leu")),
    sprinzl_label = as.character(1:5)
  )
  df$value <- rnorm(nrow(df), sd = 0.1)
  df$group <- rep(c("A", "A", "B", "B"), each = 5)
  df$sprinzl_label <- order_sprinzl_positions(df$sprinzl_label)

  result <- cluster_refs_by_group(df, "ref", "value", "group")
  expect_named(result, c("ref_order", "group_sizes"))
  expect_length(result$ref_order, 4)
  expect_length(result$group_sizes, 2)
  # First group's refs come first
  expect_true(result$group_sizes[1] == 2)
  expect_true(result$group_sizes[2] == 4)
})

test_that("plot_mod_landscape returns a patchwork object", {
  df <- data.frame(
    pos = rep(1:20, 2),
    condition = rep(c("ctl", "mut"), each = 20),
    error_rate = runif(40, 0, 0.3),
    signal = rnorm(40, sd = 0.1)
  )
  p <- plot_mod_landscape(df, metrics = c("error_rate", "signal"))
  expect_s3_class(p, "patchwork")
})

test_that("plot_mod_landscape tells panels of the same quantity apart", {
  df <- data.frame(pos = 1:3, WT = 1:3, KO = 3:1, signal = 1:3) |>
    set_data_source("base-calling error")
  p <- plot_mod_landscape(df, metrics = c("WT", "KO"))
  expect_equal(p[[1]]$labels$y, "WT\nBase-calling error")
  expect_equal(p[[2]]$labels$y, "KO\nBase-calling error")
  expect_equal(
    plot_mod_landscape(df, metrics = "WT")[[1]]$labels$y,
    "Base-calling error"
  )
})

test_that("plot_mod_landscape works with a single metric", {
  df <- data.frame(
    pos = 1:20,
    error_rate = runif(20, 0, 0.3)
  )
  p <- plot_mod_landscape(df, metrics = "error_rate")
  expect_s3_class(p, "patchwork")
})

test_that("plot_mod_landscape adds region shading", {
  df <- data.frame(
    pos = 1:20,
    metric = runif(20),
    region = rep(
      c("D-stem", "D-loop", "anticodon-stem", "anticodon-loop"),
      each = 5
    )
  )
  p <- plot_mod_landscape(df, metrics = "metric", region_col = "region")
  expect_s3_class(p, "patchwork")
})

test_that("plot_mod_landscape adds Sprinzl axis", {
  df <- data.frame(
    pos = 1:10,
    metric = runif(10),
    sprinzl = as.character(c(1:7, "20a", "20b", 21))
  )
  p <- plot_mod_landscape(
    df,
    metrics = "metric",
    sprinzl_col = "sprinzl"
  )
  expect_s3_class(p, "patchwork")
})

test_that("plot_mod_landscape respects custom heights and title", {
  df <- data.frame(
    pos = 1:20,
    m1 = runif(20),
    m2 = rnorm(20)
  )
  p <- plot_mod_landscape(
    df,
    metrics = c("m1", "m2"),
    heights = c(2, 1),
    title = "Test title"
  )
  expect_s3_class(p, "patchwork")
})

test_that("plot_pcoa_rewiring returns a ggplot object", {
  mat <- matrix(
    c(1.5, -0.8, 0.3, 2.1, 0.5, -1.2),
    nrow = 3,
    dimnames = list(
      c("tRNA-Ala", "tRNA-Gly", "tRNA-Ser"),
      c("20_vs_34", "34_vs_58")
    )
  )
  scores <- calculate_rewiring_scores(mat)
  pcoa <- perform_pcoa(mat)
  p <- plot_pcoa_rewiring(pcoa, scores)
  expect_s3_class(p, "ggplot")
})

test_that("plots keep tRNAs with the same short name apart", {
  refs <- c(
    "host-tRNA-Leu-CAG-1-1",
    "host-tRNA-Leu-CAG-1-3",
    "phage-tRNA-Leu-CAG"
  )
  labels <- c("Leu-CAG-1-1", "Leu-CAG-1-3", "phage-Leu-CAG")
  diffs <- tibble::tibble(ref = refs, diff = c(-0.1, 0, 0.1), se_diff = 0.01)

  p <- plot_charging_diffs(diffs)
  expect_equal(p$data$.plot_label, labels)
  expect_length(unique(ggplot2::ggplot_build(p)$data[[2]]$y), 3)

  ratios <- tibble::tibble(
    ref = rep(refs, each = 4),
    condition = rep(c("ctl", "inf"), 6),
    charging_ratio = seq(0.3, 0.8, length.out = 12)
  )
  p <- plot_charging_ratios(ratios)
  expect_length(unique(ggplot2::ggplot_build(p)$data[[1]]$PANEL), 3)

  skip_if_not_installed("ggrepel")
  deseq <- tibble::tibble(ref = refs, log2FoldChange = 1:3, padj = 0.001)
  p <- plot_abundance_charging(deseq, diffs)
  expect_equal(p$data$.plot_label, labels)
})

test_that("a clustered heatmap draws every E. coli tRNA on its own row", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  data <- tibble::tibble(ref = coords$trna_id, pos = coords$pos, delta = 0.1)
  heatmap <- prep_mod_heatmap(data, sprinzl_coords = coords)
  p <- plot_mod_heatmap(heatmap, value_col = "delta", ref_col = "trna_label")
  tiles <- ggplot2::ggplot_build(p)$data[[1]]
  expect_length(unique(tiles$y), 87)
  expect_equal(anyDuplicated(tiles[c("x", "y")]), 0)
})
