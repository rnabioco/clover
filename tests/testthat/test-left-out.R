coords <- function(name) {
  path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
  read_sprinzl_coords(clover_example(path))
}

# The text of every message and warning that `code` gives
capture_conditions <- function(code) {
  said <- character()
  withCallingHandlers(
    code,
    message = \(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = \(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  said
}

made_up <- function(coords) {
  tibble::tibble(ref = coords$trna_id, pos = coords$pos, delta = 0.1)
}

test_that("add_base_columns() names bases that have no number", {
  bases <- tibble::tibble(
    trna_id = rep(c("a", "b"), c(6, 2)),
    pos = c(1:6, 1:2),
    sprinzl_label = c(NA, "20", "20a", "20a", NA, "21", NA, NA)
  )
  columns <- add_base_columns(bases)$column
  expect_equal(columns, c("+1", "20", "20a", "20a+1", "20a+2", "21", NA, NA))
  expect_equal(
    levels(order_sprinzl_positions(rev(columns))),
    c("+1", "20", "20a", "20a+1", "20a+2", "21")
  )
})

test_that("every bundled base is shown or reported", {
  files <- list.files(clover_example("sprinzl"), "_global_coords.tsv.gz$")
  for (name in sub("_global_coords.tsv.gz", "", files)) {
    table <- coords(name)
    data <- made_up(table)
    no_numbers <- setdiff(
      table$trna_id,
      table$trna_id[!is.na(table$sprinzl_label)]
    )
    expected <- data[!data$ref %in% no_numbers, ]

    standard <- suppressMessages(suppressWarnings(
      prep_mod_heatmap(data, sprinzl_coords = table, bases = "standard")
    ))
    left_out <- get_left_out(standard)
    expect_equal(
      nrow(standard) + sum(left_out$kind == "base"),
      nrow(expected),
      info = name
    )
    expect_setequal(left_out$trna[left_out$kind == "tRNA"], no_numbers)
    expect_equal(anyDuplicated(standard[c("ref", "sprinzl_label")]), 0)

    all <- suppressWarnings(
      prep_mod_heatmap(data, sprinzl_coords = table, bases = "all")
    )
    expect_equal(nrow(all), nrow(expected), info = name)
    expect_equal(anyDuplicated(all[c("ref", "sprinzl_label")]), 0, info = name)
  }
})

test_that("heatmaps show every base for one amino acid only", {
  human <- coords("hg38")
  columns <- function(prep, pattern, ...) {
    table <- human[grepl(pattern, human$trna_id), ]
    result <- suppressMessages(prep(
      made_up(table),
      sprinzl_coords = human,
      ...
    ))
    grep("+", levels(result$sprinzl_label), fixed = TRUE, value = TRUE)
  }
  for (prep in list(prep_mod_heatmap, prep_group_heatmap)) {
    expect_equal(columns(prep, "-Leu-"), c("20b+1", "44+1"))
    expect_equal(columns(prep, "-Leu-", bases = "standard"), character())
    expect_equal(columns(prep, "-(Leu|Ala)-"), character())
    expect_equal(
      columns(prep, "-(Leu|Ala)-", bases = "all"),
      c("20b+1", "44+1")
    )
  }
})

test_that("heatmaps say what they leave out", {
  ecoli <- coords("ecoliK12")
  data <- made_up(ecoli)
  data <- tibble::add_row(data, ref = "tRNA-New-AAA-1-1", pos = 1:3, delta = 0)
  data <- tibble::add_row(data, ref = ecoli$trna_id[1], pos = 900, delta = 0)
  expect_snapshot({
    result <- prep_mod_heatmap(data, sprinzl_coords = ecoli)
    grouped <- prep_group_heatmap(data, ecoli)
  })

  p <- plot_mod_heatmap(result, "delta", "trna_label", caption = "Mine")
  expect_equal(
    p$labels$caption,
    paste0(
      "Mine\nData: delta (source not recorded)\nNot shown: 1 tRNA, 6 bases in 2 tRNAs. ",
      "* marks a tRNA with bases not shown"
    )
  )
  labels <- p$scales$get_scales("y")$labels
  expect_equal(labels(c("SeC-UCA", "Ala-GGC")), c("SeC-UCA *", "Ala-GGC"))

  plain <- plot_mod_heatmap(
    result,
    "delta",
    show_left_out = FALSE,
    source_note = "none"
  )
  expect_null(plain$labels$caption)

  # Only what belongs to the tRNAs drawn
  one <- plot_mod_heatmap(
    dplyr::filter(result, grepl("SeC", ref)),
    "delta",
    cluster = FALSE
  )
  expect_match(one$labels$caption, "5 bases in 1 tRNA")
})

test_that("heatmaps stop when no tRNA name matches", {
  ecoli <- coords("ecoliK12")
  data <- made_up(ecoli)
  data$ref <- paste0("Escherichia_coli_", data$ref)
  expect_snapshot(error = TRUE, {
    prep_mod_heatmap(data, sprinzl_coords = ecoli)
    prep_group_heatmap(data, ecoli)
  })
})

test_that("a clustered heatmap draws every human tRNA with positions", {
  human <- coords("hg38")
  result <- suppressMessages(
    prep_mod_heatmap(made_up(human), sprinzl_coords = human)
  )
  tiles <- ggplot2::layer_data(plot_mod_heatmap(result, "delta"))
  expect_length(unique(tiles$y), 432)
})

test_that("every plot says what it shows and leaves out", {
  skip_if_not_installed("circlize")
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("patchwork")

  ecoli <- coords("ecoliK12")
  new <- "tRNA-New-AAA-1-1"
  trnas <- c("tRNA-Ser-GCU-1-1", "tRNA-Glu-UUC-1-1", "tRNA-Ala-GGC-1-1")
  heatmap_data <- made_up(ecoli[ecoli$trna_id %in% trnas, ]) |>
    tibble::add_row(ref = new, pos = 1, delta = 0)
  abundance <- tibble::tibble(
    ref = c(trnas, new),
    log2FoldChange = c(1, 2, -1, 1),
    padj = c(0.01, 0.2, 0.3, NA),
    significant = c(TRUE, FALSE, FALSE, NA)
  )
  charging <- tibble::tibble(
    ref = c(trnas, new),
    diff = c(0.1, 0.2, -0.1, NA),
    se_diff = 0.01
  )
  per_sample <- tibble::tibble(
    sample_id = "ctl_1",
    condition = "ctl",
    ref = c(trnas, new),
    genome = "nuclear",
    charging_ratio = c(0.5, 0.6, 0.7, NA),
    counts_charged = c(80, 60, 70, 1),
    counts_uncharged = c(20, 40, 30, 1)
  )
  errors <- tibble::tibble(
    ref = trnas[1],
    pos = 1:3,
    condition = "ctl",
    mean_error = c(0.1, NA, 0.2)
  )
  pairs <- tibble::tibble(
    pos1 = c(8, 8),
    pos2 = c(20, 500),
    log_odds_ratio = 2,
    log_ror = 2,
    p_value = 0.001,
    total_obs = 500
  )
  one_trna <- ecoli[ecoli$trna_id == trnas[2], ]
  mods <- tibble::tibble(pos = c(8, 500), mod1 = "m1A")
  yeast <- coords("sacCer")
  structure <- "tRNA-Glu-TTC"
  not_in_tail <- one_trna[one_trna$sprinzl_label != "35", ]

  plots <- list(
    plot_abundance_charging = \(...) {
      plot_abundance_charging(abundance, charging[1:3, ], ...)
    },
    plot_bcerror_profile = \(...) {
      plot_bcerror_profile(errors, refs = c(trnas[1], new), ...)
    },
    plot_by_genome = \(...) {
      plot_by_genome(summarize_by_genome(per_sample), ...)
    },
    plot_charging_diffs = \(...) plot_charging_diffs(charging, ...),
    plot_charging_ratios = \(...) plot_charging_ratios(per_sample, ...),
    plot_chord_or = \(...) {
      plot_chord_or(pairs, sprinzl_coords = one_trna, mods = mods, ...)
    },
    plot_chord_ror = \(...) {
      plot_chord_ror(pairs, sprinzl_coords = one_trna, mods = mods, ...)
    },
    plot_identity_panel = \(...) {
      plot_identity_panel(structure, "Escherichia coli", not_in_tail, ...)
    },
    plot_identity_structure = \(...) {
      plot_identity_structure(structure, "Escherichia coli", not_in_tail, ...)
    },
    plot_mod_heatmap = \(...) {
      prep_mod_heatmap(heatmap_data, sprinzl_coords = ecoli) |>
        plot_mod_heatmap("delta", ...)
    },
    plot_mod_landscape = \(...) plot_mod_landscape(errors, "mean_error", ...),
    plot_pcoa_rewiring = \(...) {
      plot_pcoa_rewiring(
        list(
          coordinates = tibble::tibble(isodecoder = trnas, PC1 = 1, PC2 = 2),
          variance_explained = c(60, 40)
        ),
        tibble::tibble(
          isodecoder = trnas[1:2],
          euclidean_magnitude = 1:2,
          n_nonzero = 1:2
        ),
        ...
      )
    },
    plot_tRNA_diff = \(...) {
      plot_tRNA_diff(
        structure,
        "Escherichia coli",
        ecoli,
        "tRNA-Glu-UUC-1-1",
        ecoli,
        "tRNA-Glu-UUC-1-1",
        modifications = mods,
        ...
      )
    },
    plot_tRNA_structure = \(...) {
      plot_tRNA_structure(
        structure,
        "Escherichia coli",
        modifications = mods,
        ...
      )
    },
    plot_volcano = \(...) plot_volcano(abundance, ...)
  )

  # A new plot function has to be added above. plot_arc_diagram() is deprecated.
  exported <- grep("^plot_", getNamespaceExports("clover"), value = TRUE)
  expect_setequal(names(plots), setdiff(exported, "plot_arc_diagram"))

  # The text under the plot, wherever that kind of plot keeps it
  under <- function(plot, ...) {
    file <- withr::local_tempfile(fileext = ".svg")
    grDevices::svg(file)
    on.exit(grDevices::dev.off(), add = TRUE)
    result <- plot(...)
    if (inherits(result, "patchwork")) {
      parts <- unlist(patchwork::patchworkGrob(result))
      return(paste(parts[grepl("label$", names(parts))], collapse = " "))
    }
    if (inherits(result, "ggplot")) {
      return(result$labels$caption)
    }
    if (is.character(result)) {
      return(paste(readLines(result), collapse = ""))
    }
    drawn
  }

  local_mocked_bindings(
    draw_chord_caption = \(text) drawn <<- text
  )
  drawn <- NULL
  for (name in names(plots)) {
    drawn <- NULL
    said <- capture_conditions(shown <- under(plots[[name]]))
    expect_match(paste(said, collapse = ""), "Not shown", info = name)
    expect_match(shown, "Not shown", info = name)
    expect_match(shown, "Data: ", info = name)
    drawn <- NULL
    hidden <- suppressWarnings(suppressMessages(
      under(plots[[name]], show_left_out = FALSE, source_note = "none")
    ))
    expect_no_match(paste(hidden, collapse = ""), "Not shown", info = name)
    expect_no_match(paste(hidden, collapse = ""), "Data: ", info = name)
    drawn <- NULL
    full <- suppressWarnings(suppressMessages(
      under(plots[[name]], source_note = "full")
    ))
    expect_match(
      paste(full, collapse = ""),
      paste0("clover\\W.*", utils::packageVersion("clover")),
      info = name
    )
  }
})

test_that("heatmaps stop when no tRNA has Sprinzl numbers", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_mito_global_coords.tsv.gz")
  )
  data <- tibble::tibble(ref = "mito-tRNA-Ser-GCT", pos = 1:5, delta = 1)
  expect_snapshot(error = TRUE, {
    prep_group_heatmap(data, coords)
    prep_mod_heatmap(data, sprinzl_coords = coords)
  })
})

test_that("the note under a heatmap explains boxed letters", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  data <- coords |>
    dplyr::filter(trna_id == "tRNA-SeC-TCA-1-1") |>
    dplyr::transmute(ref = trna_id, pos, delta = 0.1)
  heatmap <- prep_mod_heatmap(data, sprinzl_coords = coords)

  note <- "* on the axis, boxed letter in the plot: a base with no Sprinzl number"
  caption <- plot_mod_heatmap(heatmap, value_col = "delta")$labels$caption
  expect_match(caption, note, fixed = TRUE)
  # With labels of the user's own, the box has no letter
  caption <- plot_mod_heatmap(
    heatmap,
    value_col = "delta",
    label_col = "ref"
  )$labels$caption
  expect_match(caption, "* on the axis, box in the plot:", fixed = TRUE)
})

test_that("match_trnas ignores a copy number only when one copy is possible", {
  key <- \(trnas, table) match_trnas(trnas, table)$key
  phe <- "mito-tRNA-Phe-GAA"

  expect_equal(key("mt-tRNA-Phe-GAA-1-1", phe), phe)
  expect_equal(key("mt-Phe-GAA", paste0(phe, "-1-1")), paste0(phe, "-1-1"))

  # Two copies in the data, or signs of a second one
  two <- paste0("mt-tRNA-Phe-GAA-", c("1-1", "2-1"))
  expect_equal(key(two, phe), c(NA_character_, NA))
  expect_equal(key(two, paste0(phe, c("-1-1", "-2-1"))), sub("mt", "mito", two))
  expect_equal(key("mt-tRNA-Phe-GAA-2-1", phe), NA_character_)
  expect_equal(key(c(phe, two[1]), phe), c(phe, NA))

  # Two copies in the table
  expect_equal(key("mt-Phe-GAA", paste0(phe, c("-1-1", "-2-1"))), NA_character_)
  expect_equal(key("mt-tRNA-Phe-GAA-1-1", paste0(phe, "-2-1")), NA_character_)

  # Nuclear copy numbers are never ignored
  expect_equal(key("tRNA-Phe-GAA-1-1", "tRNA-Phe-GAA"), NA_character_)
  expect_equal(key("tRNA-Phe-GAA", phe), NA_character_)
  expect_equal(key("mt-Phe-GAA", "tRNA-Phe-GAA"), NA_character_)
})

test_that("tRNAs that could be either of two copies are named", {
  sprinzl <- tibble::tibble(
    trna_id = c("mito-tRNA-Phe-GAA", "mito-tRNA-Ala-TGC"),
    pos = 1L,
    sprinzl_label = "1"
  )
  data <- tibble::tibble(
    ref = paste0("mt-tRNA-", c("Phe-GAA-1-1", "Phe-GAA-2-1", "Ala-TGC-1-1")),
    pos = 1L,
    delta = 0.1
  )
  expect_snapshot(result <- prep_mod_heatmap(data, sprinzl_coords = sprinzl))
  expect_equal(result$ref, "mt-tRNA-Ala-TGC-1-1")
  expect_snapshot(
    error = TRUE,
    prep_mod_heatmap(data[1:2, ], sprinzl_coords = sprinzl)
  )
})
