coords <- function(name) {
  path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
  read_sprinzl_coords(clover_example(path))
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
      "Mine\nNot shown: 1 tRNA, 6 bases in 2 tRNAs. ",
      "* marks a tRNA with bases not shown"
    )
  )
  labels <- p$scales$get_scales("y")$labels
  expect_equal(labels(c("SeC-UCA", "Ala-GGC")), c("SeC-UCA *", "Ala-GGC"))

  plain <- plot_mod_heatmap(result, "delta", show_left_out = FALSE)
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
