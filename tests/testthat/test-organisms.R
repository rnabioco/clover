# From a pipeline-style reference to a finished figure, for each organism. The
# eukaryotic runs hold made-up numbers; see helper-pipeline-run.R.

bundled_coords <- function(name) {
  read_sprinzl_coords(
    clover_example(paste0("sprinzl/", name, "_global_coords.tsv.gz"))
  )
}

expect_organism_works <- function(nuclear, mito, organism, rename = identity) {
  nuclear <- bundled_coords(nuclear)
  keep <- unique(nuclear$trna_id)
  keep <- keep[seq(1, length(keep), by = 8)]
  coords <- dplyr::bind_rows(
    nuclear[nuclear$trna_id %in% keep, ],
    bundled_coords(mito)
  )
  # A tRNA without any positions cannot be drawn
  coords <- dplyr::filter(
    coords,
    any(!is.na(.data$sprinzl_label)),
    .by = "trna_id"
  )
  sequences <- vapply(
    split(coords$residue, coords$trna_id),
    \(x) chartr("U", "T", paste(x, collapse = "")),
    character(1)
  )
  trnas <- names(sequences)
  names(sequences) <- rename(trnas)

  config <- local_pipeline_run(sequences, uncharged = organism != "human")
  table <- create_reference_table(
    file.path(dirname(config), "ref.fa"),
    organism = organism,
    genome = "nuclear"
  )
  expect_setequal(table$name, trnas)
  expect_equal(unique(table$bases_before), 24L)
  expect_equal(unique(table$bases_after), 40L)

  se <- create_clover(
    config,
    types = c("charging", "bcerror"),
    reference_table = table
  )
  errors <- S4Vectors::metadata(se)$bcerror |>
    dplyr::filter(is.na(.data$reference) | .data$reference == "charged")
  heatmap <- prep_mod_heatmap(
    errors,
    value_col = "error_rate",
    ref_col = "name",
    sprinzl_coords = coords,
    position_order = "sprinzl"
  )
  expect_setequal(heatmap$name, trnas)

  # The three bases drawn at 34-36 are the anticodon in the tRNA's name
  bases <- heatmap |>
    dplyr::left_join(
      dplyr::select(coords, "name" = "trna_id", "pos", "residue"),
      by = c("name", "pos")
    ) |>
    dplyr::filter(.data$sprinzl_label %in% c("34", "35", "36")) |>
    dplyr::arrange(.data$name, .data$pos) |>
    dplyr::summarise(
      drawn = chartr("U", "T", paste(.data$residue, collapse = "")),
      .by = c("name", "anticodon")
    )
  expect_equal(bases$drawn, bases$anticodon)

  # Positions run from 5' to 3' in every tRNA
  out_of_order <- heatmap |>
    dplyr::arrange(.data$name, .data$pos) |>
    dplyr::summarise(
      bad = is.unsorted(as.integer(.data$sprinzl_label)),
      .by = "name"
    ) |>
    dplyr::filter(.data$bad)
  expect_equal(out_of_order$name, character())

  plot <- plot_mod_heatmap(heatmap, value_col = "error_rate", ref_col = "name")
  expect_no_error(ggplot2::ggplot_build(plot))
}

test_that("yeast works from reference to figure", {
  expect_organism_works("sacCer", "sacCer_mito_draft", "yeast")
})

test_that("human works from reference to figure", {
  # Names as in the human reference proposed for the pipeline
  expect_organism_works("hg38", "hg38_mito", "human", rename = function(x) {
    x <- sub("^mito-tRNA-", "mito-hg38-", x)
    paste0(sub("^tRNA-", "nuc-hg38-", x), "-adapted")
  })
})

test_that("fly works from reference to figure", {
  expect_organism_works("dm6", "dm6_mito_draft", "fly")
})

test_that("real E. coli results work from reference to figure", {
  se <- create_clover(
    clover_example("ecoli/config.yaml"),
    types = c("charging", "bcerror")
  )
  errors <- S4Vectors::metadata(se)$bcerror |>
    dplyr::filter(.data$sample_id == "wt-15-ctl-01")
  coords <- bundled_coords("ecoliK12")

  # The metadata columns give the same rows as the names in `ref`
  by_ref <- dplyr::filter(errors, !grepl("-uncharged$", .data$ref))
  by_column <- dplyr::filter(errors, .data$reference == "charged")
  expect_equal(by_column, by_ref)

  heatmap <- prep_mod_heatmap(
    by_column,
    value_col = "error_rate",
    ref_col = "name",
    sprinzl_coords = coords
  )
  expect_setequal(heatmap$name, by_column$name)
  plot <- plot_mod_heatmap(heatmap, value_col = "error_rate", ref_col = "name")
  expect_no_error(ggplot2::ggplot_build(plot))
})
