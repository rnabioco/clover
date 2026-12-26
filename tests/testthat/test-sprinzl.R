test_that("read_sprinzl_coords returns expected columns and types", {
  path <- clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  coords <- read_sprinzl_coords(path)

  expect_s3_class(coords, "tbl_df")
  expect_named(
    coords,
    c(
      "trna_id",
      "pos",
      "sprinzl_label",
      "global_index",
      "region",
      "residue"
    )
  )
  expect_type(coords$trna_id, "character")
  expect_type(coords$pos, "double")
  expect_type(coords$sprinzl_label, "character")
  expect_type(coords$global_index, "double")
  expect_type(coords$region, "character")
  expect_type(coords$residue, "character")
})

test_that("read_sprinzl_coords returns reasonable row count for yeast", {
  path <- clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  coords <- read_sprinzl_coords(path)

  # sacCer has ~275 nuclear tRNAs × ~73-93 positions each
  expect_gt(nrow(coords), 10000)
  expect_lt(nrow(coords), 100000)
})

test_that("order_sprinzl_positions orders correctly", {
  labels <- c("20a", "20", "1", "21")
  result <- order_sprinzl_positions(labels)

  expect_s3_class(result, "factor")
  expect_equal(levels(result), c("1", "20", "20a", "21"))
})

test_that("order_sprinzl_positions handles NA and empty labels", {
  labels <- c("1", NA, "", "2", "3")
  result <- order_sprinzl_positions(labels)

  expect_s3_class(result, "factor")
  expect_true(is.na(result[2]))
  # empty string not in levels
  expect_true(is.na(result[3]))
  expect_equal(levels(result), c("1", "2", "3"))
})

test_that("order_sprinzl_positions handles variable loop labels", {
  labels <- c("47:e1", "47:e2", "47", "48")
  result <- order_sprinzl_positions(labels)

  expect_equal(levels(result), c("47", "47:e1", "47:e2", "48"))
})

test_that("order_sprinzl_positions follows every bundled tRNA from 5' to 3'", {
  labels <- c("46", "e21", "e22", "e1", "e11", "45", "20b", "21", "20", "20a")
  expect_equal(
    levels(order_sprinzl_positions(labels)),
    c("20", "20a", "20b", "21", "45", "e11", "e1", "e22", "e21", "46")
  )

  files <- list.files(clover_example("sprinzl"), "coords.tsv.gz$")
  # Two tRNAs in this older table repeat a label
  files <- setdiff(files, "sacCer_mito_global_coords.tsv.gz")
  for (file in files) {
    coords <- read_sprinzl_coords(clover_example(file.path("sprinzl", file)))
    coords <- coords[!is.na(coords$sprinzl_label), ]
    rank <- as.integer(order_sprinzl_positions(coords$sprinzl_label))
    unsorted <- vapply(split(rank, coords$trna_id), is.unsorted, logical(1))
    expect_equal(names(which(unsorted)), character(), info = file)
  }
})

test_that("trna_regions returns named list of integers", {
  withr::local_options(lifecycle_verbosity = "quiet")
  regions <- trna_regions()
  expect_type(regions, "list")
  expect_true(all(vapply(regions, is.integer, logical(1))))
})

test_that("trna_regions contains expected region names", {
  withr::local_options(lifecycle_verbosity = "quiet")
  regions <- trna_regions()
  expected <- c(
    "acceptor_stem",
    "d_arm",
    "anticodon_stem",
    "anticodon_loop",
    "variable_loop",
    "t_arm",
    "discriminator",
    "cca"
  )
  expect_named(regions, expected)
})

test_that("trna_regions CCA positions are 74-76", {
  withr::local_options(lifecycle_verbosity = "quiet")
  regions <- trna_regions()
  expect_equal(regions$cca, 74L:76L)
})

test_that("a 4-nt variable loop is numbered 44, 45, 46, 48, not 44, 46, 47, 48", {
  # Tables built by data-raw/sprinzl.R. A tRNA with a variable arm (e labels)
  # is numbered differently and is not checked here.
  for (name in c("ecoliK12", "phageT4")) {
    coords <- read_sprinzl_coords(
      clover_example(paste0("sprinzl/", name, "_global_coords.tsv.gz"))
    )
    buggy <- coords |>
      dplyr::summarise(
        buggy = !any(grepl("^e", sprinzl_label)) &&
          !"45" %in% sprinzl_label &&
          all(c("44", "46", "47", "48") %in% sprinzl_label),
        .by = trna_id
      ) |>
      dplyr::filter(buggy)
    expect_equal(nrow(buggy), 0, info = name)
  }
})

test_that("diff_sprinzl classifies deletions, substitutions and insertions", {
  coords <- function(id, labels, bases) {
    dplyr::tibble(
      trna_id = id,
      pos = seq_along(labels),
      sprinzl_label = labels,
      global_index = seq_along(labels),
      region = "D-loop",
      residue = bases
    )
  }
  ref <- coords("ref", c("1", "2", "2a", "3"), c("G", "C", "U", "T"))
  qry <- coords("qry", c("0x", "1", "2", "3"), c("C", "G", "U", "T"))
  both <- rbind(ref, qry)
  d <- diff_sprinzl(both, "ref", both, "qry")

  expect_equal(
    d$reference$status,
    c("match", "substitution", "deletion", "match")
  )
  expect_equal(d$reference$query_base, c("G", "U", NA, "U"))
  expect_equal(d$insertions$sprinzl_label, "0x")
  expect_equal(d$insertions$after_pos, 0L)
  expect_equal(d$insertions$after_label, NA_character_)
})

test_that("diff_sprinzl finds the E. coli / T4 Gly-UCC D-loop deletion", {
  ecoli <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  t4 <- read_sprinzl_coords(
    clover_example("sprinzl/phageT4_global_coords.tsv.gz")
  )
  d <- diff_sprinzl(ecoli, "tRNA-Gly-UCC-1-1", t4, "tRNA-Gly-UCC")

  expect_equal(
    d$reference$sprinzl_label[d$reference$status == "deletion"],
    "20a"
  )
  expect_equal(nrow(d$insertions), 0)
})

test_that("diff_sprinzl errors for an unknown tRNA", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/phageT4_global_coords.tsv.gz")
  )
  expect_snapshot(diff_sprinzl(coords, "nope", coords, "nope"), error = TRUE)
})

test_that("bundled E. coli Thr-CGU-1-2 has its anticodon at 34-36", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  thr <- coords[coords$trna_id == "tRNA-Thr-CGU-1-2", ]
  expect_equal(sum(is.na(thr$sprinzl_label)), 0)
  expect_equal(
    thr$residue[thr$sprinzl_label %in% c("34", "35", "36")],
    c("C", "G", "T")
  )
})

test_that("trna_regions is deprecated", {
  expect_snapshot(. <- trna_regions())
})
