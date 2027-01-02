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
  # Tables built by data-raw/sprinzl.R and data-raw/sprinzl-euk.R. A tRNA with a variable arm (e labels)
  # is numbered differently and is not checked here.
  for (name in c("ecoliK12", "phageT4", "sacCer", "dm6")) {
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

test_that("bundled human coordinates label the D-arm, T-loop and CCA", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  expect_length(unique(coords$trna_id), 432)

  ala <- coords[coords$trna_id == "tRNA-Ala-AGC-1-1", ]
  expect_equal(ala$pos, seq_len(75))
  conserved <- ala[ala$sprinzl_label %in% c("14", "18", "19", "55", "56"), ]
  expect_equal(conserved$residue, c("A", "G", "G", "T", "C"))
  expect_equal(utils::tail(ala$sprinzl_label, 4), c("73", "74", "75", "76"))
})

test_that("coordinate tables hold one entry per tRNA, not one per charging state", {
  ids <- function(file) {
    unique(read_sprinzl_coords(clover_example(file))$trna_id)
  }
  all_ids <- c(
    ids("sprinzl/ecoliK12_global_coords.tsv.gz"),
    ids("sprinzl/hg38_global_coords.tsv.gz"),
    ids("sprinzl/sacCer_global_coords.tsv.gz"),
    ids("sprinzl/dm6_global_coords.tsv.gz")
  )
  expect_equal(grep("-uncharged$", all_ids, value = TRUE), character())
})

test_that("no bundled human tRNA has a doubled CCA tail", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  n_after_65 <- vapply(
    split(coords, coords$trna_id),
    \(x) max(x$pos) - x$pos[match("65", x$sprinzl_label)],
    numeric(1)
  )
  expect_equal(names(n_after_65)[n_after_65 > 11], character())

  lys <- coords[coords$trna_id == "tRNA-Lys-CTT-11-1", ]
  expect_equal(utils::tail(lys$sprinzl_label, 11), as.character(66:76))
  expect_equal(utils::tail(lys$residue, 5), c("T", "G", "C", "C", "A"))
})

test_that("human names spell the anticodon with T and match either spelling", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  expect_equal(
    grep("-[ACG]*U[ACGU]*-", coords$trna_id, value = TRUE),
    character()
  )

  n_matched <- \(ref) {
    data <- tibble::tibble(ref = ref, pos = 1:3, value = 1:3)
    nrow(prep_mod_heatmap(data, value_col = "value", sprinzl_coords = coords))
  }
  expect_equal(n_matched("tRNA-Ala-TGC-1-1"), 3)
  expect_equal(n_matched("tRNA-Ala-UGC-1-1"), 3)
})

test_that("bundled yeast and fly coordinates label the D-arm, T-loop and CCA", {
  cases <- list(
    sacCer = list(n = 275, id = "tRNA-Phe-GAA-1-1"),
    dm6 = list(n = 290, id = "tRNA-Phe-GAA-1-1")
  )
  for (name in names(cases)) {
    coords <- read_sprinzl_coords(
      clover_example(paste0("sprinzl/", name, "_global_coords.tsv.gz"))
    )
    expect_length(unique(coords$trna_id), cases[[name]]$n)

    phe <- coords[coords$trna_id == cases[[name]]$id, ]
    expect_equal(phe$sprinzl_label, as.character(1:76), info = name)
    conserved <- phe[phe$sprinzl_label %in% c("14", "18", "19", "55", "56"), ]
    expect_equal(conserved$residue, c("A", "G", "G", "T", "C"), info = name)
  }
})

test_that("bundled eukaryotic coordinates have no D-arm shift or unlabeled 3' end", {
  for (name in c("hg38", "sacCer", "dm6")) {
    coords <- read_sprinzl_coords(
      clover_example(paste0("sprinzl/", name, "_global_coords.tsv.gz"))
    )
    bad <- coords |>
      dplyr::arrange(trna_id, pos) |>
      dplyr::summarise(
        d_shift = any(
          sprinzl_label == "9" & dplyr::lead(sprinzl_label) == "11",
          na.rm = TRUE
        ),
        tail_ok = identical(
          utils::tail(sprinzl_label, 4),
          c("73", "74", "75", "76")
        ),
        .by = trna_id
      ) |>
      dplyr::filter(d_shift | !tail_ok)
    expect_equal(bad$trna_id, character(), info = name)
  }
})

test_that("no bundled yeast or fly tRNA has a doubled CCA tail", {
  for (name in c("sacCer", "dm6")) {
    coords <- read_sprinzl_coords(
      clover_example(paste0("sprinzl/", name, "_global_coords.tsv.gz"))
    )
    n_after_65 <- vapply(
      split(coords, coords$trna_id),
      \(x) max(x$pos) - x$pos[match("65", x$sprinzl_label)],
      numeric(1)
    )
    expect_equal(
      names(n_after_65)[is.na(n_after_65) | n_after_65 != 11],
      character(),
      info = name
    )
  }
})

test_that("yeast and fly names spell the anticodon with T", {
  for (name in c("sacCer", "dm6")) {
    path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
    ids <- unique(read_sprinzl_coords(clover_example(path))$trna_id)
    expect_match(
      ids,
      "^tRNA-[A-Za-z]+-([ACGT]{3}|NNN)-[0-9]+-[0-9]+$",
      info = name
    )
  }
})

test_that("nuclear and mitochondrial tRNAs never share a name", {
  # Compare in one spelling: bundled tables use either T or U in anticodons
  ids <- function(name) {
    path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
    anticodon_to_rna(unique(read_sprinzl_coords(clover_example(path))$trna_id))
  }
  mito <- ids("sacCer_mito")
  expect_equal(grep("^mito-", mito, value = TRUE, invert = TRUE), character())

  for (name in c("sacCer", "hg38", "dm6")) {
    nuclear <- ids(name)
    expect_equal(grep("mito", nuclear, value = TRUE), character(), info = name)
    expect_equal(intersect(nuclear, mito), character(), info = name)
    expect_equal(
      intersect(shorten_trna_names(nuclear), shorten_trna_names(mito)),
      character(),
      info = name
    )
  }
})

test_that("draft human mitochondrial coordinates place each anticodon at 34-36", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_mito_global_coords.tsv.gz")
  )
  # Ser-GCT has no D arm and is listed without positions
  no_d_arm <- coords$trna_id == "mito-tRNA-Ser-GCT"
  expect_equal(unique(coords$sprinzl_label[no_d_arm]), NA_character_)
  coords <- coords[!no_d_arm, ]
  by_trna <- split(coords, coords$trna_id)
  expect_length(by_trna, 21)

  anticodon <- vapply(
    by_trna,
    \(x) {
      paste(x$residue[x$sprinzl_label %in% c("34", "35", "36")], collapse = "")
    },
    character(1)
  )
  expect_equal(unname(anticodon), sub(".*-", "", names(by_trna)))

  unlabeled <- coords$trna_id[is.na(coords$sprinzl_label)]
  expect_equal(unlabeled, rep("mito-tRNA-Lys-TTT", 2))
})

test_that("eukaryotic tables hold every tRNA, including unusual ones", {
  read <- \(x) {
    read_sprinzl_coords(
      clover_example(paste0("sprinzl/", x, "_global_coords.tsv.gz"))
    )
  }
  # Numbers of sequences in the GtRNAdb files and mitochondrial genomes
  n_trnas <- c(
    hg38 = 432,
    sacCer = 275,
    dm6 = 290,
    hg38_mito = 22,
    sacCer_mito_draft = 24,
    dm6_mito_draft = 22
  )
  tables <- lapply(names(n_trnas), read)
  expect_equal(
    vapply(tables, \(x) length(unique(x$trna_id)), integer(1)),
    unname(n_trnas),
    ignore_attr = TRUE
  )

  # Each unusual nuclear tRNA has its anticodon at 34-36
  anticodon <- \(x, id) {
    x <- x[x$trna_id == id & x$sprinzl_label %in% 34:36, ]
    paste(x$residue, collapse = "")
  }
  expect_equal(anticodon(tables[[1]], "tRNA-SeC-TCA-1-1"), "TCA")
  expect_equal(anticodon(tables[[3]], "tRNA-SeC-TCA-1-1"), "TCA")
  expect_equal(anticodon(tables[[2]], "tRNA-Und-NNN-1-1"), "GCT")
})

test_that("heatmaps say when a tRNA has no Sprinzl positions", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_mito_global_coords.tsv.gz")
  )
  data <- tibble::tibble(ref = coords$trna_id, pos = coords$pos, delta = 0)
  expect_snapshot({
    one <- prep_mod_heatmap(data, sprinzl_coords = coords)
    grouped <- prep_group_heatmap(data, coords)
  })
  expect_equal(length(unique(one$ref)), 21)
  expect_equal(length(unique(grouped$group)), 21)
})

test_that("trna_regions is deprecated", {
  expect_snapshot(. <- trna_regions())
})

test_that("no eukaryotic nuclear tRNA uses a Sprinzl number twice", {
  for (name in c("hg38", "sacCer", "dm6")) {
    path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
    coords <- read_sprinzl_coords(clover_example(path))
    coords <- coords[!is.na(coords$sprinzl_label), ]
    expect_equal(anyDuplicated(coords[c("trna_id", "sprinzl_label")]), 0)
  }
})

test_that("tRNAs corrected by hand have their stems numbered", {
  bases <- function(name, id, numbers) {
    path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
    coords <- read_sprinzl_coords(clover_example(path))
    coords <- coords[coords$trna_id == id, ]
    found <- coords$residue[match(numbers, coords$sprinzl_label)]
    paste(found, collapse = "")
  }
  expect_equal(bases("sacCer", "tRNA-Asp-GTC-2-1", c(1:7, 9)), "TCCAACAA")
  for (id in c("tRNA-Leu-TAG-1-1", "tRNA-Leu-TAG-1-2")) {
    arm <- c("e13", "e14", "e1", "e2", "e3", "e4", "e24", "e23")
    expect_equal(bases("dm6", id, arm), "CCGAAAGG")
  }
  expect_equal(bases("dm6", "tRNA-SeC-TCA-1-1", 8:9), "TG")
  expect_equal(
    bases("dm6_mito_draft", "mito-tRNA-Leu-TAA", c(49:53, 61:65)),
    "AAAGTACTTT"
  )
  expect_equal(
    bases("sacCer_mito_draft", "mito-tRNA-Tyr-GTA", c(10:13, 21:25)),
    "TTCATTGGA"
  )
})

test_that("every bundled base without a number has a reason on record", {
  record <- readr::read_tsv(
    clover_example("sprinzl/bases_without_number.tsv"),
    show_col_types = FALSE
  )
  expect_setequal(
    record$reading,
    c("extra base", "table mistake", "no D arm")
  )
  expect_equal(sum(is.na(record$reason)), 0)

  suffix <- "_global_coords.tsv.gz"
  files <- list.files(clover_example("sprinzl"), paste0(suffix, "$"))
  found <- lapply(files, \(file) {
    read_sprinzl_coords(clover_example(file.path("sprinzl", file))) |>
      add_base_columns() |>
      dplyr::filter(!numbered) |>
      # A tRNA with no numbers at all has one row, without a position
      dplyr::mutate(
        pos = replace(pos, is.na(column), NA),
        residue = replace(residue, is.na(column), NA)
      ) |>
      dplyr::distinct(trna_id, pos, residue) |>
      dplyr::mutate(table = sub(suffix, "", file, fixed = TRUE))
  })
  name_bases <- \(x) paste(x$table, x$trna_id, x$residue, x$pos)
  expect_setequal(name_bases(record), name_bases(dplyr::bind_rows(found)))
  expect_equal(anyDuplicated(name_bases(record)), 0)
})
