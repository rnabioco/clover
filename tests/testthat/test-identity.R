test_that("identity_organisms returns all 3 organisms", {
  orgs <- identity_organisms()
  expect_type(orgs, "character")
  expect_length(orgs, 3)
  expect_contains(orgs, "Escherichia coli")
  expect_contains(orgs, "Saccharomyces cerevisiae")
  expect_contains(orgs, "Homo sapiens")
})

test_that("identity_elements returns expected columns and types", {
  result <- identity_elements("Escherichia coli")

  expect_s3_class(result, "tbl_df")
  expect_named(
    result,
    c(
      "amino_acid",
      "domain",
      "sprinzl_pos",
      "nucleotide",
      "region",
      "type",
      "strength",
      "pair_pos",
      "pair_type",
      "against_aars",
      "universal",
      "description"
    )
  )

  expect_type(result$amino_acid, "character")
  expect_type(result$domain, "character")
  expect_type(result$sprinzl_pos, "integer")
  expect_type(result$nucleotide, "character")
  expect_type(result$region, "character")
  expect_type(result$type, "character")
  expect_type(result$strength, "character")
  expect_type(result$pair_pos, "integer")
  expect_type(result$pair_type, "character")
  expect_type(result$against_aars, "character")
  expect_type(result$universal, "logical")
  expect_type(result$description, "character")
})

test_that("identity_elements filters by amino_acid", {
  result <- identity_elements("Escherichia coli", amino_acid = "Ala")
  expect_equal(unique(result$amino_acid), "Ala")
  expect_gt(nrow(result), 0)
})

test_that("identity_elements filters by type", {
  dets <- identity_elements("Escherichia coli", type = "determinant")
  expect_equal(unique(dets$type), "determinant")

  antis <- identity_elements("Escherichia coli", type = "antideterminant")
  expect_equal(unique(antis$type), "antideterminant")

  both <- identity_elements("Escherichia coli", type = "both")
  expect_equal(sort(unique(both$type)), c("antideterminant", "determinant"))
})

test_that("Ala G3-U70 wobble pair is present for Bacteria", {
  result <- identity_elements(
    "Escherichia coli",
    amino_acid = "Ala",
    type = "determinant"
  )

  g3 <- result[result$sprinzl_pos == 3 & !is.na(result$sprinzl_pos), ]
  expect_equal(nrow(g3), 1)
  expect_equal(g3$nucleotide, "G")
  expect_equal(g3$pair_pos, 70L)
  expect_equal(g3$pair_type, "wobble")
  expect_true(g3$universal)
})

test_that("determinants name bases that the bundled tRNAs have", {
  absent <- function(organism, file) {
    coords <- read_sprinzl_coords(clover_example(file.path("sprinzl", file)))
    aa <- sub("^(nuc-)?tRNA-([A-Za-z]+).*", "\\2", coords$trna_id)
    aa <- sub("^(f|i)Met$", "Met", aa)
    base <- chartr("T", "U", coords$residue)

    dets <- identity_elements(organism, type = "determinant")
    # The bundled tables have no label for G-1 of tRNA-His
    dets <- dets[!is.na(dets$nucleotide) & dets$sprinzl_pos > 0, ]
    key <- paste(dets$amino_acid, dets$sprinzl_pos)
    known <- key %in% paste(aa, coords$sprinzl_label)
    found <- paste(key, dets$nucleotide) %in%
      paste(aa, coords$sprinzl_label, base)
    paste(key, dets$nucleotide)[known & !found]
  }

  # These match Table 1 of Giege & Eriani (2023), but E. coli has the pair
  # the other way round (#102)
  unsettled <- c("Arg 2 G", "Arg 71 C", "Phe 10 C", "Phe 25 G")
  ecoli <- absent("Escherichia coli", "ecoliK12_global_coords.tsv.gz")
  expect_setequal(ecoli, unsettled)

  yeast <- absent("Saccharomyces cerevisiae", "sacCer_global_coords.tsv.gz")
  expect_equal(yeast, character())
})

test_that("corrected determinants have the published bases", {
  bases <- function(organism, amino_acid, positions) {
    dets <- identity_elements(organism, amino_acid, type = "determinant")
    dets$nucleotide[match(positions, dets$sprinzl_pos)]
  }

  expect_equal(bases("Escherichia coli", "Gln", 10), "G")
  expect_equal(bases("Escherichia coli", "Met", c(2, 71)), c("G", "C"))
  expect_equal(bases("Escherichia coli", "Thr", c(2, 71)), c("C", "G"))
  expect_equal(bases("Escherichia coli", "Trp", c(1, 72, 73)), c("A", "U", "G"))
  expect_equal(bases("Escherichia coli", "Val", 20), "G")

  expect_equal(bases("Homo sapiens", "His", 73), "A")
  expect_equal(bases("Homo sapiens", "Pro", 73), "C")
  expect_equal(bases("Homo sapiens", "Trp", c(1, 72, 73)), c("G", "C", "A"))
  expect_equal(bases("Homo sapiens", "Tyr", c(1, 72)), c("C", "G"))
  # A in human, C or U in yeast
  expect_equal(bases("Homo sapiens", "Arg", 20), NA_character_)
})

test_that("identity_elements errors for unsupported organism", {
  expect_snapshot(
    identity_elements("Mus musculus"),
    error = TRUE
  )
})

test_that("Eukarya organisms return identical elements", {
  sc <- identity_elements("Saccharomyces cerevisiae")
  hs <- identity_elements("Homo sapiens")
  expect_equal(sc, hs)
})

test_that("all 20 amino acids have Bacteria determinants", {
  result <- identity_elements(
    "Escherichia coli",
    type = "determinant"
  )
  aa_list <- sort(unique(result$amino_acid))
  expect_length(aa_list, 20)
})

test_that("map_identity_to_trna converts Sprinzl to seq positions", {
  elements <- identity_elements(
    "Escherichia coli",
    amino_acid = "Ala",
    type = "determinant"
  )

  # Create mock Sprinzl coordinates
  mock_coords <- dplyr::tibble(
    trna_id = "tRNA-Ala-GGC",
    pos = c(1L, 2L, 3L, 68L, 69L, 70L, 71L, 73L),
    sprinzl_label = c("1", "2", "3", "68", "69", "70", "71", "73"),
    global_index = seq_len(8),
    region = "acceptor_stem",
    residue = "N"
  )

  result <- map_identity_to_trna(elements, mock_coords, "tRNA-Ala-GGC")

  expect_s3_class(result, "tbl_df")
  expect_true("pos" %in% names(result))

  # G3-U70 should map; G-1 and G20 should be dropped
  mapped_sprinzl <- result$sprinzl_pos
  expect_true(3L %in% mapped_sprinzl)
  expect_true(70L %in% mapped_sprinzl)
  expect_false(-1L %in% mapped_sprinzl)
})

test_that("find_sprinzl_id matches structure name to Sprinzl ID", {
  mock_coords <- dplyr::tibble(
    trna_id = c(
      "nuc-tRNA-Ala-AGC-1-1",
      "nuc-tRNA-His-GUG-1-1",
      "nuc-tRNA-Phe-GAA-1-1"
    ),
    pos = 1L,
    sprinzl_label = "1",
    global_index = 1L,
    region = "acceptor_stem",
    residue = "G"
  )

  expect_equal(
    find_sprinzl_id("tRNA-Ala-AGC", mock_coords),
    "nuc-tRNA-Ala-AGC-1-1"
  )
  # T->U conversion
  expect_equal(
    find_sprinzl_id("tRNA-His-GTG", mock_coords),
    "nuc-tRNA-His-GUG-1-1"
  )
  expect_null(find_sprinzl_id("tRNA-Xxx-ZZZ", mock_coords))
})

test_that("find_sprinzl_id works without the nuc- prefix", {
  mock_coords <- dplyr::tibble(
    trna_id = c(
      "mito-tRNA-Ala-AGC",
      "tRNA-Ala-AGC-2-1",
      "tRNA-Ala-AGC-1-1",
      "tRNA-Arg-UCU"
    )
  )

  expect_equal(find_sprinzl_id("tRNA-Ala-AGC", mock_coords), "tRNA-Ala-AGC-1-1")
  # No gene-copy suffix, as in the phage tables
  expect_equal(find_sprinzl_id("tRNA-Arg-TCT", mock_coords), "tRNA-Arg-UCU")
  # Mitochondrial tRNAs are not a match for a nuclear structure
  expect_null(find_sprinzl_id("tRNA-Ala-AGC", mock_coords[1, ]))
})

test_that("every bundled structure resolves in its Sprinzl table", {
  unresolved <- function(organism, file, strip = "^$") {
    coords <- read_sprinzl_coords(clover_example(file.path("sprinzl", file)))
    coords$trna_id <- sub(strip, "", coords$trna_id)
    trnas <- structure_trnas(organism)
    expect_gt(length(trnas), 0)
    trnas[vapply(trnas, \(x) is.null(find_sprinzl_id(x, coords)), logical(1))]
  }

  ecoli <- "ecoliK12_global_coords.tsv.gz"
  t4 <- "phageT4_global_coords.tsv.gz"
  yeast <- "sacCer_global_coords.tsv.gz"
  expect_length(unresolved("Escherichia coli", ecoli), 0)
  expect_length(unresolved("T4 phage", t4), 0)
  expect_length(unresolved("Saccharomyces cerevisiae", yeast), 0)
  expect_length(unresolved("Saccharomyces cerevisiae", yeast, "^nuc-"), 0)
})

test_that("plot_identity_structure finds E. coli tRNAs", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  svg <- plot_identity_structure("tRNA-Glu-TTC", "Escherichia coli", coords)
  expect_match(svg, "\\.svg$")
  expect_gt(file.size(svg), 0)
})

test_that("plot_identity_structure produces SVG file", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  )
  svg <- plot_identity_structure(
    "tRNA-Ala-AGC",
    "Saccharomyces cerevisiae",
    coords
  )
  expect_true(file.exists(svg))
  expect_match(svg, "\\.svg$")
})

test_that("plot_identity_panel produces combined SVG", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  )
  svg <- plot_identity_panel(
    c("tRNA-Ala-AGC", "tRNA-Asp-GTC"),
    "Saccharomyces cerevisiae",
    coords
  )
  expect_true(file.exists(svg))
  content <- readLines(svg)
  # Should contain amino acid labels
  expect_true(any(grepl("Ala", content)))
  expect_true(any(grepl("Asp", content)))
})

test_that("map_identity_to_trna errors for missing tRNA", {
  elements <- identity_elements("Escherichia coli", amino_acid = "Ala")
  mock_coords <- dplyr::tibble(
    trna_id = "other-tRNA",
    pos = 1L,
    sprinzl_label = "1",
    global_index = 1L,
    region = "acceptor_stem",
    residue = "G"
  )

  expect_snapshot(
    map_identity_to_trna(elements, mock_coords, "tRNA-Ala-GGC"),
    error = TRUE
  )
})

test_that("find_sprinzl_id keeps nuclear and mitochondrial tRNAs apart", {
  nuclear <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  )["trna_id"]
  mito <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_mito_draft_global_coords.tsv.gz")
  )["trna_id"]
  both <- rbind(mito, nuclear)

  expect_equal(find_sprinzl_id("tRNA-Phe-GAA", both), "tRNA-Phe-GAA-1-1")
  expect_equal(find_sprinzl_id("mito-tRNA-Phe-GAA", both), "mito-tRNA-Phe-GAA")
  expect_null(find_sprinzl_id("tRNA-Phe-GAA", mito))
  expect_null(find_sprinzl_id("mito-tRNA-Phe-GAA", nuclear))
})

test_that("find_sprinzl_id accepts tables that spell anticodons with T", {
  ids <- c("mito-tRNA-Ala-TGC", "tRNA-Ala-TGC-1-1", "tRNA-Arg-TCT")
  mock_coords <- dplyr::tibble(trna_id = ids)

  expect_equal(find_sprinzl_id("tRNA-Ala-TGC", mock_coords), ids[2])
  expect_equal(find_sprinzl_id("tRNA-Ala-UGC", mock_coords), ids[2])
  expect_equal(find_sprinzl_id("tRNA-Arg-TCT", mock_coords), ids[3])
  expect_equal(find_sprinzl_id("mito-tRNA-Ala-UGC", mock_coords), ids[1])
})

test_that("the legend of a panel is below all other text", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/sacCer_global_coords.tsv.gz")
  )
  trnas <- utils::head(structure_trnas("Saccharomyces cerevisiae"), 4)
  svg <- suppressMessages(plot_identity_panel(
    trnas,
    "Saccharomyces cerevisiae",
    coords,
    source_note = "none"
  ))
  doc <- xml2::xml_ns_strip(xml2::read_xml(svg))
  height <- as.numeric(strsplit(xml2::xml_attr(doc, "viewBox"), " ")[[1]][4])
  legend <- xml2::xml_find_all(doc, "./g[last()]/text")
  expect_equal(xml2::xml_text(legend), c("strong", "weak"))

  # Each drawing's height, below its label, ends above the legend's letters
  bottoms <- vapply(
    trnas,
    function(trna) {
      one <- suppressMessages(plot_identity_structure(
        trna,
        "Saccharomyces cerevisiae",
        coords,
        position_markers = FALSE,
        source_note = "none"
      ))
      box <- xml2::xml_attr(xml2::read_xml(one), "viewBox")
      as.numeric(strsplit(box, " ")[[1]][4]) + 16
    },
    numeric(1)
  )
  top <- min(as.numeric(xml2::xml_attr(legend, "y"))) - 9
  expect_lte(max(bottoms), top)
  expect_lte(max(as.numeric(xml2::xml_attr(legend, "y"))), height)
})
