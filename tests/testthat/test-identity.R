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
      "organism",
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
      "description",
      "source"
    )
  )

  expect_type(result$amino_acid, "character")
  expect_type(result$domain, "character")
  expect_type(result$sprinzl_pos, "character")
  expect_type(result$nucleotide, "character")
  expect_type(result$region, "character")
  expect_type(result$type, "character")
  expect_type(result$strength, "character")
  expect_type(result$pair_pos, "character")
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
  expect_equal(g3$pair_pos, "70")
  expect_equal(g3$pair_type, "wobble")
  expect_true(g3$universal)
})

test_that("every element names bases that the organism's tRNAs have", {
  absent <- function(organism, file) {
    coords <- read_sprinzl_coords(clover_example(file.path("sprinzl", file)))
    aa <- sub("^tRNA-([A-Za-z]+).*", "\\1", coords$trna_id)
    base <- chartr("T", "U", coords$residue)

    elements <- identity_elements(organism)
    # The bundled tables have no label for G-1 of tRNA-His
    elements <- elements[!elements$sprinzl_pos %in% c(NA, "-1"), ]
    found <- purrr::pmap_lgl(
      elements[c("amino_acid", "sprinzl_pos", "nucleotide")],
      \(amino_acid, sprinzl_pos, nucleotide) {
        at <- aa == amino_acid & coords$sprinzl_label %in% sprinzl_pos
        any(at) && any(matches_base(rep(nucleotide, sum(at)), base[at]))
      }
    )
    paste0(elements$amino_acid, " ", elements$description)[!found]
  }

  expect_equal(
    absent("Escherichia coli", "ecoliK12_global_coords.tsv.gz"),
    character()
  )
  expect_equal(
    absent("Saccharomyces cerevisiae", "sacCer_global_coords.tsv.gz"),
    character()
  )
  expect_equal(
    absent("Homo sapiens", "hg38_global_coords.tsv.gz"),
    character()
  )
})

test_that("every element has a source", {
  for (organism in identity_organisms()) {
    sources <- identity_elements(organism)$source
    expect_match(sources, "Table|Text|doi:")
  }
})

test_that("determinants have the published bases", {
  bases <- function(organism, amino_acid) {
    dets <- identity_elements(organism, amino_acid, type = "determinant")
    dets <- dets[!is.na(dets$sprinzl_pos), ]
    sort(paste0(dets$nucleotide, dets$sprinzl_pos))
  }
  ecoli <- "Escherichia coli"
  yeast <- "Saccharomyces cerevisiae"
  human <- "Homo sapiens"

  expect_setequal(
    bases(ecoli, "Trp"),
    c(
      paste0(c("A", "G", "G", "G", "G"), 1:5),
      paste0(c("C", "C", "C", "C", "U"), 68:72),
      c("A9", "C34", "C35", "A36", "G73")
    )
  )
  expect_contains(bases(ecoli, "Pro"), c("U17a", "G72"))
  expect_contains(bases(ecoli, "Leu"), "A20a")
  # Table 1 prints C10-G25, the study it cites has G10 and C25
  expect_contains(bases(ecoli, "Phe"), c("G10", "C25"))

  # Yeast and human differ
  expect_contains(bases(yeast, "Arg"), "C/U20")
  expect_contains(bases(human, "Arg"), "A20")
  expect_contains(bases(yeast, "Thr"), "A73")
  expect_contains(bases(human, "Thr"), "U73")
  expect_contains(bases(human, "Trp"), c("U5", "G68"))
  expect_setequal(bases(yeast, "His"), c("G-1", "G34", "U35", "A73"))
})

test_that("universal elements are those of Table 4", {
  dets <- identity_elements("Saccharomyces cerevisiae", type = "determinant")
  dets <- dets[dets$universal & !is.na(dets$sprinzl_pos), ]
  by_aa <- split(dets$sprinzl_pos, dets$amino_acid)
  expect_setequal(by_aa$Cys, c("34", "35", "36", "73"))
  expect_setequal(by_aa$Ala, c("3", "70"))
  expect_null(by_aa$Asp)
})

test_that("initiator tRNA has its own determinants", {
  elongator <- identity_elements("Escherichia coli", "Met", "determinant")
  initiator <- identity_elements("Escherichia coli", "fMet", "determinant")
  expect_contains(elongator$sprinzl_pos, c("4", "69"))
  expect_contains(initiator$sprinzl_pos, c("2", "71", "32"))
  expect_length(intersect(c("2", "71", "32"), elongator$sprinzl_pos), 0)
})

test_that("identity_elements says when nothing is published", {
  expect_snapshot(
    result <- identity_elements("Homo sapiens", c("Gln", "Ala"), "determinant")
  )
  expect_equal(unique(result$amino_acid), "Ala")
})

test_that("identity_elements errors for unsupported organism", {
  expect_snapshot(
    identity_elements("Mus musculus"),
    error = TRUE
  )
})

test_that("all 20 amino acids have Bacteria determinants", {
  result <- identity_elements(
    "Escherichia coli",
    type = "determinant"
  )
  aa_list <- sort(unique(result$amino_acid))
  expect_length(setdiff(aa_list, "fMet"), 20)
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
  expect_contains(mapped_sprinzl, c("3", "70"))
  expect_length(intersect(c("-1", "20"), mapped_sprinzl), 0)
})

test_that("map_identity_to_trna keeps only elements the tRNA has", {
  elements <- dplyr::tibble(
    amino_acid = "Arg",
    sprinzl_pos = c("3", "70", "20a", "20a", "36", NA),
    nucleotide = c("C", "G", "C", "U", "A/G", NA),
    pair_pos = c("70", "3", NA, NA, NA, NA),
    description = c("C3-G70", "C3-G70", "C20a", "U20a", "A/G36", "long arm")
  )
  mock_coords <- dplyr::tibble(
    trna_id = "tRNA-Arg-TCG",
    pos = 1:4,
    sprinzl_label = c("3", "20a", "36", "70"),
    residue = c("C", "T", "G", "A")
  )

  # 3 matches but its partner 70 doesn't, and U20a is the C20a alternative
  expect_snapshot(
    result <- map_identity_to_trna(elements, mock_coords, "tRNA-Arg-TCG")
  )
  expect_equal(result$sprinzl_pos, c("20a", "36"))
  expect_equal(result$nucleotide, c("U", "A/G"))
  expect_equal(result$pos, 2:3)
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

test_that("plot_identity_structure outlines initiator and Ile2 tRNAs", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  for (trna in c("tRNA-fMet-CAT", "tRNA-Ile2-CAT")) {
    svg <- suppressMessages(
      plot_identity_structure(trna, "Escherichia coli", coords)
    )
    expect_match(paste(readLines(svg), collapse = ""), "#E41A1C")
  }
})

test_that("plot_identity_structure draws a tRNA without known elements", {
  coords <- read_sprinzl_coords(
    clover_example("sprinzl/hg38_global_coords.tsv.gz")
  )
  svg <- suppressMessages(
    plot_identity_structure("tRNA-Gln-CTG", "Homo sapiens", coords)
  )
  expect_no_match(paste(readLines(svg), collapse = ""), "#E41A1C")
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
    clover_example("sprinzl/sacCer_mito_global_coords.tsv.gz")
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
