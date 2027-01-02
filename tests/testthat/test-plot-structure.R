test_that("structure_organisms returns character vector", {
  result <- structure_organisms()
  expect_type(result, "character")
})

test_that("structure_trnas errors for unknown organism", {
  expect_snapshot(
    structure_trnas("Nonexistent organism"),
    error = TRUE
  )
})

test_that("plot_tRNA_structure errors for unknown organism", {
  expect_snapshot(
    plot_tRNA_structure("tRNA-Ala-GGC", "Nonexistent organism"),
    error = TRUE
  )
})

test_that("plot_tRNA_structure errors for unknown tRNA", {
  skip_if(
    length(structure_organisms()) == 0,
    "No bundled structure SVGs"
  )
  org <- structure_organisms()[1]
  expect_snapshot(
    plot_tRNA_structure("tRNA-Fake-XXX", org),
    error = TRUE
  )
})

test_that("default_mod_palette returns named character vector", {
  pal <- default_mod_palette()
  expect_type(pal, "character")
  expect_true(length(pal) > 0)
  expect_true(all(nchar(names(pal)) > 0))
})

test_that("add_mod_circles annotates SVG with circles", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">',
    '<text x="10" y="10">A</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(pos = 1L, base = "A", x = 10, y = 10)
  mods <- dplyr::tibble(pos = 1L, mod1 = "m1A")
  palette <- c(m1A = "#E41A1C")

  result <- add_mod_circles(doc, nucs, mods, palette)
  circles <- xml2::xml_find_all(result, ".//*[local-name()='circle']")
  expect_length(circles, 1)
})

test_that("add_linkage_arcs annotates SVG with paths", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200">',
    '<text x="10" y="10">A</text>',
    '<text x="50" y="50">G</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(
    pos = c(1L, 2L),
    base = c("A", "G"),
    x = c(10, 50),
    y = c(10, 50)
  )
  linkages <- dplyr::tibble(pos1 = 1L, pos2 = 2L, value = 1.5)
  palette <- c("#0072B2", "#D55E00")

  result <- add_linkage_arcs(doc, nucs, linkages, palette)
  paths <- xml2::xml_find_all(result, ".//*[local-name()='path']")
  expect_length(paths, 1)
})

test_that("plot_tRNA_structure auto-renames log_odds_ratio to value", {
  skip_if(
    length(structure_organisms()) == 0,
    "No bundled structure data"
  )
  org <- structure_organisms()[1]
  trna <- structure_trnas(org)[1]
  linkages <- dplyr::tibble(
    pos1 = 1L,
    pos2 = 10L,
    log_odds_ratio = 1.5
  )
  svg <- plot_tRNA_structure(trna, org, linkages = linkages)
  expect_true(file.exists(svg))
})

test_that("assign_arc_lanes assigns different lanes for overlapping arcs", {
  # Two arcs with similar angular spans should get different lanes
  arcs_info <- data.frame(
    arc_idx = 1:2,
    angle1 = c(0, 0.1),
    angle2 = c(1, 0.9)
  )
  lanes <- assign_arc_lanes(arcs_info)
  expect_length(lanes, 2)
  expect_false(lanes[1] == lanes[2])
})

test_that("assign_arc_lanes assigns same lane for non-overlapping arcs", {
  arcs_info <- data.frame(
    arc_idx = 1:2,
    angle1 = c(0, 2),
    angle2 = c(0.5, 2.5)
  )
  lanes <- assign_arc_lanes(arcs_info)
  expect_equal(lanes[1], lanes[2])
})

test_that("assign_arc_lanes handles empty input", {
  arcs_info <- data.frame(
    arc_idx = integer(),
    angle1 = numeric(),
    angle2 = numeric()
  )
  lanes <- assign_arc_lanes(arcs_info)
  expect_length(lanes, 0)
})

test_that("arc_stroke_width returns values in [1.0, 3.0]", {
  expect_equal(arc_stroke_width(0, c(0, 10)), 1.0)
  expect_equal(arc_stroke_width(10, c(0, 10)), 3.0)
  expect_equal(arc_stroke_width(5, c(0, 10)), 2.0)
})

test_that("arc_stroke_width handles equal range", {
  sw <- arc_stroke_width(5, c(5, 5))
  expect_equal(sw, 2.0)
})

test_that("add_linkage_arcs with bidirectional values produces paths", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200">',
    '<text x="10" y="10">A</text>',
    '<text x="50" y="50">G</text>',
    '<text x="90" y="10">C</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(
    pos = c(1L, 2L, 3L),
    base = c("A", "G", "C"),
    x = c(10, 50, 90),
    y = c(10, 50, 10)
  )
  linkages <- dplyr::tibble(
    pos1 = c(1L, 1L),
    pos2 = c(2L, 3L),
    value = c(-1.5, 2.0)
  )
  palette <- c("#0072B2", "#D55E00")

  result <- add_linkage_arcs(doc, nucs, linkages, palette)
  paths <- xml2::xml_find_all(result, ".//*[local-name()='path']")
  expect_length(paths, 2)

  # First arc (negative value) should use palette[1]
  expect_equal(xml2::xml_attr(paths[[1]], "stroke"), "#0072B2")
  # Second arc (positive value) should use palette[2]
  expect_equal(xml2::xml_attr(paths[[2]], "stroke"), "#D55E00")
})

test_that("structure_to_png converts SVG to PNG", {
  skip_if_not_installed("rsvg")
  skip_if(
    length(structure_organisms()) == 0,
    "No bundled structure SVGs"
  )

  org <- structure_organisms()[1]
  trna <- structure_trnas(org)[1]
  svg <- plot_tRNA_structure(trna, org)

  png <- structure_to_png(svg)
  expect_true(file.exists(png))
  expect_match(png, "\\.png$")
  expect_gt(file.info(png)$size, 0)
})

test_that("structure_to_png errors for missing file", {
  skip_if_not_installed("rsvg")
  expect_snapshot(
    structure_to_png("nonexistent.svg"),
    error = TRUE
  )
})

test_that("add_linkage_arcs skips missing positions", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">',
    '<text x="10" y="10">A</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(pos = 1L, base = "A", x = 10, y = 10)
  linkages <- dplyr::tibble(pos1 = 1L, pos2 = 99L)
  palette <- c("#0072B2", "#D55E00")

  result <- add_linkage_arcs(doc, nucs, linkages, palette)
  paths <- xml2::xml_find_all(result, ".//*[local-name()='path']")
  expect_length(paths, 0)
})

test_that("add_end_labels adds amino acid label and line", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">',
    '<text x="10" y="10">G</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(pos = 1L, base = "G", x = 10, y = 10)
  metadata <- list(trna_name = "tRNA-Glu-TTC")

  result <- add_end_labels(doc, nucs, metadata)
  group <- xml2::xml_find_first(result, ".//*[@id='clover-end-labels']")
  expect_false(is.na(group))

  lines <- xml2::xml_find_all(group, ".//*[local-name()='line']")
  expect_length(lines, 1)

  texts <- xml2::xml_find_all(group, ".//*[local-name()='text']")
  expect_length(texts, 1)
  expect_equal(xml2::xml_text(texts[[1]]), "Glu")
})

test_that("add_position_markers adds markers every 10 nt", {
  svg_text <- paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200">',
    '<text x="10" y="10">A</text>',
    '</svg>'
  )
  doc <- xml2::read_xml(svg_text)
  nucs <- data.frame(
    pos = 1:25,
    base = rep("A", 25),
    x = seq(10, 250, by = 10),
    y = rep(50, 25)
  )

  result <- add_position_markers(doc, nucs)
  group <- xml2::xml_find_first(result, ".//*[@id='clover-position-markers']")
  expect_false(is.na(group))

  texts <- xml2::xml_find_all(group, ".//*[local-name()='text']")
  expect_length(texts, 2)
  expect_equal(xml2::xml_text(texts[[1]]), "10")
  expect_equal(xml2::xml_text(texts[[2]]), "20")
})

test_that("structure_html returns html class", {
  skip_if_not_installed("htmltools")
  svg_file <- withr::local_tempfile(fileext = ".svg")
  writeLines(
    '<svg xmlns="http://www.w3.org/2000/svg"><text>A</text></svg>',
    svg_file
  )

  result <- structure_html(svg_file)
  expect_s3_class(result, "html")
  expect_match(as.character(result), "text-align: center")
})

test_that("structure_html errors on missing file", {
  skip_if_not_installed("htmltools")
  expect_snapshot(
    structure_html("nonexistent.svg"),
    error = TRUE
  )
})

test_that("plot_tRNA_structure respects position_markers = FALSE", {
  skip_if(
    length(structure_organisms()) == 0,
    "No bundled structure SVGs"
  )

  org <- structure_organisms()[1]
  trna <- structure_trnas(org)[1]

  svg_path <- plot_tRNA_structure(trna, org, position_markers = FALSE)
  doc <- xml2::read_xml(svg_path)
  markers <- xml2::xml_find_first(doc, ".//*[@id='clover-position-markers']")
  expect_true(is.na(markers))

  # End labels should still be present
  end_labels <- xml2::xml_find_first(doc, ".//*[@id='clover-end-labels']")
  expect_false(is.na(end_labels))
})

test_that("plot_tRNA_diff marks the deleted position and updates the legend", {
  ecoli <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  t4 <- read_sprinzl_coords(
    clover_example("sprinzl/phageT4_global_coords.tsv.gz")
  )

  svg_path <- plot_tRNA_diff(
    "tRNA-Gly-TCC",
    "Escherichia coli",
    reference_coords = ecoli,
    reference_id = "tRNA-Gly-UCC-1-1",
    query_coords = t4,
    query_id = "tRNA-Gly-UCC"
  )
  doc <- xml2::read_xml(svg_path)

  circles <- xml2::xml_find_all(doc, ".//*[@id='clover-diff']/*")
  strokes <- xml2::xml_attr(circles, "stroke")
  expect_equal(sum(strokes == "#999999"), 1)
  expect_equal(sum(strokes == "#D55E00"), 12)

  legend <- xml2::xml_text(
    xml2::xml_find_all(doc, ".//*[@id='clover-legend']/*")
  )
  expect_contains(legend, c("Absent in query (1)", "Different base (12)"))
})

test_that("add_position_markers can mark Sprinzl labels instead of indices", {
  nucs <- data.frame(
    pos = 1:12,
    base = "A",
    x = seq(0, 110, by = 10),
    y = 0
  )
  labels <- c(as.character(1:9), "9a", "10", "11")
  doc <- xml2::read_xml("<svg xmlns='http://www.w3.org/2000/svg'></svg>")

  doc <- add_position_markers(doc, nucs, labels = labels)
  markers <- xml2::xml_find_all(doc, ".//*[@id='clover-position-markers']/*")

  expect_equal(xml2::xml_text(markers), "10")
  marker_x <- as.numeric(xml2::xml_attr(markers, "x"))
  expect_lt(abs(marker_x - (nucs$x[11] + nuc_x_offset)), 10.1)
  expect_gt(abs(marker_x - (nucs$x[10] + nuc_x_offset)), 0)
})

test_that("plot_tRNA_diff marks Sprinzl positions and names insertions by label", {
  ecoli <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  t4 <- read_sprinzl_coords(
    clover_example("sprinzl/phageT4_global_coords.tsv.gz")
  )
  # Reverse roles so the E. coli 20a base is an insertion in the query
  doc <- xml2::read_xml(
    plot_tRNA_diff(
      "tRNA-Gly-TCC",
      "T4 phage",
      reference_coords = t4,
      reference_id = "tRNA-Gly-UCC",
      query_coords = ecoli,
      query_id = "tRNA-Gly-UCC-1-1"
    )
  )

  legend <- xml2::xml_text(
    xml2::xml_find_all(doc, ".//*[@id='clover-legend']/*")
  )
  expect_contains(legend, "+U (20a) after 20")
})

test_that("plot_tRNA_diff carries query modifications onto the reference", {
  ecoli <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  t4 <- read_sprinzl_coords(
    clover_example("sprinzl/phageT4_global_coords.tsv.gz")
  )
  diff <- diff_sprinzl(ecoli, "tRNA-Gly-UCC-1-1", t4, "tRNA-Gly-UCC")
  matched <- diff$reference[!is.na(diff$reference$query_pos), ]
  mods <- tibble::tibble(
    ref = "phage-tRNA-Gly-TCC",
    pos = matched$query_pos[c(3, 10)],
    mod1 = c("m1A", "D")
  )

  doc <- xml2::read_xml(
    plot_tRNA_diff(
      "tRNA-Gly-TCC",
      "Escherichia coli",
      reference_coords = ecoli,
      reference_id = "tRNA-Gly-UCC-1-1",
      query_coords = t4,
      query_id = "tRNA-Gly-UCC",
      modifications = mods
    )
  )

  expect_length(xml2::xml_find_all(doc, ".//*[@id='clover-mod-legend']"), 1)
  expect_length(xml2::xml_find_all(doc, ".//*[@id='clover-legend']"), 1)
  mod_text <- xml2::xml_text(
    xml2::xml_find_all(doc, ".//*[@id='clover-mod-legend']/*")
  )
  expect_contains(mod_text, c("m1A", "D"))
})

test_that("plot_tRNA_diff errors when the reference does not match", {
  ecoli <- read_sprinzl_coords(
    clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
  )
  expect_snapshot(
    plot_tRNA_diff(
      "tRNA-Gly-TCC",
      "Escherichia coli",
      reference_coords = ecoli,
      reference_id = "tRNA-Gly-GCC-1-1",
      query_coords = ecoli,
      query_id = "tRNA-Gly-UCC-1-1"
    ),
    error = TRUE
  )
})

read_drawn_bases <- function(trna, organism) {
  path <- file.path(structure_org_dir(organism), paste0(trna, ".json"))
  nucs <- jsonlite::fromJSON(path)$nucleotides
  nucs$base <- chartr("T", "U", nucs$base)
  nucs
}

read_drawn_copy <- function(trna, coords) {
  rows <- coords[coords$trna_id == find_sprinzl_id(trna, coords), ]
  rows$base <- chartr("T", "U", toupper(rows$residue))
  rows[order(rows$pos), ]
}

eukaryote_tables <- c(
  "Homo sapiens" = "sprinzl/hg38_global_coords.tsv.gz",
  "Saccharomyces cerevisiae" = "sprinzl/sacCer_global_coords.tsv.gz"
)

test_that("human and yeast drawings have the sequences of their tables", {
  skip_if_not_installed("jsonlite")

  for (organism in names(eukaryote_tables)) {
    coords <- read_sprinzl_coords(clover_example(eukaryote_tables[[organism]]))
    trnas <- structure_trnas(organism)
    drawn <- vapply(
      trnas,
      \(x) paste(read_drawn_bases(x, organism)$base, collapse = ""),
      character(1)
    )
    expected <- vapply(
      trnas,
      \(x) paste(read_drawn_copy(x, coords)$base, collapse = ""),
      character(1)
    )
    expect_equal(drawn, expected)
  }
})

test_that("marks on human and yeast drawings land on the anticodon", {
  skip_if_not_installed("jsonlite")

  for (organism in names(eukaryote_tables)) {
    coords <- read_sprinzl_coords(clover_example(eukaryote_tables[[organism]]))
    trnas <- structure_trnas(organism)
    marked <- vapply(
      trnas,
      function(trna) {
        copy <- read_drawn_copy(trna, coords)
        pos <- copy$pos[match(c("34", "35", "36"), copy$sprinzl_label)]
        svg <- plot_tRNA_structure(
          trna,
          organism,
          modifications = tibble::tibble(pos = pos, mod1 = "Y"),
          outlines = tibble::tibble(pos = pos, group = "anticodon")
        )
        doc <- xml2::xml_ns_strip(xml2::read_xml(svg))
        letters <- xml2::xml_find_all(doc, "//tspan")
        x <- as.numeric(xml2::xml_attr(letters, "x")) + nuc_x_offset
        y <- as.numeric(xml2::xml_attr(letters, "y")) + nuc_y_offset
        circles <- xml2::xml_find_all(
          doc,
          "//g[@id='clover-modifications' or @id='clover-outlines']/circle"
        )
        bases <- vapply(
          circles,
          function(circle) {
            dx <- x - as.numeric(xml2::xml_attr(circle, "cx"))
            dy <- y - as.numeric(xml2::xml_attr(circle, "cy"))
            on_letter <- which(abs(dx) < 0.02 & abs(dy) < 0.02)
            trimws(xml2::xml_text(letters[on_letter]))
          },
          character(1)
        )
        chartr("U", "T", paste(bases, collapse = ""))
      },
      character(1)
    )
    anticodon <- sub(".*-", "", trnas)
    expect_equal(unname(marked), paste0(anticodon, anticodon))
  }
})

test_that("the amino acid label fits in the picture", {
  skip_if_not_installed("jsonlite")

  svg <- plot_tRNA_structure("tRNA-Ala-AGC", "Homo sapiens")
  root <- xml2::xml_root(xml2::xml_ns_strip(xml2::read_xml(svg)))
  box <- as.numeric(strsplit(xml2::xml_attr(root, "viewBox"), " ")[[1]])
  label <- xml2::xml_find_first(root, ".//g[@id='clover-end-labels']/rect")
  expect_gt(as.numeric(xml2::xml_attr(label, "y")), box[2])
})

test_that("add_mod_circles draws shared positions as slices and unknowns as rings", {
  nucs <- data.frame(pos = 1:3, base = "A", x = c(0, 10, 20), y = 0)
  doc <- xml2::read_xml("<svg xmlns='http://www.w3.org/2000/svg'></svg>")
  mods <- tibble::tibble(
    pos = c(1, 1, 1, 2, 3),
    mod1 = c("m1A", "D", "D", "zzz", "m1A")
  )
  doc <- add_mod_circles(doc, nucs, mods, c(m1A = "#E69F00", D = "#56B4E9"))

  kids <- xml2::xml_children(xml2::xml_find_first(
    doc,
    ".//*[@id='clover-modifications']"
  ))
  expect_equal(xml2::xml_name(kids), c("path", "path", "circle", "circle"))
  expect_equal(xml2::xml_attr(kids[[3]], "fill"), "none")
  expect_equal(xml2::xml_attr(kids[[3]], "stroke-dasharray"), "1,1.2")
})

test_that("plot_tRNA_structure grows the viewBox to fit a long legend", {
  mods <- tibble::tibble(pos = 1:30, mod1 = paste0("mod", 1:30))
  pal <- stats::setNames(rep("#E69F00", 30), mods$mod1)
  doc <- xml2::read_xml(
    plot_tRNA_structure(
      "tRNA-Gly-TCC",
      "Escherichia coli",
      modifications = mods,
      mod_palette = pal,
      source_note = "none"
    )
  )
  vb <- as.numeric(strsplit(xml2::xml_attr(doc, "viewBox"), " ")[[1]])
  expect_gte(vb[2] + vb[4], 20 + 15 + 14 * 30)
})

test_that("check_diff_matches_structure accepts a CCA tail missing from the reference", {
  nucs <- data.frame(pos = 1:6, base = c("G", "C", "G", "C", "C", "A"))
  reference <- tibble::tibble(pos = 1:3, ref_base = c("G", "C", "G"))
  expect_silent(check_diff_matches_structure(reference, nucs[1:6, ], "x", "y"))

  nucs$base[1] <- "A"
  expect_snapshot(
    check_diff_matches_structure(reference, nucs, "x", "y"),
    error = TRUE
  )
})

# Sequence positions of the filled circles in a drawing
drawn_mods <- function(svg, trna, organism) {
  nucs <- jsonlite::fromJSON(
    file.path(structure_org_dir(organism), paste0(trna, ".json"))
  )$nucleotides
  circles <- xml2::xml_find_all(
    xml2::read_xml(svg),
    ".//*[@id='clover-modifications']/*[local-name()='circle']"
  )
  x <- as.numeric(xml2::xml_attr(circles, "cx")) - nuc_x_offset
  y <- as.numeric(xml2::xml_attr(circles, "cy")) - nuc_y_offset
  vapply(
    seq_along(x),
    \(i) as.integer(nucs$pos[which.min((nucs$x - x[i])^2 + (nucs$y - y[i])^2)]),
    integer(1)
  )
}

test_that("modifications of another gene copy move by Sprinzl position", {
  # tRNA-Ala-AGC-11-1 has one base more in the D loop than the drawn 1-1
  mods <- dplyr::tibble(
    ref = "tRNA-Ala-AGC-11-1",
    pos = c(10L, 17L, 34L, 58L),
    mod1 = c("m2G", "D", "I", "m1A")
  )

  expect_snapshot(
    svg <- plot_tRNA_structure(
      "tRNA-Ala-AGC",
      "Homo sapiens",
      modifications = mods
    )
  )

  expect_equal(
    drawn_mods(svg, "tRNA-Ala-AGC", "Homo sapiens"),
    c(10L, 33L, 57L)
  )
})

test_that("modifications of the drawn copy stay where they are", {
  mods <- dplyr::tibble(
    ref = c("tRNA-Phe-GAA-1-1", "tRNA-Phe-GAA-1-3", NA, "my_tRNA"),
    pos = c(10L, 16L, 34L, 58L),
    mod1 = "D"
  )

  expect_no_message(
    svg <- plot_tRNA_structure(
      "tRNA-Phe-GAA",
      "Homo sapiens",
      modifications = mods
    )
  )
  expect_equal(drawn_mods(svg, "tRNA-Phe-GAA", "Homo sapiens"), mods$pos)
})

test_that("modifications that can't be placed on the drawn copy are named", {
  mods <- dplyr::tibble(
    ref = c(
      "tRNA-Ala-AGC-1-1",
      "tRNA-Ala-AGC-99-1",
      "tRNA-Gly-GCC-1-1",
      "mito-tRNA-Ala-TGC"
    ),
    pos = 10L,
    mod1 = "m2G"
  )

  expect_snapshot(
    svg <- plot_tRNA_structure(
      "tRNA-Ala-AGC",
      "Homo sapiens",
      modifications = mods
    )
  )
  expect_equal(drawn_mods(svg, "tRNA-Ala-AGC", "Homo sapiens"), 10L)
})

test_that("mitochondrial modifications are never drawn on a nuclear tRNA", {
  mods <- dplyr::tibble(
    ref = c(
      "mt-tRNA-Ala-TGC-1-1",
      "mt-Ala-TGC",
      "mito-hg38-Ala-TGC",
      "tRNA-Ala-TGC-1-1"
    ),
    pos = c(9L, 10L, 16L, 26L),
    mod1 = "m1A"
  )
  expect_message(
    svg <- plot_tRNA_structure(
      "tRNA-Ala-TGC",
      "Homo sapiens",
      modifications = mods
    ),
    "Skipped 3 modifications of 3 other"
  )
  expect_equal(drawn_mods(svg, "tRNA-Ala-TGC", "Homo sapiens"), 26L)
})
