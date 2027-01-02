# tRNA secondary structure SVG visualization -----------------------------------

#' List organisms with bundled tRNA structure SVGs
#'
#' Returns the names of organisms for which tRNA cloverleaf structure
#' SVGs are bundled with the package. These organisms can be used
#' with [plot_tRNA_structure()].
#'
#' @return A character vector of organism names.
#'
#' @export
#'
#' @examples
#' structure_organisms()
structure_organisms <- function() {
  structures_dir <- system.file(
    "extdata",
    "structures",
    package = "clover"
  )
  if (structures_dir == "") {
    return(character(0))
  }
  dirs <- list.dirs(structures_dir, recursive = FALSE, full.names = FALSE)
  gsub("_", " ", dirs)
}

#' List available tRNA structures for an organism
#'
#' Returns the names of tRNAs for which cloverleaf structure SVGs
#' are bundled with the package for the given organism.
#'
#' @param organism Character string specifying the organism name
#'   (e.g., `"Escherichia coli"`). Use [structure_organisms()] to
#'   list available organisms.
#'
#' @return A character vector of tRNA names.
#'
#' @export
#'
#' @examples
#' structure_trnas("Escherichia coli")
structure_trnas <- function(organism) {
  org_dir <- structure_org_dir(organism)
  svg_files <- list.files(org_dir, pattern = "\\.svg$")
  tools::file_path_sans_ext(svg_files)
}

#' Plot tRNA secondary structure with modifications and linkages
#'
#' Reads a bundled tRNA cloverleaf SVG and overlays modification
#' highlights, outline circles, and circuit linkage arcs.
#' Modifications are shown as colored filled circles behind
#' nucleotide letters; outlines are shown as colored circle borders;
#' linkages are drawn as Bezier curve arcs between position pairs.
#'
#' @param trna Character string identifying the tRNA
#'   (e.g., `"tRNA-Ala-GGC"`). Use [structure_trnas()] to list
#'   available tRNAs.
#' @param organism Character string specifying the organism name
#'   (e.g., `"Escherichia coli"`).
#' @param modifications A tibble with columns `pos` (1-based
#'   position in the tRNA sequence) and `mod1` (short modification
#'   name, e.g., `"m1A"`). Output of [modomics_mods()] works
#'   directly. If it has a `ref` column with tRNA names, see "Gene copies".
#' @param outlines A tibble with columns `pos` (1-based position)
#'   and `group` (category name for palette lookup). Draws circle
#'   outlines (stroke only, no fill) around each nucleotide.
#' @param linkages A tibble with columns `pos1`, `pos2`, and
#'   optionally `value` (e.g., log odds ratio) for coloring arcs.
#'   If a `log_odds_ratio` column is present and `value` is not, it
#'   is automatically used as `value`, so output of
#'   [clean_odds_ratios()] or [filter_linkages()] works directly.
#' @param output Path for the output SVG file. If `NULL` (default),
#'   writes to a temporary file.
#' @param mod_palette Named character vector of colors keyed by
#'   modification short name. If `NULL`, uses a default palette.
#' @param outline_palette Named character vector of colors keyed by
#'   outline group name. If `NULL`, uses `"#333333"` for all.
#' @param text_colors A tibble with columns `pos` (1-based position)
#'   and `color` (hex color string). Changes the nucleotide letter
#'   color at specified positions. Unspecified positions keep the
#'   default color.
#' @param position_markers Logical; if `TRUE` (default), draw
#'   small grey position numbers every 10 nucleotides around the
#'   cloverleaf to help orient readers.
#' @param linkage_palette Character vector of length 2 giving the
#'   colors for negative (exclusive) and positive (co-occurring)
#'   linkage values. Default `c("#0072B2", "#D55E00")` (blue for
#'   exclusive, vermillion for co-occurring). Stroke width encodes
#'   the magnitude of the value.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Gene copies:
#' A drawing shows one gene copy, such as human tRNA-Ala-AGC-1-1, and another
#' copy can have more or fewer bases. When `modifications` has a `ref` column,
#' clover moves each modification of another copy to the base with the same
#' Sprinzl position on the drawing, and says so in a message. It skips the
#' modifications of other tRNAs, such as tRNA-Phe-GAA. It also leaves out, and
#' names, a modification when:
#'
#' - clover has no Sprinzl positions for that gene copy.
#' - the drawing has no base at that Sprinzl position, or a different base.
#'
#' Rows whose `ref` is `NA`, and names that don't look like tRNA-Ala-AGC, are
#' drawn at `pos` as given.
#'
#' @section Data shown:
#' A drawing that comes with clover. The marks on it are the tables you give:
#' known modifications from MODOMICS, or odds ratios of modification calls. It
#' starts from the `odds_ratios_filtered` files of the pipeline. See [What
#' clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return The path to the annotated SVG file (invisibly).
#'
#' @export
#'
#' @examples
#' \donttest{
#' plot_tRNA_structure("tRNA-Glu-TTC", "Escherichia coli")
#' }
plot_tRNA_structure <- function(
  trna,
  organism,
  modifications = NULL,
  outlines = NULL,
  linkages = NULL,
  output = NULL,
  mod_palette = NULL,
  outline_palette = NULL,
  text_colors = NULL,
  position_markers = TRUE,
  linkage_palette = c("#0072B2", "#D55E00"),
  show_left_out = TRUE,
  source_note = NULL
) {
  rlang::check_installed("jsonlite", reason = "to read structure metadata.")

  shown <- c(
    if (NROW(modifications) > 0) name_mods(modifications),
    if (NROW(outlines) > 0) find_entry(outlines)$type,
    if (NROW(linkages) > 0) describe_source(linkages, label = "links")
  )
  source <- source_line(
    c(shown %||% "cloverleaf structure", trna, organism),
    details = c(
      if (NROW(modifications) > 0) "Filled circles: modifications",
      if (NROW(linkages) > 0) {
        "Arcs: positions linked on the same read, wider for a stronger link"
      }
    ),
    data = linkages,
    source_note = source_note,
    width = drawing_note_width
  )

  # What a caller, such as plot_identity_structure(), already reported
  reported <- get_left_out(outlines)
  if (NROW(outlines) == 0) {
    outlines <- NULL
  }

  org_dir <- structure_org_dir(organism)

  svg_path <- file.path(org_dir, paste0(trna, ".svg"))
  json_path <- file.path(org_dir, paste0(trna, ".json"))

  if (!file.exists(svg_path)) {
    cli::cli_abort(c(
      "No structure SVG found for {.val {trna}}.",
      "i" = "Use {.fn structure_trnas} to list available tRNAs."
    ))
  }
  if (!file.exists(json_path)) {
    cli::cli_abort(
      "No position metadata found for {.val {trna}}."
    )
  }

  # Load base SVG and metadata
  svg_doc <- xml2::read_xml(svg_path)
  metadata <- jsonlite::fromJSON(json_path, simplifyVector = TRUE)
  nucs <- metadata$nucleotides

  if (!is.null(modifications)) {
    # A caller, such as plot_tRNA_diff(), reports what it left out itself
    modifications <- set_left_out(modifications, NULL)
  }
  modifications <- place_mods_on_copy(modifications, nucs, trna, organism)
  mods_left_out <- get_left_out(modifications)
  if (NROW(modifications) == 0) {
    modifications <- NULL
  }

  # Make SVG responsive: add viewBox from width/height, then remove fixed dims
  root <- xml2::xml_root(svg_doc)
  w <- xml2::xml_attr(root, "width")
  h <- xml2::xml_attr(root, "height")
  if (!is.na(w) && !is.na(h) && is.na(xml2::xml_attr(root, "viewBox"))) {
    xml2::xml_set_attr(root, "viewBox", paste("0 0", w, h))
  }
  xml2::xml_set_attr(root, "width", NULL)
  xml2::xml_set_attr(root, "height", NULL)

  if (is.null(output)) {
    output <- tempfile(fileext = ".svg")
  }

  # Restyle base SVG: black nucleotide text, grey base-pair lines
  svg_doc <- restyle_base_svg(svg_doc)

  # Add 3' amino acid label
  svg_doc <- add_end_labels(svg_doc, nucs, metadata)

  # Add position markers every 10 nt
  if (position_markers) {
    svg_doc <- add_position_markers(svg_doc, nucs)
  }

  # Add modification highlights (filled circles behind text)
  if (!is.null(modifications)) {
    if (is.null(mod_palette)) {
      mod_palette <- default_mod_palette()
    }
    svg_doc <- add_mod_circles(svg_doc, nucs, modifications, mod_palette)
  }

  # Add outline circles (stroke-only circles on top of fills, behind text)
  if (!is.null(outlines)) {
    svg_doc <- add_outline_circles(
      svg_doc,
      nucs,
      outlines,
      outline_palette
    )
  }

  # Recolor nucleotide text at specified positions
  if (!is.null(text_colors)) {
    svg_doc <- recolor_text(svg_doc, nucs, text_colors)
  }

  # Add linkage arcs
  if (!is.null(linkages)) {
    if (
      "log_odds_ratio" %in% names(linkages) && !"value" %in% names(linkages)
    ) {
      linkages <- dplyr::rename(linkages, "value" = "log_odds_ratio")
    }
    svg_doc <- add_linkage_arcs(svg_doc, nucs, linkages, linkage_palette)
  }

  # Add legend
  if (!is.null(modifications) || !is.null(outlines) || !is.null(linkages)) {
    svg_doc <- add_structure_legend(
      svg_doc,
      metadata,
      modifications,
      mod_palette,
      outlines,
      outline_palette,
      linkages,
      linkage_palette
    )
  }

  left_out <- find_undrawn(
    nucs,
    trna,
    modifications = modifications,
    outlines = outlines,
    linkages = linkages,
    text_colors = text_colors
  )
  left_out <- dplyr::bind_rows(mods_left_out, left_out)
  inform_left_out(left_out)
  left_out <- dplyr::bind_rows(reported, left_out)
  svg_doc <- add_structure_note(svg_doc, source, left_out, show_left_out)

  xml2::write_xml(svg_doc, output)

  invisible(output)
}

#' Convert a tRNA structure SVG to PNG
#'
#' Renders an SVG file (typically produced by [plot_tRNA_structure()])
#' to a PNG bitmap. Requires the
#' \href{https://cran.r-project.org/package=rsvg}{rsvg} package.
#'
#' @param svg_path Path to an SVG file, typically the return value of
#'   [plot_tRNA_structure()].
#' @param output Path for the output PNG file. If `NULL` (default),
#'   replaces the `.svg` extension with `.png`.
#' @param width Width of the output PNG in pixels. If `NULL`
#'   (default), uses the intrinsic SVG width.
#' @param height Height of the output PNG in pixels. If `NULL`
#'   (default), uses the intrinsic SVG height.
#'
#' @return The path to the PNG file (invisibly).
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("rsvg", quietly = TRUE)) {
#'   svg <- plot_tRNA_structure("tRNA-Glu-TTC", "Escherichia coli")
#'   structure_to_png(svg)
#' }
#' }
structure_to_png <- function(
  svg_path,
  output = NULL,
  width = NULL,
  height = NULL
) {
  rlang::check_installed("rsvg", reason = "to convert SVG to PNG.")

  if (!file.exists(svg_path)) {
    cli::cli_abort("SVG file not found: {.path {svg_path}}.")
  }

  if (is.null(output)) {
    output <- sub("\\.svg$", ".png", svg_path, ignore.case = TRUE)
    if (output == svg_path) {
      output <- paste0(svg_path, ".png")
    }
  }

  rsvg::rsvg_png(svg_path, file = output, width = width, height = height)

  invisible(output)
}

#' Embed a tRNA structure SVG as centered HTML
#'
#' Reads an SVG file (typically produced by [plot_tRNA_structure()])
#' and wraps it in a centering `<div>`, returning an
#' [htmltools::HTML()] object suitable for use in R Markdown or
#' Quarto documents.
#'
#' @param svg_path Path to an SVG file, typically the return value of
#'   [plot_tRNA_structure()].
#'
#' @return An [htmltools::HTML()] object.
#'
#' @export
#'
#' @examples
#' \donttest{
#' svg <- plot_tRNA_structure("tRNA-Glu-TTC", "Escherichia coli")
#' structure_html(svg)
#' }
structure_html <- function(svg_path) {
  rlang::check_installed("htmltools", reason = "to embed SVG as HTML.")

  if (!file.exists(svg_path)) {
    cli::cli_abort("SVG file not found: {.path {svg_path}}.")
  }

  svg_lines <- readLines(svg_path, warn = FALSE)
  htmltools::HTML(paste0(
    "<div style=\"text-align: center;\">",
    paste(svg_lines, collapse = "\n"),
    "</div>"
  ))
}

#' Plot a query tRNA on a reference cloverleaf, highlighting differences
#'
#' Draws the bundled cloverleaf for a reference tRNA and overlays how a
#' query tRNA differs from it, so that several queries share one layout.
#' Positions are matched through Sprinzl labels (see [diff_sprinzl()]):
#'
#' - A reference position missing from the query is drawn as an empty grey
#'   circle with no letter.
#' - A position with a different base shows the query base, outlined.
#' - A query base with no reference position cannot sit in the reference
#'   layout, so it is marked by a small dot on the backbone and listed in
#'   the legend. Inserted bases at the 5' end are placed at the first
#'   nucleotide and those at the 3' end at the last.
#'
#' Nothing in the reference layout moves; bases that match are drawn as in
#' [plot_tRNA_structure()].
#'
#' Modifications of the query are carried onto the reference layout through
#' the same Sprinzl matching. A modified query base that has no reference
#' position (an insertion) cannot be drawn and is reported in a message.
#'
#' @inheritParams plot_tRNA_structure
#' @param modifications A tibble with columns `pos` (1-based position in the
#'   **query** tRNA sequence) and `mod1` (short modification name), such as
#'   [modomics_mods()] output filtered to the query tRNA. The positions are
#'   translated to the reference layout.
#' @param trna,organism The bundled reference structure, as in
#'   [plot_tRNA_structure()].
#' @param position_markers Logical; if `TRUE` (default), draw small grey
#'   numbers at Sprinzl positions 10, 20, 30, ... Unlike
#'   [plot_tRNA_structure()], these are Sprinzl labels, not sequence indices.
#' @param reference_coords,query_coords Tibbles of Sprinzl coordinates as
#'   returned by [read_sprinzl_coords()]. The reference positions must
#'   correspond to the nucleotides of the bundled structure.
#' @param reference_id,query_id The `trna_id` of the reference and query tRNA
#'   within their coordinate tables.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Two tRNA sequences, from tables of Sprinzl positions that come with clover.
#' See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return The path to the annotated SVG file (invisibly).
#'
#' @export
#'
#' @examples
#' \donttest{
#' ecoli <- read_sprinzl_coords(
#'   clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
#' )
#' t4 <- read_sprinzl_coords(
#'   clover_example("sprinzl/phageT4_global_coords.tsv.gz")
#' )
#' plot_tRNA_diff(
#'   "tRNA-Gly-TCC",
#'   "Escherichia coli",
#'   reference_coords = ecoli,
#'   reference_id = "tRNA-Gly-UCC-1-1",
#'   query_coords = t4,
#'   query_id = "tRNA-Gly-UCC"
#' )
#' }
plot_tRNA_diff <- function(
  trna,
  organism,
  reference_coords,
  reference_id,
  query_coords,
  query_id,
  modifications = NULL,
  output = NULL,
  mod_palette = NULL,
  position_markers = TRUE,
  show_left_out = TRUE,
  source_note = NULL
) {
  rlang::check_installed("jsonlite", reason = "to read structure metadata.")

  name_table <- function(coords) {
    find_entry(coords, "trna_id")$type %||% "organism not recorded"
  }
  source <- source_line(
    c(
      paste0(
        "tRNA sequences, ",
        query_id,
        " (",
        name_table(query_coords),
        ") on ",
        reference_id,
        " (",
        organism,
        ")"
      ),
      if (NROW(modifications) > 0) name_mods(modifications)
    ),
    source_note = source_note,
    width = drawing_note_width
  )

  diff <- diff_sprinzl(reference_coords, reference_id, query_coords, query_id)
  ref_mods <- map_mods_to_reference(modifications, diff, query_id)

  base_svg <- plot_tRNA_structure(
    trna,
    organism,
    modifications = ref_mods,
    mod_palette = mod_palette,
    position_markers = FALSE,
    source_note = "none"
  )
  metadata <- jsonlite::fromJSON(
    file.path(structure_org_dir(organism), paste0(trna, ".json")),
    simplifyVector = TRUE
  )
  nucs <- metadata$nucleotides
  check_diff_matches_structure(diff$reference, nucs, trna, reference_id)

  svg_doc <- xml2::read_xml(base_svg)
  if (position_markers) {
    labels <- diff$reference$sprinzl_label[match(nucs$pos, diff$reference$pos)]
    svg_doc <- add_position_markers(svg_doc, nucs, labels = labels)
  }
  svg_doc <- add_diff_marks(svg_doc, nucs, diff)

  legend_y <- 0
  if (!is.null(ref_mods) && nrow(ref_mods) > 0) {
    mod_legend <- xml2::xml_find_first(svg_doc, ".//*[@id='clover-legend']")
    xml2::xml_set_attr(mod_legend, "id", "clover-mod-legend")
    legend_y <- 15 + 14 * dplyr::n_distinct(ref_mods$mod1) + 10
  }
  svg_doc <- add_diff_legend(
    svg_doc,
    metadata,
    diff,
    reference_id,
    query_id,
    legend_y
  )
  svg_doc <- extend_viewbox_height(svg_doc, "clover-legend")

  svg_doc <- add_structure_note(
    svg_doc,
    source,
    get_left_out(ref_mods),
    show_left_out
  )

  if (is.null(output)) {
    output <- tempfile(fileext = ".svg")
  }
  xml2::write_xml(svg_doc, output)

  invisible(output)
}

# Internal helpers -------------------------------------------------------------

diff_colors <- c(
  deletion = "#999999",
  substitution = "#D55E00",
  insertion = "#0072B2"
)

extend_viewbox_height <- function(svg_doc, group_id) {
  root <- xml2::xml_root(svg_doc)
  group <- xml2::xml_find_first(root, sprintf(".//*[@id='%s']", group_id))
  viewbox <- xml2::xml_attr(root, "viewBox")
  if (inherits(group, "xml_missing") || is.na(viewbox)) {
    return(svg_doc)
  }
  top <- as.numeric(sub(
    ".*, *([0-9.]+)\\)$",
    "\\1",
    xml2::xml_attr(group, "transform")
  ))
  ys <- suppressWarnings(as.numeric(xml2::xml_attr(
    xml2::xml_children(group),
    "y"
  )))
  parts <- as.numeric(strsplit(viewbox, "\\s+")[[1]])
  parts[4] <- max(
    parts[4],
    top + max(ys, 0, na.rm = TRUE) + 10 - parts[2]
  )
  xml2::xml_set_attr(root, "viewBox", paste(parts, collapse = " "))
  svg_doc
}

map_mods_to_reference <- function(modifications, diff, query_id) {
  if (is.null(modifications)) {
    return(NULL)
  }
  ref_pos <- diff$reference$pos[match(
    modifications$pos,
    diff$reference$query_pos
  )]
  lost <- is.na(ref_pos)
  left_out <- new_left_out()
  if (any(lost)) {
    left_out <- new_left_out(
      kind = rep("modification", sum(lost)),
      trna = rep(query_id, sum(lost)),
      item = paste(modifications$mod1, modifications$pos)[lost],
      why = rep("Modification with no matching reference position", sum(lost))
    )
    inform_left_out(left_out)
  }
  modifications$pos <- ref_pos
  # `pos` now counts along the reference, so the query's name no longer applies
  modifications$ref <- NULL
  set_left_out(modifications[!lost, ], left_out)
}

check_diff_matches_structure <- function(reference, nucs, trna, reference_id) {
  struct_base <- chartr("T", "U", toupper(nucs$base))
  in_ref <- nucs$pos %in% reference$pos

  # The bundled structures end in a CCA tail that genomic tables lack
  extra <- !in_ref
  tail_ok <- !any(extra) ||
    (all(nucs$pos[extra] > max(reference$pos)) &&
      paste(struct_base[extra], collapse = "") %in% c("CCA", "CA", "A"))
  ref_base <- reference$ref_base[match(nucs$pos, reference$pos)]
  bad <- if (tail_ok) {
    in_ref & ref_base != struct_base
  } else {
    is.na(ref_base) | ref_base != struct_base
  }
  if (any(bad)) {
    cli::cli_abort(c(
      "{.arg reference_coords} does not match the {.val {trna}} structure.",
      "x" = "{sum(bad)} of {length(bad)} position{?s} differ between
        {.val {reference_id}} and the bundled cloverleaf.",
      "i" = "Check that {.arg reference_id} is the same tRNA as {.arg trna}."
    ))
  }
  invisible(NULL)
}

find_nuc_tspan <- function(tspans, nuc) {
  for (ts in tspans) {
    tx <- as.numeric(xml2::xml_attr(ts, "x"))
    ty <- as.numeric(xml2::xml_attr(ts, "y"))
    if (
      !is.na(tx) &&
        !is.na(ty) &&
        abs(tx - nuc$x) < 0.01 &&
        abs(ty - nuc$y) < 0.01
    ) {
      return(ts)
    }
  }
  NULL
}

add_diff_marks <- function(svg_doc, nucs, diff) {
  root <- xml2::xml_root(svg_doc)
  tspans <- xml2::xml_find_all(root, ".//d1:tspan", xml2::xml_ns(svg_doc))
  group <- xml2::xml_add_child(root, "g", id = "clover-diff")

  changed <- diff$reference[diff$reference$status != "match", ]
  for (i in seq_len(nrow(changed))) {
    nuc <- find_nuc(nucs, changed$pos[i])
    if (is.null(nuc)) {
      next
    }
    status <- changed$status[i]
    ts <- find_nuc_tspan(tspans, nuc)
    if (!is.null(ts)) {
      if (status == "deletion") {
        xml2::xml_text(ts) <- ""
      } else {
        xml2::xml_text(ts) <- changed$query_base[i]
        xml2::xml_set_attr(ts, "fill", diff_colors[["substitution"]])
      }
    }
    xml2::xml_add_child(
      group,
      "circle",
      cx = as.character(nuc$x + nuc_x_offset),
      cy = as.character(nuc$y + nuc_y_offset),
      r = "4.3",
      fill = if (status == "deletion") "#FFFFFF" else "none",
      stroke = diff_colors[[status]],
      "stroke-width" = if (status == "deletion") "1" else "0.7",
      "stroke-dasharray" = if (status == "deletion") "1.8,1.4" else NULL
    )
  }

  ins <- diff$insertions
  for (i in seq_len(nrow(ins))) {
    before <- find_nuc(nucs, ins$after_pos[i])
    after <- find_nuc(nucs, ins$after_pos[i] + 1L)
    if (is.null(before) && is.null(after)) {
      next
    }
    x <- mean(c(before$x, after$x))
    y <- mean(c(before$y, after$y))
    xml2::xml_add_child(
      group,
      "circle",
      cx = as.character(x + nuc_x_offset),
      cy = as.character(y + nuc_y_offset),
      r = "2",
      fill = diff_colors[["insertion"]],
      stroke = "#FFFFFF",
      "stroke-width" = "0.6"
    )
  }

  svg_doc
}

add_diff_legend <- function(
  svg_doc,
  metadata,
  diff,
  reference_id,
  query_id,
  y_start = 0
) {
  root <- xml2::xml_root(svg_doc)
  legend <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-legend",
    transform = sprintf(
      "translate(%.0f, %.0f)",
      metadata$width + 10,
      20 + y_start
    )
  )
  font <- "Helvetica, Arial, sans-serif"
  y <- 0

  add_text <- function(label, x, y, size, bold = FALSE) {
    xml2::xml_add_child(
      legend,
      "text",
      x = as.character(x),
      y = as.character(y),
      "font-size" = as.character(size),
      "font-weight" = if (bold) "bold" else "normal",
      "font-family" = font,
      label
    )
  }

  add_text(paste("Query:", query_id), 0, y, 10, bold = TRUE)
  y <- y + 13
  add_text(paste("Reference:", reference_id), 0, y, 9)
  y <- y + 18

  n_del <- sum(diff$reference$status == "deletion")
  n_sub <- sum(diff$reference$status == "substitution")
  n_ins <- nrow(diff$insertions)

  entries <- list(
    list("deletion", sprintf("Absent in query (%d)", n_del), n_del),
    list("substitution", sprintf("Different base (%d)", n_sub), n_sub),
    list("insertion", sprintf("Extra in query (%d)", n_ins), n_ins)
  )
  for (e in entries) {
    kind <- e[[1]]
    if (e[[3]] == 0) {
      next
    }
    if (kind == "insertion") {
      xml2::xml_add_child(
        legend,
        "circle",
        cx = "6",
        cy = as.character(y - 3),
        r = "2.5",
        fill = diff_colors[["insertion"]]
      )
    } else {
      xml2::xml_add_child(
        legend,
        "circle",
        cx = "6",
        cy = as.character(y - 3),
        r = "5",
        fill = if (kind == "deletion") "#FFFFFF" else "none",
        stroke = diff_colors[[kind]],
        "stroke-width" = if (kind == "deletion") "1" else "0.7",
        "stroke-dasharray" = if (kind == "deletion") "1.8,1.4" else NULL
      )
    }
    add_text(e[[2]], 16, y, 9)
    y <- y + 14
  }

  ins <- diff$insertions
  for (i in seq_len(nrow(ins))) {
    after <- if (is.na(ins$after_label[i])) {
      "5' end"
    } else {
      paste("after", ins$after_label[i])
    }
    add_text(
      sprintf("+%s (%s) %s", ins$query_base[i], ins$sprinzl_label[i], after),
      16,
      y,
      8
    )
    y <- y + 11
  }

  viewbox <- xml2::xml_attr(root, "viewBox")
  if (!is.na(viewbox)) {
    parts <- as.numeric(strsplit(viewbox, "\\s+")[[1]])
    if (length(parts) == 4) {
      xml2::xml_set_attr(
        root,
        "viewBox",
        paste(parts[1], parts[2], parts[3] + 140, parts[4])
      )
    }
  }

  svg_doc
}

# Sprinzl tables that hold the gene copies of each organism's drawings
structure_coords_files <- c(
  "Escherichia_coli" = "ecoliK12_global_coords.tsv.gz",
  "Homo_sapiens" = "hg38_global_coords.tsv.gz",
  "Saccharomyces_cerevisiae" = "sacCer_global_coords.tsv.gz",
  "T4_phage" = "phageT4_global_coords.tsv.gz"
)

# A drawing is one gene copy. Move the modifications of other copies to the base
# with the same Sprinzl label, and leave out those that can't be placed.
place_mods_on_copy <- function(modifications, nucs, trna, organism) {
  organism <- gsub(" ", "_", organism)
  if (
    NROW(modifications) == 0 ||
      !"ref" %in% names(modifications) ||
      !organism %in% names(structure_coords_files)
  ) {
    return(modifications)
  }

  # "host-tRNA-Ala-TGC-1-1" becomes "tRNA-Ala-UGC-1-1". Organelle tRNAs, and
  # phage tRNAs on a host drawing, keep their prefix.
  keep <- organelle_marks()
  if (organism != "T4_phage") {
    keep <- paste0(keep, "|phage")
  }
  ref <- as.character(shown_names(modifications))
  # A new name that doesn't say which tRNA it is can't place a modification
  unclear <- is.na(parse_reference_names(ref)$name)
  ref[unclear] <- as.character(modifications$ref)[unclear]
  id <- anticodon_to_rna(sub(
    paste0("^(?!(", keep, ")-).*?(?=tRNA-)"),
    "",
    ref,
    perl = TRUE
  ))
  family <- sub("-[0-9]+(-[0-9]+)?$", "", id)
  named <- grepl("tRNA-[A-Za-z0-9]+-[ACGUN]{3}$", family)

  # No drawing is of an organelle tRNA
  organelle <- grepl(paste0("^(", organelle_marks(), ")-"), ref)
  other <- organelle | (named & family != anticodon_to_rna(trna))
  if (any(other)) {
    n_trnas <- dplyr::n_distinct(ref[other])
    cli::cli_inform(c(
      "i" = "Skipped {sum(other)} modification{?s} of {n_trnas} other
        tRNA{?s}: the drawing is {.val {trna}}."
    ))
    modifications <- modifications[!other, ]
    ref <- ref[!other]
    id <- id[!other]
    family <- family[!other]
    named <- named[!other]
  }

  coords <- read_sprinzl_coords(
    clover_example(file.path("sprinzl", structure_coords_files[[organism]]))
  )
  coords$trna_id <- anticodon_to_rna(coords$trna_id)
  coords$base <- chartr("T", "U", toupper(coords$residue))
  coords <- coords[order(coords$pos), ]
  copies <- split(coords, coords$trna_id)
  copies <- copies[
    sub("-[0-9]+(-[0-9]+)?$", "", names(copies)) == anticodon_to_rna(trna)
  ]
  drawn_bases <- chartr("T", "U", toupper(nucs$base[order(nucs$pos)]))
  same_bases <- vapply(
    copies,
    \(x) {
      n <- min(nrow(x), length(drawn_bases))
      identical(x$base[seq_len(n)], drawn_bases[seq_len(n)])
    },
    logical(1)
  )
  drawn <- if (any(same_bases)) copies[[which(same_bases)[1]]]

  pos <- modifications$pos
  why <- rep(NA_character_, length(pos))
  for (i in which(named)) {
    # A name with no copy number, or the copy that is drawn
    if (id[i] == family[i] || isTRUE(same_bases[id[i]][[1]])) {
      next
    }
    copy <- copies[[id[i]]]
    if (is.null(copy) || is.null(drawn)) {
      why[i] <- "Modification of a gene copy that clover has no positions for"
      next
    }
    from <- match(pos[i], copy$pos)
    to <- match_label(copy$sprinzl_label[from], copy, drawn)
    if (is.na(to)) {
      why[i] <- "Modification at a position that the drawn gene copy lacks"
    } else if (drawn$base[to] != copy$base[from]) {
      why[i] <- "Modification of a base that differs in the drawn gene copy"
    } else {
      pos[i] <- drawn$pos[to]
    }
  }

  moved <- is.na(why) & !is.na(pos) & pos != modifications$pos
  if (any(moved)) {
    cli::cli_inform(c(
      "i" = "Moved {sum(moved)} modification{?s} of {.val {unique(ref[moved])}}
        to the same Sprinzl position{?s} of {.val {drawn$trna_id[1]}}, the gene
        copy on the drawing."
    ))
  }

  lost <- !is.na(why)
  left_out <- new_left_out(
    kind = rep("modification", sum(lost)),
    trna = ref[lost],
    item = paste(modifications$mod1, modifications$pos)[lost],
    why = why[lost]
  )
  modifications$pos <- pos
  set_left_out(modifications[!lost, ], left_out)
}

# Row of `drawn` with `label`, or NA when either copy has the label not at all
# or more than once
match_label <- function(label, copy, drawn) {
  if (
    is.na(label) ||
      label == "" ||
      sum(copy$sprinzl_label %in% label) != 1 ||
      sum(drawn$sprinzl_label %in% label) != 1
  ) {
    return(NA_integer_)
  }
  match(label, drawn$sprinzl_label)
}

# Annotations at positions that the drawing doesn't have
find_undrawn <- function(
  nucs,
  trna,
  modifications = NULL,
  outlines = NULL,
  linkages = NULL,
  text_colors = NULL
) {
  not_drawn <- function(kind, data, name = \(x) as.character(x$pos)) {
    if (is.null(data) || nrow(data) == 0) {
      return(new_left_out())
    }
    pos <- data[intersect(c("pos", "pos1", "pos2"), names(data))]
    drawn <- Reduce(`&`, lapply(pos, \(x) x %in% nucs$pos))
    rows <- data[!drawn, ]
    new_left_out(
      kind = rep(kind, nrow(rows)),
      trna = rep(trna, nrow(rows)),
      item = name(rows),
      why = rep(
        paste0(kind, " at a position that is not on the drawing"),
        nrow(rows)
      )
    )
  }
  left_out <- dplyr::bind_rows(
    not_drawn("modification", modifications, \(x) paste(x$mod1, x$pos)),
    not_drawn("outline", outlines),
    not_drawn("linkage", linkages, \(x) pair_names(x$pos1, x$pos2)),
    not_drawn("text color", text_colors)
  )
  left_out$why <- sub("^(.)", "\\U\\1", left_out$why, perl = TRUE)
  left_out
}

# Characters in a line of text under a drawing
drawing_note_width <- 64

# Write the text under a drawing, in space added for it
add_structure_note <- function(
  svg_doc,
  source,
  left_out = new_left_out(),
  show_left_out = TRUE
) {
  # A structure is one tRNA, so the line doesn't need to count them
  left_out$trna <- rep(NA_character_, nrow(left_out))
  text <- plot_note(source, left_out, show_left_out = show_left_out)
  root <- xml2::xml_root(svg_doc)
  box <- as.numeric(strsplit(xml2::xml_attr(root, "viewBox"), "\\s+")[[1]])
  if (is.null(text) || length(box) != 4) {
    return(svg_doc)
  }
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  note <- xml2::xml_add_child(root, "g", id = "clover-note")
  for (i in seq_along(lines)) {
    xml2::xml_add_child(
      note,
      "text",
      x = as.character(box[1] + 4),
      y = as.character(box[2] + box[4] + 9 * i),
      "font-size" = "7",
      "font-family" = "Helvetica, Arial, sans-serif",
      lines[i]
    )
  }
  # Rough width of the text, so that a narrow drawing doesn't cut it off
  box[3] <- max(box[3], 8 + 3.8 * max(nchar(lines)))
  box[4] <- box[4] + 9 * length(lines) + 5
  xml2::xml_set_attr(root, "viewBox", paste(box, collapse = " "))
  svg_doc
}

# R2R SVGs use font-size 7.1 Helvetica. The text x/y attributes give the
# left baseline of the character. These offsets shift to the visual center
# of the uppercase letter (approximately half character-width right, half
# cap-height up).
nuc_x_offset <- 2.375
nuc_y_offset <- -2.565

find_nuc <- function(nucs, pos) {
  idx <- which(nucs$pos == pos)
  if (length(idx) == 0) {
    return(NULL)
  }
  nucs[idx[1], ]
}

structure_org_dir <- function(organism) {
  org_fname <- gsub(" ", "_", organism)
  org_dir <- system.file(
    "extdata",
    "structures",
    org_fname,
    package = "clover"
  )
  if (org_dir == "") {
    cli::cli_abort(c(
      "No structure data found for {.val {organism}}.",
      "i" = "Use {.fn structure_organisms} to list available organisms."
    ))
  }
  org_dir
}

restyle_base_svg <- function(svg_doc) {
  root <- xml2::xml_root(svg_doc)
  ns <- xml2::xml_ns(svg_doc)

  # Change all nucleotide tspan text to black (R2R uses #d90000 red)
  tspans <- xml2::xml_find_all(root, ".//d1:tspan", ns)
  for (ts in tspans) {
    fill <- xml2::xml_attr(ts, "fill")
    if (!is.na(fill) && fill == "#d90000") {
      xml2::xml_set_attr(ts, "fill", "#000000")
    }
  }

  # Shrink nucleotide font-size from 7.5 to 7.1
  for (ts in tspans) {
    fs <- xml2::xml_attr(ts, "font-size")
    if (!is.na(fs) && fs == "7.5") {
      xml2::xml_set_attr(ts, "font-size", "7.1")
    }
  }

  # Shrink tRNA name label from font-size 12 to 9
  for (ts in tspans) {
    fs <- xml2::xml_attr(ts, "font-size")
    if (!is.na(fs) && fs == "12") {
      xml2::xml_set_attr(ts, "font-size", "9")
    }
  }

  # Change base-pair line paths to grey (R2R uses black #000000 with
  # stroke-width 1.44)
  paths <- xml2::xml_find_all(root, ".//d1:path", ns)
  for (p in paths) {
    sw <- xml2::xml_attr(p, "stroke-width")
    stroke <- xml2::xml_attr(p, "stroke")
    if (!is.na(sw) && !is.na(stroke) && sw == "1.44" && stroke == "#000000") {
      xml2::xml_set_attr(p, "stroke", "#999999")
    }
  }

  svg_doc
}

add_mod_circles <- function(svg_doc, nucs, modifications, palette) {
  root <- xml2::xml_root(svg_doc)

  # Create a group for modification circles (inserted at position 0, behind text)
  mod_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-modifications",
    .where = 0
  )

  # One drawing per position: several modifications share it as pie slices
  modifications <- unique(modifications[, c("pos", "mod1")])
  for (pos in unique(modifications$pos)) {
    nuc <- find_nuc(nucs, pos)
    if (is.null(nuc)) {
      next
    }
    cx <- nuc$x + nuc_x_offset
    cy <- nuc$y + nuc_y_offset
    mods <- modifications$mod1[modifications$pos == pos]
    for (k in seq_along(mods)) {
      add_mod_slice(mod_group, cx, cy, k, length(mods), palette[mods[k]])
    }
  }

  svg_doc
}

# Modifications missing from the palette are drawn as a dotted ring, not a
# fill, so they cannot be mistaken for a real colour class.
unknown_mod_style <- list(stroke = "#555555", dash = "1,1.2")

add_mod_slice <- function(group, cx, cy, k, n, color, r = 4.3) {
  known <- !is.na(color)
  attrs <- if (known) {
    list(fill = unname(color), "fill-opacity" = "0.6", stroke = "none")
  } else {
    list(
      fill = "none",
      stroke = unknown_mod_style$stroke,
      "stroke-width" = "0.8",
      "stroke-dasharray" = unknown_mod_style$dash
    )
  }
  if (n == 1) {
    do.call(
      xml2::xml_add_child,
      c(list(group, "circle", cx = cx, cy = cy, r = r), attrs)
    )
    return(invisible(NULL))
  }
  a0 <- -pi / 2 + 2 * pi * (k - 1) / n
  a1 <- -pi / 2 + 2 * pi * k / n
  d <- sprintf(
    "M %.2f %.2f L %.2f %.2f A %.2f %.2f 0 %d 1 %.2f %.2f Z",
    cx,
    cy,
    cx + r * cos(a0),
    cy + r * sin(a0),
    r,
    r,
    as.integer(a1 - a0 > pi),
    cx + r * cos(a1),
    cy + r * sin(a1)
  )
  do.call(xml2::xml_add_child, c(list(group, "path", d = d), attrs))
  invisible(NULL)
}

recolor_text <- function(svg_doc, nucs, text_colors) {
  root <- xml2::xml_root(svg_doc)

  # Find all tspan elements (nucleotide letters)
  tspans <- xml2::xml_find_all(root, ".//d1:tspan", xml2::xml_ns(svg_doc))

  for (i in seq_len(nrow(text_colors))) {
    tc_pos <- text_colors$pos[i]
    tc_color <- text_colors$color[i]

    nuc <- find_nuc(nucs, tc_pos)
    if (is.null(nuc)) {
      next
    }

    # Match tspan by x coordinate (R2R sets x on both <text> and <tspan>)
    for (ts in tspans) {
      tx <- as.numeric(xml2::xml_attr(ts, "x"))
      ty <- as.numeric(xml2::xml_attr(ts, "y"))
      if (
        !is.na(tx) &&
          !is.na(ty) &&
          abs(tx - nuc$x) < 0.01 &&
          abs(ty - nuc$y) < 0.01
      ) {
        xml2::xml_set_attr(ts, "fill", tc_color)
        break
      }
    }
  }

  svg_doc
}

add_outline_circles <- function(svg_doc, nucs, outlines, palette) {
  root <- xml2::xml_root(svg_doc)

  # Insert after modifications group (index 1) if it exists, else at 0
  mod_group <- xml2::xml_find_first(root, ".//g[@id='clover-modifications']")
  where <- if (is.na(mod_group)) 0L else 1L

  outline_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-outlines",
    .where = where
  )

  for (i in seq_len(nrow(outlines))) {
    out_pos <- outlines$pos[i]
    out_group <- outlines$group[i]

    nuc <- find_nuc(nucs, out_pos)
    if (is.null(nuc)) {
      next
    }
    color <- if (!is.null(palette)) palette[out_group] else NA
    if (is.na(color)) {
      color <- "#333333"
    }

    xml2::xml_add_child(
      outline_group,
      "circle",
      cx = as.character(nuc$x + nuc_x_offset),
      cy = as.character(nuc$y + nuc_y_offset),
      r = "4.3",
      fill = "none",
      stroke = color,
      "stroke-width" = "1.2"
    )
  }

  svg_doc
}

add_linkage_arcs <- function(svg_doc, nucs, linkages, palette) {
  root <- xml2::xml_root(svg_doc)

  # Create a group for linkage arcs (behind modifications, behind text)
  arc_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-linkages",
    .where = 0
  )

  has_value <- "value" %in% names(linkages)

  # Compute centroid of all nucleotide visual centers
  centroid_x <- mean(nucs$x + nuc_x_offset)
  centroid_y <- mean(nucs$y + nuc_y_offset)

  base_offset <- 20

  # Resolve coordinates for each arc and build info for lane assignment
  arcs <- list()
  for (i in seq_len(nrow(linkages))) {
    p1 <- linkages$pos1[i]
    p2 <- linkages$pos2[i]

    n1 <- find_nuc(nucs, p1)
    n2 <- find_nuc(nucs, p2)
    if (is.null(n1) || is.null(n2)) {
      next
    }

    # Use visual centers for all geometry
    n1_cx <- n1$x + nuc_x_offset
    n1_cy <- n1$y + nuc_y_offset
    n2_cx <- n2$x + nuc_x_offset
    n2_cy <- n2$y + nuc_y_offset

    if (sqrt((n2_cx - n1_cx)^2 + (n2_cy - n1_cy)^2) < 1) {
      next
    }

    # Angular span relative to centroid (for lane assignment)
    angle1 <- atan2(n1_cy - centroid_y, n1_cx - centroid_x)
    angle2 <- atan2(n2_cy - centroid_y, n2_cx - centroid_x)

    arcs[[length(arcs) + 1]] <- list(
      idx = i,
      n1_cx = n1_cx,
      n1_cy = n1_cy,
      n2_cx = n2_cx,
      n2_cy = n2_cy,
      angle1 = angle1,
      angle2 = angle2
    )
  }

  if (length(arcs) == 0) {
    return(svg_doc)
  }

  # Assign lanes to avoid overlap
  arcs_info <- data.frame(
    arc_idx = seq_along(arcs),
    angle1 = vapply(arcs, \(a) a$angle1, numeric(1)),
    angle2 = vapply(arcs, \(a) a$angle2, numeric(1))
  )
  lanes <- assign_arc_lanes(arcs_info)

  # Compute abs value range for stroke width mapping
  if (has_value) {
    abs_vals <- abs(linkages$value[
      !is.na(linkages$value) &
        is.finite(linkages$value)
    ])
    abs_range <- if (length(abs_vals) > 0) range(abs_vals) else c(0, 0)
  }

  for (j in seq_along(arcs)) {
    a <- arcs[[j]]
    i <- a$idx
    lane <- lanes[j]

    # Midpoint of the two visual centers
    mx <- (a$n1_cx + a$n2_cx) / 2
    my <- (a$n1_cy + a$n2_cy) / 2

    # Vector from centroid to midpoint
    vx <- mx - centroid_x
    vy <- my - centroid_y
    vmag <- sqrt(vx^2 + vy^2)

    # Offset distance scaled by lane
    offset <- base_offset * (1.0 + (lane - 1) * 0.7)

    if (vmag > 0.01) {
      # Extend outward from centroid
      cx <- mx + (vx / vmag) * offset
      cy <- my + (vy / vmag) * offset
    } else {
      # Fallback: perpendicular offset when midpoint is at centroid
      dx <- a$n2_cx - a$n1_cx
      dy <- a$n2_cy - a$n1_cy
      dist <- sqrt(dx^2 + dy^2)
      cx <- mx - (dy / dist) * offset
      cy <- my + (dx / dist) * offset
    }

    # Color by sign of value
    if (has_value && !is.na(linkages$value[i])) {
      color <- if (linkages$value[i] < 0) palette[1] else palette[2]
      abs_val <- if (is.finite(linkages$value[i])) {
        abs(linkages$value[i])
      } else {
        abs_range[2]
      }
      sw <- arc_stroke_width(abs_val, abs_range)
    } else {
      color <- palette[2]
      sw <- 1.5
    }

    path_d <- sprintf(
      "M %.1f,%.1f Q %.1f,%.1f %.1f,%.1f",
      a$n1_cx,
      a$n1_cy,
      cx,
      cy,
      a$n2_cx,
      a$n2_cy
    )

    xml2::xml_add_child(
      arc_group,
      "path",
      d = path_d,
      fill = "none",
      stroke = color,
      "stroke-width" = as.character(round(sw, 1)),
      "stroke-opacity" = "0.7"
    )
  }

  svg_doc
}

assign_arc_lanes <- function(arcs_info) {
  n <- nrow(arcs_info)
  if (n == 0) {
    return(integer(0))
  }

  # Normalize angular spans to [start, end] where start < end on the circle
  spans <- lapply(seq_len(n), function(i) {
    a1 <- arcs_info$angle1[i]
    a2 <- arcs_info$angle2[i]
    # Ensure consistent ordering: smaller angular span
    diff <- (a2 - a1) %% (2 * pi)
    if (diff > pi) {
      list(start = a2, end = a1 + 2 * pi)
    } else {
      list(start = a1, end = a2)
    }
  })

  # Sort by span size (smallest first)
  span_sizes <- vapply(
    spans,
    function(s) (s$end - s$start) %% (2 * pi),
    numeric(1)
  )
  order_idx <- order(span_sizes)

  lanes <- integer(n)
  lane_assignments <- list() # list of lists, one per lane

  for (idx in order_idx) {
    assigned <- FALSE
    for (lane_num in seq_along(lane_assignments)) {
      conflict <- FALSE
      for (other_idx in lane_assignments[[lane_num]]) {
        if (angular_spans_overlap(spans[[idx]], spans[[other_idx]])) {
          conflict <- TRUE
          break
        }
      }
      if (!conflict) {
        lanes[idx] <- lane_num
        lane_assignments[[lane_num]] <- c(lane_assignments[[lane_num]], idx)
        assigned <- TRUE
        break
      }
    }
    if (!assigned) {
      new_lane <- length(lane_assignments) + 1
      lanes[idx] <- new_lane
      lane_assignments[[new_lane]] <- idx
    }
  }

  lanes
}

angular_spans_overlap <- function(arc_a, arc_b) {
  # Normalize both spans to start in [0, 2*pi)
  twopi <- 2 * pi
  a_start <- arc_a$start %% twopi
  a_end <- a_start + ((arc_a$end - arc_a$start) %% twopi)
  b_start <- arc_b$start %% twopi
  b_end <- b_start + ((arc_b$end - arc_b$start) %% twopi)

  # Check overlap on the line; also check with b shifted by 2*pi
  overlaps <- function(s1, e1, s2, e2) {
    s1 < e2 && s2 < e1
  }

  overlaps(a_start, a_end, b_start, b_end) ||
    overlaps(a_start, a_end, b_start + twopi, b_end + twopi) ||
    overlaps(a_start + twopi, a_end + twopi, b_start, b_end)
}

arc_stroke_width <- function(abs_value, abs_range) {
  min_width <- 1.0
  max_width <- 3.0
  if (abs_range[1] == abs_range[2]) {
    return((min_width + max_width) / 2)
  }
  t <- (abs_value - abs_range[1]) / (abs_range[2] - abs_range[1])
  t <- max(0, min(1, t))
  min_width + t * (max_width - min_width)
}

add_structure_legend <- function(
  svg_doc,
  metadata,
  modifications,
  mod_palette,
  outlines,
  outline_palette,
  linkages,
  linkage_palette
) {
  root <- xml2::xml_root(svg_doc)
  svg_width <- metadata$width

  # Position legend to the right of the structure
  legend_x <- svg_width + 10
  legend_y <- 20

  legend_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-legend",
    transform = sprintf("translate(%.0f, %.0f)", legend_x, legend_y)
  )

  y_offset <- 0

  # Modification legend
  if (!is.null(modifications) && !is.null(mod_palette)) {
    mod_types <- unique(modifications$mod1)

    if (length(mod_types) > 0) {
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "0",
        y = as.character(y_offset),
        "font-size" = "10",
        "font-weight" = "bold",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Modifications"
      )
      y_offset <- y_offset + 15

      for (mod in mod_types) {
        color <- mod_palette[mod]
        if (is.na(color)) {
          xml2::xml_add_child(
            legend_group,
            "circle",
            cx = "6",
            cy = as.character(y_offset - 3),
            r = "5",
            fill = "none",
            stroke = unknown_mod_style$stroke,
            "stroke-width" = "0.8",
            "stroke-dasharray" = unknown_mod_style$dash
          )
        } else {
          xml2::xml_add_child(
            legend_group,
            "circle",
            cx = "6",
            cy = as.character(y_offset - 3),
            r = "5",
            fill = color,
            "fill-opacity" = "0.6"
          )
        }
        xml2::xml_add_child(
          legend_group,
          "text",
          x = "16",
          y = as.character(y_offset),
          "font-size" = "9",
          "font-family" = "Helvetica, Arial, sans-serif",
          mod
        )
        y_offset <- y_offset + 14
      }
    }
  }

  # Outline legend
  if (!is.null(outlines) && !is.null(outline_palette)) {
    out_types <- unique(outlines$group)
    out_types <- out_types[out_types %in% names(outline_palette)]

    if (length(out_types) > 0) {
      y_offset <- y_offset + 5
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "0",
        y = as.character(y_offset),
        "font-size" = "10",
        "font-weight" = "bold",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Outlines"
      )
      y_offset <- y_offset + 15

      for (out in out_types) {
        xml2::xml_add_child(
          legend_group,
          "circle",
          cx = "6",
          cy = as.character(y_offset - 3),
          r = "5",
          fill = "none",
          stroke = outline_palette[out],
          "stroke-width" = "1.2"
        )
        xml2::xml_add_child(
          legend_group,
          "text",
          x = "16",
          y = as.character(y_offset),
          "font-size" = "9",
          "font-family" = "Helvetica, Arial, sans-serif",
          out
        )
        y_offset <- y_offset + 14
      }
    }
  }

  # Linkage legend
  if (!is.null(linkages)) {
    has_value <- "value" %in% names(linkages)
    has_neg <- has_value && any(linkages$value < 0, na.rm = TRUE)
    has_pos <- has_value && any(linkages$value >= 0, na.rm = TRUE)

    y_offset <- y_offset + 5
    xml2::xml_add_child(
      legend_group,
      "text",
      x = "0",
      y = as.character(y_offset),
      "font-size" = "10",
      "font-weight" = "bold",
      "font-family" = "Helvetica, Arial, sans-serif",
      "Linkages"
    )
    y_offset <- y_offset + 15

    if (has_value && has_neg && has_pos) {
      # Bidirectional: show both entries
      xml2::xml_add_child(
        legend_group,
        "line",
        x1 = "0",
        y1 = as.character(y_offset - 3),
        x2 = "20",
        y2 = as.character(y_offset - 3),
        stroke = linkage_palette[1],
        "stroke-width" = "1.5"
      )
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "25",
        y = as.character(y_offset),
        "font-size" = "9",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Exclusive"
      )
      y_offset <- y_offset + 14

      xml2::xml_add_child(
        legend_group,
        "line",
        x1 = "0",
        y1 = as.character(y_offset - 3),
        x2 = "20",
        y2 = as.character(y_offset - 3),
        stroke = linkage_palette[2],
        "stroke-width" = "1.5"
      )
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "25",
        y = as.character(y_offset),
        "font-size" = "9",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Co-occurring"
      )
    } else if (has_value && has_neg) {
      # All negative
      xml2::xml_add_child(
        legend_group,
        "line",
        x1 = "0",
        y1 = as.character(y_offset - 3),
        x2 = "20",
        y2 = as.character(y_offset - 3),
        stroke = linkage_palette[1],
        "stroke-width" = "1.5"
      )
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "25",
        y = as.character(y_offset),
        "font-size" = "9",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Exclusive"
      )
    } else if (has_value && has_pos) {
      # All positive
      xml2::xml_add_child(
        legend_group,
        "line",
        x1 = "0",
        y1 = as.character(y_offset - 3),
        x2 = "20",
        y2 = as.character(y_offset - 3),
        stroke = linkage_palette[2],
        "stroke-width" = "1.5"
      )
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "25",
        y = as.character(y_offset),
        "font-size" = "9",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Co-occurring"
      )
    } else {
      # No value column
      xml2::xml_add_child(
        legend_group,
        "line",
        x1 = "0",
        y1 = as.character(y_offset - 3),
        x2 = "20",
        y2 = as.character(y_offset - 3),
        stroke = linkage_palette[2],
        "stroke-width" = "1.5"
      )
      xml2::xml_add_child(
        legend_group,
        "text",
        x = "25",
        y = as.character(y_offset),
        "font-size" = "9",
        "font-family" = "Helvetica, Arial, sans-serif",
        "Linkage"
      )
    }
  }

  # Expand viewBox to accommodate legend
  viewbox <- xml2::xml_attr(root, "viewBox")
  if (!is.na(viewbox)) {
    parts <- as.numeric(strsplit(viewbox, "\\s+")[[1]])
    if (length(parts) == 4) {
      new_width <- parts[3] + 120
      new_height <- max(parts[4], legend_y + y_offset + 10 - parts[2])
      xml2::xml_set_attr(
        root,
        "viewBox",
        paste(parts[1], parts[2], new_width, new_height)
      )
    }
  }

  svg_doc
}

add_end_labels <- function(svg_doc, nucs, metadata) {
  root <- xml2::xml_root(svg_doc)

  # Extract amino acid from tRNA name (e.g., "tRNA-Glu-TTC" -> "Glu")
  trna_name <- metadata$trna_name
  aa <- strsplit(trna_name, "-")[[1]][2]

  # Get last nucleotide (3' end)
  last_nuc <- nucs[nrow(nucs), ]
  last_cx <- last_nuc$x + nuc_x_offset
  last_cy <- last_nuc$y + nuc_y_offset

  # Compute centroid of all nucleotide visual centers
  centroid_x <- mean(nucs$x + nuc_x_offset)
  centroid_y <- mean(nucs$y + nuc_y_offset)

  # Direction from centroid toward the last nucleotide
  dx <- last_cx - centroid_x
  dy <- last_cy - centroid_y
  mag <- sqrt(dx^2 + dy^2)

  if (mag > 0.01) {
    dir_x <- dx / mag
    dir_y <- dy / mag
  } else {
    dir_x <- 0
    dir_y <- -1
  }

  # Label position: offset outward from the nucleotide
  offset <- 15
  label_x <- last_cx + dir_x * offset
  label_y <- last_cy + dir_y * offset

  label_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-end-labels"
  )

  # Line from nucleotide center to label
  xml2::xml_add_child(
    label_group,
    "line",
    x1 = as.character(last_cx),
    y1 = as.character(last_cy),
    x2 = as.character(label_x),
    y2 = as.character(label_y),
    stroke = "black",
    "stroke-width" = "0.5"
  )

  # Rounded rectangle behind the label
  # Approximate text width based on character count
  pad_x <- 3
  pad_y <- 2
  text_width <- nchar(aa) * 4.5
  rect_w <- text_width + 2 * pad_x
  rect_h <- 7.5 + 2 * pad_y

  xml2::xml_add_child(
    label_group,
    "rect",
    x = as.character(label_x - rect_w / 2),
    y = as.character(label_y - rect_h / 2),
    width = as.character(rect_w),
    height = as.character(rect_h),
    rx = "3",
    ry = "3",
    fill = "white",
    stroke = "black",
    "stroke-width" = "0.8"
  )

  # The label sits above the bundled drawing, so make room for it
  box <- as.numeric(strsplit(xml2::xml_attr(root, "viewBox"), "\\s+")[[1]])
  top <- label_y - rect_h / 2 - 1
  if (length(box) == 4 && top < box[2]) {
    box[4] <- box[4] + box[2] - top
    box[2] <- top
    xml2::xml_set_attr(root, "viewBox", paste(box, collapse = " "))
  }

  # Amino acid text label
  xml2::xml_add_child(
    label_group,
    "text",
    x = as.character(label_x),
    y = as.character(label_y),
    "font-size" = "7.1",
    "font-family" = "Helvetica, Arial, sans-serif",
    "text-anchor" = "middle",
    "dominant-baseline" = "central",
    fill = "black",
    aa
  )

  svg_doc
}

add_position_markers <- function(svg_doc, nucs, labels = NULL) {
  root <- xml2::xml_root(svg_doc)

  marker_group <- xml2::xml_add_child(
    root,
    "g",
    id = "clover-position-markers"
  )

  # With `labels` (one Sprinzl label per row of `nucs`), mark the nucleotides
  # labelled 10, 20, ... rather than every 10th sequence index.
  if (is.null(labels)) {
    marker_positions <- seq(10, max(nucs$pos), by = 10)
    marker_text <- as.character(marker_positions)
  } else {
    wanted <- as.character(seq(10, 100, by = 10))
    hit <- match(wanted, labels)
    hit <- hit[!is.na(hit)]
    marker_positions <- nucs$pos[hit]
    marker_text <- labels[hit]
  }

  offset <- 10

  # Precompute visual centers for all nucleotides
  all_cx <- nucs$x + nuc_x_offset
  all_cy <- nucs$y + nuc_y_offset

  # Try 12 evenly-spaced candidate directions and pick the one whose

  # endpoint is furthest from any other nucleotide
  n_candidates <- 12
  angles <- seq(0, 2 * pi, length.out = n_candidates + 1)[-(n_candidates + 1)]

  for (i in seq_along(marker_positions)) {
    pos <- marker_positions[i]
    nuc <- find_nuc(nucs, pos)
    if (is.null(nuc)) {
      next
    }
    nuc_cx <- nuc$x + nuc_x_offset
    nuc_cy <- nuc$y + nuc_y_offset

    best_min_dist <- -1
    best_x <- nuc_cx
    best_y <- nuc_cy - offset

    for (angle in angles) {
      cand_x <- nuc_cx + cos(angle) * offset
      cand_y <- nuc_cy + sin(angle) * offset

      dists <- sqrt((all_cx - cand_x)^2 + (all_cy - cand_y)^2)
      min_dist <- min(dists)

      if (min_dist > best_min_dist) {
        best_min_dist <- min_dist
        best_x <- cand_x
        best_y <- cand_y
      }
    }

    xml2::xml_add_child(
      marker_group,
      "text",
      x = as.character(best_x),
      y = as.character(best_y),
      "font-size" = "5.2",
      "font-family" = "Helvetica, Arial, sans-serif",
      "text-anchor" = "middle",
      "dominant-baseline" = "central",
      fill = "#666666",
      marker_text[i]
    )
  }

  svg_doc
}

#' Default modification color palette
#'
#' Returns a named character vector of colors for common tRNA
#' modifications, suitable for use with [plot_tRNA_structure()].
#'
#' @return A named character vector mapping modification names to
#'   hex colors.
#'
#' @export
#'
#' @examples
#' default_mod_palette()
default_mod_palette <- function() {
  c(
    "m1A" = "#E41A1C",
    "m1G" = "#984EA3",
    "m2A" = "#E68A00",
    "m2G" = "#66C2A5",
    "m2,2G" = "#8DA0CB",
    "m3C" = "#B3DE69",
    "m5C" = "#377EB8",
    "m5U" = "#FF7F00",
    "m6A" = "#FB9A99",
    "m6t6A" = "#D95F02",
    "m7G" = "#4DAF4A",
    "D" = "#FFFF33",
    "Y" = "#A65628",
    "Ym" = "#C49A6C",
    "I" = "#F781BF",
    "t6A" = "#FC8D62",
    "Q" = "#1B9E77",
    "Cm" = "#E78AC3",
    "Gm" = "#A6D854",
    "Um" = "#FFD92F",
    "Am" = "#E5C494",
    "ac4C" = "#B2DF8A",
    "acp3U" = "#CAB2D6",
    "s2C" = "#33A02C",
    "s4U" = "#6A3D9A",
    "i6A" = "#FF6699",
    "ms2i6A" = "#B15928",
    "mnm5U" = "#7570B3",
    "mnm5s2U" = "#E7298A",
    "cmo5U" = "#66A61E",
    "cmnm5s2U" = "#A6761D",
    "cmnm5Um" = "#D4A76A"
  )
}
