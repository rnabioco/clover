# Circlize chord diagram functions ---------------------------------------------

#' Plot a chord diagram of modification co-occurrence.
#'
#' Display a circlize chord diagram showing significant pairwise modification
#' co-occurrence (odds ratios) for a single sample. Chords are colored by
#' direction: positive odds ratios (co-occurring modifications) vs. negative
#' (mutually exclusive). Chord width reflects the magnitude of the log odds
#' ratio.
#'
#' @param odds_data A tibble of odds ratio data with columns `pos1`, `pos2`,
#'   `log_odds_ratio` (or column specified by `or_col`), `p_value` (or column
#'   specified by `p_col`), and `total_obs`.
#' @param or_col Column name (string) for the odds ratio value.
#'   Default `"log_odds_ratio"`.
#' @param or_cutoff Minimum absolute value of `or_col` for a chord to be
#'   drawn. Default `1.0`.
#' @param p_col Column name (string) for the p-value. Default `"p_value"`.
#' @param p_cutoff Maximum p-value for a chord to be drawn. Default `0.01`.
#' @param min_obs Minimum number of observations (`total_obs`) for a pair
#'   to be included. Default `100`.
#' @param positive_color Color for positive odds ratios (co-occurrence).
#'   Default `"#D55E00"` (vermillion).
#' @param negative_color Color for negative odds ratios (exclusion).
#'   Default `"#0072B2"` (blue).
#' @param sprinzl_coords An optional tibble from [read_sprinzl_coords()] used
#'   to order sectors by Sprinzl position and color by structural region.
#' @param mods An optional tibble of modification annotations (e.g., from
#'   [modomics_mods()]) with columns `pos` and `mod1`. When provided
#'   along with `sprinzl_coords`, modification positions are highlighted
#'   as an annotation ring.
#' @param title Optional plot title.
#' @param transparency Transparency for chord colors (0 = opaque, 1 = fully
#'   transparent). Default `0.4`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Odds ratios of modification calls on single reads, for one tRNA and sample.
#' It starts from the `odds_ratios_filtered` files of the pipeline. See [What
#' clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return `invisible(NULL)`. Called for its side effect of producing a
#'   base graphics plot.
#'
#' @export
#'
#' @examples
#' \donttest{
#' or_file <- paste0(
#'   "ecoli/summary/tables/wt-15-ctl-01/",
#'   "wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
#' )
#' path <- clover_example(or_file)
#' or_data <- read_odds_ratios(path)
#' or_data <- dplyr::filter(or_data, ref == "host-tRNA-Glu-TTC-1-1")
#' plot_chord_or(or_data)
#' }
plot_chord_or <- function(
  odds_data,
  or_col = "log_odds_ratio",
  or_cutoff = 1.0,
  p_col = "p_value",
  p_cutoff = 0.01,
  min_obs = 100,
  positive_color = "#D55E00",
  negative_color = "#0072B2",
  sprinzl_coords = NULL,
  mods = NULL,
  title = NULL,
  transparency = 0.4,
  show_left_out = TRUE,
  source_note = NULL
) {
  rlang::check_installed("circlize", reason = "to create chord diagrams.")

  details <- c(
    paste0(
      "Links: ",
      gsub("_", " ", or_col),
      " at least ",
      or_cutoff,
      " in size, ",
      gsub("_", " ", p_col),
      " at most ",
      p_cutoff,
      ", at least ",
      min_obs,
      " reads"
    ),
    "Width: size of the log odds ratio",
    mark_details(sprinzl_coords, mods)
  )
  compared <- find_entry(odds_data)$compared
  source <- source_line(
    c(
      describe_source(odds_data, label = or_col),
      describe_trnas(odds_data),
      if (is.null(compared)) describe_samples(odds_data)
    ),
    details = details,
    data = odds_data,
    source_note = source_note
  )

  sig_data <- odds_data |>
    dplyr::filter(
      abs(.data[[or_col]]) >= or_cutoff,
      .data[[p_col]] <= p_cutoff,
      .data$total_obs >= min_obs
    )
  # circlize cannot draw infinite values
  left_out <- infinite_pairs(sig_data, or_col)
  sig_data <- dplyr::filter(sig_data, is.finite(.data[[or_col]]))

  if (nrow(sig_data) == 0) {
    inform_left_out(left_out)
    cli_inform("No significant pairs found with current cutoffs.")
    return(invisible(NULL))
  }

  # Prepare chord data frame
  chord_df <- data.frame(
    from = as.character(sig_data$pos1),
    to = as.character(sig_data$pos2),
    value = abs(sig_data[[or_col]]),
    stringsAsFactors = FALSE
  )

  # Set chord colors based on sign
  chord_colors <- ifelse(
    sig_data[[or_col]] > 0,
    positive_color,
    negative_color
  )

  render_chord(
    chord_df = chord_df,
    chord_colors = chord_colors,
    sprinzl_coords = sprinzl_coords,
    mods = mods,
    title = title,
    transparency = transparency,
    legend_labels = c("Co-occurring", "Exclusive"),
    legend_colors = c(positive_color, negative_color),
    left_out = left_out,
    show_left_out = show_left_out,
    source = source
  )
}

#' Plot a chord diagram of modification rewiring between conditions.
#'
#' Display a circlize chord diagram showing position pairs where modification
#' co-occurrence has changed between two conditions, based on the ratio of
#' odds ratios (ROR). Chords are colored by direction: gained dependencies
#' (positive log ROR) vs. lost dependencies (negative log ROR).
#'
#' @param ror_data A tibble from [test_odds_ratio_diffs()] with columns
#'   `pos1`, `pos2`, and `log_ror`. Filter it to one isodecoder first, as
#'   positions from different tRNAs are otherwise drawn together.
#' @param ror_cutoff Minimum absolute value of `log_ror` for a chord to be
#'   drawn. Default `0.5`.
#' @param gained_color Color for gained dependencies (positive log ROR).
#'   Default `"#D55E00"` (vermillion).
#' @param lost_color Color for lost dependencies (negative log ROR).
#'   Default `"#0072B2"` (blue).
#' @param sprinzl_coords An optional tibble from [read_sprinzl_coords()] used
#'   to order sectors and color by structural region.
#' @param mods An optional tibble of modification annotations (e.g., from
#'   [modomics_mods()]) with columns `pos` and `mod1`. When provided
#'   along with `sprinzl_coords`, modification positions are highlighted
#'   as an annotation ring.
#' @param title Optional plot title.
#' @param transparency Transparency for chord colors. Default `0.4`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Changes between conditions in the odds ratios of modification calls. It
#' should start from the `odds_ratios` files of the pipeline, which have every
#' pair. See [What
#' clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return `invisible(NULL)`. Called for its side effect of producing a
#'   base graphics plot.
#'
#' @export
#'
#' @examplesIf requireNamespace("limma", quietly = TRUE)
#' \donttest{
#' results <- read_pipeline_results(
#'   clover_example("ecoli/config.yaml"),
#'   types = "odds_ratios"
#' )
#' or_data <- results$odds_ratios
#' or_data$condition <- ifelse(grepl("ctl", or_data$sample_id), "ctl", "inf")
#' # Warns because the example holds only the filtered tables
#' change <- test_odds_ratio_diffs(
#'   or_data,
#'   numerator = "inf",
#'   denominator = "ctl"
#' )
#' plot_chord_ror(
#'   change[grepl("Gly-GCC", change$isodecoder), ],
#'   ror_cutoff = 0.2
#' )
#' }
plot_chord_ror <- function(
  ror_data,
  ror_cutoff = 0.5,
  gained_color = "#D55E00",
  lost_color = "#0072B2",
  sprinzl_coords = NULL,
  mods = NULL,
  title = NULL,
  transparency = 0.4,
  show_left_out = TRUE,
  source_note = NULL
) {
  rlang::check_installed("circlize", reason = "to create chord diagrams.")

  source <- source_line(
    c(
      describe_source(ror_data, label = "log_ror", compares = TRUE),
      describe_trnas(ror_data)
    ),
    details = c(
      paste(
        "Links: change in log odds ratio of at least",
        ror_cutoff,
        "in size"
      ),
      "Width: size of the change",
      mark_details(sprinzl_coords, mods)
    ),
    data = ror_data,
    source_note = source_note
  )
  # A positive change means the two are on the same read more often
  numerator <- find_entry(ror_data)$compared %||% ""
  numerator <- if (grepl(" - ", numerator, fixed = TRUE)) {
    paste(" in", sub(" - .*$", "", numerator))
  }

  sig_data <- dplyr::filter(ror_data, abs(.data$log_ror) >= ror_cutoff)
  # circlize cannot draw infinite values
  left_out <- infinite_pairs(sig_data, "log_ror")
  sig_data <- dplyr::filter(sig_data, is.finite(.data$log_ror))

  if (nrow(sig_data) == 0) {
    inform_left_out(left_out)
    cli_inform("No pairs exceed the ROR cutoff.")
    return(invisible(NULL))
  }

  # Prepare chord data frame
  chord_df <- data.frame(
    from = as.character(sig_data$pos1),
    to = as.character(sig_data$pos2),
    value = abs(sig_data$log_ror),
    stringsAsFactors = FALSE
  )

  # Set chord colors based on direction
  chord_colors <- ifelse(
    sig_data$log_ror > 0,
    gained_color,
    lost_color
  )

  render_chord(
    chord_df = chord_df,
    chord_colors = chord_colors,
    sprinzl_coords = sprinzl_coords,
    mods = mods,
    title = title,
    transparency = transparency,
    legend_labels = paste0(c("More together", "Less together"), numerator),
    legend_colors = c(gained_color, lost_color),
    left_out = left_out,
    show_left_out = show_left_out,
    source = source
  )
}

# Internal helpers -----------------------------------------------------------

# The pipeline records whether a read is charged as this position
charging_pos <- 999

mark_details <- function(sprinzl_coords, mods) {
  if (!is.null(sprinzl_coords) && !is.null(mods)) {
    paste("Red ring:", name_mods(mods))
  }
}

draw_chord_caption <- function(text) {
  graphics::mtext(
    text,
    side = 1,
    line = max(-1, graphics::par("mar")[1] - 1.5),
    cex = 0.7
  )
}

pair_names <- function(pos1, pos2) {
  name <- function(pos) ifelse(pos == charging_pos, "charging", pos)
  paste0(name(pos1), "-", name(pos2))
}

infinite_pairs <- function(data, col) {
  rows <- data[is.infinite(data[[col]]), ]
  new_left_out(
    kind = rep("position pair", nrow(rows)),
    trna = rep(NA_character_, nrow(rows)),
    item = pair_names(rows$pos1, rows$pos2),
    why = rep("Infinite odds ratio", nrow(rows))
  )
}

# Give each base with no Sprinzl number its own sector, such as "20b+1"
show_extra_bases <- function(sprinzl_coords) {
  if (!"trna_id" %in% names(sprinzl_coords)) {
    sprinzl_coords$trna_id <- "tRNA"
  }
  columns <- add_base_columns(sprinzl_coords)
  dplyr::mutate(sprinzl_coords, sprinzl_label = columns$column)
}

# Pairs and modifications at positions that the tRNA in the table doesn't have
find_unplaced <- function(chord_df, mods, sprinzl_coords) {
  known <- c(
    sprinzl_coords$pos[!is.na(sprinzl_coords$sprinzl_label)],
    charging_pos
  )
  pairs <- chord_df[
    !as.numeric(chord_df$from) %in% known |
      !as.numeric(chord_df$to) %in% known,
  ]
  mods <- unique(mods$pos[!mods$pos %in% known])
  new_left_out(
    kind = rep(
      c("position pair", "modification"),
      c(nrow(pairs), length(mods))
    ),
    trna = rep(NA_character_, nrow(pairs) + length(mods)),
    item = c(pair_names(pairs$from, pairs$to), as.character(mods)),
    why = rep(
      c(
        "Pair with a position that is not in the Sprinzl table",
        "Modification at a position that is not in the Sprinzl table"
      ),
      c(nrow(pairs), length(mods))
    )
  )
}

#' Render a chord diagram from prepared data.
#'
#' Shared rendering logic used by [plot_chord_or()] and [plot_chord_ror()].
#' @noRd
render_chord <- function(
  chord_df,
  chord_colors,
  sprinzl_coords,
  mods,
  title,
  transparency,
  legend_labels,
  legend_colors,
  left_out = new_left_out(),
  show_left_out = TRUE,
  source = NULL
) {
  # Map to Sprinzl labels if coords provided
  if (!is.null(sprinzl_coords)) {
    sprinzl_coords <- show_extra_bases(sprinzl_coords)
    left_out <- dplyr::bind_rows(
      left_out,
      find_unplaced(chord_df, mods, sprinzl_coords)
    )
    # Carry each color with its pair, because mapping drops unlabeled pairs
    chord_df$color <- chord_colors
    chord_df <- map_to_sprinzl(chord_df, sprinzl_coords)
    chord_colors <- chord_df$color
  } else {
    chord_df$from[chord_df$from == charging_pos] <- "charging"
    chord_df$to[chord_df$to == charging_pos] <- "charging"
  }

  inform_left_out(left_out)

  # Set up sectors and grid colors
  setup <- setup_chord_sectors(chord_df, sprinzl_coords)

  # Build adjacency matrix so all sectors appear (even without chords)
  adj_mat <- build_adjacency_matrix(chord_df, setup$order)

  # Equalize sector widths with diagonal padding
  eq <- equalize_sectors(adj_mat)

  # Map chord colors to match adjacency matrix links
  col_mat <- build_color_matrix(
    chord_df,
    chord_colors,
    setup$order,
    transparency
  )
  # Pad color matrix diagonal to match equalized adjacency matrix
  diag(col_mat) <- grDevices::rgb(1, 1, 1, alpha = 0)

  # Make room for a note of several lines. circlize uses margins of 1 when they
  # are at R's default.
  note <- plot_note(source, left_out, show_left_out = show_left_out)
  extra <- stringr::str_count(note %||% "", "\n")
  if (extra > 0) {
    margins <- graphics::par("mar")
    on.exit(graphics::par(mar = margins), add = TRUE)
    if (isTRUE(all.equal(margins, c(5.1, 4.1, 4.1, 2.1)))) {
      graphics::par(mar = c(1, 1, 1, 1))
    }
    graphics::par(mar = graphics::par("mar") + c(0.7 * extra, 0, 0, 0))
  }

  # Draw chord diagram
  circlize::circos.clear()
  circlize::circos.par(start.degree = 90, gap.degree = 2)

  # When sprinzl_coords are provided, region/nucleotide rings replace the
  # default grid track; otherwise keep the grid as the only sector indicator.
  annotation_track <- if (!is.null(sprinzl_coords)) c() else "grid"

  circlize::chordDiagram(
    eq$mat,
    order = setup$order,
    grid.col = setup$grid_col,
    col = col_mat,
    transparency = 0,
    annotationTrack = annotation_track,
    preAllocateTracks = list(track.height = 0.05),
    reduce = -1,
    self.link = 1,
    link.visible = eq$link_visible
  )

  # Add sector labels
  add_sector_labels()

  # Add chord color legend
  add_chord_legend(labels = legend_labels, colors = legend_colors)

  # Add annotation rings when sprinzl coords provided
  if (!is.null(sprinzl_coords)) {
    add_region_ring(setup$regions)
    add_nucleotide_ring(setup$residues)

    if (!is.null(mods)) {
      add_modification_ring(mods, sprinzl_coords, setup$order)
    }
  }

  if (!is.null(title)) {
    graphics::title(title)
  }

  circlize::circos.clear()
  if (!is.null(note)) {
    draw_chord_caption(note)
  }
  invisible(NULL)
}

#' Map pos1/pos2 to Sprinzl labels.
#'
#' @param chord_df Data frame with `from` and `to` columns (position as
#'   character).
#' @param sprinzl_coords Tibble from [read_sprinzl_coords()].
#'
#' @return `chord_df` with `from`/`to` replaced by Sprinzl labels. Rows
#'   where either position has no Sprinzl mapping are dropped.
#' @noRd
map_to_sprinzl <- function(chord_df, sprinzl_coords) {
  lookup <- sprinzl_coords |>
    dplyr::select("pos", "sprinzl_label") |>
    dplyr::distinct(.data$pos, .keep_all = TRUE) |>
    dplyr::filter(!is.na(.data$sprinzl_label)) |>
    dplyr::add_row(pos = charging_pos, sprinzl_label = "charging")

  chord_df$from_idx <- as.numeric(chord_df$from)
  chord_df$to_idx <- as.numeric(chord_df$to)

  chord_df <- chord_df |>
    dplyr::left_join(lookup, by = c("from_idx" = "pos")) |>
    dplyr::rename("from_label" = "sprinzl_label") |>
    dplyr::left_join(lookup, by = c("to_idx" = "pos")) |>
    dplyr::rename("to_label" = "sprinzl_label")

  # Drop pairs where either position has no mapping
  chord_df <- chord_df |>
    dplyr::filter(!is.na(.data$from_label), !is.na(.data$to_label))

  chord_df$from <- chord_df$from_label
  chord_df$to <- chord_df$to_label

  chord_df |>
    dplyr::select(-"from_idx", -"to_idx", -"from_label", -"to_label")
}

#' Set up chord diagram sectors from position pairs.
#' @noRd
setup_chord_sectors <- function(chord_df, sprinzl_coords = NULL) {
  if (!is.null(sprinzl_coords)) {
    # Use ALL non-NA Sprinzl positions as sectors
    all_labels <- sprinzl_coords |>
      dplyr::filter(!is.na(.data$sprinzl_label)) |>
      dplyr::pull(.data$sprinzl_label) |>
      unique()

    ordered <- order_sprinzl_positions(all_labels)
    sector_order <- levels(ordered)
    if ("charging" %in% c(chord_df$from, chord_df$to)) {
      sector_order <- c(sector_order, "charging")
    }

    # Build region mapping for the outer ring
    region_map <- sprinzl_coords |>
      dplyr::filter(!is.na(.data$sprinzl_label)) |>
      dplyr::select("sprinzl_label", "region") |>
      dplyr::distinct(.data$sprinzl_label, .keep_all = TRUE)

    regions <- stats::setNames(region_map$region, region_map$sprinzl_label)

    # Build residue mapping for the nucleotide ring
    residue_map <- sprinzl_coords |>
      dplyr::filter(!is.na(.data$sprinzl_label)) |>
      dplyr::select("sprinzl_label", "residue") |>
      dplyr::distinct(.data$sprinzl_label, .keep_all = TRUE)

    # The coordinate tables spell uridine as T; the palette and legend use U
    residues <- stats::setNames(
      chartr("T", "U", residue_map$residue),
      residue_map$sprinzl_label
    )

    # Neutral grid colors; region coloring goes on outer ring
    grid_col <- rep("grey90", length(sector_order))
    names(grid_col) <- sector_order
  } else {
    all_positions <- unique(c(chord_df$from, chord_df$to))
    # Sort positions numerically where possible
    numeric_pos <- suppressWarnings(as.numeric(all_positions))
    sector_order <- all_positions[order(numeric_pos, all_positions)]
    grid_col <- rep("grey70", length(sector_order))
    names(grid_col) <- sector_order
    regions <- NULL
    residues <- NULL
  }

  list(
    order = sector_order,
    grid_col = grid_col,
    regions = regions,
    residues = residues
  )
}

#' Build adjacency matrix from chord data.
#'
#' Creates a square matrix with all sector positions as rows/columns.
#' Positions without connections have all-zero rows/columns but still
#' appear as sectors in the diagram.
#' @noRd
build_adjacency_matrix <- function(chord_df, sector_order) {
  n <- length(sector_order)
  mat <- matrix(0, nrow = n, ncol = n)
  rownames(mat) <- sector_order
  colnames(mat) <- sector_order

  for (i in seq_len(nrow(chord_df))) {
    ri <- match(chord_df$from[i], sector_order)
    ci <- match(chord_df$to[i], sector_order)
    if (!is.na(ri) && !is.na(ci)) {
      mat[ri, ci] <- chord_df$value[i]
    }
  }

  mat
}

#' Build color matrix for adjacency matrix chord diagram.
#'
#' Maps per-chord colors into a matrix matching the adjacency matrix,
#' with transparency already applied.
#' @noRd
build_color_matrix <- function(
  chord_df,
  chord_colors,
  sector_order,
  transparency
) {
  n <- length(sector_order)
  # Default: fully transparent (no chord)
  col_mat <- matrix(
    grDevices::rgb(1, 1, 1, alpha = 0),
    nrow = n,
    ncol = n
  )
  rownames(col_mat) <- sector_order
  colnames(col_mat) <- sector_order

  for (i in seq_len(nrow(chord_df))) {
    ri <- match(chord_df$from[i], sector_order)
    ci <- match(chord_df$to[i], sector_order)
    if (!is.na(ri) && !is.na(ci)) {
      base_col <- grDevices::col2rgb(chord_colors[i]) / 255
      col_mat[ri, ci] <- grDevices::rgb(
        base_col[1],
        base_col[2],
        base_col[3],
        alpha = 1 - transparency
      )
    }
  }

  col_mat
}

#' Add sector labels to chord diagram.
#' @noRd
add_sector_labels <- function() {
  circlize::circos.track(
    track.index = 1,
    ylim = c(0, 1),
    panel.fun = function(x, y) {
      sector_name <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      ylim <- circlize::get.cell.meta.data("ylim")
      circlize::circos.text(
        mean(xlim),
        ylim[1] + 0.1,
        if (is_extra_column(sector_name)) "*" else sector_name,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 0.6
      )
    },
    bg.border = NA
  )
}

#' Add outer ring colored by structural region.
#' @noRd
add_region_ring <- function(regions) {
  region_palette <- region_colors()

  circlize::circos.track(
    ylim = c(0, 1),
    track.height = 0.05,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector_name <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      ylim <- circlize::get.cell.meta.data("ylim")

      rgn <- regions[sector_name]
      col <- if (is.na(rgn)) "grey70" else region_palette[rgn]

      circlize::circos.rect(
        xlim[1],
        ylim[1],
        xlim[2],
        ylim[2],
        col = col,
        border = NA
      )
    }
  )

  # Add legend for regions present in the data
  present_regions <- unique(stats::na.omit(regions))
  legend_colors <- region_palette[present_regions]

  # Deduplicate colors (e.g., acceptor-stem and acceptor-tail share a color)
  unique_colors <- !duplicated(legend_colors)
  legend_labels <- present_regions[unique_colors]
  legend_cols <- legend_colors[unique_colors]

  graphics::legend(
    "bottomleft",
    legend = legend_labels,
    fill = legend_cols,
    border = NA,
    bty = "n",
    cex = 0.7
  )
}

#' Add ring colored by reference nucleotide.
#' @noRd
add_nucleotide_ring <- function(residues) {
  nuc_palette <- nucleotide_colors()

  circlize::circos.track(
    ylim = c(0, 1),
    track.height = 0.05,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector_name <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      ylim <- circlize::get.cell.meta.data("ylim")

      nuc <- residues[sector_name]
      col <- if (is.na(nuc)) "grey90" else nuc_palette[nuc]

      circlize::circos.rect(
        xlim[1],
        ylim[1],
        xlim[2],
        ylim[2],
        col = col,
        border = NA
      )
    }
  )

  present_nucs <- unique(stats::na.omit(residues))
  legend_colors <- nuc_palette[present_nucs]

  graphics::legend(
    "topleft",
    legend = names(legend_colors),
    fill = legend_colors,
    border = NA,
    bty = "n",
    cex = 0.7
  )
}

#' Add ring highlighting modification positions.
#' @noRd
add_modification_ring <- function(mods, sprinzl_coords, sector_order) {
  # Map mod positions to Sprinzl labels
  lookup <- sprinzl_coords |>
    dplyr::select("pos", "sprinzl_label") |>
    dplyr::distinct(.data$pos, .keep_all = TRUE) |>
    dplyr::filter(!is.na(.data$sprinzl_label))

  mod_mapped <- mods |>
    dplyr::inner_join(lookup, by = "pos")

  mod_labels <- unique(mod_mapped$sprinzl_label)

  circlize::circos.track(
    ylim = c(0, 1),
    track.height = 0.05,
    bg.border = NA,
    panel.fun = function(x, y) {
      sector_name <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      ylim <- circlize::get.cell.meta.data("ylim")

      if (sector_name %in% mod_labels) {
        circlize::circos.rect(
          xlim[1],
          ylim[1],
          xlim[2],
          ylim[2],
          col = "#E41A1C",
          border = NA
        )
      }
    }
  )
}

#' Equalize sector widths by adding diagonal padding.
#'
#' Computes per-sector diagonal values so that every sector occupies the
#' same total width in the chord diagram (off-diagonal links + diagonal
#' padding = constant).
#'
#' @param mat Square adjacency matrix from `build_adjacency_matrix()`.
#' @return A list with `mat` (padded matrix) and `link_visible` (logical
#'   matrix; `FALSE` on diagonal entries used for padding).
#' @noRd
equalize_sectors <- function(mat) {
  n <- nrow(mat)
  link_total <- rowSums(mat) + colSums(mat)
  # Diagonal entries contribute to both row and column sums, so each
  # adds 2 * diag[i] to sector width. Solve for equal total widths:
  # link_total[i] + 2 * diag[i] = target
  target <- max(link_total) + 2
  diag_pad <- (target - link_total) / 2

  diag(mat) <- diag_pad

  link_visible <- matrix(TRUE, nrow = n, ncol = n)
  rownames(link_visible) <- rownames(mat)
  colnames(link_visible) <- colnames(mat)
  diag(link_visible) <- FALSE

  list(mat = mat, link_visible = link_visible)
}

#' Add a legend for chord colors.
#' @param labels Character vector of legend labels.
#' @param colors Character vector of colors matching `labels`.
#' @noRd
add_chord_legend <- function(labels, colors) {
  graphics::legend(
    "bottomright",
    legend = labels,
    fill = colors,
    border = NA,
    bty = "n",
    cex = 0.7
  )
}
