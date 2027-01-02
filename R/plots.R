# Plotting functions ----------------------------------------------------------

theme_markdown_axes <- function() {
  rlang::check_installed("ggtext", reason = "to render formatted axis labels.")
  theme(
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown()
  )
}

# Internal helpers for heatmap -------------------------------------------------

#' Choose text color for contrast against a diverging fill.
#' @noRd
compute_text_color <- function(values, color_limits) {
  threshold <- 0.4 * (color_limits[2] - color_limits[1]) / 2
  ifelse(
    is.na(values) | abs(values) <= threshold,
    "black",
    "white"
  )
}

#' Cluster refs using Ward's D2 on a wide value matrix.
#' @noRd
cluster_refs <- function(data, ref_col, value_col, threshold = NULL) {
  cluster_data <- data

  if (!is.null(threshold)) {
    # Find positions where any row exceeds the threshold
    informative <- cluster_data |>
      dplyr::group_by(.data$sprinzl_label) |>
      dplyr::filter(any(abs(.data[[value_col]]) > threshold)) |>
      dplyr::ungroup()

    if (nrow(informative) > 0) {
      cluster_data <- informative
    }
  }

  wide <- cluster_data |>
    dplyr::select(
      dplyr::all_of(c(ref_col, "sprinzl_label", value_col))
    ) |>
    tidyr::pivot_wider(
      names_from = "sprinzl_label",
      values_from = dplyr::all_of(value_col),
      values_fill = 0
    ) |>
    as.data.frame()

  rownames(wide) <- wide[[ref_col]]
  mat <- as.matrix(wide[, -1, drop = FALSE])
  mat[is.na(mat)] <- 0

  hc <- stats::hclust(stats::dist(mat), method = "ward.D2")
  rownames(mat)[hc$order]
}

#' Cluster refs within groups, returning ordered refs and group sizes.
#' @return A list with `ref_order` (character) and `group_sizes` (named
#'   integer vector with cumulative counts at each group boundary).
#' @noRd
cluster_refs_by_group <- function(
  data,
  ref_col,
  value_col,
  group_col,
  threshold = NULL
) {
  groups <- unique(data[[group_col]])
  groups <- sort(groups)

  ref_order <- character(0)
  group_sizes <- integer(0)

  for (g in groups) {
    group_data <- data[data[[group_col]] == g, , drop = FALSE]
    refs <- unique(group_data[[ref_col]])
    if (length(refs) > 1) {
      ordered <- cluster_refs(group_data, ref_col, value_col, threshold)
    } else {
      ordered <- refs
    }
    ref_order <- c(ref_order, setdiff(ordered, ref_order))
    group_sizes <- c(group_sizes, stats::setNames(length(ref_order), g))
  }

  list(ref_order = ref_order, group_sizes = group_sizes)
}

# Spell tRNA names one way on both sides of a match to a Sprinzl table: U in the
# anticodon, no "nuc-", which older yeast references and tables use, and
# "mito-tRNA-" for "mt-tRNA-" or "mt-". The "mito-" keeps nuclear and
# mitochondrial tRNAs from ever matching each other.
sprinzl_match_name <- function(x) {
  x <- sub("^nuc-", "", x)
  x <- sub(
    "^(mito|mt)-(tRNA-)?(?=[A-Za-z]+[0-9]?-[ACGTUN]{3}(-[0-9]+)*$)",
    "mito-tRNA-",
    x,
    perl = TRUE
  )
  anticodon_to_rna(x)
}

#' Prepare data for [plot_mod_heatmap()].
#'
#' Join Sprinzl coordinates to a bcerror delta tibble, optionally
#' annotate known modifications, order positions from 5' to 3' with
#' [order_sprinzl_positions()], and shorten tRNA names for display.
#'
#' @param data A tibble with at least `ref`, `pos`, and a value column
#'   (e.g., `delta` from [compute_bcerror_delta()]).
#' @param value_col Column name (string) for the fill value. Default
#'   `"delta"`.
#' @param ref_col Column name (string) for the tRNA reference. Default
#'   `"ref"`.
#' @param sprinzl_coords A tibble of Sprinzl coordinates from
#'   [read_sprinzl_coords()], with at least `trna_id`, `pos`, and
#'   `sprinzl_label` columns.
#' @param mods Optional tibble of modification annotations (e.g., from
#'   [modomics_mods()]) with at least `ref` and `pos` columns. When
#'   provided, a logical `has_mod` column is added.
#' @param strip_prefix Regex pattern to strip from `ref` before
#'   matching Sprinzl coordinates. Default `"^host-"`.
#' @param shorten_labels Logical; if `TRUE` (default), create a
#'   `trna_label` column with shortened names (e.g.,
#'   `"tRNA-Glu-TTC-1-1"` becomes `"Glu-TTC"`). tRNAs in `data` that would
#'   share a label keep more of their name, so each has its own.
#' @param bases Which bases to show. Some tRNAs have bases that Sprinzl
#'   numbering has no number for. `"standard"` leaves them out and names them
#'   in a message. `"all"` gives each its own column beside the base it
#'   follows, named like `"20b+1"`. Two tRNAs in the same such column both have
#'   an extra base there, but the two bases may not match. `"auto"` (default)
#'   shows all bases when every tRNA is for the same amino acid.
#'
#' @section How mitochondrial names are matched:
#' The bundled tables name mitochondrial tRNAs like `mito-tRNA-Phe-GAA`. Names
#' in `data` that start with `mt-`, such as `mt-Phe-GAA` or
#' `mt-tRNA-Phe-GAA-1-1`, match them too, and stay as they are in the result.
#' The numbers at the end say which gene copy a tRNA is. clover ignores a
#' `-1-1` that only one side has. When there are signs of a second copy, such
#' as `-2-1`, it can't tell which copy is meant, so it leaves the tRNA out and
#' says so. A mitochondrial name never matches a nuclear tRNA.
#'
#' @return A tibble ready for [plot_mod_heatmap()], with
#'   `sprinzl_label` as an ordered factor and optionally `has_mod` and
#'   `trna_label` columns.
#'
#' @export
#'
#' @examples
#' bcerror_rds <- readRDS(clover_example("ecoli/bcerror_summary.rds"))
#' bcerror_delta <- compute_bcerror_delta(
#'   bcerror_rds$bcerror_summary, delta = wt - tb
#' )
#' sprinzl <- read_sprinzl_coords(
#'   clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
#' )
#' prep_mod_heatmap(bcerror_delta, sprinzl_coords = sprinzl)
prep_mod_heatmap <- function(
  data,
  value_col = "delta",
  ref_col = "ref",
  sprinzl_coords,
  mods = NULL,
  strip_prefix = "^host-",
  shorten_labels = TRUE,
  bases = c("auto", "standard", "all")
) {
  bases <- match.arg(bases)
  trna <- sub(strip_prefix, "", shown_names(data, ref_col))

  # Join Sprinzl coordinates
  placed <- place_bases(
    trna = trna,
    pos = data$pos,
    sprinzl_coords = sprinzl_coords,
    bases = bases
  )
  result <- dplyr::mutate(
    data,
    trna_id = placed$bases$trna_id,
    sprinzl_label = placed$bases$column
  )
  result$.trna <- trna
  if ("global_index" %in% names(sprinzl_coords)) {
    result$global_index <- placed$bases$global_index
  }
  if (any(is_extra_column(result$sprinzl_label))) {
    result$residue <- placed$bases$residue
  }
  result <- dplyr::filter(result, !is.na(.data$sprinzl_label))

  # Annotate modifications
  if (!is.null(mods)) {
    mod_positions <- mods |>
      dplyr::distinct(.data$ref, .data$pos) |>
      dplyr::mutate(has_mod = TRUE)

    result <- dplyr::left_join(result, mod_positions, by = c("ref", "pos")) |>
      dplyr::mutate(has_mod = tidyr::replace_na(.data$has_mod, FALSE))
    if (!is.null(get_source(mods))) {
      result <- record_source(
        result,
        list(has_mod = new_entry(name_mods(mods)))
      )
    }
  }

  # Order positions from 5' to 3'
  result <- dplyr::mutate(
    result,
    sprinzl_label = order_sprinzl_positions(.data$sprinzl_label)
  )

  # Strip prefix from ref for display
  result <- dplyr::mutate(
    result,
    !!ref_col := sub(strip_prefix, "", .data[[ref_col]])
  )

  # Shorten tRNA names
  if (shorten_labels) {
    result <- dplyr::mutate(
      result,
      trna_label = plot_trna_labels(.data$.trna)
    )
  }

  # Rows of the heatmap can be named by either column
  left_out <- placed$left_out
  left_out$row <- left_out$trna
  if (shorten_labels) {
    left_out$row <- result$trna_label[match(left_out$trna, result$.trna)]
  }

  # Sort alphabetically so cluster = FALSE gives a sensible default order
  dplyr::arrange(result, .data$.trna) |>
    dplyr::select(-".trna") |>
    set_left_out(left_out)
}

#' Plot a delta-signal modification heatmap.
#'
#' Create a diverging heatmap of modification signal changes (e.g., mutant
#' minus wild-type) across tRNA families and Sprinzl positions. Rows can be
#' optionally clustered using Ward's D2 hierarchical clustering.
#'
#' @param data A data frame with at least three columns: one for tRNA
#'   family/reference (y-axis), one for Sprinzl position labels (x-axis),
#'   and one for the fill value.
#' @param value_col Column name (string) for fill values. Default `"value"`.
#' @param ref_col Column name (string) for tRNA families (y-axis). Default
#'   `"ref"`.
#' @param cluster Logical; cluster rows with Ward's D2? Default `TRUE`.
#' @param color_limits Numeric vector of length 2 giving symmetric limits
#'   for the color scale. Default `c(-0.25, 0.25)`.
#' @param color_low Color for negative values. Default `"#0072B2"` (blue).
#' @param color_high Color for positive values. Default `"#D55E00"`
#'   (vermillion).
#' @param na_value Color for missing positions. Default `"gray80"`.
#' @param square Logical; use `coord_fixed(ratio = 1)`? Default `TRUE`.
#' @param label_col Column name (string) with text labels to overlay on
#'   tiles (e.g., nucleotide letters). Default `NULL` (no labels).
#' @param label_min Minimum `abs(value)` to show a label. Default `0.05`.
#' @param label_size Font size for tile labels. Default `2.5`.
#' @param highlight_col Column name (string) of a logical column; `TRUE`
#'   cells get a dot overlay. Default `NULL` (no dots).
#' @param highlight_size Dot size for highlighted cells. Default `0.4`.
#' @param highlight_offset Numeric vector of length 2 giving x/y offsets
#'   from tile center for highlight dots. Default `c(-0.35, 0.35)`.
#' @param cluster_threshold Numeric threshold for noise filtering during
#'   clustering. When non-NULL, only positions where any row has
#'   `abs(value) > cluster_threshold` are used to build the distance
#'   matrix. Falls back to all positions if nothing passes. Default
#'   `NULL`.
#' @param group_col Column name (string) for group-aware clustering. When
#'   provided, rows are clustered within each group and horizontal divider
#'   lines separate groups. Default `NULL`.
#' @param divider_linewidth Line width for group dividers. Default `0.8`.
#' @param fill_name Legend title for the fill scale. Default
#'   `waiver()` (ggplot2 default).
#' @param fill_breaks Numeric vector of legend breaks for the fill
#'   scale. Default `waiver()` (ggplot2 default).
#' @param caption Explanatory text displayed below the plot. Default
#'   `NULL`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot how
#'   many tRNAs and bases [prep_mod_heatmap()] or [prep_group_heatmap()] left
#'   out, and put `*` beside each tRNA with bases left out. Nothing is added
#'   when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Any value with one number per tRNA and position, usually a difference in
#' base-calling error or in modification calls. It starts from the `bcerror`,
#' `mod_calls` and `pileup` files of the pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' df <- tidyr::expand_grid(
#'   ref = paste0("tRNA-", c("Ala", "Gly", "Ser")),
#'   sprinzl_label = as.character(1:10)
#' )
#' df$value <- rnorm(nrow(df), sd = 0.1)
#' plot_mod_heatmap(df)
plot_mod_heatmap <- function(
  data,
  value_col = "value",
  ref_col = "ref",
  cluster = TRUE,
  color_limits = c(-0.25, 0.25),
  color_low = "#0072B2",
  color_high = "#D55E00",
  na_value = "gray80",
  square = TRUE,
  label_col = NULL,
  label_min = 0.05,
  label_size = 2.5,
  highlight_col = NULL,
  highlight_size = 0.4,
  highlight_offset = c(-0.35, 0.35),
  cluster_threshold = NULL,
  group_col = NULL,
  divider_linewidth = 0.8,
  fill_name = waiver(),
  fill_breaks = waiver(),
  caption = NULL,
  show_left_out = TRUE,
  source_note = NULL
) {
  data[[ref_col]] <- shown_names(data, ref_col)

  # --- what the data preparation left out ---
  shown <- unique(as.character(data[[ref_col]]))
  left_out <- get_left_out(data)
  left_out <- left_out[
    left_out$kind == "tRNA" |
      left_out$trna %in% shown |
      left_out$row %in% shown,
  ]
  marked <- intersect(
    shown,
    c(left_out$trna, left_out$row)[rep(left_out$kind == "base", 2)]
  )
  source <- source_line(
    describe_source(data, value_col),
    details = c(
      if (!is.null(highlight_col)) {
        paste0(
          "Dots: ",
          find_entry(data, highlight_col)$type %||% highlight_col
        )
      },
      "Gray: no data",
      if (!is.null(color_limits)) {
        paste("Colors stop at", paste(color_limits, collapse = " and "))
      }
    ),
    data = data,
    source_note = source_note
  )
  caption <- plot_note(
    source,
    left_out,
    caption,
    marked = length(marked) > 0,
    show_left_out = show_left_out
  )
  if (inherits(fill_name, "waiver")) {
    fill_name <- name_quantity(data, value_col)
  }
  if (any(is_extra_column(data$sprinzl_label))) {
    letters_shown <- "residue" %in% names(data) && is.null(label_col)
    caption <- paste(
      c(
        caption,
        paste0(
          "* on the axis, ",
          if (letters_shown) "boxed letter" else "box",
          " in the plot: a base with no Sprinzl number"
        )
      ),
      collapse = "\n"
    )
  }

  # --- order x-axis by Sprinzl position ---
  if (!is.factor(data$sprinzl_label)) {
    data$sprinzl_label <- order_sprinzl_positions(data$sprinzl_label)
  }

  # --- cluster rows ---
  refs <- unique(data[[ref_col]])

  if (cluster && length(refs) > 1 && !is.null(group_col)) {
    grouped <- cluster_refs_by_group(
      data,
      ref_col,
      value_col,
      group_col,
      cluster_threshold
    )
    ref_order <- grouped$ref_order
    group_sizes <- grouped$group_sizes
  } else if (cluster && length(refs) > 1) {
    ref_order <- cluster_refs(data, ref_col, value_col, cluster_threshold)
    group_sizes <- NULL
  } else {
    ref_order <- refs
    group_sizes <- NULL
  }

  # --- complete grid so missing cells show as gray ---
  all_positions <- levels(data$sprinzl_label)
  complete_grid <- tidyr::expand_grid(
    !!ref_col := ref_order,
    sprinzl_label = all_positions
  )

  plot_data <- dplyr::left_join(
    complete_grid,
    data,
    by = c(ref_col, "sprinzl_label")
  ) |>
    dplyr::mutate(
      sprinzl_label = factor(.data$sprinzl_label, levels = all_positions),
      !!ref_col := factor(.data[[ref_col]], levels = rev(ref_order))
    )

  # --- build plot ---
  p <- ggplot(
    plot_data,
    aes(
      x = .data$sprinzl_label,
      y = .data[[ref_col]],
      fill = .data[[value_col]]
    )
  ) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(
      low = color_low,
      mid = "white",
      high = color_high,
      midpoint = 0,
      na.value = na_value,
      limits = color_limits,
      oob = scales::squish,
      name = fill_name,
      breaks = fill_breaks
    ) +
    labs(x = "Sprinzl Position", y = "", caption = caption) +
    cowplot::theme_cowplot() +
    theme(
      axis.title.x = element_text(size = rel(0.6)),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
      axis.text.y = element_text(size = rel(0.6)),
      legend.position = "bottom",
      legend.justification = c(1, 0),
      legend.direction = "horizontal",
      legend.key.width = grid::unit(1, "cm"),
      legend.key.height = grid::unit(0.3, "cm"),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8)
    )

  # --- mark tRNAs with bases not shown, and bases with no number ---
  if (show_left_out && length(marked) > 0) {
    p <- p +
      scale_y_discrete(
        labels = function(x) ifelse(x %in% marked, paste(x, "*"), x)
      )
  }
  if (any(is_extra_column(all_positions))) {
    extra <- plot_data[
      is_extra_column(as.character(plot_data$sprinzl_label)) &
        !is.na(plot_data[[value_col]]),
    ]
    # At the size of the numbers, an asterisk is too small to see
    star <- "*"
    if (rlang::is_installed("ggtext")) {
      star <- "<span style='font-size:13pt'>\\*</span>"
      p <- p +
        theme(
          axis.text.x = ggtext::element_markdown(
            angle = 45,
            hjust = 1,
            size = 5
          )
        )
    }
    p <- p +
      scale_x_discrete(
        labels = function(x) ifelse(is_extra_column(x), star, x)
      ) +
      geom_tile(data = extra, color = "black", linewidth = 0.4)
    if ("residue" %in% names(extra) && is.null(label_col)) {
      p <- p +
        geom_text(
          data = extra,
          aes(label = .data$residue),
          size = label_size
        )
    }
  }

  # --- text labels ---
  if (!is.null(label_col)) {
    plot_data <- dplyr::mutate(
      plot_data,
      .label_display = dplyr::if_else(
        is.na(.data[[value_col]]) | abs(.data[[value_col]]) < label_min,
        NA_character_,
        as.character(.data[[label_col]])
      ),
      .text_color = compute_text_color(.data[[value_col]], color_limits)
    )

    p <- p +
      geom_text(
        data = plot_data,
        aes(label = .data$.label_display, color = .data$.text_color),
        size = label_size,
        fontface = "bold",
        na.rm = TRUE,
        inherit.aes = TRUE,
        show.legend = FALSE
      ) +
      scale_color_identity()
  }

  # --- highlight dots ---
  if (!is.null(highlight_col)) {
    highlight_data <- plot_data[
      !is.na(plot_data[[highlight_col]]) &
        plot_data[[highlight_col]] == TRUE &
        !is.na(plot_data[[value_col]]),
    ]

    if (nrow(highlight_data) > 0) {
      p <- p +
        geom_point(
          data = highlight_data,
          aes(
            x = as.numeric(.data$sprinzl_label) + highlight_offset[1],
            y = as.numeric(.data[[ref_col]]) + highlight_offset[2]
          ),
          color = "black",
          size = highlight_size,
          inherit.aes = FALSE
        )
    }
  }

  # --- group dividers ---
  if (!is.null(group_sizes)) {
    n_refs <- length(ref_order)
    for (i in seq_along(group_sizes)[-length(group_sizes)]) {
      # y-axis is reversed, so divider is at n_refs - boundary + 0.5
      boundary <- group_sizes[i]
      p <- p +
        geom_hline(
          yintercept = n_refs - boundary + 0.5,
          color = "black",
          linewidth = divider_linewidth
        )
    }
  }

  # --- caption theme ---
  if (!is.null(caption)) {
    p <- p + theme_plot_note()
  }

  if (square) {
    p <- p + coord_fixed(ratio = 1)
  }

  p
}

#' Plot a volcano plot of differential expression results.
#'
#' Creates a volcano plot from the tibble returned by
#' [tidy_deseq_results()]. Significant points are labeled with
#' [ggrepel::geom_text_repel()].
#'
#' @param data A tibble from [tidy_deseq_results()] with at least
#'   `log2FoldChange`, `padj`, and `significant` columns.
#' @param lab_col Column name (string) used for point labels. Default
#'   `"ref"`.
#' @param padj_cutoff Numeric; draws a dashed horizontal line at
#'   `-log10(padj_cutoff)`. Default `0.05`.
#' @param max_overlaps Maximum number of overlapping labels passed to
#'   [ggrepel::geom_text_repel()]. Default `20`.
#' @param point_size Numeric size for [ggplot2::geom_point()]. Default
#'   `1.5`.
#' @param label_size Numeric size for [ggrepel::geom_text_repel()].
#'   Default `3`.
#' @param sig_color Color for significant points. Default `"#D55E00"`.
#' @param nonsig_color Color for non-significant points. Default
#'   `"grey60"`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Read counts for each tRNA, charged and uncharged together, compared with
#' DESeq2. It starts from the `charging.cpm` files of the pipeline. See [What
#' clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' res <- tibble::tibble(
#'   ref = paste0("tRNA-", 1:10),
#'   log2FoldChange = rnorm(10),
#'   pvalue = c(rep(0.001, 3), rep(0.5, 7)),
#'   padj = c(rep(0.01, 3), rep(0.8, 7)),
#'   significant = c(rep(TRUE, 3), rep(FALSE, 7))
#' )
#' plot_volcano(res)
plot_volcano <- function(
  data,
  lab_col = "ref",
  padj_cutoff = 0.05,
  max_overlaps = 20,
  point_size = 1.5,
  label_size = 3,
  sig_color = "#D55E00",
  nonsig_color = "grey60",
  show_left_out = TRUE,
  source_note = NULL
) {
  source <- source_line(
    describe_source(data, label = "log2FoldChange", compares = TRUE),
    details = c(
      paste("Dashed line: adjusted p-value", padj_cutoff),
      "Colored: significant tRNAs"
    ),
    data = data,
    source_note = source_note
  )
  rlang::check_installed("ggrepel", reason = "to label significant points.")
  data[[lab_col]] <- shown_names(data, lab_col)

  left_out <- dplyr::bind_rows(
    find_missing_values(
      data,
      "log2FoldChange",
      data[[lab_col]],
      "No fold change",
      kind = "tRNA"
    ),
    find_missing_values(
      data[!is.na(data$log2FoldChange), ],
      "padj",
      data[[lab_col]][!is.na(data$log2FoldChange)],
      "No adjusted p-value",
      kind = "tRNA"
    )
  )
  data <- dplyr::filter(
    data,
    !is.na(.data$log2FoldChange),
    !is.na(.data$padj)
  )

  p <- ggplot(data, aes(x = .data$log2FoldChange, y = -log10(.data$padj))) +
    geom_point(
      aes(color = .data$significant),
      size = point_size,
      alpha = 0.7
    ) +
    ggrepel::geom_text_repel(
      data = function(x) dplyr::filter(x, .data$significant),
      aes(label = .data[[lab_col]]),
      size = label_size,
      max.overlaps = max_overlaps
    ) +
    scale_color_manual(
      values = stats::setNames(
        c(nonsig_color, sig_color),
        c(FALSE, TRUE)
      )
    ) +
    geom_vline(xintercept = 0, color = "grey80") +
    geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed",
      color = "grey40"
    ) +
    labs(
      x = "log<sub>2</sub> fold change in abundance",
      y = "\u2212log<sub>10</sub>(adjusted p-value)"
    ) +
    cowplot::theme_cowplot() +
    theme(legend.position = "none") +
    theme_markdown_axes()

  add_plot_note(p, source, left_out, show_left_out)
}

#' Plot abundance changes versus charging ratio changes.
#'
#' Creates a scatter plot comparing tRNA abundance changes (from DESeq2)
#' with charging ratio changes on a single plot. The color and shape of a
#' point say which of the two changed significantly: abundance, charging,
#' both or neither. tRNAs with a significant change are labeled with
#' [ggrepel::geom_text_repel()].
#'
#' Showing which charging changes are significant takes adjusted p-values,
#' which [test_charging_diffs()] calculates and [compute_charging_diffs()]
#' does not. Without them, the points show abundance changes only, and a line
#' under the plot says that charging was not tested.
#'
#' @param deseq_res A tibble from [tidy_deseq_results()] with at least
#'   `ref`, `log2FoldChange`, and `padj` columns. When `error_bars` is
#'   `TRUE`, an `lfcSE` column is also expected.
#' @param charging_diffs The `per_trna` tibble from [test_charging_diffs()],
#'   or a tibble from [compute_charging_diffs()]. Needs `ref` and `diff`
#'   columns, and a `padj` column to show which charging changes are
#'   significant.
#' @param lab_col Column name (string) used for point labels. Default
#'   `"ref"`.
#' @param padj_cutoff Numeric; significance threshold for `padj`, used for
#'   both abundance and charging. Default `0.05`.
#' @param max_overlaps Maximum number of overlapping labels passed to
#'   [ggrepel::geom_text_repel()]. Default `20`.
#' @param point_size Numeric size for [ggplot2::geom_point()]. Default
#'   `2`.
#' @param label_size Numeric size for [ggrepel::geom_text_repel()].
#'   Default `3`.
#' @param shorten Logical; if `TRUE` (default), shorten tRNA names in
#'   point labels, such as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that
#'   would share a label keep more of their name, so each has its own.
#' @param source_col Optional column name (string) for faceting, e.g.,
#'   `"source"` to separate host and phage tRNAs. When provided, the
#'   column must exist in `deseq_res`. Default `NULL`.
#' @param error_bars Logical; if `TRUE` (default), draw horizontal
#'   error bars for the abundance change (`lfcSE`) on labeled points.
#'   Requires an `lfcSE` column in `deseq_res`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Charged and uncharged read counts for each tRNA. It starts from the
#' `charging.cpm` files of the pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' deseq_res <- tibble::tibble(
#'   ref = paste0("tRNA-", 1:6),
#'   log2FoldChange = c(1, -1, 0.5, -0.5, 2, -2),
#'   padj = c(0.01, 0.02, 0.5, 0.6, 0.001, 0.003)
#' )
#' charging_diffs <- tibble::tibble(
#'   ref = paste0("tRNA-", 1:6),
#'   diff = c(0.1, -0.02, 0.05, -0.3, -0.2, 0.15),
#'   padj = c(0.03, 0.7, 0.4, 0.001, 0.01, 0.02)
#' )
#' plot_abundance_charging(deseq_res, charging_diffs)
plot_abundance_charging <- function(
  deseq_res,
  charging_diffs,
  lab_col = "ref",
  padj_cutoff = 0.05,
  max_overlaps = 20,
  point_size = 2,
  label_size = 3,
  shorten = TRUE,
  source_col = NULL,
  error_bars = TRUE,
  show_left_out = TRUE,
  source_note = NULL
) {
  charging_tested <- "padj" %in% names(charging_diffs)
  shown <- list(
    describe_source(deseq_res, label = "log2FoldChange", compares = TRUE),
    describe_source(charging_diffs, label = "diff", compares = TRUE)
  )
  shown[[2]][1] <- sub(read_counts_type, "charging", shown[[2]][1])
  if (identical(shown[[1]][-1], shown[[2]][-1])) {
    shown <- c(paste(shown[[1]][1], "and", shown[[2]][1]), shown[[1]][-1])
  } else {
    shown <- vapply(shown, paste, "", collapse = ", ")
    shown <- paste(shown, collapse = "; ")
  }
  source <- source_line(
    shown,
    details = c(
      paste(
        if (charging_tested) {
          "Colored: adjusted p-value below"
        } else {
          "Colored: adjusted p-value for abundance below"
        },
        padj_cutoff
      ),
      if (error_bars) "Bars: 1 standard error of the fold change"
    ),
    data = charging_diffs,
    source_note = source_note
  )
  rlang::check_installed("ggrepel", reason = "to label significant points.")

  # Both tables can have a `padj` column, so keep charging's under its own name
  charging_diffs <- charging_diffs |>
    dplyr::mutate(
      ref = as.character(.data$ref),
      charging_padj = if (charging_tested) .data$padj else NA_real_
    ) |>
    dplyr::select(!dplyr::any_of(setdiff(names(deseq_res), "ref")))

  data <- deseq_res |>
    dplyr::mutate(ref = as.character(.data$ref)) |>
    dplyr::inner_join(charging_diffs, by = "ref")
  if (nrow(data) == 0 && nrow(deseq_res) > 0 && nrow(charging_diffs) > 0) {
    cli_abort(c(
      "No tRNA name in {.arg deseq_res} matches {.arg charging_diffs}.",
      i = "{.arg deseq_res} has names like {.val {deseq_res$ref[1]}}.",
      i = "{.arg charging_diffs} has names like {.val {charging_diffs$ref[1]}}."
    ))
  }
  only <- list(
    "No charging result" = shown_names(deseq_res)[
      !deseq_res$ref %in% charging_diffs$ref
    ],
    "No abundance result" = as.character(shown_names(charging_diffs))[
      !charging_diffs$ref %in% deseq_res$ref
    ]
  )
  left_out <- dplyr::bind_rows(
    new_left_out(
      kind = rep("tRNA", sum(lengths(only))),
      trna = unlist(only, use.names = FALSE),
      item = rep(NA_character_, sum(lengths(only))),
      why = rep(names(only), lengths(only))
    ),
    find_missing_values(
      data,
      "log2FoldChange",
      shown_names(data),
      "No fold change",
      kind = "tRNA"
    ),
    find_missing_values(
      data[!is.na(data$log2FoldChange), ],
      "diff",
      shown_names(data)[!is.na(data$log2FoldChange)],
      "No charging difference",
      kind = "tRNA"
    )
  )
  data <- dplyr::filter(
    data,
    !is.na(.data$log2FoldChange),
    !is.na(.data$diff)
  )

  labels <- shown_names(data, lab_col)
  data$.plot_label <- if (shorten) plot_trna_labels(labels) else labels

  data <- dplyr::mutate(
    data,
    significant = !is.na(.data$padj) & .data$padj < padj_cutoff,
    charging_significant = !is.na(.data$charging_padj) &
      .data$charging_padj < padj_cutoff,
    change = dplyr::case_when(
      .data$significant & .data$charging_significant ~ "both",
      .data$significant ~ "abundance",
      .data$charging_significant ~ "charging",
      .default = "neither"
    )
  )

  change_colors <- c(
    abundance = "#0072B2",
    charging = "#D55E00",
    both = "#CC79A7",
    neither = "grey60"
  )
  change_shapes <- c(abundance = 17, charging = 15, both = 16, neither = 1)
  change_labels <- if (charging_tested) {
    c(
      abundance = "Abundance only",
      charging = "Charging only",
      both = "Both",
      neither = "Neither"
    )
  } else {
    c(abundance = "Abundance", neither = "Abundance not significant")
  }

  # Only include kinds of change present in the data
  present <- intersect(names(change_labels), unique(data[["change"]]))

  p <- ggplot(data, aes(x = .data$log2FoldChange, y = .data$diff)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40")

  # Error bars on labeled points
  has_lfcse <- "lfcSE" %in% names(data)
  if (error_bars && has_lfcse) {
    p <- p +
      geom_errorbar(
        data = function(x) dplyr::filter(x, .data$change != "neither"),
        aes(
          xmin = .data$log2FoldChange - .data$lfcSE,
          xmax = .data$log2FoldChange + .data$lfcSE
        ),
        orientation = "y",
        # End caps would look like errors in charging
        width = 0,
        linewidth = 0.3,
        alpha = 0.4,
        color = "grey40"
      )
  }

  p <- p +
    geom_point(
      aes(color = .data$change, shape = .data$change),
      size = point_size,
      alpha = 0.7
    ) +
    ggrepel::geom_text_repel(
      data = function(x) dplyr::filter(x, .data$change != "neither"),
      aes(label = .data$.plot_label),
      size = label_size,
      max.overlaps = max_overlaps
    ) +
    scale_color_manual(
      values = change_colors[present],
      breaks = present,
      labels = change_labels[present]
    ) +
    scale_shape_manual(
      values = change_shapes[present],
      breaks = present,
      labels = change_labels[present]
    ) +
    labs(
      x = "log<sub>2</sub> Fold Change (abundance)",
      y = "Charging ratio difference",
      color = "Significant change",
      shape = "Significant change"
    ) +
    cowplot::theme_cowplot() +
    guides(
      color = guide_legend(nrow = 2),
      shape = guide_legend(nrow = 2)
    ) +
    theme(legend.position = "bottom") +
    theme_markdown_axes()

  if (!is.null(source_col)) {
    p <- p +
      facet_wrap(vars(.data[[source_col]]), scales = "free")
  }

  add_plot_note(
    p,
    source,
    left_out,
    show_left_out,
    caption = if (!charging_tested) "Charging changes were not tested."
  )
}

#' Plot per-tRNA charging ratio differences.
#'
#' Create a dot plot with error bars showing the difference in charging
#' ratio between two conditions for each tRNA. Consumes the tibble
#' returned by [compute_charging_diffs()].
#'
#' @param data A tibble from [compute_charging_diffs()] with at least
#'   `ref` (factor), `diff`, and `se_diff` columns.
#' @param point_size Numeric size for [ggplot2::geom_point()]. Default
#'   `2.5`.
#' @param source_col Optional column name (string) for faceting, e.g.,
#'   `"source"` to separate host and phage tRNAs. Default `NULL`.
#' @param label_col Column name (string) to use for y-axis labels.
#'   Default `"ref"`.
#' @param shorten Logical; if `TRUE` (default), shorten tRNA names on
#'   the y-axis, such as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that
#'   would share a label keep more of their name, so each has its own.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Charged and uncharged read counts for each tRNA. It starts from the
#' `charging.cpm` files of the pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' df <- tibble::tibble(
#'   ref = forcats::fct_inorder(paste0("tRNA-", 1:5)),
#'   diff = c(-0.1, -0.05, 0.02, 0.08, 0.15),
#'   se_diff = rep(0.03, 5)
#' )
#' plot_charging_diffs(df)
plot_charging_diffs <- function(
  data,
  point_size = 2.5,
  source_col = NULL,
  label_col = "ref",
  shorten = TRUE,
  show_left_out = TRUE,
  source_note = NULL
) {
  source <- source_line(
    describe_source(data, label = "diff", compares = TRUE),
    details = c(
      "Charging ratio: charged reads / all reads",
      "Bars: 1 standard error on each side"
    ),
    data = data,
    source_note = source_note
  )
  left_out <- find_missing_values(
    data,
    "diff",
    shown_names(data, label_col),
    "No charging difference",
    kind = "tRNA"
  )
  labels <- shown_names(data, label_col)
  data$.plot_label <- if (shorten) plot_trna_labels(labels) else labels

  # Labels are made first, so that they don't depend on what is left out
  data <- dplyr::filter(data, !is.na(.data$diff))

  p <- ggplot(
    data,
    aes(x = .data$diff, y = stats::reorder(.data$.plot_label, .data$diff))
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_point(size = point_size) +
    geom_linerange(aes(
      xmin = .data$diff - .data$se_diff,
      xmax = .data$diff + .data$se_diff
    )) +
    labs(
      x = "Difference in charging ratio",
      y = ""
    ) +
    cowplot::theme_minimal_vgrid()

  if (!is.null(source_col)) {
    p <- p +
      facet_wrap(vars(.data[[source_col]]), scales = "free_y")
  }

  add_plot_note(p, source, left_out, show_left_out)
}

#' Plot per-tRNA charging ratios.
#'
#' Create a box-and-jitter plot of raw charging ratios grouped by
#' condition.
#'
#' @param data A tibble with at least `ref`, `charging_ratio`, and the
#'   column named by `group_col`. Compute `charging_ratio` from
#'   [read_charging()] output as
#'   `counts_charged / (counts_charged + counts_uncharged)`.
#' @param group_col Column name (string) for the x-axis grouping
#'   variable (e.g., `"condition"`). Default `"condition"`.
#' @param facet_col Optional column name (string) for faceting (e.g.,
#'   `"strain"`). Default `NULL`.
#' @param shorten Logical; if `TRUE` (default), shorten tRNA names in
#'   panel titles, such as `"tRNA-Leu-CAG-1-1"` to `"Leu-CAG"`. tRNAs that
#'   would share a label keep more of their name, so each has its own.
#' @param point_size Numeric size for [ggplot2::geom_jitter()]. Default
#'   `0.8`.
#' @param point_alpha Numeric alpha for jittered points. Default `0.4`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Charged and uncharged read counts for each tRNA. It starts from the
#' `charging.cpm` files of the pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' df <- tibble::tibble(
#'   ref = rep(paste0("tRNA-Ala-AGC-", 1:3, "-1"), each = 6),
#'   condition = rep(c("ctl", "inf"), each = 3, times = 3),
#'   charging_ratio = runif(18, 0.3, 0.9)
#' )
#' plot_charging_ratios(df)
plot_charging_ratios <- function(
  data,
  group_col = "condition",
  facet_col = NULL,
  shorten = TRUE,
  point_size = 0.8,
  point_alpha = 0.4,
  show_left_out = TRUE,
  source_note = NULL
) {
  source <- source_line(
    c(
      describe_source(data, label = "charging_ratio"),
      describe_values(data, group_col, group_col) %||% describe_samples(data)
    ),
    details = c(
      "Charging ratio: charged reads / all reads",
      "Dots: samples"
    ),
    data = data,
    source_note = source_note
  )
  left_out <- find_missing_values(
    data,
    "charging_ratio",
    shown_names(data),
    "No charging ratio"
  )
  if ("sample_id" %in% names(data)) {
    left_out$item <- as.character(data$sample_id[is.na(data$charging_ratio)])
  }
  labels <- shown_names(data)
  data$.plot_label <- if (shorten) plot_trna_labels(labels) else labels

  data <- dplyr::filter(data, !is.na(.data$charging_ratio))

  p <- ggplot(
    data,
    aes(x = .data[[group_col]], y = .data$charging_ratio)
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(
      width = 0.2,
      size = point_size,
      alpha = point_alpha
    ) +
    facet_wrap(vars(.data$.plot_label), scales = "free_y") +
    labs(
      x = NULL,
      y = "Charging ratio (charged / all reads)"
    ) +
    cowplot::theme_cowplot() +
    theme(
      strip.text = element_text(size = rel(0.7)),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  if (!is.null(facet_col)) {
    p <- p +
      facet_wrap(
        vars(.data$.plot_label, .data[[facet_col]]),
        scales = "free_y"
      )
  }

  add_plot_note(p, source, left_out, show_left_out)
}

#' Plot per-position base-calling error profiles.
#'
#' Create a line plot of per-position base-calling error rates, faceted
#' by tRNA and colored by condition. Optionally overlay vertical dashed
#' lines at known modification positions.
#'
#' @param data A summarized bcerror tibble with columns `ref`, `pos`,
#'   `condition`, and `mean_error`.
#' @param refs Character vector of tRNA names to plot (filters
#'   `data$ref`). If `NULL` (default), all tRNAs are plotted.
#' @param mods Optional tibble with `ref` and `pos` columns marking
#'   modification positions (e.g., from [modomics_mods()]).
#' @param colors Named character vector of colors for conditions.
#'   Default `c(ctl = "#0072B2", inf = "#D55E00")`. Conditions without a
#'   named color get one from a colorblind-friendly palette.
#' @param ncol Number of columns for [ggplot2::facet_wrap()]. Default
#'   `1`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Base-calling error at each position, averaged over replicates. It starts from
#' the `bcerror` files of the pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' df <- tidyr::expand_grid(
#'   ref = c("tRNA-Ala", "tRNA-Gly"),
#'   pos = 1:20,
#'   condition = c("ctl", "inf")
#' )
#' df$mean_error <- runif(nrow(df), 0, 0.3)
#' plot_bcerror_profile(df)
plot_bcerror_profile <- function(
  data,
  refs = NULL,
  mods = NULL,
  colors = c(ctl = "#0072B2", inf = "#D55E00"),
  ncol = 1,
  show_left_out = TRUE,
  source_note = NULL
) {
  # `refs` can hold new or aligned names
  data$.trna <- shown_names(data)
  absent <- setdiff(refs, c(as.character(data$ref), as.character(data$.trna)))
  if (length(absent) > 0 && length(absent) == length(unique(refs))) {
    cli_abort(c(
      "No tRNA name in {.arg refs} matches {.arg data}.",
      i = "{.arg refs} has names like {.val {refs[1]}}.",
      i = "{.arg data} has names like {.val {data$ref[1]}}."
    ))
  }
  if (!is.null(refs)) {
    data <- dplyr::filter(data, .data$ref %in% refs | .data$.trna %in% refs)
  }
  colors <- fill_condition_colors(colors, data$condition)

  no_error <- find_missing_values(
    data,
    "mean_error",
    data$.trna,
    "No error rate"
  )
  no_error$item <- paste("position", data$pos[is.na(data$mean_error)])
  left_out <- dplyr::bind_rows(
    new_left_out(
      kind = rep("tRNA", length(absent)),
      trna = absent,
      item = rep(NA_character_, length(absent)),
      why = rep(
        paste("Not in the data, which has names like", data$ref[1]),
        length(absent)
      )
    ),
    no_error
  )
  data <- dplyr::filter(data, !is.na(.data$mean_error))

  p <- ggplot(
    data,
    aes(x = .data$pos, y = .data$mean_error, color = .data$condition)
  ) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 0.8)

  if (!is.null(mods)) {
    if (!is.null(refs)) {
      mods <- dplyr::filter(
        mods,
        .data$ref %in% c(refs, as.character(data$ref))
      )
    }
    mods$.trna <- as.character(data$.trna)[match(mods$ref, data$ref)]
    mods$.trna <- dplyr::coalesce(mods$.trna, as.character(mods$ref))
    p <- p +
      geom_vline(
        data = mods,
        aes(xintercept = .data$pos),
        linetype = "dashed",
        color = "grey40",
        alpha = 0.5,
        inherit.aes = FALSE
      )
  }

  p <- p +
    facet_wrap(vars(.data$.trna), ncol = ncol, scales = "free_y") +
    scale_color_manual(values = colors) +
    labs(
      x = "Position",
      y = "Mean base-calling error rate"
    ) +
    cowplot::theme_minimal_hgrid() +
    theme(legend.position = "top")

  source <- source_line(
    c(
      describe_source(data, "mean_error"),
      describe_samples(data)
    ),
    details = if (!is.null(mods)) paste("Dashed lines:", name_mods(mods)),
    data = data,
    source_note = source_note
  )
  add_plot_note(p, source, left_out, show_left_out)
}

# Give each condition that has no named color an unused Okabe-Ito color.
fill_condition_colors <- function(colors, conditions) {
  if (is.null(names(colors))) {
    return(colors)
  }
  conditions <- unique(as.character(stats::na.omit(conditions)))
  missing <- setdiff(conditions, names(colors))
  okabe_ito <- c(
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#E69F00",
    "#56B4E9",
    "#F0E442",
    "#000000"
  )
  unused <- setdiff(okabe_ito, colors[names(colors) %in% conditions])
  if (length(missing) > length(unused)) {
    unused <- grDevices::hcl.colors(length(missing), "Dark 3")
  }
  c(colors, stats::setNames(unused[seq_along(missing)], missing))
}

# Modification landscape helpers -----------------------------------------------

#' Create region shading layers from position-region data.
#' @return A list of `geom_rect()` layers.
#' @noRd
add_region_shading <- function(data, pos_col, region_col) {
  region_data <- data |>
    dplyr::filter(!is.na(.data[[region_col]])) |>
    dplyr::distinct(.data[[pos_col]], .data[[region_col]]) |>
    dplyr::arrange(.data[[pos_col]])

  if (nrow(region_data) == 0) {
    return(list())
  }

  region_data <- dplyr::mutate(
    region_data,
    .region_change = .data[[region_col]] !=
      dplyr::lag(
        .data[[region_col]],
        default = ""
      ),
    .seg_id = cumsum(.data$.region_change)
  )

  region_segs <- region_data |>
    dplyr::group_by(.data$.seg_id, .data[[region_col]]) |>
    dplyr::summarise(
      .xmin = min(.data[[pos_col]]) - 0.5,
      .xmax = max(.data[[pos_col]]) + 0.5,
      .groups = "drop"
    )

  palette <- region_colors()

  purrr::map(seq_len(nrow(region_segs)), function(i) {
    seg <- region_segs[i, ]
    fill <- unname(
      palette[match(seg[[region_col]], names(palette))]
    )
    if (is.na(fill)) {
      fill <- "grey70"
    }
    geom_rect(
      data = seg,
      aes(xmin = .data$.xmin, xmax = .data$.xmax, ymin = -Inf, ymax = Inf),
      fill = fill,
      alpha = 0.15,
      inherit.aes = FALSE
    )
  })
}

#' Build a secondary x-axis with Sprinzl labels.
#' @return A list with `$scale` and `$theme` elements to add to a ggplot.
#' @noRd
create_sprinzl_axis <- function(data, pos_col, sprinzl_col, mod_col = NULL) {
  pos_map <- data |>
    dplyr::distinct(.data[[pos_col]], .data[[sprinzl_col]]) |>
    dplyr::filter(!is.na(.data[[sprinzl_col]])) |>
    dplyr::arrange(.data[[pos_col]])

  sec_breaks <- pos_map[[pos_col]]
  sec_labels <- as.character(pos_map[[sprinzl_col]])

  have_ggtext <- rlang::is_installed("ggtext")

  if (!is.null(mod_col) && have_ggtext) {
    mod_map <- data |>
      dplyr::distinct(.data[[pos_col]], .data[[mod_col]]) |>
      dplyr::filter(!is.na(.data[[mod_col]]))

    mod_positions <- mod_map[[pos_col]][
      !is.na(mod_map[[mod_col]]) & mod_map[[mod_col]] == TRUE
    ]

    sec_labels <- ifelse(
      sec_breaks %in% mod_positions,
      sprintf("<span style='color:#D55E00'>**%s**</span>", sec_labels),
      sec_labels
    )

    theme_el <- ggtext::element_markdown(
      angle = 45,
      size = 7,
      hjust = 0
    )
  } else {
    theme_el <- element_text(angle = 45, size = 7, hjust = 0)
  }

  list(
    scale = scale_x_continuous(
      sec.axis = ggplot2::sec_axis(
        ~.,
        breaks = sec_breaks,
        labels = sec_labels,
        name = "Sprinzl Position"
      )
    ),
    theme = theme(axis.text.x.top = theme_el)
  )
}

#' Plot per-tRNA modification landscape profiles.
#'
#' Create a stacked panel plot showing multiple metrics along the tRNA
#' sequence. Each metric gets its own panel sharing a common x-axis.
#' Optionally adds structural region background shading and a secondary
#' x-axis with Sprinzl position labels.
#'
#' @param data A data frame with a position column and one or more
#'   metric columns to plot.
#' @param metrics Character vector of column names to plot as stacked
#'   panels (one panel per metric).
#' @param pos_col Column name (string) for x-axis positions. Default
#'   `"pos"`.
#' @param region_col Optional column name (string) for structural
#'   region labels, used for background shading. Default `NULL`.
#' @param sprinzl_col Optional column name (string) for Sprinzl
#'   position labels shown on a secondary x-axis. Default `NULL`.
#' @param mod_col Optional column name (string) of a logical column;
#'   `TRUE` positions are highlighted on the Sprinzl axis (requires
#'   ggtext). Default `NULL`.
#' @param title Plot title. Default `NULL`.
#' @param heights Numeric vector of relative panel heights. Default
#'   `NULL` (equal heights).
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Any values with one number per position of a tRNA, usually base-calling
#' error. It starts from the `bcerror`, `mod_calls` and `pileup` files of the
#' pipeline. See
#' [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A patchwork object combining stacked ggplot panels.
#'
#' @export
#'
#' @examples
#' df <- data.frame(
#'   pos = rep(1:20, 2),
#'   condition = rep(c("ctl", "mut"), each = 20),
#'   error_rate = runif(40, 0, 0.3),
#'   signal = rnorm(40, sd = 0.1)
#' )
#' plot_mod_landscape(df, metrics = c("error_rate", "signal"))
plot_mod_landscape <- function(
  data,
  metrics,
  pos_col = "pos",
  region_col = NULL,
  sprinzl_col = NULL,
  mod_col = NULL,
  title = NULL,
  heights = NULL,
  show_left_out = TRUE,
  source_note = NULL
) {
  rlang::check_installed(
    "patchwork",
    reason = "to stack landscape panels."
  )

  left_out <- purrr::map(metrics, function(metric) {
    trna <- shown_names(data) %||% rep(NA, nrow(data))
    rows <- find_missing_values(data, metric, trna, paste("No", metric))
    rows$item <- paste("position", data[[pos_col]][is.na(data[[metric]])])
    rows
  }) |>
    dplyr::bind_rows()
  inform_left_out(left_out)

  region_layers <- if (!is.null(region_col)) {
    add_region_shading(data, pos_col, region_col)
  } else {
    list()
  }

  n_metrics <- length(metrics)
  panels <- vector("list", n_metrics)

  # Panels of one quantity, such as the error rate in two conditions, also need
  # the name of their column
  titles <- purrr::map_chr(metrics, \(x) name_quantity(data, x))
  shared <- titles %in% titles[duplicated(titles)] & titles != metrics
  titles[shared] <- paste0(metrics[shared], "\n", titles[shared])

  for (i in seq_along(metrics)) {
    metric <- metrics[i]
    is_first <- i == 1
    is_last <- i == n_metrics

    p <- ggplot(data, aes(x = .data[[pos_col]], y = .data[[metric]])) +
      region_layers +
      geom_line(linewidth = 0.5, na.rm = TRUE) +
      geom_point(size = 0.8, na.rm = TRUE) +
      labs(y = titles[i]) +
      cowplot::theme_minimal_hgrid()

    if (!is_last) {
      p <- p +
        labs(x = NULL) +
        theme(axis.text.x = element_blank())
    } else {
      p <- p + labs(x = "Position")
    }

    # Add Sprinzl secondary axis to top panel
    if (is_first && !is.null(sprinzl_col)) {
      sprinzl_axis <- create_sprinzl_axis(
        data,
        pos_col,
        sprinzl_col,
        mod_col
      )
      p <- p + sprinzl_axis$scale + sprinzl_axis$theme
    }

    panels[[i]] <- p
  }

  combined <- patchwork::wrap_plots(panels, ncol = 1, heights = heights)

  types <- purrr::map_chr(metrics, \(x) describe_source(data, x)[1])
  source <- source_line(
    c(types, describe_samples(data), describe_trnas(data)),
    details = if (!is.null(mod_col)) {
      paste0(
        "Orange positions: ",
        find_entry(data, mod_col)$type %||% mod_col
      )
    },
    data = data,
    source_note = source_note
  )
  caption <- plot_note(source, left_out, show_left_out = show_left_out)
  if (!is.null(title) || !is.null(caption)) {
    combined <- combined +
      patchwork::plot_annotation(
        title = title,
        caption = caption,
        theme = theme_plot_note()
      )
  }

  combined
}

#' Plot PCoA of tRNA rewiring scores.
#'
#' Create a scatter plot of PCoA coordinates from
#' [perform_pcoa()], with points sized by the number of non-zero
#' comparisons and colored by Euclidean rewiring magnitude. The top
#' `n_label` isodecoders are labeled with
#' [ggrepel::geom_text_repel()].
#'
#' @param pcoa_result A list from [perform_pcoa()] with elements
#'   `coordinates` and `variance_explained`.
#' @param rewiring_scores A tibble from [calculate_rewiring_scores()]
#'   with at least `isodecoder`, `euclidean_magnitude`, and
#'   `n_nonzero` columns.
#' @param title Plot title. Default `"PCoA of tRNA rewiring"`.
#' @param n_label Number of top isodecoders to label. Default `10`.
#' @param show_left_out Logical; if `TRUE` (default), say below the plot
#'   what was left out. Nothing is added when nothing was left out.
#' @param source_note How much the line under the plot says about the data:
#'   `"short"` (default), `"full"` or `"none"`. See [set_data_source()].
#'
#' @section Data shown:
#' Changes between conditions in the odds ratios of modification calls. It
#' starts from the `odds_ratios_filtered` files of the pipeline. See [What
#' clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#' for every file and calculation.
#'
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' \donttest{
#' mat <- matrix(
#'   c(1.5, -0.8, 0.3, 2.1, 0.5, -1.2),
#'   nrow = 3,
#'   dimnames = list(
#'     c("tRNA-Ala", "tRNA-Gly", "tRNA-Ser"),
#'     c("20_vs_34", "34_vs_58")
#'   )
#' )
#' scores <- calculate_rewiring_scores(mat)
#' pcoa <- perform_pcoa(mat)
#' plot_pcoa_rewiring(pcoa, scores)
#' }
plot_pcoa_rewiring <- function(
  pcoa_result,
  rewiring_scores,
  title = "PCoA of tRNA rewiring",
  n_label = 10,
  show_left_out = TRUE,
  source_note = NULL
) {
  placed <- pcoa_result$coordinates$isodecoder
  scored <- rewiring_scores$isodecoder
  only <- list(
    "No rewiring score" = setdiff(placed, scored),
    "No PCoA coordinates" = setdiff(scored, placed)
  )
  left_out <- new_left_out(
    kind = rep("tRNA", sum(lengths(only))),
    trna = unlist(only, use.names = FALSE),
    item = rep(NA_character_, sum(lengths(only))),
    why = rep(names(only), lengths(only))
  )
  rlang::check_installed("ggrepel", reason = "to label top isodecoders.")

  plot_data <- dplyr::inner_join(
    pcoa_result$coordinates,
    rewiring_scores,
    by = "isodecoder"
  )

  top_trnas <- plot_data |>
    dplyr::arrange(dplyr::desc(.data$euclidean_magnitude)) |>
    utils::head(n_label) |>
    dplyr::pull(.data$isodecoder)

  plot_data <- dplyr::mutate(
    plot_data,
    label = ifelse(
      .data$isodecoder %in% top_trnas,
      .data$isodecoder,
      NA_character_
    )
  )

  p <- ggplot(plot_data, aes(x = .data$PC1, y = .data$PC2)) +
    geom_point(
      aes(size = .data$n_nonzero, color = .data$euclidean_magnitude),
      alpha = 0.7
    ) +
    ggrepel::geom_text_repel(
      aes(label = .data$label),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5,
      segment.color = "grey50"
    ) +
    scale_color_viridis_c(option = "plasma", name = "Rewiring\nmagnitude") +
    scale_size_continuous(name = "Non-zero\nchanges", range = c(2, 8)) +
    labs(
      title = title,
      x = paste0(
        "PC1 (",
        round(pcoa_result$variance_explained[1], 1),
        "%)"
      ),
      y = paste0(
        "PC2 (",
        round(pcoa_result$variance_explained[2], 1),
        "%)"
      )
    ) +
    cowplot::theme_cowplot() +
    theme(legend.position = "right")

  source <- source_line(
    describe_source(
      rewiring_scores,
      label = "change in log odds ratio",
      compares = TRUE
    ),
    details = paste(
      "Rewiring magnitude: how much the log odds ratios of a tRNA's",
      "position pairs change, all pairs together"
    ),
    data = rewiring_scores,
    source_note = source_note
  )
  add_plot_note(p, source, left_out, show_left_out)
}
