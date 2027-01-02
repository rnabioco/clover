# Color palette functions ------------------------------------------------------

#' Amino acid color palettes.
#'
#' Return a named character vector of colors for the 20 standard amino
#' acids plus fMet, Ile2, and SeC.
#'
#' In every set but `"original"`, each chemical group of amino acids has its own
#' family of colors:
#'
#' - acidic: Asp, Glu
#' - basic: Arg, His, Lys
#' - polar: Asn, Gln, Ser, Thr
#' - aromatic: Phe, Trp, Tyr
#' - aliphatic: Ala, Ile, Leu, Met, Val
#' - special: Cys, Gly, Pro
#'
#' No set of 20 colors is easy to tell apart for every reader. For points, add
#' the shapes from [aa_shapes()], or use [scale_aa()], which adds both. For
#' bars, or without shapes, write the amino acid names on the plot.
#'
#' In every set, fMet, Ile2 and SeC have the colors of Met, Ile and Ser.
#'
#' @param set Which colors to return:
#'   - `"original"` (the default): the colors clover has always returned
#'     when no set is named.
#'   - `"sorbet"`: gentle pinks, blues and greens.
#'   - `"candy"`: bright colors, from
#'     [Open Color](https://github.com/yeun/open-color) (MIT license).
#'   - `"lagoon"`: cool blues and greens, from
#'     [Tailwind CSS](https://github.com/tailwindlabs/tailwindcss) (MIT
#'     license).
#'   - `"okabe-orchard"`: plum, orange, green and blue, in lighter and darker
#'     shades of the colorblind-friendly colors by Masataka Okabe and Kei Ito,
#'     with grays for the special group.
#'   - `"stallion"`: stronger colors, from the `stallion` palette of the
#'     [ArchR](https://github.com/GreenleafLab/ArchR) package (MIT license).
#'
#' @return A named character vector of hex colors.
#'
#' @seealso [aa_shapes()], [scale_aa()]
#'
#' @export
#'
#' @examples
#' aa_colors()
#' aa_colors("sorbet")
#'
#' # See a whole set
#' scales::show_col(aa_colors("sorbet"))
#' scales::show_col(aa_colors("candy"))
#' scales::show_col(aa_colors("lagoon"))
#' scales::show_col(aa_colors("okabe-orchard"))
#' scales::show_col(aa_colors("stallion"))
aa_colors <- function(
  set = c("original", "sorbet", "candy", "lagoon", "okabe-orchard", "stallion")
) {
  set <- rlang::arg_match(set)
  if (set == "original") {
    return(aa_colors_original())
  }

  colors <- switch(
    set,
    sorbet = c(
      Asp = "#EFDF91",
      Glu = "#EDB345",
      Arg = "#4C88D3",
      His = "#31509D",
      Lys = "#86BEEE",
      Asn = "#CAEBAB",
      Gln = "#8ED09C",
      Ser = "#237356",
      Thr = "#4CA871",
      Phe = "#D0AEEA",
      Trp = "#65398F",
      Tyr = "#9A6EC9",
      Ala = "#9A2A4F",
      Ile = "#DD4C62",
      Leu = "#F07B5E",
      Met = "#E98DB2",
      Val = "#FCBFC2",
      Cys = "#207582",
      Gly = "#41B0BC",
      Pro = "#99DFE3"
    ),
    candy = c(
      Asp = "#C92A2A",
      Glu = "#FF8787",
      Arg = "#5C7CFA",
      His = "#91A7FF",
      Lys = "#364FC7",
      Asn = "#20C997",
      Gln = "#96F2D7",
      Ser = "#087F5B",
      Thr = "#94D82D",
      Phe = "#862E9C",
      Trp = "#EEBEFA",
      Tyr = "#CC5DE8",
      Ala = "#E8590C",
      Ile = "#FF922B",
      Leu = "#FFC078",
      Met = "#FCC419",
      Val = "#FFE066",
      Cys = "#0B7285",
      Gly = "#15AABF",
      Pro = "#99E9F2"
    ),
    lagoon = c(
      Asp = "#F97316",
      Glu = "#FDBA74",
      Arg = "#5B21B6",
      His = "#C4B5FD",
      Lys = "#8B5CF6",
      Asn = "#A7F3D0",
      Gln = "#0D9488",
      Ser = "#115E59",
      Thr = "#34D399",
      Phe = "#9D174D",
      Trp = "#F9A8D4",
      Tyr = "#EC4899",
      Ala = "#67E8F9",
      Ile = "#2563EB",
      Leu = "#0EA5E9",
      Met = "#93C5FD",
      Val = "#1E3A8A",
      Cys = "#334155",
      Gly = "#64748B",
      Pro = "#CBD5E1"
    ),
    `okabe-orchard` = c(
      Asp = "#E69F00",
      Glu = "#FFC654",
      Arg = "#78CFFF",
      His = "#439CCD",
      Lys = "#0072B2",
      Asn = "#009168",
      Gln = "#48BD92",
      Ser = "#006742",
      Thr = "#7AEBBE",
      Phe = "#E67330",
      Trp = "#C05100",
      Tyr = "#FF9A5A",
      Ala = "#B66994",
      Ile = "#8F4670",
      Leu = "#6A244E",
      Met = "#DE8DB9",
      Val = "#FFB3E0",
      Cys = "#2E2E2E",
      Gly = "#585858",
      Pro = "#8C8C8C"
    ),
    stallion = c(
      Asp = "#7E1416",
      Glu = "#D51F26",
      Arg = "#272E6A",
      His = "#8A9FD1",
      Lys = "#90D5E4",
      Asn = "#0C727C",
      Gln = "#208A42",
      Ser = "#3BBCA8",
      Thr = "#89C75F",
      Phe = "#89288F",
      Trp = "#C06CAB",
      Tyr = "#E6C2DC",
      Ala = "#D24B27",
      Ile = "#F37B7D",
      Leu = "#F47D2B",
      Met = "#D8A767",
      Val = "#FEE500",
      Cys = "#3D3D3D",
      Gly = "#6E4B9E",
      Pro = "#9983BD"
    )
  )
  add_modified_aa(colors)[names(aa_colors_original())]
}

#' Amino acid point shapes.
#'
#' Return a ggplot2 point shape for each of the 20 standard amino acids plus
#' fMet, Ile2, and SeC. Amino acids in the same chemical group, listed in
#' [aa_colors()], have different shapes, so that color can show the group and
#' shape can show the amino acid.
#'
#' The shapes are 21 to 25, which take both an outline (`color`) and a `fill`.
#' fMet, Ile2 and SeC have the shapes of Met, Ile and Ser. [scale_aa()] draws
#' them hollow to tell them apart.
#'
#' @return A named integer vector of shapes.
#'
#' @seealso [aa_colors()], [scale_aa()]
#'
#' @export
#'
#' @examples
#' aa_shapes()
aa_shapes <- function() {
  shapes <- c(
    Asp = 24L,
    Glu = 21L,
    Arg = 24L,
    His = 22L,
    Lys = 21L,
    Asn = 23L,
    Gln = 22L,
    Ser = 24L,
    Thr = 25L,
    Phe = 22L,
    Trp = 21L,
    Tyr = 23L,
    Ala = 25L,
    Ile = 22L,
    Leu = 24L,
    Met = 23L,
    Val = 21L,
    Cys = 23L,
    Gly = 25L,
    Pro = 24L
  )
  add_modified_aa(shapes)[names(aa_colors_original())]
}

#' Color and shape amino acids in a ggplot.
#'
#' Add one of the [aa_colors()] sets to a plot, with the [aa_shapes()] unless
#' you turn them off. Map the amino acid to `color`, `fill` and `shape`, as in
#' the examples.
#'
#' With shapes on, fMet, Ile2 and SeC are hollow versions of the Met, Ile and
#' Ser points. With shapes off, they look the same as Met, Ile and Ser, so
#' label them on the plot. Use `shapes = FALSE` for bars.
#'
#' The legend lists the amino acids in the plot, one chemical group after
#' another. A message names any value that is not an amino acid in
#' [aa_colors()]; those are drawn as gray crosses, or in gray with shapes off.
#'
#' @param set Which colors to use, as in [aa_colors()].
#' @param shapes Whether to give each amino acid a point shape.
#' @param name Title of the legend.
#'
#' @return A list of ggplot2 scales, to add to a plot with `+`.
#'
#' @seealso [aa_colors()], [aa_shapes()]
#'
#' @export
#'
#' @examples
#' library(ggplot2)
#'
#' # Made-up values
#' charging <- data.frame(
#'   aa = names(aa_colors()),
#'   control = seq(40, 90, length.out = 23),
#'   starved = seq(30, 85, length.out = 23)
#' )
#'
#' p <- ggplot(
#'   charging,
#'   aes(control, starved, color = aa, fill = aa, shape = aa)
#' ) +
#'   geom_point(size = 3)
#'
#' p + scale_aa("sorbet")
#' p + scale_aa("candy")
#' p + scale_aa("lagoon")
#' p + scale_aa("okabe-orchard")
#' p + scale_aa("stallion")
#'
#' # Without shapes, for bars
#' ggplot(charging, aes(aa, control, fill = aa)) +
#'   geom_col() +
#'   scale_aa("sorbet", shapes = FALSE)
scale_aa <- function(
  set = c("sorbet", "candy", "lagoon", "okabe-orchard", "stallion", "original"),
  shapes = TRUE,
  name = "Amino acid"
) {
  set <- rlang::arg_match(set)
  if (!rlang::is_bool(shapes)) {
    cli::cli_abort("{.arg shapes} must be {.code TRUE} or {.code FALSE}.")
  }

  colors <- aa_colors(set)
  fills <- colors
  if (shapes) {
    fills[names(modified_aa())] <- "white"
  }

  limits <- aa_limits()
  unknown <- "grey50"
  scales <- list(
    ggplot2::scale_color_manual(
      name = name,
      values = colors,
      limits = limits,
      na.value = unknown
    ),
    ggplot2::scale_fill_manual(
      name = name,
      values = fills,
      limits = limits,
      na.value = unknown
    )
  )
  if (shapes) {
    scales <- c(
      scales,
      ggplot2::scale_shape_manual(
        name = name,
        values = aa_shapes(),
        limits = limits,
        na.value = 4L
      )
    )
  }
  scales
}

# Amino acids by chemical group, in the order legends list them.
#' @noRd
aa_groups <- function() {
  list(
    acidic = c("Asp", "Glu"),
    basic = c("Arg", "His", "Lys"),
    polar = c("Asn", "Gln", "Ser", "Thr"),
    aromatic = c("Phe", "Trp", "Tyr"),
    aliphatic = c("Ala", "Ile", "Leu", "Met", "Val"),
    special = c("Cys", "Gly", "Pro")
  )
}

# Each modified amino acid or tRNA, and the one whose color and shape it takes.
#' @noRd
modified_aa <- function() {
  c(fMet = "Met", Ile2 = "Ile", SeC = "Ser")
}

#' @noRd
add_modified_aa <- function(x) {
  parents <- modified_aa()
  c(x, rlang::set_names(x[parents], names(parents)))
}

# Limits for the scales in scale_aa(): the amino acids in the data, in group
# order. The scales share it, so each unknown value is reported once.
#' @noRd
aa_limits <- function() {
  parents <- modified_aa()
  known <- unlist(
    lapply(unlist(aa_groups(), use.names = FALSE), function(aa) {
      c(aa, names(parents)[parents == aa])
    })
  )
  reported <- character()

  function(x) {
    unknown <- setdiff(x[!is.na(x)], c(known, reported))
    if (length(unknown) > 0) {
      reported <<- c(reported, unknown)
      cli::cli_inform(c(
        "!" = "{length(unknown)} value{?s} drawn in gray: {.val {unknown}}",
        "i" = "{.fn aa_colors} has no color for {cli::qty(unknown)}{?it/them}."
      ))
    }
    intersect(known, x)
  }
}

#' @noRd
aa_colors_original <- function() {
  c(
    "Ala" = "#D5F6E2",
    "Arg" = "#A5C2F6",
    "Asn" = "#FF9902",
    "Asp" = "#9A00FF",
    "Cys" = "#D9B5FF",
    "Gln" = "#44B3E1",
    "Glu" = "#D10C0D",
    "Gly" = "#000000",
    "His" = "#0070C0",
    "Ile" = "#FFFF00",
    "Leu" = "#FF00FF",
    "Lys" = "#FFD9AF",
    "Met" = "#ADADAD",
    "Phe" = "#C99D89",
    "Pro" = "#12501A",
    "Ser" = "#FFC000",
    "Thr" = "#002060",
    "Trp" = "#800000",
    "Tyr" = "#47D359",
    "Val" = "#FFCAE2",
    "fMet" = "#ADADAD",
    "Ile2" = "#FFFF00",
    "SeC" = "#FFC000"
  )
}

#' Charging status color palette.
#'
#' Return a named character vector of colors for charged and uncharged
#' tRNA states.
#'
#' @return A named character vector of hex colors.
#'
#' @export
#'
#' @examples
#' charging_colors()
charging_colors <- function() {
  c(
    "Charged" = "grey10",
    "Uncharged" = "#da7400ff"
  )
}

#' @noRd
nucleotide_colors <- function() {
  c(
    "A" = "#4DAF4A",
    "C" = "#377EB8",
    "G" = "#FFD92F",
    "U" = "#E41A1C"
  )
}

#' @noRd
region_colors <- function() {
  c(
    "acceptor-stem" = "#E41A1C",
    "acceptor-tail" = "#E41A1C",
    "D-stem" = "#377EB8",
    "D-loop" = "#4DAF4A",
    "anticodon-stem" = "#984EA3",
    "anticodon-loop" = "#FF7F00",
    "variable-region" = "#A65628",
    "variable-arm" = "#A65628",
    "T-stem" = "#F781BF",
    "T-loop" = "#999999",
    "unknown" = "grey70"
  )
}
