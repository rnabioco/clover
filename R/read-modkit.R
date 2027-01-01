#' Read a bedMethyl file from modkit pileup
#'
#' Read per-position modification percentages from a bedMethyl file
#' produced by `modkit pileup`. The 18-column bedMethyl format includes
#' per-position counts and percentages for each modification type. The function
#' stops if the file has fewer than 18 columns separated by tabs.
#'
#' bedMethyl counts positions from 0. `pos` is converted to count from 1, like
#' [read_bcerror()], [modomics_mods()] and the Sprinzl coordinates, so it can be
#' joined to them directly. clover 0.1.0, and development versions before issue
#' 65 was fixed, returned `pos` counted from 0. Remove any step that adds 1 to
#' `pos` in a script written for those versions. A message says so once per
#' session.
#'
#' @param path Path to a bedMethyl file (may be gzipped).
#' @param min_cov Minimum valid coverage to retain a position. Default `1`.
#'
#' @return A tibble with columns: `ref`, `pos` (1-based), `strand`,
#'   `mod_code`, `n_valid`, `percent_mod`, `n_mod`, `n_canonical`.
#'
#' @export
#'
#' @examples
#' # read_bedmethyl("sample.bedmethyl.gz")
read_bedmethyl <- function(path, min_cov = 1) {
  bedmethyl_cols <- c(
    "chrom",
    "start",
    "end",
    "name",
    "score",
    "strand",
    "thickStart",
    "thickEnd",
    "itemRgb",
    "n_valid",
    "percent_mod",
    "n_mod",
    "n_canonical",
    "n_other_mod",
    "n_delete",
    "n_fail",
    "n_diff",
    "n_nocall"
  )

  lines <- readr::read_lines(path, n_max = 100, progress = FALSE)
  first <- grep("^#|^$", lines, value = TRUE, invert = TRUE)[1]
  n_cols <- length(strsplit(first, "\t", fixed = TRUE)[[1]])
  if (!is.na(first) && n_cols < length(bedmethyl_cols)) {
    cli_abort(c(
      "{.file {path}} isn't a bedMethyl file that clover can read.",
      "x" = "It has {n_cols} column{?s} separated by tabs, and clover needs
             {length(bedmethyl_cols)}.",
      "i" = "Use the output of {.code modkit pileup}. Some versions of modkit
             separate the last columns with spaces; replace those with tabs."
    ))
  }

  raw <- readr::read_tsv(
    path,
    col_names = bedmethyl_cols,
    col_types = readr::cols(
      chrom = readr::col_character(),
      start = readr::col_integer(),
      end = readr::col_integer(),
      name = readr::col_character(),
      score = readr::col_integer(),
      strand = readr::col_character(),
      thickStart = readr::col_integer(),
      thickEnd = readr::col_integer(),
      itemRgb = readr::col_character(),
      n_valid = readr::col_integer(),
      percent_mod = readr::col_double(),
      n_mod = readr::col_integer(),
      n_canonical = readr::col_integer(),
      n_other_mod = readr::col_integer(),
      n_delete = readr::col_integer(),
      n_fail = readr::col_integer(),
      n_diff = readr::col_integer(),
      n_nocall = readr::col_integer()
    ),
    comment = "#",
    show_col_types = FALSE
  )

  cli::cli_inform(
    c(
      "!" = "In this version of clover, {.fn read_bedmethyl} counts {.field pos}
             from 1.",
      "i" = "clover 0.1.0 counted from 0. If your script adds 1 to {.field pos},
             remove that step."
    ),
    .frequency = "once",
    .frequency_id = "clover_read_bedmethyl_pos"
  )

  raw |>
    dplyr::filter(.data$n_valid >= min_cov) |>
    dplyr::transmute(
      ref = .data$chrom,
      pos = .data$start + 1L,
      strand = .data$strand,
      mod_code = .data$name,
      n_valid = .data$n_valid,
      percent_mod = .data$percent_mod,
      n_mod = .data$n_mod,
      n_canonical = .data$n_canonical
    ) |>
    record_source(
      list(percent_mod = new_entry("modification calls", "percent modified")),
      filters = paste("Kept: positions with at least", min_cov, "valid calls")
    )
}

#' Summarize per-position modification frequency from modkit extract
#'
#' Read a `mod_calls.tsv.gz` file from `modkit extract` and compute
#' per-position modification frequency (proportion of reads with a
#' non-canonical call code).
#'
#' @param path Path to a `mod_calls.tsv.gz` file.
#' @param refs Optional character vector of reference names to include.
#' @param min_reads Minimum number of reads at a position to retain.
#'   Default `1`.
#'
#' @return A tibble with columns: `ref`, `pos`, `n_reads`, `n_mod`,
#'   `mod_freq`.
#'
#' @export
#'
#' @examples
#' path <- clover_example("ecoli/mod_calls.tsv.gz")
#' summarize_mod_calls(path)
summarize_mod_calls <- function(path, refs = NULL, min_reads = 1) {
  mc <- read_mod_calls(path) |>
    dplyr::filter(.data$within_alignment == TRUE)

  if (!is.null(refs)) {
    mc <- mc |> dplyr::filter(.data$chrom %in% refs)
  }

  mc |>
    dplyr::mutate(modified = as.integer(.data$call_code != "-")) |>
    dplyr::summarize(
      n_reads = dplyr::n(),
      n_mod = sum(.data$modified),
      .by = c("chrom", "ref_position")
    ) |>
    dplyr::filter(.data$n_reads >= min_reads) |>
    dplyr::transmute(
      ref = .data$chrom,
      pos = .data$ref_position,
      n_reads = .data$n_reads,
      n_mod = .data$n_mod,
      mod_freq = .data$n_mod / .data$n_reads
    ) |>
    record_source(
      list(
        mod_freq = new_entry("modification calls", "modification frequency")
      ),
      filters = paste("Kept: positions with at least", min_reads, "reads")
    )
}
