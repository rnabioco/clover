#' Get the path to a clover example file.
#'
#' @param path path to the file, relative to `inst/extdata`
#'
#' @return A string with the path to the example file.
#'
#' @examples
#' clover_example("ecoli/config.yaml")
#'
#' @export
clover_example <- function(path) {
  system.file("extdata", path, package = "clover", mustWork = TRUE)
}

#' Convert DNA anticodon to RNA in tRNA name strings
#'
#' Replaces T with U in the anticodon portion of tRNA identifiers,
#' e.g., `"tRNA-Glu-TTC-1-1"` becomes `"tRNA-Glu-UUC-1-1"`.
#'
#' @param x Character vector of tRNA name strings.
#'
#' @return Character vector with DNA anticodons converted to RNA.
#'
#' @export
#' @examples
#' dna_to_rna_anticodon("tRNA-Glu-TTC-1-1")
dna_to_rna_anticodon <- function(x) {
  parts <- stringr::str_match(x, "^(tRNA-[A-Za-z0-9]+-)(\\w+)(-.*)")
  ifelse(
    is.na(parts[, 1]),
    x,
    paste0(parts[, 2], chartr("T", "U", parts[, 3]), parts[, 4])
  )
}

#' Shorten tRNA name strings for display.
#'
#' Strips source prefixes (e.g., `host-`, `phage-`), the `tRNA-` prefix,
#' and the gene-copy suffix (`-\d+-\d+`) to produce compact labels
#' suitable for plot axes.
#'
#' Different tRNAs can get the same short name: `tRNA-Leu-CAG-1-1` and
#' `tRNA-Leu-CAG-2-1` both become `Leu-CAG`. clover's plots add back the parts
#' of the name that tell such tRNAs apart.
#'
#' @param x Character vector of tRNA name strings.
#' @param strip_prefix Regex pattern for source prefixes to remove.
#'   Default `"^(host|phage)-"`.
#'
#' @return Character vector of shortened names (e.g.,
#'   `"host-tRNA-Ser-CGT-1-1"` becomes `"Ser-CGT"`).
#'
#' @export
#' @examples
#' shorten_trna_names("host-tRNA-Ser-CGT-1-1")
#' shorten_trna_names(c("phage-tRNA-Glu-TTC-2-1", "tRNA-Ala-AGC-3-1"))
shorten_trna_names <- function(x, strip_prefix = "^(host|phage)-") {
  x |>
    sub(strip_prefix, "", x = _) |>
    sub("^tRNA-", "", x = _) |>
    sub("-\\d+-\\d+$", "", x = _)
}

# Short plot labels that never give two tRNAs the same label. A label starts as
# short as possible, such as "Leu-CAG". Names that share it get back the parts
# that shorten_trna_names() drops, one at a time until they differ: "phage-",
# then the first number, then both numbers, then the whole name.
plot_trna_labels <- function(x) {
  x <- as.character(x)
  names <- unique(x)

  source <- ifelse(startsWith(names, "phage-"), "phage-", "")
  numbered <- sub("^(host|phage)-", "", names)
  numbered <- sub(
    paste0("^((?:", organelle_marks(), ")-)?tRNA-"),
    "\\1",
    numbered
  )
  short <- sub("-\\d+-\\d+$", "", numbered)
  candidates <- cbind(
    short,
    paste0(source, short),
    paste0(source, sub("(-\\d+)-\\d+$", "\\1", numbered)),
    paste0(source, numbered),
    names
  )

  step <- rep(1L, length(names))
  repeat {
    labels <- candidates[cbind(seq_along(names), step)]
    shared <- labels %in% labels[duplicated(labels)] & step < ncol(candidates)
    if (!any(shared)) {
      break
    }
    step[shared] <- step[shared] + 1L
  }
  labels[match(x, names)]
}
