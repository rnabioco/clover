# Sprinzl coordinate functions ------------------------------------------------

#' Read Sprinzl coordinates from a TSV file.
#'
#' Read a coordinate file and return a tibble with standardized column
#' names. These files map each position of each tRNA to its Sprinzl
#' numbering, structural region, and alignment column.
#'
#' @section Bundled files:
#' Open a file with `clover_example("sprinzl/<file>_global_coords.tsv.gz")`.
#'
#' | File | tRNAs | Status |
#' |---|---|---|
#' | `ecoliK12` | *E. coli* | |
#' | `phageT4`, `phageT5` | T4 and T5 phage | |
#' | `hg38` | 432 human nuclear | |
#' | `sacCer` | 275 budding yeast nuclear | |
#' | `dm6` | 290 fly nuclear | |
#' | `hg38_mito` | 22 human mitochondrial | draft |
#' | `sacCer_mito_draft` | 24 budding yeast mitochondrial | draft |
#' | `dm6_mito_draft` | 22 fly mitochondrial | draft |
#' | `sacCer_mito` | 18 budding yeast mitochondrial | older |
#'
#' All but the last are made by aligning each tRNA to a tRNAscan-SE covariance
#' model with Infernal. Nuclear sequences come from GtRNAdb. Positions in the
#' draft files may change, because the choice of models is not final.
#'
#' For yeast mitochondrial tRNAs, use `sacCer_mito_draft`. The older file comes
#' from [tRNAs-in-space](https://github.com/lkwhite/tRNAs-in-space). It lacks
#' the tRNAs for Asn, Gln, Pro and Trp, the initiator Met and Thr-TAG, and some
#' of its positions are shifted by a base or two.
#'
#' @section Bases with no number:
#' Some bases have no Sprinzl number, so plots that line up tRNAs by number
#' leave them out and say so. `clover_example("sprinzl/bases_without_number.tsv")`
#' lists every one of them in the bundled files. Its `reading` column says
#' whether the tRNA has more bases there than there are numbers (`extra base`),
#' the table is wrong (`table mistake`), or the whole tRNA has no numbers
#' (`no D arm`), and `reason` says why. The readings come from each tRNA's
#' sequence and base pairs, not from published structures.
#'
#' @param path Path to a coordinate TSV file (may be gzipped).
#'
#' @return A tibble with columns:
#'   - `trna_id`: tRNA identifier (e.g., `tRNA-Ala-AGC-1-1`)
#'   - `pos`: 1-based position in tRNA body
#'   - `sprinzl_label`: Sprinzl position (character: "1", "20a", "e11", etc.)
#'   - `global_index`: alignment column. The same Sprinzl label can have
#'     different values in different tRNAs, so compare tRNAs by
#'     `sprinzl_label` instead
#'   - `region`: structural region (acceptor-stem, D-stem, D-loop, etc.)
#'   - `residue`: reference nucleotide
#'
#' @export
#'
#' @examples
#' path <- clover_example("sprinzl/sacCer_global_coords.tsv.gz")
#' coords <- read_sprinzl_coords(path)
#' coords
read_sprinzl_coords <- function(path) {
  read_checked_tsv(
    path,
    c(
      trna_id = "c",
      seq_index = "d",
      sprinzl_label = "c",
      global_index = "d",
      region = "c",
      residue = "c"
    ),
    file_type = "a Sprinzl coordinates file"
  ) |>
    dplyr::rename("pos" = "seq_index") |>
    dplyr::select(
      "trna_id",
      "pos",
      "sprinzl_label",
      "global_index",
      "region",
      "residue"
    ) |>
    # The bundled tables are named after their organism
    record_source(list(
      trna_id = new_entry(sub(
        "(_global_coords)?\\.tsv(\\.gz)?$",
        "",
        basename(path)
      ))
    ))
}

#' Order Sprinzl position labels.
#'
#' Create an ordered factor from Sprinzl position labels, in the order the
#' positions occur along a tRNA from 5' to 3'. Lettered insertions follow
#' their number (e.g., "20", "20a", "20b", "21"). Variable arm positions sit
#' between 45 and 46 as "e11" to "e17", "e1" to "e5", then "e27" to "e21":
#' the 3' strand of the arm counts down so that paired positions share a last
#' digit. A base without a number, named after the base before it by
#' [prep_mod_heatmap()] (e.g., "20b+1"), follows that base.
#'
#' @param labels Character vector of Sprinzl labels.
#'
#' @return A factor with levels ordered from 5' to 3'.
#'
#' @export
#'
#' @examples
#' order_sprinzl_positions(c("20a", "20", "1", "21"))
#' order_sprinzl_positions(c("46", "e21", "e22", "e1", "e11", "45"))
order_sprinzl_positions <- function(labels) {
  positions <- unique(labels[!is.na(labels) & labels != ""])

  extra <- as.numeric(stringr::str_extract(positions, "(?<=\\+)\\d+$"))
  full <- positions
  positions <- sub("\\+\\d+$", "", positions)

  arm <- c(paste0("e", 11:17), paste0("e", 1:5), paste0("e", 27:21))
  in_arm <- match(positions, arm)

  number <- as.numeric(stringr::str_extract(positions, "^-?\\d+"))
  number[!is.na(in_arm)] <- 45
  number[positions == ""] <- -Inf

  letter <- match(
    tolower(stringr::str_extract(positions, "(?<=\\d)[A-Za-z]$")),
    letters
  )
  # Older files can write variable arm positions as "47:e1"
  colon <- as.numeric(stringr::str_extract(positions, "(?<=:e)\\d+$"))

  position_order <- order(
    number,
    dplyr::coalesce(in_arm, 0L),
    dplyr::coalesce(letter, 0L),
    dplyr::coalesce(colon, 0),
    dplyr::coalesce(extra, 0)
  )
  factor(labels, levels = full[position_order])
}

#' tRNA structural regions.
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' This function is deprecated and will be removed in a future release.
#' Use the `region` column of [read_sprinzl_coords()] instead. The
#' boundaries here differ from those tables, and position 44 is in two
#' regions.
#'
#' Return a named list mapping canonical tRNA structural region names
#' to integer vectors of Sprinzl position numbers.
#'
#' @return A named list of integer vectors.
#'
#' @export
#'
#' @examples
#' trna_regions()
trna_regions <- function() {
  lifecycle::deprecate_warn(
    "0.3.0",
    "trna_regions()",
    details = "Use the `region` column of `read_sprinzl_coords()` instead."
  )
  list(
    acceptor_stem = c(1L:7L, 66L:72L),
    d_arm = 8L:25L,
    anticodon_stem = c(26L:31L, 39L:44L),
    anticodon_loop = 32L:38L,
    variable_loop = 44L:48L,
    t_arm = 49L:65L,
    discriminator = 73L,
    cca = 74L:76L
  )
}

#' Compare a query tRNA to a reference by Sprinzl label.
#'
#' Aligns two tRNAs through their Sprinzl position labels and classifies
#' each reference position as `"match"`, `"substitution"` (same label,
#' different base) or `"deletion"` (label absent from the query). Query
#' positions whose label is absent from the reference are returned
#' separately as insertions.
#'
#' @param reference_coords,query_coords Tibbles of Sprinzl coordinates as
#'   returned by [read_sprinzl_coords()].
#' @param reference_id,query_id The `trna_id` of the reference and query tRNA
#'   within their coordinate tables.
#'
#' @return A list with two tibbles:
#'   - `reference`: one row per reference position with columns `pos`,
#'     `sprinzl_label`, `ref_base`, `query_pos`, `query_base` and `status`.
#'   - `insertions`: one row per query-only position with columns
#'     `query_pos`, `sprinzl_label`, `query_base`, `after_pos` and
#'     `after_label`, the reference position (sequence index and Sprinzl
#'     label) the inserted base follows. Both are `0`/`NA` at the 5' end.
#'
#' @export
#'
#' @examples
#' ecoli <- read_sprinzl_coords(
#'   clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
#' )
#' t4 <- read_sprinzl_coords(
#'   clover_example("sprinzl/phageT4_global_coords.tsv.gz")
#' )
#' d <- diff_sprinzl(ecoli, "tRNA-Gly-UCC-1-1", t4, "tRNA-Gly-UCC")
#' d$reference[d$reference$status != "match", ]
diff_sprinzl <- function(
  reference_coords,
  reference_id,
  query_coords,
  query_id
) {
  ref <- sprinzl_trna(reference_coords, reference_id, "reference_coords")
  qry <- sprinzl_trna(query_coords, query_id, "query_coords")

  idx <- match(ref$sprinzl_label, qry$sprinzl_label)
  status <- dplyr::case_when(
    is.na(idx) ~ "deletion",
    qry$base[idx] == ref$base ~ "match",
    .default = "substitution"
  )
  reference <- tibble::tibble(
    pos = ref$pos,
    sprinzl_label = ref$sprinzl_label,
    ref_base = ref$base,
    query_pos = qry$pos[idx],
    query_base = qry$base[idx],
    status = status
  )

  # The reference position each query row follows: the last query row at
  # or before it that also exists in the reference (0 at the 5' end).
  ref_pos_of_query <- ref$pos[match(qry$sprinzl_label, ref$sprinzl_label)]
  after <- cummax(replace(ref_pos_of_query, is.na(ref_pos_of_query), 0L))
  only_query <- is.na(ref_pos_of_query)
  insertions <- tibble::tibble(
    query_pos = qry$pos[only_query],
    sprinzl_label = qry$sprinzl_label[only_query],
    query_base = qry$base[only_query],
    after_pos = as.integer(after[only_query]),
    after_label = ref$sprinzl_label[match(after[only_query], ref$pos)]
  )

  list(reference = reference, insertions = insertions)
}

sprinzl_trna <- function(coords, trna_id, arg) {
  rows <- coords[coords$trna_id == trna_id, ]
  if (nrow(rows) == 0) {
    cli::cli_abort("tRNA {.val {trna_id}} not found in {.arg {arg}}.")
  }
  if (anyDuplicated(rows$sprinzl_label)) {
    cli::cli_abort(
      "{.val {trna_id}} has duplicated Sprinzl labels in {.arg {arg}}."
    )
  }
  rows <- rows[order(rows$pos), ]
  tibble::tibble(
    pos = as.integer(rows$pos),
    sprinzl_label = rows$sprinzl_label,
    base = chartr("T", "U", toupper(rows$residue))
  )
}
