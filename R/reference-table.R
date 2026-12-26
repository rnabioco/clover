# Reference metadata table -----------------------------------------------------

#' Describe every entry in an alignment reference.
#'
#' Nanopore tRNA reads are aligned to one FASTA that describes every tRNA in
#' the sample: charged and uncharged versions, host and phage, nuclear and
#' mitochondrial. `create_reference_table()` makes a table with one row per
#' FASTA entry, so that these facts can be read from columns instead of from
#' the entry names. It works on any reference, whichever adapters it was built
#' with, including one without adapters.
#'
#' Anything that cannot be worked out is left as `NA` and reported in a
#' warning. Correct the table by hand where needed and keep it with the FASTA.
#'
#' # Where the tRNA starts and ends
#'
#' No adapter sequence or length is assumed. For each entry, the first of these
#' that gives an answer is used, and `bounds_from` records which one it was:
#'
#' 1. `"supplied"`: the lengths in `bases_before` and `bases_after`.
#' 2. `"sequence"`: the entry contains exactly one of the tRNAs in `sequences`,
#'    in one place. A CCA that follows the match counts as part of the tRNA.
#' 3. `"adapter"`: the entry starts and ends with the same adapters as an entry
#'    that was placed by sequence. Both adapters must be at least 8 bases long.
#'
#' `bases_before` counts everything ahead of the first tRNA base, including any
#' extra base between the adapter and the tRNA.
#'
#' @param fasta Path to a FASTA file, or a [Biostrings::DNAStringSet]. As in
#'   an aligner, an entry's name ends at the first space.
#' @param sequences tRNA sequences without adapters, used to find the tRNA in
#'   each entry: a path to a FASTA file, a [Biostrings::DNAStringSet] or a
#'   character vector. The default, `NULL`, uses the tRNAs in clover's bundled
#'   Sprinzl tables. Supply your own for an organism that clover does not
#'   bundle.
#' @param bases_before,bases_after Number of bases before and after the tRNA,
#'   if you know them. Give one number for the whole reference, or a vector
#'   named by entry for some or all entries. Supply both or neither.
#' @param organism,genome Values for entries whose name does not give them.
#'   Give one string for the whole reference, or a vector named by entry.
#'   `organism` can also be named by genome, for example
#'   `c(host = "Escherichia coli", phage = "T4 phage")`. A genome given in the
#'   entry's name is kept.
#'
#' @return A tibble with one row per FASTA entry, in FASTA order:
#'   - `ref`: the entry's name, exactly as the aligner reports it
#'   - `name`: the tRNA the entry represents. Charged and uncharged entries for
#'     one tRNA share a name. `host-`, `nuc-`, a genome build such as `hg38-`,
#'     `-adapted` and `-uncharged` are removed, the anticodon is written with
#'     T, and `mito-` and `phage-` are kept
#'   - `organism`
#'   - `genome`: `"nuclear"`, `"mitochondrial"`, `"host"` or `"phage"`
#'   - `amino_acid`, `anticodon`
#'   - `reference`: `"charged"` or `"uncharged"`, or `NA` when the FASTA has
#'     no `-uncharged` entries
#'   - `bases_before`, `bases_after`: number of bases on each side of the tRNA
#'   - `bounds_from`: `"supplied"`, `"sequence"` or `"adapter"`
#'
#' @export
#'
#' @examples
#' create_reference_table(
#'   clover_example("ecoli/validated.fa.gz"),
#'   organism = c(host = "Escherichia coli", phage = "T4 phage")
#' )
create_reference_table <- function(
  fasta,
  sequences = NULL,
  bases_before = NULL,
  bases_after = NULL,
  organism = NULL,
  genome = NULL
) {
  entries <- reference_sequences(fasta)
  ref <- names(entries)

  if (length(entries) == 0 || is.null(ref) || any(ref == "")) {
    cli_abort("{.arg fasta} must have at least one entry, and all need names.")
  }
  if (is.null(bases_before) != is.null(bases_after)) {
    cli_abort("Supply both {.arg bases_before} and {.arg bases_after}.")
  }

  parsed <- parse_reference_names(ref)
  genome <- fill_reference_values(genome, ref, arg = "genome")
  check_genomes(genome)
  parsed$genome <- dplyr::coalesce(parsed$genome, genome)

  organism <- fill_reference_values(
    organism,
    ref,
    groups = parsed$genome,
    arg = "organism"
  )

  known <- if (is.null(sequences)) {
    bundled_trna_sequences()
  } else {
    drop_cca_tail(unname(reference_sequences(sequences)))
  }

  bounds <- find_trna_bounds(
    entries,
    known,
    fill_reference_values(bases_before, ref, arg = "bases_before"),
    fill_reference_values(bases_after, ref, arg = "bases_after")
  )

  table <- tibble::tibble(
    ref = ref,
    name = parsed$name,
    organism = as.character(organism),
    genome = parsed$genome,
    amino_acid = parsed$amino_acid,
    anticodon = parsed$anticodon,
    reference = parsed$reference,
    bases_before = bounds$before,
    bases_after = bounds$after,
    bounds_from = bounds$from
  )

  warn_reference_gaps(table, entries, bounds$disagrees)
  table
}

reference_sequences <- function(x) {
  if (is.character(x) && length(x) == 1 && file.exists(x)) {
    x <- read_fasta(x)
  }
  ids <- names(x)
  x <- chartr("U", "T", toupper(as.character(x)))
  if (!is.null(ids)) {
    names(x) <- sub("\\s.*$", "", ids)
  }
  if (any(!grepl("^[A-Z]+$", x))) {
    cli_abort(
      "Sequences must be a path to an existing FASTA file, a DNAStringSet or a
       character vector of non-empty sequences."
    )
  }
  x
}

bundled_trna_sequences <- function() {
  paths <- list.files(
    system.file("extdata", "sprinzl", package = "clover"),
    pattern = "\\.tsv\\.gz$",
    full.names = TRUE
  )
  seqs <- purrr::map(paths, function(path) {
    coords <- read_sprinzl_coords(path)
    coords <- coords[order(coords$trna_id, coords$pos), ]
    seqs <- vapply(
      split(coords$residue, coords$trna_id),
      paste,
      "",
      collapse = ""
    )
    drop_cca_tail(unname(reference_sequences(seqs)))
  })
  unique(unlist(seqs))
}

# Some sets include the 3' CCA and others leave it out. A few tRNAs also end in
# CCA before the tail is added, so only drop it when the whole set has it.
drop_cca_tail <- function(seqs) {
  if (all(endsWith(seqs, "CCA"))) sub("CCA$", "", seqs) else seqs
}

parse_reference_names <- function(ref) {
  parts <- stringr::str_match(
    ref,
    paste0(
      "^(?:(host|phage|nuc|mito|mt)-)?",
      # Some references put the genome build here, as in nuc-hg38-Ala-AGC-1-1
      "(?:[a-z][A-Za-z]*[0-9]+-)?",
      "((?:pre)?(?i:tRNA)-)?",
      "([A-Za-z]+[0-9]?)-([ACGTUN]{3})",
      "((?:-[0-9]+)*)",
      "(?:-adapted)?(-uncharged)?$"
    )
  )
  known <- !is.na(parts[, 1])
  genome <- c(
    host = "host",
    phage = "phage",
    nuc = "nuclear",
    mito = "mitochondrial",
    mt = "mitochondrial"
  )[parts[, 2]]
  prefix <- dplyr::case_when(
    genome == "mitochondrial" ~ "mito-",
    genome == "phage" ~ "phage-",
    .default = ""
  )
  anticodon <- chartr("U", "T", parts[, 5])
  uncharged <- grepl("-uncharged$", ref)

  tibble::tibble(
    name = dplyr::if_else(
      known,
      paste0(
        prefix,
        dplyr::if_else(grepl("^pre", parts[, 3]), "pretRNA-", "tRNA-"),
        parts[, 4],
        "-",
        anticodon,
        parts[, 6]
      ),
      NA_character_
    ),
    genome = unname(genome),
    amino_acid = parts[, 4],
    anticodon = anticodon,
    reference = if (any(uncharged)) {
      dplyr::if_else(uncharged, "uncharged", "charged")
    } else {
      NA_character_
    }
  )
}

# Expand one value, or a vector named by entry (or by group), to one per entry.
fill_reference_values <- function(x, ref, groups = NULL, arg) {
  if (is.null(x)) {
    return(rep(NA, length(ref)))
  }
  if (is.null(names(x))) {
    if (length(x) != 1) {
      cli_abort("{.arg {arg}} must be one value or a named vector.")
    }
    return(rep(x, length(ref)))
  }
  unmatched <- setdiff(names(x), c(ref, groups))
  if (length(unmatched) > 0) {
    cli_abort(
      "{.arg {arg}} has names not in the reference: {.val {unmatched}}."
    )
  }
  out <- unname(x[match(ref, names(x))])
  if (!is.null(groups)) {
    out <- dplyr::coalesce(out, unname(x[match(groups, names(x))]))
  }
  out
}

check_genomes <- function(genome) {
  allowed <- c("nuclear", "mitochondrial", "host", "phage")
  bad <- setdiff(genome, c(allowed, NA))
  if (length(bad) > 0) {
    cli_abort(
      "{.arg genome} must be one of {.val {allowed}}, not {.val {bad}}."
    )
  }
}

find_trna_bounds <- function(entries, known, before, after) {
  width <- nchar(entries)
  supplied <- !is.na(before) & !is.na(after)
  bad <- is.na(before) != is.na(after) |
    (supplied & (before < 0 | after < 0 | before + after >= width))
  if (any(bad)) {
    cli_abort(
      "{.arg bases_before} and {.arg bases_after} must both be given and leave
       some tRNA in {.val {names(entries)[bad]}}."
    )
  }

  found <- match_known_trnas(entries, known)
  found <- match_shared_adapters(entries, found)

  disagrees <- supplied &
    found$from %in% "sequence" &
    (found$before != before | found$after != after)

  list(
    before = as.integer(ifelse(supplied, before, found$before)),
    after = as.integer(ifelse(supplied, after, found$after)),
    from = ifelse(supplied, "supplied", found$from),
    disagrees = disagrees
  )
}

match_known_trnas <- function(entries, known) {
  hits <- purrr::map(known, function(seq) {
    at <- gregexpr(seq, entries, fixed = TRUE)
    n <- lengths(at)
    start <- unlist(at)
    tibble::tibble(
      entry = rep(seq_along(entries), n),
      start = start,
      end = start + nchar(seq) - 1L
    )[start > 0, ]
  }) |>
    purrr::list_rbind()

  # Keep each entry's longest match, unless another lies outside it
  hits <- hits |>
    dplyr::arrange(.data$entry, .data$start - .data$end) |>
    dplyr::filter(
      all(.data$start >= .data$start[1] & .data$end <= .data$end[1]),
      .by = "entry"
    ) |>
    dplyr::distinct(.data$entry, .keep_all = TRUE)
  cca <- substr(entries[hits$entry], hits$end + 1L, hits$end + 3L) == "CCA"
  hits$end <- hits$end + ifelse(cca, 3L, 0L)

  before <- after <- rep(NA_integer_, length(entries))
  before[hits$entry] <- hits$start - 1L
  after[hits$entry] <- nchar(entries[hits$entry]) - hits$end
  tibble::tibble(
    before = before,
    after = after,
    from = ifelse(is.na(before), NA_character_, "sequence")
  )
}

match_shared_adapters <- function(entries, found, min_adapter = 8) {
  # The last base before the tRNA can differ between entries, because some
  # designs put a variable base there, so it is not compared
  usable <- which(
    found$before > min_adapter & found$after >= min_adapter
  )
  adapters <- unique(tibble::tibble(
    before = found$before[usable],
    after = found$after[usable],
    start = substr(entries[usable], 1L, found$before[usable] - 1L),
    end = substring(
      entries[usable],
      nchar(entries[usable]) - found$after[usable] + 1L
    )
  ))

  for (i in which(is.na(found$from))) {
    fits <- startsWith(entries[i], adapters$start) &
      endsWith(entries[i], adapters$end) &
      nchar(entries[i]) > adapters$before + adapters$after
    # Where one adapter contains another, the longer one is the better match
    total <- adapters$before + adapters$after
    best <- which(fits & total == max(total[fits], 0))
    if (length(best) == 1) {
      found$before[i] <- adapters$before[best]
      found$after[i] <- adapters$after[best]
      found$from[i] <- "adapter"
    }
  }
  found
}

warn_reference_gaps <- function(table, entries, disagrees) {
  trna <- substr(
    entries,
    table$bases_before + 1L,
    nchar(entries) - table$bases_after
  )
  # Charged and uncharged entries share a name, and should share a sequence
  pairs <- unique(tibble::tibble(name = table$name, trna = trna))
  pairs <- pairs[!is.na(pairs$name) & !is.na(pairs$trna), ]
  shared <- table$name %in% pairs$name[duplicated(pairs$name)]
  repeated <- !is.na(table$name) &
    !duplicated(table$ref) &
    duplicated(table[c("name", "reference")])

  gaps <- list(
    "name repeated in the FASTA" = duplicated(table$ref),
    "name not understood" = is.na(table$name),
    "two entries for the same {.field name}" = repeated,
    "one {.field name} for different sequences" = shared,
    "no {.field organism}" = is.na(table$organism),
    "no {.field genome}" = is.na(table$genome),
    "tRNA start and end not found" = is.na(table$bounds_from),
    "supplied lengths disagree with the tRNA sequence" = disagrees
  )
  gaps <- purrr::keep(gaps, any)
  if (length(gaps) == 0) {
    return(invisible())
  }

  lines <- purrr::imap_chr(gaps, function(hit, what) {
    refs <- unique(table$ref[hit])
    # Double any braces so that cli prints them as they are
    shown <- gsub("([{}])", "\\1\\1", utils::head(refs, 3))
    shown <- paste0("{.val ", shown, "}", collapse = ", ")
    more <- if (length(refs) > 3) ", ..." else ""
    paste0(what, " (", sum(hit), "): ", shown, more)
  })
  cli_warn(c(
    "Some entries in the reference need checking.",
    stats::setNames(lines, rep("!", length(lines)))
  ))
}
