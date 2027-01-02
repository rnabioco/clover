# Reference metadata table -----------------------------------------------------

#' Describe every entry in an alignment reference.
#'
#' Nanopore tRNA reads are aligned to one FASTA that describes every tRNA in
#' the sample: host and phage, nuclear and mitochondrial, and in older
#' references a second, `-uncharged` entry for each tRNA.
#' `create_reference_table()` makes a table with one row per
#' FASTA entry, so that these facts can be read from columns instead of from
#' the entry names. It works on any reference, whichever adapters it was built
#' with, including one without adapters.
#'
#' Anything that cannot be worked out is left as `NA` and reported in a
#' warning. Correct the table where needed, save it with [readr::write_tsv()],
#' and keep it with the FASTA. Load it again with [read_reference_table()].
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
#'   entry's name is kept. Names give it with `nuc-`, `mito-` or `mt-`, `cp-`
#'   for chloroplasts, `host-` or `phage-`. For names without one of these, such
#'   as `tRNA-Ala-TGC-1-1`, give `genome` too, for example
#'   `genome = "nuclear"`.
#'
#' @return A tibble with one row per FASTA entry, in FASTA order:
#'   - `ref`: the entry's name, exactly as the aligner reports it
#'   - `name`: the tRNA the entry represents. In older references with a
#'     second, `-uncharged` entry for each tRNA, both share a name. `host-`, `nuc-`, a genome build such as `hg38-`,
#'     `-adapted` and `-uncharged` are removed, the anticodon is written with
#'     T, and `mito-`, `cp-` and `phage-` are kept
#'   - `organism`
#'   - `genome`: `"nuclear"`, `"mitochondrial"`, `"chloroplast"`, `"host"` or
#'     `"phage"`
#'   - `amino_acid`, `anticodon`
#'   - `reference`: `NA` when each tRNA has one entry. In older references
#'     with two, `"uncharged"` for the entries named `-uncharged` and
#'     `"charged"` for the others. This describes the entry, not the reads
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

#' Read a saved reference table.
#'
#' Read a table made by [create_reference_table()] and saved as a TSV file,
#' for example after correcting it by hand.
#'
#' @param path Path to a TSV file. It needs a `ref` column with one row per
#'   entry in the alignment reference. Any other column that
#'   [create_reference_table()] makes is filled with `NA` if it is missing, and
#'   extra columns are kept.
#'
#' @return A tibble with the columns described in [create_reference_table()].
#'
#' @export
#'
#' @examples
#' tbl <- create_reference_table(
#'   clover_example("ecoli/validated.fa.gz"),
#'   organism = c(host = "Escherichia coli", phage = "T4 phage")
#' )
#' path <- tempfile(fileext = ".tsv")
#' readr::write_tsv(tbl, path)
#' read_reference_table(path)
read_reference_table <- function(path) {
  table <- readr::read_tsv(
    path,
    col_types = readr::cols(.default = readr::col_character())
  )
  check_reference_table(table)
}

#' Add reference metadata to a table of results.
#'
#' Look up each row's `ref` in a reference table and add what the table says
#' about it: `name`, `organism`, `genome`, `amino_acid`, `anticodon` and
#' `reference`. [read_pipeline_results()] and [create_clover()] do this for
#' you. Use this function for files read one at a time, such as with
#' [read_bcerror()] or [read_bedmethyl()].
#'
#' @param data A data frame with a `ref` column holding names as the aligner
#'   reports them.
#' @param reference_table A table from [create_reference_table()] or
#'   [read_reference_table()], or a path to a saved one.
#'
#' @return `data` with the metadata columns added at the end. Rows and their
#'   order do not change. Columns of the same names already in `data` are
#'   replaced, so a corrected table can be added again. Rows whose `ref` is not
#'   in the table get `NA`, with a warning.
#'
#' @export
#'
#' @examples
#' tbl <- create_reference_table(
#'   clover_example("ecoli/validated.fa.gz"),
#'   organism = c(host = "Escherichia coli", phage = "T4 phage")
#' )
#' path <- "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.bcerror.tsv.gz"
#' read_bcerror(clover_example(path)) |>
#'   add_reference_info(tbl)
add_reference_info <- function(data, reference_table) {
  if (!"ref" %in% names(data)) {
    cli_abort("{.arg data} must have a {.field ref} column.")
  }
  table <- check_reference_table(reference_table)
  check_shared_names(table)
  warn_missing_refs(data$ref, table)
  join_reference_info(data, table)
}

# How the start of a name says which genome a tRNA comes from. `kept` is what
# stays in `name`, so that tRNAs of different genomes never share one. To change
# or add a mark, change this table only.
genome_marks <- tibble::tribble(
  ~mark   , ~genome         , ~kept    ,
  "host"  , "host"          , ""       ,
  "phage" , "phage"         , "phage-" ,
  "nuc"   , "nuclear"       , ""       ,
  "mito"  , "mitochondrial" , "mito-"  ,
  "mt"    , "mitochondrial" , "mito-"  ,
  "cp"    , "chloroplast"   , "cp-"
)

known_genomes <- c("nuclear", "mitochondrial", "chloroplast", "host", "phage")

# A regular expression for the marks of organelles that stay in `name`
organelle_marks <- function() {
  kept <- genome_marks$kept[
    genome_marks$genome %in% c("mitochondrial", "chloroplast")
  ]
  paste(sub("-$", "", unique(kept)), collapse = "|")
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
      "^(?:(",
      paste(genome_marks$mark, collapse = "|"),
      ")-)?",
      # Some references put the genome build here, as in nuc-hg38-Ala-AGC-1-1
      "(?:[a-z][A-Za-z]*[0-9]+-)?",
      "((?:pre)?(?i:tRNA)-)?",
      "([A-Za-z]+[0-9]?)-([ACGTUN]{3})",
      "((?:-[0-9]+)*)",
      "(?:-adapted)?(-uncharged)?$"
    )
  )
  known <- !is.na(parts[, 1])
  mark <- match(parts[, 2], genome_marks$mark)
  genome <- genome_marks$genome[mark]
  prefix <- dplyr::coalesce(genome_marks$kept[mark], "")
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
    genome = genome,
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
  # Entries without a genome are reported later, so a genome's name is not
  # an error just because no entry is known to be from it
  known <- if (anyNA(groups) && !is.null(groups)) known_genomes
  unmatched <- setdiff(names(x), c(ref, groups, known))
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
  bad <- setdiff(genome, c(known_genomes, NA))
  if (length(bad) > 0) {
    cli_abort(
      "{.arg genome} must be one of {.val {known_genomes}}, not {.val {bad}}."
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
    stats::setNames(lines, rep("!", length(lines))),
    if (anyNA(table$genome)) {
      c(
        i = "For entries whose name does not give the genome, use the
             {.arg genome} argument, such as {.code genome = \"nuclear\"}."
      )
    }
  ))
}

reference_info_cols <- c(
  "name",
  "organism",
  "genome",
  "amino_acid",
  "anticodon",
  "reference"
)

check_reference_table <- function(table) {
  if (is.character(table) && length(table) == 1) {
    return(read_reference_table(table))
  }
  if (!is.data.frame(table) || !"ref" %in% names(table)) {
    cli_abort(
      "The reference table must be a data frame with a {.field ref} column, or
       a path to one.",
      call = NULL
    )
  }
  table <- tibble::as_tibble(table)
  if (anyNA(table$ref) || anyDuplicated(table$ref)) {
    cli_abort(
      "Each {.field ref} in the reference table must be present and appear
       once.",
      call = NULL
    )
  }

  for (col in c("ref", reference_info_cols, "bounds_from")) {
    table[[col]] <- as.character(table[[col]] %||% NA)
  }
  for (col in c("bases_before", "bases_after")) {
    table[[col]] <- as.integer(table[[col]] %||% NA)
  }
  check_genomes(table$genome)
  dplyr::relocate(
    table,
    dplyr::all_of(c(
      "ref",
      reference_info_cols,
      "bases_before",
      "bases_after",
      "bounds_from"
    ))
  )
}

join_reference_info <- function(data, table) {
  rows <- match(as.character(data$ref), table$ref)
  info <- table[rows, reference_info_cols]
  dplyr::bind_cols(
    dplyr::select(data, -dplyr::any_of(reference_info_cols)),
    info
  )
}

warn_missing_refs <- function(refs, table) {
  missing <- setdiff(as.character(refs), table$ref)
  if (length(missing) > 0) {
    cli_warn(
      "{length(missing)} name{?s} in the data {?is/are} not in the reference
       table: {.val {missing}}."
    )
  }
}

# Say which tRNAs have no genome, because a blank column is easy to miss
inform_missing_genomes <- function(refs, table) {
  genome <- table$genome[match(refs, table$ref)]
  missing <- refs[is.na(genome) & refs %in% table$ref]
  if (length(missing) > 0) {
    cli_inform(c(
      "!" = "The {.field genome} column is blank for {length(missing)} of
             {length(refs)} tRNA{?s}. Names like {.val {missing[1]}} don't say
             which genome the tRNA is from.",
      i = "To fill it in, make a table with
           {.code create_reference_table(fasta, genome = \"nuclear\")}, or the
           genome that applies, and give it as {.arg reference_table}."
    ))
  }
}

# The table used when none is supplied: whatever the names and the FASTA give.
# It never warns, because create_reference_table() is there to list the gaps.
default_reference_table <- function(refs, fasta = NULL) {
  bounds <- NULL
  if (!is.null(fasta) && file.exists(fasta)) {
    bounds <- tryCatch(
      suppressWarnings(create_reference_table(fasta)),
      error = function(e) NULL
    )
  }
  # Read all the names together, so that "-uncharged" in any of them counts
  refs <- unique(c(bounds$ref, as.character(refs)))
  table <- dplyr::bind_cols(
    tibble::tibble(ref = refs),
    parse_reference_names(refs)
  )
  for (col in c("bases_before", "bases_after", "bounds_from")) {
    table[[col]] <- bounds[[col]][match(refs, bounds$ref)]
  }
  check_reference_table(table)
}
