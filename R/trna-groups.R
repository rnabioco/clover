# Group tRNAs, and compare nuclear with mitochondrial tRNAs --------------------

#' Add a column that groups similar tRNAs.
#'
#' Eukaryotic genomes hold hundreds of tRNA genes, and many differ by a base or
#' two. `add_trna_groups()` says which group each row belongs to, so that a
#' figure can start with one row per anticodon and a group can then be opened
#' with [dplyr::filter()].
#'
#' Nuclear, mitochondrial, chloroplast, host and phage tRNAs are never put in
#' one group: `mito-`, `cp-` and `phage-` stay in the group's name.
#'
#' @param data A data frame with a `ref` column, such as results from
#'   [read_pipeline_results()], [compute_charging_diffs()] or
#'   [tidy_deseq_results()]. A `name` column from a reference table is used if
#'   there is one. Otherwise the tRNA is read from `ref`.
#' @param level How far to group:
#'   - `"anticodon"` (default): `tRNA-Ala-AGC`
#'   - `"isodecoder"`: `tRNA-Ala-AGC-1`, genes with the same number after the
#'     anticodon. In GtRNAdb names these usually share a mature sequence.
#'   - `"amino_acid"`: `tRNA-Ala`
#'   - `"gene"`: `tRNA-Ala-AGC-1-1`, no grouping
#'
#' @return `data` with a `group` column. Rows whose name is not understood are
#'   their own group.
#'
#' @section How well reads separate similar tRNAs:
#' It is not known how reliably nanopore reads align to the right one of
#' several nearly identical references. Read differences between members of a
#' group with care. Use [find_similar_trnas()] to list tRNAs that are close to
#' one in another group, where a misplaced read would also change the group's
#' total.
#'
#' @export
#'
#' @examples
#' charging <- read_pipeline_results(
#'   clover_example("ecoli/config.yaml"),
#'   types = "charging"
#' )$charging
#' grouped <- add_trna_groups(charging)
#'
#' # Open one group into its tRNAs
#' dplyr::filter(grouped, group == "tRNA-Ala-GGC")
add_trna_groups <- function(
  data,
  level = c("anticodon", "isodecoder", "amino_acid", "gene")
) {
  level <- match.arg(level)
  if (!"ref" %in% names(data)) {
    cli_abort("{.arg data} must have a {.field ref} column.")
  }
  ref <- as.character(data$ref)
  name <- parse_reference_names(ref)$name
  if ("name" %in% names(data)) {
    name <- dplyr::coalesce(as.character(data$name), name)
  }

  pattern <- c(
    anticodon = "^(.*tRNA-[^-]+-[ACGTN]{3}).*$",
    isodecoder = "^(.*tRNA-[^-]+-[ACGTN]{3}(?:-[0-9]+)?).*$",
    amino_acid = "^(.*tRNA-[^-]+).*$",
    gene = "^(.*)$"
  )[[level]]
  data$group <- dplyr::coalesce(sub(pattern, "\\1", name, perl = TRUE), ref)
  data
}

#' Add up charging counts within groups of tRNAs.
#'
#' The result has the same columns as charging data for single tRNAs, with the
#' group in `ref`, so it can go straight into [compute_charging_diffs()],
#' [abundance_count_matrix()] or [charging_count_matrix()].
#'
#' Older references have a second, `-uncharged` entry for each tRNA. Its counts
#' stay separate, as they are for single tRNAs.
#'
#' @param charging_data Charging data for one or more samples, from
#'   [read_pipeline_results()] or [read_charging_multi()].
#' @param level How far to group. See [add_trna_groups()].
#'
#' @return A tibble with one row per sample and group: every column of
#'   `charging_data` that has a single value within each group, the summed
#'   count and CPM columns, and `n_trnas`, the number of tRNAs added up.
#'
#' @inheritSection add_trna_groups How well reads separate similar tRNAs
#'
#' @seealso [find_split_groups()] to find groups whose tRNAs change in
#'   opposite directions, which a sum hides.
#'
#' @export
#'
#' @examples
#' charging <- read_pipeline_results(
#'   clover_example("ecoli/config.yaml"),
#'   types = "charging"
#' )$charging
#' sum_trna_groups(charging)
sum_trna_groups <- function(
  charging_data,
  level = c("anticodon", "isodecoder", "amino_acid", "gene")
) {
  level <- match.arg(level)
  data <- add_trna_groups(charging_data, level)
  uncharged <- grepl("-uncharged$", data$ref) & data$group != data$ref
  data$ref <- paste0(data$group, ifelse(uncharged, "-uncharged", ""))

  counts <- grep("^(counts|cpm)_(un)?charged$", names(data), value = TRUE)
  keys <- intersect(c("sample_id", "ref"), names(data))
  other <- setdiff(names(data), c(keys, counts, "name", "group"))
  single <- vapply(
    other,
    \(col) {
      nrow(dplyr::distinct(data[c(keys, col)])) ==
        nrow(dplyr::distinct(data[keys]))
    },
    logical(1)
  )
  if ("organism" %in% other && !single[["organism"]]) {
    cli_abort(
      "Some groups hold tRNAs from more than one organism. Filter
       {.arg charging_data} to one organism first."
    )
  }

  data |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(counts), sum),
      n_trnas = dplyr::n(),
      .by = dplyr::all_of(c(keys, other[single]))
    ) |>
    dplyr::relocate(dplyr::all_of(c(keys, counts, "n_trnas")))
}

#' Find groups whose tRNAs change in opposite directions.
#'
#' When one tRNA in a group goes up and another goes down, their sum can look
#' unchanged. `find_split_groups()` finds those groups from the changes of the
#' single tRNAs.
#'
#' @param changes A data frame with one row per tRNA, from
#'   [compute_charging_diffs()] or [tidy_deseq_results()].
#' @param level How far to group. See [add_trna_groups()].
#' @param min_change Smallest change that counts, in the units of `changes`.
#'   The default is 0.05 for charging ratios and 0.5 for log2 fold changes.
#' @param min_se A change must also be at least this many standard errors from
#'   zero. Default `2`.
#'
#' @return A tibble with one row per group:
#'   - `group`, `n_trnas`
#'   - `n_up`, `n_down`: tRNAs that go up or down by enough to count
#'   - `n_unclear`: tRNAs with no change or no standard error, for example
#'     because a condition has one sample
#'   - `split`: `TRUE` when some go up and others go down
#'   - `lowest`, `highest`: the smallest and largest change in the group
#'
#' `split = FALSE` does not show that the members agree. The change may be too
#' small or too variable to call.
#'
#' @inheritSection add_trna_groups How well reads separate similar tRNAs
#'
#' @export
#'
#' @examples
#' changes <- tibble::tibble(
#'   ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1", "tRNA-Gly-GCC-1-1"),
#'   diff = c(0.2, -0.2, 0.1),
#'   se_diff = 0.02
#' )
#' find_split_groups(changes)
find_split_groups <- function(
  changes,
  level = c("anticodon", "isodecoder", "amino_acid"),
  min_change = NULL,
  min_se = 2
) {
  level <- match.arg(level)
  if (all(c("diff", "se_diff") %in% names(changes))) {
    change <- changes$diff
    se <- changes$se_diff
    min_change <- min_change %||% 0.05
  } else if (all(c("log2FoldChange", "lfcSE") %in% names(changes))) {
    change <- changes$log2FoldChange
    se <- changes$lfcSE
    min_change <- min_change %||% 0.5
  } else {
    cli_abort(
      "{.arg changes} must come from {.fn compute_charging_diffs} or
       {.fn tidy_deseq_results}."
    )
  }

  clear <- abs(change) >= min_change & abs(change) >= min_se * se
  changes <- add_trna_groups(changes, level)
  tibble::tibble(group = changes$group, change = change, clear = clear) |>
    dplyr::summarise(
      n_trnas = dplyr::n(),
      n_up = sum(.data$clear & .data$change > 0, na.rm = TRUE),
      n_down = sum(.data$clear & .data$change < 0, na.rm = TRUE),
      n_unclear = sum(is.na(.data$clear)),
      split = .data$n_up > 0 & .data$n_down > 0,
      lowest = lowest_or_na(.data$change),
      highest = -lowest_or_na(-.data$change),
      .by = "group"
    ) |>
    dplyr::arrange(dplyr::desc(.data$split), .data$group)
}

lowest_or_na <- function(x) {
  if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
}

#' Find tRNAs that are nearly the same as another in the reference.
#'
#' List pairs of tRNAs whose sequences, without adapters, differ by only a few
#' bases. By default only pairs with different anticodons are listed: if reads
#' from one were placed on the other, grouping by anticodon would not hide it.
#'
#' The list describes the reference, not the data. It does not show that reads
#' are misplaced.
#'
#' @param fasta The alignment reference: a path to a FASTA file or a
#'   [Biostrings::DNAStringSet].
#' @param reference_table Its table, from [create_reference_table()] or
#'   [read_reference_table()], or a path to a saved one. It says where the tRNA
#'   is in each entry.
#' @param max_bases Largest number of bases that may differ. A changed, a
#'   missing and an extra base each count as one. Default `2`.
#' @param different_anticodon If `TRUE` (default), list only pairs with
#'   different anticodons. If `FALSE`, list all pairs. With `max_bases = 0`,
#'   that gives the tRNAs with identical sequences.
#'
#' @return A tibble with `name`, `anticodon`, `similar_to`,
#'   `similar_anticodon` and `n_bases`, the number of bases that differ. Each
#'   pair appears twice, once for each tRNA. Entries whose tRNA has no known
#'   start and end are left out, with a warning.
#'
#' @export
#'
#' @examples
#' fasta <- clover_example("ecoli/validated.fa.gz")
#' tbl <- create_reference_table(
#'   fasta,
#'   organism = c(host = "Escherichia coli", phage = "T4 phage")
#' )
#' find_similar_trnas(fasta, tbl)
find_similar_trnas <- function(
  fasta,
  reference_table,
  max_bases = 2,
  different_anticodon = TRUE
) {
  table <- check_reference_table(reference_table)
  entries <- reference_sequences(fasta)
  entries <- entries[!duplicated(names(entries))]
  table <- table[match(names(entries), table$ref), ]

  placed <- !is.na(table$bases_before) &
    !is.na(table$bases_after) &
    !is.na(table$name)
  if (any(!placed)) {
    cli_warn(
      "{sum(!placed)} entr{?y/ies} left out, with no name or no known tRNA
       start and end: {.val {names(entries)[!placed]}}."
    )
  }
  keep <- placed & !table$reference %in% "uncharged"
  table <- table[keep, ]
  entries <- entries[keep]
  trna <- substr(
    entries,
    table$bases_before + 1,
    nchar(entries) - table$bases_after
  )

  # Compare each distinct sequence once
  distinct <- unique(unname(trna))
  distance <- utils::adist(distinct)
  row <- match(trna, distinct)
  close <- which(
    distance[row, row, drop = FALSE] <= max_bases,
    arr.ind = TRUE
  )
  a <- close[, 1]
  b <- close[, 2]
  pairs <- tibble::tibble(
    name = table$name[a],
    anticodon = table$anticodon[a],
    similar_to = table$name[b],
    similar_anticodon = table$anticodon[b],
    n_bases = as.integer(distance[cbind(row[a], row[b])])
  )
  pairs <- pairs[a != b, ]
  if (different_anticodon) {
    pairs <- dplyr::filter(
      pairs,
      .data$anticodon != .data$similar_anticodon
    )
  }
  dplyr::arrange(pairs, .data$name, .data$n_bases, .data$similar_to)
}

#' Prepare a position heatmap with one row per group of tRNAs.
#'
#' [prep_mod_heatmap()] gives one row per tRNA, which is too many to read for
#' most eukaryotes. `prep_group_heatmap()` gives one row per anticodon, or
#' another level, for [plot_mod_heatmap()]. It also marks positions where the
#' tRNAs in a group are not alike.
#'
#' @param data A data frame with `ref`, `pos` and a value column, such as the
#'   output of [compute_bcerror_delta()], with one row per tRNA and position.
#'   Rows for `-uncharged` entries are left out.
#' @param sprinzl_coords Sprinzl coordinates from [read_sprinzl_coords()],
#'   including the `residue` column. To show nuclear and mitochondrial tRNAs
#'   together, combine their tables with [dplyr::bind_rows()].
#' @param value_col Column with the value to show. Default `"delta"`.
#' @param level How far to group. See [add_trna_groups()].
#' @param weight_col Column with a weight for each row, such as the number of
#'   reads at that position over all samples. The default, `NULL`, counts each
#'   tRNA equally. See below.
#' @param bases Which bases to show. Some tRNAs have bases that Sprinzl
#'   numbering has no number for. `"standard"` leaves them out and names them
#'   in a message. `"all"` gives each its own column beside the base it
#'   follows, named like `"20b+1"`. Two tRNAs in the same such column both have
#'   an extra base there, but the two bases may not match. `"auto"` (default)
#'   shows all bases when every tRNA is for the same amino acid.
#'
#' @return A tibble with one row per group and position:
#'   - `group`, and `sprinzl_label` as a factor ordered from 5' to 3'
#'   - the value column, named as in `data`
#'   - `n_trnas`: tRNAs in the group
#'   - `n_lacking`: tRNAs in the group that do not have this position
#'   - `n_used`: tRNAs that went into the value
#'   - `bases`: the bases at this position with the number of tRNAs that have
#'     each, such as `"A:7 G:3"`
#'   - `mixed`: `TRUE` when the tRNAs have different bases here, or when some
#'     lack the position
#'   - `lowest`, `highest`: the smallest and largest value of a single tRNA
#'
#' @section How a group's value is computed:
#' The value is the mean over the tRNAs that have the position, whichever base
#' they have. A tRNA that lacks the position is left out, not counted as zero.
#' If only some tRNAs carry the modified base, the mean is therefore smaller
#' than the change in those tRNAs, and if some go up and others go down, the
#' mean can be near zero. Look at `mixed`, `bases`, `lowest` and `highest`, or
#' open the group with [add_trna_groups()], before reading a pale cell as no
#' change.
#'
#' [plot_mod_heatmap()] draws a gray cell both where no tRNA in the group has
#' the position and where none has a usable value. `n_used` is 0 for the second.
#'
#' Without `weight_col`, a tRNA with few reads counts as much as one with
#' many, and the pipeline reports an error rate of 0 for a tRNA with no reads.
#' Filter out positions with few reads first, or give the reads as weights.
#' Rows with a missing value, or a missing or zero weight, are not used. Take
#' the difference between conditions for each tRNA first, as
#' [compute_bcerror_delta()] does. If the reads were pooled first, a change in
#' which tRNA is abundant would look like a change in modification.
#'
#' @inheritSection add_trna_groups How well reads separate similar tRNAs
#'
#' @export
#'
#' @examples
#' coords <- read_sprinzl_coords(
#'   clover_example("sprinzl/hg38_global_coords.tsv.gz")
#' )
#' ala <- dplyr::filter(coords, grepl("^tRNA-Ala", trna_id))
#' # Made-up values
#' changes <- tibble::tibble(
#'   ref = ala$trna_id,
#'   pos = ala$pos,
#'   delta = ifelse(ala$sprinzl_label == "34", 0.2, 0)
#' )
#' heatmap <- prep_group_heatmap(changes, coords)
#'
#' # Dots mark positions where the tRNAs in a group are not alike
#' plot_mod_heatmap(
#'   heatmap,
#'   value_col = "delta",
#'   ref_col = "group",
#'   cluster = FALSE,
#'   highlight_col = "mixed"
#' )
prep_group_heatmap <- function(
  data,
  sprinzl_coords,
  value_col = "delta",
  level = c("anticodon", "isodecoder", "amino_acid", "gene"),
  weight_col = NULL,
  bases = c("auto", "standard", "all")
) {
  level <- match.arg(level)
  bases <- match.arg(bases)
  missing <- setdiff(c("ref", "pos", value_col, weight_col), names(data))
  if (length(missing) > 0) {
    cli_abort("{.arg data} has no {.field {missing}} column{?s}.")
  }
  missing <- setdiff(
    c("trna_id", "pos", "sprinzl_label", "residue"),
    names(sprinzl_coords)
  )
  if (length(missing) > 0) {
    cli_abort("{.arg sprinzl_coords} has no {.field {missing}} column{?s}.")
  }

  data <- data[!grepl("-uncharged$", data$ref), ]
  values <- tibble::tibble(
    trna = add_trna_groups(data, "gene")$group,
    pos = data$pos,
    value = data[[value_col]],
    weight = if (is.null(weight_col)) 1 else data[[weight_col]]
  )
  if (anyDuplicated(values[c("trna", "pos")])) {
    cli_abort(c(
      "{.arg data} must have one row per tRNA and position.",
      i = "Combine samples or conditions first, for example with
           {.fn compute_bcerror_delta}."
    ))
  }
  if (any(values$weight < 0, na.rm = TRUE)) {
    cli_abort("{.field {weight_col}} must not have negative values.")
  }

  positions <- tibble::tibble(
    trna_id = add_trna_groups(
      data.frame(ref = sprinzl_coords$trna_id),
      "gene"
    )$group,
    pos = sprinzl_coords$pos,
    sprinzl_label = sprinzl_coords$sprinzl_label,
    residue = sprinzl_coords$residue
  )
  placed <- place_bases(values$trna, values$pos, positions, bases)
  positions <- add_base_columns(positions) |>
    dplyr::mutate(
      # The name in the data, which can differ from the one in the table
      trna = placed$matches$trna[
        match(sprinzl_match_name(.data$trna_id), placed$matches$key)
      ],
      sprinzl_label = if (placed$every_base) {
        .data$column
      } else {
        ifelse(.data$numbered, .data$sprinzl_label, NA)
      },
      base = chartr("T", "U", toupper(.data$residue))
    )

  # Start from every position each tRNA has, so that a tRNA without the
  # position can be told from one without reads there
  cells <- positions |>
    dplyr::filter(
      .data$trna %in% values$trna,
      !is.na(.data$sprinzl_label)
    ) |>
    dplyr::left_join(values, by = c("trna", "pos")) |>
    dplyr::mutate(
      used = !is.na(.data$value) & !is.na(.data$weight) & .data$weight > 0,
      ref = .data$trna
    ) |>
    add_trna_groups(level) |>
    dplyr::mutate(n_trnas = dplyr::n_distinct(.data$trna), .by = "group")

  result <- cells |>
    dplyr::summarise(
      mean = if (any(.data$used)) {
        stats::weighted.mean(
          .data$value[.data$used],
          .data$weight[.data$used]
        )
      } else {
        NA_real_
      },
      n_lacking = .data$n_trnas[1] - dplyr::n_distinct(.data$trna),
      n_used = dplyr::n_distinct(.data$trna[.data$used]),
      bases = count_bases(.data$trna, .data$base),
      mixed = .data$n_lacking > 0 | dplyr::n_distinct(.data$base) > 1,
      lowest = lowest_or_na(.data$value[.data$used]),
      highest = -lowest_or_na(-.data$value[.data$used]),
      .by = c("group", "sprinzl_label", "n_trnas")
    ) |>
    dplyr::mutate(
      sprinzl_label = order_sprinzl_positions(.data$sprinzl_label)
    ) |>
    dplyr::relocate("mean", .after = "sprinzl_label") |>
    dplyr::arrange(.data$group, .data$sprinzl_label)
  names(result)[names(result) == "mean"] <- value_col

  left_out <- placed$left_out
  left_out$row <- add_trna_groups(
    data.frame(ref = left_out$trna),
    level
  )$group
  entry <- find_entry(data, value_col)
  columns <- list(
    entry,
    new_entry("the tRNAs in the group differ at this position")
  )
  result <- record_source(
    result,
    stats::setNames(columns, c(value_col, "mixed")),
    filters = paste(
      "Cells: mean of the tRNAs with the same",
      sub("_", " ", level)
    ),
    from = data
  )
  set_left_out(result, left_out)
}

# "A:7 G:3", most common first
count_bases <- function(trna, base) {
  n <- table(base[!duplicated(paste(trna, base))])
  n <- n[order(-n, names(n))]
  paste0(names(n), ":", n, collapse = " ")
}

#' Summarize charging or abundance for nuclear and mitochondrial tRNAs.
#'
#' Nuclear and mitochondrial tRNAs are mostly charged by different enzymes, so
#' it matters whether a change happens in one set, the other or both.
#' `summarize_by_genome()` gives one value per sample, genome and group of
#' tRNAs, and [plot_by_genome()] draws them side by side.
#'
#' @param charging_data Charging data with `sample_id` and `genome` columns,
#'   from [read_pipeline_results()] or [create_clover()]. When entry names do
#'   not say which tRNAs are nuclear, supply a reference table made with
#'   `create_reference_table(genome = "nuclear")`.
#' @param measure `"charging"` for the share of a group's reads that are
#'   charged, or `"abundance"` for the group's reads as a percentage of all
#'   nuclear and mitochondrial tRNA reads in the sample.
#' @param level How far to group. See [add_trna_groups()].
#' @param min_count Leave out a group in a sample with fewer reads than this.
#'   Default `50`.
#' @param entries Only matters for older references, which have a second,
#'   `-uncharged` entry for each tRNA. The default follows the
#'   rest of clover: `"charged"` for charging, as in
#'   [compute_charging_diffs()], and `"all"` for abundance. Many reads can sit
#'   on the uncharged entries, so check how the choice affects your data.
#'
#' @return A tibble with `sample_id`, `genome`, `group`, `amino_acid`,
#'   `label` (the group without `mito-` and `tRNA-`, the same in both genomes),
#'   `n_trnas`, `reads`, `value`, and any column of `charging_data` with one
#'   value per sample, such as `condition`.
#'
#' @section What abundance means here:
#' The library captures tRNAs with a mature 3' end, so abundance is the share
#' of that pool, not of all tRNA in the cell. It is also relative: if nuclear
#' tRNAs go up, mitochondrial ones go down even when their number is unchanged.
#'
#' @inheritSection add_trna_groups How well reads separate similar tRNAs
#'
#' @export
#'
#' @examples
#' charging <- tibble::tibble(
#'   sample_id = "s1",
#'   ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1", "mito-tRNA-Ala-TGC"),
#'   genome = c("nuclear", "nuclear", "mitochondrial"),
#'   counts_charged = c(80, 60, 30),
#'   counts_uncharged = c(20, 40, 70)
#' )
#' summarize_by_genome(charging)
summarize_by_genome <- function(
  charging_data,
  measure = c("charging", "abundance"),
  level = c("anticodon", "isodecoder", "amino_acid", "gene"),
  min_count = 50,
  entries = NULL
) {
  measure <- match.arg(measure)
  level <- match.arg(level)
  entries <- entries %||% if (measure == "charging") "charged" else "all"
  entries <- match.arg(entries, c("charged", "all"))

  needed <- c(
    "ref",
    "sample_id",
    "genome",
    "counts_charged",
    "counts_uncharged"
  )
  missing <- setdiff(needed, names(charging_data))
  if (length(missing) > 0) {
    cli_abort("{.arg charging_data} has no {.field {missing}} column{?s}.")
  }
  if (anyNA(charging_data$genome)) {
    cli_abort(c(
      "The genome is not known for every tRNA in {.arg charging_data}.",
      i = "Load the data with a reference table made with
           {.code create_reference_table(genome = \"nuclear\")}."
    ))
  }
  data <- dplyr::filter(
    charging_data,
    .data$genome %in% c("nuclear", "mitochondrial")
  )
  if (nrow(data) == 0) {
    cli_abort(
      "{.arg charging_data} has no nuclear or mitochondrial tRNAs."
    )
  }
  other <- setdiff(charging_data$ref, data$ref)
  left_out <- new_left_out(
    kind = rep("tRNA", length(other)),
    trna = other,
    item = rep(NA_character_, length(other)),
    why = rep("Neither nuclear nor mitochondrial", length(other))
  )
  if (entries == "charged") {
    data <- dplyr::filter(data, !grepl("-uncharged$", .data$ref))
  }

  sample_cols <- setdiff(
    names(data),
    c(needed, reference_info_cols, "cpm_charged", "cpm_uncharged", "group")
  )
  n_samples <- length(unique(data$sample_id))
  sample_cols <- Filter(
    \(col) nrow(dplyr::distinct(data[c("sample_id", col)])) == n_samples,
    sample_cols
  )

  data <- add_trna_groups(data, level)
  data$amino_acid <- sub("^.*tRNA-([^-]+).*$", "\\1", data$group)
  data$trna <- sub("-uncharged$", "", data$ref)
  result <- data |>
    dplyr::summarise(
      n_trnas = dplyr::n_distinct(.data$trna),
      reads = sum(.data$counts_charged + .data$counts_uncharged),
      charged = sum(.data$counts_charged),
      .by = dplyr::all_of(
        c("sample_id", sample_cols, "genome", "group", "amino_acid")
      )
    ) |>
    dplyr::mutate(total = sum(.data$reads), .by = "sample_id")
  few <- result[result$reads < min_count | result$reads == 0, ]
  left_out <- dplyr::bind_rows(
    left_out,
    new_left_out(
      kind = rep("value", nrow(few)),
      trna = few$group,
      item = as.character(few$sample_id),
      why = rep(
        paste("Fewer than", max(min_count, 1), "reads in the sample"),
        nrow(few)
      )
    )
  )
  inform_left_out(left_out)
  result <- result |>
    dplyr::filter(.data$reads >= min_count, .data$reads > 0) |>
    dplyr::mutate(
      value = if (measure == "charging") {
        .data$charged / .data$reads
      } else {
        100 * .data$reads / .data$total
      },
      genome = factor(.data$genome, levels = c("nuclear", "mitochondrial")),
      label = sub("^(mito-)?(pre)?tRNA-", "\\2", .data$group)
    ) |>
    dplyr::select(-"charged", -"total") |>
    dplyr::relocate("label", .after = "amino_acid")
  attr(result, "measure") <- measure
  result <- record_source(
    result,
    list(. = new_entry(find_entry(charging_data)$type %||% read_counts_type)),
    filters = paste(
      "Kept: groups with at least",
      min_count,
      "reads in a sample"
    ),
    from = charging_data
  )
  set_left_out(result, left_out)
}

#' Plot nuclear and mitochondrial tRNAs side by side.
#'
#' Each row is a group of tRNAs, with nuclear tRNAs in the left panel and
#' mitochondrial tRNAs in the right. Small points are samples and large points
#' are means. A row with points in one panel only means that the other genome
#' has no such tRNA, or too few reads.
#'
#' @param data Output of [summarize_by_genome()].
#' @param condition_col Column with the condition to color by, or `NULL`.
#'   Default `"condition"`.
#' @param colors Colors for the conditions. The default is the Okabe-Ito
#'   palette.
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
#' @inheritSection summarize_by_genome What abundance means here
#'
#' @export
#'
#' @examples
#' charging <- tibble::tibble(
#'   sample_id = rep(c("ctl_1", "trt_1"), each = 3),
#'   condition = rep(c("control", "treated"), each = 3),
#'   ref = rep(c("tRNA-Ala-AGC-1-1", "tRNA-Gly-GCC-1-1", "mito-tRNA-Ala-TGC"), 2),
#'   genome = rep(c("nuclear", "nuclear", "mitochondrial"), 2),
#'   counts_charged = c(80, 60, 70, 78, 62, 30),
#'   counts_uncharged = c(20, 40, 30, 22, 38, 70)
#' )
#' plot_by_genome(summarize_by_genome(charging))
plot_by_genome <- function(
  data,
  condition_col = "condition",
  colors = NULL,
  show_left_out = TRUE,
  source_note = NULL
) {
  if (!all(c("genome", "label", "value") %in% names(data))) {
    cli_abort("{.arg data} must come from {.fn summarize_by_genome}.")
  }
  if (!is.null(condition_col) && !condition_col %in% names(data)) {
    cli_abort("Column {.val {condition_col}} not found in {.arg data}.")
  }
  source <- source_line(
    c(
      describe_source(data, label = "value"),
      if (is.null(condition_col)) {
        describe_samples(data)
      } else {
        describe_values(data, condition_col, condition_col)
      }
    ),
    details = "Small dots: samples. Large dots: their mean",
    data = data,
    source_note = source_note
  )
  caption <- plot_note(
    source,
    get_left_out(data),
    show_left_out = show_left_out
  )
  measure <- attr(data, "measure") %||% "charging"
  if (is.null(condition_col)) {
    data$.condition <- "all"
  } else {
    data$.condition <- factor(data[[condition_col]])
  }
  data$label <- factor(data$label, levels = rev(sort(unique(data$label))))
  means <- dplyr::summarise(
    data,
    value = mean(.data$value),
    .by = c("genome", "label", ".condition")
  )
  colors <- colors %||%
    c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
  dodge <- ggplot2::position_dodge(width = 0.6)

  p <- ggplot(
    data,
    aes(x = .data$value, y = .data$label, color = .data$.condition)
  ) +
    ggplot2::geom_point(size = 0.8, alpha = 0.5, position = dodge) +
    ggplot2::geom_point(data = means, size = 2.2, position = dodge) +
    ggplot2::facet_grid(
      cols = vars(.data$genome),
      labeller = ggplot2::as_labeller(c(
        nuclear = "Nuclear",
        mitochondrial = "Mitochondrial"
      ))
    ) +
    ggplot2::scale_color_manual(
      values = unname(colors),
      name = NULL,
      guide = if (is.null(condition_col)) "none" else "legend"
    ) +
    cowplot::theme_cowplot() +
    cowplot::background_grid(major = "y", minor = "none") +
    theme(
      axis.text.y = element_text(size = rel(0.7)),
      legend.position = "bottom"
    ) +
    theme_plot_note()
  if (measure == "abundance") {
    p +
      ggplot2::scale_x_log10() +
      labs(
        x = "Share of mature tRNA reads (%, log scale)",
        y = NULL,
        caption = caption
      )
  } else {
    p +
      ggplot2::scale_x_continuous(limits = c(0, 1)) +
      labs(x = "Share of reads charged", y = NULL, caption = caption)
  }
}
