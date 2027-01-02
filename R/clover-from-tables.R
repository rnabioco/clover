#' Create a clover object from your own tables.
#'
#' Make the same kind of object as [create_clover()] from tables of data, so
#' that you can use tRNA counts from any method or lab. You need two tables:
#' read counts and samples. For output of the aa-tRNA-seq pipeline, use
#' [create_clover()], which finds and reads the files for you.
#'
#' @section Columns to supply:
#' Every table can have more columns than these. In all of them, `ref` is the
#' tRNA name and `sample_id` is the sample name.
#'
#' | Table | Needed? | One row per | Columns |
#' |---|---|---|---|
#' | `counts` | Yes | tRNA and sample | `ref`, `sample_id`, `count` (number of reads) |
#' | `sample_info` | Yes | sample | `sample_id`, and any columns that describe the sample, such as `condition` |
#' | `charging` | No | tRNA and sample | `ref`, `sample_id`, `counts_charged`, `counts_uncharged` (reads with and without an amino acid) |
#' | `bcerror` | No | tRNA, sample and position | `ref`, `sample_id`, `pos`, `error_rate` (fraction of reads with a base-calling error) |
#' | `odds_ratios` | No | tRNA, sample and pair of positions | `ref`, `sample_id`, `pos1`, `pos2`, `odds_ratio`, `log_odds_ratio`, `p_value`, `total_obs` (reads covering both positions) |
#'
#' Count positions from 1 at the first base of the tRNA, leaving out adapters.
#' [filter_linkages()] also needs a `p_adjusted` column in `odds_ratios`.
#'
#' @section If your counts are laid out differently:
#' - **Each sample has its own column:** reshape the table with
#'   [tidyr::pivot_longer()], as in the second example.
#' - **Each sample has its own file:** read the files into a list named by
#'   sample, then join them with `dplyr::bind_rows(tables, .id = "sample_id")`.
#' - **The table also has other RNAs, such as mRNA:** remove those rows first.
#'   The function treats every row as a tRNA.
#'
#' @section Checks:
#' The function stops and names the problem if a column is missing, if
#' `counts` and `sample_info` have different samples, if a tRNA has two counts
#' for one sample, or if a count is missing or negative. It warns if an
#' optional table lacks some of the samples, or has tRNAs that are not in
#' `counts`.
#'
#' A tRNA with no row for a sample gets a count of 0 in that sample. Counts
#' are rounded to whole numbers, because [run_deseq()] needs them, with a
#' message if any count changes. Supply read counts, not normalized values
#' such as counts per million.
#'
#' @param counts A data frame of read counts, with one row per tRNA and sample.
#' @param sample_info A data frame of samples, with one row per sample. The
#'   object keeps the samples in this order.
#' @param charging,bcerror,odds_ratios Optional data frames. Any that you leave
#'   out are absent from the object.
#' @param min_count Minimum total count across all samples for a tRNA to be
#'   kept in the count matrix. Default `10`. A message names the tRNAs left
#'   out.
#'
#' @param reference_table Optional table that says what each tRNA is, such as its
#'   organism, genome and a name to use in plots: a data frame with a `ref`
#'   column, or a path to one. [create_reference_table()] makes one from the
#'   sequences that reads were aligned to. You can also write your own with any
#'   of its columns.
#'
#' @return A [SummarizedExperiment::SummarizedExperiment] with:
#'   - **assay "counts"**: count matrix, one row per tRNA and one column per
#'     sample
#'   - **colData**: `sample_info`
#'   - **rowData**: the tRNA names, in `ref`, and the columns of
#'     `reference_table` if you supplied one
#'   - **metadata**: list with `$charging`, `$bcerror`, `$odds_ratios` and
#'     `$reference_table`, for the tables you supplied. The first three also get
#'     the columns that [add_reference_info()] adds
#'
#' @seealso [create_clover()] for output of the aa-tRNA-seq pipeline.
#'
#' @export
#'
#' @examples
#' counts <- data.frame(
#'   ref = rep(c("tRNA-Ala-GGC-1-1", "tRNA-Glu-TTC-1-1"), each = 4),
#'   sample_id = rep(c("ctl-1", "ctl-2", "inf-1", "inf-2"), times = 2),
#'   count = c(120, 135, 60, 72, 300, 280, 310, 295)
#' )
#' samples <- data.frame(
#'   sample_id = c("ctl-1", "ctl-2", "inf-1", "inf-2"),
#'   condition = c("ctl", "ctl", "inf", "inf")
#' )
#'
#' se <- create_clover_from_tables(counts, sample_info = samples)
#' SummarizedExperiment::assay(se, "counts")
#' SummarizedExperiment::colData(se)
#'
#' # A table with one column per sample
#' wide <- data.frame(
#'   tRNA = c("tRNA-Ala-GGC-1-1", "tRNA-Glu-TTC-1-1"),
#'   "ctl-1" = c(120, 300),
#'   "ctl-2" = c(135, 280),
#'   "inf-1" = c(60, 310),
#'   "inf-2" = c(72, 295),
#'   check.names = FALSE
#' )
#' counts <- wide |>
#'   dplyr::rename(ref = tRNA) |>
#'   tidyr::pivot_longer(
#'     cols = dplyr::all_of(samples$sample_id),
#'     names_to = "sample_id",
#'     values_to = "count"
#'   )
#' create_clover_from_tables(counts, sample_info = samples)
create_clover_from_tables <- function(
  counts,
  sample_info,
  charging = NULL,
  bcerror = NULL,
  odds_ratios = NULL,
  min_count = 10,
  reference_table = NULL
) {
  counts <- check_table(counts, c("ref", "sample_id", "count"), "counts")
  sample_info <- check_table(sample_info, "sample_id", "sample_info")

  check_counts(counts)
  check_samples(counts, sample_info)

  tables <- purrr::compact(list(
    charging = charging,
    bcerror = bcerror,
    odds_ratios = odds_ratios
  ))
  for (type in names(tables)) {
    data <- check_table(tables[[type]], optional_table_columns[[type]], type)
    check_optional_table(data, counts, type)
    tables[[type]] <- data
  }

  if (!is.null(reference_table)) {
    reference_table <- check_reference_table(reference_table)
    check_shared_names(reference_table)
    warn_missing_refs(counts$ref, reference_table)
    tables <- purrr::map(tables, \(data) {
      source <- get_source(data)
      data <- join_reference_info(data, reference_table)
      attr(data, "clover_source") <- source
      data
    })
    tables$reference_table <- reference_table
  }

  count_mat <- counts_to_matrix(counts, sample_info$sample_id, min_count)

  # build_coldata() reads "_charged" at the end of a name as a charging column,
  # but here it can be part of a sample's own name
  coldata <- sample_info |>
    dplyr::relocate("sample_id") |>
    as.data.frame()
  rownames(coldata) <- colnames(count_mat)

  row_data <- tibble::tibble(ref = rownames(count_mat))
  if (!is.null(reference_table)) {
    row_data <- reference_table[match(row_data$ref, reference_table$ref), ]
    row_data$ref <- rownames(count_mat)
  }

  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = count_mat),
    rowData = S4Vectors::DataFrame(
      row_data,
      row.names = rownames(count_mat)
    ),
    colData = coldata,
    metadata = tables
  )
}

# Internal helpers -----------------------------------------------------------

optional_table_columns <- list(
  charging = c("ref", "sample_id", "counts_charged", "counts_uncharged"),
  bcerror = c("ref", "sample_id", "pos", "error_rate"),
  odds_ratios = c(
    "ref",
    "sample_id",
    "pos1",
    "pos2",
    "odds_ratio",
    "log_odds_ratio",
    "p_value",
    "total_obs"
  )
)

# Check a table's columns, and return it with its names as text
check_table <- function(data, columns, arg, call = rlang::caller_env()) {
  if (!is.data.frame(data)) {
    cli_abort(
      "{.arg {arg}} must be a data frame, not {.obj_type_friendly {data}}.",
      call = call
    )
  }

  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    cli_abort(
      c(
        "{.arg {arg}} is missing {cli::qty(missing)}column{?s} {.field {missing}}.",
        "i" = "It has {.field {names(data)}}.",
        "i" = if (all(c("sample_id", "count") %in% missing)) {
          "If each sample has its own column, reshape the table with
           {.fn tidyr::pivot_longer}. {.code ?create_clover_from_tables} has an
           example."
        }
      ),
      call = call
    )
  }

  ids <- intersect(c("ref", "sample_id"), columns)
  for (id in ids) {
    if (anyNA(data[[id]])) {
      cli_abort(
        "Column {.field {id}} of {.arg {arg}} has missing values.",
        call = call
      )
    }
  }

  tibble::as_tibble(data) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(ids), as.character))
}

check_counts <- function(counts, call = rlang::caller_env()) {
  if (nrow(counts) == 0) {
    cli_abort("{.arg counts} has no rows.", call = call)
  }
  if (!is.numeric(counts$count)) {
    cli_abort(
      "Column {.field count} of {.arg counts} must be numeric, not
       {.obj_type_friendly {counts$count}}.",
      call = call
    )
  }

  bad <- counts[!is.finite(counts$count) | counts$count < 0, ]
  if (nrow(bad) > 0) {
    cli_abort(
      c(
        "Every {.field count} in {.arg counts} must be 0 or more.",
        "x" = "{nrow(bad)} {?is/are} missing, negative or infinite. The first is
               {.val {bad$ref[1]}} in sample {.val {bad$sample_id[1]}}."
      ),
      call = call
    )
  }

  repeated <- counts[duplicated(counts[c("ref", "sample_id")]), ]
  if (nrow(repeated) > 0) {
    cli_abort(
      c(
        "{.arg counts} must have one row per tRNA and sample.",
        "x" = "{nrow(repeated)} row{?s} repeat{?s/} a tRNA and sample. The first
               is {.val {repeated$ref[1]}} in sample
               {.val {repeated$sample_id[1]}}."
      ),
      call = call
    )
  }
}

check_samples <- function(counts, sample_info, call = rlang::caller_env()) {
  repeated <- unique(sample_info$sample_id[duplicated(sample_info$sample_id)])
  if (length(repeated) > 0) {
    cli_abort(
      c(
        "{.arg sample_info} must have one row per sample.",
        "x" = "Repeated: {.val {repeated}}."
      ),
      call = call
    )
  }

  no_info <- setdiff(counts$sample_id, sample_info$sample_id)
  no_counts <- setdiff(sample_info$sample_id, counts$sample_id)
  if (length(no_info) > 0 || length(no_counts) > 0) {
    cli_abort(
      c(
        "{.arg counts} and {.arg sample_info} must have the same samples.",
        "x" = if (length(no_info) > 0) {
          "Only in {.arg counts}: {.val {no_info}}."
        },
        "x" = if (length(no_counts) > 0) {
          "Only in {.arg sample_info}: {.val {no_counts}}."
        }
      ),
      call = call
    )
  }
}

# Samples that are not in the counts are an error, because they have no row in
# the sample table. Other gaps can be real, such as a tRNA with no odds ratios.
check_optional_table <- function(
  data,
  counts,
  arg,
  call = rlang::caller_env()
) {
  unknown <- setdiff(data$sample_id, counts$sample_id)
  if (length(unknown) > 0) {
    cli_abort(
      c(
        "{.arg {arg}} has samples that are not in {.arg counts}.",
        "x" = "Not in {.arg counts}: {.val {unknown}}."
      ),
      call = call
    )
  }

  absent <- setdiff(counts$sample_id, data$sample_id)
  if (length(absent) > 0) {
    cli_warn(
      "{.arg {arg}} has no rows for {length(absent)} sample{?s}:
       {.val {absent}}.",
      call = call
    )
  }

  refs <- setdiff(data$ref, counts$ref)
  if (length(refs) > 0) {
    cli_warn(
      "{.arg {arg}} has {length(refs)} tRNA{?s} not in {.arg counts}:
       {.val {refs}}.",
      call = call
    )
  }
}

counts_to_matrix <- function(
  counts,
  samples,
  min_count,
  call = rlang::caller_env()
) {
  whole <- round(counts$count)
  changed <- sum(abs(whole - counts$count) > 1e-8)
  if (changed > 0) {
    cli_inform(c(
      "i" = "Rounded {changed} count{?s} to whole numbers. {.arg counts} should
             hold read counts, not normalized values."
    ))
  }

  refs <- unique(counts$ref)
  mat <- matrix(
    0L,
    nrow = length(refs),
    ncol = length(samples),
    dimnames = list(refs, samples)
  )
  mat[cbind(counts$ref, counts$sample_id)] <- as.integer(whole)

  keep <- rowSums(mat) >= min_count
  if (!any(keep)) {
    cli_abort(
      "No tRNA has {min_count} or more reads in total. Check {.arg counts}, or
       lower {.arg min_count}.",
      call = call
    )
  }
  if (!all(keep)) {
    dropped <- refs[!keep]
    cli_inform(c(
      "i" = "Left out {length(dropped)} tRNA{?s} with fewer than {min_count}
             reads in total: {.val {dropped}}."
    ))
  }
  mat[keep, , drop = FALSE]
}
