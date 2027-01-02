# Rename tRNAs after alignment --------------------------------------------------

#' Rename tRNAs without aligning again.
#'
#' tRNA names come from the reference that reads were aligned to.
#' `rename_trnas()` gives tRNAs new names in a clover object, or in a single
#' table, so that they match another table or read the way you want in a plot.
#'
#' The new names go in the `name` column. `ref` and the row names of the count
#' matrix keep the names from the alignment, so every result can be traced back
#' to it, and code that looks up rows by those names keeps working. Plots,
#' groups and [prep_mod_heatmap()] use `name` when a table has it.
#'
#' @section What renaming can't do:
#' It can't add a tRNA that the reference lacked, or separate identical tRNAs
#' that were merged before alignment. Those need a new alignment.
#'
#' @section Tables made outside the object:
#' Some steps return tables with only the aligned names, such as
#' [tidy_deseq_results()], or your own `dplyr::summarise()` by `ref`. To put
#' the new names back, call `rename_trnas()` on the result, or
#' [add_reference_info()] with the object's table,
#' `S4Vectors::metadata(se)$reference_table`.
#'
#' @param x A clover object from [create_clover()] or
#'   [create_clover_from_tables()], or a data frame with a `ref` column, such as
#'   a reference table or the output of [read_bcerror()].
#' @param names Old and new names: a data frame with the columns `old` and
#'   `new`, or a character vector of new names, named by the old ones. An old
#'   name can be the aligned name or the current `name`. tRNAs that are not
#'   listed keep their names.
#' @param pattern,replacement Instead of `names`, a regular expression to find
#'   in each name and the text to put in its place, as in [sub()]. The pattern
#'   is looked for in the current `name`, and then in the aligned name if the
#'   current one doesn't have it.
#'
#' @return `x` with the new names. In a clover object, they are in the row data,
#'   the reference table and every table in the metadata.
#'
#'   The function stops if two different tRNAs would get the same name. Older
#'   references list each tRNA twice, as `X` and `X-uncharged`. Those two
#'   entries are one tRNA and share its name.
#'
#' @seealso [create_reference_table()], whose `name` column you can also edit
#'   before loading data.
#'
#' @export
#'
#' @examples
#' se <- create_clover(clover_example("ecoli/config.yaml"))
#'
#' # One tRNA
#' renamed <- rename_trnas(se, c("host-tRNA-Glu-TTC-1-1" = "Glu2"))
#'
#' # Every name that starts with "phage-"
#' renamed <- rename_trnas(se, pattern = "^phage-", replacement = "phageT4-")
#' info <- SummarizedExperiment::rowData(renamed)
#' tail(info[c("ref", "name")], 3)
rename_trnas <- function(x, names = NULL, pattern = NULL, replacement = NULL) {
  if (is.null(names) == is.null(pattern)) {
    cli_abort("Supply either {.arg names} or {.arg pattern}.")
  }
  if (is.null(pattern) != is.null(replacement)) {
    cli_abort("Supply {.arg pattern} and {.arg replacement} together.")
  }
  if (!is.null(names)) {
    names <- check_new_names(names)
  }
  is_object <- inherits(x, "SummarizedExperiment")
  if (!is_object && !(is.data.frame(x) && "ref" %in% names(x))) {
    cli_abort(
      "{.arg x} must be a clover object or a data frame with a {.field ref}
       column."
    )
  }

  tables <- if (is_object) object_tables(x) else list(x)
  current <- current_names(tables)
  current$new <- if (is.null(pattern)) {
    look_up_names(current, names)
  } else {
    replace_in_names(current, pattern, replacement)
  }
  renamed <- tibble::tibble(ref = current$ref, name = current$new)
  check_shared_names(renamed)

  if (!is_object) {
    return(set_names_column(x, renamed))
  }
  row_data <- SummarizedExperiment::rowData(x)
  row_data$name <- renamed$name[match(rownames(x), renamed$ref)]
  SummarizedExperiment::rowData(x) <- row_data
  meta <- S4Vectors::metadata(x)
  for (type in names(which(vapply(meta, has_refs, logical(1))))) {
    meta[[type]] <- set_names_column(meta[[type]], renamed)
  }
  S4Vectors::metadata(x) <- meta
  x
}

has_refs <- function(x) {
  is.data.frame(x) && "ref" %in% names(x)
}

# Every table in a clover object that names tRNAs, row data first
object_tables <- function(se) {
  row_data <- as.data.frame(SummarizedExperiment::rowData(se))
  row_data$ref <- rownames(se)
  c(list(row_data), unname(Filter(has_refs, S4Vectors::metadata(se))))
}

set_names_column <- function(data, renamed) {
  # Not dplyr, which would drop the record of where the data came from
  data[["name"]] <- renamed$name[match(as.character(data$ref), renamed$ref)]
  data
}

# One row per aligned name, with the name it has now
current_names <- function(tables) {
  named <- purrr::map(tables, function(table) {
    tibble::tibble(
      ref = as.character(table$ref),
      name = as.character(table[["name"]] %||% NA)
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::distinct()
  named <- named[order(is.na(named$name)), ]
  named <- named[!duplicated(named$ref), ]
  parsed <- parse_reference_names(named$ref)$name
  named$name <- dplyr::coalesce(named$name, parsed)
  named
}

check_new_names <- function(names, call = rlang::caller_env()) {
  if (is.character(names) && !is.null(names(names))) {
    names <- tibble::tibble(old = names(names), new = unname(names))
  }
  if (!is.data.frame(names) || !all(c("old", "new") %in% names(names))) {
    cli_abort(
      "{.arg names} must be a data frame with the columns {.field old} and
       {.field new}, or a character vector named by the old names.",
      call = call
    )
  }
  names <- tibble::tibble(
    old = as.character(names$old),
    new = as.character(names$new)
  )
  if (anyNA(names) || any(names == "")) {
    cli_abort("{.arg names} has blank names.", call = call)
  }
  repeated <- unique(names$old[duplicated(names$old)])
  if (length(repeated) > 0) {
    cli_abort(
      "{.arg names} must list each old name once. Repeated: {.val {repeated}}.",
      call = call
    )
  }
  names
}

look_up_names <- function(current, names, call = rlang::caller_env()) {
  # An `-uncharged` entry is the same tRNA as the entry without it
  keys <- list(current$ref, drop_uncharged(current$ref), current$name)
  rows <- purrr::map(keys, \(key) match(key, names$old))
  unused <- setdiff(names$old, unlist(keys))
  if (length(unused) == nrow(names)) {
    cli_abort(
      c(
        "No old name in {.arg names} matches a tRNA.",
        i = "{.arg names} has names like {.val {names$old[1]}}.",
        i = "The data has names like {.val {current$ref[1]}}."
      ),
      call = call
    )
  }
  if (length(unused) > 0) {
    cli_warn(
      "{length(unused)} old name{?s} in {.arg names} match{?es/} no tRNA:
       {.val {unused}}.",
      call = call
    )
  }
  dplyr::coalesce(names$new[dplyr::coalesce(!!!rows)], current$name)
}

replace_in_names <- function(
  current,
  pattern,
  replacement,
  call = rlang::caller_env()
) {
  in_name <- grepl(pattern, current$name) & !is.na(current$name)
  in_ref <- !in_name & grepl(pattern, drop_uncharged(current$ref))
  if (!any(in_name | in_ref)) {
    cli_abort(
      c(
        "No tRNA name has the pattern {.val {pattern}}.",
        i = "The data has names like {.val {current$ref[1]}}."
      ),
      call = call
    )
  }
  found <- ifelse(in_ref, drop_uncharged(current$ref), current$name)
  ifelse(in_name | in_ref, sub(pattern, replacement, found), current$name)
}

drop_uncharged <- function(ref) {
  sub("-uncharged$", "", ref)
}

# Stop when a table gives different tRNAs one name, because their reads and
# positions would be mixed
check_shared_names <- function(table, call = rlang::caller_env()) {
  trnas <- dplyr::distinct(tibble::tibble(
    ref = drop_uncharged(as.character(table$ref)),
    name = dplyr::coalesce(as.character(table$name), .data$ref)
  ))
  shared <- unique(trnas$name[duplicated(trnas$name)])
  if (length(shared) > 0) {
    cli_abort(
      c(
        "Different tRNAs must have different names.",
        x = "{length(shared)} name{?s} {?is/are} shared. {.val {shared[1]}} is
             the name of {.val {trnas$ref[trnas$name == shared[1]]}}."
      ),
      call = call
    )
  }
}

# The name to show or match for each row: `name` when the table has one, and
# otherwise the aligned name. "host-" stays when it is the only difference, so
# labels in data named that way change only when someone renames a tRNA. An
# `-uncharged` entry shares its tRNA's name, so it keeps that ending. Names that
# different tRNAs share are not used, so that no plot can mix those tRNAs.
shown_names <- function(data, col = "ref") {
  if (col != "ref" || !all(c("ref", "name") %in% names(data))) {
    return(data[[col]])
  }
  ref <- as.character(data$ref)
  name <- as.character(data$name)
  pairs <- dplyr::distinct(tibble::tibble(ref, name))
  if (anyDuplicated(pairs$ref)) {
    # Not the name of a tRNA, such as a sample's name
    return(data$ref)
  }
  trnas <- dplyr::distinct(tibble::tibble(ref = drop_uncharged(ref), name))
  shared <- trnas$name[duplicated(trnas$name)]
  new <- !is.na(name) &
    name != sub("^host-", "", drop_uncharged(ref)) &
    !name %in% shared
  if (!any(new)) {
    return(data$ref)
  }
  ending <- ifelse(grepl("-uncharged$", ref), "-uncharged", "")
  ifelse(new, paste0(name, ending), ref)
}

# Add `name` to a summary of `data` that has one row per tRNA or position
keep_names <- function(result, data) {
  if (!"name" %in% names(data)) {
    return(result)
  }
  pairs <- dplyr::distinct(tibble::tibble(
    ref = as.character(data$ref),
    name = as.character(data$name)
  ))
  if (anyDuplicated(pairs$ref)) {
    return(result)
  }
  result$name <- pairs$name[match(as.character(result$ref), pairs$ref)]
  result
}
