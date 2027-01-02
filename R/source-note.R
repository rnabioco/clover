# Say what data a plot shows ---------------------------------------------------
#
# Functions that read or compare data record where a table came from in its
# `clover_source` attribute, and plots write it under the plot. The attribute is
# a list:
# - `columns`: one entry per value column, or one named "." for the whole table.
#   An entry has `type` ("base-calling error"), `quantity` (the axis or legend
#   title) and `compared` ("wt - tb", or the one condition or sample it is from)
# - `filters`: the cutoffs applied so far
# - `pipeline`: the versions in the pipeline's manifest.json
# - `rows`: the size of the table. dplyr::bind_rows() keeps the attribute of the
#   first table, so a table that has grown may hold more than one comparison.
#
# dplyr::summarise() and tidyr::pivot_wider() drop the attribute.

# Columns that clover or the pipeline writes, for tables that lost the attribute
known_columns <- tibble::tribble(
  ~column       , ~type                , ~quantity                ,
  "mean_error"  , "base-calling error" , "base-calling error"     ,
  "error_rate"  , "base-calling error" , "base-calling error"     ,
  "mean_mis"    , "base-calling error" , "mismatch frequency"     ,
  "mean_ins"    , "base-calling error" , "insertion frequency"    ,
  "mean_del"    , "base-calling error" , "deletion frequency"     ,
  "mod_freq"    , "modification calls" , "modification frequency" ,
  "percent_mod" , "modification calls" , "percent modified"
)

read_counts_type <- "charged and uncharged reads"
identity_type <- "identity elements (Gieg\u00e9 and Eriani, 2023)"

new_entry <- function(type = NULL, quantity = type, compared = NULL) {
  list(type = type, quantity = quantity, compared = compared)
}

get_source <- function(data) {
  attr(data, "clover_source", exact = TRUE)
}

# Record `columns`, a named list of entries, on `data`. What `from`, the table
# that `data` was made from, says about filters and the pipeline is kept.
record_source <- function(data, columns, filters = NULL, from = data) {
  source <- get_source(from)
  attr(data, "clover_source") <- list(
    columns = utils::modifyList(
      as.list(get_source(data)$columns),
      columns,
      keep.null = TRUE
    ),
    filters = unique(c(source$filters, filters)),
    pipeline = source$pipeline,
    rows = NROW(data)
  )
  data
}

# The entry for one column of a table: what was recorded, or else what its name
# says
find_entry <- function(data, col = ".") {
  source <- get_source(data)
  entry <- source$columns[[col]] %||% source$columns[["."]]
  if (is.null(entry)) {
    row <- match(col, known_columns$column)
    if (is.na(row)) {
      return(new_entry())
    }
    return(new_entry(known_columns$type[row], known_columns$quantity[row]))
  }
  if (NROW(data) > source$rows) {
    entry["compared"] <- list(NULL)
  }
  entry
}

# The one condition or sample that a table is about, if there is only one
single_value <- function(data, cols = c("sample_id", "condition")) {
  for (col in intersect(cols, names(data))) {
    values <- unique(as.character(data[[col]]))
    if (length(values) == 1 && !is.na(values)) {
      return(values)
    }
  }
  NULL
}

# "ctl and inf", or "12 samples" when there are too many to name
describe_values <- function(data, cols, word) {
  col <- intersect(cols, names(data))[1]
  if (is.na(col)) {
    return(NULL)
  }
  values <- unique(as.character(stats::na.omit(data[[col]])))
  if (length(values) == 0) {
    NULL
  } else if (length(values) <= 3) {
    sub("(.*), ", "\\1 and ", paste(values, collapse = ", "))
  } else {
    paste0(length(values), " ", word, "s")
  }
}

describe_trnas <- function(data) {
  if ("ref" %in% names(data)) {
    data$ref <- shown_names(data)
  }
  describe_values(data, c("ref", "isodecoder", "group"), "tRNA")
}

describe_samples <- function(data) {
  single_value(data, "sample_id") %||%
    describe_values(data, "condition", "condition") %||%
    describe_values(data, "sample_id", "sample")
}

# What a plot of `col` shows, then the conditions. A plot that needs two
# conditions says so when they are not known.
describe_source <- function(data, col = ".", label = col, compares = FALSE) {
  entry <- find_entry(data, col)
  if (is.null(entry$type)) {
    return(c(paste(label, "(source not recorded)"), entry$compared))
  }
  c(
    entry$type,
    entry$compared %||% if (compares) "conditions not recorded"
  )
}

capitalize <- function(x) {
  sub("^(.)", "\\U\\1", x, perl = TRUE)
}

# A title for an axis or legend
name_quantity <- function(data, col, default = col) {
  quantity <- find_entry(data, col)$quantity
  if (is.null(quantity)) default else capitalize(quantity)
}

name_mods <- function(mods) {
  find_entry(mods, "mod1")$type %||% "modifications (source not recorded)"
}

mods_entry <- function() {
  list(mod1 = new_entry("known modifications (MODOMICS)"))
}

clover_version <- function() {
  description <- utils::packageDescription("clover")
  sha <- description$RemoteSha
  paste0(
    "clover ",
    description$Version,
    if (!is.null(sha)) paste0(" (", substr(sha, 1, 7), ")")
  )
}

# Take only the versions from the pipeline's manifest.json, which also holds a
# user name and file paths
read_manifest_versions <- function(output_dir) {
  path <- file.path(output_dir, "manifest.json")
  if (!file.exists(path)) {
    return(NULL)
  }
  # JSON is also valid YAML
  tryCatch(
    {
      manifest <- yaml::read_yaml(path)
      model <- manifest$config$base_calling_model %||%
        manifest$config$dorado_model
      commit <- manifest$pipeline$git_commit
      c(
        `aa-tRNA-seq-pipeline` = manifest$pipeline$git_tag %||%
          if (!is.null(commit)) substr(commit, 1, 7),
        dorado = manifest$tools$dorado,
        model = if (!is.null(model)) basename(model)
      )
    },
    error = function(e) {
      cli_inform(c(
        i = "Could not read the pipeline versions in {.file {path}}."
      ))
      NULL
    }
  )
}

check_source_note <- function(source_note, call = parent.frame()) {
  source_note <- source_note %||% getOption("clover.source_note", "short")
  rlang::arg_match0(
    source_note,
    c("short", "full", "none"),
    arg_nm = "source_note",
    error_call = call
  )
}

# The source line. `shown` is what the plot shows, `details` the sentences that
# only the full note has, and `data` the table with the filters and versions.
source_line <- function(
  shown,
  details = NULL,
  data = NULL,
  source_note = NULL,
  width = 80,
  call = parent.frame()
) {
  source_note <- check_source_note(source_note, call = call)
  if (source_note == "none") {
    return(NULL)
  }
  line <- paste("Data:", paste(unique(shown), collapse = ", "))
  if (source_note == "full") {
    source <- get_source(data)
    versions <- source$pipeline
    line <- paste(
      c(
        line,
        details,
        source$filters,
        if (length(versions) > 0) {
          paste(names(versions), versions, collapse = ", ")
        },
        clover_version()
      ),
      collapse = ". "
    )
  }
  paste(strwrap(line, width = width), collapse = "\n")
}

# All the text under a plot: the user's caption, the source line, and what was
# left out
plot_note <- function(
  source,
  left_out = new_left_out(),
  caption = NULL,
  marked = FALSE,
  show_left_out = TRUE
) {
  text <- c(caption, source)
  if (show_left_out) {
    text <- left_out_caption(left_out, text, marked = marked)
  }
  if (length(text) > 0) paste(text, collapse = "\n")
}

# Report what a plot leaves out, then add the text under it
add_plot_note <- function(
  p,
  source,
  left_out,
  show_left_out = TRUE,
  caption = NULL
) {
  inform_left_out(left_out)
  note <- plot_note(source, left_out, caption, show_left_out = show_left_out)
  p + labs(caption = note) + theme_plot_note()
}

theme_plot_note <- function() {
  theme(
    plot.caption = element_text(hjust = 0, size = 10, margin = margin(t = 8)),
    plot.caption.position = "plot"
  )
}

#' Say where the data in a table came from
#'
#' Every clover plot has a line under it that says what data it shows, such as
#' "Data: base-calling error, wt - tb". The clover functions that read and
#' compare data record this in the table. Use `set_data_source()` for a table
#' made without them, or after a step that drops the record, such as
#' [dplyr::summarise()].
#'
#' @section The line under a plot:
#' The `source_note` argument of each plot sets how much the line says:
#' `"short"` names the data and the conditions, samples or tRNAs, `"full"` adds
#' cutoffs, what the marks mean and software versions, and `"none"` leaves the
#' line out. `options(clover.source_note = "full")` sets it for a whole session.
#'
#' If the source was not recorded, the line gives the column name and says
#' "source not recorded".
#'
#' @param data A table to plot.
#' @param type What was measured, such as `"base-calling error"` or
#'   `"modification calls"`.
#' @param compared The conditions, such as `"wt - tb"` for a difference, or the
#'   one condition or sample that the table is about.
#'
#' @return `data`, with its source recorded.
#'
#' @seealso [What clover reads and makes](https://rnabioco.github.io/clover/articles/data.html)
#'   lists the files that clover reads and what each plot shows.
#'
#' @export
#'
#' @examples
#' changes <- tibble::tibble(
#'   ref = "tRNA-Ala-GGC-1-1",
#'   diff = 0.1,
#'   se_diff = 0.02
#' )
#' changes <- set_data_source(changes, "acid northern blots", "wt - mutant")
#' plot_charging_diffs(changes)
set_data_source <- function(data, type, compared = NULL) {
  attr(data, "clover_source") <- NULL
  record_source(data, list(. = new_entry(type, compared = compared)))
}
