# Column checks for input files -------------------------------------------------

# Column names of a TSV file
read_header <- function(path) {
  line <- readr::read_lines(path, n_max = 1, progress = FALSE)
  if (length(line) == 0) {
    return(character())
  }
  gsub("^\"|\"$", "", strsplit(line, "\t", fixed = TRUE)[[1]])
}

# Read a TSV file and stop if it lacks a column or has text where numbers belong
#
# `types` gives the readr type of each column clover knows, such as
# c(tRNA = "c", counts_charged = "d"). Other columns are read as usual.
# `required` names the columns that must be there.
read_checked_tsv <- function(
  path,
  types,
  file_type,
  required = names(types),
  call = rlang::caller_env()
) {
  header <- read_header(path)
  missing_cols <- setdiff(required, header)
  if (length(missing_cols) > 0) {
    cli_abort(
      c(
        "{.file {path}} doesn't have the columns of {file_type}.",
        "x" = "Missing column{?s}: {.field {missing_cols}}.",
        "i" = "Columns clover needs: {.field {required}}.",
        "i" = if (length(header) == 0) {
          "The file is empty."
        } else {
          "Columns in the file: {.field {header}}."
        }
      ),
      call = call
    )
  }

  types <- types[names(types) %in% header]
  # A cell of the wrong type raises a readr warning that names no column, so
  # hold it back until the columns clover needs have been checked
  parse_warning <- NULL
  data <- withCallingHandlers(
    readr::read_tsv(
      path,
      col_types = do.call(readr::cols, as.list(types)),
      show_col_types = FALSE
    ),
    vroom_parse_issue = function(cnd) {
      parse_warning <<- cnd
      rlang::cnd_muffle(cnd)
    }
  )

  issues <- readr::problems(data)
  # Rows with too few or too many cells are reported by the readr warning
  issues <- issues[!grepl("columns$", issues$expected), ]
  issues$column <- names(data)[issues$col]
  issues <- issues[issues$column %in% required, ]
  if (nrow(issues) > 0) {
    bad_cols <- unique(issues$column)
    expected <- if (issues$expected[1] == "a double") {
      "a number"
    } else {
      issues$expected[1]
    }
    cli_abort(
      c(
        "{.file {path}} has values that clover can't read.",
        "x" = "Column{?s} with the wrong kind of value: {.field {bad_cols}}.",
        "i" = "The first is {.val {issues$actual[1]}} in
               {.field {issues$column[1]}}, where clover expects
               {expected}."
      ),
      call = call
    )
  }
  if (!is.null(parse_warning)) {
    rlang::cnd_signal(parse_warning)
  }

  data
}

mod_calls_types <- c(
  read_id = "c",
  chrom = "c",
  ref_position = "d",
  within_alignment = "l",
  call_code = "c"
)

read_mod_calls <- function(path, call = rlang::caller_env()) {
  read_checked_tsv(
    path,
    mod_calls_types,
    file_type = "a mod_calls file from modkit extract calls",
    call = call
  )
}
