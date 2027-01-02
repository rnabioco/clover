# Report what a plot leaves out ----------------------------------------------
#
# Every step that removes data a plot cannot place calls these functions, so
# that the message and the line under the plot are worded in one place.
#
# `left_out` is a tibble with one row per thing left out: `kind` ("base",
# "tRNA", ...), `trna`, `item` (such as "T22"), `why`, and `row`, the name of
# the plot row it belongs to. It travels with the prepared data as an attribute.

new_left_out <- function(
  kind = character(),
  trna = character(),
  item = character(),
  why = character(),
  row = trna
) {
  tibble::tibble(kind = kind, trna = trna, item = item, why = why, row = row)
}

set_left_out <- function(data, left_out) {
  attr(data, "left_out") <- left_out
  data
}

get_left_out <- function(data) {
  left_out <- attr(data, "left_out")
  if (is.null(left_out)) new_left_out() else left_out
}

# "6 bases in 4 tRNAs" for things inside a tRNA, "2 tRNAs" for whole ones
count_left_out <- function(left_out) {
  kinds <- unique(left_out$kind)
  plural <- function(n, word) paste0(n, " ", word, if (n != 1) "s")
  counts <- vapply(
    kinds,
    function(kind) {
      rows <- left_out[left_out$kind == kind, ]
      if (kind == "tRNA") {
        return(plural(nrow(rows), "tRNA"))
      }
      trnas <- dplyr::n_distinct(rows$trna, na.rm = TRUE)
      if (trnas == 0) {
        return(plural(nrow(rows), kind))
      }
      paste(plural(nrow(rows), kind), "in", plural(trnas, "tRNA"))
    },
    character(1)
  )
  paste(counts, collapse = ", ")
}

# Name everything left out, and why, one bullet per reason. A missing tRNA is a
# warning, anything smaller a message.
inform_left_out <- function(left_out) {
  if (nrow(left_out) == 0) {
    return(invisible(left_out))
  }
  bullets <- vapply(
    split(left_out, factor(left_out$why, unique(left_out$why))),
    function(rows) {
      named <- if (rows$kind[1] == "tRNA") {
        rows$trna
      } else if (all(is.na(rows$trna))) {
        rows$item
      } else {
        items <- split(rows$item, factor(rows$trna, unique(rows$trna)))
        paste(names(items), vapply(items, paste, "", collapse = ", "))
      }
      shown <- utils::head(named, 10)
      more <- length(named) - length(shown)
      paste0(
        rows$why[1],
        ": ",
        paste(shown, collapse = "; "),
        if (more > 0) paste0("; and ", more, " more")
      )
    },
    character(1)
  )
  text <- c(paste("Not shown:", count_left_out(left_out)), unname(bullets))
  text <- gsub("}", "}}", gsub("{", "{{", text, fixed = TRUE), fixed = TRUE)
  signal <- if (any(left_out$kind == "tRNA")) cli_warn else cli_inform
  signal(stats::setNames(text, c("!", rep("*", length(bullets)))))
  invisible(left_out)
}

# The line under a plot, added to the user's own caption
left_out_caption <- function(left_out, caption = NULL, marked = FALSE) {
  if (nrow(left_out) == 0) {
    return(caption)
  }
  line <- paste0("Not shown: ", count_left_out(left_out))
  if (marked) {
    line <- paste0(line, ". * marks a tRNA with bases not shown")
  }
  paste(c(caption, line), collapse = "\n")
}

# Rows of `data` in which `col` has no value, as things left out
find_missing_values <- function(data, col, trna, why, kind = "value") {
  rows <- which(is.na(data[[col]]))
  new_left_out(
    kind = rep(kind, length(rows)),
    trna = as.character(trna[rows]),
    item = rep(col, length(rows)),
    why = rep(why, length(rows))
  )
}

# Bases with no Sprinzl number -------------------------------------------------

# Add `column` to a Sprinzl table: the base's number, or for a base without
# one, the number before it and a count, such as "20b+1" for the first extra
# base after 20b. A second base with the same number counts as having none. A
# tRNA with no numbers at all gets no columns.
add_base_columns <- function(sprinzl_coords) {
  sprinzl_coords |>
    dplyr::mutate(.row = dplyr::row_number()) |>
    dplyr::arrange(.data$pos) |>
    dplyr::mutate(
      numbered = !is.na(.data$sprinzl_label) &
        .data$sprinzl_label != "" &
        !duplicated(.data$sprinzl_label),
      .run = cumsum(.data$numbered),
      column = name_base_columns(
        .data$sprinzl_label,
        .data$numbered,
        .data$.run
      ),
      .by = "trna_id"
    ) |>
    dplyr::arrange(.data$.row) |>
    dplyr::select(-".row", -".run")
}

name_base_columns <- function(label, numbered, run) {
  if (!any(numbered)) {
    return(rep(NA_character_, length(label)))
  }
  before <- c("", label[numbered])[run + 1]
  since <- stats::ave(run, run, FUN = seq_along) - (run > 0)
  ifelse(numbered, label, paste0(before, "+", since))
}

is_extra_column <- function(x) {
  grepl("\\+\\d+$", x)
}

# "auto" shows every base when all tRNAs are for one amino acid
show_every_base <- function(bases, trnas) {
  if (bases != "auto") {
    return(bases == "all")
  }
  amino_acid <- stringr::str_match(trnas, "tRNA-([^-]+)")[, 2]
  amino_acid <- sub("^[if]Met$", "Met", sub("\\d+$", "", amino_acid))
  !anyNA(amino_acid) && dplyr::n_distinct(amino_acid) == 1
}

# Find each tRNA's name in a Sprinzl table, one row per tRNA. `key` is the name
# as sprinzl_match_name() spells it, or NA with the reason in `why`.
#
# A mitochondrial genome usually has one gene for each tRNA, so some references
# end its name in "-1-1" and others leave that out. Names that differ only in
# this match, unless there are signs of another copy.
match_trnas <- function(trnas, table_names) {
  trnas <- unique(trnas)
  name <- sprinzl_match_name(trnas)
  table <- unique(sprinzl_match_name(table_names))
  key <- ifelse(name %in% table, name, NA_character_)
  why <- ifelse(
    is.na(key),
    paste0(
      "Name not in the Sprinzl table, which has names like ",
      table_names[1]
    ),
    NA_character_
  )

  drop_copy <- function(x) {
    ifelse(startsWith(x, "mito-"), sub("(-[0-9]+)+$", "", x), NA_character_)
  }
  family <- drop_copy(name)
  table_family <- drop_copy(table)
  for (i in which(is.na(key) & !is.na(family))) {
    numbered <- name[i] != family[i]
    # Two different numbers are two different copies
    found <- if (numbered) {
      intersect(family[i], table)
    } else {
      table[table_family %in% family[i]]
    }
    if (length(found) == 0) {
      next
    }
    in_data <- unique(name[family %in% family[i]])
    first_copy <- paste0(family[i], c("", "-1", "-1-1"))
    if (
      length(found) == 1 &&
        length(in_data) == 1 &&
        all(c(name[i], found) %in% first_copy)
    ) {
      key[i] <- found
      why[i] <- NA_character_
    } else {
      why[i] <- if (numbered) {
        "More than one gene copy, and the Sprinzl table doesn't say which it has"
      } else {
        "Name doesn't say which gene copy in the Sprinzl table it is"
      }
    }
  }
  tibble::tibble(trna = trnas, key = key, why = why)
}

# The tRNAs that match_trnas() found no name for. Stop when that is all of
# them, as the plot would be empty.
find_unmatched_trnas <- function(matches, table_names, call = parent.frame()) {
  unmatched <- matches[is.na(matches$key), ]
  if (nrow(matches) > 0 && nrow(unmatched) == nrow(matches)) {
    copies <- unique(grep("gene copy", unmatched$why, value = TRUE))
    cli_abort(
      c(
        "No tRNA name in {.arg data} matches {.arg sprinzl_coords}.",
        i = "{.arg data} has names like {.val {matches$trna[1]}}.",
        i = "{.arg sprinzl_coords} has names like {.val {table_names[1]}}.",
        stats::setNames(copies, rep("i", length(copies)))
      ),
      call = call
    )
  }
  new_left_out(
    kind = rep("tRNA", nrow(unmatched)),
    trna = unmatched$trna,
    item = rep(NA_character_, nrow(unmatched)),
    why = unmatched$why
  )
}

# Find the heatmap column of each row of data, given its tRNA and position, and
# report the rows that get none
place_bases <- function(
  trna,
  pos,
  sprinzl_coords,
  bases = "auto",
  call = parent.frame()
) {
  table <- add_base_columns(sprinzl_coords)
  matches <- match_trnas(trna, table$trna_id)
  unmatched <- find_unmatched_trnas(matches, table$trna_id, call = call)

  key <- matches$key[match(trna, matches$trna)]
  table_key <- paste(sprinzl_match_name(table$trna_id), table$pos)
  row <- match(paste(key, pos), table_key)
  found <- tibble::tibble(
    trna = trna,
    trna_id = key,
    pos = pos,
    column = table$column[row],
    residue = if ("residue" %in% names(table)) table$residue[row] else "",
    global_index = if ("global_index" %in% names(table)) {
      table$global_index[row]
    } else {
      NA
    },
    in_table = !is.na(row)
  )

  # Stop when every tRNA is in the table without numbers: nothing can be plotted
  listed <- setdiff(unique(trna), unmatched$trna)
  numbered <- sprinzl_match_name(table$trna_id[!is.na(table$column)])
  if (length(listed) > 0 && !any(key %in% numbered)) {
    cli_abort(
      c(
        "No tRNA in {.arg data} has Sprinzl numbers in {.arg sprinzl_coords}.",
        i = "{.arg sprinzl_coords} lists {.val {listed}} without numbers, so
             there are no positions to plot."
      ),
      call = call
    )
  }

  # Whole tRNAs without any number, such as mitochondrial Ser-GCT with no D arm
  no_numbers <- unique(trna[found$in_table & is.na(found$column)])
  unnumbered <- new_left_out(
    kind = rep("tRNA", length(no_numbers)),
    trna = no_numbers,
    item = rep(NA_character_, length(no_numbers)),
    why = rep("No Sprinzl numbers in the table", length(no_numbers))
  )

  extra <- is_extra_column(found$column)
  every_base <- show_every_base(bases, unique(trna[!is.na(found$column)]))
  dropped <- new_left_out()
  if (!every_base) {
    rows <- dplyr::distinct(found[extra, c("trna", "pos", "residue")])
    dropped <- new_left_out(
      kind = rep("base", nrow(rows)),
      trna = rows$trna,
      item = paste0(rows$residue, rows$pos),
      why = rep("Base with no Sprinzl number", nrow(rows))
    )
    found$column[extra] <- NA
  }

  left_out <- dplyr::bind_rows(unmatched, unnumbered, dropped)
  inform_left_out(left_out)
  outside <- !found$in_table & !trna %in% unmatched$trna
  if (any(outside)) {
    cli_inform(c(
      i = "Left out {sum(outside)} row{?s} outside the tRNAs in the Sprinzl
           table, such as adapter bases."
    ))
  }
  list(
    bases = found,
    left_out = left_out,
    every_base = every_base,
    matches = matches
  )
}
