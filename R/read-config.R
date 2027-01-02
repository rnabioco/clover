# Pipeline config reading functions -------------------------------------------

#' Read a Snakemake pipeline configuration file.
#'
#' Parse a YAML config file from the tRNA sequencing pipeline and return
#' a structured list with sample information, output directory, and FASTA
#' reference path. Relative paths are resolved relative to the config file
#' directory.
#'
#' @param config_path Path to a Snakemake `config.yaml` file.
#'
#' @return A list with elements:
#'   - `samples`: A tibble with columns `sample_id` and `data_path`.
#'   - `output_dir`: Resolved path to pipeline output directory.
#'   - `fasta`: Resolved path to reference FASTA file.
#'   - `config_dir`: Directory containing the config file.
#'
#' @export
#'
#' @examples
#' config <- read_pipeline_config(clover_example("ecoli/config.yaml"))
#' config$samples
#' config$output_dir
read_pipeline_config <- function(config_path) {
  config_path <- normalizePath(config_path, mustWork = TRUE)
  config_dir <- dirname(config_path)

  cfg <- yaml::read_yaml(config_path)

  # Parse samples: either inline YAML list or external TSV file
  samples <- parse_samples(cfg, config_dir)

  # Resolve paths relative to config directory
  # Support both output_dir and output_directory keys
  output_dir_raw <- cfg[["output_dir"]] %||% cfg[["output_directory"]]
  if (is.null(output_dir_raw)) {
    cli_abort(
      "Config file must contain {.field output_dir} or {.field output_directory}."
    )
  }
  output_dir <- resolve_path(output_dir_raw, config_dir)
  fasta <- resolve_path(cfg[["fasta"]], config_dir)

  list(
    samples = samples,
    output_dir = output_dir,
    fasta = fasta,
    config_dir = config_dir
  )
}

#' List pipeline output files for each sample.
#'
#' Given a parsed pipeline configuration, construct expected file paths for
#' each sample and result type.
#'
#' @param config A list returned by [read_pipeline_config()].
#' @param types Character vector of result types. Valid values:
#'   `"charging"`, `"bcerror"`, `"odds_ratios"`, `"odds_ratios_unfiltered"`,
#'   `"align_stats"`. By default, all but `"odds_ratios_unfiltered"`.
#'
#' @return A tibble with columns `sample_id`, `type`, and `path`.
#'
#' @export
#'
#' @examples
#' config <- read_pipeline_config(clover_example("ecoli/config.yaml"))
#' list_pipeline_files(config, types = c("charging", "bcerror"))
list_pipeline_files <- function(
  config,
  types = c("charging", "bcerror", "odds_ratios", "align_stats")
) {
  types <- rlang::arg_match(
    types,
    c(
      "charging",
      "bcerror",
      "odds_ratios",
      "odds_ratios_unfiltered",
      "align_stats"
    ),
    multiple = TRUE
  )

  suffix_map <- c(
    charging = "charging.cpm",
    bcerror = "bcerror",
    odds_ratios = "odds_ratios_filtered",
    odds_ratios_unfiltered = "odds_ratios",
    align_stats = "align_stats"
  )

  sample_ids <- config$samples$sample_id
  output_dir <- config$output_dir

  rows <- purrr::map(types, function(type) {
    suffix <- suffix_map[[type]]
    tibble::tibble(
      sample_id = sample_ids,
      type = type,
      path = file.path(
        output_dir,
        "summary",
        "tables",
        sample_ids,
        paste0(sample_ids, ".", suffix, ".tsv.gz")
      )
    )
  })

  dplyr::bind_rows(rows)
}

#' Read pipeline results for all samples.
#'
#' Convenience function that reads a pipeline config, discovers output files,
#' and loads data for the requested result types. Each result type is returned
#' as a combined tibble with a `sample_id` column.
#'
#' If some samples have a file for a result type and others don't, the
#' function warns, names each missing file and its sample, and returns that
#' result type for the remaining samples. If no sample has a file for a result
#' type, that element of the list is `NULL`.
#'
#' @param config_path Path to a Snakemake `config.yaml` file.
#' @param types Character vector of result types to load. Valid values:
#'   `"charging"`, `"bcerror"`, `"odds_ratios"`, `"odds_ratios_unfiltered"`.
#'   `"odds_ratios"` leaves out pairs with few reads or a weak link.
#'   `"odds_ratios_unfiltered"` has every pair, as [test_odds_ratio_diffs()]
#'   needs. It is a much larger file, so it is read only when you ask for it.
#' @param reference_table What each entry in the alignment reference is: a
#'   table from [create_reference_table()] or [read_reference_table()], or a
#'   path to a saved one. If `NULL`, clover works out what it can from the
#'   names and the config's FASTA. `organism` is then always `NA`.
#'
#' @return A named list of tibbles, one per requested type. Each tibble
#'   includes a `sample_id` column identifying the source sample, and the
#'   columns `name`, `organism`, `genome`, `amino_acid`, `anticodon` and
#'   `reference` from the reference table (see [add_reference_info()]).
#'
#' @export
#'
#' @examples
#' results <- read_pipeline_results(clover_example("ecoli/config.yaml"))
#' results$charging
#' results$odds_ratios
read_pipeline_results <- function(
  config_path,
  types = c("charging", "bcerror", "odds_ratios"),
  reference_table = NULL
) {
  types <- rlang::arg_match(
    types,
    c("charging", "bcerror", "odds_ratios", "odds_ratios_unfiltered"),
    multiple = TRUE
  )
  config <- read_pipeline_config(config_path)
  load_pipeline_results(config, types, reference_table)$results
}

# Internal helpers -----------------------------------------------------------

# Read the results, and return them with the reference table added to them
load_pipeline_results <- function(
  config,
  types,
  reference_table = NULL,
  call = rlang::caller_env()
) {
  files <- list_pipeline_files(config, types = types)
  files$exists <- file.exists(files$path)
  warn_missing_files(files, call = call)

  reader_map <- list(
    charging = read_charging,
    bcerror = read_bcerror,
    odds_ratios = read_odds_ratios
  )

  results <- purrr::map(types, function(type) {
    type_files <- files[files$type == type & files$exists, ]

    # Skip types where no files exist
    if (nrow(type_files) == 0) {
      return(NULL)
    }
    paths <- stats::setNames(type_files$path, type_files$sample_id)

    if (type == "charging") {
      read_charging_multi(paths)
    } else if (type %in% c("odds_ratios", "odds_ratios_unfiltered")) {
      read_odds_ratios_multi(paths)
    } else {
      # Generic reader: read each file and bind with sample_id
      tbls <- purrr::map(names(paths), function(sid) {
        tbl <- reader_map[[type]](paths[[sid]])
        tbl$sample_id <- sid
        tbl
      })
      dplyr::bind_rows(tbls) |>
        record_source(get_source(tbls[[1]])$columns)
    }
  })

  results <- stats::setNames(results, types)
  versions <- read_manifest_versions(config$output_dir)

  refs <- unique(unlist(purrr::map(results, "ref"), use.names = FALSE))
  if (is.null(reference_table)) {
    reference_table <- default_reference_table(refs, config$fasta)
  } else {
    reference_table <- check_reference_table(reference_table)
    check_shared_names(reference_table, call = NULL)
    warn_missing_refs(refs, reference_table)
  }
  inform_missing_genomes(refs, reference_table)

  list(
    results = purrr::map(results, function(data) {
      if (is.null(data)) {
        return(NULL)
      }
      source <- get_source(data)
      source$pipeline <- versions
      data <- join_reference_info(data, reference_table)
      attr(data, "clover_source") <- source
      data
    }),
    reference_table = reference_table,
    versions = versions
  )
}

#' Warn about samples that lack a file other samples have.
#'
#' A type with no files at all is not reported: the pipeline writes odds
#' ratios only when they are turned on in its config.
#' @noRd
warn_missing_files <- function(files, call = rlang::caller_env()) {
  found_types <- unique(files$type[files$exists])
  missing <- files[!files$exists & files$type %in% found_types, ]
  if (nrow(missing) == 0) {
    return(invisible())
  }

  bullets <- purrr::pmap_chr(
    missing[c("sample_id", "type", "path")],
    function(sample_id, type, path) {
      cli::format_inline(
        "{.val {sample_id}} is left out of {.field {type}}: no file {.file {path}}"
      )
    }
  )
  # Escape braces so that cli_warn() doesn't evaluate them
  bullets <- gsub("([{}])", "\\1\\1", bullets)

  cli_warn(
    c(
      "Some pipeline output files are missing, so the results are incomplete.",
      stats::setNames(bullets, rep("x", length(bullets)))
    ),
    call = call
  )
}

#' Read a samples TSV file, handling both headered and headerless formats.
#'
#' The pipeline's samples.tsv is headerless (two columns: sample_id, data_path).
#' This function auto-detects whether the file has a header by checking if
#' the first line contains "sample_id".
#' @noRd
read_samples_tsv <- function(path) {
  first_line <- readLines(path, n = 1)
  has_header <- grepl("sample_id", first_line, fixed = TRUE)

  if (has_header) {
    readr::read_tsv(path, show_col_types = FALSE)
  } else {
    readr::read_tsv(
      path,
      col_names = c("sample_id", "data_path"),
      show_col_types = FALSE
    )
  }
}

#' Resolve a path relative to a base directory.
#' @noRd
resolve_path <- function(path, base_dir) {
  if (is.null(path)) {
    return(NULL)
  }
  path <- as.character(path)
  if (startsWith(path, "/") || startsWith(path, "~")) {
    normalizePath(path, mustWork = FALSE)
  } else {
    normalizePath(file.path(base_dir, path), mustWork = FALSE)
  }
}

#' Parse sample information from config.
#' @noRd
parse_samples <- function(cfg, config_dir) {
  samples_entry <- cfg[["samples"]]

  if (is.null(samples_entry)) {
    cli_abort("Config file must contain a {.field samples} entry.")
  }

  # If samples is a string, treat as path to a TSV file
  if (is.character(samples_entry) && length(samples_entry) == 1) {
    samples_path <- resolve_path(samples_entry, config_dir)
    return(read_samples_tsv(samples_path))
  }

  # If samples is a list/map, convert to tibble
  if (is.list(samples_entry)) {
    tibble::tibble(
      sample_id = names(samples_entry),
      data_path = purrr::map_chr(
        samples_entry,
        function(x) resolve_path(as.character(x), config_dir)
      )
    )
  } else {
    cli_abort("Unsupported {.field samples} format in config file.")
  }
}
