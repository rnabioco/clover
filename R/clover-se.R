#' Create a SummarizedExperiment from pipeline output.
#'
#' Read a pipeline configuration file and load all result types into a
#' [SummarizedExperiment::SummarizedExperiment] object. The returned object
#' contains count matrices as assays, tRNA metadata as rowData, and
#' sample metadata as colData.
#'
#' If a sample has no charging file and other samples do, the function warns,
#' names the sample and the file, and leaves the sample out of the counts. See
#' [read_pipeline_results()] for how the other result types are handled.
#'
#' @param config_path Path to a pipeline `config.yaml` file.
#' @param types Character vector of result types to load. Valid values:
#'   `"charging"`, `"bcerror"`, `"odds_ratios"`.
#' @param sample_info An optional data frame with a `sample_id` column and
#'   additional experimental factor columns (e.g., `condition`, `replicate`).
#'   If `NULL`, a minimal colData is created from sample names. Every sample
#'   in the pipeline output must have a row, or the function stops with an
#'   error. Rows can be in any order, and rows for other samples are ignored.
#' @param min_count Minimum total count across all samples for a tRNA
#'   to be retained in count matrices. Default `10`.
#' @inheritParams read_pipeline_results
#'
#' @return A [SummarizedExperiment::SummarizedExperiment] with:
#'   - **assay "counts"**: abundance count matrix (charged + uncharged)
#'   - **colData**: sample metadata
#'   - **rowData**: what each tRNA is, from the reference table (see
#'     [create_reference_table()] for the columns), and `seq_length`, the
#'     length of its entry in the FASTA, including any adapters
#'   - **metadata**: list with `$config`, `$reference_table`, `$charging`,
#'     `$bcerror`, `$odds_ratios`, `$fasta` as available
#'
#' @seealso [create_clover_from_tables()] for data generated without the
#'   pipeline.
#'
#' @export
#'
#' @examples
#' se <- create_clover(clover_example("ecoli/config.yaml"))
#' SummarizedExperiment::assay(se, "counts")[1:3, ]
#' SummarizedExperiment::colData(se)
#' SummarizedExperiment::rowData(se)
create_clover <- function(
  config_path,
  types = c("charging", "bcerror", "odds_ratios"),
  sample_info = NULL,
  min_count = 10,
  reference_table = NULL
) {
  types <- match.arg(types, several.ok = TRUE)

  config <- read_pipeline_config(config_path)
  loaded <- load_pipeline_results(config, types, reference_table)
  results <- loaded$results
  reference_table <- loaded$reference_table

  # Build assays from charging data
  assay_list <- list()

  if ("charging" %in% types && !is.null(results$charging)) {
    assay_list[["counts"]] <- abundance_count_matrix(
      results$charging,
      min_count = min_count
    )
  }

  if (length(assay_list) == 0) {
    cli_abort(c(
      "No assay data could be loaded. Check that charging data exists.",
      "i" = "If you have read counts but no charging data, use
             {.fn create_clover_from_tables}."
    ))
  }

  # Build colData
  count_mat <- assay_list[["counts"]]
  coldata <- build_coldata(count_mat, sample_info)

  # Read reference FASTA if available
  fasta <- NULL
  if (!is.null(config$fasta) && file.exists(config$fasta)) {
    fasta <- tryCatch(
      read_fasta(config$fasta),
      error = function(e) NULL
    )
  }

  # Build rowData from the reference table
  trna_names <- rownames(count_mat)
  row_data <- reference_table[match(trna_names, reference_table$ref), ]
  row_data$ref <- trna_names
  row_data <- S4Vectors::DataFrame(row_data, row.names = trna_names)

  # Add sequence lengths from FASTA if available

  if (!is.null(fasta)) {
    fasta_names <- names(fasta)
    matched <- match(trna_names, fasta_names)
    row_data$seq_length <- ifelse(
      is.na(matched),
      NA_integer_,
      Biostrings::width(fasta)[matched]
    )
  }

  # Build metadata list
  meta <- list(config = config, reference_table = reference_table)
  meta$pipeline_versions <- loaded$versions
  if ("charging" %in% types && !is.null(results$charging)) {
    meta$charging <- results$charging
  }
  if ("bcerror" %in% types && !is.null(results$bcerror)) {
    meta$bcerror <- results$bcerror
  }
  if ("odds_ratios" %in% types && !is.null(results$odds_ratios)) {
    meta$odds_ratios <- results$odds_ratios
  }
  if (!is.null(fasta)) {
    meta$fasta <- fasta
  }

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = assay_list,
    rowData = row_data,
    colData = coldata,
    metadata = meta
  )

  se
}

#' Read FASTA reference
#'
#' @param fa Path to a FASTA file.
#'
#' @return A [Biostrings::DNAStringSet].
#'
#' @export
#'
#' @examples
#' fa <- clover_example("ecoli/trna_only.fa.gz")
#' read_fasta(fa)
read_fasta <- function(fa) {
  Biostrings::readDNAStringSet(fa)
}

#' Read modifications file
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' This function is deprecated and will be removed in a future release.
#' Use [modomics_mods()] for known modifications, or
#' [readr::read_tsv()] for your own table.
#'
#' Read a TSV file with 4 columns: `ref`, `pos`, `mod_full`, `mod1`.
#'
#' @param mods Path to a modifications TSV file.
#'
#' @return A tibble.
#'
#' @export
#'
#' @examples
#' path <- clover_example("ecoli/mod_annotations.tsv")
#' read_mod_annotations(path)
read_mod_annotations <- function(mods) {
  lifecycle::deprecate_warn(
    "0.3.0",
    "read_mod_annotations()",
    "modomics_mods()"
  )
  readr::read_tsv(mods, show_col_types = FALSE)
}
