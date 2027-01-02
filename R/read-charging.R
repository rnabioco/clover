# Charging and odds ratio reading functions ------------------------------------

#' Read a charging CPM file.
#'
#' Read a per-tRNA charging CPM file produced by the tRNA sequencing pipeline.
#' These files contain counts and CPM values for charged and uncharged reads.
#' The function stops if the file lacks the columns `tRNA`, `counts_charged` or
#' `counts_uncharged`.
#'
#' @param path Path to a `{sample}.charging.cpm.tsv.gz` file.
#'
#' @return A tibble with columns including `ref`, `counts_charged`,
#'   `counts_uncharged`, `cpm_charged`, and `cpm_uncharged`.
#'
#' @export
#'
#' @examples
#' path <- clover_example(
#'   "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz"
#' )
#' read_charging(path)
read_charging <- function(path) {
  read_checked_tsv(
    path,
    c(
      tRNA = "c",
      counts_charged = "d",
      counts_uncharged = "d",
      cpm_charged = "d",
      cpm_uncharged = "d"
    ),
    file_type = "a charging file from aa-tRNA-seq-pipeline",
    required = c("tRNA", "counts_charged", "counts_uncharged")
  ) |>
    dplyr::rename("ref" = "tRNA") |>
    record_source(list(. = new_entry(read_counts_type)))
}

#' Read an odds ratios file.
#'
#' Read a per-position-pair odds ratio file produced by the tRNA sequencing
#' pipeline. These files contain pairwise modification co-occurrence statistics.
#' The function stops if the file lacks the tRNA name or one of the other
#' columns listed under Value.
#'
#' @param path Path to a `{sample}.odds_ratios.tsv.gz` or
#'   `{sample}.odds_ratios_filtered.tsv.gz` file. The filtered file leaves out
#'   pairs with few reads or a weak link.
#'
#' @return A tibble with columns including `ref`, `pos1`, `pos2`,
#'   `odds_ratio`, `log_odds_ratio`, `p_value`, and `total_obs`.
#'
#' @export
#'
#' @examples
#' path <- clover_example(
#'   "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
#' )
#' read_odds_ratios(path)
read_odds_ratios <- function(path) {
  # Tables from compute_odds_ratios() name the tRNA column `ref`
  header <- read_header(path)
  name_col <- if ("ref" %in% header && !"tRNA" %in% header) "ref" else "tRNA"
  types <- c(
    stats::setNames("c", name_col),
    pos1 = "c",
    pos2 = "c",
    n00 = "d",
    n01 = "d",
    n10 = "d",
    n11 = "d",
    total_obs = "d",
    odds_ratio = "d",
    log_odds_ratio = "d",
    se_log_or = "d",
    ci_lower = "d",
    ci_upper = "d",
    fisher_or = "d",
    p_value = "d",
    p_adjusted = "d"
  )
  d <- read_checked_tsv(
    path,
    types,
    file_type = "an odds ratios file from aa-tRNA-seq-pipeline",
    required = c(
      name_col,
      "pos1",
      "pos2",
      "odds_ratio",
      "log_odds_ratio",
      "p_value",
      "total_obs"
    )
  )
  if ("tRNA" %in% names(d)) {
    d <- dplyr::rename(d, "ref" = "tRNA")
  }
  record_source(d, list(. = new_entry("modification calls")))
}

#' Read charging CPM files for multiple samples.
#'
#' Read and combine charging CPM files from multiple samples into a single
#' tibble with a `sample_id` column.
#'
#' @param paths A named character vector of file paths. Names are used as
#'   sample identifiers.
#'
#' @return A tibble with all samples combined and a `sample_id` column.
#'
#' @export
#'
#' @examples
#' paths <- c(
#'   "wt-15-ctl-01" = clover_example(
#'     "ecoli/summary/tables/wt-15-ctl-01/wt-15-ctl-01.charging.cpm.tsv.gz"
#'   ),
#'   "wt-15-ctl-02" = clover_example(
#'     "ecoli/summary/tables/wt-15-ctl-02/wt-15-ctl-02.charging.cpm.tsv.gz"
#'   )
#' )
#' read_charging_multi(paths)
read_charging_multi <- function(paths) {
  read_multi(paths, read_charging)
}

#' Read odds ratio files for multiple samples.
#'
#' Read and combine odds ratio files from multiple samples into a single
#' tibble with a `sample_id` column.
#'
#' @param paths A named character vector of file paths. Names are used as
#'   sample identifiers.
#'
#' @return A tibble with all samples combined and a `sample_id` column.
#'
#' @export
#'
#' @examples
#' or_file1 <- paste0(
#'   "ecoli/summary/tables/wt-15-ctl-01/",
#'   "wt-15-ctl-01.odds_ratios_filtered.tsv.gz"
#' )
#' or_file2 <- paste0(
#'   "ecoli/summary/tables/wt-15-ctl-02/",
#'   "wt-15-ctl-02.odds_ratios_filtered.tsv.gz"
#' )
#' paths <- c(
#'   "wt-15-ctl-01" = clover_example(or_file1),
#'   "wt-15-ctl-02" = clover_example(or_file2)
#' )
#' read_odds_ratios_multi(paths)
read_odds_ratios_multi <- function(paths) {
  read_multi(paths, read_odds_ratios)
}

# Internal helpers -----------------------------------------------------------

read_multi <- function(paths, reader) {
  if (is.null(names(paths))) {
    cli_abort("{.arg paths} must be a named character vector.")
  }

  tables <- purrr::map(paths, reader)
  dplyr::bind_rows(tables, .id = "sample_id") |>
    record_source(get_source(tables[[1]])$columns)
}

# Charging ratio comparison ------------------------------------------------------

#' Compute charging ratio differences between conditions.
#'
#' Compare per-tRNA charging ratios (charged / total) between two
#' conditions, summarizing replicates with mean and standard error and
#' computing the between-condition difference with propagated SE.
#'
#' The reference must list each tRNA once. If it lists a tRNA twice, as `X` and
#' `X-uncharged`, the function stops, because the reads of that tRNA are split
#' between two entries.
#'
#' @param charging_data A tibble from [read_charging_multi()] with an
#'   added condition column. Must contain `ref`, `counts_charged`,
#'   `counts_uncharged`, `sample_id`, and the column named by
#'   `condition_col`.
#' @param condition_col Column name (string) for condition labels.
#'   Default `"condition"`.
#' @param numerator Value of `condition_col` for the numerator
#'   condition.
#' @param denominator Value of `condition_col` for the denominator
#'   condition.
#' @param min_count Minimum total reads (charged + uncharged) per tRNA
#'   per sample to include. Default `50`.
#' @param n_top If non-`NULL`, keep only the top `n_top` tRNAs by
#'   total abundance across all samples. Default `NULL` (keep all).
#'
#' @return A tibble with columns:
#' \describe{
#'   \item{ref}{tRNA identifier (factor ordered by `diff`).}
#'   \item{ratio_numerator}{Mean charging ratio for the numerator
#'     condition.}
#'   \item{ratio_denominator}{Mean charging ratio for the denominator
#'     condition.}
#'   \item{se_numerator}{Standard error of the numerator ratio.}
#'   \item{se_denominator}{Standard error of the denominator ratio.}
#'   \item{diff}{Difference: `ratio_numerator - ratio_denominator`.}
#'   \item{se_diff}{Propagated SE:
#'     `sqrt(se_numerator^2 + se_denominator^2)`.}
#'   \item{name}{The tRNA's `name`, if `charging_data` has that column.}
#' }
#'
#' @export
#'
#' @examples
#' config_path <- clover_example("ecoli/config.yaml")
#' results <- read_pipeline_results(config_path, types = "charging")
#' charging <- results$charging
#' charging$condition <- ifelse(
#'   grepl("ctl", charging$sample_id), "ctl", "inf"
#' )
#' compute_charging_diffs(
#'   charging,
#'   numerator = "inf",
#'   denominator = "ctl"
#' )
compute_charging_diffs <- function(
  charging_data,
  condition_col = "condition",
  numerator,
  denominator,
  min_count = 50,
  n_top = NULL
) {
  if (!condition_col %in% names(charging_data)) {
    cli_abort(
      "Column {.val {condition_col}} not found in {.arg charging_data}."
    )
  }

  check_one_entry(charging_data)

  # Compute per-sample charging ratio
  ratios <- charging_data |>
    dplyr::mutate(
      total = .data$counts_charged + .data$counts_uncharged,
      charging_ratio = .data$counts_charged / .data$total
    ) |>
    dplyr::filter(.data$total >= min_count)

  # Optionally keep only top N tRNAs by total abundance
  if (!is.null(n_top)) {
    top_refs <- ratios |>
      dplyr::group_by(.data$ref) |>
      dplyr::summarise(total = sum(.data$total), .groups = "drop") |>
      dplyr::slice_max(.data$total, n = n_top) |>
      dplyr::pull(.data$ref)

    ratios <- ratios |>
      dplyr::filter(.data$ref %in% top_refs)
  }

  # Summarize by tRNA and condition
  ratio_summary <- ratios |>
    dplyr::group_by(.data$ref, .data[[condition_col]]) |>
    dplyr::summarise(
      mean_ratio = mean(.data$charging_ratio),
      se_ratio = stats::sd(.data$charging_ratio) / sqrt(dplyr::n()),
      .groups = "drop"
    )

  # Pivot wider by condition
  wide <- ratio_summary |>
    tidyr::pivot_wider(
      names_from = dplyr::all_of(condition_col),
      values_from = c("mean_ratio", "se_ratio")
    )

  num_ratio <- paste0("mean_ratio_", numerator)
  den_ratio <- paste0("mean_ratio_", denominator)
  num_se <- paste0("se_ratio_", numerator)
  den_se <- paste0("se_ratio_", denominator)

  wide |>
    dplyr::transmute(
      ref = .data$ref,
      ratio_numerator = .data[[num_ratio]],
      ratio_denominator = .data[[den_ratio]],
      se_numerator = .data[[num_se]],
      se_denominator = .data[[den_se]],
      diff = .data[[num_ratio]] - .data[[den_ratio]],
      se_diff = sqrt(.data[[num_se]]^2 + .data[[den_se]]^2)
    ) |>
    dplyr::filter(!is.na(.data$diff)) |>
    dplyr::mutate(ref = forcats::fct_reorder(.data$ref, .data$diff)) |>
    keep_names(charging_data) |>
    record_source(
      list(
        . = new_entry(
          find_entry(charging_data)$type %||% read_counts_type,
          compared = paste(numerator, "-", denominator)
        )
      ),
      filters = c(
        paste("Kept: tRNAs with at least", min_count, "reads in a sample"),
        if (!is.null(n_top)) paste("Kept: the", n_top, "most abundant tRNAs")
      ),
      from = charging_data
    )
}

# Stop when a reference lists a tRNA twice, as `X` and `X-uncharged`, because
# the reads of that tRNA are then split between two entries
check_one_entry <- function(charging_data, call = rlang::caller_env()) {
  doubled <- unique(grep("-uncharged$", charging_data$ref, value = TRUE))
  if (length(doubled) > 0) {
    cli_abort(
      c(
        "{.arg charging_data} must have one entry per tRNA.",
        "x" = "{length(doubled)} name{?s} end{?s/} in {.val -uncharged},
          such as {.val {doubled[1]}}.",
        "i" = "The reads of each tRNA are split between two entries. Add the
          counts of the two entries together first."
      ),
      call = call
    )
  }
}

# Charging test ------------------------------------------------------------------

#' Test charging changes between two conditions.
#'
#' Test whether charging changed between two conditions, for each tRNA and
#' across all tRNAs together. A change that every tRNA shares, such as the drop
#' in charging that starvation can cause, is kept and reported.
#'
#' For each tRNA in each sample, the test takes the log odds of charging: the
#' log of charged reads over uncharged reads. Each sample counts once, however
#' many reads it has. Per-tRNA tests use [limma::lmFit()] and
#' [limma::eBayes()], and p-values are adjusted within each set of tests by the
#' Benjamini-Hochberg method. The overall test compares one number per sample,
#' the median log odds across tRNAs, between the conditions with a t-test.
#'
#' Results are converted from log odds back to charging ratios (charged / total
#' reads, from 0 to 1). The ratios can differ slightly from those of
#' [compute_charging_diffs()], which averages the ratios themselves. Each
#' interval is a 95% confidence interval for the change, taking the ratio in the
#' `denominator` condition as given.
#'
#' The reference must list each tRNA once. If it lists a tRNA twice, as `X` and
#' `X-uncharged`, the function stops, because the reads of that tRNA are split
#' between two entries.
#'
#' @param charging_data A tibble from [read_charging_multi()] with an added
#'   condition column. Must contain `ref`, `counts_charged`,
#'   `counts_uncharged`, `sample_id`, and the column named by `condition_col`.
#' @param condition_col Column name (string) for condition labels. Default
#'   `"condition"`.
#' @param numerator Value of `condition_col` for the numerator condition.
#' @param denominator Value of `condition_col` for the denominator condition.
#' @param pair_col Column name (string) that says which samples were collected
#'   as a pair, for example two halves of one culture. Each pair needs one
#'   sample per condition. Default `NULL` treats all samples as independent.
#' @param min_count Minimum reads (charged + uncharged) that a tRNA needs in
#'   every sample to be tested. A message names the tRNAs left out. Default
#'   `50`.
#'
#' @return A list of two tibbles. A positive change means more charging in the
#'   `numerator` condition.
#'
#'   `overall` has one row, for the typical (median) tRNA:
#' \describe{
#'   \item{n_trna}{Number of tRNAs tested.}
#'   \item{ratio_numerator, ratio_denominator}{Charging ratio in each
#'     condition.}
#'   \item{diff, diff_low, diff_high}{Change in charging ratio and its
#'     interval.}
#'   \item{pvalue}{P-value of the overall change.}
#' }
#'
#'   `per_trna` has one row per tRNA:
#' \describe{
#'   \item{ref}{tRNA identifier.}
#'   \item{ratio_numerator, ratio_denominator}{Charging ratio in each
#'     condition.}
#'   \item{diff, diff_low, diff_high}{Total change in charging ratio and its
#'     interval, including any change that all tRNAs share.}
#'   \item{pvalue, padj}{P-value and adjusted p-value of the total change.}
#'   \item{relative_diff, relative_low, relative_high}{Change beyond that of the
#'     typical tRNA, and its interval: the `numerator` ratio minus the ratio
#'     this tRNA would have if its log odds had moved with the median.}
#'   \item{relative_pvalue, relative_padj}{P-value and adjusted p-value of the
#'     relative change.}
#'   \item{name}{The tRNA's `name`, if `charging_data` has that column.}
#' }
#'
#' @export
#'
#' @examplesIf requireNamespace("limma", quietly = TRUE)
#' results <- read_pipeline_results(
#'   clover_example("ecoli/config.yaml"),
#'   types = "charging"
#' )
#' charging <- results$charging
#' charging$condition <- ifelse(
#'   grepl("ctl", charging$sample_id), "ctl", "inf"
#' )
#' res <- test_charging_diffs(
#'   charging,
#'   numerator = "inf",
#'   denominator = "ctl"
#' )
#' res$overall
#' res$per_trna
test_charging_diffs <- function(
  charging_data,
  condition_col = "condition",
  numerator,
  denominator,
  pair_col = NULL,
  min_count = 50
) {
  check_installed("limma", reason = "to test charging changes.")

  needed <- c(
    "ref",
    "sample_id",
    "counts_charged",
    "counts_uncharged",
    condition_col,
    pair_col
  )
  missing_cols <- setdiff(needed, names(charging_data))
  if (length(missing_cols) > 0) {
    cli_abort(
      "Column{?s} {.val {missing_cols}} not found in {.arg charging_data}."
    )
  }

  check_one_entry(charging_data)

  charging_data <- charging_data |>
    dplyr::filter(.data[[condition_col]] %in% c(numerator, denominator))
  samples <- check_test_samples(
    charging_data,
    condition_col,
    numerator,
    denominator,
    pair_col
  )
  log_odds <- charging_log_odds(charging_data, samples$sample_id, min_count)

  is_numerator <- as.numeric(samples$condition == numerator)
  design <- change_design(samples, numerator, pair_col)

  # Overall: one number per sample
  typical <- apply(log_odds, 2, stats::median)
  fit <- stats::lm(typical ~ design - 1)
  overall_coef <- summary(fit)$coefficients["designchange", ]
  overall_change <- overall_coef[["Estimate"]]
  margin <- stats::qt(0.975, fit$df.residual) * overall_coef[["Std. Error"]]
  base <- mean(typical[is_numerator == 0])
  overall <- tibble::tibble(
    n_trna = nrow(log_odds),
    ratio_numerator = stats::plogis(base + overall_change),
    ratio_denominator = stats::plogis(base),
    diff = .data$ratio_numerator - .data$ratio_denominator,
    diff_low = stats::plogis(base + overall_change - margin) -
      .data$ratio_denominator,
    diff_high = stats::plogis(base + overall_change + margin) -
      .data$ratio_denominator,
    pvalue = overall_coef[["Pr(>|t|)"]]
  )

  # Per tRNA: total change, then change relative to the sample median
  total <- fit_change(log_odds, design)
  relative <- fit_change(sweep(log_odds, 2, typical), design)
  base <- unname(rowMeans(log_odds[, is_numerator == 0, drop = FALSE]))
  expected <- base + overall_change
  per_trna <- tibble::tibble(
    ref = rownames(log_odds),
    ratio_numerator = stats::plogis(base + total$change),
    ratio_denominator = stats::plogis(base),
    diff = .data$ratio_numerator - .data$ratio_denominator,
    diff_low = stats::plogis(base + total$low) - .data$ratio_denominator,
    diff_high = stats::plogis(base + total$high) - .data$ratio_denominator,
    pvalue = total$pvalue,
    padj = total$padj,
    relative_diff = .data$ratio_numerator - stats::plogis(expected),
    relative_low = stats::plogis(expected + relative$low) -
      stats::plogis(expected),
    relative_high = stats::plogis(expected + relative$high) -
      stats::plogis(expected),
    relative_pvalue = relative$pvalue,
    relative_padj = relative$padj
  ) |>
    keep_names(charging_data) |>
    dplyr::arrange(.data$pvalue) |>
    record_source(
      list(
        . = new_entry(
          find_entry(charging_data)$type %||% read_counts_type,
          compared = paste(numerator, "-", denominator)
        )
      ),
      filters = paste(
        "Kept: tRNAs with at least",
        min_count,
        "reads in every sample"
      ),
      from = charging_data
    )

  list(overall = overall, per_trna = per_trna)
}

# One row per sample, checked against what the test needs
check_test_samples <- function(
  charging_data,
  condition_col,
  numerator,
  denominator,
  pair_col,
  call = rlang::caller_env()
) {
  samples <- charging_data |>
    dplyr::distinct(
      sample_id = as.character(.data$sample_id),
      condition = as.character(.data[[condition_col]]),
      pair = if (is.null(pair_col)) NA else .data[[pair_col]]
    )

  repeated <- unique(samples$sample_id[duplicated(samples$sample_id)])
  if (length(repeated) > 0) {
    cli_abort(
      "Sample{?s} {.val {repeated}} must have a single condition and pair.",
      call = call
    )
  }

  for (condition in c(numerator, denominator)) {
    n <- sum(samples$condition == condition)
    if (n < 2) {
      cli_abort(
        c(
          "Each condition needs at least 2 samples.",
          "x" = "Condition {.val {condition}} has {n}."
        ),
        call = call
      )
    }
  }

  if (!is.null(pair_col)) {
    per_pair <- table(
      factor(samples$pair, exclude = NULL),
      samples$condition
    )
    if (anyNA(samples$pair) || any(per_pair != 1)) {
      cli_abort(
        c(
          "Each pair in {.arg pair_col} needs one sample per condition.",
          "i" = "Leave {.arg pair_col} out if the samples weren't paired."
        ),
        call = call
      )
    }
  }

  samples
}

# Design matrix whose last column, "change", is numerator minus denominator
change_design <- function(samples, numerator, pair_col) {
  is_numerator <- as.numeric(samples$condition == numerator)
  design <- if (is.null(pair_col)) {
    cbind(1, is_numerator)
  } else {
    cbind(stats::model.matrix(~ factor(samples$pair)), is_numerator)
  }
  colnames(design) <- c(
    paste0("baseline", seq_len(ncol(design) - 1)),
    "change"
  )
  design
}

# tRNA by sample matrix of log(charged / uncharged)
charging_log_odds <- function(
  charging_data,
  sample_ids,
  min_count,
  call = rlang::caller_env()
) {
  as_matrix <- function(col) {
    wide <- charging_data |>
      dplyr::select("ref", "sample_id", dplyr::all_of(col)) |>
      tidyr::pivot_wider(
        names_from = "sample_id",
        values_from = dplyr::all_of(col),
        values_fill = 0
      )
    mat <- as.matrix(wide[, sample_ids])
    rownames(mat) <- wide$ref
    mat
  }
  charged <- as_matrix("counts_charged")
  uncharged <- as_matrix("counts_uncharged")

  enough <- rowSums(charged + uncharged < min_count) == 0
  left_out <- rownames(charged)[!enough]
  if (length(left_out) > 0) {
    cli_inform(c(
      "!" = "Left out {length(left_out)} of {length(enough)} tRNA{?s} with
        fewer than {min_count} reads in at least one sample: {left_out}."
    ))
  }
  if (sum(enough) < 3) {
    cli_abort(
      c(
        "At least 3 tRNAs need {min_count} reads in every sample.",
        "x" = "{sum(enough)} tRNA{?s} {?has/have} enough reads."
      ),
      call = call
    )
  }

  # Adding 0.5 keeps the log finite when a tRNA has no charged or uncharged reads
  log(
    (charged[enough, , drop = FALSE] + 0.5) /
      (uncharged[enough, , drop = FALSE] + 0.5)
  )
}

fit_change <- function(log_odds, design) {
  fit <- limma::eBayes(limma::lmFit(log_odds, design))
  change <- unname(fit$coefficients[, "change"])
  se <- unname(sqrt(fit$s2.post) * fit$stdev.unscaled[, "change"])
  margin <- stats::qt(0.975, fit$df.total) * se
  pvalue <- unname(fit$p.value[, "change"])
  list(
    change = change,
    low = change - margin,
    high = change + margin,
    pvalue = pvalue,
    padj = stats::p.adjust(pvalue, method = "BH")
  )
}
