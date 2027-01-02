# Odds ratio downstream analysis -----------------------------------------------

#' Clean odds ratio data.
#'
#' Prepare odds ratio data for downstream analysis by capping infinite
#' log odds ratio values. Current pipeline output has no infinite values,
#' so this only changes values in older files.
#'
#' @param data A tibble of odds ratio data with columns `ref`,
#'   `odds_ratio`, and `log_odds_ratio`.
#' @param cap_inf Numeric value added to (or subtracted from) the
#'   finite range when capping positive (or negative) infinite log
#'   odds ratios. Default `2`.
#'
#' @return A tibble with a new `log_or_clean` column where infinite
#'   values have been capped.
#'
#' @export
#'
#' @examples
#' df <- tibble::tibble(
#'   ref = "tRNA-Ala-AGC-1-1",
#'   pos1 = c(20, 34),
#'   pos2 = c(34, 58),
#'   odds_ratio = c(2.5, Inf),
#'   log_odds_ratio = c(0.92, Inf),
#'   p_value = c(0.001, 0.01),
#'   total_obs = c(200, 150)
#' )
#' clean_odds_ratios(df)
clean_odds_ratios <- function(data, cap_inf = 2) {
  finite_vals <- data$log_odds_ratio[is.finite(data$log_odds_ratio)]

  if (length(finite_vals) == 0) {
    data$log_or_clean <- data$log_odds_ratio
    return(data)
  }

  upper <- max(finite_vals, na.rm = TRUE) + cap_inf
  lower <- min(finite_vals, na.rm = TRUE) - cap_inf

  dplyr::mutate(
    data,
    log_or_clean = dplyr::case_when(
      is.infinite(.data$log_odds_ratio) & .data$log_odds_ratio > 0 ~ upper,
      is.infinite(.data$log_odds_ratio) & .data$log_odds_ratio < 0 ~ lower,
      .default = .data$log_odds_ratio
    )
  )
}

#' Filter odds ratios for structure linkage arcs.
#'
#' Convenience filter for odds ratio data that returns a tibble ready
#' for the `linkages` parameter of [plot_tRNA_structure()]. Filters
#' by BH-adjusted p-value, observation count, and log odds ratio
#' magnitude, then selects the columns needed for plotting.
#'
#' @param data A tibble of odds ratio data, typically from
#'   [clean_odds_ratios()], with columns `pos1`, `pos2`,
#'   `log_odds_ratio`, `p_adjusted`, and `total_obs`.
#' @param max_p Maximum adjusted p-value (BH FDR) to retain. Default `0.01`.
#' @param min_obs Minimum total observations to retain. Default `100`.
#' @param min_lor Minimum absolute log odds ratio to retain. Default
#'   `1.0`.
#'
#' @return A tibble with columns `pos1`, `pos2`, and `value` (the log
#'   odds ratio), ready for [plot_tRNA_structure()].
#'
#' @export
#'
#' @examples
#' df <- tibble::tibble(
#'   pos1 = c(20, 34, 10),
#'   pos2 = c(34, 58, 45),
#'   odds_ratio = c(4.0, 0.3, 1.1),
#'   log_odds_ratio = c(1.4, -1.2, 0.1),
#'   p_adjusted = c(0.001, 0.005, 0.5),
#'   total_obs = c(200, 150, 50)
#' )
#' filter_linkages(df)
filter_linkages <- function(data, max_p = 0.01, min_obs = 100, min_lor = 1.0) {
  data |>
    dplyr::filter(
      .data$p_adjusted < max_p,
      .data$total_obs >= min_obs,
      abs(.data$log_odds_ratio) >= min_lor
    ) |>
    dplyr::transmute(
      pos1 = .data$pos1,
      pos2 = .data$pos2,
      value = .data$log_odds_ratio
    ) |>
    record_source(
      list(
        . = new_entry(find_entry(data)$type, compared = single_value(data))
      ),
      filters = paste0(
        "Links: log odds ratio at least ",
        min_lor,
        " in size, adjusted p-value below ",
        max_p,
        ", at least ",
        min_obs,
        " reads"
      ),
      from = data
    )
}

#' Aggregate odds ratios to isodecoder level.
#'
#' Collapse per-gene odds ratios to isodecoder level by removing gene
#' copy numbers from the reference name and summarizing across copies.
#'
#' If `data` holds several samples, they are summarized together with the gene
#' copies, and `n_copies` counts both. To compare conditions, use
#' [test_odds_ratio_diffs()].
#'
#' @param data A tibble with columns `ref`, `pos1`, `pos2`,
#'   `log_or_clean` (from [clean_odds_ratios()]), `p_value`, and
#'   `total_obs`.
#' @param pattern Regular expression used to strip gene copy numbers
#'   from `ref`. Default `"-\\d+-\\d+$"` matches trailing
#'   `-<copy>-<gene>` suffixes.
#'
#' @return A tibble with columns: `isodecoder`, `pos1`, `pos2`,
#'   `mean_or`, `mean_log_or`, `sd_log_or`, `min_pval`, `total_reads`,
#'   and `n_copies`.
#'
#' @export
#'
#' @examples
#' df <- tibble::tibble(
#'   ref = c("tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-2-1"),
#'   pos1 = c(20, 20),
#'   pos2 = c(34, 34),
#'   odds_ratio = c(2.5, 3.0),
#'   log_or_clean = c(0.92, 1.10),
#'   p_value = c(0.001, 0.01),
#'   total_obs = c(200, 150)
#' )
#' aggregate_or_isodecoder(df)
aggregate_or_isodecoder <- function(data, pattern = "-\\d+-\\d+$") {
  trna <- shown_names(data)
  data |>
    dplyr::mutate(
      isodecoder = stringr::str_replace(!!trna, pattern, "")
    ) |>
    dplyr::group_by(.data$isodecoder, .data$pos1, .data$pos2) |>
    dplyr::summarise(
      mean_or = mean(.data$odds_ratio, na.rm = TRUE),
      mean_log_or = mean(.data$log_or_clean, na.rm = TRUE),
      sd_log_or = stats::sd(.data$log_or_clean, na.rm = TRUE),
      min_pval = min(.data$p_value, na.rm = TRUE),
      total_reads = sum(.data$total_obs, na.rm = TRUE),
      n_copies = dplyr::n(),
      .groups = "drop"
    ) |>
    record_source(
      list(
        . = new_entry(
          find_entry(data)$type,
          compared = single_value(data, c("condition", "sample_id"))
        )
      ),
      from = data
    )
}

#' Test whether pairs of modifications change between conditions.
#'
#' For each tRNA and pair of positions, test whether two modifications occur on
#' the same read more or less often in one condition than in the other. Each
#' sample counts once, however many gene copies a tRNA has.
#'
#' @section How it works:
#' The function averages the log odds ratios of a tRNA's gene copies within each
#' sample, which gives one value per sample. It then compares the conditions
#' with a moderated t-test from limma, as [test_charging_diffs()] does, and
#' adjusts the p-values across all tested pairs.
#'
#' A pair is tested only if it has at least `min_obs` reads in every sample. For
#' a tRNA with several gene copies, this applies to each copy. A message says
#' how many were left out, and why.
#'
#' @section Input:
#' Use the pipeline's unfiltered `{sample}.odds_ratios.tsv.gz` files, which you
#' can load with `read_pipeline_results(types = "odds_ratios_unfiltered")`. The
#' `odds_ratios_filtered` files leave out a pair from each sample in which its
#' link is weak, so a pair that disappears in one condition can't be tested.
#' The function warns when the table looks filtered.
#'
#' @param odds_data A tibble of odds ratio data for all samples, from
#'   [read_odds_ratios_multi()] or [read_pipeline_results()], with an added
#'   condition column. Must contain `ref`, `sample_id`, `pos1`, `pos2`,
#'   `log_odds_ratio`, `total_obs`, and the column named by `condition_col`.
#' @param condition_col Column name (string) for condition labels. Default
#'   `"condition"`.
#' @param numerator Value of `condition_col` for the numerator condition.
#' @param denominator Value of `condition_col` for the denominator condition.
#' @param pair_col Column name (string) that says which samples were collected
#'   as a pair, for example two halves of one culture. Each pair of samples
#'   needs one sample per condition. Default `NULL` treats all samples as
#'   independent.
#' @param min_obs Minimum reads covering both positions in every sample. Default
#'   `100`.
#' @param pattern Regular expression for the part of `ref` that tells gene
#'   copies apart. Default `"-\\d+-\\d+$"`, so `tRNA-Ala-AGC-1-1` and
#'   `tRNA-Ala-AGC-2-1` are averaged as `tRNA-Ala-AGC`.
#' @param alpha Largest adjusted p-value called significant. Default `0.05`.
#'
#' @return A tibble with one row per tRNA and pair of positions, sorted by
#'   p-value:
#' \describe{
#'   \item{isodecoder}{tRNA name without its gene copy numbers.}
#'   \item{pos1, pos2}{The two positions.}
#'   \item{mean_log_or_num, mean_log_or_den}{Mean log odds ratio in the
#'     `numerator` and `denominator` condition.}
#'   \item{log_ror}{Change in log odds ratio. Above 0, the two modifications
#'     occur together more often in the `numerator` condition.}
#'   \item{ror}{The same value as `log_ror`, under the name that
#'     [prepare_rewiring_matrix()] uses.}
#'   \item{ci_lower, ci_upper}{95% confidence interval of the change.}
#'   \item{p_value, p_adj}{P-value and Benjamini-Hochberg adjusted p-value.}
#'   \item{significant}{Whether `p_adj` is below `alpha`.}
#'   \item{n_samples_num, n_samples_den}{Number of samples in each condition.}
#'   \item{n_copies}{Number of gene copies averaged within each sample.}
#' }
#'
#' @export
#'
#' @examplesIf requireNamespace("limma", quietly = TRUE)
#' # Made-up data: 20 pairs in 3 control and 3 treated samples
#' set.seed(1)
#' odds_data <- tidyr::expand_grid(
#'   ref = "tRNA-Ala-AGC-1-1",
#'   pos1 = 1:20,
#'   pos2 = 34,
#'   sample_id = c("ctl-1", "ctl-2", "ctl-3", "trt-1", "trt-2", "trt-3")
#' )
#' odds_data$condition <- sub("-.*", "", odds_data$sample_id)
#' odds_data$log_odds_ratio <- rnorm(120, sd = 0.2) +
#'   ifelse(odds_data$pos1 == 1 & odds_data$condition == "trt", 2, 0)
#' odds_data$total_obs <- 500
#' test_odds_ratio_diffs(odds_data, numerator = "trt", denominator = "ctl")
test_odds_ratio_diffs <- function(
  odds_data,
  condition_col = "condition",
  numerator,
  denominator,
  pair_col = NULL,
  min_obs = 100,
  pattern = "-\\d+-\\d+$",
  alpha = 0.05
) {
  check_installed("limma", reason = "to test changes in odds ratios.")

  key <- c("ref", "pos1", "pos2")
  needed <- c(
    key,
    "sample_id",
    "log_odds_ratio",
    "total_obs",
    condition_col,
    pair_col
  )
  missing_cols <- setdiff(needed, names(odds_data))
  if (length(missing_cols) > 0) {
    cli_abort("Column{?s} {.val {missing_cols}} not found in {.arg odds_data}.")
  }

  kept <- odds_data |>
    dplyr::filter(.data[[condition_col]] %in% c(numerator, denominator))
  samples <- check_test_samples(
    kept,
    condition_col,
    numerator,
    denominator,
    pair_col
  )
  if (anyDuplicated(kept[c(key, "sample_id")]) > 0) {
    cli_abort(
      "{.arg odds_data} must have one row per tRNA, pair of positions and
        sample."
    )
  }
  warn_filtered_pairs(kept)

  complete <- keep_complete_pairs(kept, nrow(samples), min_obs)

  # One value per sample: gene copies are averaged, not counted as samples
  by_sample <- complete |>
    dplyr::mutate(isodecoder = stringr::str_replace(.data$ref, pattern, "")) |>
    dplyr::summarise(
      log_or = mean(.data$log_odds_ratio),
      n_copies = dplyr::n(),
      .by = c("isodecoder", "pos1", "pos2", "sample_id")
    ) |>
    tidyr::pivot_wider(names_from = "sample_id", values_from = "log_or")
  if (nrow(by_sample) < 3) {
    cli_abort(
      c(
        "At least 3 pairs of positions need {min_obs} reads in every sample.",
        "x" = "{nrow(by_sample)} pair{?s} {?has/have} enough reads."
      )
    )
  }
  log_or <- as.matrix(by_sample[samples$sample_id])

  is_numerator <- samples$condition == numerator
  fit <- fit_change(log_or, change_design(samples, numerator, pair_col))

  by_sample |>
    dplyr::transmute(
      isodecoder = .data$isodecoder,
      pos1 = .data$pos1,
      pos2 = .data$pos2,
      mean_log_or_num = unname(rowMeans(log_or[, is_numerator])),
      mean_log_or_den = unname(rowMeans(log_or[, !is_numerator])),
      log_ror = fit$change,
      ror = fit$change,
      ci_lower = fit$low,
      ci_upper = fit$high,
      p_value = fit$pvalue,
      p_adj = fit$padj,
      significant = .data$p_adj < alpha,
      n_samples_num = sum(is_numerator),
      n_samples_den = sum(!is_numerator),
      n_copies = .data$n_copies
    ) |>
    dplyr::arrange(.data$p_value) |>
    record_source(
      list(
        . = new_entry(
          find_entry(odds_data)$type,
          compared = paste(numerator, "-", denominator)
        )
      ),
      filters = paste(
        "Kept: pairs with at least",
        min_obs,
        "reads in every sample"
      ),
      from = odds_data
    )
}

# An unfiltered table always has some pairs with no clear link
warn_filtered_pairs <- function(data, call = rlang::caller_env()) {
  p_col <- intersect(c("p_adjusted", "p_value"), names(data))[1]
  if (is.na(p_col) || !isTRUE(max(data[[p_col]]) < 0.05)) {
    return(invisible())
  }
  cli_warn(
    c(
      "{.arg odds_data} looks filtered: every {.field {p_col}} is below 0.05.",
      "x" = "Pairs whose link is weak in some samples are missing, so the
        results are incomplete and the changes can be biased.",
      "i" = "Load the unfiltered files with
        {.code read_pipeline_results(types = \"odds_ratios_unfiltered\")}."
    ),
    call = call
  )
}

# Keep each tRNA and pair that can be used in every sample, so that all samples
# are averaged over the same gene copies
keep_complete_pairs <- function(data, n_samples, min_obs) {
  checked <- data |>
    dplyr::mutate(
      n_present = dplyr::n(),
      any_infinite = any(!is.finite(.data$log_odds_ratio)),
      enough = all(!is.na(.data$total_obs) & .data$total_obs >= min_obs),
      .by = c("ref", "pos1", "pos2")
    ) |>
    dplyr::mutate(
      why = dplyr::case_when(
        .data$n_present < n_samples ~ "absent",
        !.data$enough ~ "few_reads",
        .data$any_infinite ~ "infinite",
        .default = "kept"
      )
    )

  pairs <- dplyr::distinct(
    checked,
    .data$ref,
    .data$pos1,
    .data$pos2,
    .data$why
  )
  n <- table(factor(pairs$why, c("absent", "few_reads", "infinite", "kept")))
  total <- nrow(pairs)
  left_out <- total - n[["kept"]]
  if (left_out > 0) {
    bullets <- c(
      if (n[["absent"]] > 0) {
        "{n[['absent']]} not listed in every sample"
      },
      if (n[["few_reads"]] > 0) {
        "{n[['few_reads']]} with fewer than {min_obs} reads in at least one
          sample"
      },
      if (n[["infinite"]] > 0) {
        "{n[['infinite']]} with a missing or infinite log odds ratio"
      }
    )
    cli_inform(c(
      "!" = "Left out {left_out} of {total} pair{?s} of positions:",
      stats::setNames(bullets, rep("*", length(bullets)))
    ))
  }

  dplyr::filter(checked, .data$why == "kept")
}

#' Compute relative odds ratio at isodecoder level.
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' This function is deprecated and will be removed in a future release, because
#' its p-values are wrong: it counts gene copies as replicates and uses the
#' standard deviation as the standard error. Use [test_odds_ratio_diffs()]
#' instead, and rerun earlier results.
#'
#' Compare isodecoder-level odds ratios between two conditions by
#' computing the relative odds ratio (ROR) with z-score significance
#' testing.
#'
#' @param data_num A tibble of isodecoder-aggregated odds ratios for
#'   the numerator condition (from [aggregate_or_isodecoder()]).
#' @param data_den A tibble of isodecoder-aggregated odds ratios for
#'   the denominator condition.
#' @param ror_cap Maximum absolute value for the ROR. Values beyond
#'   this are capped. Default `10`.
#' @param p_method Method for p-value adjustment, passed to
#'   [stats::p.adjust()]. Default `"BH"`.
#' @param alpha Significance level for the `significant` column.
#'   Default `0.05`.
#'
#' @return A tibble with columns: `isodecoder`, `pos1`, `pos2`,
#'   `mean_log_or_num`, `mean_log_or_den`, `se_num`, `se_den`, `ror`,
#'   `log_ror`, `ror_se`, `z_score`, `p_value`, `p_adj`, `ci_lower`,
#'   `ci_upper`, and `significant`. `ror` is already a difference of log
#'   odds ratios; `log_ror` holds the same value under the name that
#'   [plot_chord_ror()] uses.
#'
#' @export
#'
#' @examples
#' num <- tibble::tibble(
#'   isodecoder = rep("tRNA-Ala-AGC", 2),
#'   pos1 = c(20, 34), pos2 = c(34, 58),
#'   mean_or = c(3.0, 1.5), mean_log_or = c(1.1, 0.4),
#'   sd_log_or = c(0.2, 0.3), min_pval = c(0.001, 0.01),
#'   total_reads = c(500, 300), n_copies = c(2, 2)
#' )
#' den <- tibble::tibble(
#'   isodecoder = rep("tRNA-Ala-AGC", 2),
#'   pos1 = c(20, 34), pos2 = c(34, 58),
#'   mean_or = c(1.5, 1.2), mean_log_or = c(0.4, 0.18),
#'   sd_log_or = c(0.15, 0.25), min_pval = c(0.01, 0.05),
#'   total_reads = c(400, 250), n_copies = c(2, 2)
#' )
#' compute_ror_isodecoder(num, den)
compute_ror_isodecoder <- function(
  data_num,
  data_den,
  ror_cap = 10,
  p_method = "BH",
  alpha = 0.05
) {
  lifecycle::deprecate_warn(
    "0.4.0",
    "compute_ror_isodecoder()",
    "test_odds_ratio_diffs()"
  )
  joined <- dplyr::inner_join(
    dplyr::select(
      data_num,
      "isodecoder",
      "pos1",
      "pos2",
      "mean_log_or_num" = "mean_log_or",
      "se_num" = "sd_log_or"
    ),
    dplyr::select(
      data_den,
      "isodecoder",
      "pos1",
      "pos2",
      "mean_log_or_den" = "mean_log_or",
      "se_den" = "sd_log_or"
    ),
    by = c("isodecoder", "pos1", "pos2")
  )

  compared <- c(find_entry(data_num)$compared, find_entry(data_den)$compared)
  compared <- if (length(compared) == 2) paste(compared, collapse = " - ")

  joined |>
    dplyr::mutate(
      ror = .data$mean_log_or_num - .data$mean_log_or_den,
      ror = dplyr::case_when(
        .data$ror > ror_cap ~ ror_cap,
        .data$ror < -ror_cap ~ -ror_cap,
        .default = .data$ror
      ),
      log_ror = .data$ror,
      ror_se = sqrt(.data$se_num^2 + .data$se_den^2),
      z_score = .data$ror / .data$ror_se,
      p_value = 2 * stats::pnorm(-abs(.data$z_score)),
      p_adj = stats::p.adjust(.data$p_value, method = p_method),
      ci_lower = .data$ror - 1.96 * .data$ror_se,
      ci_upper = .data$ror + 1.96 * .data$ror_se,
      significant = .data$p_adj < alpha
    ) |>
    record_source(
      list(
        . = new_entry(find_entry(data_num)$type, compared = compared)
      ),
      from = data_num
    )
}

#' Compute ratio of odds ratios between conditions.
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' This function is deprecated and will be removed in a future release.
#' Use [test_odds_ratio_diffs()] instead. It keeps tRNAs apart, while
#' `compute_ror()` averages the same position pair across tRNAs.
#'
#' Compare modification co-occurrence between two conditions by computing
#' the ratio of odds ratios (ROR). Replicates within each condition are
#' aggregated using the specified function.
#'
#' @param odds_data A combined tibble of odds ratio data with a `condition`
#'   column (or column specified by `condition_col`) and `sample_id`.
#' @param condition_col Column name (string) for condition labels.
#'   Default `"condition"`.
#' @param numerator Value of `condition_col` for the numerator condition.
#' @param denominator Value of `condition_col` for the denominator condition.
#' @param min_obs Minimum `total_obs` for a pair to be included.
#'   Default `100`.
#' @param agg_fun Function to aggregate replicate log odds ratios.
#'   Default `mean`.
#'
#' @return A tibble with columns: `pos1`, `pos2`, `or_numerator`,
#'   `or_denominator`, `ror`, and `log_ror`. `or_numerator` and
#'   `or_denominator` are mean log odds ratios.
#'
#' @export
#'
#' @examples
#' results <- read_pipeline_results(
#'   clover_example("ecoli/config.yaml"),
#'   types = "odds_ratios"
#' )
#' or_data <- results$odds_ratios
#' or_data$condition <- ifelse(
#'   grepl("ctl", or_data$sample_id), "ctl", "inf"
#' )
#' compute_ror(or_data, numerator = "inf", denominator = "ctl")
compute_ror <- function(
  odds_data,
  condition_col = "condition",
  numerator,
  denominator,
  min_obs = 100,
  agg_fun = mean
) {
  lifecycle::deprecate_warn(
    "0.3.0",
    "compute_ror()",
    "test_odds_ratio_diffs()"
  )
  # Filter by minimum observations
  filtered <- odds_data |>
    dplyr::filter(.data$total_obs >= min_obs)

  # Aggregate replicates within each condition
  agg <- filtered |>
    dplyr::group_by(
      .data[[condition_col]],
      .data$pos1,
      .data$pos2
    ) |>
    dplyr::summarise(
      mean_log_or = agg_fun(.data$log_odds_ratio),
      .groups = "drop"
    )

  # Separate numerator and denominator
  num <- agg |>
    dplyr::filter(.data[[condition_col]] == numerator) |>
    dplyr::select("pos1", "pos2", "or_numerator" = "mean_log_or")

  denom <- agg |>
    dplyr::filter(.data[[condition_col]] == denominator) |>
    dplyr::select("pos1", "pos2", "or_denominator" = "mean_log_or")

  # Join and compute ROR
  dplyr::inner_join(num, denom, by = c("pos1", "pos2")) |>
    dplyr::mutate(
      log_ror = .data$or_numerator - .data$or_denominator,
      ror = exp(.data$log_ror)
    ) |>
    record_source(
      list(
        . = new_entry(
          find_entry(odds_data)$type,
          compared = paste(numerator, "-", denominator)
        )
      ),
      from = odds_data
    )
}

#' Compute pairwise modification co-occurrence odds ratios.
#'
#' Given a modkit `mod_calls.tsv.gz` file, build a per-read binary
#' modification matrix for each tRNA and compute Fisher's exact test
#' for each pair of positions. This is computationally expensive for
#' full datasets; use the `refs` parameter to restrict to specific
#' tRNAs.
#'
#' @param mod_calls_path Path to a `{sample}.mod_calls.tsv.gz` file
#'   from modkit.
#' @param refs Optional character vector of reference names to
#'   include. If `NULL`, all references are processed.
#' @param min_reads Minimum number of reads required for a tRNA to be
#'   included. Default `10`.
#'
#' @return A tibble with columns: `ref`, `pos1`, `pos2`,
#'   `odds_ratio`, `log_odds_ratio`, `p_value`, `total_obs`.
#'
#' @export
#'
#' @examples
#' path <- clover_example("ecoli/mod_calls.tsv.gz")
#' compute_odds_ratios(path)
compute_odds_ratios <- function(mod_calls_path, refs = NULL, min_reads = 10) {
  mc <- read_mod_calls(mod_calls_path) |>
    dplyr::filter(.data$within_alignment == TRUE)

  if (!is.null(refs)) {
    mc <- mc |> dplyr::filter(.data$chrom %in% refs)
  }

  all_refs <- unique(mc$chrom)
  results <- list()

  for (r in all_refs) {
    ref_data <- mc |> dplyr::filter(.data$chrom == r)

    # Build read x position binary matrix (modified = call_code != "-")
    mat_data <- ref_data |>
      dplyr::mutate(modified = as.integer(.data$call_code != "-")) |>
      dplyr::select("read_id", "ref_position", "modified") |>
      dplyr::group_by(.data$read_id, .data$ref_position) |>
      dplyr::summarize(modified = max(.data$modified), .groups = "drop") |>
      tidyr::pivot_wider(
        names_from = "ref_position",
        values_from = "modified",
        values_fill = 0L
      )

    if (nrow(mat_data) < min_reads) {
      next
    }

    pos_cols <- setdiff(names(mat_data), "read_id")
    if (length(pos_cols) < 2) {
      next
    }

    # Compute Fisher's test for each pair via C++
    int_mat <- as.matrix(mat_data[, pos_cols, drop = FALSE])
    storage.mode(int_mat) <- "integer"

    pair_results <- pairwise_fisher_exact(int_mat)

    if (nrow(pair_results) > 0) {
      results[[length(results) + 1]] <- tibble::tibble(
        ref = r,
        pos1 = pos_cols[pair_results$pos1],
        pos2 = pos_cols[pair_results$pos2],
        odds_ratio = pair_results$odds_ratio,
        log_odds_ratio = pair_results$log_odds_ratio,
        p_value = pair_results$p_value,
        total_obs = pair_results$total_obs
      )
    }
  }

  dplyr::bind_rows(results) |>
    record_source(list(. = new_entry("modification calls")))
}
