#' Perform One-Way ANOVA on Multiple Cohorts
#'
#' Fits a one-way ANOVA for each feature across three to seven cohorts. Each
#' row needs at least three non-missing replicate values in every cohort.
#' Rows with insufficient replicates receive p-values of 1 and fold changes of 0.
#'
#' @param ... Numeric data frames or matrices, one per cohort, or a single
#'   named list of cohorts. Rows must represent the same features in the same
#'   order. Columns are replicates. Name the arguments to set cohort names.
#'   Unnamed cohort arguments use the supplied variable names or expressions.
#' @param comparisons `"all"` (default) for all Tukey HSD comparisons, a list
#'   of two-name vectors for selected pairs, or `NULL` to run ANOVA alone.
#'   For one pair you can also supply a single two-name vector. Tukey p-values
#'   are adjusted across all fitted cohorts. Pairs can be requested in either
#'   order. Output names and fold-change directions follow the input cohort
#'   order.
#'   When `contrasts` is supplied, Tukey columns are added only if
#'   `comparisons` is also supplied.
#' @param log_scale Logical. For log2 input (default), fold change and log2
#'   fold change are both the second cohort mean minus the first. For linear
#'   input, fold change is the second mean divided by the first, and log2 fold
#'   change is the log2 of that ratio. With linear input, contrast log2 fold
#'   changes apply the contrast weights to the log2 cohort means. Cohort
#'   means with nonzero weights must be positive to calculate this effect.
#' @param contrasts `"all"`, a character vector of expressions, or a list of
#'   two-name vectors, using the same syntax and labels as [performLIMMA()].
#'   If omitted, test the pairs selected by `comparisons`.
#' @param protein_info Optional vector or data frame with one value or row per
#'   protein in cohort row order, as in [performLIMMA()].
#' @return A list with `data`, `cohort_columns`, `contrasts`, and `pvalue_df`,
#'   as in [performLIMMA()]. `data` also contains `anova_pvalue` and any
#'   requested Tukey columns `tukey_pvalue_X_Y`, `foldchange_X_Y`, and
#'   `log2fc_X_Y`. Each contrast uses a two-sided t test with the pooled ANOVA
#'   residual variance on the input scale. Contrast p-values are adjusted
#'   across proteins with Benjamini-Hochberg. `pvalue_df` contains adjusted
#'   pairwise contrast p-values for [makeBoxplot()].
#' @md
#' @export
#' @examples
#' control <- data.frame(c1 = 1, c2 = 2, c3 = 4)
#' treated <- data.frame(t1 = 3, t2 = 5, t3 = 6)
#' placebo <- data.frame(p1 = 2, p2 = 2, p3 = 3)
#' result <- performANOVA(control, treated, placebo,
#'                        contrasts = c("treated-control", pooled = "(treated+placebo)/2-control"))
#' result$data
performANOVA <- function(..., comparisons = "all", log_scale = TRUE,
                         contrasts = "all", protein_info = NULL) {
  cohorts <- resolve_cohort_arguments(list(...), as.list(substitute(list(...)))[-1L])
  n_groups <- length(cohorts)
  if (n_groups < 3L || n_groups > 7L) {
    stop("performANOVA requires 3 to 7 cohorts")
  }
  validate_cohorts(cohorts)
  group_names <- names(cohorts)
  use_comparisons <- missing(contrasts)
  if (!use_comparisons && missing(comparisons)) {
    comparisons <- NULL
  }
  pairs <- select_anova_pairs(group_names, comparisons)
  pair_names <- paste(group_names[pairs[1L, ]], group_names[pairs[2L, ]], sep = "_")
  if (ncol(pairs) && anyDuplicated(pair_names)) {
    stop("Cohort names produce ambiguous comparison columns")
  }

  if (use_comparisons) {
    contrasts <- lapply(seq_len(ncol(pairs)), function(j) group_names[pairs[, j]])
  }
  weights <- if (length(contrasts) || !use_comparisons) {
    limma_contrast_weights(contrasts, group_names, make.names(group_names, unique = TRUE))
  } else {
    matrix(numeric(), nrow = n_groups, ncol = 0L)
  }

  fits <- fit_anova_rows(cohorts, pairs, min_replicates = 3L, min_groups = n_groups,
                         weights = weights)
  result <- bind_cohort_data(cohorts)
  data <- result$data
  data$anova_pvalue <- fits$pvalue

  for (j in seq_len(ncol(pairs))) {
    mean1 <- fits$means[, pairs[1L, j]]
    mean2 <- fits$means[, pairs[2L, j]]
    if (isTRUE(log_scale)) {
      foldchange <- log2fc <- mean2 - mean1
    } else {
      mean1[mean1 == 0 & !is.na(mean1)] <- NA_real_
      foldchange <- mean2 / mean1
      log2fc <- rep(NA_real_, length(foldchange))
      positive <- !is.na(foldchange) & foldchange > 0
      log2fc[positive] <- log2(foldchange[positive])
    }
    tukey <- fits$tukey[, j]
    tukey[!fits$tested] <- 1
    foldchange[!fits$tested] <- 0
    log2fc[!fits$tested] <- 0
    data[[paste0("tukey_pvalue_", pair_names[j])]] <- tukey
    data[[paste0("foldchange_", pair_names[j])]] <- foldchange
    data[[paste0("log2fc_", pair_names[j])]] <- log2fc
  }

  result$data <- data
  log2fc <- fits$estimates
  if (!isTRUE(log_scale) && ncol(weights)) {
    means <- fits$means[fits$tested, , drop = FALSE]
    means[!is.na(means) & means <= 0] <- NA_real_
    log_means <- log2(means)
    for (j in seq_len(ncol(weights))) {
      included <- weights[, j] != 0
      log2fc[fits$tested, j] <- log_means[, included, drop = FALSE] %*% weights[included, j]
    }
  }
  add_contrast_results(result, weights, log2fc, fits$raw_pvalues, protein_info)
}

resolve_cohort_arguments <- function(cohorts, expressions) {
  if (length(cohorts) == 1L && is.list(cohorts[[1L]]) &&
      !is.data.frame(cohorts[[1L]])) {
    return(cohorts[[1L]])
  }
  arg_names <- vapply(expressions, deparse1, character(1))
  explicit_names <- names(cohorts)
  if (!is.null(explicit_names)) {
    named <- nzchar(explicit_names)
    arg_names[named] <- explicit_names[named]
  }
  names(cohorts) <- arg_names
  cohorts
}

bind_cohort_data <- function(cohorts) {
  cohort_data <- lapply(cohorts, function(x) if (is.matrix(x)) as.data.frame(x) else x)
  data <- dplyr::bind_cols(unname(cohort_data))
  group_names <- names(cohorts)
  cohort_columns <- split(names(data), rep(group_names, lengths(cohort_data)), drop = TRUE)
  list(data = data, cohort_columns = cohort_columns[group_names])
}

validate_cohorts <- function(cohorts) {
  group_names <- names(cohorts)
  if (is.null(group_names) || anyNA(group_names) || any(!nzchar(group_names)) ||
      anyDuplicated(group_names)) {
    stop("Cohort names must be non-empty and unique")
  }
  if (!all(vapply(cohorts, function(x) is.data.frame(x) || is.matrix(x), logical(1)))) {
    stop("Each cohort must be a data frame or matrix")
  }
  if (length(unique(vapply(cohorts, nrow, integer(1)))) != 1L) {
    stop("All cohorts must have the same number of rows")
  }
  if (any(vapply(cohorts, ncol, integer(1)) == 0L)) {
    stop("Each cohort must have at least one replicate column")
  }
}

select_anova_pairs <- function(group_names, comparisons) {
  if (identical(comparisons, "all")) {
    return(utils::combn(seq_along(group_names), 2L))
  }
  if (is.null(comparisons) || identical(comparisons, list())) {
    return(matrix(integer(), nrow = 2L, ncol = 0L))
  }
  if (is.character(comparisons)) {
    comparisons <- list(comparisons)
  }
  if (!is.list(comparisons)) {
    stop('comparisons must be "all", NULL, or one or more pairs of cohort names')
  }
  pairs <- vapply(comparisons, function(pair) {
    if (!is.character(pair) || length(pair) != 2L || anyNA(pair) ||
        pair[1L] == pair[2L]) {
      stop("Each comparison must contain two distinct cohort names")
    }
    indices <- match(pair, group_names)
    if (anyNA(indices)) {
      stop("Unknown cohort in comparison ", paste(pair, collapse = " vs "),
           ". Available cohorts: ", paste(group_names, collapse = ", "))
    }
    sort(indices)
  }, integer(2L), USE.NAMES = FALSE)
  unique(pairs, MARGIN = 2L)
}

fit_anova_rows <- function(cohorts, pairs, min_replicates, min_groups,
                           weights = matrix(numeric(), nrow = length(cohorts), ncol = 0L)) {
  n_rows <- nrow(cohorts[[1L]])
  n_pairs <- ncol(pairs)
  n_contrasts <- ncol(weights)
  pvalue <- rep(1, n_rows)
  tested <- rep(FALSE, n_rows)
  tukey <- matrix(NA_real_, nrow = n_rows, ncol = n_pairs)
  means <- matrix(NA_real_, nrow = n_rows, ncol = length(cohorts))
  estimates <- matrix(0, nrow = n_rows, ncol = n_contrasts)
  raw_pvalues <- matrix(1, nrow = n_rows, ncol = n_contrasts)
  # Numeric factor levels keep contrasts unambiguous even for labels with hyphens.
  group <- factor(rep(seq_along(cohorts), vapply(cohorts, ncol, integer(1))))
  pair_keys <- if (n_pairs) {
    paste(pmax(pairs[1L, ], pairs[2L, ]), pmin(pairs[1L, ], pairs[2L, ]), sep = "-")
  }

  for (i in seq_len(n_rows)) {
    values <- lapply(cohorts, function(x) as.numeric(x[i, ]))
    if (n_pairs || n_contrasts) {
      means[i, ] <- vapply(values, mean, numeric(1), na.rm = TRUE)
    }
    counts <- vapply(values, function(x) sum(!is.na(x)), integer(1))
    if (sum(counts >= min_replicates) < min_groups) {
      next
    }

    intensity <- unlist(values, use.names = FALSE)
    fit <- tryCatch(stats::aov(intensity ~ group, na.action = stats::na.omit),
                    error = function(e) NULL)
    if (is.null(fit)) {
      next
    }
    pvalue[i] <- summary(fit)[[1L]][["Pr(>F)"]][1L]
    tested[i] <- !is.na(pvalue[i])
    if (tested[i] && n_contrasts) {
      estimate <- drop(means[i, , drop = FALSE] %*% weights)
      residual_df <- stats::df.residual(fit)
      mse <- stats::deviance(fit) / residual_df
      standard_error <- sqrt(mse * colSums(weights^2 / counts))
      statistic <- abs(estimate) / standard_error
      statistic[estimate == 0 & standard_error == 0] <- 0
      estimates[i, ] <- estimate
      raw_pvalues[i, ] <- 2 * stats::pt(statistic, df = residual_df, lower.tail = FALSE)
    }
    if (tested[i] && n_pairs) {
      contrasts <- tryCatch(stats::TukeyHSD(fit, "group")$group,
                            error = function(e) NULL)
      if (!is.null(contrasts)) {
        tukey[i, ] <- contrasts[match(pair_keys, rownames(contrasts)), "p adj"]
      }
    }
  }
  list(pvalue = pvalue, tested = tested, tukey = tukey, means = means,
       estimates = estimates, raw_pvalues = raw_pvalues)
}

#' Legacy Six-Cohort ANOVA
#'
#' Calls [performANOVA()] and returns the historical six-cohort data frame.
#' @param df1,df2,df3,df4,df5,df6 Data frames or matrices of replicate values,
#'   one per cohort.
#' @return A data frame with the original data, ANOVA and Tukey p-values, and
#'   fold changes.
#' @md
#' @export
performANOVA6 <- function(df1, df2, df3, df4, df5, df6) {
  groups <- paste0("Group", seq_len(6L))
  cohorts <- stats::setNames(list(df1, df2, df3, df4, df5, df6), groups)
  result <- performANOVA(cohorts)
  pairs <- utils::combn(seq_along(groups), 2L)
  suffixes <- paste(groups[pairs[1L, ]], groups[pairs[2L, ]], sep = "_")
  numbers <- paste0(pairs[1L, ], pairs[2L, ])
  tukey_names <- paste0("tukey_pvalue", numbers)
  fc_names <- paste0("foldchange", numbers)

  # Keep the column names emitted by the original six-cohort function.
  tukey_names[-1L] <- paste(tukey_names[-1L], "<-", tukey_names[-1L])
  fc_names[1L] <- paste(fc_names[1L], "<-", fc_names[1L])
  data <- result$data[, c(unlist(result$cohort_columns, use.names = FALSE),
                          "anova_pvalue"), drop = FALSE]
  data[tukey_names] <- result$data[paste0("tukey_pvalue_", suffixes)]
  data[fc_names] <- result$data[paste0("foldchange_", suffixes)]
  data
}

#' Legacy Row-Wise ANOVA and Tukey Comparisons
#'
#' Uses the same one-way ANOVA and Tukey calculation as [performANOVA()] with
#' the original comparison format and replicate requirements.
#' @param data_list Named list of cohort data frames or matrices with rows in
#'   the same order. Input values are assumed to be on a log2 scale.
#' @param comparisons_list Character vector of comparisons in the form
#'   `"Group1-Group2"`. Fold change is mean(Group1) minus mean(Group2).
#' @param feature_ids Optional vector of feature IDs, one per row.
#' @return A data frame with `_p.adj` and `_log2FC` for each requested pair
#'   and an optional `FeatureID` column.
#' @md
#' @export
perform_rowwise_anova_tukey_fc <- function(data_list, comparisons_list, feature_ids = NULL) {
  if (!is.list(data_list) || is.data.frame(data_list)) {
    stop("data_list must be a named list of data frames or matrices")
  }
  validate_cohorts(data_list)
  n_rows <- nrow(data_list[[1L]])
  if (!is.null(feature_ids) && length(feature_ids) != n_rows) {
    stop("feature_ids length must match the number of rows")
  }
  if (!is.character(comparisons_list) || anyNA(comparisons_list) ||
      !all(grepl("^[^-]+-[^-]+$", comparisons_list))) {
    stop("comparisons_list must contain strings in the format 'Group1-Group2'")
  }

  groups <- names(data_list)
  pairs <- matrix(match(unlist(strsplit(comparisons_list, "-", fixed = TRUE),
                                use.names = FALSE), groups), nrow = 2L)
  fits <- fit_anova_rows(data_list, pairs, min_replicates = 2L, min_groups = 2L)
  data <- data.frame(row.names = seq_len(n_rows))
  if (!is.null(feature_ids)) {
    data$FeatureID <- feature_ids
  }
  for (j in seq_along(comparisons_list)) {
    comparison <- comparisons_list[j]
    data[[paste0(comparison, "_p.adj")]] <- fits$tukey[, j]
    data[[paste0(comparison, "_log2FC")]] <-
      fits$means[, pairs[1L, j]] - fits$means[, pairs[2L, j]]
  }
  data
}
