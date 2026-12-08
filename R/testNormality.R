#' Test Normality of Data Distribution
#'
#' Runs a Shapiro-Wilk test for each row (e.g., protein or gene) within each
#' cohort. Helps decide whether to use parametric (t-test, ANOVA) or
#' non-parametric (Mann-Whitney, Kruskal-Wallis) statistical tests. Provides a
#' recommendation based on the proportion of rows passing the normality test.
#'
#' @param ... Data frames, each containing data for one cohort, or one
#'   \code{inputData} object. Cohort data frames must have the same number of rows.
#' @param alpha Numeric, significance level for normality test (default: 0.05).
#'   Rows with Shapiro-Wilk p-value > alpha are considered normally distributed.
#' @param threshold Numeric, proportion of rows that must pass normality to recommend
#'   parametric tests (default 0.8).
#' @param group_col For an \code{inputData} object, the name of a grouping column
#'   in \code{sample_mapping}. Defaults to \code{Group}, then \code{Condition}
#'   if available. Specify \code{group_col} if the grouping column has another name.
#'
#' @return Invisibly returns a list containing:
#'   - group_results: detailed statistics for each group (total_rows, valid_tests,
#'     normal_count, non_normal_count, normal_proportion, pvalues)
#'   - overall_normal_proportion: mean proportion of normal rows across all groups
#'   - recommendation: "PARAMETRIC", "NON-PARAMETRIC", or "UNDETERMINED" when no
#'     rows could be tested
#'   - alpha: the significance level used
#'   - threshold: the threshold used for recommendation
#'
#' @export
#'
#' @examples
#' # Test normality for two groups
#' testNormality(control_data, treatment_data)
#'
#' # Test with custom threshold
#' testNormality(control_data, treatment_data, alpha = 0.01, threshold = 0.9)
testNormality <- function(..., alpha = 0.05, threshold = 0.8, group_col = NULL) {
  df_list <- list(...)
  if (!length(df_list)) {
    stop("Supply cohort data frames or one inputData object.")
  }
  if (length(df_list) == 1L && inherits(df_list[[1L]], "inputData")) {
    data <- df_list[[1L]]
    samples <- data$numeric_df
    groups <- input_data_sample_groups(data, names(samples), group_col)
    if (is.null(groups)) {
      stop("To test normality by group, supply a 'Group' or 'Condition' column in sample_mapping, ",
           "or set `group_col`.")
    }
    sample_columns <- split(names(samples), factor(groups, levels = unique(groups)))
    df_list <- lapply(sample_columns, function(columns) samples[, columns, drop = FALSE])
  } else {
    if (!is.null(group_col)) {
      stop("`group_col` requires a single inputData object.")
    }
    names(df_list) <- as.character(as.list(substitute(list(...)))[-1L])
  }
  validate_cohorts(df_list)

  group_names <- names(df_list)
  n_groups <- length(df_list)
  n_rows <- nrow(df_list[[1]])

  # Store results for each group
  group_results <- list()

  for (g in seq_len(n_groups)) {
    df <- df_list[[g]]
    shapiro_pvalues <- numeric(n_rows)

    for (i in seq_len(n_rows)) {
      values <- as.numeric(df[i, ])
      values <- values[!is.na(values)]

      # Shapiro-Wilk requires 3-5000 observations
      if (length(values) >= 3 && length(values) <= 5000) {
        test_result <- tryCatch(
          shapiro.test(values),
          error = function(e) list(p.value = NA)
        )
        shapiro_pvalues[i] <- test_result$p.value
      } else {
        shapiro_pvalues[i] <- NA
      }
    }

    # Calculate statistics
    valid_tests <- sum(!is.na(shapiro_pvalues))
    normal_count <- sum(shapiro_pvalues > alpha, na.rm = TRUE)
    normal_proportion <- if (valid_tests > 0L) normal_count / valid_tests else NA_real_

    group_results[[group_names[g]]] <- list(
      total_rows = n_rows,
      valid_tests = valid_tests,
      normal_count = normal_count,
      non_normal_count = valid_tests - normal_count,
      normal_proportion = normal_proportion,
      pvalues = shapiro_pvalues
    )
  }

  # Calculate overall statistics
  all_normal_props <- sapply(group_results, function(x) x$normal_proportion)
  has_valid_tests <- any(!is.na(all_normal_props))
  overall_normal_prop <- if (has_valid_tests) mean(all_normal_props, na.rm = TRUE) else NA_real_

  # Generate recommendation
  if (!has_valid_tests) {
    recommendation <- "UNDETERMINED"
    rec_message <- "No rows had a valid Shapiro-Wilk test."
  } else if (overall_normal_prop >= threshold) {
    recommendation <- "PARAMETRIC"
    rec_message <- paste0(
      "Recommendation: Use PARAMETRIC tests (t-test, ANOVA)\n",
      sprintf("%.1f%% of rows pass normality test (threshold: %.0f%%)",
              overall_normal_prop * 100, threshold * 100)
    )
  } else {
    recommendation <- "NON-PARAMETRIC"
    rec_message <- paste0(
      "Recommendation: Use NON-PARAMETRIC tests (Mann-Whitney, Kruskal-Wallis)\n",
      sprintf("Only %.1f%% of rows pass normality test (threshold: %.0f%%)",
              overall_normal_prop * 100, threshold * 100)
    )
  }

  # Print summary
  message("\n===== Normality Test Summary =====\n")
  for (name in names(group_results)) {
    res <- group_results[[name]]
    message(sprintf("%s: %.1f%% normal (%d/%d rows)",
                    name, res$normal_proportion * 100,
                    res$normal_count, res$valid_tests))
  }
  if (has_valid_tests) {
    message(sprintf("\nOverall: %.1f%% of rows pass normality", overall_normal_prop * 100))
  }
  message(paste0("\n", rec_message, "\n"))

  # Return results invisibly
  invisible(list(
    group_results = group_results,
    overall_normal_proportion = overall_normal_prop,
    recommendation = recommendation,
    alpha = alpha,
    threshold = threshold
  ))
}
