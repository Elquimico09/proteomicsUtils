#' Compare Protein Abundance by Missingness
#'
#' Plots the distribution of per-protein mean observed abundance for proteins
#' with and without missing values. Each protein contributes one mean, and
#' a kernel density curve is estimated separately for each group.
#'
#' @param data An \code{inputData} object or a data frame with one row per protein.
#' @param sample_cols Character vector of sample column names. Defaults to all
#'   mapped samples for \code{inputData} and all numeric columns for a data frame.
#'   Supply sample names explicitly if a data frame includes numeric annotations.
#' @param log_transform Logical. Applies \code{log2(x + 1)} to nonnegative
#'   abundances before calculating means by default. Set to \code{FALSE} for
#'   abundances that are already log-transformed.
#' @param adjust Positive multiplier for the density bandwidth (default 1).
#'   Larger values produce smoother curves.
#' @return A ggplot object.
#' @details
#' Non-finite values are treated as missing. Proteins with no observed values
#' are omitted and counted in the caption. A group with one protein is shown
#' as a tick mark at its observed mean. Run this plot before imputation. A shift
#' toward lower abundance for proteins with missing values is consistent with
#' abundance-dependent missingness. Establishing the missingness mechanism
#' requires additional evidence.
#' @export
#' @examples
#' abundance <- data.frame(s1 = c(10, 12, 3, NA), s2 = c(11, 14, NA, 4),
#'                         s3 = c(12, 13, 5, NA))
#' visualizeMissingDist(abundance)
visualizeMissingDist <- function(data, sample_cols = NULL, log_transform = TRUE, adjust = 1) {
  if (!is.numeric(adjust) || length(adjust) != 1L || !is.finite(adjust) || adjust <= 0) {
    stop("`adjust` must be a positive, finite number.")
  }
  abundance <- if (inherits(data, "inputData")) data$numeric_df else data
  if (!is.data.frame(abundance)) {
    stop("Supply an inputData object or a data frame with one row per protein.")
  }
  if (is.null(sample_cols)) {
    sample_cols <- names(abundance)[vapply(abundance, is.numeric, logical(1))]
  }
  if (!is.character(sample_cols) || !length(sample_cols) || anyDuplicated(sample_cols) ||
      !all(sample_cols %in% names(abundance)) ||
      any(sample_cols %in% names(abundance)[duplicated(names(abundance))])) {
    stop("Select at least one sample column using unique column names in the abundance data.")
  }

  samples <- abundance[, sample_cols, drop = FALSE]
  valid_columns <- vapply(samples, function(column) {
    (is.numeric(column) && !is.complex(column)) || (is.logical(column) && all(is.na(column)))
  }, logical(1))
  if (!all(valid_columns)) {
    stop("Sample columns must contain numeric abundances or missing values.")
  }

  values <- as.matrix(samples)
  observed <- is.finite(values)
  observed_counts <- rowSums(observed)
  keep <- observed_counts > 0L
  if (!any(keep)) {
    stop("No proteins have observed abundance values in the selected samples.")
  }
  values[!observed] <- NA_real_

  x_label <- "Mean observed abundance"
  if (log_transform) {
    if (any(values < 0, na.rm = TRUE)) {
      stop("`log_transform = TRUE` requires nonnegative abundances.")
    }
    values <- log2(values + 1)
    x_label <- "Mean observed log2(abundance + 1)"
  }

  group_labels <- c("Without missing values", "With missing values")
  missingness <- ifelse(observed_counts[keep] < ncol(values), group_labels[2L], group_labels[1L])
  plot_data <- data.frame(MeanAbundance = rowMeans(values[keep, , drop = FALSE], na.rm = TRUE),
                          Missingness = factor(missingness, levels = group_labels))
  group_sizes <- table(plot_data$Missingness)
  singleton <- group_sizes[missingness] == 1L
  omitted <- sum(!keep)
  notes <- c(if (omitted > 0L) sprintf("Proteins omitted because all values were missing: %d", omitted),
             if (any(singleton)) "Tick marks show groups with one protein.")
  caption <- if (length(notes)) paste(notes, collapse = "\n")

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = MeanAbundance, colour = Missingness)) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#0072B2", "#D55E00"), group_labels),
                                 aesthetics = c("colour", "fill")) +
    ggplot2::labs(x = x_label, y = "Density", colour = NULL, caption = caption) +
    ggprism::theme_prism(base_size = 14) +
    ggplot2::theme(legend.position = "top")

  if (any(!singleton)) {
    p <- p + ggplot2::geom_density(data = plot_data[!singleton, , drop = FALSE],
                                   ggplot2::aes(fill = Missingness), adjust = adjust,
                                   alpha = 0.2, linewidth = 0.8)
  }
  if (any(singleton)) {
    p <- p + ggplot2::geom_rug(data = plot_data[singleton, , drop = FALSE], sides = "b")
  }
  p
}
