#' Perform Principal Component Analysis (PCA)
#'
#' Performs PCA on sample abundances, with proteins or other features as rows
#' and samples as columns in the input. Missing values are replaced with zeros,
#' then rows with zero variance are removed.
#'
#' @param df An \code{inputData} object, a data frame with numeric abundance
#'   columns, or a numeric matrix. For \code{inputData}, only mapped sample
#'   columns are used, in mapping order.
#' @param sample Optional vector of sample labels, with one label per abundance
#'   column. If omitted, uses group labels from \code{inputData} when available,
#'   or abundance column names.
#' @param scale Logical, whether to scale the data to unit variance (default: TRUE).
#' @param center Logical, whether to center the data to zero mean (default: TRUE).
#' @param group_col For \code{inputData}, the column in \code{sample_mapping}
#'   to use for group labels when \code{sample} is omitted. Defaults to
#'   \code{Group}, then \code{Condition}, if present.
#'
#' @return A list containing three elements:
#'   - [[1]]: data frame with PCA coordinates and a Sample label column.
#'     Sample IDs are the row names.
#'   - [[2]]: character string for x-axis label (PC1 with variance explained)
#'   - [[3]]: character string for y-axis label (PC2 with variance explained)
#'   The list also carries feature loadings, feature-score correlations,
#'   and retained annotations for \code{plotLoading()}.
#'
#' @export
#'
#' @examples
#' abundance <- data.frame(s1 = c(4, 8, 1), s2 = c(5, 7, 3),
#'                         s3 = c(9, 6, 4), s4 = c(8, 4, 5))
#' sample_names <- c("Control_1", "Control_2", "Treatment_1", "Treatment_2")
#' performPCA(abundance, sample = sample_names)
#'
#' mapping <- data.frame(Sample = names(abundance), Condition = rep(c("Control", "Treated"), each = 2))
#' data <- inputData(abundance, mapping, character(0))
#' performPCA(data)
performPCA <- function(df, sample = NULL, scale = TRUE, center = TRUE, group_col = NULL) {
  abundance <- ordination_abundances(df)
  if (inherits(df, "inputData")) {
    if (is.null(sample)) {
      sample <- input_data_sample_groups(df, names(abundance), group_col)
    }
  } else if (!is.null(group_col)) {
    stop("`group_col` requires an inputData object.")
  }

  if (ncol(abundance) < 2L) {
    stop("PCA requires at least two abundance sample columns.")
  }
  if (is.null(sample)) {
    sample <- names(abundance)
  }
  if (length(sample) != ncol(abundance)) {
    stop("`sample` must contain one label per abundance column.")
  }

  values <- as_abundance_matrix(abundance)
  values[is.na(values)] <- 0
  variable <- apply(values, 1L, stats::var) > 0
  if (!any(variable)) {
    stop("PCA requires at least one feature with nonzero variance.")
  }

  features <- t(values[variable, , drop = FALSE])
  pca <- stats::prcomp(features, scale. = scale, center = center)
  pca_result_df <- as.data.frame(pca$x)
  pca_result_df$Sample <- sample
  variance_explained <- pca$sdev^2 / sum(pca$sdev^2)
  xlabel <- paste0("Principal Component 1", " (", round(variance_explained[1] * 100, 2), "%)")
  ylabel <- paste0("Principal Component 2", " (", round(variance_explained[2] * 100, 2), "%)")
  feature_info <- if (inherits(df, "inputData")) df$character_df else if (is.data.frame(df)) {
    df[setdiff(names(df), names(abundance))]
  }
  if (!is.null(feature_info) && ncol(feature_info) > 0L) {
    feature_info <- feature_info[variable, , drop = FALSE]
  } else {
    feature_info <- NULL
  }
  score_sd <- matrixStats::colSds(pca$x)
  usable <- score_sd > max(score_sd) * sqrt(.Machine$double.eps)
  correlations <- pca$rotation
  correlations[] <- NA_real_
  if (any(usable)) {
    correlations[, usable] <- stats::cor(features, pca$x[, usable, drop = FALSE])
  }
  structure(list(pca_result_df, xlabel, ylabel), loadings = pca$rotation,
            feature_correlations = correlations, variance_explained = variance_explained,
            feature_rows = which(variable), feature_info = feature_info)
}

ordination_abundances <- function(df) {
  if (inherits(df, "inputData")) {
    return(df$numeric_df)
  }
  if (is.matrix(df)) {
    df <- as.data.frame(df)
  }
  if (!is.data.frame(df)) {
    stop("Supply an inputData object, data frame, or numeric matrix.")
  }
  df[vapply(df, is.numeric, logical(1))]
}
