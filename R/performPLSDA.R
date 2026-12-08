#' Fit Partial Least Squares Discriminant Analysis
#'
#' Fits a supervised PLS-DA model to sample abundances using group labels as
#' the response. Features with zero or undefined variance are removed. The
#' remaining missing values are handled by \code{mixOmics::plsda()}.
#'
#' @param df An \code{inputData} object, a data frame with numeric abundance
#'   columns, or a numeric matrix. Rows are features and columns are samples.
#'   For \code{inputData}, only mapped sample columns are used.
#' @param sample A vector of class labels, one per sample column. If omitted
#'   for \code{inputData}, labels come from \code{sample_mapping}.
#' @param ncomp Number of components to fit (default 2).
#' @param scale Logical. Scale features to unit variance before fitting
#'   (default TRUE). Features are always centered.
#' @param group_col For \code{inputData}, the grouping column in
#'   \code{sample_mapping} used when \code{sample} is omitted. Defaults to
#'   \code{Group}, then \code{Condition} if present.
#' @return A list containing \code{scores} (one row per sample with PLS
#'   coordinates and a \code{Sample} class label), \code{variance_explained}
#'   (proportion of abundance variance explained by each component), and
#'   \code{model} (the fitted mixOmics model).
#' @export
#' @examples
#' abundance <- data.frame(s1 = c(4, 8, 1), s2 = c(5, 7, 3), s3 = c(5, 6, 2),
#'                         s4 = c(9, 6, 4), s5 = c(8, 4, 5), s6 = c(7, 5, 4))
#' mapping <- data.frame(Sample = names(abundance), Group = rep(c("Control", "Treated"), each = 3))
#' data <- inputData(abundance, mapping, character(0))
#' result <- performPLSDA(data)
#' plotPLSDA(result)
performPLSDA <- function(df, sample = NULL, ncomp = 2L, scale = TRUE, group_col = NULL) {
  abundance <- ordination_abundances(df)
  if (inherits(df, "inputData")) {
    if (is.null(sample)) {
      sample <- input_data_sample_groups(df, names(abundance), group_col)
    }
  } else if (!is.null(group_col)) {
    stop("`group_col` requires an inputData object.")
  }

  if (is.null(sample)) {
    stop("PLS-DA requires class labels. Supply `sample` or a grouping column in `sample_mapping`.")
  }
  if (!is.atomic(sample) || !is.null(dim(sample)) || length(sample) != ncol(abundance) ||
      anyNA(sample) || any(!nzchar(trimws(as.character(sample))))) {
    stop("`sample` must contain one nonblank class label per abundance column.")
  }
  groups <- factor(sample)
  if (nlevels(groups) < 2L) {
    stop("PLS-DA requires at least two groups.")
  }
  if (!is.numeric(ncomp) || length(ncomp) != 1L || !is.finite(ncomp) ||
      ncomp < 1L || ncomp != floor(ncomp)) {
    stop("`ncomp` must be a positive whole number.")
  }
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) {
    stop("`scale` must be TRUE or FALSE.")
  }

  values <- as_abundance_matrix(abundance)
  variances <- matrixStats::rowVars(values, na.rm = TRUE)
  variable <- is.finite(variances) & variances > 0
  if (!any(variable)) {
    stop("PLS-DA requires at least one feature with nonzero variance.")
  }
  predictors <- t(values[variable, , drop = FALSE])
  if (any(rowSums(!is.na(predictors)) == 0L)) {
    stop("Each sample must have an observed abundance in at least one retained feature.")
  }
  max_components <- min(nrow(predictors) - 1L, ncol(predictors))
  if (ncomp > 1L && !anyNA(predictors)) {
    max_components <- min(max_components, qr(base::scale(predictors, scale = scale))$rank)
  }
  if (ncomp > max_components) {
    stop("`ncomp` must be at most ", max_components, " for these samples and features.")
  }

  model <- mixOmics::plsda(predictors, groups, ncomp = ncomp, scale = scale)
  scores <- as.data.frame(model$variates$X)
  components <- paste0("PLS", seq_len(ncol(scores)))
  names(scores) <- components
  scores$Sample <- groups
  variance_explained <- stats::setNames(model$prop_expl_var$X, components)
  list(scores = scores, variance_explained = variance_explained, model = model)
}
