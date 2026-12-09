#' Plot the Top PCA Feature Loadings
#'
#' Draws a correlation circle with one arrow per feature. The arrow coordinates
#' are the correlations of the feature with the two selected component scores.
#' Features are ranked by arrow length in the selected plane.
#'
#' @param data An \code{inputData} object, an abundance data frame or matrix,
#'   or a result from \code{performPCA()} that contains feature correlations.
#' @param id_col Exact name of the feature ID column in \code{character_df}
#'   for \code{inputData}, or in the annotations for a data frame or PCA result.
#'   Pass \code{NULL} to use feature row names. Missing IDs also use row names.
#' @param top_n Maximum number of features to show (default 10).
#' @param components Two distinct principal component numbers (defaults to 1 and 2).
#' @param scale Logical. Scale each feature in the PCA fit to unit variance
#'   when supplying data directly (default TRUE).
#' @param center Logical. Center the features in the PCA fit when supplying
#'   data directly (default TRUE). The circle requires orthogonal component scores.
#' @return A ggplot2 object containing the loading plot.
#' @export
#' @examples
#' abundance <- data.frame(Accession = c("P1", "P2", "P3"),
#'                         s1 = c(4, 8, 1), s2 = c(5, 7, 3),
#'                         s3 = c(9, 6, 4), s4 = c(8, 4, 5))
#' plotLoading(abundance, id_col = "Accession", top_n = 2)
plotLoading <- function(data, id_col, top_n = 10L, components = c(1L, 2L),
                        scale = TRUE, center = TRUE) {
  if (missing(id_col)) {
    stop("Supply `id_col` with a feature ID column name, or use `id_col = NULL` for row names.")
  }
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
      top_n < 1L || top_n != floor(top_n)) {
    stop("`top_n` must be a positive whole number.")
  }

  loadings <- attr(data, "feature_correlations", exact = TRUE)
  if (is.null(loadings) && !inherits(data, "inputData") && !is.data.frame(data) && !is.matrix(data)) {
    stop("Supply abundance data or rerun performPCA() to obtain feature correlations.")
  }
  annotations <- if (!is.null(loadings)) {
    attr(data, "feature_info", exact = TRUE)
  } else if (inherits(data, "inputData")) {
    data$character_df
  } else if (is.data.frame(data)) {
    data
  }
  if (!is.null(id_col) && (!is.character(id_col) || length(id_col) != 1L || is.na(id_col) ||
      sum(names(annotations) %in% id_col) != 1L)) {
    stop("`id_col` must name exactly one feature annotation column.")
  }
  ids <- if (!is.null(id_col)) annotations[[id_col]]
  if (!is.null(ids) && (!is.atomic(ids) || !is.null(dim(ids)))) {
    stop("`id_col` must contain one ID per feature.")
  }

  if (is.null(loadings)) {
    if (is.data.frame(data) && !is.null(id_col)) {
      data <- data[, names(data) != id_col, drop = FALSE]
    }
    data <- performPCA(data, scale = scale, center = center)
    loadings <- attr(data, "feature_correlations", exact = TRUE)
    ids <- ids[attr(data, "feature_rows", exact = TRUE)]
  }
  if (!is.numeric(components) || length(components) != 2L || any(!is.finite(components)) ||
      any(components != floor(components)) || any(components < 1L | components > ncol(loadings)) ||
      anyDuplicated(components)) {
    stop("`components` must select two distinct fitted principal components.")
  }

  coordinates <- loadings[, components, drop = FALSE]
  if (anyNA(coordinates)) {
    stop("Both selected components must have nonzero score variance to plot correlations.")
  }
  scores <- data[[1L]][, colnames(coordinates), drop = FALSE]
  if (abs(stats::cor(scores[[1L]], scores[[2L]])) > sqrt(.Machine$double.eps)) {
    stop("A loading circle requires orthogonal component scores. Fit PCA with `center = TRUE`.")
  }
  rows <- utils::head(order(rowSums(coordinates^2), decreasing = TRUE), min(top_n, nrow(coordinates)))
  row_ids <- rownames(loadings)
  if (is.null(row_ids)) {
    row_ids <- as.character(attr(data, "feature_rows", exact = TRUE))
  }
  labels <- if (is.null(ids)) row_ids[rows] else as.character(ids[rows])
  missing_labels <- is.na(labels) | !nzchar(trimws(labels))
  labels[missing_labels] <- row_ids[rows][missing_labels]
  plot_data <- data.frame(ID = labels, LoadingX = unname(coordinates[rows, 1L]),
                          LoadingY = unname(coordinates[rows, 2L]))
  angles <- seq(0, 2 * pi, length.out = 361L)
  circle <- data.frame(x = cos(angles), y = sin(angles))
  variance <- attr(data, "variance_explained", exact = TRUE)[components] * 100
  axis_labels <- sprintf("PC%d (%.1f%%)", components, variance)

  ggplot2::ggplot(plot_data, ggplot2::aes(x = LoadingX, y = LoadingY)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_path(data = circle, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       colour = "#A7BAD7", linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, y = 0, xend = LoadingX, yend = LoadingY),
                          arrow = grid::arrow(length = grid::unit(2, "mm")),
                          colour = "#245797", linewidth = 0.5) +
    ggrepel::geom_text_repel(ggplot2::aes(label = ID), seed = 1, max.overlaps = Inf, size = 3.5) +
    ggplot2::coord_fixed(xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1)) +
    ggplot2::labs(x = axis_labels[1L], y = axis_labels[2L], title = "PCA loadings") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}
