#' Plot Principal Component Analysis (PCA) Results
#'
#' Plots PC1 against PC2, with points colored by sample group and axis labels
#' showing the variance explained. Fits PCA when given abundance data directly.
#'
#' @param pca_list An \code{inputData} object, an abundance data frame or matrix,
#'   or a result from \code{performPCA()}.
#' @param title Character, the title of the plot (default: "Principal Component Analysis").
#' @inheritParams performPCA
#' @details The \code{sample}, \code{scale}, \code{center}, and \code{group_col}
#'   arguments are used when fitting PCA from data.
#'
#' @return A ggplot2 object containing the PCA scatter plot.
#'
#' @export
#'
#' @examples
#' abundance <- data.frame(s1 = c(4, 8, 1), s2 = c(5, 7, 3),
#'                         s3 = c(9, 6, 4), s4 = c(8, 4, 5))
#' groups <- rep(c("Control", "Treated"), each = 2)
#' plotPCA(abundance, sample = groups)
#'
#' result <- performPCA(abundance, sample = groups)
#' plotPCA(result, title = "PCA of Protein Expression")
plotPCA <- function(pca_list, title = "Principal Component Analysis",
                    sample = NULL, scale = TRUE, center = TRUE, group_col = NULL) {
  if (inherits(pca_list, "inputData") || is.data.frame(pca_list) || is.matrix(pca_list)) {
    pca_list <- performPCA(pca_list, sample = sample, scale = scale, center = center,
                           group_col = group_col)
  }
  if (!is.list(pca_list) || length(pca_list) < 3L || !is.data.frame(pca_list[[1L]])) {
    stop("Supply abundance data or a result from performPCA().")
  }
  pca_df <- pca_list[[1]]
  if (!all(c("PC1", "PC2") %in% names(pca_df))) {
    stop("plotPCA() requires at least two principal components.")
  }
  plot_ordination_scores(pca_df, c("PC1", "PC2"), pca_list[2:3], title)
}

plot_ordination_scores <- function(scores, components, axis_labels, title) {
  plot <- ggplot(scores, aes(x = !!as.name(components[1L]), y = !!as.name(components[2L]),
                              fill = Sample, colour = Sample)) +
    ggplot2::geom_point(shape = 21, color = "black", size = 4) +
    ggprism::theme_prism(base_size = 14) +
    ggplot2::guides(y = ggplot2::guide_axis(minor.ticks = TRUE),
                    x = ggplot2::guide_axis(minor.ticks = TRUE)) +
    theme(legend.position = "bottom",
          legend.title = ggplot2::element_blank(),
          legend.text = element_text(size = 14, face = "bold"),
          axis.title.y = element_text(size = 16, face = "bold"),
          axis.text = element_text(size = 14, face = "bold"),
          axis.title.x = element_text(size = 16, face = "bold"),
          axis.minor.ticks.length = ggplot2::rel(0.5),
          plot.title = element_text(size = 24,  face = "bold")) +
    labs(title = title, x = axis_labels[[1L]], y = axis_labels[[2L]])

  group_rows <- split(seq_len(nrow(scores)), scores$Sample)
  has_ellipse <- vapply(group_rows, function(rows) {
    if (length(rows) < 4L) {
      return(FALSE)
    }
    coordinates <- as.matrix(scores[rows, components, drop = FALSE])
    all(is.finite(coordinates)) && qr(scale(coordinates, scale = FALSE))$rank == 2L
  }, logical(1L))
  ellipse_rows <- unlist(group_rows[has_ellipse], use.names = FALSE)
  if (length(ellipse_rows)) {
    plot <- plot + ggplot2::stat_ellipse(data = scores[ellipse_rows, , drop = FALSE],
                                         geom = "polygon", alpha = 0.2, linetype = 0)
  }
  plot
}
