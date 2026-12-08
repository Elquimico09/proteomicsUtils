#' Plot Principal Component Analysis (PCA) Results
#'
#' Creates a 2D scatter plot of PCA results showing PC1 vs PC2. Takes the output from
#' performPCA() and generates a publication-ready plot with variance explained in axis labels.
#' Points are colored by sample groups and styled with the ggprism theme.
#'
#' @param pca_list A list containing PCA results from performPCA(). Expected structure:
#'   - [[1]]: dataframe with PC1, PC2, and Sample columns
#'   - [[2]]: x-axis label (PC1 with variance explained)
#'   - [[3]]: y-axis label (PC2 with variance explained)
#' @param title Character, the title of the plot (default: "Principal Component Analysis").
#'
#' @return A ggplot2 object containing the PCA scatter plot.
#'
#' @export
#'
#' @examples
#' # Perform PCA and plot
#' sample_names <- c("Control_1", "Control_2", "Treatment_1", "Treatment_2")
#' pca_results <- performPCA(protein_data, sample = sample_names)
#' plotPCA(pca_results)
#'
#' # Plot with custom title
#' plotPCA(pca_results, title = "PCA of Protein Expression")
plotPCA <- function(pca_list,
                    title = "Principal Component Analysis") {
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
    ggplot2::guides(y = guide_axis(minor.ticks = TRUE), x = guide_axis(minor.ticks = TRUE)) +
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
