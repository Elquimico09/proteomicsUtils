#' Plot Partial Least Squares Discriminant Analysis Scores
#'
#' Shows the fitted sample scores from PLS-DA, colored by class. Axis labels
#' show the proportion of abundance variance explained by each component.
#'
#' @param plsda_result A result from \code{performPLSDA()}.
#' @param title Plot title.
#' @param components Two distinct component numbers to plot (default 1 and 2).
#' @return A ggplot2 object containing the PLS-DA score plot.
#' @export
plotPLSDA <- function(plsda_result, title = "Partial Least Squares Discriminant Analysis",
                      components = c(1L, 2L)) {
  if (!is.list(plsda_result) || !is.data.frame(plsda_result$scores) ||
      is.null(plsda_result$variance_explained)) {
    stop("Supply a result from performPLSDA().")
  }
  available <- length(plsda_result$variance_explained)
  if (!is.numeric(components) || length(components) != 2L || any(!is.finite(components)) ||
      any(components != floor(components)) || any(components < 1L | components > available) ||
      anyDuplicated(components)) {
    stop("`components` must select two distinct fitted PLS-DA components.")
  }
  component_names <- names(plsda_result$variance_explained)[components]
  percentages <- 100 * plsda_result$variance_explained[components]
  axis_labels <- paste0("PLS component ", components, " (", round(percentages, 2), "% X variance)")
  plot_ordination_scores(plsda_result$scores, component_names, axis_labels, title)
}
