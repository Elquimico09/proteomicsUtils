#' Plot ROC Curves
#'
#' Plots one step curve per feature and shows cohort contrasts in separate
#' panels when present. The legend shows AUC next to each feature, with values
#' labeled by contrast when there is more than one panel.
#'
#' @param roc_results A data frame returned by \code{\link{calculateROC}}.
#'   The \code{specificity} column from that function contains the false-positive
#'   rate, and \code{sensitivity} contains the true-positive rate.
#' @return A ggplot2 object containing the ROC curves.
#' @export
#' @examples
#' control <- matrix(c(2, 3, 4), nrow = 1, dimnames = list("ACTB", NULL))
#' treated <- matrix(c(3, 4, 5), nrow = 1, dimnames = list("ACTB", NULL))
#' roc_results <- calculateROC(control, treated, contrasts = "treated-control")
#' plotROC(roc_results)
plotROC <- function(roc_results) {
  required_columns <- c("identifier", "specificity", "sensitivity")
  if (!is.data.frame(roc_results) || !all(required_columns %in% names(roc_results))) {
    stop("roc_results must be a data frame with identifier, specificity, and sensitivity columns")
  }
  if (!nrow(roc_results)) {
    stop("roc_results must contain at least one ROC curve point")
  }

  points <- order(roc_results$specificity, roc_results$sensitivity)
  roc_results <- roc_results[points, , drop = FALSE]
  plot <- ggplot2::ggplot(
    roc_results,
    ggplot2::aes(x = specificity, y = sensitivity, colour = factor(identifier))
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_step(direction = "hv", linewidth = 0.8) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = "False positive rate (1 - specificity)", y = "Sensitivity",
                  colour = "Feature") +
    ggprism::theme_prism()

  if ("contrast" %in% names(roc_results)) {
    plot <- plot + ggplot2::facet_wrap(ggplot2::vars(contrast))
  }
  if ("auc" %in% names(roc_results)) {
    auc_columns <- intersect(c("identifier", "auc", "contrast"), names(roc_results))
    auc_rows <- unique(roc_results[, auc_columns, drop = FALSE])
    auc_text <- sprintf("%.3f", auc_rows$auc)
    if (length(unique(auc_rows$contrast)) > 1L) {
      auc_text <- paste(auc_text, "for", auc_rows$contrast)
    }
    feature_auc <- vapply(split(auc_text, auc_rows$identifier), paste, character(1L),
                          collapse = ", ")
    legend_labels <- paste0(names(feature_auc), " (AUC = ", feature_auc, ")")
    plot <- plot + ggplot2::scale_colour_discrete(breaks = names(feature_auc), labels = legend_labels)
  }
  plot
}
