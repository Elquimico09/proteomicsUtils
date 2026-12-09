#' Make Dotplot
#'
#' Plots one dot per sample at its observed abundance. Adds significance brackets
#' for supplied pairwise p-values below 0.05. LIMMA and ANOVA result objects
#' supply BH-adjusted p-values. The y-axis has three, four, or five equal
#' intervals, with ticks at both limits and no scale expansion.
#'
#' @inheritParams makeBoxplot
#' @param jitter Logical. Set to `TRUE` to spread dots horizontally within each
#'   cohort. Defaults to `FALSE`.
#' @return A ggplot2 object containing the dotplot.
#' @export
#' @examples
#' abundance <- data.frame(Treatment = rep(c("control", "treated"), each = 3),
#'                         Abundance = c(2, 3, 3, 5, 6, 6))
#' makeDotplot(abundance, cohort_labels = c("control", "treated"), gene = "ACTB")
makeDotplot <- function(df, pvalue_df = NULL, cohort_labels = NULL, gene = NULL,
                        tip_length = NULL, label_size = 5, id_col = NULL, id = NULL,
                        brackets_outside = TRUE, jitter = FALSE) {
  make_abundance_plot(df, pvalue_df, cohort_labels, gene, tip_length, label_size,
                      id_col, id, brackets_outside, type = "dot", jitter = jitter)
}
