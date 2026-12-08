#' Make Barplot
#'
#' Plots each cohort's mean abundance with standard error bars and individual
#' sample points. Bars start at zero and extend toward each cohort mean.
#' Adds significance brackets for supplied pairwise p-values below 0.05.
#' LIMMA and ANOVA result objects supply BH-adjusted p-values.
#'
#' @inheritParams makeBoxplot
#' @return A ggplot2 object containing the barplot.
#' @export
#' @examples
#' abundance <- data.frame(Treatment = rep(c("control", "treated"), each = 3),
#'                         Abundance = c(2, 3, 4, 5, 7, 6))
#' pvalues <- data.frame(Gene = "ACTB", control_vs_treated_pvalue = 0.004)
#' makeBarplot(abundance, pvalues, c("control", "treated"), "ACTB")
makeBarplot <- function(df, pvalue_df = NULL, cohort_labels = NULL, gene = NULL,
                        tip_length = NULL, label_size = 5, id_col = NULL, id = NULL,
                        brackets_outside = TRUE) {
  make_abundance_plot(df, pvalue_df, cohort_labels, gene, tip_length, label_size,
                      id_col, id, brackets_outside, type = "bar")
}
