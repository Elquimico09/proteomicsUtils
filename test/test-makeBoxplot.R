testthat::test_that("makeBoxplot annotates supplied pairwise and Tukey p-values", {
  cohorts <- c("control", "treated", "low dose", "placebo")
  abundance <- data.frame(
    Gene = "ACTB",
    Treatment = rep(cohorts, each = 3L),
    Abundance = seq_len(12L)
  )
  pvalues <- data.frame(
    Gene = c("other", "ACTB"),
    treated_vs_control_pvalue = c(0.8, 0.004),
    control_vs_low.dose_pvalue = c(0.4, 0.0002),
    tukey_pvalue_treated_placebo = c(0.8, 0.03),
    treated_vs_placebo_pvalue = c(0.8, 0.0001),
    control_vs_placebo_pvalue = c(0.8, 0.05),
    treated_vs_low.dose_pvalue = c(0.8, NA_real_)
  )

  plot <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB")
  brackets <- ggplot2::layer_data(plot, i = 3L)

  testthat::expect_setequal(
    paste(brackets$xmin, brackets$xmax, brackets$label),
    c("1 2 **", "1 3 ***", "2 4 *")
  )
})
