anova_cohorts <- list(
  control = c(2, 3, 5, NA), treatment = c(3, 7, 8),
  `treatment-high` = c(5, 6, 7, 10), placebo = c(2, 5, 6),
  followup = c(4, 6, 9), recovery = c(6, 8, 11), final = c(1, 2, 5)
)
anova_inputs <- Map(function(values, group) {
  matrix(values, nrow = 1, dimnames = list(NULL, paste0(group, seq_along(values))))
}, anova_cohorts, names(anova_cohorts))

testthat::test_that("one-way ANOVA supports three through seven cohorts", {
  for (n in 3:7) {
    inputs <- anova_inputs[seq_len(n)]
    result <- proteomicsUtils::performANOVA(inputs)

    testthat::expect_equal(result$cohort_columns, lapply(inputs, colnames))
    testthat::expect_length(grep("^tukey_pvalue_", names(result$data)), choose(n, 2))
    testthat::expect_true(is.finite(result$data$anova_pvalue))
  }
})

testthat::test_that("selected Tukey pairs use the full ANOVA and Tukey adjustment", {
  group <- rep(seq_along(anova_cohorts), lengths(anova_cohorts))
  fit <- stats::aov(unlist(anova_cohorts, use.names = FALSE) ~ factor(group))
  reference <- stats::TukeyHSD(fit)[[1L]]

  result <- proteomicsUtils::performANOVA(
    anova_inputs,
    comparisons = list(c("treatment-high", "control"), c("recovery", "treatment"))
  )
  data <- result$data
  testthat::expect_equal(data$anova_pvalue, summary(fit)[[1L]][["Pr(>F)"]][1L])
  testthat::expect_named(data[startsWith(names(data), "tukey_pvalue_")],
                        c("tukey_pvalue_control_treatment-high", "tukey_pvalue_treatment_recovery"))
  testthat::expect_equal(data[["tukey_pvalue_control_treatment-high"]], reference["3-1", "p adj"])
  testthat::expect_equal(data$tukey_pvalue_treatment_recovery, reference["6-2", "p adj"])
  testthat::expect_equal(data[["log2fc_control_treatment-high"]],
                        mean(anova_cohorts[[3L]]) - mean(anova_cohorts[[1L]], na.rm = TRUE))

  reversed <- proteomicsUtils::convertFormat(result, c("treatment-high", "control"))
  testthat::expect_equal(reversed$log2fc, -data[["log2fc_control_treatment-high"]])
})

testthat::test_that("ANOVA alone and linear-scale fold changes work with named arguments", {
  control <- anova_inputs$control
  treated <- anova_inputs$treatment
  placebo <- anova_inputs$placebo
  anova_only <- proteomicsUtils::performANOVA(control, treated, placebo, comparisons = NULL)
  result <- proteomicsUtils::performANOVA(
    C = control, T = treated, P = placebo, comparisons = c("C", "T"), log_scale = FALSE
  )
  ratio <- mean(treated) / mean(control, na.rm = TRUE)

  testthat::expect_named(anova_only$data,
                        c(colnames(control), colnames(treated), colnames(placebo), "anova_pvalue"))
  testthat::expect_equal(result$data$anova_pvalue, anova_only$data$anova_pvalue)
  testthat::expect_equal(result$data$foldchange_C_T, ratio)
  testthat::expect_equal(result$data$log2fc_C_T, log2(ratio))
})

testthat::test_that("insufficient replicates and invalid comparisons are handled", {
  inputs <- anova_inputs[1:3]
  inputs$control[1L, 1L] <- NA_real_
  result <- proteomicsUtils::performANOVA(inputs, comparisons = c("control", "treatment"))

  testthat::expect_equal(result$data$anova_pvalue, 1)
  testthat::expect_equal(result$data$tukey_pvalue_control_treatment, 1)
  testthat::expect_equal(result$data$log2fc_control_treatment, 0)
  testthat::expect_error(proteomicsUtils::performANOVA(inputs, comparisons = c("control", "unknown")),
                         "Unknown cohort")
  testthat::expect_error(proteomicsUtils::performANOVA(inputs[1:2]), "3 to 7 cohorts")
  inputs$control <- rbind(inputs$control, inputs$control)
  testthat::expect_error(proteomicsUtils::performANOVA(inputs), "same number of rows")
})

testthat::test_that("legacy one-way entry points retain their output formats", {
  inputs <- anova_inputs[1:6]
  current <- proteomicsUtils::performANOVA(inputs)$data
  six <- do.call(proteomicsUtils::performANOVA6, unname(inputs))
  rowwise <- proteomicsUtils::perform_rowwise_anova_tukey_fc(
    inputs, "control-treatment", feature_ids = "P1"
  )

  testthat::expect_equal(six$anova_pvalue, current$anova_pvalue)
  testthat::expect_equal(six$tukey_pvalue12, current$tukey_pvalue_control_treatment)
  testthat::expect_named(rowwise, c("FeatureID", "control-treatment_p.adj", "control-treatment_log2FC"))
  testthat::expect_equal(rowwise[["control-treatment_p.adj"]], current$tukey_pvalue_control_treatment)
  testthat::expect_equal(rowwise[["control-treatment_log2FC"]], -current$log2fc_control_treatment)
})
