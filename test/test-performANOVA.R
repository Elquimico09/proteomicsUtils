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
  testthat::expect_equal(result$data$log2fc_T_vs_C, log2(ratio))
  testthat::expect_equal(dim(anova_only$contrasts), c(3L, 0L))
  testthat::expect_equal(dim(anova_only$pvalue_df), c(1L, 0L))
})

testthat::test_that("insufficient replicates and invalid comparisons are handled", {
  inputs <- anova_inputs[1:3]
  inputs$control[1L, 1L] <- NA_real_
  result <- proteomicsUtils::performANOVA(inputs, comparisons = c("control", "treatment"))

  testthat::expect_equal(result$data$anova_pvalue, 1)
  testthat::expect_equal(result$data$tukey_pvalue_control_treatment, 1)
  testthat::expect_equal(result$data$log2fc_control_treatment, 0)
  testthat::expect_equal(result$data$log2fc_treatment_vs_control, 0)
  testthat::expect_equal(result$data$treatment_vs_control_raw_pvalue, 1)
  testthat::expect_equal(result$data$treatment_vs_control_pvalue, 1)
  testthat::expect_error(proteomicsUtils::performANOVA(inputs, comparisons = c("control", "unknown")),
                         "Unknown cohort")
  testthat::expect_error(proteomicsUtils::performANOVA(inputs[1:2]), "3 to 7 cohorts")
  inputs$control <- rbind(inputs$control, inputs$control)
  testthat::expect_error(proteomicsUtils::performANOVA(inputs), "same number of rows")
})

testthat::test_that("ANOVA tests LIMMA-style contrasts with the pooled residual variance", {
  inputs <- anova_inputs[1:3]
  inputs$control <- rbind(c(2, 3, 2, 3), inputs$control[1L, , drop = FALSE])
  inputs$treatment <- rbind(c(8, 9, 10), inputs$treatment[1L, , drop = FALSE])
  inputs[[3L]] <- rbind(c(4, 5, 6, 7), inputs[[3L]][1L, , drop = FALSE])
  inputs <- lapply(inputs, function(x) {
    rownames(x) <- c("P2", "P1")
    x
  })
  contrasts <- c(effect = "treatment-control", pooled = "(treatment+treatment.high)/2-control")
  protein_info <- data.frame(Accession = c("P2", "P1"), Gene = c("ACTB", "TP53"))
  result <- proteomicsUtils::performANOVA(inputs, contrasts = contrasts, protein_info = protein_info)
  limma <- proteomicsUtils::performLIMMA(inputs, contrasts = contrasts, protein_info = protein_info)
  testthat::expect_identical(names(result), names(limma))
  testthat::expect_identical(result$contrasts, limma$contrasts)
  testthat::expect_identical(result$data[names(protein_info)], limma$data[names(protein_info)])
  testthat::expect_false(any(startsWith(names(result$data), "tukey_pvalue_")))

  group <- factor(rep(names(inputs), vapply(inputs, ncol, integer(1L))), levels = names(inputs))
  fits <- lapply(seq_len(2L), function(i) {
    values <- unlist(lapply(inputs, function(x) x[i, ]), use.names = FALSE)
    stats::lm(values ~ 0 + group)
  })
  for (label in names(contrasts)) {
    weights <- result$contrasts[, label]
    estimate <- vapply(fits, function(fit) sum(weights * stats::coef(fit)), numeric(1L))
    raw <- vapply(fits, function(fit) {
      statistic <- sum(weights * stats::coef(fit)) / sqrt(drop(t(weights) %*% stats::vcov(fit) %*% weights))
      2 * stats::pt(abs(statistic), stats::df.residual(fit), lower.tail = FALSE)
    }, numeric(1L))
    testthat::expect_equal(result$data[[paste0("log2fc_", label)]], estimate)
    testthat::expect_equal(result$data[[paste0(label, "_raw_pvalue")]], raw)
    testthat::expect_equal(result$data[[paste0(label, "_pvalue")]], stats::p.adjust(raw, "BH"))
  }

  testthat::expect_identical(result$pvalue_df$Gene, protein_info$Gene)
  testthat::expect_identical(names(result$pvalue_df), c("Gene", "treatment_vs_control_pvalue"))
  testthat::expect_identical(result$pvalue_df$treatment_vs_control_pvalue, result$data$effect_pvalue)
  plot <- proteomicsUtils::makeBoxplot(result, "Accession", "P2")
  brackets <- ggplot2::layer_data(plot, i = 3L)
  testthat::expect_setequal(paste(brackets$xmin, brackets$xmax), "1 2")
})

testthat::test_that("ANOVA accepts named pairs and can also return requested Tukey results", {
  inputs <- anova_inputs[1:3]
  result <- proteomicsUtils::performANOVA(
    inputs, contrasts = list(reverse = c("treatment", "control")),
    comparisons = c("control", "treatment"), protein_info = "P1"
  )
  testthat::expect_equal(result$data$log2fc_reverse, -result$data$log2fc_control_treatment)
  testthat::expect_identical(result$pvalue_df$Gene, "P1")
  testthat::expect_identical(result$pvalue_df$control_vs_treatment_pvalue, result$data$reverse_pvalue)

  all_pairs <- proteomicsUtils::performANOVA(inputs, contrasts = "all")
  testthat::expect_identical(all_pairs$contrasts, proteomicsUtils::performANOVA(inputs)$contrasts)
  testthat::expect_false(any(startsWith(names(all_pairs$data), "tukey_pvalue_")))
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
