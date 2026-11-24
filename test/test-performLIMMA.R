limma_rows <- c("P3", "P1", "P2")
limma_cohorts <- list(
  control = matrix(c(2, 3, 4, 5, 6, NA, 7, 9, 7), 3, byrow = TRUE,
                   dimnames = list(limma_rows, paste0("C", 1:3))),
  treated = matrix(c(7, 8, 8, 7, 8, 9, 7, 8, 8), 3, byrow = TRUE,
                   dimnames = list(limma_rows, paste0("T", 1:3))),
  placebo = matrix(c(3, 4, 5, 5, 6, 7, 9, 9, 10), 3, byrow = TRUE,
                   dimnames = list(limma_rows, paste0("P", 1:3)))
)

testthat::test_that("limma fits selected contrasts and preserves feature order", {
  result <- proteomicsUtils::performLIMMA(
    limma_cohorts, contrasts = c("treated-control", pooled = "(treated+placebo)/2-control")
  )
  group <- factor(rep(names(limma_cohorts), each = 3L), levels = names(limma_cohorts))
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  weights <- limma::makeContrasts(treated - control, (treated + placebo) / 2 - control,
                                 levels = design)
  fit <- limma::lmFit(do.call(cbind, limma_cohorts), design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, weights))
  pair <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
  pooled <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")

  testthat::expect_equal(rownames(result$data), limma_rows)
  testthat::expect_equal(result$cohort_columns, lapply(limma_cohorts, colnames))
  testthat::expect_equal(colnames(result$contrasts), c("treated_vs_control", "pooled"))
  testthat::expect_equal(result$data$log2fc_treated_vs_control, pair$logFC)
  testthat::expect_equal(result$data$treated_vs_control_raw_pvalue, pair$P.Value)
  testthat::expect_equal(result$data$treated_vs_control_pvalue, pair$adj.P.Val)
  testthat::expect_equal(result$data$log2fc_pooled, pooled$logFC)
  testthat::expect_equal(result$data$pooled_pvalue, pooled$adj.P.Val)
})

testthat::test_that("limma accepts separate cohorts and ANOVA-style contrast pairs", {
  control <- as.data.frame(limma_cohorts$control)
  treated <- as.data.frame(limma_cohorts$treated)
  result <- proteomicsUtils::performLIMMA(
    control, `low-dose` = treated, contrasts = list(c("control", "low-dose"))
  )

  testthat::expect_equal(rownames(result$contrasts), c("control", "low-dose"))
  testthat::expect_equal(colnames(result$contrasts), "low-dose_vs_control")
  testthat::expect_equal(result$data[["log2fc_low-dose_vs_control"]],
                        unname(rowMeans(treated) - rowMeans(control, na.rm = TRUE)))
  testthat::expect_true("low-dose_vs_control_pvalue" %in% names(result$data))

  all_pairs <- proteomicsUtils::performLIMMA(limma_cohorts)
  testthat::expect_equal(colnames(all_pairs$contrasts),
                        c("treated_vs_control", "placebo_vs_control", "placebo_vs_treated"))
})

testthat::test_that("limma rejects invalid cohort inputs and contrasts", {
  testthat::expect_error(proteomicsUtils::performLIMMA(limma_cohorts[1L]), "at least two cohorts")
  testthat::expect_error(proteomicsUtils::performLIMMA(limma_cohorts, contrasts = "control-control"),
                         "non-zero weight")
  testthat::expect_error(
    proteomicsUtils::performLIMMA(limma_cohorts, contrasts = list(c("control", "unknown"))),
    "Unknown cohort"
  )
})
