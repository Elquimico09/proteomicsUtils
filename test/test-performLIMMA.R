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
  testthat::expect_identical(result$pvalue_df, result$data["treated_vs_control_pvalue"])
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

testthat::test_that("limma prepends protein information in cohort row order", {
  baseline <- proteomicsUtils::performLIMMA(limma_cohorts)
  protein_ids <- c("id3", "id1", "id2")
  vector_result <- proteomicsUtils::performLIMMA(limma_cohorts, protein_info = protein_ids)
  testthat::expect_identical(names(vector_result$data), c("protein_info", names(baseline$data)))
  testthat::expect_identical(vector_result$data$protein_info, protein_ids)
  testthat::expect_identical(vector_result$pvalue_df$Gene, protein_ids)
  vector_plot <- proteomicsUtils::makeBoxplot(vector_result, "protein_info", "id1")
  testthat::expect_identical(vector_plot$data$Abundance, c(5, 6, NA, 7, 8, 9, 5, 6, 7))

  annotations <- data.frame(accession = protein_ids, score = c(10, NA, 30),
                            row.names = rev(limma_rows))
  annotated <- proteomicsUtils::performLIMMA(limma_cohorts, protein_info = annotations)
  testthat::expect_identical(names(annotated$data), c(names(annotations), names(baseline$data)))
  testthat::expect_identical(annotated$data$accession, annotations$accession)
  testthat::expect_identical(annotated$data$score, annotations$score)
  annotated$data <- annotated$data[names(baseline$data)]
  testthat::expect_identical(annotated, baseline)
})

testthat::test_that("limma returns a boxplot-ready table for named pairwise contrasts", {
  cohorts <- limma_cohorts
  names(cohorts)[2L] <- "low-dose"
  result <- proteomicsUtils::performLIMMA(
    cohorts, contrasts = c(dose_effect = "low.dose-control", pooled = "(low.dose+placebo)/2-control"),
    protein_info = data.frame(Gene = c("ACTB", "TP53", "GAPDH"), Accession = c("P3", "P1", "P2"))
  )
  testthat::expect_identical(names(result$pvalue_df), c("Gene", "low-dose_vs_control_pvalue"))
  testthat::expect_identical(result$pvalue_df$Gene, result$data$Gene)
  testthat::expect_identical(result$pvalue_df[["low-dose_vs_control_pvalue"]], result$data$dose_effect_pvalue)

  abundance <- data.frame(Gene = "ACTB", Treatment = rep(names(cohorts), each = 3L),
                          Abundance = unlist(lapply(cohorts, function(cohort) cohort[1L, ])))
  plot <- proteomicsUtils::makeBoxplot(abundance, result$pvalue_df, names(cohorts), "ACTB")
  brackets <- ggplot2::layer_data(plot, i = 3L)
  testthat::expect_setequal(paste(brackets$xmin, brackets$xmax), "1 2")

  accession_plot <- proteomicsUtils::makeBoxplot(result, id_col = "Accession", id = "P3")
  testthat::expect_identical(accession_plot$data$Abundance, unname(abundance$Abundance))
  testthat::expect_identical(levels(accession_plot$data$Treatment), names(cohorts))
  testthat::expect_identical(ggplot2::layer_data(accession_plot, i = 3L)$label, brackets$label)
  testthat::expect_error(proteomicsUtils::makeBoxplot(result, "C1", 2), "supplied in `protein_info`")
  testthat::expect_error(proteomicsUtils::makeBoxplot(result, "Accession", "unknown"), "found 0")

  pooled_only <- proteomicsUtils::performLIMMA(cohorts, contrasts = "(low.dose+placebo)/2-control")
  testthat::expect_identical(dim(pooled_only$pvalue_df), c(length(limma_rows), 0L))
  testthat::expect_identical(rownames(pooled_only$pvalue_df), limma_rows)
})

testthat::test_that("limma rejects mis-sized or conflicting protein information", {
  testthat::expect_error(
    proteomicsUtils::performLIMMA(limma_cohorts, protein_info = "one ID"),
    "one value or row per protein"
  )
  testthat::expect_error(
    proteomicsUtils::performLIMMA(limma_cohorts, protein_info = data.frame(C1 = limma_rows)),
    "distinct from sample and contrast column names"
  )
})
