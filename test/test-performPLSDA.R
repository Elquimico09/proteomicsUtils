testthat::test_that("performPLSDA fits mapped group labels and preserves sample IDs", {
  iris_rows <- c(1, 6, 9, 11, 51, 55, 60, 68, 101, 110, 116, 125)
  abundance <- as.data.frame(t(as.matrix(datasets::iris[iris_rows, 1:4])))
  names(abundance) <- paste0("sample", seq_len(ncol(abundance)))
  order <- c(5, 1, 9, 6, 2, 10, 7, 3, 11, 8, 4, 12)
  mapping <- data.frame(Sample = names(abundance)[order], Group = datasets::iris$Species[iris_rows][order],
                        Condition = "ignored")
  values <- cbind(data.frame(Feature = rownames(abundance), Score = 10:13), abundance)
  input <- proteomicsUtils::inputData(values, mapping, c("Feature", "Score"))
  result <- proteomicsUtils::performPLSDA(input, ncomp = 3)

  predictors <- t(as.matrix(abundance[mapping$Sample]))
  rownames(predictors) <- mapping$Sample
  colnames(predictors) <- rownames(values)
  expected <- mixOmics::plsda(predictors, mapping$Group, ncomp = 3)
  testthat::expect_identical(rownames(result$scores), mapping$Sample)
  testthat::expect_identical(result$scores$Sample, mapping$Group)
  testthat::expect_equal(unname(as.matrix(result$scores[1:3])), unname(expected$variates$X))
  testthat::expect_equal(unname(result$variance_explained), unname(expected$prop_expl_var$X))
  testthat::expect_s3_class(result$model, "mixo_plsda")

  plot <- proteomicsUtils::plotPLSDA(result, title = "Proteomics PLS-DA", components = c(1, 3))
  testthat::expect_identical(plot$labels$title, "Proteomics PLS-DA")
  testthat::expect_match(plot$labels$y, "PLS component 3")
  testthat::expect_silent(ggplot2::ggplot_build(plot))
  testthat::expect_equal(ggplot2::layer_data(plot)$y, result$scores$PLS3)
})

testthat::test_that("performPLSDA handles missing measurements and validates classes and components", {
  abundance <- rbind(Protein1 = c(1, 5, 3, 7, 2, 8), Protein2 = c(2, NA, 3, 9, 4, 8),
                     Constant = rep(5, 6), Missing = rep(NA_real_, 6))
  colnames(abundance) <- paste0("s", 1:6)
  mapping <- data.frame(Sample = colnames(abundance), Treatment = rep(c("A", "B"), 3))
  input <- proteomicsUtils::inputData(as.data.frame(abundance), mapping, character(0))

  result <- proteomicsUtils::performPLSDA(input, group_col = "Treatment", ncomp = 1)
  testthat::expect_true(all(is.finite(result$scores$PLS1)))
  testthat::expect_identical(rownames(result$model$loadings$X), c("Protein1", "Protein2"))
  explicit <- proteomicsUtils::performPLSDA(abundance, sample = mapping$Treatment, ncomp = 1)
  testthat::expect_equal(explicit$scores, result$scores)

  testthat::expect_error(proteomicsUtils::plotPLSDA(result), "two distinct fitted")
  testthat::expect_error(proteomicsUtils::performPLSDA(input), "requires class labels")
  testthat::expect_error(proteomicsUtils::performPLSDA(abundance, sample = rep("A", 6)), "at least two groups")
  testthat::expect_error(proteomicsUtils::performPLSDA(abundance, mapping$Treatment, ncomp = 3),
                         "at most 2")
})

testthat::test_that("performPLSDA checks the rank of complete abundance data", {
  abundance <- rbind(1:6, 2 * (1:6), 3 * (1:6))
  labels <- rep(c("A", "B"), each = 3)
  testthat::expect_error(proteomicsUtils::performPLSDA(abundance, labels), "at most 1")
  testthat::expect_true(all(is.finite(proteomicsUtils::performPLSDA(abundance, labels, ncomp = 1)$scores$PLS1)))
})
