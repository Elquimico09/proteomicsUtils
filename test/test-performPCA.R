testthat::test_that("performPCA uses mapped samples and their group labels", {
  values <- data.frame(Accession = c("P1", "P2", "P3", "P4"), Score = c(4, 1, 8, 5),
                       s1 = c(2, NA, 10, 4), s2 = c(5, 6, 10, 5),
                       s3 = c(7, 3, 10, 9), s4 = c(8, 8, 10, 2))
  mapping <- data.frame(Sample = factor(c("s3", "s1", "s4", "s2")),
                        Condition = c("treated", "control", "treated", "control"),
                        Batch = c("A", "A", "B", "B"))
  input <- proteomicsUtils::inputData(values, mapping, c("Accession", "Score"))
  result <- proteomicsUtils::performPCA(input, scale = FALSE)

  samples <- as.character(mapping$Sample)
  abundance <- as.matrix(values[c(1, 2, 4), samples])
  abundance[is.na(abundance)] <- 0
  expected <- stats::prcomp(t(abundance), scale. = FALSE)$x
  testthat::expect_length(result, 3L)
  testthat::expect_equal(as.matrix(result[[1L]][colnames(expected)]), expected)
  testthat::expect_identical(rownames(result[[1L]]), samples)
  testthat::expect_identical(result[[1L]]$Sample, mapping$Condition)

  by_batch <- proteomicsUtils::performPCA(input, group_col = "Batch")
  testthat::expect_identical(by_batch[[1L]]$Sample, mapping$Batch)
  labeled <- proteomicsUtils::performPCA(input, sample = samples)
  testthat::expect_identical(labeled[[1L]]$Sample, samples)
  testthat::expect_error(proteomicsUtils::performPCA(input, sample = "one"), "one label per abundance column")

  plot <- proteomicsUtils::plotPCA(result)
  testthat::expect_silent(ggplot2::ggplot_build(plot))
  testthat::expect_identical(plot$labels$x, result[[2L]])
  testthat::expect_identical(plot$labels$y, result[[3L]])

  direct <- proteomicsUtils::plotPCA(input, scale = FALSE, group_col = "Batch", title = "Batch PCA")
  expected_batch <- proteomicsUtils::performPCA(input, scale = FALSE, group_col = "Batch")
  testthat::expect_identical(direct$data, expected_batch[[1L]])
  testthat::expect_identical(direct$labels$title, "Batch PCA")
  testthat::expect_silent(ggplot2::ggplot_build(direct))
})

testthat::test_that("plotLoading plots the strongest feature correlations in the chosen plane", {
  values <- data.frame(Accession = c("P1", "constant", "P3", "P3"),
                       NumericID = c(100, 200, 300, 400),
                       s1 = c(2, 10, 3, 4), s2 = c(5, 10, 6, 5),
                       s3 = c(7, 10, 3, 9), s4 = c(8, 10, 8, 2))
  mapping <- data.frame(Sample = c("s3", "s1", "s4", "s2"))
  input <- proteomicsUtils::inputData(values, mapping, c("Accession", "NumericID"))
  fit <- proteomicsUtils::performPCA(input, scale = FALSE)
  abundance <- t(as.matrix(values[c(1, 3, 4), mapping$Sample]))
  scores <- stats::prcomp(abundance, scale. = FALSE)$x
  correlations <- stats::cor(abundance, scores[, c(1, 3)])
  rows <- order(rowSums(correlations^2), decreasing = TRUE)

  loading <- proteomicsUtils::plotLoading(fit, id_col = "Accession", components = c(1, 3), top_n = 3)
  testthat::expect_equal(loading$data$LoadingX, unname(correlations[rows, 1L]))
  testthat::expect_equal(loading$data$LoadingY, unname(correlations[rows, 2L]))
  testthat::expect_identical(loading$data$ID, values$Accession[c(1, 3, 4)][rows])
  testthat::expect_match(loading$labels$y, "^PC3")
  testthat::expect_silent(ggplot2::ggplot_build(loading))
  segments <- ggplot2::layer_data(loading, i = 4L)
  testthat::expect_equal(segments$x, rep(0, 3))
  testthat::expect_equal(segments$yend, loading$data$LoadingY)
  direct <- proteomicsUtils::plotLoading(input, "Accession", components = c(1, 3), top_n = 3, scale = FALSE)
  testthat::expect_identical(direct$data, loading$data)
  testthat::expect_error(proteomicsUtils::plotLoading(input), "Supply `id_col`")
  testthat::expect_error(proteomicsUtils::plotLoading(input, "unknown"), "feature annotation column")

  plain <- proteomicsUtils::plotLoading(values, "NumericID", top_n = 2)
  testthat::expect_equal(nrow(plain$data), 2L)
  testthat::expect_true(all(plain$data$ID %in% c("100", "300", "400")))
})

testthat::test_that("plotLoading rejects components with undefined feature correlations", {
  abundance <- rbind(1:5, 2 * (1:5))
  testthat::expect_error(proteomicsUtils::plotLoading(abundance, id_col = NULL), "nonzero score variance")
})

testthat::test_that("performPCA uses sample IDs when grouping metadata is absent", {
  values <- data.frame(s1 = c(1, 4), s2 = c(2, 3), s3 = c(3, 7))
  mapping <- data.frame(Sample = c("s3", "s1", "s2"))
  input <- proteomicsUtils::inputData(values, mapping, character(0))

  result <- proteomicsUtils::performPCA(input)
  testthat::expect_identical(result[[1L]]$Sample, mapping$Sample)
  legacy <- proteomicsUtils::performPCA(values[mapping$Sample], sample = mapping$Sample)
  testthat::expect_equal(result, legacy)
  testthat::expect_equal(result, proteomicsUtils::performPCA(as.matrix(values[mapping$Sample])))
})
