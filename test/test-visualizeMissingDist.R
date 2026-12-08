testthat::test_that("visualizeMissingDist uses one observed mean per protein", {
  values <- data.frame(Score = 101:105, s1 = c(10, 2, NA, 20, Inf),
                       s2 = c(14, NA, NaN, 22, 8), s3 = c(12, 6, Inf, 24, 10))
  mapping <- data.frame(Sample = c("s3", "s1", "s2"))
  input <- proteomicsUtils::inputData(values, mapping, "Score")
  plot <- proteomicsUtils::visualizeMissingDist(input, log_transform = FALSE, adjust = 0.8)

  testthat::expect_equal(plot$data$MeanAbundance, c(12, 4, 22, 9))
  testthat::expect_identical(as.character(plot$data$Missingness),
                             rep(c("Without missing values", "With missing values"), 2))
  testthat::expect_match(plot$labels$caption, "all values were missing: 1")

  testthat::expect_s3_class(plot$layers[[1L]]$geom, "GeomDensity")
  curves <- ggplot2::layer_data(plot)
  testthat::expect_length(unique(curves$colour), 2L)
  testthat::expect_true(all(is.finite(curves$density)))
  testthat::expect_gt(max(curves$density), 0)
})

testthat::test_that("visualizeMissingDist log-transforms selected samples by default", {
  values <- data.frame(Gene = c("A", "B"), Score = c(200, 300), s1 = c(3, 7), s2 = c(15, NA))
  plot <- proteomicsUtils::visualizeMissingDist(values, sample_cols = c("s1", "s2"))
  testthat::expect_equal(plot$data$MeanAbundance, c(3, 3))
  testthat::expect_identical(plot$labels$x, "Mean observed log2(abundance + 1)")
  testthat::expect_match(plot$labels$caption, "Tick marks show groups with one protein")
  testthat::expect_s3_class(plot$layers[[1L]]$geom, "GeomRug")
  testthat::expect_length(unique(ggplot2::layer_data(plot)$colour), 2L)
  testthat::expect_silent(ggplot2::ggplot_build(plot))

  testthat::expect_error(proteomicsUtils::visualizeMissingDist(data.frame(s1 = NA_real_)),
                         "No proteins have observed abundance")
  testthat::expect_error(proteomicsUtils::visualizeMissingDist(values, sample_cols = "Gene"),
                         "numeric abundances")
  testthat::expect_error(proteomicsUtils::visualizeMissingDist(values, adjust = 0), "adjust")
})
