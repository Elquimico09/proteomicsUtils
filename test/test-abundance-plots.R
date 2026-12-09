testthat::test_that("barplots accept legacy Tukey data and retain their summary layers", {
  cohorts <- c("control", "treated")
  abundance <- data.frame(Treatment = rep(cohorts, each = 3L),
                          Abundance = c(1, 2, 3, 5, 7, 9))
  pvalues <- data.frame(Gene = "ACTB", tukey_pvalue_treated_control = 0.004)

  plot <- proteomicsUtils::makeBarplot(abundance, pvalues, cohorts, "ACTB")
  bars <- ggplot2::layer_data(plot, 1L)
  errors <- ggplot2::layer_data(plot, 2L)
  brackets <- ggplot2::layer_data(plot, 4L)
  legs <- ggplot2::layer_data(plot, 5L)

  testthat::expect_equal(bars$ymax, c(2, 7))
  testthat::expect_equal(bars$ymin, c(0, 0))
  testthat::expect_equal(plot$coordinates$limits$y[1L], 0)
  testthat::expect_identical(plot$coordinates$clip, "off")
  testthat::expect_equal(errors$ymax, c(2, 7) + c(1, 2) / sqrt(3))
  testthat::expect_identical(unique(brackets$label), "**")
  testthat::expect_true(min(brackets$y) > plot$coordinates$limits$y[2L])
  testthat::expect_true(all(legs$y > c(3, 9)))
  grDevices::pdf(NULL)
  tryCatch(testthat::expect_silent(ggplot2::ggplotGrob(plot)), finally = grDevices::dev.off())

  legacy <- proteomicsUtils::makeBarplot3(abundance, pvalues, cohorts, "ACTB")
  testthat::expect_length(legacy$layers, 4L)
})

testthat::test_that("negative bar means extend down from zero", {
  cohorts <- c("control", "treated")
  abundance <- data.frame(Treatment = rep(cohorts, each = 3L),
                          Abundance = c(-3, -2, -1, 5, 7, 9))
  plot <- proteomicsUtils::makeBarplot(abundance, cohort_labels = cohorts)
  bars <- ggplot2::layer_data(plot, 1L)

  testthat::expect_equal(bars$ymin, c(-2, 0))
  testthat::expect_equal(bars$ymax, c(0, 7))
  testthat::expect_lt(plot$coordinates$limits$y[1L], min(abundance$Abundance))
})

testthat::test_that("barplots and dotplots accept LIMMA and ANOVA results", {
  control <- data.frame(c1 = c(2, 5), c2 = c(3, 6), c3 = c(4, 6))
  treated <- data.frame(t1 = c(5, 6), t2 = c(7, 6), t3 = c(6, 7))
  placebo <- data.frame(p1 = c(2, 6), p2 = c(3, 6), p3 = c(4, 7))
  proteins <- data.frame(Accession = c("P1", "P2"))
  limma <- proteomicsUtils::performLIMMA(control, treated, protein_info = proteins)
  anova <- proteomicsUtils::performANOVA(control, treated, placebo, protein_info = proteins)

  for (result in list(limma, anova)) {
    bar <- proteomicsUtils::makeBarplot(result, "Accession", "P1")
    dot <- proteomicsUtils::makeDotplot(result, id_col = "Accession", id = "P1",
                                      brackets_outside = FALSE)

    testthat::expect_identical(bar$labels$title, "P1")
    testthat::expect_identical(dot$labels$title, "P1")
    testthat::expect_identical(levels(dot$data$Treatment), names(result$cohort_columns))
    testthat::expect_equal(sort(ggplot2::layer_data(dot, 1L)$y), sort(dot$data$Abundance))
    testthat::expect_identical(dot$coordinates$clip, "on")
  }
})

testthat::test_that("dotplots spread tied observations only when jitter is enabled", {
  abundance <- data.frame(Treatment = "control", Abundance = c(3, 3, NA))
  plot <- proteomicsUtils::makeDotplot(abundance, cohort_labels = "control", gene = "ACTB")
  dots <- ggplot2::layer_data(plot, 1L)
  jittered <- proteomicsUtils::makeDotplot(abundance, cohort_labels = "control",
                                          gene = "ACTB", jitter = TRUE)
  jittered_dots <- ggplot2::layer_data(jittered, 1L)

  testthat::expect_equal(dots$y, c(3, 3))
  testthat::expect_equal(as.numeric(dots$x), c(1, 1))
  testthat::expect_equal(jittered_dots$y, dots$y)
  testthat::expect_length(unique(jittered_dots$x), 2L)
  testthat::expect_length(plot$layers, 1L)
})

testthat::test_that("dotplots include both axis limits as ticks with either bracket placement", {
  cohorts <- c("A", "B")
  abundance <- data.frame(Treatment = cohorts, Abundance = c(-0.27, -0.13))
  pvalues <- data.frame(Gene = "ACTB", A_vs_B_pvalue = 0.004)
  for (outside in c(TRUE, FALSE)) {
    dot <- proteomicsUtils::makeDotplot(abundance, pvalues, cohorts, "ACTB",
                                      brackets_outside = outside)
    box <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB",
                                      brackets_outside = outside)
    panel <- ggplot2::ggplot_build(dot)$layout$panel_params[[1L]]
    breaks <- panel$y$get_breaks()
    testthat::expect_equal(breaks, box$scales$get_scales("y")$breaks)
    testthat::expect_equal(range(breaks), panel$y.range)
  }
})
