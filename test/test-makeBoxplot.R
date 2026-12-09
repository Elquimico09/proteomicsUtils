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

testthat::test_that("boxplot bracket legs follow cohort heights and clear lower brackets", {
  cohorts <- c("high", "low", "mid")
  abundance <- data.frame(Treatment = rep(cohorts, each = 3L),
                          Abundance = c(7, 9, 10, 1, 2, 3, 5, 6, 7))
  pvalues <- data.frame(Gene = "ACTB", high_vs_low_pvalue = 0.004, high_vs_mid_pvalue = 0.002)
  plot <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB")
  legs <- ggplot2::layer_data(plot, i = 4L)
  lower_top <- min(legs$yend)
  lower_legs <- legs[legs$yend == lower_top, ]
  testthat::expect_equal(as.numeric(lower_legs$x), c(1, 2))
  testthat::expect_equal(lower_legs$y - c(10, 3), rep(0.025 * 9, 2L))
  testthat::expect_true(legs$y[legs$x == 1 & legs$yend > lower_top] > lower_top)

  fixed <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB", tip_length = 0.04)
  testthat::expect_length(fixed$layers, 3L)
})

testthat::test_that("outside brackets leave the abundance axis limits unchanged", {
  cohorts <- c("high", "low")
  abundance <- data.frame(Treatment = rep(cohorts, each = 3L), Abundance = c(7, 9, 10, 1, 2, 3))
  pvalues <- data.frame(Gene = "ACTB", high_vs_low_pvalue = 0.004)
  outside <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB")
  pvalues$high_vs_low_pvalue <- 1
  unannotated <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB")
  pvalues$high_vs_low_pvalue <- 0.004
  inside <- proteomicsUtils::makeBoxplot(abundance, pvalues, cohorts, "ACTB", brackets_outside = FALSE)

  testthat::expect_identical(outside$coordinates$limits$y, unannotated$coordinates$limits$y)
  testthat::expect_identical(outside$coordinates$clip, "off")
  testthat::expect_true(max(ggplot2::layer_data(outside, i = 3L)$y) > outside$coordinates$limits$y[2L])
  testthat::expect_true(max(ggplot2::layer_data(inside, i = 3L)$y) < inside$coordinates$limits$y[2L])
  inside_panel <- ggplot2::ggplot_build(inside)$layout$panel_params[[1L]]
  testthat::expect_equal(range(inside_panel$y$get_breaks()), inside_panel$y.range)
})

testthat::test_that("boxplot axes use equal intervals and include both panel limits", {
  cohorts <- c("A", "B")
  ranges <- list(c(1, 6), c(-0.27, -0.13), c(22.5, 22.5))
  for (limits in ranges) {
    abundance <- data.frame(Treatment = cohorts, Abundance = limits)
    plot <- proteomicsUtils::makeBoxplot(abundance, cohort_labels = cohorts)
    panel <- ggplot2::ggplot_build(plot)$layout$panel_params[[1L]]
    breaks <- panel$y$get_breaks()
    testthat::expect_true(length(breaks) %in% 4:6)
    testthat::expect_equal(range(breaks), panel$y.range)
    testthat::expect_equal(diff(breaks), rep(diff(breaks)[1L], length(breaks) - 1L))
    testthat::expect_true(min(breaks) <= limits[1L] && max(breaks) >= limits[2L])
  }
})

testthat::test_that("boxplot axes choose the smallest divisible span that contains the range", {
  testthat::expect_equal(proteomicsUtils:::abundance_plot_axis_breaks(1, 10), c(1, 4, 7, 10))
  testthat::expect_equal(proteomicsUtils:::abundance_plot_axis_breaks(1, 8), c(1, 3, 5, 7, 9))
  testthat::expect_equal(proteomicsUtils:::abundance_plot_axis_breaks(-2, 3), -2:3)
})
