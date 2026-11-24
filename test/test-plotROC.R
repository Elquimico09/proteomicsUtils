testthat::test_that("plotROC draws step curves from predictor ROC results", {
  predictors <- data.frame(P1 = c(2, 3, 4, 3, 5, 4), P2 = c(4, 7, 6, 5, 7, 6))
  results <- suppressMessages(proteomicsUtils::calculateROC(
    predictors, names(predictors), rep(c(0, 1), each = 3L)
  ))

  plot <- proteomicsUtils::plotROC(results)
  step_layer <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomStep"),
                             logical(1L)))
  testthat::expect_length(step_layer, 1L)
  steps <- ggplot2::layer_data(plot, i = step_layer[[1L]])

  testthat::expect_length(unique(steps$group), 2L)
  testthat::expect_equal(steps$x, plot$data$specificity)
  testthat::expect_equal(steps$y, plot$data$sensitivity)
  testthat::expect_false(is.unsorted(steps$x))

  scale <- ggplot2::ggplot_build(plot)$plot$scales$get_scales("colour")
  auc <- unique(results[c("identifier", "auc")])
  testthat::expect_setequal(scale$get_labels(), sprintf("%s (AUC = %.3f)", auc$identifier, auc$auc))
})

testthat::test_that("plotROC separates curves by cohort contrast", {
  control <- rbind(P1 = c(2, 3, 4))
  treated <- rbind(P1 = c(3, 4, 5))
  placebo <- rbind(P1 = c(1, 3, 4))
  results <- proteomicsUtils::calculateROC(
    control, treated, placebo, contrasts = c("treated-control", "treated-placebo")
  )

  built <- ggplot2::ggplot_build(proteomicsUtils::plotROC(results))
  testthat::expect_setequal(built$layout$layout$contrast, unique(results$contrast))
  testthat::expect_length(unique(built$data[[2L]]$PANEL), 2L)

  auc <- unique(results[c("contrast", "auc")])
  expected <- paste0("P1 (AUC = ", paste(sprintf("%.3f for %s", auc$auc, auc$contrast),
                                         collapse = ", "), ")")
  testthat::expect_equal(built$plot$scales$get_scales("colour")$get_labels(), expected)
})
