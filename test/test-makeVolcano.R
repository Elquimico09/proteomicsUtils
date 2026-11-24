volcano_results <- data.frame(
  Gene = c(paste0("Up", 1:6), paste0("Down", 1:6), "SmallEffect", "HighP"),
  log2fc = c(5, 2, 3, 2, 4, 3, -4, -2, -3, -2, -5, -3, 0.5, -6),
  pvalue = c(0.006, 0.002, 0.005, 0.001, 0.004, 0.003,
             0.004, 0.001, 0.002, 0.005, 0.006, 0.003, 0.0001, 0.2)
)
volcano_results$nlog10p <- -log10(volcano_results$pvalue)

repel_layers <- function(plot) {
  which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomTextRepel"),
               logical(1)))
}

testthat::test_that("top_n labels the smallest p-values on each side after cutoffs", {
  plot <- proteomicsUtils::makeVolcano(volcano_results, fc_cutoff = 1, top_n = 5)

  layers <- repel_layers(plot)
  testthat::expect_length(layers, 1L)
  labels <- ggplot2::layer_data(plot, i = layers[[1]])

  testthat::expect_equal(nrow(labels), 10L)
  testthat::expect_setequal(labels$label[labels$x > 0], paste0("Up", 2:6))
  testthat::expect_setequal(labels$label[labels$x < 0], paste0("Down", c(1:4, 6)))
})

testthat::test_that("top_n supports a custom label column and a side with fewer hits", {
  results <- volcano_results[c(1:6, 8), ]
  results$Accession <- paste0("P", seq_len(nrow(results)))
  results$pvalue <- NULL

  plot <- proteomicsUtils::makeVolcano(results, top_n = 2, label_col = "Accession")
  labels <- ggplot2::layer_data(plot, i = repel_layers(plot)[[1]])

  testthat::expect_equal(nrow(labels), 3L)
  testthat::expect_setequal(labels$label[labels$x > 0], c("P2", "P4"))
  testthat::expect_equal(labels$label[labels$x < 0], "P7")
})

testthat::test_that("makeVolcano omits point labels by default and with no eligible hits", {
  default_plot <- proteomicsUtils::makeVolcano(volcano_results)
  no_hits_plot <- proteomicsUtils::makeVolcano(volcano_results, fc_cutoff = 10, top_n = 5)

  testthat::expect_length(repel_layers(default_plot), 0L)
  testthat::expect_length(repel_layers(no_hits_plot), 0L)
})
