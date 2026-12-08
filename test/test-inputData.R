testthat::test_that("inputData selects mapped samples by name in mapping order", {
  values <- data.frame(Accession = "P1", PeptideCount = 2L, Score = 100, s1 = 15, s2 = 18)
  mapping <- data.frame(Sample = factor(c("s2", "s1")), Condition = c("treated", "control"))
  result <- proteomicsUtils:::inputData(values, mapping, c("Accession", "PeptideCount"))

  testthat::expect_identical(result$numeric_df, values[c("s2", "s1")])
  testthat::expect_identical(result$character_df, values[c("Accession", "PeptideCount")])
  testthat::expect_identical(result$sample_mapping, mapping)
})

testthat::test_that("inputData rejects invalid sample mappings", {
  values <- data.frame(Accession = "P1", s1 = 15, s2 = 18)
  input <- function(mapping) proteomicsUtils:::inputData(values, mapping, "Accession")

  testthat::expect_error(input(data.frame(SampleID = "s1")), "column named 'Sample'")
  testthat::expect_error(input(data.frame(Sample = "s1", Sample = "s2", check.names = FALSE)),
                         "exactly one column named 'Sample'")
  testthat::expect_error(input(data.frame(Sample = 1)), "character or factor vector")
  testthat::expect_error(input(data.frame(Sample = character())), "at least one sample ID")
  testthat::expect_error(input(data.frame(Sample = c("s1", NA))), "missing or blank")
  testthat::expect_error(input(data.frame(Sample = "  ")), "missing or blank")
  testthat::expect_error(input(data.frame(Sample = c("s1", "s1"))), "must be unique")
  testthat::expect_error(input(data.frame(Sample = "typo")), "must be present")
  testthat::expect_error(input(data.frame(Sample = "Accession")), "appear in character_cols")
})

testthat::test_that("inputData rejects ambiguous abundance column names", {
  values <- data.frame(Accession = "P1", s1 = 15, s1 = 18, check.names = FALSE)
  testthat::expect_error(
    proteomicsUtils:::inputData(values, data.frame(Sample = "s1"), "Accession"),
    "exactly one column in value_df"
  )
})

testthat::test_that("preprocessing filters keep inputData protein rows aligned", {
  values <- data.frame(Description = c("Actin", "Keratin type I", "Tubulin", NA),
                       PeptideCount = 2:5, s1 = c(10, 20, 30, 40), s2 = c(11, 21, NA, 41))
  mapping <- data.frame(Sample = c("s2", "s1"), Condition = c("treated", "control"))
  input <- proteomicsUtils:::inputData(values, mapping, c("Description", "PeptideCount"))

  coverage <- proteomicsUtils::filterMissingValues(input, threshold = 0.7)
  testthat::expect_s3_class(coverage, "inputData")
  testthat::expect_identical(coverage$character_df, input$character_df[c(1, 2, 4), ])
  testthat::expect_identical(coverage$numeric_df, input$numeric_df[c(1, 2, 4), ])
  testthat::expect_identical(coverage$sample_mapping, mapping)

  filtered <- proteomicsUtils::filterKeratin(coverage)
  testthat::expect_s3_class(filtered, "inputData")
  testthat::expect_identical(filtered$character_df, input$character_df[1, ])
  testthat::expect_identical(filtered$numeric_df, input$numeric_df[1, ])
  testthat::expect_identical(filtered$sample_mapping, mapping)

  samples_only <- proteomicsUtils:::inputData(values, mapping, character(0))
  testthat::expect_error(proteomicsUtils::filterKeratin(samples_only), "Description")
})

testthat::test_that("normalizeData preserves sample names and protein metadata", {
  values <- data.frame(Description = c("Actin", "Tubulin"), PeptideCount = 2:3,
                       s1 = c(1, 3), s2 = c(8, 4), row.names = c("P1", "P2"))
  mapping <- data.frame(Sample = c("s2", "s1"))
  input <- proteomicsUtils:::inputData(values, mapping, c("Description", "PeptideCount"))
  quantile_values <- data.frame(s2 = c(5.5, 2.5), s1 = c(2.5, 5.5), row.names = rownames(values))
  expected <- list(log2quantile = log2(quantile_values), log2 = log2(input$numeric_df + 1),
                   quantile = quantile_values,
                   relative = data.frame(s2 = c(200 / 3, 100 / 3), s1 = c(25, 75),
                                         row.names = rownames(values)))

  for (method in names(expected)) {
    result <- proteomicsUtils::normalizeData(input, method)
    testthat::expect_s3_class(result, "inputData")
    testthat::expect_equal(result$numeric_df, expected[[method]])
    testthat::expect_identical(result$character_df, input$character_df)
    testthat::expect_identical(result$sample_mapping, mapping)
  }

  contaminants <- input
  contaminants$character_df$Description[] <- "Keratin"
  empty <- proteomicsUtils::filterKeratin(contaminants)
  testthat::expect_identical(proteomicsUtils::normalizeData(empty), empty)
  single <- proteomicsUtils:::inputData(values[1, ], mapping, "Description")
  testthat::expect_equal(unname(unlist(proteomicsUtils::normalizeData(single, "relative")$numeric_df)),
                         c(100, 100))
})

testthat::test_that("preprocessing still accepts data frames", {
  values <- data.frame(Description = c("Actin", "Keratin type I", "Tubulin"),
                       s1 = c(1, 2, 3), s2 = c(3, 1, NA))

  testthat::expect_identical(proteomicsUtils::filterMissingValues(values), values[1:2, ])
  testthat::expect_identical(proteomicsUtils::filterKeratin(values), values[c(1, 3), ])
  expected <- values
  expected[c("s1", "s2")] <- log2(values[c("s1", "s2")] + 1)
  testthat::expect_equal(proteomicsUtils::normalizeData(values, "log2"), expected)
})

testthat::test_that("extractGeneName adds gene and protein names to inputData annotations", {
  values <- data.frame(Description = c("Protein A OS=Species GN=GENE1", "Protein B OS=Species", NA),
                       s1 = c(12, 15, 19))
  mapping <- data.frame(Sample = "s1")
  input <- proteomicsUtils:::inputData(values, mapping, "Description")
  result <- proteomicsUtils::extractGeneName(input)

  testthat::expect_s3_class(result, "inputData")
  testthat::expect_identical(result$character_df$Gene, c("GENE1", NA_character_, NA_character_))
  testthat::expect_identical(result$character_df$Protein, c("Protein A", "Protein B", NA_character_))
  testthat::expect_identical(result$numeric_df, input$numeric_df)
  testthat::expect_identical(result$sample_mapping, mapping)
  testthat::expect_identical(proteomicsUtils::extractGeneName(input$character_df), result$character_df)

  samples_only <- proteomicsUtils:::inputData(values, mapping, character(0))
  testthat::expect_error(proteomicsUtils::extractGeneName(samples_only), "Description")
})

testthat::test_that("testNormality groups mapped samples using metadata", {
  values <- data.frame(s1 = c(1, 2), s2 = c(4, 3), s3 = c(5, 5),
                       s4 = c(11, 7), s5 = c(12, 8), s6 = c(18, 9))
  mapping <- data.frame(Sample = c("s4", "s1", "s5", "s2", "s6", "s3"),
                        Condition = rep(c("treated", "control"), 3),
                        Batch = rep("all", 6))
  input <- proteomicsUtils::inputData(values, mapping, character(0))

  result <- suppressMessages(proteomicsUtils::testNormality(input))
  testthat::expect_identical(names(result$group_results), c("treated", "control"))
  testthat::expect_equal(result$group_results$treated$pvalues[1], stats::shapiro.test(c(11, 12, 18))$p.value)
  testthat::expect_equal(result$group_results$control$pvalues[1], stats::shapiro.test(c(1, 4, 5))$p.value)

  by_batch <- suppressMessages(proteomicsUtils::testNormality(input, group_col = "Batch"))
  testthat::expect_identical(names(by_batch$group_results), "all")
  testthat::expect_error(proteomicsUtils::testNormality(input, group_col = "unknown"), "group_col")

  control <- values[c("s1", "s2", "s3")]
  treated <- values[c("s4", "s5", "s6")]
  legacy <- suppressMessages(proteomicsUtils::testNormality(control, treated))
  testthat::expect_identical(legacy$group_results, result$group_results[c("control", "treated")])
})

testthat::test_that("testNormality requires groups and checks replicate counts within each group", {
  values <- data.frame(s1 = 1, s2 = 2, s3 = 3, s4 = 4)
  mapping <- data.frame(Sample = names(values), Treatment = c("a", "b", "a", "b"))
  input <- proteomicsUtils::inputData(values, mapping, character(0))

  testthat::expect_error(proteomicsUtils::testNormality(input), "group_col")
  result <- suppressMessages(proteomicsUtils::testNormality(input, group_col = "Treatment"))
  testthat::expect_identical(names(result$group_results), c("a", "b"))
  testthat::expect_equal(vapply(result$group_results, function(group) group$valid_tests, numeric(1)),
                         c(a = 0, b = 0))
  testthat::expect_identical(result$recommendation, "UNDETERMINED")
  testthat::expect_true(is.na(result$overall_normal_proportion))
})

testthat::test_that("visualizeDist plots mapped samples in order and uses metadata groups", {
  values <- data.frame(Accession = c("P1", "P2", "P3"), s1 = 1:3,
                       s2 = 4:6, s3 = 7:9, Score = 8:10)
  mapping <- data.frame(Sample = c("s2", "s3", "s1"),
                        Group = c("treated", "control", "treated"), Batch = c("B", "A", "B"))
  input <- proteomicsUtils::inputData(values, mapping, "Accession")
  plot <- proteomicsUtils::visualizeDist(input, log_transform = FALSE)

  testthat::expect_identical(levels(plot$data$Sample), mapping$Sample)
  testthat::expect_identical(as.character(plot$data$Group[1:3]), mapping$Group)
  testthat::expect_equal(plot$data$Intensity[1:3], c(4, 7, 1))
  testthat::expect_silent(ggplot2::ggplot_build(plot))

  subset <- proteomicsUtils::visualizeDist(input, sample_cols = c("s3", "s2"), group_col = "Batch")
  testthat::expect_identical(levels(subset$data$Sample), c("s3", "s2"))
  testthat::expect_identical(as.character(subset$data$Group[1:2]), c("A", "B"))
  testthat::expect_equal(subset$data$Intensity[1:2], log2(c(7, 4) + 1))

  legacy <- proteomicsUtils::visualizeDist(data.frame(ID = c("P1", "P2"), Gene = c("A", "B"),
                                                      Score = 1:2, control1 = 3:4, acute1 = 5:6))
  testthat::expect_identical(levels(legacy$data$Sample), c("control1", "acute1"))
  testthat::expect_identical(legacy$data$Group[1:2], c("Control", "Acute"))
})
