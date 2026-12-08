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
