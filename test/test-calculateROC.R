roc_cohorts <- list(
  control = rbind(P1 = c(2, 3, 4, NA), P2 = c(5, 6, 6, 7)),
  treated = rbind(P1 = c(3, 5, 4), P2 = c(6, 5, 7)),
  placebo = rbind(P1 = c(3, 4, 2), P2 = c(5, 5, 8))
)

testthat::test_that("cohort ROC uses individual samples for each selected feature and pair", {
  result <- proteomicsUtils::calculateROC(
    roc_cohorts, identifiers = "P1",
    contrasts = c("treated-control", other = "placebo-treated"), ci_level = 0.90
  )
  reference <- pROC::roc(controls = roc_cohorts$control["P1", ],
                         cases = roc_cohorts$treated["P1", ], quiet = TRUE)
  ci <- pROC::ci.auc(reference, conf.level = 0.90)
  treated <- subset(result, contrast == "treated_vs_control")

  testthat::expect_identical(unique(result$identifier), "P1")
  testthat::expect_identical(unique(result$contrast), c("treated_vs_control", "other"))
  testthat::expect_identical(unique(treated$control), "control")
  testthat::expect_identical(unique(treated$case), "treated")
  testthat::expect_equal(unique(treated$auc), as.numeric(reference$auc))
  testthat::expect_equal(unique(treated$ci_lower), as.numeric(ci[1L]))
  testthat::expect_equal(unique(treated$ci_upper), as.numeric(ci[3L]))
  testthat::expect_equal(treated$sensitivity, reference$sensitivities)
  testthat::expect_equal(treated$specificity, 1 - reference$specificities)
})

testthat::test_that("ROC accepts named cohorts and pair lists and defaults to all pairs", {
  result <- proteomicsUtils::calculateROC(
    control = as.data.frame(roc_cohorts$control), `low-dose` = roc_cohorts$treated,
    contrasts = list(c("control", "low-dose"))
  )
  all_pairs <- proteomicsUtils::calculateROC(roc_cohorts)

  testthat::expect_identical(unique(result$identifier), c("P1", "P2"))
  testthat::expect_identical(unique(result$contrast), "low-dose_vs_control")
  testthat::expect_identical(unique(all_pairs$contrast),
                             c("treated_vs_control", "placebo_vs_control", "placebo_vs_treated"))
  testthat::expect_error(
    proteomicsUtils::calculateROC(roc_cohorts, contrasts = "(treated+placebo)/2-control"),
    "must compare two cohorts"
  )
  empty <- proteomicsUtils::calculateROC(roc_cohorts, identifiers = character())
  testthat::expect_equal(nrow(empty), 0L)
  testthat::expect_named(empty, names(all_pairs))
})

testthat::test_that("existing positional and named predictor ROC calls still work", {
  predictors <- data.frame(P1 = c(2, 3, 4, 3, 5, 4))
  response <- c(0, 0, 0, 1, 1, 1)
  positional <- suppressMessages(proteomicsUtils::calculateROC(predictors, "P1", response, 0.90))
  named <- suppressMessages(proteomicsUtils::calculateROC(
    df = predictors, identifiers = "P1", target_vector = response, ci_level = 0.90
  ))

  testthat::expect_identical(positional, named)
  testthat::expect_named(named, c("identifier", "auc", "ci_lower", "ci_upper", "std_error",
                                 "sensitivity", "specificity"))
  testthat::expect_equal(unique(named$auc), 7 / 9)
})

testthat::test_that("held-out ROC uses test samples and keeps the training direction", {
  set.seed(44)
  control_train <- sample.int(7L, 4L)
  treated_train <- sample.int(7L, 4L)
  control_test <- setdiff(seq_len(7L), control_train)
  treated_test <- setdiff(seq_len(7L), treated_train)
  control <- treated <- numeric(7L)
  control[control_train] <- c(1, 2, 3, 4)
  treated[treated_train] <- c(5, 6, 7, 8)
  control[control_test] <- c(4, 5, 6)
  treated[treated_test] <- c(2, 3, 5)

  set.seed(44)
  cohort_roc <- proteomicsUtils::calculateROC(
    list(control = rbind(P1 = control), treated = rbind(P1 = treated)), train_fraction = 0.6
  )
  set.seed(44)
  predictor_roc <- proteomicsUtils::calculateROC(
    data.frame(P1 = c(control, treated)), "P1", rep(c(0, 1), each = 7L), train_fraction = 0.6
  )

  reference <- pROC::roc(controls = control[control_test], cases = treated[treated_test],
                         direction = "<", quiet = TRUE)
  testthat::expect_lt(unique(cohort_roc$auc), 0.5)
  testthat::expect_equal(unique(cohort_roc$auc), as.numeric(reference$auc))
  testthat::expect_equal(cohort_roc$sensitivity, reference$sensitivities)
  testthat::expect_equal(cohort_roc$specificity, 1 - reference$specificities)
  testthat::expect_equal(cohort_roc[names(predictor_roc)], predictor_roc)
})

testthat::test_that("train fractions and class sizes are validated", {
  testthat::expect_error(proteomicsUtils::calculateROC(roc_cohorts, train_fraction = 1),
                         "strictly between 0 and 1")
  inputs <- roc_cohorts[c("control", "treated")]
  inputs$treated <- inputs$treated[, 1L, drop = FALSE]
  testthat::expect_error(proteomicsUtils::calculateROC(inputs, train_fraction = 0.7),
                         "at least two samples")
})
