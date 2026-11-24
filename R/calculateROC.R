#' Calculate ROC Curves
#'
#' Calculates ROC curves and AUC confidence intervals for individual predictors
#' or for features measured across pairs of cohorts.
#'
#' @param ... Two or more numeric cohort data frames or matrices, or one named
#'   list of cohorts. Rows are the same features in the same order, and columns
#'   are sample replicates. Name the arguments to set cohort names, or use the
#'   cohort variable names. The original positional call
#'   \code{calculateROC(df, identifiers, target_vector, ci_level)} also works.
#' @param df A data frame with samples in rows and predictors in columns,
#'   for use with \code{target_vector}.
#' @param identifiers In cohort mode, feature row names to analyze. Defaults to
#'   all features and uses row numbers as identifiers when the first cohort has
#'   no row names. With \code{df} and \code{target_vector}, supply predictor
#'   column names.
#' @param target_vector A binary outcome vector aligned to the rows of \code{df}.
#' @param ci_level Confidence level for the AUC interval. Defaults to 0.95.
#' @param contrasts In cohort mode, \code{"all"} (default), pairwise expressions
#'   such as \code{c("treated-control", "treated-placebo")}, or a list such as
#'   \code{list(c("control", "treated"))}. As in \code{\link{performLIMMA}},
#'   expressions use syntactic cohort names, and vectors or lists can be named.
#'   The denominator or first group is the control. The numerator or second
#'   group is the case. Each contrast must compare exactly two cohorts.
#' @param train_fraction Fraction of each cohort or outcome class to allocate
#'   to training. The default, \code{NULL}, uses all samples for the ROC. With
#'   a value strictly between 0 and 1, the training samples determine the score
#'   direction and the test samples determine the reported curve, AUC, and
#'   confidence interval. Each class needs at least two samples. Training
#'   counts round down, with at least one sample allocated to each partition.
#'   The split is reused across features and contrasts. Call \code{set.seed()}
#'   before this function to reproduce the split.
#'
#' @return A long data frame with \code{identifier}, \code{auc}, \code{ci_lower},
#'   \code{ci_upper}, \code{std_error}, \code{sensitivity}, and \code{specificity}.
#'   The \code{specificity} column stores the false-positive rate (1 - specificity).
#'   Cohort calls also include \code{contrast}, \code{control}, and \code{case}.
#' @importFrom pROC roc ci.auc
#' @importFrom dplyr bind_rows
#' @export
#' @examples
#' control <- data.frame(c1 = c(2, 5), c2 = c(3, 6), c3 = c(4, 6),
#'                       row.names = c("P1", "P2"))
#' treated <- data.frame(t1 = c(3, 6), t2 = c(5, 5), t3 = c(4, 7),
#'                       row.names = c("P1", "P2"))
#' calculateROC(control, treated, contrasts = "treated-control")
#'
#' predictors <- data.frame(P1 = c(2, 3, 4, 3, 5, 4))
#' calculateROC(predictors, "P1", c(0, 0, 0, 1, 1, 1))
calculateROC <- function(..., df, identifiers = NULL, target_vector,
                         ci_level = 0.95, contrasts = "all", train_fraction = NULL) {
  if (!is.null(train_fraction) &&
      (!is.numeric(train_fraction) || is.complex(train_fraction) || length(train_fraction) != 1L ||
       !is.finite(train_fraction) || train_fraction <= 0 || train_fraction >= 1)) {
    stop("train_fraction must be NULL or a number strictly between 0 and 1")
  }
  args <- list(...)
  positional_predictors <- length(args) > 1L &&
    !is.data.frame(args[[2L]]) && !is.matrix(args[[2L]])
  if (!missing(df) || !missing(target_vector) || positional_predictors) {
    if (!missing(df)) {
      args$df <- df
    }
    if (!missing(identifiers)) {
      args$identifiers <- identifiers
    }
    if (!missing(target_vector)) {
      args$target_vector <- target_vector
    }
    if (!missing(ci_level)) {
      args$ci_level <- ci_level
    }
    args$train_fraction <- train_fraction
    return(do.call(calculate_predictor_roc, args))
  }

  cohorts <- resolve_cohort_arguments(args, as.list(substitute(list(...)))[-1L])
  if (length(cohorts) < 2L) {
    stop("calculateROC requires at least two cohorts in cohort mode")
  }
  validate_cohorts(cohorts)
  group_names <- names(cohorts)
  weights <- limma_contrast_weights(contrasts, group_names,
                                    make.names(group_names, unique = TRUE))
  is_pair <- function(column) {
    identical(sort(unname(column[column != 0])), c(-1, 1))
  }
  if (!all(apply(weights, 2L, is_pair))) {
    stop("Each ROC contrast must compare two cohorts with weights -1 and 1")
  }

  feature_names <- rownames(cohorts[[1L]])
  if (is.null(feature_names)) {
    feature_names <- as.character(seq_len(nrow(cohorts[[1L]])))
  }
  if (anyNA(feature_names) || any(!nzchar(feature_names)) || anyDuplicated(feature_names)) {
    stop("Cohort feature row names must be non-empty and unique")
  }
  if (is.null(identifiers)) {
    identifiers <- feature_names
  }
  if (!is.character(identifiers) || !all(identifiers %in% feature_names)) {
    stop("identifiers must be feature row names from the first cohort")
  }
  rows <- match(identifiers, feature_names)
  abundances <- lapply(cohorts, as_abundance_matrix)
  splits <- NULL
  if (!is.null(train_fraction)) {
    used_groups <- group_names[rowSums(abs(weights)) > 0]
    sample_counts <- vapply(abundances[used_groups], ncol, integer(1L))
    splits <- lapply(sample_counts, roc_sample_split, train_fraction = train_fraction)
  }
  empty_curve <- data.frame(identifier = character(), auc = numeric(), ci_lower = numeric(),
                            ci_upper = numeric(), std_error = numeric(), sensitivity = numeric(),
                            specificity = numeric())

  curves <- lapply(seq_len(ncol(weights)), function(j) {
    control <- group_names[weights[, j] == -1]
    case <- group_names[weights[, j] == 1]
    pair_curves <- lapply(seq_along(rows), function(i) {
      roc_group_curve(identifiers[i], ci_level,
                      controls = abundances[[control]][rows[i], ],
                      cases = abundances[[case]][rows[i], ],
                      control_split = splits[[control]], case_split = splits[[case]])
    })
    result <- dplyr::bind_rows(empty_curve, pair_curves)
    result$contrast <- rep(colnames(weights)[j], nrow(result))
    result$control <- rep(control, nrow(result))
    result$case <- rep(case, nrow(result))
    result
  })
  dplyr::bind_rows(curves)
}

calculate_predictor_roc <- function(df, identifiers, target_vector, ci_level = 0.95,
                                    train_fraction = NULL) {
  missing_cols <- setdiff(identifiers, colnames(df))
  if (length(missing_cols)) {
    warning("The following identifiers are not in 'df': ", paste(missing_cols, collapse = ", "))
  }
  if (!is.null(train_fraction)) {
    if (length(target_vector) != nrow(df)) {
      stop("target_vector must have one value per row of df")
    }
    class_rows <- split(seq_along(target_vector), target_vector, drop = TRUE)
    if (length(class_rows) != 2L) {
      stop("A train-test split requires exactly two outcome classes")
    }
    splits <- lapply(lengths(class_rows), roc_sample_split, train_fraction = train_fraction)
  }

  curves <- lapply(identifiers, function(identifier) {
    if (!identifier %in% colnames(df)) {
      warning("Column ", identifier, " not found in dataframe. Skipping.")
      return(NULL)
    }
    predictor <- df[[identifier]]
    if (!is.numeric(predictor)) {
      warning("Column ", identifier, " is not numeric. Skipping ROC calculation.")
      return(NULL)
    }
    if (!is.null(train_fraction)) {
      return(roc_group_curve(identifier, ci_level,
                             controls = predictor[class_rows[[1L]]],
                             cases = predictor[class_rows[[2L]]],
                             control_split = splits[[1L]], case_split = splits[[2L]]))
    }
    roc_curve_data(identifier, ci_level, response = target_vector, predictor = predictor)
  })
  dplyr::bind_rows(data.frame(), curves)
}

roc_sample_split <- function(n_samples, train_fraction) {
  if (n_samples < 2L) {
    stop("A train-test split requires at least two samples per cohort or outcome class")
  }
  n_train <- max(1L, min(n_samples - 1L, floor(n_samples * train_fraction)))
  train <- sample.int(n_samples, n_train)
  list(train = train, test = setdiff(seq_len(n_samples), train))
}

roc_group_curve <- function(identifier, ci_level, controls, cases, control_split, case_split) {
  if (is.null(control_split)) {
    return(roc_curve_data(identifier, ci_level, controls = controls, cases = cases, quiet = TRUE))
  }
  roc_curve_data(identifier, ci_level,
                 controls = controls[control_split$test], cases = cases[case_split$test],
                 training = list(controls = controls[control_split$train],
                                 cases = cases[case_split$train]), quiet = TRUE)
}

roc_curve_data <- function(identifier, ci_level, ..., training = NULL) {
  roc_obj <- tryCatch(
    {
      if (is.null(training)) {
        pROC::roc(...)
      } else {
        train_roc <- do.call(pROC::roc, c(training, list(quiet = TRUE, auc = FALSE)))
        if (inherits(train_roc, "roc")) {
          pROC::roc(..., direction = train_roc$direction)
        }
      }
    },
    error = function(e) {
      warning("Error calculating ROC for ", identifier, ": ", conditionMessage(e))
      NULL
    }
  )
  if (!inherits(roc_obj, "roc")) {
    return(NULL)
  }

  ci <- pROC::ci.auc(roc_obj, conf.level = ci_level)
  data.frame(
    identifier = identifier,
    auc = as.numeric(roc_obj$auc),
    ci_lower = as.numeric(ci[1L]),
    ci_upper = as.numeric(ci[3L]),
    std_error = as.numeric((ci[3L] - ci[1L]) / 3.92),
    sensitivity = roc_obj$sensitivities,
    specificity = 1 - roc_obj$specificities
  )
}
