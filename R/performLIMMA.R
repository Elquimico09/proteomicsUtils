#' Fit Limma Models and Test Cohort Contrasts
#'
#' Fits one linear model per feature to log2-scale abundance data and uses
#' limma's empirical Bayes moderation to test the requested contrasts.
#'
#' @param ... One `inputData` object, two or more numeric data frames or
#'   matrices, or a single named list of cohorts. Columns are sample replicates.
#'   With separate cohorts, rows must represent the same features in the same
#'   order. Name the arguments to set cohort names. Unnamed cohort arguments use
#'   the supplied variable names or expressions.
#' @param contrasts `"all"` (default) for every pairwise contrast, a character
#'   vector of limma expressions such as `c("treated-control", "(treated+placebo)/2-control")`,
#'   or a list of two-name vectors such as `list(c("control", "treated"))`.
#'   Pairs use the original group labels and test the second cohort minus the
#'   first. Expressions use group labels converted with
#'   `make.names(..., unique = TRUE)`.
#'   Name the vector or list to set custom output labels.
#' @param protein_info Optional atomic vector or data frame with one value or
#'   row per protein, in the same order as the cohort rows. A vector becomes a
#'   column named `protein_info`. Data frame column names must be non-empty,
#'   unique, and distinct from the sample and contrast column names. For
#'   `inputData`, defaults to the annotations in `character_df` when omitted.
#' @param group_col For `inputData`, the grouping column in `sample_mapping`.
#'   Defaults to `Group`, then `Condition` if present.
#' @return A list with `data` (protein information columns, if supplied,
#'   followed by sample columns in mapping order for `inputData` or cohort order
#'   for separate cohorts, and
#'   `log2fc_<contrast>`, `<contrast>_raw_pvalue`, and `<contrast>_pvalue`),
#'   `cohort_columns` (the sample columns for each cohort), `contrasts`
#'   (the numeric contrast weights with the original cohort names as rows),
#'   and `pvalue_df` (a wide data frame for [makeBoxplot()]).
#'   `<contrast>_pvalue` contains Benjamini-Hochberg adjusted p-values across
#'   features within each contrast. `pvalue_df` contains these adjusted values
#'   for pairwise contrasts under `<numerator>_vs_<denominator>_pvalue`,
#'   including when custom contrast labels are used in `data`. It uses the
#'   `protein_info` vector or its `Gene` column as `Gene` when supplied, and
#'   otherwise identifies proteins by the cohort row names.
#' @md
#' @export
#' @examples
#' control <- data.frame(c1 = c(2, 5), c2 = c(3, 6), c3 = c(4, 6))
#' treated <- data.frame(t1 = c(5, 6), t2 = c(7, 6), t3 = c(6, 7))
#' result <- performLIMMA(control, treated, contrasts = "treated-control")
#' result$data
#'
#' abundance <- cbind(control, treated)
#' mapping <- data.frame(Sample = names(abundance), Group = rep(c("control", "treated"), each = 3))
#' data <- inputData(abundance, mapping, character(0))
#' performLIMMA(data, contrasts = "treated-control")
performLIMMA <- function(..., contrasts = "all", protein_info = NULL, group_col = NULL) {
  args <- list(...)
  if (length(args) == 1L && inherits(args[[1L]], "inputData")) {
    data <- args[[1L]]
    samples <- data$numeric_df
    sample_groups <- input_data_sample_groups(data, names(samples), group_col)
    if (is.null(sample_groups)) {
      stop("Supply a 'Group' or 'Condition' column in sample_mapping, or set `group_col`.")
    }
    group_names <- unique(sample_groups)
    if (length(group_names) < 2L) {
      stop("performLIMMA requires at least two cohorts")
    }
    group <- factor(sample_groups, levels = group_names)
    result <- list(data = samples, cohort_columns = split(names(samples), group))
    if (missing(protein_info) && ncol(data$character_df) > 0L) {
      protein_info <- data$character_df
    }
  } else {
    if (!is.null(group_col)) {
      stop("`group_col` requires a single inputData object.")
    }
    cohorts <- resolve_cohort_arguments(args, as.list(substitute(list(...)))[-1L])
    if (length(cohorts) < 2L) {
      stop("performLIMMA requires at least two cohorts")
    }
    validate_cohorts(cohorts)
    result <- bind_cohort_data(cohorts)
    group_names <- names(cohorts)
    group <- factor(rep(group_names, lengths(result$cohort_columns)), levels = group_names)
  }

  if (!nrow(result$data)) {
    stop("Cohorts must contain at least one feature row")
  }
  abundances <- as_abundance_matrix(result$data)

  coefficient_names <- make.names(group_names, unique = TRUE)
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- coefficient_names
  weights <- limma_contrast_weights(contrasts, group_names, coefficient_names)

  fit <- limma::lmFit(abundances, design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, weights))
  add_contrast_results(result, weights, fit$coefficients, fit$p.value, protein_info)
}

add_contrast_results <- function(result, weights, log2fc, raw_pvalues, protein_info) {
  labels <- colnames(weights)
  logfc_columns <- sprintf("log2fc_%s", labels)
  raw_columns <- sprintf("%s_raw_pvalue", labels)
  adjusted_columns <- sprintf("%s_pvalue", labels)
  output_names <- c(logfc_columns, raw_columns, adjusted_columns)
  if (anyDuplicated(c(names(result$data), output_names))) {
    stop("Contrast labels produce conflicting output column names")
  }
  gene_ids <- NULL
  if (!is.null(protein_info)) {
    if (is.data.frame(protein_info)) {
      gene_ids <- protein_info[["Gene"]]
    } else {
      if (!is.atomic(protein_info) || !is.null(dim(protein_info))) {
        stop("protein_info must be a vector or data frame")
      }
      gene_ids <- unname(protein_info)
      protein_info <- data.frame(protein_info = gene_ids)
    }
    if (nrow(protein_info) != nrow(result$data)) {
      stop("protein_info must have one value or row per protein")
    }
    protein_columns <- names(protein_info)
    if (anyNA(protein_columns) || any(!nzchar(protein_columns)) ||
        anyDuplicated(c(protein_columns, names(result$data), output_names))) {
      stop("protein_info column names must be non-empty, unique, and distinct from sample and contrast column names")
    }
    data_columns <- c(protein_columns, names(result$data))
    result$data[protein_columns] <- protein_info
    result$data <- result$data[data_columns]
  }

  for (j in seq_along(labels)) {
    result$data[[logfc_columns[j]]] <- log2fc[, j]
    result$data[[raw_columns[j]]] <- raw_pvalues[, j]
    result$data[[adjusted_columns[j]]] <- stats::p.adjust(raw_pvalues[, j], method = "BH")
  }
  group_names <- names(result$cohort_columns)
  rownames(weights) <- group_names
  result$contrasts <- weights

  pair_labels <- vapply(seq_along(labels), function(j) {
    limma_pair_label(weights[, j], group_names)
  }, character(1L))
  pairwise <- !is.na(pair_labels) & !duplicated(pair_labels)
  pvalue_df <- as.data.frame(result$data[adjusted_columns[pairwise]])
  names(pvalue_df) <- sprintf("%s_pvalue", pair_labels[pairwise])
  if (!is.null(gene_ids)) {
    pvalue_df <- cbind(Gene = gene_ids, pvalue_df)
  }
  result$pvalue_df <- pvalue_df
  result
}

as_abundance_matrix <- function(data) {
  columns <- if (is.matrix(data)) as.data.frame(data) else data
  numeric_columns <- vapply(columns, function(column) {
    (is.numeric(column) && !is.complex(column)) ||
      (is.logical(column) && all(is.na(column)))
  }, logical(1L))
  if (!all(numeric_columns)) {
    stop("Cohorts must contain numeric abundance columns. Non-numeric columns: ",
         paste(names(columns)[!numeric_columns], collapse = ", "))
  }
  values <- as.matrix(data)
  if (any(is.infinite(values))) {
    stop("Cohort abundances must be finite or missing")
  }
  values
}

limma_contrast_weights <- function(contrasts, group_names, coefficient_names) {
  if (identical(contrasts, "all")) {
    contrasts <- utils::combn(group_names, 2L, simplify = FALSE)
  }
  labels <- names(contrasts)
  if (is.null(labels)) {
    labels <- rep("", length(contrasts))
  }
  if (!length(contrasts) || anyNA(labels)) {
    stop("Provide at least one contrast with a valid label")
  }

  if (is.character(contrasts) && !anyNA(contrasts) && all(nzchar(trimws(contrasts)))) {
    weights <- limma::makeContrasts(contrasts = unname(contrasts), levels = coefficient_names)
  } else if (is.list(contrasts) && !is.data.frame(contrasts)) {
    pairs <- vapply(contrasts, function(pair) {
      if (!is.character(pair) || length(pair) != 2L || anyNA(pair) ||
          pair[1L] == pair[2L]) {
        stop("Each contrast pair must contain two distinct cohort names")
      }
      indices <- match(pair, group_names)
      if (anyNA(indices)) {
        stop("Unknown cohort in contrast: ", paste(pair, collapse = " vs "))
      }
      indices
    }, integer(2L), USE.NAMES = FALSE)
    weights <- matrix(0, nrow = length(group_names), ncol = length(contrasts),
                      dimnames = list(coefficient_names, NULL))
    columns <- seq_len(ncol(weights))
    weights[cbind(pairs[1L, ], columns)] <- -1
    weights[cbind(pairs[2L, ], columns)] <- 1
  } else {
    stop('contrasts must be "all", a character vector of expressions, or a list of cohort pairs')
  }

  if (any(!is.finite(weights)) || any(colSums(abs(weights)) == 0)) {
    stop("Every contrast must have finite weights and at least one non-zero weight")
  }
  for (j in which(!nzchar(labels))) {
    pair_label <- limma_pair_label(weights[, j], group_names)
    labels[j] <- if (is.na(pair_label)) colnames(weights)[j] else pair_label
  }
  if (anyDuplicated(labels)) {
    stop("Contrast labels must be unique. Supply names to distinguish the contrasts")
  }
  colnames(weights) <- labels
  weights
}

limma_pair_label <- function(contrast, group_names) {
  if (identical(sort(unname(contrast[contrast != 0])), c(-1, 1))) {
    return(paste0(group_names[contrast == 1], "_vs_", group_names[contrast == -1]))
  }
  NA_character_
}

resolve_limma_plot_contrast <- function(result, contrast) {
  if (!is.list(result) || !is.data.frame(result$data) || !is.matrix(result$contrasts) ||
      !is.list(result$cohort_columns)) {
    stop("Supply a data frame or a result from performLIMMA().")
  }
  available <- colnames(result$contrasts)
  if (is.null(contrast) && length(available) == 1L) {
    contrast <- available[1L]
  }
  if (!is.character(contrast) || length(contrast) != 1L || !contrast %in% available) {
    stop("`contrast` must name one fitted contrast. Available contrasts: ",
         paste(available, collapse = ", "))
  }
  effects <- result$data[[paste0("log2fc_", contrast)]]
  pvalues <- result$data[[paste0(contrast, "_pvalue")]]
  if (is.null(effects) || is.null(pvalues)) {
    stop("The result is missing fold changes or adjusted p-values for contrast '", contrast, "'.")
  }

  weights <- result$contrasts[, contrast]
  list(name = contrast, log2fc = effects, pvalue = pvalues, groups = names(weights)[weights != 0])
}
