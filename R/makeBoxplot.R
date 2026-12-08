#' Create Boxplot with Significant Pairwise Comparisons
#' @title Make Boxplot
#' @description
#' Creates a boxplot for a gene or protein and adds significance brackets for
#' pairwise p-values below 0.05. With a `performLIMMA()` or `performANOVA()`
#' result, the plot uses the original cohort order and BH-adjusted pairwise
#' p-values.
#' @param df A `performLIMMA()` or `performANOVA()` result, or a long-format
#'   data frame with at least `Treatment` and `Abundance` columns. If it has a
#'   `Gene` column, rows are filtered by `gene`.
#' @param pvalue_df For long-format input, a wide data frame with one row per
#'   gene identified by its `Gene` column or row name. Use numeric
#'   `<group1>_vs_<group2>_pvalue`
#'   columns for pairwise p-values. Existing `tukey_pvalue_<group1>_<group2>`
#'   columns from `performANOVA()` or `perform2WayANOVA()` also work and take
#'   precedence when both formats are supplied for a pair. Group names match
#'   `cohort_labels` in either order. P-values are used as supplied.
#' @param cohort_labels For long-format input, cohort labels in plotting order.
#' @param gene For long-format input, the gene name to plot.
#' @param tip_length `NULL` (default) draws each bracket leg down toward the
#'   highest plotted value in its cohort. Supply a numeric value for fixed
#'   tip lengths, or `0` for horizontal bars.
#' @param label_size Numeric label size for significance annotations (default 5).
#' @param id_col For LIMMA or ANOVA input, the name of a column supplied in
#'   `protein_info`. Use `"protein_info"` if a vector was supplied.
#' @param id For LIMMA or ANOVA input, the value that identifies a single row in
#'   `id_col`. The column name and ID can also be passed as the second and
#'   third positional arguments.
#' @param brackets_outside Logical. Draw significance brackets above the
#'   y-axis limits (default `TRUE`). Use `FALSE` to include them within the
#'   panel and extend the y-axis.
#' @return A ggplot2 object containing the boxplot.
#' @export
#' @examples
#' control <- data.frame(c1 = c(2, 5), c2 = c(3, 6), c3 = c(4, 6))
#' treated <- data.frame(t1 = c(5, 6), t2 = c(7, 6), t3 = c(6, 7))
#' proteins <- data.frame(Accession = c("P12345", "P67890"))
#' result <- performLIMMA(control, treated, protein_info = proteins)
#' makeBoxplot(result, id_col = "Accession", id = "P12345")
#'
#' # pvalue_df <- data.frame(Gene = "ACTB", control_vs_treated_pvalue = 0.004)
#' # makeBoxplot(gene_long, pvalue_df, c("control", "treated"), "ACTB")
makeBoxplot <- function(df, pvalue_df = NULL, cohort_labels = NULL, gene = NULL,
                        tip_length = NULL, label_size = 5, id_col = NULL, id = NULL,
                        brackets_outside = TRUE) {
  if (is.list(df) && !is.data.frame(df)) {
    if (!is.data.frame(df$data) || !length(df$cohort_columns) || !is.data.frame(df$pvalue_df)) {
      stop("Supply a result from performLIMMA() or performANOVA() with data, cohort_columns, and pvalue_df.")
    }
    if (is.null(id_col)) id_col <- pvalue_df
    if (is.null(id)) id <- cohort_labels

    samples <- unlist(df$cohort_columns, use.names = FALSE)
    # Protein information columns precede the sample columns.
    first_sample <- match(samples[1L], names(df$data))
    protein_columns <- names(df$data)[seq_len(first_sample - 1L)]
    if (!is.character(id_col) || length(id_col) != 1L || !id_col %in% protein_columns) {
      stop("`id_col` must name a column supplied in `protein_info`.")
    }
    if (!is.atomic(id) || length(id) != 1L || anyNA(id)) {
      stop("`id` must be a single non-missing value.")
    }
    ids <- df$data[[id_col]]
    if (!is.atomic(ids) || !is.null(dim(ids))) {
      stop("`id_col` must contain one ID per row.")
    }
    row <- which(ids == id)
    if (length(row) != 1L) {
      stop("`id` must match exactly one row in `", id_col, "`; found ", length(row), ".")
    }

    abundance <- unlist(df$data[row, samples, drop = FALSE], use.names = FALSE)
    if (all(is.na(abundance))) {
      stop("No abundance values available for the requested ID.")
    }
    cohort_labels <- names(df$cohort_columns)
    gene <- as.character(id)
    pvalue_df <- df$pvalue_df[row, , drop = FALSE]
    pvalue_df$Gene <- gene
    df <- data.frame(Treatment = rep(cohort_labels, lengths(df$cohort_columns)),
                     Abundance = abundance)
  }

  if (!all(c("Treatment", "Abundance") %in% names(df))) {
    stop("`df` must contain `Treatment` and `Abundance` columns.")
  }

  if ("Gene" %in% names(df)) {
    df <- df[df$Gene == gene, , drop = FALSE]
  }

  if (nrow(df) == 0) {
    stop("No rows available to plot for the requested gene.")
  }

  df <- df[df$Treatment %in% cohort_labels, , drop = FALSE]
  if (nrow(df) == 0) {
    stop("No rows in `df` matched the provided `cohort_labels`.")
  }

  df$Treatment <- factor(df$Treatment, levels = cohort_labels)
  visible <- is.finite(df$Abundance)
  if (!any(visible)) {
    stop("No finite abundance values available for the requested plot.")
  }
  cohort_tops <- tapply(df$Abundance[visible], df$Treatment[visible], max)

  if ("Gene" %in% names(pvalue_df)) {
    p_rows <- pvalue_df[pvalue_df$Gene == gene, , drop = FALSE]
  } else if (!is.null(rownames(pvalue_df))) {
    p_rows <- pvalue_df[rownames(pvalue_df) == gene, , drop = FALSE]
  } else {
    stop("Could not identify gene rows in `pvalue_df`. Add a `Gene` column or rownames.")
  }

  if (nrow(p_rows) == 0) {
    stop("Requested gene was not found in `pvalue_df`.")
  }

  p_row <- p_rows[1, , drop = FALSE]

  p_to_signif <- function(p) {
    if (is.na(p)) return("")
    if (p < 0.001) return("***")
    if (p < 0.01) return("**")
    if (p < 0.05) return("*")
    ""
  }

  pair_mat <- utils::combn(cohort_labels, 2)
  sig_rows <- list()

  pvalue_columns <- names(p_row)
  for (j in seq_len(ncol(pair_mat))) {
    g1 <- pair_mat[1, j]
    g2 <- pair_mat[2, j]
    if (is.null(tip_length) && anyNA(cohort_tops[c(g1, g2)])) {
      next
    }

    tukey_columns <- paste0("tukey_pvalue_", c(g1, g2), "_", c(g2, g1))
    pairwise_columns <- paste0(c(g1, g2), "_vs_", c(g2, g1), "_pvalue")
    candidates <- c(tukey_columns, make.names(tukey_columns),
                    pairwise_columns, make.names(pairwise_columns))
    matched_columns <- intersect(candidates, pvalue_columns)
    if (!length(matched_columns)) {
      next
    }

    pval <- as.numeric(p_row[[matched_columns[1L]]][1L])
    if (!is.na(pval) && pval < 0.05) {
      sig_rows[[length(sig_rows) + 1]] <- data.frame(
        group1 = g1,
        group2 = g2,
        p.adj = pval,
        p.adj.signif = p_to_signif(pval),
        stringsAsFactors = FALSE
      )
    }
  }

  min_y <- min(df$Abundance[visible])
  max_y <- max(df$Abundance[visible])
  y_range <- max_y - min_y
  if (is.na(y_range) || y_range == 0) y_range <- 1

  ymin <- min_y - 0.05 * y_range
  ymax <- max_y + 0.05 * y_range
  if (brackets_outside) {
    panel_range <- ymax - ymin
    y_step <- 0.08 * panel_range
    y_base <- ymax + 0.03 * panel_range
  } else {
    y_step <- max(0.08 * y_range, 0.25)
    y_base <- max_y + 0.08 * y_range
    ymax <- max_y + y_step
  }

  pvalue_ann <- NULL
  if (length(sig_rows) > 0) {
    pvalue_ann <- do.call(rbind, sig_rows)
    if (is.null(tip_length)) {
      span <- match(pvalue_ann$group2, cohort_labels) - match(pvalue_ann$group1, cohort_labels)
      pvalue_ann <- pvalue_ann[order(span), , drop = FALSE]
    }
    pvalue_ann$y.position <- y_base + (seq_len(nrow(pvalue_ann)) - 1) * y_step
    if (!brackets_outside) {
      ymax <- max(pvalue_ann$y.position) + y_step
    }
  }
  draw_outside <- brackets_outside && !is.null(pvalue_ann)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Treatment, y = Abundance)) +
    ggplot2::geom_boxplot(
      ggplot2::aes(fill = Treatment),
      width = 0.6,
      alpha = 0.6,
      color = "black",
      outlier.shape = NA
    ) +
    ggplot2::geom_jitter(
      ggplot2::aes(fill = Treatment),
      shape = 21,
      color = "black",
      size = 1.5,
      width = 0.2,
      height = if (brackets_outside) 0 else NULL,
      alpha = 0.75
    ) +
    ggprism::theme_prism(base_size = 8) +
    ggplot2::labs(title = gene, x = NULL, y = "Log2Abundance") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)) +
    ggplot2::coord_cartesian(ylim = c(ymin, ymax), clip = if (draw_outside) "off" else "on") +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::theme(legend.position = "none")

  if (draw_outside) {
    # The title margin scales with the figure so taller panels leave more room.
    bracket_height <- (max(pvalue_ann$y.position) - ymax) / panel_range
    label_space <- 0.3*min(0.3, 0.01 + 0.02 * max(label_size))
    title_gap <- (bracket_height + label_space) / (1 + bracket_height)
    p <- p + ggplot2::theme(plot.title = ggplot2::element_text(
      margin = ggplot2::margin(b = title_gap, unit = "npc")
    ))
  }

  if (exists("colors", inherits = TRUE)) {
    color_values <- get("colors", inherits = TRUE)
    if (length(color_values) >= length(cohort_labels)) {
      p <- p + ggplot2::scale_fill_manual(values = color_values[seq_along(cohort_labels)])
    }
  }

  if (!is.null(pvalue_ann) && nrow(pvalue_ann) > 0) {
    if (is.null(tip_length)) {
      legs <- boxplot_bracket_legs(pvalue_ann, cohort_tops, 0.025 * y_range, y_step / 2)
    }
    p <- p + ggprism::add_pvalue(
      pvalue_ann,
      label = "p.adj.signif",
      y.position = "y.position",
      tip.length = if (is.null(tip_length)) 0 else tip_length,
      bracket.size = 0.3,
      label.size = label_size
    )
    if (is.null(tip_length)) {
      p <- p + ggplot2::geom_segment(
        data = legs, mapping = ggplot2::aes(x = cohort, xend = cohort, y = bottom, yend = top),
        inherit.aes = FALSE, linewidth = 0.3
      )
    }
  }

  return(p)
}

boxplot_bracket_legs <- function(brackets, cohort_tops, data_gap, bracket_gap) {
  cohort_labels <- names(cohort_tops)
  left <- match(brackets$group1, cohort_labels)
  right <- match(brackets$group2, cohort_labels)
  cohorts <- c(brackets$group1, brackets$group2)
  tops <- rep(brackets$y.position, 2L)
  positions <- c(left, right)
  bottoms <- vapply(seq_along(cohorts), function(i) {
    # Stop above any lower bracket that spans this leg's cohort.
    lower <- brackets$y.position < tops[i] & left <= positions[i] & right >= positions[i]
    max(cohort_tops[cohorts[i]] + data_gap, brackets$y.position[lower] + bracket_gap)
  }, numeric(1L))
  data.frame(cohort = cohorts, bottom = bottoms, top = tops)
}
