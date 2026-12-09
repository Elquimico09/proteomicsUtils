#' Create Boxplot with Significant Pairwise Comparisons
#' @title Make Boxplot
#' @description
#' Creates a boxplot for a gene or protein and adds significance brackets for
#' pairwise p-values below 0.05. With a `performLIMMA()` or `performANOVA()`
#' result, the plot uses the original cohort order and BH-adjusted pairwise
#' p-values. The y-axis has three, four, or five equal intervals, with ticks at
#' both limits and no scale expansion.
#' @param df A `performLIMMA()` or `performANOVA()` result, or a long-format
#'   data frame with at least `Treatment` and `Abundance` columns. If it has a
#'   `Gene` column, rows are filtered by `gene`.
#' @param pvalue_df For long-format input, a wide data frame with one row per
#'   gene identified by its `Gene` column or row name. Use numeric
#'   `<group1>_vs_<group2>_pvalue`
#'   columns for pairwise p-values. Existing `tukey_pvalue_<group1>_<group2>`
#'   columns from `performANOVA()` or `perform2WayANOVA()` also work and take
#'   precedence when both formats are supplied for a pair. Group names match
#'   `cohort_labels` in either order. P-values are used as supplied. Omit this
#'   argument to plot long-format data without significance brackets.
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
  make_abundance_plot(df, pvalue_df, cohort_labels, gene, tip_length, label_size,
                      id_col, id, brackets_outside, type = "box")
}

make_abundance_plot <- function(df, pvalue_df, cohort_labels, gene, tip_length,
                                label_size, id_col, id, brackets_outside, type,
                                jitter = FALSE) {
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
  observations <- df[visible, , drop = FALSE]
  cohort_tops <- tapply(observations$Abundance, observations$Treatment, max)
  min_y <- min(observations$Abundance)
  max_y <- max(observations$Abundance)

  if (type == "bar") {
    groups <- split(observations$Abundance, observations$Treatment, drop = TRUE)
    bar_stats <- do.call(rbind, lapply(groups, ggplot2::mean_se))
    bar_stats$Treatment <- factor(names(groups), levels = cohort_labels)

    # Error bars can extend past the observations in small cohorts.
    cohort_tops[names(groups)] <- pmax(cohort_tops[names(groups)], bar_stats$ymax, na.rm = TRUE)
    min_y <- min(0, min_y, bar_stats$ymin, na.rm = TRUE)
    max_y <- max(0, cohort_tops, na.rm = TRUE)
  }

  y_range <- max_y - min_y
  if (is.na(y_range) || y_range == 0) y_range <- 1

  ymin <- if (type == "bar" && min_y == 0) 0 else min_y - 0.05 * y_range
  ymax <- max_y + 0.05 * y_range

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Treatment, y = Abundance))
  if (type == "box") {
    p <- p + ggplot2::geom_boxplot(
      ggplot2::aes(fill = Treatment), width = 0.6, alpha = 0.6,
      color = "black", outlier.shape = NA
    )
  } else if (type == "bar") {
    p <- p + ggplot2::geom_col(
      data = bar_stats, mapping = ggplot2::aes(y = y, fill = Treatment),
      width = 0.6, alpha = 0.6, color = "black"
    ) + ggplot2::geom_errorbar(
      data = bar_stats, mapping = ggplot2::aes(y = y, ymin = ymin, ymax = ymax),
      width = 0.2, na.rm = TRUE
    )
  }

  if (type == "dot") {
    position <- if (jitter) ggbeeswarm::position_quasirandom(width = 0.15) else "identity"
    p <- p + ggplot2::geom_point(
      ggplot2::aes(fill = Treatment), data = observations, shape = 21, color = "black",
      size = 2, position = position, alpha = 0.75
    )
  } else {
    p <- p + ggplot2::geom_jitter(
      ggplot2::aes(fill = Treatment), shape = 21, color = "black", size = 2,
      width = 0.15, height = if (brackets_outside) 0 else NULL,
      alpha = if (type == "bar") 0.7 else 0.75
    )
  }

  pvalue_ann <- abundance_plot_comparisons(pvalue_df, gene, cohort_labels,
                                          cohort_tops, tip_length)
  if (!is.null(pvalue_ann) && is.null(tip_length)) {
    span <- match(pvalue_ann$group2, cohort_labels) - match(pvalue_ann$group1, cohort_labels)
    pvalue_ann <- pvalue_ann[order(span), , drop = FALSE]
  }

  if (!brackets_outside) {
    y_step <- max(0.08 * y_range, 0.25)
    y_base <- max_y + 0.08 * y_range
    ymax <- max_y + y_step
    if (!is.null(pvalue_ann)) {
      pvalue_ann$y.position <- y_base + (seq_len(nrow(pvalue_ann)) - 1) * y_step
      ymax <- max(pvalue_ann$y.position) + y_step
    }
  }

  y_breaks <- ggplot2::waiver()
  if (type %in% c("box", "dot")) {
    y_breaks <- abundance_plot_axis_breaks(ymin, ymax)
    ymin <- y_breaks[1L]
    ymax <- y_breaks[length(y_breaks)]
  }
  draw_outside <- brackets_outside && !is.null(pvalue_ann)
  if (draw_outside) {
    panel_range <- ymax - ymin
    y_step <- 0.08 * panel_range
    y_base <- ymax + 0.03 * panel_range
    pvalue_ann$y.position <- y_base + (seq_len(nrow(pvalue_ann)) - 1) * y_step
  }

  p <- p +
    ggprism::theme_prism(base_size = 12) +
    ggplot2::labs(title = gene, x = NULL, y = "Log2Abundance") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)) +
    ggplot2::coord_cartesian(ylim = c(ymin, ymax), clip = if (draw_outside) "off" else "on") +
    ggplot2::scale_y_continuous(breaks = y_breaks, expand = c(0, 0)) +
    ggplot2::theme(legend.position = "none")

  if (draw_outside) {
    # The title margin scales with the figure so taller panels leave more room.
    bracket_height <- (max(pvalue_ann$y.position) - ymax) / panel_range
    label_space <- 0.3 * min(0.3, 0.01 + 0.02 * max(label_size))
    title_gap <- (bracket_height + label_space) / (1 + bracket_height)
    p <- p + ggplot2::theme(plot.title = ggplot2::element_text(
      margin = ggplot2::margin(b = title_gap, unit = "npc")
    ))
  }

  color_values <- get0("colors", inherits = TRUE)
  if (is.atomic(color_values) && length(color_values) >= length(cohort_labels)) {
    p <- p + ggplot2::scale_fill_manual(values = color_values[seq_along(cohort_labels)])
  }

  if (!is.null(pvalue_ann)) {
    if (is.null(tip_length)) {
      legs <- abundance_plot_bracket_legs(pvalue_ann, cohort_tops, 0.025 * y_range, y_step / 2)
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

abundance_plot_axis_breaks <- function(ymin, ymax) {
  # Use whole units for broad ranges and decimal units for narrow ranges.
  unit <- 10^min(0, floor(log10((ymax - ymin) / 3)))
  lower <- floor(ymin / unit)
  span <- ceiling(ymax / unit) - lower
  divisions <- 3:5
  steps <- ceiling(span / divisions)
  spans <- divisions * steps
  closest <- which.min(spans)
  (lower + seq.int(0L, divisions[closest]) * steps[closest]) * unit
}

abundance_plot_comparisons <- function(pvalue_df, gene, cohort_labels, cohort_tops, tip_length) {
  if (is.null(pvalue_df) || length(cohort_labels) < 2L) {
    return(NULL)
  }

  if ("Gene" %in% names(pvalue_df)) {
    p_rows <- pvalue_df[which(pvalue_df$Gene == gene), , drop = FALSE]
  } else if (!is.null(rownames(pvalue_df))) {
    p_rows <- pvalue_df[rownames(pvalue_df) == gene, , drop = FALSE]
  } else {
    stop("Could not identify gene rows in `pvalue_df`. Add a `Gene` column or rownames.")
  }

  if (nrow(p_rows) == 0) {
    stop("Requested gene was not found in `pvalue_df`.")
  }

  pairs <- utils::combn(cohort_labels, 2L, simplify = FALSE)
  sig_rows <- lapply(pairs, function(pair) {
    if (is.null(tip_length) && anyNA(cohort_tops[pair])) {
      return(NULL)
    }

    tukey_columns <- paste0("tukey_pvalue_", pair, "_", rev(pair))
    pairwise_columns <- paste0(pair, "_vs_", rev(pair), "_pvalue")
    candidates <- c(tukey_columns, make.names(tukey_columns),
                    pairwise_columns, make.names(pairwise_columns))
    matched_columns <- intersect(candidates, names(p_rows))
    if (!length(matched_columns)) {
      return(NULL)
    }

    pval <- as.numeric(p_rows[[matched_columns[1L]]][1L])
    if (is.na(pval) || pval >= 0.05) {
      return(NULL)
    }

    data.frame(group1 = pair[1L], group2 = pair[2L], p.adj = pval,
               p.adj.signif = strrep("*", 1L + (pval < 0.01) + (pval < 0.001)))
  })
  do.call(rbind, sig_rows)
}

abundance_plot_bracket_legs <- function(brackets, cohort_tops, data_gap, bracket_gap) {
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
