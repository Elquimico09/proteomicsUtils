#' Create Volcano Plot
#' @title Make Volcano Plot
#' @description
#' Creates a volcano plot from differential expression results.
#' @param df A data frame with \code{log2fc} and \code{nlog10p} columns, or a
#'   result from \code{performLIMMA()}.
#' @param fc_cutoff Fold change cutoff (default 0)
#' @param p_cutoff P-value cutoff (default 0.05)
#' @param top_n Maximum number of points to label on each side, ranked by
#'   smallest p-value among points that pass the cutoffs. Set to 0 (the default)
#'   to omit point labels.
#'   When `pvalue` is unavailable, ranking uses `nlog10p`.
#' @param label_col Name of the column to use for point labels. Defaults to
#'   `Gene` if present, or row names otherwise.
#' @param contrast For a LIMMA result, the exact name in \code{colnames(df$contrasts)}.
#'   Defaults to the only contrast if there is one. The plot uses the selected
#'   contrast's log2 fold changes and Benjamini-Hochberg adjusted p-values.
#' @return A ggplot2 object containing the volcano plot
#' @export
#' @examples
#' df <- data.frame(Gene = paste0("Gene", 1:20),
#'                  log2fc = rep(c(-2, 2), each = 10),
#'                  pvalue = seq(0.001, 0.02, length.out = 20))
#' df$nlog10p <- -log10(df$pvalue)
#' makeVolcano(df, fc_cutoff = 1, top_n = 5)
makeVolcano <- function(df, fc_cutoff = 0, p_cutoff = 0.05, top_n = 0,
                        label_col = NULL, contrast = NULL) {
  title <- NULL
  y_label <- expression(-log[10]*p)
  if (!is.data.frame(df)) {
    selected <- resolve_limma_plot_contrast(df, contrast)
    df <- df$data
    rows <- is.finite(selected$log2fc) & is.finite(selected$pvalue)
    if (!any(rows)) {
      stop("No proteins have finite fold changes and adjusted p-values for contrast '", selected$name, "'.")
    }
    df <- df[rows, , drop = FALSE]
    df$log2fc <- selected$log2fc[rows]
    df$pvalue <- selected$pvalue[rows]
    min_pvalue <- .Machine$double.xmin * .Machine$double.eps
    df$nlog10p <- -log10(pmax(df$pvalue, min_pvalue))
    title <- stringr::str_replace_all(selected$name, "_", " ")
    y_label <- expression(-log[10]("adjusted p"))
  } else if (!is.null(contrast)) {
    stop("`contrast` requires a result from performLIMMA().")
  }

  if (!("log2fc" %in% names(df))) {
    stop("Must have a columns named log2fc")
  }
  if (!("nlog10p" %in% names(df))) {
    stop("Must have a column named nlog10p")
  }
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
      top_n < 0 || top_n != floor(top_n)) {
    stop("top_n must be a non-negative whole number")
  }

  df <- df %>% 
    mutate(
      log2fc = ifelse(is.na(log2fc), 0, log2fc)
    )
  ymax <- ceiling(max(df$nlog10p, na.rm = TRUE) * 1.3)
  xmax <- ceiling(max(abs(df$log2fc), na.rm = TRUE) * 1.3)
  xmin <- -xmax
  x_lims <- max(xmax, abs(xmin))
  df <- df %>% 
    mutate(status = case_when(
      (nlog10p > -log10(p_cutoff)) & (log2fc >= fc_cutoff) ~ "Upregulated",
      (nlog10p > -log10(p_cutoff)) & (log2fc <= -fc_cutoff) ~ "Downregulated",
      TRUE ~ "Not Significant"
    ))
  volcanoPlot <- ggplot() +
    ggplot2::geom_point(data = df %>% dplyr::filter(status != "Significant"),
               aes(x = log2fc, y = nlog10p, color = factor(status)),
               alpha = 0.6, shape = 19, size = 2) +
    ggplot2::geom_point(data = df %>% dplyr::filter(status == "Significant"),
               aes(x = log2fc, y = nlog10p, color = factor(status)),
               alpha = 0.8, shape = 19, size = 3) +
    ggprism::theme_prism(base_size = 18) +
    theme(legend.position = "none",
          legend.title = ggplot2::element_blank(),
          legend.text = element_text(size = 14, face = "bold"),
          axis.title.y = element_text(size = 24, face = "bold"),
          axis.text = element_text(size = 18, face = "bold"),
          axis.title.x = element_text(size = 24, face = "bold"),
          axis.minor.ticks.length = ggplot2::rel(0.5),
          plot.title = element_text(size = 24, face = "bold")) +
    ggplot2::scale_color_manual(values = c("Upregulated" = "red2",
                                 "Downregulated" = "forestgreen",
                                 "Not Significant" = "darkgrey")) +
    labs(x = expression(log[2]*foldchange), y = y_label, title = title) +
    ggplot2::geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", color = "black",
               size = 0.75) 
  num_upregulated <- sum(df$status == "Upregulated")
  num_downregulated <- sum(df$status == "Downregulated")
  volcanoPlot <- volcanoPlot +
    ggplot2::geom_label(aes(x = (x_lims * 0.3), y = (ymax/2)), label = paste(num_upregulated),
              size = 5, fontface = "bold") +
    ggplot2::geom_label(aes(x = (-x_lims * 0.3), y = (ymax/2)), label = paste(num_downregulated),
              size = 5, fontface = "bold")
  if (fc_cutoff != 0) {
    volcanoPlot <- volcanoPlot +
      ggplot2::geom_vline(xintercept = c(-fc_cutoff, fc_cutoff),
                         linetype = "dashed", color = "black", size = 0.75)
  }

  if (top_n > 0) {
    if (is.null(label_col) && "Gene" %in% names(df)) {
      label_col <- "Gene"
    }
    if (!is.null(label_col) &&
        (!is.character(label_col) || length(label_col) != 1L ||
         !(label_col %in% names(df)))) {
      stop("label_col must name an existing column in df")
    }
    labels <- if (is.null(label_col)) rownames(df) else df[[label_col]]

    # Use the plotted values as a fallback for missing raw p-values.
    ranked_rows <- if ("pvalue" %in% names(df)) {
      pvalues <- ifelse(is.na(df$pvalue), 10^(-df$nlog10p), df$pvalue)
      order(pvalues, -df$nlog10p)
    } else {
      order(-df$nlog10p)
    }
    upregulated <- df$status == "Upregulated" & df$log2fc > 0
    downregulated <- df$status == "Downregulated" & df$log2fc < 0
    label_rows <- c(utils::head(ranked_rows[upregulated[ranked_rows]], top_n),
                    utils::head(ranked_rows[downregulated[ranked_rows]], top_n))
    if (length(label_rows) > 0L) {
      label_data <- df[label_rows, , drop = FALSE]
      label_data$label <- labels[label_rows]
      volcanoPlot <- volcanoPlot +
        ggrepel::geom_text_repel(data = label_data,
                                 aes(x = log2fc, y = nlog10p, label = label),
                                 max.overlaps = Inf)
    }
  }

  return(volcanoPlot)
}
