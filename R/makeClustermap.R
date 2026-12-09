#' Create a Clustered Heatmap
#'
#' Given a numeric dataframe, creates a clustered heatmap with optional filtering
#' by p-value and log2 fold change. Automatically filters the data and generates
#' a ComplexHeatmap object with hierarchical clustering.
#' Sample names are hidden and the abundance color bar is vertical.
#'
#' @param df A data frame with numeric abundance columns, or a result from
#'   \code{performLIMMA()}. For a data frame, supply \code{pvalue} and
#'   \code{log2fc} columns if the corresponding filters are used.
#' @param scale Logical, whether to scale the data (default: TRUE).
#' @param show_rownames Logical, whether to show the row names (default: FALSE).
#' @param rownames Optional custom row labels. Defaults to \code{Gene} when
#'   present. For LIMMA results, \code{Accession} and \code{protein_info} are
#'   also tried before falling back to row names.
#' @param p_cutoff Numeric p-value cutoff. For LIMMA results, uses
#'   Benjamini-Hochberg adjusted p-values. Defaults to NULL (no p-value filter).
#' @param log2fc_cutoff Minimum absolute log2 fold change. Defaults to NULL
#'   (no fold-change filter).
#' @param col Color mapping for the heatmap. Default is green-black-red scale from -2 to 2.
#' @param width Unit, the width of the heatmap (default: NULL for automatic).
#' @param height Unit, the height of the heatmap (default: NULL for automatic).
#' @param contrast For a LIMMA result, the exact name in \code{colnames(df$contrasts)}.
#'   Defaults to the only contrast if there is one. The heatmap shows samples
#'   from cohorts with nonzero weights in the selected contrast.
#' @param sample_groups Optional sample group labels for the top color strip.
#'   Supply one label per displayed column, or a vector named by sample ID.
#'   LIMMA results use their fitted cohort labels by default.
#' @param group_colors Optional named vector of colors keyed by group label.
#'
#' @return A ComplexHeatmap object containing the clustered heatmap.
#'
#' @export
#'
#' @examples
#' # Basic heatmap
#' makeClustermap(results_df)
#'
#' # Heatmap with custom cutoffs
#' makeClustermap(results_df, p_cutoff = 0.01, log2fc_cutoff = 2)
makeClustermap <- function(df, scale = TRUE, show_rownames = FALSE, rownames = NULL,
                           p_cutoff = NULL, log2fc_cutoff = NULL,
                           col = circlize::colorRamp2(c(-2, 0, 2), c("green", "black", "red")),
                           width = NULL, height = NULL, contrast = NULL,
                           sample_groups = NULL, group_colors = NULL) {
  title <- ""
  cohort_groups <- NULL
  if (is.data.frame(df)) {
    if (!is.null(contrast)) {
      stop("`contrast` requires a result from performLIMMA().")
    }
    required_cols <- c(if (!is.null(p_cutoff)) "pvalue", if (!is.null(log2fc_cutoff)) "log2fc")
    missing_cols <- setdiff(required_cols, names(df))
    if (length(missing_cols)) {
      stop("Input df is missing required column(s): ", paste(missing_cols, collapse = ", "),
           ". Run convertFormat() first.")
    }
    pvalues <- df[["pvalue"]]
    effects <- df[["log2fc"]]
    samples <- names(df)[vapply(df, is.numeric, logical(1))]
    samples <- setdiff(samples, c("log2fc", "pvalue", "foldchange", "nlog10p"))
    samples <- samples[!grepl("foldchange|pvalue|nlog10p", samples, ignore.case = TRUE)]
    label_cols <- intersect("Gene", names(df))
  } else {
    selected <- resolve_limma_plot_contrast(df, contrast)
    cohorts <- df$cohort_columns[selected$groups]
    samples <- unlist(cohorts, use.names = FALSE)
    if (is.null(sample_groups)) {
      sample_groups <- rep(names(cohorts), lengths(cohorts))
      cohort_groups <- names(df$cohort_columns)
    }
    all_samples <- unlist(df$cohort_columns, use.names = FALSE)
    df <- df$data
    pvalues <- selected$pvalue
    effects <- selected$log2fc
    label_cols <- intersect(c("Gene", "Accession", "protein_info"), setdiff(names(df), all_samples))
    title <- selected$name
  }

  keep <- rep(TRUE, nrow(df))
  if (!is.null(p_cutoff)) {
    keep <- keep & pvalues < p_cutoff
  }
  if (!is.null(log2fc_cutoff)) {
    keep <- keep & abs(effects) >= log2fc_cutoff
  }
  rows <- which(keep)
  if (!length(samples)) {
    stop("No sample abundance columns are available for the heatmap.")
  }
  annotation <- clustermap_group_annotation(samples, sample_groups, group_colors, cohort_groups)

  labels <- rownames
  if (is.null(labels)) {
    labels <- if (length(label_cols)) df[[label_cols[1L]]] else base::rownames(df)
  }
  if (length(labels) == nrow(df)) {
    labels <- labels[rows]
  } else if (length(labels) != length(rows)) {
    stop("`rownames` must have one label per input or displayed row.")
  }

  abundance <- as.matrix(df[rows, samples, drop = FALSE])
  rownames(abundance) <- labels
  if (scale) {
    abundance <- scale_matrix_rows(abundance, add_attr = FALSE)
    abundance[is.na(abundance)] <- 0
  }

  if (show_rownames) {
    border_style <- grid::gpar(col = "black")
    legend_style <- list(border = TRUE, font_size = 8)
  } else {
    border_style <- grid::gpar(col = "black", lwd = 2)
    legend_style <- list(labels_gp = grid::gpar(fontsize = 12, fontface = "bold"))
  }
  legend <- c(list(title = if (scale) "Z-Score" else "Abundance", at = c(-2, 0, 2),
                   labels = c("-2", "0", "2"), direction = "vertical"),
              legend_style)
  ComplexHeatmap::Heatmap(abundance, cluster_columns = FALSE, col = col,
                          column_title = title, show_row_names = show_rownames,
                          show_column_names = FALSE, top_annotation = annotation,
                          row_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
                          width = width, height = height, border_gp = border_style,
                          heatmap_legend_param = legend)
}

clustermap_group_annotation <- function(samples, sample_groups, group_colors, cohort_groups) {
  if (is.null(sample_groups)) {
    if (!is.null(group_colors)) {
      stop("`group_colors` requires sample group labels.")
    }
    return(NULL)
  }
  if (!is.atomic(sample_groups) || !is.null(dim(sample_groups))) {
    stop("`sample_groups` must be a vector of group labels.")
  }
  if (!is.null(names(sample_groups))) {
    if (anyDuplicated(names(sample_groups))) {
      stop("`sample_groups` must have unique sample names.")
    }
    sample_groups <- sample_groups[samples]
  }
  groups <- as.character(sample_groups)
  if (length(groups) != length(samples) || anyNA(groups) || any(!nzchar(trimws(groups)))) {
    stop("`sample_groups` must provide one nonblank group label for each displayed sample.")
  }

  levels <- unique(groups)
  if (is.null(group_colors)) {
    palette_groups <- if (is.null(cohort_groups)) levels else cohort_groups
    group_colors <- stats::setNames(grDevices::hcl.colors(length(palette_groups), "Dark 3"),
                                   palette_groups)
  } else if (!is.character(group_colors) || anyDuplicated(names(group_colors)) ||
             !all(levels %in% names(group_colors)) || anyNA(group_colors[levels])) {
    stop("`group_colors` must provide a named color for every displayed group.")
  }
  ComplexHeatmap::HeatmapAnnotation(Group = factor(groups, levels = levels),
                                    col = list(Group = group_colors[levels]),
                                    show_annotation_name = FALSE)
}
