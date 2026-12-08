##' Visualize Sample Intensity Distributions
##'
##' Creates a violin/boxplot visualization of per-sample intensity distributions.
##' Optionally applies a log2 transform and groups samples using metadata or
##' sample name prefixes.
##'
##' @param data A data frame containing sample intensity columns or an
##'   \code{inputData} object.
##' @param log_transform Logical; if TRUE (default) apply log2(x + 1).
##' @param sample_cols Character vector of sample column names. If NULL, uses
##'   mapped samples in order for \code{inputData}, or numeric columns from
##'   column 4 onward for a data frame.
##' @param group_col For \code{inputData}, the name of a grouping column in
##'   \code{sample_mapping}. Defaults to \code{Group}, then \code{Condition}
##'   if available. With neither column, groups are inferred from sample prefixes.
##'
##' @return A ggplot object.
##'
##' @examples
##' # visualizeDist(df)
##' # visualizeDist(df, log_transform = FALSE, sample_cols = c("control1", "control2"))
##'
##' @importFrom dplyr %>% mutate case_when
##' @importFrom tidyr pivot_longer
##' @importFrom ggplot2 ggplot aes geom_violin geom_boxplot scale_fill_manual
##' @importFrom ggplot2 labs theme_minimal theme element_text
##' @export
visualizeDist <- function(data, log_transform = TRUE, sample_cols = NULL, group_col = NULL) {
  input_data <- inherits(data, "inputData")
  if (!input_data && !is.null(group_col)) {
    stop("`group_col` requires an inputData object.")
  }
  abundance <- if (input_data) data$numeric_df else data
  if (is.null(sample_cols)) {
    sample_cols <- names(abundance)
    if (!input_data) {
      sample_cols <- sample_cols[seq_along(sample_cols) >= 4L &
                                  vapply(abundance, is.numeric, logical(1))]
    }
  }
  if (!length(sample_cols)) {
    stop("No sample columns to plot.")
  }
  sample_data <- abundance[, sample_cols, drop = FALSE]
  sample_cols <- names(sample_data)
  groups <- if (input_data) input_data_sample_groups(data, sample_cols, group_col) else NULL
  
  # Optional log2 transformation (common for proteomics intensity data)
  if (log_transform) {
    sample_data <- log2(sample_data + 1)
    y_label <- "Log2(Intensity + 1)"
  } else {
    y_label <- "Intensity"
  }
  
  # Pivot to long format for ggplot
  long_data <- sample_data %>%
    pivot_longer(cols = dplyr::everything(),
                 names_to = "Sample",
                 values_to = "Intensity") %>%
    mutate(Sample = factor(Sample, levels = sample_cols))  # Preserve order
  
  if (is.null(groups)) {
    long_data$Group <- case_when(
      grepl("^control", long_data$Sample) ~ "Control",
      grepl("^chronic", long_data$Sample) ~ "Chronic",
      grepl("^acute", long_data$Sample) ~ "Acute",
      TRUE ~ "Other"
    )
  } else {
    long_data$Group <- factor(groups[as.integer(long_data$Sample)], levels = unique(groups))
  }
  
  # Create violin plot
  p <- ggplot(long_data, aes(x = Sample, y = Intensity, fill = Group)) +
    geom_violin(trim = FALSE, scale = "width", alpha = 0.7) +
    geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.5) +
    labs(x = "Sample", y = y_label, title = "Sample Intensity Distribution") +
    ggprism::theme_prism(base_size = 14) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
          legend.position = "top")
  if (is.null(groups)) {
    p <- p + scale_fill_manual(values = c(Control = "#4DAF4A", Chronic = "#E41A1C",
                                         Acute = "#377EB8", Other = "grey50"))
  }
  p
}
