
inputData <- function(
    value_df,
    sample_mapping,
    character_cols
) {
    # perform data validation
    if (!is.data.frame(value_df)) {
        stop("value_df must be a data frame")
    }
    if (!is.data.frame(sample_mapping)) {
        stop("sample_mapping must be a data frame")
    }
    if (!all(character_cols %in% colnames(value_df))) {
        stop("All character_cols must be present in value_df")
    }
    if (sum(names(sample_mapping) %in% "Sample") != 1L) {
        stop("sample_mapping must contain exactly one column named 'Sample'")
    }


    sample_ids <- sample_mapping[["Sample"]]

    # Error handling for sample_mapping$Sample
    if (is.factor(sample_ids)) {
        sample_ids <- as.character(sample_ids)
    }
    if (!is.character(sample_ids) || !is.null(dim(sample_ids))) {
        stop("sample_mapping$Sample must be a character or factor vector of column names")
    }
    if (!length(sample_ids) || anyNA(sample_ids) || any(!nzchar(trimws(sample_ids)))) {
        stop("sample_mapping$Sample must contain at least one sample ID and no missing or blank IDs")
    }
    if (anyDuplicated(sample_ids)) {
        stop("Sample IDs in sample_mapping must be unique")
    }

    value_names <- names(value_df)

    # Error handling for value_df column names
    if (!all(sample_ids %in% value_names)) {
        stop("All samples in sample_mapping must be present in value_df")
    }
    if (any(sample_ids %in% value_names[duplicated(value_names)])) {
        stop("Each mapped sample must match exactly one column in value_df")
    }
    if (any(sample_ids %in% character_cols)) {
        stop("Mapped samples must not also appear in character_cols")
    }

    character_df <- value_df[, character_cols, drop = FALSE]
    numeric_df <- value_df[, sample_ids, drop = FALSE]
    
    if (!all(vapply(numeric_df, is.numeric, logical(1)))) {
        stop("All mapped sample columns in value_df must be numeric")
    }

    structure(
        list(
            character_df = character_df,
            numeric_df = numeric_df,
            sample_mapping = sample_mapping
        ),
        class = "inputData"
    )
}
