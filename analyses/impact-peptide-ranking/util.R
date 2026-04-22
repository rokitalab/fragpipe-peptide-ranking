validate_required_cols <- function(df, cols) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "Missing required columns for strict NA validation: ",
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

validate_no_na <- function(
  df,
  cols,
  id_col = "PeptideSequence",
  max_examples = 10,
  extra_context_cols = character()
) {
  na_counts <- vapply(cols, function(col) sum(is.na(df[[col]])), numeric(1))
  bad_cols <- names(na_counts[na_counts > 0])

  if (length(bad_cols) == 0) {
    return(invisible(TRUE))
  }

  context_cols <- unique(c(id_col, bad_cols, extra_context_cols))

  bad_rows <- df %>%
    dplyr::filter(dplyr::if_any(dplyr::all_of(bad_cols), is.na)) %>%
    dplyr::select(dplyr::any_of(context_cols)) %>%
    head(max_examples)

  stop(
    paste0(
      "strict_na validation failed. NA detected in columns: ",
      paste(sprintf("%s=%d", bad_cols, na_counts[bad_cols]), collapse = ", "),
      "\nExample rows with NA:\n",
      paste(capture.output(print(bad_rows, n = nrow(bad_rows))), collapse = "\n")
    ),
    call. = FALSE
  )
}
