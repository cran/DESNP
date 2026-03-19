DeltaSNPindex <- function(
  snpindex_input,
  meta_file = NULL,
  filter_deltaSNP = TRUE,
  deltaSNP_threshold = 0.5,
  filter_direction  = c("both", "greater", "lesser"),
  column_filter     = c("all", "any")
) {

  filter_direction <- match.arg(filter_direction)
  column_filter    <- match.arg(column_filter)

  if (is.character(snpindex_input)) {
    if (!file.exists(snpindex_input)) stop("File does not exist: ", snpindex_input)
    snp_df <- read.table(snpindex_input, header = TRUE, sep = "\t", check.names = FALSE)
  } else if (is.data.frame(snpindex_input)) {
    snp_df <- snpindex_input
  } else {
    stop("snpindex_input must be file path or data frame")
  }

  delta_cols <- character()
  snpindex_cols <- grep("^SNPindex_", colnames(snp_df), value = TRUE)
  if (length(snpindex_cols) < 2)
    stop("At least two SNPindex_ columns are required to compute delta SNP-index.")

  if (!is.null(meta_file)) {

    column_map <- read.table(meta_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    if (!all(c("column", "condition") %in% colnames(column_map))) {
      stop("Meta file must contain columns: column, condition")
    }

    if (!"group" %in% colnames(column_map)) column_map$group <- "G1"

    for (grp in unique(column_map$group)) {
      grp_info <- column_map[column_map$group == grp, ]
      if (nrow(grp_info) < 2) next

      if (nrow(grp_info) == 2) {
        grp_info <- grp_info[order(grp_info$condition), ]
        col1 <- grp_info$column[1]
        col2 <- grp_info$column[2]
        dcol <- paste0("delta_snp_index_", grp)
        snp_df[[dcol]] <- snp_df[[col2]] - snp_df[[col1]]
        delta_cols <- c(delta_cols, dcol)

      } else {
        pairs <- utils::combn(seq_len(nrow(grp_info)), 2)
        for (i in seq_len(ncol(pairs))) {
          r1 <- pairs[1, i]
          r2 <- pairs[2, i]
          col1 <- grp_info$column[r1]
          col2 <- grp_info$column[r2]
          dcol <- paste0("delta_snp_index_", grp, "_", col2, "_vs_", col1)
          snp_df[[dcol]] <- snp_df[[col2]] - snp_df[[col1]]
          delta_cols <- c(delta_cols, dcol)
        }
      }
    }

  } else {


    timepoints <- unique(gsub("SNPindex_.*?_(.*)$", "\\1", snpindex_cols))
    if (length(timepoints) == 0) timepoints <- ""

    for (tp in timepoints) {

      tp_cols <- snpindex_cols[grepl(tp, snpindex_cols)]
      # Detect control (case-insensitive)
      ctrl_col <- tp_cols[grepl("control|ctrl|c", tp_cols, ignore.case = TRUE)]
      trt_cols <- setdiff(tp_cols, ctrl_col)

      if (length(ctrl_col) == 1 & length(trt_cols) >= 1) {
        for (trt in trt_cols) {
          dcol <- paste0("delta_snp_index_", trt, "_vs_", ctrl_col)
          snp_df[[dcol]] <- snp_df[[trt]] - snp_df[[ctrl_col]]
          delta_cols <- c(delta_cols, dcol)
        }
      } else if (length(ctrl_col) == 0 & length(tp_cols) >= 2) {
        # Fallback to pairwise delta
        pairs <- utils::combn(tp_cols, 2)
        for (i in seq_len(ncol(pairs))) {
          col1 <- pairs[1, i]
          col2 <- pairs[2, i]
          dcol <- paste0("delta_snp_index_", col2, "_vs_", col1)
          snp_df[[dcol]] <- snp_df[[col2]] - snp_df[[col1]]
          delta_cols <- c(delta_cols, dcol)
        }
      } else {
        warning("Skipping time point ", tp, ": control or treatment column not found or ambiguous")
      }
    }
  }

  if (length(delta_cols) == 0) stop("No delta SNP-index columns generated")


  cond_fun <- switch(
    filter_direction,
    greater = function(x) !is.na(x) & x >= deltaSNP_threshold,
    lesser  = function(x) !is.na(x) & x <= -deltaSNP_threshold,
    both    = function(x) !is.na(x) & (x >= deltaSNP_threshold | x <= -deltaSNP_threshold)
  )

  if (filter_deltaSNP) {
    if (column_filter == "any") {
      filtered_df <- snp_df |>
        dplyr::filter(dplyr::if_any(dplyr::all_of(delta_cols), cond_fun))
    } else {
      filtered_df <- snp_df |>
        dplyr::filter(dplyr::if_all(dplyr::all_of(delta_cols), cond_fun))
    }
  } else {
    filtered_df <- snp_df
  }

  summary_stats <- data.frame(
    total_SNPs = nrow(snp_df),
    delta_columns = paste(delta_cols, collapse = ", "),
    filtered_SNPs = nrow(filtered_df),
    delta_threshold = deltaSNP_threshold,
    stringsAsFactors = FALSE
  )

  message("DeltaSNPindex analysis completed successfully. Files saved and objects available in environment.")

  return(list(
    all_delta_SNPs = snp_df,
    filtered_delta_SNPs = filtered_df,
    summary = summary_stats
  ))
}
