manhattan_plot <- function(
    input_data,       # can be a data frame or path to TSV file
    plot_cols = NULL, # columns to plot (optional)
    plot_title = "Genome-wide Manhattan Plot of SNP Index",
    x_label = "Chromosome",
    y_label = NULL,
    y_limits = c(0, 1),
    y_breaks = NULL,
    x_expand = 0.01,
    point_size = 0.7,
    point_alpha = 0.7,
    hline_value = 0.5,
    hline_linetype = "dashed",
    hline_color = "black",
    title_size = 14,
    title_face = "bold",
    axis_title_size = 12,
    axis_text_size = 8,
    axis_text_angle = 40,
    facet_ncol = 1,
    facet_scales = "free_y"
) {


  if (is.character(input_data)) {
    snp_df <- utils::read.table(
      input_data,
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else if (is.data.frame(input_data)) {
    snp_df <- input_data
  } else {
    stop("input_data must be either a data frame or a path to a TSV file")
  }


  colnames(snp_df) <- gsub("^chrom$", "CHROM", colnames(snp_df), ignore.case = TRUE)
  colnames(snp_df) <- gsub("^pos$", "POS", colnames(snp_df), ignore.case = TRUE)

  if (!all(c("CHROM", "POS") %in% colnames(snp_df))) {
    stop("CHROM and POS columns are required in input data")
  }

  snp_df$POS <- as.numeric(snp_df$POS)
  snp_df <- snp_df %>% dplyr::filter(!is.na(POS))


  if (is.null(plot_cols)) {
    delta_cols <- grep("^delta_snp_index(_.*)?$", colnames(snp_df), value = TRUE, ignore.case = TRUE)
    snp_cols <- grep("^SNPindex_", colnames(snp_df), value = TRUE, ignore.case = TRUE)

    if (length(delta_cols) > 0) {
      plot_cols <- delta_cols
      if (is.null(y_label)) y_label <- "delta SNP index"
      message("Auto-detected delta SNP index columns: ", paste(plot_cols, collapse = ", "))
    } else if (length(snp_cols) > 0) {
      plot_cols <- snp_cols
      if (is.null(y_label)) y_label <- "SNP index"
      message("Auto-detected SNP index columns: ", paste(plot_cols, collapse = ", "))
    } else {
      stop("No SNP index or delta SNP index columns detected in input data")
    }
  } else {
    missing_cols <- setdiff(plot_cols, colnames(snp_df))
    if (length(missing_cols) > 0) stop("These user-specified columns are missing: ", paste(missing_cols, collapse = ", "))
    if (is.null(y_label)) {
      if (any(grepl("delta_snp_index", plot_cols, ignore.case = TRUE))) y_label <- "delta SNP index"
      else y_label <- "SNP index"
    }
    message("Using user-specified columns: ", paste(plot_cols, collapse = ", "))
  }

  snp_df$CHROM <- factor(snp_df$CHROM, levels = unique(snp_df$CHROM))


  chrom_sizes <- snp_df %>%
    dplyr::group_by(CHROM) %>%
    dplyr::summarise(chr_len = max(POS, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(CHROM) %>%
    dplyr::mutate(cum_len = cumsum(chr_len) - chr_len)

  snp_df <- snp_df %>%
    dplyr::left_join(chrom_sizes %>% dplyr::select(CHROM, cum_len), by = "CHROM") %>%
    dplyr::mutate(cum_pos = POS + cum_len)

  axis_df <- chrom_sizes %>% dplyr::mutate(center = cum_len + chr_len / 2)


  plot_df <- snp_df %>%
    dplyr::select(CHROM, POS, cum_pos, dplyr::all_of(plot_cols)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(plot_cols),
      names_to = "snp_index_type",
      values_to = "snp_index"
    ) %>%
    dplyr::filter(!is.na(snp_index))

  if (nrow(plot_df) == 0) stop("No valid SNP index values available for plotting")


  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = cum_pos, y = snp_index, color = CHROM)) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha) +
    ggplot2::scale_x_continuous(breaks = axis_df$center, labels = axis_df$CHROM, expand = ggplot2::expansion(mult = x_expand)) +
    ggplot2::scale_y_continuous(limits = y_limits, breaks = y_breaks) +
    ggplot2::geom_hline(yintercept = hline_value, linetype = hline_linetype, color = hline_color) +
    ggplot2::labs(
      title = plot_title,
      x = x_label,
      y = ifelse(y_label == "delta SNP index", expression(Delta * "SNP index"), y_label)
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = title_size, face = title_face),
      axis.title = ggplot2::element_text(size = axis_title_size),
      axis.text.x = ggplot2::element_text(size = axis_text_size, angle = axis_text_angle, hjust = 1),
      axis.text.y = ggplot2::element_text(size = axis_text_size),
      legend.position = "none"
    )

  if (length(plot_cols) > 1) {
    p <- p + ggplot2::facet_wrap(~snp_index_type, ncol = facet_ncol, scales = facet_scales)
  }

  return(p)
}
