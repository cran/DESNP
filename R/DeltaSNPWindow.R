DeltaSNPWindow <- function(
  deltasnp_input,
  delta_cols = NULL,
  window_size = 1e6,
  step_size   = 1e5,
  run_wilcoxon = TRUE
) {


  if (is.character(deltasnp_input)) {
    if (!file.exists(deltasnp_input)) stop("File not found: ", deltasnp_input)
    snp_df <- read.table(deltasnp_input, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    message("Using SNP data from file: ", deltasnp_input)
  } else if (is.data.frame(deltasnp_input)) {
    snp_df <- deltasnp_input
    message("Using SNP data from provided data frame")
  } else if (exists("all_delta_SNPs", envir = .GlobalEnv)) {
    snp_df <- get("all_delta_SNPs", envir = .GlobalEnv)
    message("Using SNP data from global environment: all_delta_SNPs")
  } else {
    stop("No input data provided. Provide deltasnp_input as file path or data frame, or ensure 'all_delta_SNPs' exists in environment.")
  }

  colnames(snp_df) <- gsub("^chrom$", "CHROM", colnames(snp_df), ignore.case = TRUE)
  colnames(snp_df) <- gsub("^pos$", "POS", colnames(snp_df), ignore.case = TRUE)

  if (!all(c("CHROM", "POS") %in% colnames(snp_df)))
    stop("Input must have CHROM and POS columns")

  snp_df$POS <- as.numeric(snp_df$POS)
  snp_df <- snp_df %>% dplyr::filter(!is.na(POS))


  get_delta_columns <- function(df, user_cols = NULL) {
    if (!is.null(user_cols)) {
      if (is.numeric(user_cols)) {
        cols <- colnames(df)[user_cols]
      } else {
        missing <- setdiff(user_cols, colnames(df))
        if (length(missing) > 0)
          stop("Missing columns: ", paste(missing, collapse = ", "))
        cols <- user_cols
      }
      message("Using user-specified delta SNP-index columns: ", paste(cols, collapse = ", "))
      return(cols)
    }

    cols <- colnames(df)[
      grepl("delta", colnames(df), ignore.case = TRUE) &
        grepl("snp",   colnames(df), ignore.case = TRUE)
    ]
    cols <- cols[sapply(df[cols], is.numeric)]
    if (length(cols) == 0) stop("No delta SNP-index columns detected")
    message("Auto-detected delta SNP-index columns: ", paste(cols, collapse = ", "))
    return(cols)
  }

  delta_cols <- get_delta_columns(snp_df, delta_cols)


  chr_sizes <- snp_df %>%
    dplyr::group_by(CHROM) %>%
    dplyr::summarise(chr_len = max(POS, na.rm = TRUE), .groups = "drop")

  windows_list <- lapply(seq_len(nrow(chr_sizes)), function(i) {
    chr_gr <-  GenomicRanges::GRanges(
      seqnames = chr_sizes$CHROM[i],
      ranges   = IRanges::IRanges(start = 1, end = chr_sizes$chr_len[i])
    )
    GenomicRanges::slidingWindows(chr_gr, width = window_size, step = step_size)[[1]]
  })
  windows <- do.call(c, windows_list)


  common_chr <- intersect(
   GenomeInfoDb::seqlevels(windows),
   unique(snp_df$CHROM)
)

  if (length(common_chr) == 0) {
     stop("No overlapping chromosome names between SNP data and windows.")
}
  windows <- GenomeInfoDb::keepSeqlevels(
   windows, common_chr, pruning.mode = "coarse"
)

  df_win <- as.data.frame(windows)
  df_win$window_id <- seq_len(nrow(df_win))


  compute_wilcox <- function(gr_obj, hits, n_windows) {
    pvals <- rep(NA, n_windows)
    for (i in seq_len(n_windows)) {
      snps <- S4Vectors::mcols(gr_obj)$delta_snp_index[S4Vectors::subjectHits(hits)[S4Vectors::queryHits(hits) == i]]
      snps <- snps[!is.na(snps)]
      if (length(snps) > 0) pvals[i] <- stats::wilcox.test(snps, mu = 0)$p.value
    }
    return(pvals)
  }


  for (tp in delta_cols) {
    message(" Processing ", tp)

    snp_gr <- GenomicRanges::GRanges(
      seqnames = snp_df$CHROM,
      ranges   = IRanges::IRanges(start = snp_df$POS, end = snp_df$POS),
      delta_snp_index = snp_df[[tp]]
    )

  snp_gr <- GenomeInfoDb::keepSeqlevels(
  snp_gr, common_chr, pruning.mode = "coarse"
)
    hits <- GenomicRanges::findOverlaps(windows, snp_gr)

    mean_vals <- tapply(
      S4Vectors::mcols(snp_gr)$delta_snp_index[S4Vectors::subjectHits(hits)],
      S4Vectors::queryHits(hits),
      mean,
      na.rm = TRUE
    )

    mean_col <- paste0("mean_", tp)
    df_win[[mean_col]] <- NA
    df_win[[mean_col]][df_win$window_id %in% as.integer(names(mean_vals))] <-
  mean_vals[match(df_win$window_id[df_win$window_id %in% as.integer(names(mean_vals))],
                  as.integer(names(mean_vals)))]

    if (run_wilcoxon) {
      pvals <- compute_wilcox(snp_gr, hits, length(windows))
      df_win[[paste0("pvalue_wilcox_", tp)]] <- pvals
      df_win[[paste0("FDR_", tp)]] <- stats::p.adjust(pvals, method = "BH")
    }
  }


  df_win$window_id <- NULL

  message("Sliding-window delta SNP-index analysis completed.")

  return(df_win)
}
