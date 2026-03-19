SNPindex <- function(vcf_file,
                     metadata_file,
                     min_depth = 10,
                     test_method = c("auto", "beta_binomial", "fisher_exact"),
                     PVALUE = 0.05,
                     Pvalue_filter = c("all", "any")) {


  test_method   <- match.arg(test_method)
  Pvalue_filter <- match.arg(Pvalue_filter)


  metadata <- read.table(metadata_file,
                         header = TRUE,
                         sep = "",
                         stringsAsFactors = FALSE,
                         check.names = FALSE)

  if (!"sample" %in% colnames(metadata))
    stop("Metadata must contain column: sample")

  if (!"condition" %in% colnames(metadata))
    stop("Metadata must contain column: condition")


  group_cols <- setdiff(colnames(metadata), c("sample", "condition"))
  has_groups <- length(group_cols) > 0


  vcf <- vcfR::read.vcfR(vcf_file)
  ad_mat <- vcfR::extract.gt(vcf, element = "AD")


  get_AD <- function(x) {
    if (is.na(x) || x %in% c(".", "./.", "")) return(c(NA, NA))
    a <- suppressWarnings(as.numeric(strsplit(x, ",")[[1]]))
    if (length(a) < 2) return(c(NA, NA))
    c(REF = a[1], ALT = a[2])
  }

  ad_list <- lapply(ad_mat, get_AD)

  REF_AD <- matrix(sapply(ad_list, `[`, 1),
                   nrow = nrow(ad_mat), ncol = ncol(ad_mat))
  ALT_AD <- matrix(sapply(ad_list, `[`, 2),
                   nrow = nrow(ad_mat), ncol = ncol(ad_mat))

  colnames(REF_AD) <- colnames(ad_mat)
  colnames(ALT_AD) <- colnames(ad_mat)


  ase_df <- data.frame(
    CHROM  = rep(vcf@fix[, "CHROM"], times = ncol(ad_mat)),
    POS    = rep(as.numeric(vcf@fix[, "POS"]), times = ncol(ad_mat)),
    REF    = as.vector(REF_AD),
    ALT    = as.vector(ALT_AD),
    sample = rep(colnames(ad_mat), each = nrow(ad_mat))
  ) %>%
    dplyr::mutate(total = REF + ALT,
                  SNPindex = ALT / total) %>%
    dplyr::filter(!is.na(total), total >= min_depth)


  ase_df <- ase_df %>%
    dplyr::left_join(metadata, by = "sample") %>%
    dplyr::filter(!is.na(condition))


  rep_check <- ase_df %>%
    dplyr::group_by(condition) %>%
    dplyr::summarise(n_reps = n_distinct(sample), .groups = "drop")


  if (test_method == "beta_binomial") {
    use_test <- "beta_binomial"
    message("User-selected test: beta_binomial")
  } else if (test_method == "fisher_exact") {
    use_test <- "fisher_exact"
    message("User-selected test: fisher_exact")
  } else {  # auto
    if (all(rep_check$n_reps >= 2)) {
      use_test <- "beta_binomial"
      message("Auto mode: Using beta_binomial (replicates detected)")
    } else {
      use_test <- "fisher_exact"
      message("Auto mode: Using fisher_exact (insufficient replicates)")
    }
  }


  bb_test <- function(df) {
    if (length(unique(df$condition)) < 2) return(NA_real_)
    tryCatch({
      fit <- VGAM::vglm(
        cbind(ALT, REF) ~ condition,
        VGAM::betabinomial,
        data = df,
        mustart = (df$ALT + 0.5) / (df$ALT + df$REF + 1)
      )
      coef(summary(fit))[2, "Pr(>|z|)"]
    }, error = function(e) NA_real_)
  }

  fisher_test <- function(df) {
    tab <- df %>%
      dplyr::group_by(condition) %>%
      dplyr::summarise(ALT = sum(ALT),
                       REF = sum(REF),
                       .groups = "drop")
    if (nrow(tab) != 2) return(NA_real_)
    tryCatch(
      stats::fisher.test(as.matrix(tab[, c("ALT", "REF")]))$p.value,
      error = function(e) NA_real_
    )
  }

  run_test <- function(df) {
    if (use_test == "beta_binomial") bb_test(df)
    else fisher_test(df)
  }


  if (has_groups) {
    snp_stats <- ase_df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(c("CHROM", "POS", group_cols)))) %>%
      dplyr::summarise(pvalue = run_test(dplyr::cur_data()), .groups = "drop")
  } else {
    snp_stats <- ase_df %>%
      dplyr::group_by(CHROM, POS) %>%
      dplyr::summarise(pvalue = run_test(dplyr::cur_data()), .groups = "drop")
  }

  snp_stats$FDR <- stats::p.adjust(snp_stats$pvalue, method = "BH")


  if (has_groups) {
    count_summary <- ase_df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(c("CHROM", "POS", "condition", group_cols)))) %>%
      dplyr::summarise(REF = sum(REF),
                       ALT = sum(ALT),
                       SNPindex = ALT / (REF + ALT),
                       .groups = "drop")
  } else {
    count_summary <- ase_df %>%
      dplyr::group_by(CHROM, POS, condition) %>%
      dplyr::summarise(REF = sum(REF),
                       ALT = sum(ALT),
                       SNPindex = ALT / (REF + ALT),
                       .groups = "drop")
  }

  count_summary <- count_summary %>%
    tidyr::pivot_wider(names_from = condition,
                       values_from = c(REF, ALT, SNPindex),
                       names_sep = "_")


  final_df <- dplyr::left_join(count_summary, snp_stats,
                               by = intersect(names(count_summary),
                                              names(snp_stats)))


  if (has_groups) {

    final_df <- final_df %>%
      pivot_wider(
        names_from = all_of(group_cols),
        values_from = c(
          starts_with("REF_"),
          starts_with("ALT_"),
          starts_with("SNPindex_"),
          pvalue,
          FDR
        ),
        names_sep = "_"
      )
  }


  if (has_groups) {

    p_cols <- grep("^pvalue_", colnames(final_df), value = TRUE)

    if (Pvalue_filter == "all") {
      significant_df <- final_df %>%
        dplyr::filter(dplyr::if_all(all_of(p_cols), ~ !is.na(.) & . < PVALUE))
    } else {  # any
      significant_df <- final_df %>%
        dplyr::filter(dplyr::if_any(all_of(p_cols), ~ !is.na(.) & . < PVALUE))
    }

  } else {

    significant_df <- final_df %>%
      dplyr::filter(!is.na(pvalue) & pvalue < PVALUE)

  }

  summary_stats <- data.frame(
    total_SNPs = nrow(final_df),
    significant_SNPs = nrow(significant_df),
    test_used = use_test,
    min_depth = min_depth,
    PVALUE = PVALUE
  )


  message("SNPindex analysis completed successfully")

  return(list(all_SNPs = final_df,
              significant_SNPs = significant_df,
              summary = summary_stats))
}
