# UKA reader and input filter for the SIGNOR networks (plan R20, R21).
#
# Mirrors networkGen's load_uka_dataset_files() + prep_uka() + uka_top() without calling
# networkGen, so the SIGNOR pipeline can run on its own: the SIGNOR network of a comparison starts
# from exactly the kinases PCSF starts from (checked in docs/signor_pcsf_comparison/checks/04_*).

# Tercen exports prefix columns ("csUKA_app0.UKA0.Sgroup_contrast"); keep the last dot-segment.
signor_clean_columns <- function(df) {
  names(df) <- vapply(strsplit(names(df), ".", fixed = TRUE), function(x) x[length(x)], character(1))
  df
}

# csUKA exports have per-comparison "Specificity Score" / "Kinase Statistic"; older ones
# "Mean Specificity Score" / "Median Kinase Statistic".
signor_is_csuka <- function(df) {
  "Specificity Score" %in% names(df) && !"Mean Specificity Score" %in% names(df)
}

# Read UKA_<PTK|STK>_<nr>_<name>.csv exports. A PTK and an STK file with the same folder and
# <nr>_<name> form one dataset (tagged in `dataset`), as in networkGen.
signor_read_uka <- function(files) {
  dplyr::bind_rows(lapply(files, function(f) {
    m <- regmatches(basename(f), regexec("^UKA_(PTK|STK)_[0-9]+_(.+)\\.csv$", basename(f)))[[1]]
    df <- signor_clean_columns(readr::read_csv(f, show_col_types = FALSE))
    df$dataset <- if (length(m) == 3) {
      paste0(basename(dirname(f)), "/", sub("^UKA_(PTK|STK)_", "", tools::file_path_sans_ext(basename(f))))
    } else tools::file_path_sans_ext(basename(f))
    df$kinase_type <- if (length(m) == 3) m[2] else NA_character_
    df
  }))
}

# One row per (comparison, kinase) score, read per dataset as networkGen's prep_uka() does.
# Works on signor_read_uka() output and on networkGen::load_uka_dataset_files() output alike.
signor_uka_scores <- function(uka, comparison_col = "Sgroup_contrast") {
  uka <- signor_clean_columns(uka)
  parts <- if ("dataset" %in% names(uka)) split(uka, uka$dataset) else list(uka)
  dplyr::bind_rows(lapply(parts, function(x) {
    x <- x[, colSums(!is.na(x)) > 0 | names(x) %in% comparison_col, drop = FALSE]   # other datasets' columns
    cs <- signor_is_csuka(x)
    tibble::tibble(comparison = x[[comparison_col]], kinase_name = x$`Kinase Name`,
                   kinase_statistic = x[[if (cs) "Kinase Statistic" else "Median Kinase Statistic"]],
                   specificity = x[[if (cs) "Specificity Score" else "Mean Specificity Score"]],
                   uniprot = x$`Kinase Uniprot ID`) %>%
      dplyr::distinct(comparison, kinase_name, kinase_statistic, specificity, .keep_all = TRUE)
  }))
}

# Input kinases of one comparison (R20), as networkGen::uka_top():
#   1. specificity >= spec_cutoff;
#   2. drop rows without a kinase statistic, keep the first row per kinase name;
#   3. only when perc_cutoff > 0: percentile rank (|statistic|: rank / n with average ties;
#      signed when rank_uka_abs = FALSE: dplyr::percent_rank) and keep rank >= perc_cutoff.
# Then one row per UniProt ID (kinases without one can't be queried in SIGNOR).
signor_input_kinases <- function(uka, comparison, spec_cutoff, perc_cutoff = 0, rank_uka_abs = TRUE,
                                 comparison_col = "Sgroup_contrast") {
  x <- signor_uka_scores(uka, comparison_col) %>%
    dplyr::filter(comparison == .env$comparison, specificity >= spec_cutoff, !is.na(kinase_statistic)) %>%
    dplyr::distinct(kinase_name, .keep_all = TRUE)
  if (perc_cutoff > 0) {
    x$percentile <- if (rank_uka_abs) rank(abs(x$kinase_statistic), ties.method = "average") / nrow(x)
                    else dplyr::percent_rank(x$kinase_statistic)
    x <- dplyr::filter(x, percentile >= perc_cutoff)
  }
  x %>%
    dplyr::filter(!is.na(uniprot), nzchar(uniprot)) %>%
    dplyr::distinct(uniprot, .keep_all = TRUE) %>%
    dplyr::select(uniprot, kinase_name, kinase_statistic, specificity)
}
