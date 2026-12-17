# Local-API drift check: does the SIGNOR snapshot with our local search modes (R/signor_local.R) still
# give what the SIGNOR API gives? Compares levels 1-3 for the input sets in tools/signor_drift_sets.csv,
# relation by relation, and the list of proteins SIGNOR knows. Run by hand from time to time.
#
# Run from the repo root with R 4.3.0 (about 1 minute, always asks the live API):
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tools/check_signor_local_vs_api.R
# Writes review/signor_drift/<date>_{summary.csv,differences.csv,result.txt}.
suppressPackageStartupMessages(library(dplyr))
for (f in c("signor_connect", "signor_pathways", "signor_local")) source(file.path("R", paste0(f, ".R")))

OUT <- "review/signor_drift"
cache <- tempfile("signor_drift_")   # empty cache: no old responses
snap <- signor_snapshot()
info <- readLines(sub("[.]tsv[.]gz$", "_info.txt", signor_snapshot_file()))
downloaded <- sub("^Downloaded: ", "", grep("^Downloaded:", info, value = TRUE))
sets <- readr::read_csv("tools/signor_drift_sets.csv", show_col_types = FALSE)
sets <- split(sets$uniprot, factor(sets$set, unique(sets$set)))

same_row <- function(a, b) {   # relations in both with a different content (score, sentence, ...)
  b <- b[match(a$SIGNOR_ID, b$SIGNOR_ID), ]
  differs <- lapply(SIGNOR_COLS, function(col) which(!mapply(identical, a[[col]], b[[col]])))
  names(differs) <- SIGNOR_COLS
  differs
}
res <- list(); diffs <- list()
for (s in names(sets)) for (level in 1:3) {
  api <- signor_parse(signor_get(signor_connect_url(sets[[s]], level), cache, timeout = 300)$body)
  loc <- signor_connect_local(sets[[s]], level, snap)
  only_api <- setdiff(api$SIGNOR_ID, loc$SIGNOR_ID); only_local <- setdiff(loc$SIGNOR_ID, api$SIGNOR_ID)
  n_new <- sum(!only_api %in% snap$SIGNOR_ID)
  changed <- same_row(filter(loc, SIGNOR_ID %in% api$SIGNOR_ID), api)
  changed <- changed[lengths(changed) > 0]
  res[[length(res) + 1]] <- tibble(
    set = s, n_query = length(sets[[s]]), level = level, n_api = nrow(api), n_local = nrow(loc),
    only_api = length(only_api), only_local = length(only_local),
    missing_in_snapshot = n_new,   # of only_api: relations added to SIGNOR after the download
    changed_fields = paste(names(changed), lengths(changed), sep = ":", collapse = "; "))
  diffs[[length(diffs) + 1]] <- tibble(set = s, level = level, SIGNOR_ID = c(only_api, only_local),
                                       only_in = rep(c("api", "local"), c(length(only_api), length(only_local))))
}
res <- bind_rows(res)
api_ids <- signor_uniprot_ids(cache); loc_ids <- signor_snapshot_uniprot_ids(snap)
ukadb <- networkPlot::ukadb_kinases()$uniprot
kin_api <- intersect(ukadb, api_ids); kin_loc <- intersect(ukadb, loc_ids)

some <- function(x) if (!length(x)) "none" else paste0(length(x), " (", paste(utils::head(x, 5), collapse = ", "), if (length(x) > 5) ", ...", ")")
equal <- all(res$only_api == 0 & res$only_local == 0)
kin_equal <- setequal(kin_api, kin_loc)
verdict <- if (equal && kin_equal) "NO DRIFT: the snapshot gives the same relations and kinase universe as the API." else
  "DIFFERENCES: rebuild the snapshot (tools/build_signor_snapshot.R) and run this check again. Differences that remain on a fresh snapshot mean that SIGNOR's rule changed."
text <- c(paste("Checked:", Sys.Date(), " Snapshot downloaded:", downloaded), verdict,
          sprintf("Relations: %d of %d set x level comparisons equal.", sum(res$only_api == 0 & res$only_local == 0), nrow(res)),
          sprintf("Proteins SIGNOR knows: API %d, snapshot %d; only API: %s; only snapshot: %s.", length(api_ids), length(loc_ids),
                  some(setdiff(api_ids, loc_ids)), some(setdiff(loc_ids, api_ids))),
          sprintf("Kinase universe (UKAdb kinases SIGNOR knows): API %d, snapshot %d; only API: %s; only snapshot: %s.",
                  length(kin_api), length(kin_loc), some(setdiff(kin_api, kin_loc)), some(setdiff(kin_loc, kin_api))))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(OUT, format(Sys.Date()))
readr::write_csv(res, paste0(stem, "_summary.csv"))
readr::write_csv(bind_rows(diffs), paste0(stem, "_differences.csv"))
writeLines(text, paste0(stem, "_result.txt"))
options(width = 200); print(as.data.frame(res)); cat("\n", paste(text, collapse = "\n"), "\n", sep = "")
