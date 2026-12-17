# Downloads the SIGNOR network of one organism ("download all data" on signor.uniroma2.it, the live
# database with SCORE) into data/: signor_<organism>_snapshot.tsv.gz + signor_<organism>_snapshot_info.txt.
# Run by hand, not by the pipeline; afterwards run tools/check_signor_local_vs_api.R.
#
# Run from the repo root with R 4.3.0:
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tools/build_signor_snapshot.R [human|mouse|rat]
# Nothing is written when the export is incomplete or has lost more than 5% of its relations.
suppressPackageStartupMessages(library(dplyr))
source("R/signor_connect.R"); source("R/signor_local.R")

URL <- "https://signor.uniroma2.it/download_entity.php"
organism <- match.arg(c(commandArgs(TRUE), "human")[1], names(SIGNOR_ORGANISMS))
file <- signor_snapshot_file(organism)
info <- sub("[.]tsv[.]gz$", "_info.txt", file)

resp <- httr::POST(URL, body = list(organism = organism, format = "csv", submit = "Download"), encode = "multipart",
                   httr::user_agent(SIGNOR_UA), httr::timeout(300))
httr::stop_for_status(resp, task = "download the SIGNOR export")
text <- gsub("\r\n", "\n", httr::content(resp, as = "text", encoding = "UTF-8"), fixed = TRUE)
rel <- signor_parse_export(text)
if (nrow(rel) < 10000) stop("Only ", nrow(rel), " relations in the export; nothing written")
if (file.exists(file)) {
  old <- signor_snapshot(organism)
  if (nrow(rel) < 0.95 * nrow(old)) stop("The export has ", nrow(rel), " relations, the current snapshot ", nrow(old), "; nothing written")
  cat(length(setdiff(rel$SIGNOR_ID, old$SIGNOR_ID)), "relations added,", length(setdiff(old$SIGNOR_ID, rel$SIGNOR_ID)), "removed\n")
}

con <- gzfile(file, "wb", compression = 9)
writeBin(charToRaw(enc2utf8(text)), con)
close(con)
con <- base::file(info, "wb")
writeLines(c(paste("SIGNOR network:", organism), paste("Downloaded:", Sys.Date()), paste("Source:", URL, "(\"download all data\")"),
             paste("Relations:", nrow(rel)), "License: CC BY 4.0, cite SIGNOR (Lo Surdo et al., Nucleic Acids Res 2023)"), con)
close(con)
cat("Wrote", file, "with", nrow(rel), "relations\n")
