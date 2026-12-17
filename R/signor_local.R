# Where the relations come from: the SIGNOR snapshot in data/ (default) or the SIGNOR API, see
# signor_search(). SIGNOR's search modes are computed from the snapshot instead of API calls
# (plans/signor_local_network.md, R2-R6). The rule is the one the SIGNOR authors confirmed from
# their code (docs/signor_networks.md, "SIGNOR search modes"); tools/check_signor_local_vs_api.R
# compares it with the API. Needs R/signor_connect.R.

SIGNOR_ORGANISMS <- c(human = "9606", mouse = "10090", rat = "10116")   # value = the API's organism parameter

signor_snapshot_file <- function(organism = "human", dir = "data") {
  file.path(dir, sprintf("signor_%s_snapshot.tsv.gz", match.arg(organism, names(SIGNOR_ORGANISMS))))
}

# Text of a "download all data" export -> the same tibble as signor_parse() of an API response.
# Read by column name: the export has a header, another column order, and DIRECT as YES / NO / UNK
# where the API says t / f. Stops when anything looks unlike a complete export.
signor_parse_export <- function(text) {
  lines <- sub("\r$", "", strsplit(text, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]
  if (length(lines) < 2) stop("The SIGNOR export is empty")
  header <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  missing <- setdiff(SIGNOR_COLS, header)
  if (length(missing)) stop("The SIGNOR export lacks column(s): ", paste(missing, collapse = ", "))
  fields <- strsplit(lines[-1], "\t", fixed = TRUE)
  bad <- which(lengths(fields) != length(header))
  if (length(bad)) stop(length(bad), " row(s) of the SIGNOR export don't have ", length(header), " columns, first: line ", bad[1] + 1)
  out <- matrix(unlist(fields, use.names = FALSE), ncol = length(header), byrow = TRUE, dimnames = list(NULL, header))
  out <- tibble::as_tibble(out)[SIGNOR_COLS]
  # a few IDs end in a non-breaking space in SIGNOR itself (the API has them too); kept as delivered
  if (!all(grepl("^SIGNOR-[0-9]+[ \u00a0]*$", out$SIGNOR_ID))) stop("The SIGNOR export has rows without a valid SIGNOR_ID")
  if (!all(out$DIRECT %in% c("YES", "NO", "UNK"))) stop("The SIGNOR export has unknown DIRECT values")
  score <- suppressWarnings(as.numeric(out$SCORE))
  if (anyNA(score[nzchar(out$SCORE)])) stop("The SIGNOR export has non-numeric SCORE values")
  dplyr::mutate(out, DIRECT = dplyr::recode(DIRECT, YES = "t", NO = "f", UNK = ""), SCORE = score)
}

# The snapshot's relations, read once per session.
.signor_snapshots <- new.env()
signor_snapshot <- function(organism = "human", dir = "data") {
  file <- signor_snapshot_file(organism, dir)
  if (!file.exists(file)) {
    stop("No SIGNOR snapshot for ", organism, " (", file, "). Build it with: Rscript tools/build_signor_snapshot.R ", organism)
  }
  key <- paste(normalizePath(file), file.mtime(file))
  if (is.null(.signor_snapshots[[key]])) {
    con <- gzfile(file, "rb"); on.exit(close(con))
    .signor_snapshots[[key]] <- signor_parse_export(paste(readLines(con, encoding = "UTF-8", warn = FALSE), collapse = "\n"))
  }
  .signor_snapshots[[key]]
}

# SIGNOR's connect search for the query `ids`:
#   level 1: relations with both ends in the query, self-loops included;
#   level 2: plus bridges and every relation among query and bridges, without self-loops. A bridge is
#     an entity with >= 2 distinct (query, direction) links: several relations of one directed pair
#     count once, A -> X plus X -> A count as two, "form complex" counts in its stored direction;
#   level 3: every relation touching the query, self-loops included.
# No filter on TAX_ID, entity type or relation type.
signor_connect_local <- function(ids, level = 1, snapshot = signor_snapshot()) {
  ids <- unique(ids)
  a <- snapshot$IDA %in% ids
  b <- snapshot$IDB %in% ids
  if (level == 1) return(snapshot[a & b, ])
  if (level == 3) return(snapshot[a | b, ])
  if (level != 2) stop("level must be 1, 2 or 3")
  links <- dplyr::bind_rows(
    tibble::tibble(entity = snapshot$IDB[a & !b], query = snapshot$IDA[a & !b], direction = "out"),
    tibble::tibble(entity = snapshot$IDA[b & !a], query = snapshot$IDB[b & !a], direction = "in"))
  n <- dplyr::count(dplyr::distinct(links), entity)
  keep <- c(ids, n$entity[n$n >= 2])
  snapshot[snapshot$IDA %in% keep & snapshot$IDB %in% keep & snapshot$IDA != snapshot$IDB, ]
}

# Download date of a snapshot, from its info file.
signor_snapshot_date <- function(organism = "human", dir = "data") {
  info <- sub("[.]tsv[.]gz$", "_info.txt", signor_snapshot_file(organism, dir))
  if (!file.exists(info)) return(NA_character_)
  sub("^Downloaded: ", "", grep("^Downloaded:", readLines(info), value = TRUE))[1]
}

# UniProt IDs of every protein in the snapshot (local counterpart of signor_uniprot_ids()).
signor_snapshot_uniprot_ids <- function(snapshot = signor_snapshot()) {
  unique(c(snapshot$IDA[snapshot$DATABASEA == "UNIPROT"], snapshot$IDB[snapshot$DATABASEB == "UNIPROT"]))
}

# ---- source switch: the same result from the snapshot or from the API ------------------------------

SIGNOR_SOURCES <- c("local", "api")

# SIGNOR's connect search for `ids`: list(relations = table as signor_parse(), date = of the data).
# Sorted by SIGNOR ID, so both sources give the same tables and the same drawing.
signor_search <- function(ids, level, signor_source = "local", organism = "human", cache_dir = signor_cache_dir()) {
  by_id <- function(x) x[do.call(order, c(list(as.numeric(gsub("[^0-9]", "", x$SIGNOR_ID))), unname(as.list(x)), method = "radix")), ]
  if (match.arg(signor_source, SIGNOR_SOURCES) == "local")
    return(list(relations = by_id(signor_connect_local(ids, level, signor_snapshot(organism))), date = signor_snapshot_date(organism)))
  res <- signor_get(signor_connect_url(ids, level, organism), cache_dir, timeout = 300)
  list(relations = by_id(signor_parse(res$body)), date = substr(res$retrieved, 1, 10))
}

# UniProt IDs of the proteins SIGNOR knows. The API has one list, for human.
signor_known_proteins <- function(signor_source = "local", organism = "human", cache_dir = signor_cache_dir()) {
  if (match.arg(signor_source, SIGNOR_SOURCES) == "local") signor_snapshot_uniprot_ids(signor_snapshot(organism))
  else signor_uniprot_ids(cache_dir)
}

# "SIGNOR snapshot of 2026-12-16 (human)": for the page and the parameter CSVs.
signor_source_text <- function(signor_source, organism, date) {
  sprintf("SIGNOR %s %s (%s)", if (signor_source == "local") "snapshot of" else "API, retrieved", date, organism)
}
