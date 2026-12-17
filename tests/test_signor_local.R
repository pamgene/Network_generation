# Tests of R/signor_local.R on a hand-built relation table (no API).
# Run from the repo root with R 4.3.0: Rscript tests/test_signor_local.R
suppressPackageStartupMessages(library(dplyr))
source("R/signor_connect.R"); source("R/signor_local.R")

failed <- 0
check <- function(what, ok) {
  ok <- isTRUE(ok); cat(if (ok) "PASS" else "FAIL", what, "\n"); if (!ok) failed <<- failed + 1
}
n_id <- 0
rel <- function(a, b, effect = "up-regulates", tax = "9606", type = "protein") {
  n_id <<- n_id + 1
  x <- as.list(stats::setNames(rep("", length(SIGNOR_COLS)), SIGNOR_COLS))
  x[c("ENTITYA", "IDA", "ENTITYB", "IDB", "EFFECT", "TAX_ID", "DIRECT", "SIGNOR_ID", "SCORE")] <-
    list(a, a, b, b, effect, tax, "YES", paste0("SIGNOR-", n_id), "0.5")
  x[c("TYPEA", "TYPEB")] <- type; x[c("DATABASEA", "DATABASEB")] <- "UNIPROT"
  tibble::as_tibble(x)
}
snap <- bind_rows(
  rel("Q1", "Q2"), rel("Q1", "Q1"),                                  # 1 core, 2 query self-loop
  rel("Q1", "TWO"), rel("TWO", "Q2"),                                # 3-4 bridge: two queries
  rel("Q1", "BACK"), rel("BACK", "Q1"),                              # 5-6 bridge: one query, both directions
  rel("Q1", "DUP"), rel("Q1", "DUP"),                                # 7-8 same directed pair twice: no bridge
  rel("TWO", "BACK"), rel("TWO", "TWO"), rel("TWO", "DUP"),          # 9 bridge-bridge, 10 bridge self-loop, 11 to a non-bridge
  rel("Q1", "FC", "form complex"), rel("Q1", "FC"),                  # 12-13 form complex as stored = same direction: no bridge
  rel("Q2", "FC2", "form complex"), rel("FC2", "Q2"),                # 14-15 opposite directions: bridge
  rel("Q1", "MOUSE", tax = "10090"), rel("Q2", "MOUSE", tax = ""),   # 16-17 no tax filter
  rel("Q1", "DRUG", type = "smallmolecule"), rel("DRUG", "Q2", type = "smallmolecule"),  # 18-19 no type filter
  rel("X", "Y"))                                                     # 20 unrelated
ids <- function(x) sort(as.integer(sub("SIGNOR-", "", x$SIGNOR_ID)))
q <- c("Q1", "Q2", "Q2", "NOT_IN_SIGNOR")
check("level 1: both ends in the query, self-loop included", identical(ids(signor_connect_local(q, 1, snap)), 1:2))
check("level 2: bridges by distinct (query, direction) links, bridge-bridge kept, self-loops removed",
      identical(ids(signor_connect_local(q, 2, snap)), c(1L, 3:6, 9L, 14:19)))
check("level 3: every relation touching the query, self-loop included",
      identical(ids(signor_connect_local(q, 3, snap)), c(1:8, 12:19)))
check("no match gives an empty table", nrow(signor_connect_local("NONE", 2, snap)) == 0)
check("an unknown level is an error", inherits(try(signor_connect_local(q, 4, snap), silent = TRUE), "try-error"))

# ---- export parser ----
tsv <- function(x, cols = rev(names(x))) paste(c(paste(cols, collapse = "\t"), do.call(paste, c(as.list(x[cols]), sep = "\t"))), collapse = "\n")
p <- signor_parse_export(tsv(snap))
check("export is read by column name into the API's columns and types",
      identical(names(p), SIGNOR_COLS) && is.numeric(p$SCORE) && identical(p$IDA, snap$IDA) && all(p$DIRECT == "t"))
fails <- function(text, msg) { e <- try(signor_parse_export(text), silent = TRUE); inherits(e, "try-error") && grepl(msg, e) }
check("export without SCORE is refused", fails(tsv(select(snap, -SCORE)), "lacks column.*SCORE"))
check("truncated export is refused", fails(substr(tsv(snap), 1, nchar(tsv(snap)) - 40), "columns"))
check("shifted columns are refused", fails(sub("YES", "protein", tsv(snap)), "DIRECT"))
check("an HTML error page is refused", fails("<html>\n<b>Fatal error</b>", "lacks column"))
check("missing snapshot names the builder command",
      grepl("build_signor_snapshot.R mouse", try(signor_snapshot("mouse", tempdir()), silent = TRUE)))

# ---- source switch and compartments (real snapshot, no SIGNOR call) ----
source("R/signor_hybrid.R"); source("R/signor_pathways.R"); source("R/signor_pipeline.R")
signor_get <- function(url, ...) stop("SIGNOR API called: ", url)
check("a missing compartment table names the builder script", grepl("build_signor_compartments.R", try(signor_compartment_table(tempfile()), silent = TRUE)))
real <- signor_compartment_table()
check("compartment table: one known compartment per entity", !anyDuplicated(real$uniprot) && all(real$compartment %in% c("extracellular", "receptor", "cytoplasm", "nucleus")))
check("compartment table covers every UKAdb kinase SIGNOR knows",
      all(intersect(networkPlot::ukadb_kinases()$uniprot, signor_snapshot_uniprot_ids()) %in% real$uniprot))
signor_compartment_table <- function() tibble(uniprot = "P04626", compartment = "receptor")
input <- tibble(uniprot = c("P04626", "P12931", "P31749", "P42336"), kinase_name = uniprot, kinase_statistic = 1, specificity = 1)
net <- signor_hybrid_network(input, tempfile())
nt <- signor_nodes_table(net)
check("local source builds a network without any SIGNOR call", nrow(nt) >= 4 && grepl("^SIGNOR snapshot of [0-9-]+ \\(human\\)$", net$source))
check("compartment comes from the table", nt$compartment[nt$id == "P04626"] == "receptor")
check("not in the table: cytoplasm, marked as not known", nt$compartment[nt$id == "P12931"] == "cytoplasm (not known)")
w <- signor_network_widget(net$nodes, net$edges, net$relations, "kinase_statistic", "s", c(s = "kinase_statistic"))
lab <- Filter(function(e) inherits(e, "visNetwork"), w)[[1]]$x$nodes$label
check("the page marks these nodes with * and explains it",
      sum(endsWith(lab, " *")) == sum(nt$compartment == "cytoplasm (not known)") && grepl("compartment not known, drawn in the cytoplasm", as.character(w[[1]])))
check("the API is only used when asked for", grepl("SIGNOR API called", try(signor_hybrid_network(input, tempfile(), signor_source = "api"), silent = TRUE)))
check("proteins SIGNOR knows come from the snapshot", length(signor_known_proteins()) > 5000)
check("organism goes into the API query, human stays the default",
      grepl("&organism=10090&", signor_connect_url("A", 1, "mouse")) && !grepl("organism", signor_connect_url("A", 1)))
check("an organism without a snapshot stops with the builder command",
      grepl("build_signor_snapshot.R mouse", try(run_signor_pipeline(NULL, tempdir(), 0.7, organism = "mouse"), silent = TRUE)))
check("source and organism other than the default are in the folder name",
      signor_folder_name(0.7, signor_source = "api") == "networks_signor_spec0.7_api" && signor_folder_name(1, organism = "mouse") == "networks_signor_spec1_mouse")

cat(if (failed) paste(failed, "FAILED\n") else "ALL PASS\n")
if (failed) quit(status = 1)
