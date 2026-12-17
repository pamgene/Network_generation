# Writes data/signor_compartments.csv (uniprot, compartment, retrieved): the fallback for a node's
# compartment when the SIGNOR website lookup fails. Run by hand, not by the pipeline.
#
# The compartments come from the website lookups saved in the SIGNOR cache: every network whose lookup
# succeeded adds its proteins. They are SIGNOR's annotation of the protein and don't depend on the other
# proteins in the query; the script stops if two lookups of the same day disagree. Proteins already in the table are kept,
# a newer lookup replaces an older one.
#
# Run from the repo root with R 4.3.0:
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tools/build_signor_compartments.R
suppressPackageStartupMessages(library(dplyr))
for (f in c("signor_connect", "signor_local", "signor_pathways")) source(file.path("R", paste0(f, ".R")))
FILE <- "data/signor_compartments.csv"

snap <- signor_snapshot()
meta <- list.files(signor_cache_dir(), "_web[.]json$", full.names = TRUE)
if (!length(meta)) stop("No saved website lookups in ", signor_cache_dir())
saved <- bind_rows(lapply(meta, function(m) {
  form <- jsonlite::read_json(m)$form
  if (form$organism != "human") return(NULL)
  web <- signor_web_compartments(strsplit(form$entity, ",")[[1]], signor_cache_dir(), form$multi)
  if (!web$ok) return(NULL)
  # only proteins the page drew: "cytoplasm" is also what a protein missing from the page would get
  drawn <- snap[snap$SIGNOR_ID %in% web$relation_ids, ]
  web$compartments %>% filter(uniprot %in% c(drawn$IDA, drawn$IDB)) %>% mutate(retrieved = substr(web$retrieved, 1, 10))
}))
new <- distinct(saved)
clash <- new %>% count(uniprot, retrieved) %>% filter(n > 1)
if (nrow(clash)) stop("Lookups of the same day disagree for ", paste(clash$uniprot, collapse = ", "), "; nothing written")
table <- bind_rows(new, signor_compartment_table(FILE)) %>%
  arrange(uniprot, desc(retrieved)) %>% distinct(uniprot, .keep_all = TRUE)
readr::write_csv(table, FILE)
kinases <- intersect(networkPlot::ukadb_kinases()$uniprot, signor_snapshot_uniprot_ids(snap))
cat(sprintf("Wrote %s: %d proteins from %d lookups, %d of the %d UKAdb kinases SIGNOR knows\n", FILE, nrow(table),
            length(meta), sum(kinases %in% table$uniprot), length(kinases)))
