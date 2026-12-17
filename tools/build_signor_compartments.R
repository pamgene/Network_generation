# Writes data/signor_compartments.csv (uniprot, compartment, retrieved), the pipeline's source of node
# compartments. Run by hand after a new SIGNOR snapshot; only what is missing is fetched.
#
# Covers everything a SIGNOR network of UKA kinases can contain: the UKAdb kinases SIGNOR knows and every
# entity with a relation to one of them (a bridge always has one). They come from the
# website's relations page of one protein (relation_result.php?id=<UniProt ID>), which gives the compartments
# of the protein and of all its partners. Pages are fetched for as few kinases as needed, 1 s apart, and kept
# in the SIGNOR cache, so an interrupted run continues where it stopped.
# SIGNOR lists the extracellular, receptor and nuclear entities of a page; "cytoplasm" means not listed. Very
# few entities are listed on one page and not on another (2 of 1814 in 2026-12): being listed wins. The
# script stops if an entity is listed under two different compartments. Entities already in the table are kept
# and not fetched again: to renew everything, delete the table and the *_relpage.json files in signor_cache_dir().
#
# Run from the repo root with R 4.3.0 (first run about 15 minutes):
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tools/build_signor_compartments.R
suppressPackageStartupMessages(library(dplyr))
for (f in c("signor_connect", "signor_local", "signor_pathways")) source(file.path("R", paste0(f, ".R")))
FILE <- "data/signor_compartments.csv"
RELATION_PAGE <- "https://signor.uniroma2.it/relation_result.php?id="

snap <- signor_snapshot()
old <- if (file.exists(FILE)) signor_compartment_table(FILE) else tibble(uniprot = character(), compartment = character(), retrieved = character())

# Compartments on the relations page of `id`: the page's JS lists the drawn relations and the extracellular /
# receptors / factors (= nucleus) entities; everything else it draws is cytoplasm.
parse_relation_page <- function(page) {
  js <- function(var) {
    m <- regmatches(page, gregexpr(paste0("var ", var, " *= *\\[[^\n]*\\];"), page))[[1]]
    if (!length(m)) stop("the page has no `", var, "` list (layout changed?)")
    jsonlite::fromJSON(sub(";$", "", sub("^[^=]*= *", "", m[length(m)])))   # declared empty first, then filled
  }
  links <- js("links_signor")
  ids <- unique(c(links$idA, links$idB))
  ext <- js("extracellular"); rec <- js("receptors"); fac <- js("factors")
  tibble(uniprot = ids, compartment = case_when(ids %in% ext ~ "extracellular", ids %in% rec ~ "receptor",
                                                ids %in% fac ~ "nucleus", TRUE ~ "cytoplasm"))
}
page_file <- function(id) file.path(signor_cache_dir(), paste0(id, "_relpage.json"))
relation_page <- function(id) {
  if (!file.exists(page_file(id))) {
    resp <- httr::GET(paste0(RELATION_PAGE, id), httr::user_agent(SIGNOR_UA), httr::timeout(120))
    Sys.sleep(1)
    httr::stop_for_status(resp, task = paste("load the SIGNOR relations page of", id))
    tab <- mutate(parse_relation_page(httr::content(resp, as = "text", encoding = "UTF-8")), retrieved = format(Sys.Date()))
    jsonlite::write_json(tab, page_file(id))
  }
  as_tibble(jsonlite::fromJSON(page_file(id)))
}

kinases <- intersect(networkPlot::ukadb_kinases()$uniprot, signor_snapshot_uniprot_ids(snap))
links <- bind_rows(select(snap, kinase = IDA, id = IDB, type = TYPEB), select(snap, kinase = IDB, id = IDA, type = TYPEA)) %>%
  filter(kinase %in% kinases, type != "phenotype") %>% distinct(kinase, id)
wanted <- union(kinases, links$id)
links <- bind_rows(links, tibble(kinase = kinases, id = kinases)) %>% distinct()   # a page also shows its own protein

pages <- bind_rows(lapply(sub("_relpage[.]json$", "", list.files(signor_cache_dir(), "_relpage[.]json$")), relation_page))
known <- unique(c(old$uniprot, if (nrow(pages)) pages$uniprot))
tried <- character(); failed <- character()
repeat {   # next: the kinase whose page shows the most entities still missing
  todo <- count(filter(links, !id %in% known, !kinase %in% tried), kinase, sort = TRUE)
  if (!nrow(todo)) break
  id <- todo$kinase[1]; tried <- c(tried, id)
  new <- tryCatch(relation_page(id), error = function(e) { message(id, ": ", conditionMessage(e)); NULL })
  if (is.null(new)) { failed <- c(failed, id); if (length(failed) >= 10) { message("10 pages failed, stopping"); break }; next }
  pages <- bind_rows(pages, new); known <- union(known, new$uniprot)
}

# what is left: partners of kinases without a readable page, from their own pages
for (id in setdiff(wanted, known)) {
  if (length(failed) >= 10) break
  tried <- c(tried, id)
  new <- tryCatch(relation_page(id), error = function(e) { message(id, ": ", conditionMessage(e)); NULL })
  if (is.null(new)) { failed <- c(failed, id); next }
  pages <- bind_rows(pages, new); known <- union(known, new$uniprot)
}

all_pages <- distinct(bind_rows(old, pages))
new <- all_pages %>% group_by(uniprot) %>% filter(compartment != "cytoplasm" | all(compartment == "cytoplasm")) %>% ungroup()
n_unlisted <- sum(with(all_pages, tapply(compartment, uniprot, function(x) any(x == "cytoplasm") && any(x != "cytoplasm"))))
clash <- distinct(new, uniprot, compartment) %>% count(uniprot) %>% filter(n > 1)
if (nrow(clash)) stop("Two different compartments are listed for ", paste(clash$uniprot, collapse = ", "), "; nothing written")
table <- new %>% arrange(uniprot, desc(retrieved)) %>% distinct(uniprot, .keep_all = TRUE)
# an isoform without its own entry (P27361-3) gets the compartment of its protein (P27361)
iso <- tibble(uniprot = setdiff(wanted, table$uniprot)) %>% mutate(base = sub("-[0-9]+$", "", uniprot)) %>%
  filter(base != uniprot) %>% inner_join(rename(table, base = uniprot), by = "base") %>% select(-base)
table <- arrange(bind_rows(table, iso), uniprot)
readr::write_csv(table, FILE)
cat(sprintf("%d entities are listed on one page and not on another; the listed compartment is used.\n", n_unlisted))
cat(sprintf("Read %d new relations pages (%d failed).\n", length(tried) - length(failed), length(failed)))
cat(sprintf("Wrote %s: %d entities; %d of %d UKAdb kinases SIGNOR knows, %d of %d entities a network can contain\n", FILE,
            nrow(table), sum(kinases %in% table$uniprot), length(kinases), sum(wanted %in% table$uniprot), length(wanted)))
