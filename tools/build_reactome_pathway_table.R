# Builds the pathway set of networkPlot (SIGNOR and PCSF networks, plan R38, ADR 0007): Reactome cut
# at a curated depth per top-level category ("Reactome v2", from docs/signor_pcsf_comparison/checks/07).
# Not called by the pipeline; run it by hand to update Reactome, then review and
# commit the files in networkPlot, re-run its tests and reinstall it here.
#
# Usage, from the repo root with R 4.3.0:
#   Rscript tools/build_reactome_pathway_table.R <reactome folder> [<Reactome release>] [<output folder>]
# The output folder is networkPlot's inst/extdata, by default in ../networkPlot.
# <reactome folder> holds the Reactome flat files (https://reactome.org/download-data):
#   ReactomePathways.txt, ReactomePathwaysRelation.txt, UniProt2Reactome_All_Levels.txt
# The release is not in the flat files; give it if known (shown at https://reactome.org).
# The disease flags of the annotation table come from the Reactome ContentService
# (/data/query/<id>), one call per pathway, 1 s apart with retries; responses are cached in
# <reactome folder>/contentservice/, so a rebuild of the same release only fetches what is missing.
# The kinase columns use the pipeline's kinase universe (UKAdb kinases that SIGNOR knows:
# networkPlot::ukadb_kinases() and SIGNOR's protein list, cached; R/signor_pathways.R).
#
# Depth cut: depth counted from the top, 1 = the top-level pathway (e.g. Autophagy). For each
# top-level category a depth d is given: pathways at depth d become terminals (everything below
# them is merged into them); leaves above depth d are kept as they are. For Signal Transduction the
# depth is given per subcategory, where the subcategory itself is depth 1 (Notch: 1 = "Signaling by
# NOTCH" is the terminal). Reactome is a DAG: a pathway reachable on several routes is a terminal on
# each route that cuts at it. Unlisted categories get DEFAULT_DEPTH (they are listed in the info file).
#
# Output:
#   reactome_v2_pathway_table.csv       pathway_id, pathway_name, uniprot: every human UniProt
#                                            member (isoform suffix removed) of each terminal pathway
#   reactome_v2_pathway_table_info.txt  release / download date, depth table, row counts
#   reactome_v2_pathway_annotation.csv  per pathway of the table (plan R39): pathway_id, pathway_name,
#                                            category (top-level Reactome category), is_in_disease,
#                                            disease, normal_pathway (ContentService), disease_group
#                                            (infectious_disease / mutated_proteins), parent_category
#                                            (direct parent pathway(s); empty if the parent is a
#                                            top-level category), normal_pathway_id, n_kin (kinase
#                                            universe members), min_3_kin (tested by the pipeline),
#                                            n_kin_not_in_normal / kin_not_in_normal (kinases of a
#                                            pathway with mutant/defect that its normal counterpart
#                                            lacks), excluded_by_default (see below)
#   reactome_v2_normal_counterpart_members.csv  normal_pathway_id, uniprot: every human UniProt
#                                            member (all levels) of each normal counterpart named in
#                                            the annotation, so networkPlot can apply the rule
#                                            below with any kinase universe
#
# Rule for pathways with mutant/defect or infection (excluded_by_default): kinase data carry no
# information on mutations, so a mutant/defect pathway whose kinases are all in its normal
# counterpart can only duplicate that normal pathway -> excluded. If it has at least one kinase its
# normal counterpart lacks, that set of kinases could specifically point to the mutant situation ->
# kept. Pathways without a normal counterpart (infections, some defects) are kept.
# excluded_by_default applies the rule with this script's kinase universe (UKAdb kinases known to
# SIGNOR); networkPlot's enrich_kinases() re-applies it with each run's universe.
suppressPackageStartupMessages(library(dplyr))
source("R/signor_connect.R")    # signor_get, signor_cache_dir
source("R/signor_pathways.R")   # signor_kinase_universe

DEFAULT_DEPTH <- 2
DEPTH_TOP <- c("Autophagy" = 2, "Cell Cycle" = 3, "Cell-Cell communication" = 2, "Cellular responses to stimuli" = 3,
  "Chromatin organization" = 2, "Circadian clock" = 2, "Developmental Biology" = 3, "Digestion and absorption" = 2,
  "Disease" = 4, "DNA Repair" = 2, "DNA Replication" = 2, "Drug ADME" = 2, "Extracellular matrix organization" = 2,
  "Gene expression (Transcription)" = 3, "Hemostasis" = 2, "Immune System" = 3, "Metabolism" = 3,
  "Metabolism of proteins" = 3, "Metabolism of RNA" = 2, "Muscle contraction" = 2, "Neuronal System" = 3,
  "Organelle biogenesis and maintenance" = 2, "Programmed Cell Death" = 3, "Protein localization" = 2,
  "Reproduction" = 3, "Sensory Perception" = 2, "Transport of small molecules" = 2, "Vesicle-mediated transport" = 2)
DEPTH_SIGNAL <- c("Signaling by Receptor Tyrosine Kinases" = 2, "Signaling by TGFB family members" = 2,
  "Signaling by GPCR" = 2, "Signaling by NOTCH" = 1, "Signaling by Hippo" = 1, "Signaling by Hedgehog" = 2,
  "Signaling by Leptin" = 1, "Integrin signaling" = 1, "Signaling by Nuclear Receptors" = 2,
  "MAPK family signaling cascades" = 2, "Intracellular signaling by second messengers" = 2,
  "Signaling by Rho GTPases, Miro GTPases and RHOBTB3" = 2, "Signaling by Non-Receptor Tyrosine Kinases" = 1,
  "MTOR signalling" = 1, "Death Receptor Signaling" = 2, "Signaling by Erythropoietin" = 1,
  "Signaling by WNT" = 2)
OUT_DIR   <- "../networkPlot/inst/extdata"
OUT_TABLE <- "reactome_v2_pathway_table.csv"
OUT_INFO  <- "reactome_v2_pathway_table_info.txt"
OUT_ANNOT <- "reactome_v2_pathway_annotation.csv"
OUT_NORMAL <- "reactome_v2_normal_counterpart_members.csv"
CONTENT_SERVICE <- "https://reactome.org/ContentService/data/query/"
INFECTIOUS_DISEASE <- "Infectious disease"   # Reactome sub-category of Disease (disease_group infectious_disease)
FILES <- c(names = "ReactomePathways.txt", relation = "ReactomePathwaysRelation.txt",
           members = "UniProt2Reactome_All_Levels.txt")

reactome_terminals <- function(pw_names, rel, depth_top = DEPTH_TOP, depth_signal = DEPTH_SIGNAL,
                               default_depth = DEFAULT_DEPTH) {
  pw_nm <- setNames(pw_names$name, pw_names$pw); nm_pw <- setNames(pw_names$pw, pw_names$name)
  kids <- split(rel$child, rel$parent)
  roots <- setdiff(pw_names$pw, rel$child)
  st_pw <- nm_pw[["Signal Transduction"]]
  cut_from <- function(p, d, depth = 1) {             # terminals under start p with cut depth d
    ch <- kids[[p]]
    if (depth >= d || is.null(ch)) return(p)
    unique(unlist(lapply(ch, cut_from, d = d, depth = depth + 1)))
  }
  starts <- c(setNames(unname(depth_top[pw_nm[setdiff(roots, st_pw)]]), setdiff(roots, st_pw)),
              setNames(unname(depth_signal[pw_nm[kids[[st_pw]]]]), kids[[st_pw]]))
  unlisted <- unname(pw_nm[names(starts)[is.na(starts)]])
  starts[is.na(starts)] <- default_depth
  term <- bind_rows(lapply(names(starts), function(s) tibble(pw = cut_from(s, starts[[s]]), category = pw_nm[[s]],
                                                             cut = starts[[s]]))) %>%
    distinct(pw, .keep_all = TRUE)
  list(terminals = term, unlisted = unlisted)
}

# One ContentService record (isInDisease, disease, normalPathway), cached as JSON in cache_dir.
# Reactome rate-limits: calls are `pause` s apart; HTTP 429 / 5xx / network errors are retried
# with growing waits. Returns NULL if every try failed (the pathway is then reported, not guessed).
reactome_query <- function(id, cache_dir, pause = 1, tries = 6) {
  f <- file.path(cache_dir, paste0(id, ".json"))
  if (file.exists(f)) return(jsonlite::read_json(f))
  for (i in seq_len(tries)) {
    resp <- tryCatch(httr::GET(paste0(CONTENT_SERVICE, id), httr::timeout(60),
                               httr::user_agent("PamGene Network_generation Reactome builder (R httr)")),
                     error = function(e) NULL)
    Sys.sleep(pause)
    if (!is.null(resp) && httr::status_code(resp) == 200) {
      body <- httr::content(resp, as = "text", encoding = "UTF-8")
      writeLines(body, f, useBytes = TRUE)
      return(jsonlite::fromJSON(body, simplifyVector = FALSE))
    }
    Sys.sleep(pause * 2^i)
  }
  NULL
}

# stId(s) of a ContentService field that holds one object or a list of objects
st_ids <- function(x) {
  if (is.null(x)) return(character())
  if (!is.null(x$stId)) return(x$stId)
  unlist(lapply(x, function(o) if (is.list(o) && !is.null(o$stId)) o$stId))
}

# displayName(s) of a ContentService field that holds one object or a list of objects
display_names <- function(x) {
  if (is.null(x)) return("")
  if (!is.null(x$displayName)) return(x$displayName)
  paste(vapply(x, function(o) if (is.list(o) && !is.null(o$displayName)) o$displayName else as.character(o), character(1)),
        collapse = "; ")
}

# Annotation table (R39) for the pathways of the table. all_lv: pathway-protein membership of all
# Reactome pathways (all levels); kinases: kinase universe (UniProt), kin_names: UniProt -> name.
reactome_annotation <- function(ids, pw_names, rel, cache_dir, all_lv, kinases, kin_names, pause = 1) {
  pw_nm <- setNames(pw_names$name, pw_names$pw); nm_pw <- setNames(pw_names$pw, pw_names$name)
  parents <- split(rel$parent, rel$child)
  roots <- setdiff(pw_names$pw, rel$child)
  anc_cache <- new.env()
  ancestors <- function(p) {
    if (!is.null(anc_cache[[p]])) return(anc_cache[[p]])
    pa <- parents[[p]]
    a <- if (is.null(pa)) character() else unique(c(pa, unlist(lapply(pa, ancestors))))
    anc_cache[[p]] <- a; a
  }
  inf <- nm_pw[[INFECTIOUS_DISEASE]]
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  recs <- lapply(seq_along(ids), function(i) {
    if (i %% 50 == 0) message("ContentService: ", i, " / ", length(ids))
    reactome_query(ids[i], cache_dir, pause)
  })
  failed <- ids[vapply(recs, is.null, logical(1))]
  if (length(failed)) stop("ContentService failed for ", length(failed), " pathways (rerun to retry, cached ones are kept): ",
                           paste(failed, collapse = ", "))
  is_dis <- vapply(recs, function(r) isTRUE(r$isInDisease), logical(1))
  normal_ids <- lapply(recs, function(r) {
    x <- st_ids(r$normalPathway)
    if (!length(x) && nzchar(display_names(r$normalPathway)))   # reference without stId: match by name
      x <- unname(nm_pw[strsplit(display_names(r$normalPathway), "; ")[[1]]])
    x[!is.na(x)]
  })
  kin_of <- function(p) unique(all_lv$uniprot[all_lv$pw %in% p & all_lv$uniprot %in% kinases])
  own_kin <- lapply(ids, kin_of)
  extra <- lapply(seq_along(ids), function(i) if (is_dis[i] && length(normal_ids[[i]])) setdiff(own_kin[[i]], kin_of(normal_ids[[i]])))
  has_normal <- is_dis & lengths(normal_ids) > 0
  tibble(
    pathway_id = ids, pathway_name = unname(pw_nm[ids]),
    category = vapply(ids, function(p) { a <- c(p, ancestors(p)); paste(sort(unique(pw_nm[intersect(a, roots)])), collapse = "; ") }, character(1)),
    is_in_disease = is_dis,
    disease = vapply(recs, function(r) display_names(r$disease), character(1)),
    normal_pathway = vapply(recs, function(r) display_names(r$normalPathway), character(1)),
    disease_group = ifelse(!is_dis, "", ifelse(vapply(ids, function(p) p == inf || inf %in% ancestors(p), logical(1)),
                                               "infectious_disease", "mutated_proteins")),
    parent_category = vapply(ids, function(p) paste(sort(unique(pw_nm[setdiff(parents[[p]], roots)])), collapse = "; "), character(1)),
    normal_pathway_id = vapply(normal_ids, paste, character(1), collapse = "; "),
    n_kin = lengths(own_kin),
    min_3_kin = lengths(own_kin) >= 3,
    n_kin_not_in_normal = ifelse(has_normal, lengths(extra), NA_integer_),
    kin_not_in_normal = vapply(extra, function(x) paste(sort(unname(kin_names[x])), collapse = ";"), character(1)),
    excluded_by_default = has_normal & lengths(extra) == 0)
}

# Members (all levels, human UniProt) of every normal counterpart named in the annotation.
normal_counterpart_members <- function(annot, all_lv) {
  ids <- unique(unlist(strsplit(annot$normal_pathway_id[nzchar(annot$normal_pathway_id)], "; ")))
  all_lv %>% filter(pw %in% ids) %>% transmute(normal_pathway_id = pw, uniprot) %>% distinct() %>%
    arrange(normal_pathway_id, uniprot)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) < 1) stop("Usage: Rscript tools/build_reactome_pathway_table.R <reactome folder> [<Reactome release>] [<output folder>]")
  rdir <- args[1]; release <- if (length(args) >= 2) args[2] else "not given (not in the flat files)"
  out_dir <- if (length(args) >= 3) args[3] else OUT_DIR
  if (!dir.exists(out_dir)) stop("Output folder not found: ", out_dir)
  out <- function(name) file.path(out_dir, name)
  paths <- file.path(rdir, FILES); names(paths) <- names(FILES)
  if (!all(file.exists(paths))) stop("Missing Reactome files: ", paste(paths[!file.exists(paths)], collapse = ", "))
  rd <- function(f, cols) readr::read_tsv(f, col_names = cols, show_col_types = FALSE,
                                          col_types = readr::cols(.default = "c"), quote = "")
  pw_names <- rd(paths[["names"]], c("pw", "name", "species")) %>% filter(species == "Homo sapiens")
  rel <- rd(paths[["relation"]], c("parent", "child")) %>% filter(grepl("^R-HSA-", parent), grepl("^R-HSA-", child))
  all_lv <- rd(paths[["members"]], c("uniprot", "pw", "url", "name", "evidence", "species")) %>%
    filter(species == "Homo sapiens") %>% mutate(uniprot = sub("-\\d+$", "", uniprot)) %>% distinct(pw, uniprot)
  cut <- reactome_terminals(pw_names, rel)
  pw_nm <- setNames(pw_names$name, pw_names$pw)
  pt <- all_lv %>% filter(pw %in% cut$terminals$pw) %>%
    transmute(pathway_id = pw, pathway_name = unname(pw_nm[pw]), uniprot) %>% distinct()
  readr::write_csv(pt, out(OUT_TABLE))

  dl <- format(file.mtime(paths), "%Y-%m-%d")
  depth_lines <- function(d) sprintf("  %-55s %d", names(d), d)
  writeLines(c(
    "Reactome v2 pathway table (reactome_v2_pathway_table.csv), built by Network_generation/tools/build_reactome_pathway_table.R",
    paste("built:", format(Sys.Date())),
    paste("Reactome release:", release),
    "Reactome flat files (download date = file date):",
    sprintf("  %-35s %s", FILES, dl),
    "",
    "Depth per top-level category (1 = the category itself):", depth_lines(DEPTH_TOP),
    "Depth per Signal Transduction subcategory (1 = the subcategory itself):", depth_lines(DEPTH_SIGNAL),
    paste0("Unlisted categories (default depth ", DEFAULT_DEPTH, "): ", if (length(cut$unlisted)) paste(cut$unlisted, collapse = "; ") else "none"),
    "",
    paste("terminal pathways:", nrow(cut$terminals)),
    paste("pathways in the table (with human UniProt members):", n_distinct(pt$pathway_id)),
    paste("proteins:", n_distinct(pt$uniprot)),
    paste("rows (pathway-protein pairs):", nrow(pt))), out(OUT_INFO))
  kinases <- signor_kinase_universe()
  ukadb <- networkPlot::ukadb_kinases()
  annot <- reactome_annotation(unique(pt$pathway_id), pw_names, rel, file.path(rdir, "contentservice"), all_lv,
                               kinases, setNames(ukadb$name, ukadb$uniprot))
  readr::write_csv(annot, out(OUT_ANNOT), na = "")
  readr::write_csv(normal_counterpart_members(annot, all_lv), out(OUT_NORMAL))
  cat(paste("annotation:", OUT_ANNOT, "-", nrow(annot), "pathways,", sum(annot$is_in_disease), "disease (",
            sum(annot$disease_group == "infectious_disease"), "infectious_disease,",
            sum(annot$disease_group == "mutated_proteins"), "mutated_proteins)"),
      paste("kinase universe (UKAdb kinases known to SIGNOR):", length(kinases), "; pathways with >= 3 of them (min_3_kin):",
            sum(annot$min_3_kin), "of which with mutant/defect or infection:", sum(annot$min_3_kin & annot$is_in_disease),
            "; excluded by default:", sum(annot$min_3_kin & annot$excluded_by_default)),
      file = out(OUT_INFO), append = TRUE, fill = TRUE)
  cat("written:", OUT_TABLE, "-", n_distinct(pt$pathway_id), "pathways,", nrow(pt), "rows;", OUT_INFO, ";", OUT_ANNOT, ";", OUT_NORMAL, "\n")
  invisible(pt)
}

if (sys.nframe() == 0) main()
