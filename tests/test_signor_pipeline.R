# Toy checks for the SIGNOR pipeline pieces (plans/signor_hybrid_network.md V9, V12-V14, V16-V18, R4).
# Run from the repo root with R 4.3.0:
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tests/test_signor_pipeline.R
suppressMessages(library(dplyr))
source("R/signor_connect.R")
source("R/signor_local.R")
source("R/signor_hybrid.R")
source("R/signor_input.R")
source("R/signor_pathways.R")
source("R/signor_pipeline.R")

fails <- 0
check <- function(desc, ok) cat(if (isTRUE(ok)) "PASS" else { fails <<- fails + 1; "FAIL" }, desc, "\n")

types <- c(K = "protein", P = "protein", H = "phenotype", E = "protein")
n_rel <- 0
rel <- function(a, b, score = 0.5, effect = "up-regulates", direct = "t") {
  n_rel <<- n_rel + 1
  tibble(ENTITYA = a, TYPEA = unname(types[substr(a, 1, 1)]), IDA = a, ENTITYB = b,
         TYPEB = unname(types[substr(b, 1, 1)]), IDB = b, EFFECT = effect, DIRECT = direct, SCORE = score,
         SIGNOR_ID = sprintf("SIGNOR-P%03d", n_rel))
}

# ---- R4: a phenotype may be a bridge now ---------------------------------------------------------
l2 <- bind_rows(rel("K1", "K2"), rel("E1", "H9"), rel("H9", "K1"))
hb <- hybrid_build(filter(l2, IDA %in% c("K1", "K2"), IDB %in% c("K1", "K2")), l2, c("K1", "K2", "E1"))
check("R4: E1 attached through phenotype bridge H9", identical(hb$path_log$X, "H9"))

# ---- V12: terminal phenotypes, rising minimum ----------------------------------------------------
core <- rel("K1", "K2")
kin <- paste0("K", 1:4)
mk <- function(ph, ks) bind_rows(lapply(ks, function(k) rel(k, ph)))
# 12 phenotypes with 2 kinase links each, 4 of them with a 3rd link; H99 has 1 link
l2 <- bind_rows(core, rel("K2", "K3"), rel("K3", "K4"),
                bind_rows(lapply(1:12, function(i) mk(sprintf("H%02d", i), kin[1:2]))),
                bind_rows(lapply(1:4, function(i) rel(kin[3], sprintf("H%02d", i)))),
                rel("K1", "H99"))
l1 <- filter(l2, IDA %in% kin, IDB %in% kin)
hb <- hybrid_build(l1, l2, kin)
ph <- hybrid_terminal_phenotypes(hb, 2, 10)
check("V12: 12 qualify at 2 -> minimum raised to 3", ph$min_used == 3)
check("V12: the 4 phenotypes with 3 kinases kept", setequal(ph$ids, sprintf("H%02d", 1:4)))
check("V12: at most 10 phenotypes", length(ph$ids) <= 10)
check("V12: every kept phenotype has >= min kinases", all(ph$counts$n_kinases[ph$counts$id %in% ph$ids] >= ph$min_used))
check("V12: their relations are the kinase links (3 each)", length(ph$signor_ids) == 12)
ph2 <- hybrid_terminal_phenotypes(hb, 2, 20)
check("V12: with max 20 the minimum stays 2 (12 phenotypes, not H99)", ph2$min_used == 2 && length(ph2$ids) == 12)

# ---- Pathways: networkPlot's test with SIGNOR's background and selector texts ------------------------
# The test itself (Fisher, BH, selector rule, disease filter) is covered by networkPlot's own tests.
pt <- tibble::tribble(~pathway_id, ~pathway_name, ~uniprot,
  "P1", "path one", c("K1", "K2", "K3", "K4", "K5", "B1"),
  "P2", "path two", c("K4", "K5", "K6", "K7", "K8", "K11"),
  "P4", "path, four", c("K9", "K10")) %>% tidyr::unnest(uniprot)
ukadb <- tibble(name = paste0("k", 1:11), uniprot = paste0("K", 1:11))
nodes <- tibble(id = c("K1", "K2", "K3", "K4", "K5", "B1", "H1"), name = c("k1", "k2", "k3", "k4", "k5", "b1", "h1"),
                role = c(rep("kinase", 5), "bridge", "phenotype"), compartment = "cytoplasm", degree = 1L)
en <- signor_enrichment(nodes, paste0("K", 1:10), pt, universe = ukadb, min_n_hits = 3)
e1 <- en$enrichment[en$enrichment$pw_id == "P1", ]
# by hand: K11 is not known to SIGNOR; background K1..K8 (P4 has < 3 kinases), N = 8, n = 5, K = 5, k = 5
check("pathways: background = UKAdb kinases SIGNOR knows, in a tested pathway (N = 8); p by hand (1/56), FDR over 2 pathways",
      en$params$value[en$params$parameter == "background_size"] == "8" && isTRUE(all.equal(e1$p_value, 1 / 56)) &&
        isTRUE(all.equal(e1$fdr, 2 / 56)))
check("pathways: only kinases are tested, not the bridge B1 in the same pathway", e1$hits == "k1;k2;k3;k4;k5")
check("R30: CSV columns", identical(names(en$pathways), c("pw_id", "pw_name", "category", "n_hits", "hits", "pw_size_ukadb",
      "p_value", "fdr", "in_selector", "also_matches")) && identical(en$pathways$pw_id, "P1"))
np <- signor_add_pathways(nodes, pt, en$enrichment)
check("nodes CSV: kinases and bridges get their selector pathways, others stay empty",
      identical(np$selector_pathways, c(rep("path one", 6), "")) && identical(names(np)[4:5], c("compartment", "selector_pathways")))
lab <- pathway_selector_label(dplyr::filter(en$enrichment, in_selector))
check("V14: selector label shows rank, hits / pathway kinases, p and FDR", grepl("^01[.] path one [(]5/5 [|] p 0[.]018 [|] FDR 0[.]036[)]$", lab))
check("V14: no comma in selector labels (visNetwork splits on commas)",
      !any(grepl(",", pathway_selector_label(dplyr::mutate(en$enrichment, pw_name = "a, b")))))

dup <- signor_enrichment(nodes, paste0("K", 1:10), dplyr::bind_rows(pt, tibble(pathway_id = "P5", pathway_name = "path one again", uniprot = c(paste0("K", 1:5), "K9"))),
                         universe = ukadb, min_n_hits = 3, min_pw_kin = 3)$enrichment
check("pathways with the same hits: only the smallest p is in the selector, and the page note says so",
      identical(dup$pw_id[dup$in_selector], "P1") && dup$also_matches[dup$in_selector] == "path one again" &&
        grepl("same kinases are listed once", pathway_selector_note(dup)))

# the selector note names the rule networkPlot applied: 23 pass p < 0.05, 21 of them FDR < 0.3
sw_pt <- function(n_strong) dplyr::bind_rows(
  tibble(pathway_id = rep(sprintf("S%02d", seq_len(n_strong)), each = 3), uniprot = rep(c("K1", "K2", "K3"), n_strong)),
  tibble(pathway_id = rep(c("W1", "W2"), each = 6), uniprot = rep(c("K1", "K2", "K3", "K4", "K11", "K12"), 2)),
  tibble(pathway_id = rep(paste0("F", 1:6), each = 3),
         uniprot = c("K5", "K13", "K14", "K6", "K15", "K16", "K7", "K17", "K18", "K8", "K19", "K20", "K9", "K24", "K25", "K10", "K26", "K27")),
  tibble(pathway_id = "F7", uniprot = paste0("K", 28:40)),
  tibble(pathway_id = rep(sprintf("N%03d", 1:400), each = 3), uniprot = rep(c("K21", "K22", "K23"), 400))) %>%
  dplyr::mutate(pathway_name = pathway_id)
sw_en <- function(n_strong) signor_enrichment(tibble(id = paste0("K", 1:10), name = paste0("k", 1:10), role = "kinase"), paste0("K", 1:40),
                                              sw_pt(n_strong), universe = tibble(name = paste0("k", 1:40), uniprot = paste0("K", 1:40)))$enrichment
many <- sw_en(21); few <- sw_en(11)
check("V16: more than 20 pass -> FDR < 0.3 applied, and the note says so",
      sum(many$in_selector) == 1 && lengths(strsplit(many$also_matches[many$in_selector], "; ")) == 20 &&
        grepl("same kinases are listed once", pathway_selector_note(many)) && grepl("23 pathways have p < 0.05", pathway_selector_note(many)) &&
        grepl("FDR < 0.3 are listed", pathway_selector_note(many)))
check("V16: 20 or fewer pass -> no FDR cut, and the note says so",
      sum(few$in_selector) == 2 && grepl("not used to select", pathway_selector_note(few)))

# real pathway sets (cached SIGNOR protein list and pathways)
ids <- signor_uniprot_ids()
none <- tibble(id = character(), name = character(), role = character())
par <- function(...) { p <- signor_enrichment(none, ids, ...)$params; stats::setNames(p$value, p$parameter)[c("background_size", "n_pw_tested")] }
check("Reactome v2: 311 background kinases, 130 pathways tested; 147 with all, 119 (N = 307) with none",
      identical(unname(par()), c("311", "130")) && par(include_disease = "all")[["n_pw_tested"]] == "147" &&
        identical(unname(par(include_disease = "none")), c("307", "119")))
check("SIGNOR pathways as pathway set: 120 background kinases, 80 pathways tested",
      identical(unname(par(signor_pathway_table())), c("120", "80")))

# ---- R32: warn about output paths Excel can't open ---------------------------------------------------
long <- file.path(tempdir(), strrep("x", 230), "a.csv")
w <- tryCatch({ signor_check_path_length(long); NULL }, warning = function(w) conditionMessage(w))
check("R32: a path over 218 characters warns, naming the file", !is.null(w) && grepl("a.csv", w, fixed = TRUE))
check("R32: a short path doesn't warn", is.null(tryCatch({ signor_check_path_length("x.csv"); NULL },
                                                         warning = function(w) "warned")))

# ---- form-complex edges have their own colour, and a legend entry only when drawn ------------------
widget_edges <- function(effects) {
  r <- apply_tier_rule(bind_rows(lapply(seq_along(effects), function(i) rel("K1", paste0("P", i), effect = effects[i]))) %>%
                         mutate(MECHANISM = "", RESIDUE = "", SEQUENCE = "", PMID = "1", SENTENCE = "", TAX_ID = "10090"))
  ids <- c("K1", paste0("P", seq_along(effects)))
  w <- signor_network_widget(tibble(uniprot = ids, name = ids, degree = 1L, stat = 1), collapse_edges(r), r,
                             "stat", "stat", c(stat = "stat"))
  x <- Filter(function(e) inherits(e, "visNetwork"), w)[[1]]$x
  list(edges = x$edges, legend = x$legend$edges)
}
w <- widget_edges(c("up-regulates", "form complex", "unknown"))
edge_col <- function(class) edge_look(0.5, EFFECT_COLOURS[[class]], 1)$color
check("form complex edge has its own colour",
      identical(unname(w$edges$color[w$edges$to == "P2"]), edge_col("form complex")) &&
        identical(unname(w$edges$color[w$edges$to == "P3"]), edge_col("other")))
check("form complex keeps edge tier 5", relation_tier("form complex", "t") == 5L)
check("legend lists form complex when drawn", "forms complex" %in% w$legend$label)
check("legend omits form complex when not drawn", !"forms complex" %in% widget_edges("up-regulates")$legend$label)

check("up red, down blue, form complex purple, unknown grey",
      identical(unname(EFFECT_COLOURS[edge_colour_class(c("up-regulates activity", "down-regulates", "form complex", "unknown"))]),
                c("#d73027", "#2b6cb0", "#8e44ad", "#8c8c8c")))

# ---- tax_id: filter and display --------------------------------------------------------------------
tx <- tibble(SIGNOR_ID = c("a", "b", "c", "d"), TAX_ID = c("9606", "10090", "-1", ""))
check("tax_id: NULL keeps every relation", nrow(filter_tax_id(tx)) == 4)
check("tax_id: one or several systems", identical(filter_tax_id(tx, 9606)$SIGNOR_ID, "a") &&
        identical(filter_tax_id(tx, c(9606, -1))$SIGNOR_ID, c("a", "c")))
check("tax_id: NA also keeps relations without a TAX_ID", identical(filter_tax_id(tx, c(9606, NA))$SIGNOR_ID, c("a", "d")))
check("tax_id: labels", identical(tax_label(c("9606", "-1", "", "8355")), c("human (9606)", "in vitro (-1)", "not given", "8355")))
check("tax_id: shown when an edge is clicked", all(grepl("mouse (10090)", w$edges$evidence, fixed = TRUE)))

# ---- SIGNOR score: threshold on every relation, edge look ------------------------------------------
core <- bind_rows(rel("K1", "K2", 0.1), rel("K1", "K3", 0.9))
l2 <- bind_rows(core, rel("E1", "P1", 0.9), rel("P1", "K1", 0.2), rel("E2", "P2", 0.5), rel("P2", "K1", 0.4)) %>% mutate(TAX_ID = "9606")
build <- function(m) hybrid_build(filter_relations(filter(l2, SIGNOR_ID %in% core$SIGNOR_ID), NULL, m), filter_relations(l2, NULL, m), c("K1", "K2", "K3", "E1", "E2"))
check("min_edge_score: default keeps every edge", setequal(build(0)$roles$id[build(0)$roles$role != "bridge"], c("K1", "K2", "K3", "E1", "E2")))
check("min_edge_score: weak bridge edges and weak edges between input kinases are dropped",
      setequal(build(0.3)$roles$id, c("K1", "K3", "E2", "P2")))
check("min_edge_score: the threshold itself passes", "E2" %in% build(0.4)$roles$id && !"E2" %in% build(0.45)$roles$id)
alpha <- as.numeric(sub(".*,([0-9.]+)\\)$", "\\1", edge_look(c(NA, 0.2, 0.45, 0.7, 1), "#d73027", 1)$color))
check("edge look: fainter with lower score, full colour from 0.7, no score = faintest",
      isTRUE(all.equal(alpha, c(0.2, 0.2, 0.6, 1, 1))))

# ---- V9 (static): the SIGNOR step doesn't need networkGen (ADR 0004) --------------------------------
pipeline_files <- c("R/signor_input.R", "R/signor_pipeline.R", "R/signor_pathways.R", "R/signor_hybrid.R", "R/signor_connect.R")
hits <- unlist(lapply(pipeline_files, function(f) grep("networkGen::|library\\(networkGen", readLines(f), value = TRUE)))
check("V9: no networkGen call in the pipeline files", length(hits[!grepl("^\\s*#", hits)]) == 0)
check("V9: networkGen not loaded by the SIGNOR step", !"networkGen" %in% loadedNamespaces())

cat(if (fails == 0) "\nALL PASS\n" else sprintf("\n%d FAILED\n", fails))
quit(status = if (fails == 0) 0 else 1)
