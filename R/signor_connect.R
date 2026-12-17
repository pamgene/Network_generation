# SIGNOR API access, relation rules and the network widget of the SIGNOR causal networks
# (R/signor_pipeline.R).
#
# The SIGNOR REST API (https://signor.uniroma2.it, CC BY 4.0); the pipeline uses it only with
# signor_source = "api", by default relations come from the snapshot (R/signor_local.R):
#   getData.php?type=connect&level=1&proteins=<ids>  -- relations among the query proteins only
#   getData.php?type=connect&level=2&proteins=<ids>  -- plus bridges (R/signor_hybrid.R)
#   getPathwayData.php?description&relations         -- pathway table (R/signor_pathways.R)
# The relations are taken as returned, minus self-loops (IDA == IDB, e.g. autophosphorylation).
#
# Node compartments (extracellular / receptor / cytoplasm / nucleus) are not in the REST API;
# they are read from the website's search result page (search_result.php, undocumented),
# see signor_web_compartments(), with a saved table as fallback (signor_compartment_table()).

SIGNOR_BASE <- "https://signor.uniroma2.it/getData.php"
SIGNOR_UA   <- "PamGene Network_generation SIGNOR prototype (R httr; www.pamgene.com)"
SIGNOR_COLS <- c("ENTITYA", "TYPEA", "IDA", "DATABASEA", "ENTITYB", "TYPEB", "IDB", "DATABASEB",
                 "EFFECT", "MECHANISM", "RESIDUE", "SEQUENCE", "TAX_ID", "CELL_DATA", "TISSUE_DATA",
                 "MODULATOR_COMPLEX", "TARGET_COMPLEX", "MODIFICATIONA", "MODASEQ", "MODIFICATIONB",
                 "MODBSEQ", "PMID", "DIRECT", "NOTES", "ANNOTATOR", "SENTENCE", "SIGNOR_ID", "SCORE")

`%||%` <- function(a, b) if (is.null(a)) b else a

# Response cache outside any results tree (pipeline outputs must not contain it).
signor_cache_dir <- function() tools::R_user_dir("signor", which = "cache")

signor_connect_url <- function(ids, level = 1, organism = "human") {
  paste0(SIGNOR_BASE, "?type=connect&level=", level, if (organism != "human") paste0("&organism=", SIGNOR_ORGANISMS[[organism]]), "&proteins=", paste(sort(unique(ids)), collapse = ","))
}

# GET `url`, cached in `cache_dir` under the MD5 of the URL (the URL holds the sorted input IDs).
# Returns list(body, url, retrieved, from_cache). Calls are sequential with `pause` seconds
# after each real request, so a loop over many contrasts stays polite to the server.
signor_get <- function(url, cache_dir, pause = 1, timeout = 60) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  key       <- digest::digest(url, algo = "md5", serialize = FALSE)
  body_file <- file.path(cache_dir, paste0(key, ".tsv"))
  meta_file <- file.path(cache_dir, paste0(key, ".json"))

  if (file.exists(body_file) && file.exists(meta_file)) {
    meta <- jsonlite::read_json(meta_file)
    return(list(body = readr::read_file(body_file), url = url,
                retrieved = meta$retrieved, from_cache = TRUE))
  }

  resp <- httr::GET(url, httr::user_agent(SIGNOR_UA), httr::timeout(timeout))
  httr::stop_for_status(resp, task = paste("query SIGNOR:", url))
  body <- httr::content(resp, as = "text", encoding = "UTF-8")
  retrieved <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  Sys.sleep(pause)
  # SIGNOR answers a server-side PHP error with status 200 and an HTML error page: fail, don't cache it
  if (grepl("<b>(Fatal error|Warning|Parse error)</b>", body)) {
    stop("SIGNOR returned a server error page for ", url, ": ",
         trimws(gsub("<[^>]+>|\\s+", " ", substr(body, 1, 300))))
  }

  readr::write_file(body, body_file)
  jsonlite::write_json(list(url = url, retrieved = retrieved), meta_file, auto_unbox = TRUE)
  list(body = body, url = url, retrieved = retrieved, from_cache = FALSE)
}

# Headerless 28-column TSV -> tibble of character columns (SCORE numeric).
# Split by hand: SIGNOR text fields contain quotes, and trailing empty fields
# are dropped by strsplit, so rows are padded back to 28 columns.
signor_parse <- function(body) {
  lines <- sub("\r$", "", strsplit(body, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines) & lines != "No result found."]
  if (length(lines) == 0) {
    empty <- tibble::as_tibble(stats::setNames(rep(list(character()), length(SIGNOR_COLS)), SIGNOR_COLS))
    return(dplyr::mutate(empty, SCORE = numeric()))
  }
  fields <- strsplit(lines, "\t", fixed = TRUE)
  extra  <- unlist(lapply(fields, function(f) f[-seq_len(min(length(f), length(SIGNOR_COLS)))]))
  if (any(nzchar(extra))) stop("SIGNOR returned more than ", length(SIGNOR_COLS), " columns")
  rows <- lapply(fields, function(f) { f <- f[seq_len(length(SIGNOR_COLS))]; f[is.na(f)] <- ""; f })
  out <- tibble::as_tibble(stats::setNames(as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE),
                                           SIGNOR_COLS))
  dplyr::mutate(out, SCORE = suppressWarnings(as.numeric(SCORE)))
}

SIGNOR_SEARCH_URL <- "https://signor.uniroma2.it/search_result.php"
# Band order of the layered network, top to bottom, with band label and shading.
COMPARTMENT_BANDS <- tibble::tribble(
  ~compartment,        ~label,                                   ~fill,
  "extracellular",     "Extracellular",                          "#e8f1fa",
  "receptor",          "Receptor / membrane",                    "#fcefd9",
  "cytoplasm",         "Cytoplasm",                              "#fbfbe6",
  "nucleus",           "Nucleus",                                "#e6f3e6",
  "phenotype",         "Phenotypes",                             "#f3e9f7"
)

# Compartments as the SIGNOR website draws them, from the "search" result page for `ids`
# (POST search_result.php, the form behind the website's connect search). The page's inline JS
# fills `extracellular`, `receptors` and `factors` (transcription factors, drawn on the nucleus
# in the site's graphSignor.js); every other node is cytoplasm. The hidden `relation_list` field
# lists the SIGNOR IDs of the relations the page shows.
# Only the extracted part is cached (the page is ~3 MB), under the MD5 of URL + form; a page
# that cannot be parsed is not cached, so the next run tries again. Never throws: returns
# list(ok, message, compartments = tibble(uniprot, compartment), relation_ids, url, retrieved).
signor_web_compartments <- function(ids, cache_dir, multi = "connect", pause = 1, timeout = 120, organism = "human") {
  ids  <- sort(unique(ids))
  form <- list(organism = organism, beta = "3.0", multi = multi, entity = paste(ids, collapse = ","))
  key  <- digest::digest(paste(c(SIGNOR_SEARCH_URL, multi, if (organism != "human") organism, form$entity), collapse = " "), algo = "md5", serialize = FALSE)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  body_file <- file.path(cache_dir, paste0(key, "_web.txt"))
  meta_file <- file.path(cache_dir, paste0(key, "_web.json"))
  fail <- function(msg, retrieved = NA_character_) {
    list(ok = FALSE, message = msg, compartments = tibble::tibble(uniprot = character(), compartment = character()),
         relation_ids = character(), url = SIGNOR_SEARCH_URL, retrieved = retrieved)
  }

  if (file.exists(body_file) && file.exists(meta_file)) {
    extract <- readr::read_file(body_file)
    retrieved <- jsonlite::read_json(meta_file)$retrieved
  } else {
    page <- tryCatch({
      resp <- httr::POST(SIGNOR_SEARCH_URL, body = form, encode = "form",
                         httr::user_agent(SIGNOR_UA), httr::timeout(timeout))
      httr::stop_for_status(resp, task = "load the SIGNOR search page")
      httr::content(resp, as = "text", encoding = "UTF-8")
    }, error = function(e) e)
    Sys.sleep(pause)
    retrieved <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    if (inherits(page, "error")) return(fail(paste("request failed:", conditionMessage(page)), retrieved))
    if (!grepl("var extracellular", page, fixed = TRUE) || !grepl("name='relation_list'", page, fixed = TRUE))
      return(fail("search page has no layer arrays / relation_list (layout changed?)", retrieved))
    pushes  <- regmatches(page, gregexpr("(extracellular|receptors|factors)\\.push\\('[^']*'\\);", page))[[1]]
    rel_tag <- regmatches(page, regexpr("name='relation_list' value='[^']*'", page))
    extract <- paste(c(pushes, rel_tag), collapse = "\n")
    readr::write_file(extract, body_file)
    jsonlite::write_json(list(url = SIGNOR_SEARCH_URL, form = form, retrieved = retrieved), meta_file, auto_unbox = TRUE)
  }

  layer_ids <- function(arr) {
    m <- regmatches(extract, gregexpr(paste0(arr, "\\.push\\('[^']*'\\)"), extract))[[1]]
    sub(".*\\('([^']*)'\\)$", "\\1", m)
  }
  rel <- regmatches(extract, regexpr("name='relation_list' value='[^']*'", extract))
  if (length(rel) == 0) return(fail("cached search page extract has no relation_list", retrieved))
  rel <- sub("^name='relation_list' value='", "", sub("'$", "", rel))
  ext <- layer_ids("extracellular"); rec <- layer_ids("receptors"); fac <- layer_ids("factors")
  list(ok = TRUE, message = "",
       compartments = tibble::tibble(
         uniprot = ids,
         compartment = dplyr::case_when(ids %in% ext ~ "extracellular", ids %in% rec ~ "receptor",
                                        ids %in% fac ~ "nucleus", TRUE ~ "cytoplasm")),
       relation_ids = strsplit(rel, ",", fixed = TRUE)[[1]], url = SIGNOR_SEARCH_URL, retrieved = retrieved)
}

# Saved compartments (data/signor_compartments.csv, written by tools/build_signor_compartments.R).
signor_compartment_table <- function(file = "data/signor_compartments.csv") {
  if (!file.exists(file)) return(tibble::tibble(uniprot = character(), compartment = character()))
  readr::read_csv(file, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
}

# Compares the web page's relation_list with the API's raw SIGNOR_IDs (self-loops included).
signor_web_cross_check <- function(web, raw) {
  if (!web$ok) return(list(ok = FALSE, text = paste("not run:", web$message)))
  api <- raw$SIGNOR_ID
  if (setequal(web$relation_ids, api) && length(web$relation_ids) == length(api))
    return(list(ok = TRUE, text = sprintf("passed: web relation_list = API SIGNOR_IDs (%d relations, self-loops included)",
                                          length(api))))
  list(ok = FALSE, text = sprintf("failed: web %d relations, API %d; %d only on web, %d only in API",
                                  length(web$relation_ids), length(api),
                                  length(setdiff(web$relation_ids, api)), length(setdiff(api, web$relation_ids))))
}

pubmed_url   <- function(pmid) paste0("https://pubmed.ncbi.nlm.nih.gov/", pmid, "/")
relation_url <- function(signor_id) paste0("https://signor.uniroma2.it/relation_result.php?id=", signor_id)
is_pmid      <- function(x) grepl("^[0-9]+$", x)

effect_class <- function(effect) {
  dplyr::case_when(startsWith(effect, "up-regulates")   ~ "up-regulates",
                   startsWith(effect, "down-regulates") ~ "down-regulates",
                   TRUE                                  ~ "other")
}
# Edge colour classes: the effect classes, with "form complex" separate from the unknown-sign rest.
edge_colour_class <- function(effect) ifelse(effect == "form complex", "form complex", effect_class(effect))
EFFECT_COLOURS <- c("up-regulates" = "#d73027", "down-regulates" = "#2b6cb0", "form complex" = "#8e44ad",
                    "other" = "#8c8c8c")

# Look of an edge: opacity = SIGNOR score, width = number of relations. Opacity runs from SCORE_RANGE[1]
# or less (faintest) to SCORE_RANGE[2] or more (full colour); in the 26 comparison networks edge scores
# start at 0.2 and their median is about 0.4.
SCORE_RANGE <- c(0.2, 0.7)
edge_look <- function(score, colour, n_relations) {
  s <- (pmin(pmax(dplyr::coalesce(score, 0), SCORE_RANGE[1]), SCORE_RANGE[2]) - SCORE_RANGE[1]) / diff(SCORE_RANGE)
  rgb <- grDevices::col2rgb(colour)
  list(color = sprintf("rgba(%d,%d,%d,%s)", rgb[1, ], rgb[2, ], rgb[3, ], round(0.2 + 0.8 * s, 2)),
       width = 1 + log2(n_relations))
}

# Explanation of the two edge qualities, with sample lines, and of the score; shown in every network HTML.
edge_note <- function() {
  sample <- function(score, n, label) {
    l <- edge_look(score, EFFECT_COLOURS[["up-regulates"]], n)
    htmltools::span(style = "margin-left:12px; white-space:nowrap;", htmltools::span(style = sprintf(
      "display:inline-block; width:45px; vertical-align:middle; margin-right:4px; border-top:%.1fpx solid %s;", l$width, l$color)), label)
  }
  htmltools::div(style = "margin: 4px 0; font-size: 90%;",
    htmltools::div(htmltools::strong("Edge faintness = SIGNOR score."), "The fainter, the lower the score.",
                   sample(0.2, 3, "0.2"), sample(0.4, 3, "0.4"), sample(0.7, 3, "0.7 or more")),
    htmltools::div(htmltools::strong("Edge thickness = number of relations."),
                   "A relation is one finding from one article, e.g. one phosphorylation site.",
                   sample(0.7, 1, "1"), sample(0.7, 4, "4"), sample(0.7, 16, "16")),
    htmltools::div(htmltools::strong("SIGNOR score (0.1 to 1):"), "SIGNOR's confidence in a relation. It rises with the number",
                   "of supporting articles and with how often the two partners occur together in SIGNOR pathways, Reactome and UniProt.",
                   "It is not the size of the effect. A low score often means little studied, not wrong."))
}

# TAX_ID: the experimental system a relation was observed in, not the species of its proteins.
TAX_LABELS <- c("9606" = "human", "10090" = "mouse", "10116" = "rat", "-1" = "in vitro", "9534" = "green monkey",
                "10029" = "Chinese hamster", "9823" = "pig", "9615" = "dog", "9913" = "cow", "7227" = "fruit fly")
tax_label <- function(tax_id) {
  id <- dplyr::coalesce(as.character(tax_id), "")
  ifelse(id == "", "not given", ifelse(id %in% names(TAX_LABELS), paste0(TAX_LABELS[id], " (", id, ")"), id))
}

# Keeps the relations observed in one of the `tax_id` systems; NULL keeps all, NA in `tax_id` also
# keeps relations without a TAX_ID.
filter_tax_id <- function(rel, tax_id = NULL) {
  if (is.null(tax_id)) return(rel)
  dplyr::filter(rel, dplyr::coalesce(as.character(TAX_ID), "") %in% dplyr::coalesce(as.character(tax_id), ""))
}

# Relations allowed in a network: the tax_id filter, and a SIGNOR score of at least min_edge_score
# (0 = no threshold; a relation without a score counts as 0). Applies to every relation, also those
# directly between input kinases.
filter_relations <- function(rel, tax_id = NULL, min_edge_score = 0) {
  dplyr::filter(filter_tax_id(rel, tax_id), dplyr::coalesce(SCORE, 0) >= min_edge_score)
}

# Evidence tiers, best first: 1 direct up/down-regulation, 2 indirect up/down-regulation,
# 3 direct with unknown sign, 4 indirect with unknown sign, 5 form complex (binding, no direction).
TIER_LABELS <- c("direct up/down", "indirect up/down", "direct unknown sign", "indirect unknown sign",
                 "form complex")
# Evidence tier of each relation (see TIER_LABELS).
relation_tier <- function(effect, direct) {
  dplyr::case_when(effect_class(effect) != "other" & direct == "t" ~ 1L,
                   effect_class(effect) != "other"                  ~ 2L,
                   effect == "form complex"                         ~ 5L,
                   direct == "t"                                    ~ 3L,
                   TRUE                                             ~ 4L)
}

# Adds evidence_tier, in_network and dropped_reason to (self-loop-free) relations.
# Rows are never removed, so the relations sheet keeps all evidence.
apply_tier_rule <- function(relations) {
  relations %>%
    dplyr::mutate(evidence_tier = relation_tier(EFFECT, DIRECT)) %>%
    dplyr::group_by(IDA, IDB) %>%
    dplyr::mutate(best_tier = min(evidence_tier)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(in_network = evidence_tier == best_tier,
                  dropped_reason = ifelse(in_network, "", paste("lower tier than", TIER_LABELS[best_tier]))) %>%
    dplyr::select(-best_tier)
}

# One drawn edge per source -> target -> EFFECT, as the SIGNOR website draws them.
collapse_edges <- function(relations) {
  relations %>%
    dplyr::group_by(source = IDA, target = IDB, effect = EFFECT) %>%
    dplyr::summarise(
      source_name = dplyr::first(ENTITYA),
      target_name = dplyr::first(ENTITYB),
      n_relations = dplyr::n(),
      max_score   = if (all(is.na(SCORE))) NA_real_ else max(SCORE, na.rm = TRUE),
      mechanisms  = paste(sort(unique(MECHANISM[nzchar(MECHANISM)])), collapse = "; "),
      any_direct  = any(DIRECT == "t"),
      pmids       = paste(unique(PMID), collapse = "; "),
      signor_ids  = paste(SIGNOR_ID, collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::select(source, source_name, target, target_name, effect, n_relations, max_score,
                  mechanisms, any_direct, pmids, signor_ids)
}

# Diverging blue-white-red scale, symmetric around 0.
statistic_colours <- function(x, limit = max(abs(x), na.rm = TRUE)) {
  pal <- grDevices::colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(101)
  if (!is.finite(limit) || limit == 0) limit <- 1
  idx <- round((pmax(pmin(x, limit), -limit) + limit) / (2 * limit) * 100) + 1
  ifelse(is.na(x), "#d9d9d9", pal[idx])
}

esc <- function(x) htmltools::htmlEscape(ifelse(is.na(x), "", as.character(x)))

link_html <- function(url, text) {
  sprintf('<a href="%s" target="_blank" style="white-space:nowrap">%s</a>', url, esc(text))
}

pmid_html <- function(pmid) ifelse(is_pmid(pmid), link_html(pubmed_url(pmid), pmid), esc(pmid))

# HTML evidence table shown when an edge is clicked.
evidence_html <- function(rel, header) {
  rows <- sprintf(
    "<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>",
    esc(rel$MECHANISM), esc(rel$RESIDUE), paste0("<code>", esc(rel$SEQUENCE), "</code>"),
    pmid_html(rel$PMID), ifelse(rel$DIRECT == "t", "yes", "no"), esc(tax_label(rel$TAX_ID)), esc(rel$SCORE),
    link_html(relation_url(rel$SIGNOR_ID), rel$SIGNOR_ID), esc(rel$SENTENCE))
  paste0("<h4>", header, "</h4>",
         "<table class='evidence'><thead><tr><th>Mechanism</th><th>Residue</th><th>Sequence</th>",
         "<th>PMID</th><th>Direct</th><th>Observed in (tax ID)</th><th>Score</th><th>SIGNOR ID</th><th>Sentence</th></tr></thead><tbody>",
         paste(rows, collapse = ""), "</tbody></table>")
}

# ---- network widget -------------------------------------------------------------------------

# Hybrid network node styling (used when nodes have a `role` column): input kinases are
# ellipses filled by the colour scale, border by role; bridges get a shape by SIGNOR entity type,
# protein bridges are text only (like the hidden nodes of the PCSF networkPlot HTMLs).
BRIDGE_SHAPES <- c("protein" = "text", "fusion protein" = "text", "complex" = "hexagon",
                   "proteinfamily" = "box", "chemical" = "diamond", "chemical_chebi" = "diamond",
                   "mirna" = "triangle", "ncrna" = "triangle", "snrna" = "triangle", "trna" = "triangle",
                   "rrna" = "triangle", "phenotype" = "star", "pathway" = "square")
BRIDGE_LEGEND <- tibble::tribble(
  ~shape,     ~label,
  "text",     "protein bridge",
  "hexagon",  "complex",
  "box",      "protein family",
  "diamond",  "metabolite",
  "triangle", "RNA",
  "star",     "phenotype bridge",
  "square",   "pathway bridge"
)
# Kinase roles: core / attached extra / module as built (signor_hybrid_network()), plain "kinase" in
# the pipeline output (kinases not distinguished).
ROLE_BORDERS <- c("core" = "#404040", "attached extra" = "#1f78b4", "module" = "#6a3d9a", "kinase" = "#404040")
BRIDGE_FILL <- "#f2f2f2"
PHENOTYPE_FILL <- "#d9b8e8"

# Legend entries for the kinase roles and bridge shapes present.
hybrid_node_legend <- function(shapes, roles, phenotype_min = NA) {
  kin_roles <- c("core", "attached extra", "module", "kinase")
  kin <- tibble::tibble(label = c("core kinase", "attached extra kinase", "module kinase", "kinase"),
                        shape = "ellipse", color.background = "#ffffff",
                        color.border = unname(ROLE_BORDERS[kin_roles]),
                        borderWidth = c(1, 3, 3, 1)) %>%
    dplyr::filter(kin_roles %in% roles)
  br_shapes <- shapes[startsWith(roles, "bridge")]
  br <- dplyr::filter(BRIDGE_LEGEND, shape %in% br_shapes) %>%
    dplyr::mutate(color.background = BRIDGE_FILL, color.border = "#7a7a7a", borderWidth = 1,
                  label = dplyr::if_else(shape == "text", "PROTEIN BRIDGE (text)", label))
  ph <- if ("phenotype" %in% roles) {
    tibble::tibble(label = sprintf("phenotype (\u2265 %s network kinases)", phenotype_min), shape = "star",
                   color.background = PHENOTYPE_FILL, color.border = "#7a7a7a", borderWidth = 1)
  }
  out <- as.data.frame(dplyr::bind_rows(kin, br, ph))
  out$size <- ifelse(out$shape %in% c("hexagon", "diamond", "triangle", "star", "square"), 12, 20)
  out$font.align <- "top"
  out
}

hybrid_node_style <- function(nodes, fill) {
  bridge <- startsWith(nodes$role, "bridge")
  pheno <- nodes$role == "phenotype"
  shape <- ifelse(bridge, unname(BRIDGE_SHAPES[nodes$type]), ifelse(pheno, "star", "ellipse"))
  shape[is.na(shape)] <- "dot"
  tibble::tibble(
    shape = shape,
    color.background = ifelse(pheno, PHENOTYPE_FILL, ifelse(bridge, BRIDGE_FILL, fill)),
    color.border = ifelse(bridge | pheno, "#7a7a7a", unname(ROLE_BORDERS[nodes$role])),
    borderWidth = ifelse(nodes$role %in% c("attached extra", "module"), 3, 1),
    size = ifelse(shape %in% c("hexagon", "diamond", "triangle", "dot", "star", "square"), 12, 25),
    font.color = ifelse(shape == "text", "#555555", "#000000"))
}

# Deterministic node positions for the widget (no physics, same picture on every open).
#   y: the node's compartment band; a band with more than per_row nodes gets several rows
#      (row_gap apart), interleaved so every row spans the band.
#   x: start from the left-to-right order of one Kamada-Kawai layout of the whole drawn network
#      (igraph, deterministic); then barycenter sweeps (top -> bottom and back) order each row by
#      the mean x of the node's neighbours, which cuts edge crossings and edge length. Within a row
#      nodes are spaced by label width plus `gap` (about one node width), so labels never overlap.
# Modules are laid out the same way as separate blocks to the right of the main network.
SIGNOR_LAYOUT <- list(gap = 70, row_gap = 110, band_pad = 110, aspect = 1.75, sweeps = 8)

signor_label_width <- function(name) pmax(60, 7.5 * nchar(name) + 26)

# Nodes per row so that the drawing's width / height is close to `aspect` (the canvas shape).
signor_choose_per_row <- function(nodes, lay = SIGNOR_LAYOUT) {
  slot <- mean(signor_label_width(nodes$name)) + lay$gap
  n_band <- table(nodes$compartment)
  cand <- 4:60
  ratio <- vapply(cand, function(k) {
    w <- min(k, max(n_band)) * slot
    h <- sum(lay$band_pad + ceiling(n_band / k) * lay$row_gap)
    w / h
  }, numeric(1))
  cand[which.min(abs(log(ratio / lay$aspect)))]
}

signor_band_layout <- function(nodes, edges, bands, per_row, lay = SIGNOR_LAYOUT) {
  g <- igraph::graph_from_data_frame(dplyr::distinct(dplyr::select(edges, source, target)),
                                     directed = FALSE, vertices = data.frame(name = nodes$uniprot))
  kk <- igraph::layout_with_kk(g)
  nb <- igraph::adjacent_vertices(g, nodes$uniprot)
  nb <- lapply(nb, function(v) names(v))
  nodes$label_w <- signor_label_width(nodes$name)
  nodes$block <- ifelse(is.na(nodes$module), 0L, as.integer(nodes$module))
  nodes$x0 <- kk[match(nodes$uniprot, igraph::V(g)$name), 1]
  nodes <- nodes %>%
    dplyr::group_by(block, compartment) %>%
    dplyr::arrange(x0, name, .by_group = TRUE) %>%
    dplyr::mutate(rows = ceiling(dplyr::n() / per_row), sub_row = (dplyr::row_number() - 1) %% rows + 1,
                  y = bands$y[match(compartment, bands$compartment)] + (sub_row - (rows + 1) / 2) * lay$row_gap) %>%
    dplyr::ungroup()
  # place one row in a given order: label width + gap between neighbours, centred on 0
  place <- function(idx) {
    w <- nodes$label_w[idx] + lay$gap
    x <- cumsum(w) - w / 2
    x - (sum(w)) / 2
  }
  nodes$row_key <- paste(nodes$block, nodes$compartment, nodes$sub_row)
  rows <- unique(nodes$row_key[order(nodes$block, nodes$y)])
  nodes$x <- NA_real_
  for (r in rows) { i <- which(nodes$row_key == r); i <- i[order(nodes$x0[i], nodes$name[i])]; nodes$x[i] <- place(i) }
  # scale the Kamada-Kawai order to the placed width, then barycenter sweeps
  for (sweep in seq_len(lay$sweeps)) {
    for (r in if (sweep %% 2) rows else rev(rows)) {
      i <- which(nodes$row_key == r)
      bary <- vapply(i, function(j) {
        nx <- nodes$x[match(nb[[j]], nodes$uniprot)]
        if (length(nx)) mean(nx) else nodes$x[j]
      }, numeric(1))
      i <- i[order(bary, nodes$name[i])]
      nodes$x[i] <- place(i)
    }
  }
  # blocks side by side: module k starts right of block k - 1
  left <- 0
  for (b in sort(unique(nodes$block))) {
    i <- nodes$block == b
    lo <- min(nodes$x[i] - nodes$label_w[i] / 2)
    if (b > 0) nodes$x[i] <- nodes$x[i] - lo + left + 200
    left <- max(nodes$x[i] + nodes$label_w[i] / 2)
  }
  dplyr::select(nodes, -label_w, -block, -x0, -rows, -sub_row, -row_key)
}

# Pathway selector for the page's network widget (found as the only .visNetwork element; knitr
# assigns the widget id): a plain <select> (label =
# option text = value) and JS that sets node / edge looks with nodes.update / edges.update (R31):
#   - the network kinases in the pathway are lit;
#   - a bridge is lit only if it has edges to >= 2 lit kinases (its own pathway membership alone
#     doesn't light it);
#   - an edge keeps its look only if both ends are lit; every other edge is light grey and thin,
#     including edges from a lit kinase to a non-member;
#   - all other nodes are dimmed but visible (light fill, label #b0b0b0); "Select pathway" restores.
# The original looks (incl. labels) are captured once at first draw, so a pathway always starts from
# the normal view. Clicking a node hands over to visNetwork's highlightNearest and resets the selector.
# `pathways`: list pathway label -> member node ids; kinase_ids / bridge_ids: the network's nodes.
signor_pathway_select <- function(pathways, kinase_ids, bridge_ids) {
  kin <- lapply(pathways, function(m) I(as.character(intersect(m, kinase_ids))))
  js <- sprintf("
var signorPathways = %s, signorBridges = %s;
function signorCaptureOriginals(nw) {
  if (window.signorOrig) return;
  window.signorOrig = {
    nodes: nw.body.data.nodes.get().map(function (n) { return {id: n.id, color: n.color, font: n.font, label: n.label, borderWidth: n.borderWidth}; }),
    edges: nw.body.data.edges.get().map(function (e) { return {id: e.id, color: e.color, width: e.width}; })
  };
  nw.on('click', function (p) {   // a node click: highlightNearest takes over, selector resets
    if (p.nodes.length && window.signorPathway) {
      window.signorPathway = '';
      document.getElementById('signor-pathway-select').value = '';
    }
  });
}
function signorSelectPathway(v) {
  var el = document.querySelector('.visNetwork');   // the page's only network widget
  var nw = HTMLWidgets.find('#' + el.id).network;
  signorCaptureOriginals(nw);
  var N = nw.body.data.nodes, E = nw.body.data.edges, o = window.signorOrig;
  window.signorPathway = v;
  nw.unselectAll();
  if (!v) { N.update(o.nodes); E.update(o.edges); return; }
  var lit = {}, nb = {};
  (signorPathways[v] || []).forEach(function (id) { lit[id] = true; });
  var edges = E.get();
  edges.forEach(function (e) {
    if (e.hidden) return;        // switched off by the edge filter
    // lit kinase neighbours of each bridge
    [[e.from, e.to], [e.to, e.from]].forEach(function (ab) {
      if (signorBridges.indexOf(ab[0]) >= 0 && lit[ab[1]] && signorBridges.indexOf(ab[1]) < 0) {
        (nb[ab[0]] = nb[ab[0]] || {})[ab[1]] = true;
      }
    });
  });
  Object.keys(nb).forEach(function (b) { if (Object.keys(nb[b]).length >= 2) lit[b] = true; });
  N.update(o.nodes.map(function (n) {
    return lit[n.id] ? n : {id: n.id, label: n.label, color: {background: '#f2f2f2', border: '#d0d0d0'},
                            font: {color: '#b0b0b0'}, borderWidth: 1};
  }));
  var ends = {}; edges.forEach(function (e) { ends[e.id] = e; });
  E.update(o.edges.map(function (e) {
    var x = ends[e.id];
    return (lit[x.from] && lit[x.to]) ? e : {id: e.id, color: {color: '#d9d9d9', opacity: 1}, width: 0.6};
  }));
}", jsonlite::toJSON(kin, auto_unbox = TRUE), jsonlite::toJSON(I(as.character(bridge_ids))))
  htmltools::tagList(
    htmltools::tags$select(
      id = "signor-pathway-select", style = "margin: 4px 0 6px 0; max-width: 100%;",
      onchange = "signorSelectPathway(this.value)",
      htmltools::tags$option(value = "", "Select pathway"),
      lapply(names(pathways), function(l) htmltools::tags$option(value = l, l))),
    htmltools::tags$script(htmltools::HTML(js)))
}

# Live filter of the network page: sliders for the minimum |kinase statistic| (`statistic`, one value per
# node; only kinases are filtered) and the minimum SIGNOR score, and a checkbox per experimental system
# (TAX_ID). An edge is shown while at least one of its relations passes the last two. Nodes left without
# support are hidden too: bridges and phenotypes need two shown neighbours, kinases one.
# It only hides: unlike min_abs_statistic / min_edge_score / tax_id in the pipeline it finds no other
# bridge for a kinase that loses its path, and the pathway statistics stay those of the full network.
TAX_FILTER_GROUPS <- c("9606", "-1", "10090", "10116")   # own checkbox; the rest is "other"
signor_filter_controls <- function(nodes, ve, relations, statistic) {
  tax_group <- function(id) {
    id <- dplyr::coalesce(as.character(id), "")
    ifelse(id == "", "not given", ifelse(id %in% TAX_FILTER_GROUPS, unname(TAX_LABELS[id]), "other"))
  }
  rel <- dplyr::filter(relations, in_network) %>% dplyr::mutate(group = tax_group(TAX_ID), score = dplyr::coalesce(SCORE, 0))
  by_edge <- split(rel, factor(paste(rel$IDA, rel$IDB, rel$EFFECT), levels = paste(ve$source, ve$target, ve$effect)))
  rels <- stats::setNames(lapply(by_edge, function(r) I(Map(function(s, g) list(s, g), r$score, r$group))), ve$id)
  role <- nodes$role %||% rep("kinase", nrow(nodes))
  need <- stats::setNames(as.list(ifelse(startsWith(role, "bridge") | role == "phenotype", 2, 1)), nodes$uniprot)
  kinase <- !(startsWith(role, "bridge") | role == "phenotype")
  stat <- stats::setNames(as.list(abs(dplyr::coalesce(statistic[kinase], 0))), nodes$uniprot[kinase])
  # slider up to the highest |statistic| in steps that suit its size (about 50 steps)
  stat_max <- max(unlist(stat))
  step <- 10^floor(log10(max(stat_max, 1e-6) / 20))
  digits <- max(0, -log10(step))
  slider <- function(id, max, step, zero) htmltools::tagList(
    htmltools::tags$input(id = id, type = "range", min = 0, max = format(max, scientific = FALSE),
                          step = format(step, scientific = FALSE), value = 0,
                          oninput = "signorFilter()", style = "vertical-align:middle; width:160px;"),
    htmltools::span(id = paste0(id, "-value"), zero))
  groups <- intersect(c(unname(TAX_LABELS[TAX_FILTER_GROUPS]), "other", "not given"), rel$group)
  js <- sprintf("
var signorRels = %s, signorNeed = %s, signorStat = %s;
function signorFilter() {
  var min = parseFloat(document.getElementById('signor-min-score').value), tax = {};
  var minStat = parseFloat(document.getElementById('signor-min-stat').value);
  document.getElementById('signor-min-stat-value').textContent = minStat.toFixed(%d);
  document.getElementById('signor-min-score-value').textContent = min.toFixed(2);
  document.querySelectorAll('.signor-tax').forEach(function (b) { tax[b.value] = b.checked; });
  var nw = HTMLWidgets.find('#' + document.querySelector('.visNetwork').id).network;
  var N = nw.body.data.nodes, E = nw.body.data.edges, edges = E.get(), off = {}, changed = true;
  Object.keys(signorStat).forEach(function (id) { if (signorStat[id] < minStat) off[id] = true; });
  var on = edges.filter(function (e) {
    return !off[e.from] && !off[e.to] && signorRels[e.id].some(function (r) { return r[0] >= min && tax[r[1]]; });
  });
  while (changed) {      // hiding a node can leave its neighbours without support
    var nb = {}; changed = false;
    on.forEach(function (e) {
      (nb[e.from] = nb[e.from] || {})[e.to] = true; (nb[e.to] = nb[e.to] || {})[e.from] = true;
    });
    N.getIds().forEach(function (id) {
      if (!off[id] && Object.keys(nb[id] || {}).length < signorNeed[id]) { off[id] = true; changed = true; }
    });
    on = on.filter(function (e) { return !off[e.from] && !off[e.to]; });
  }
  var shown = {}; on.forEach(function (e) { shown[e.id] = true; });
  nw.unselectAll();
  N.update(N.getIds().map(function (id) { return {id: id, hidden: !!off[id]}; }));
  E.update(edges.map(function (e) { return {id: e.id, hidden: !shown[e.id]}; }));
  document.getElementById('signor-filter-status').textContent =
    'Shown: ' + (N.length - Object.keys(off).length) + ' of ' + N.length + ' nodes, ' + on.length + ' of ' + edges.length + ' edges.';
}
function signorFilterReset() {
  document.getElementById('signor-min-score').value = 0;
  document.getElementById('signor-min-stat').value = 0;
  document.querySelectorAll('.signor-tax').forEach(function (b) { b.checked = true; });
  signorFilter();
}", jsonlite::toJSON(rels, auto_unbox = TRUE), jsonlite::toJSON(need, auto_unbox = TRUE),
    jsonlite::toJSON(stat, auto_unbox = TRUE, digits = NA), as.integer(digits))
  htmltools::tagList(
    htmltools::div(style = "margin: 8px 0; padding: 6px 10px; border: 1px solid #ccc; font-size: 90%;",
      htmltools::div(htmltools::strong("Filter kinases: "),
        htmltools::tags$label("minimum |Kinase Statistic| ",
          slider("signor-min-stat", floor(stat_max / step) * step, step, formatC(0, digits = digits, format = "f"))),
        " (up or down: the sign is ignored)"),
      htmltools::strong("Filter edges: "),
      htmltools::tags$label("minimum score ", slider("signor-min-score", 1, 0.05, "0.00")),
      htmltools::span(style = "margin-left:20px;", "observed in: "),
      lapply(groups, function(g) htmltools::tags$label(style = "margin-right:10px; white-space:nowrap;", htmltools::tags$input(
        type = "checkbox", class = "signor-tax", value = g, checked = NA, onchange = "signorFilter()"),
        sprintf("%s (%d)", g, sum(rel$group == g)))),
      htmltools::tags$button(type = "button", onclick = "signorFilterReset()", "Reset"),
      htmltools::span(id = "signor-filter-status", style = "margin-left:12px;"),
      htmltools::div(style = "color:#555;", "Also hides the nodes that lose their link to the network. Pathway statistics and the",
                     "table below stay those of the full network. In brackets: number of relations.")),
    htmltools::tags$script(htmltools::HTML(js)))
}

# Interactive network: colour-scale legend, visNetwork graph (directed, edge colour by effect,
# dashed = indirect, click an edge for its in-network evidence) and the evidence panel.
# Node fill uses colour_col on a scale symmetric around 0 up to colour_limit. With a `role`
# column (hybrid network) nodes are styled by hybrid_node_style() and members of each `module`
# are placed to the right of the main network inside a labelled frame. phenotype_min is shown in
# the phenotype legend entry. `pathways` (list: pathway name -> member node ids) adds a pathway
# selector that highlights the members; an empty list shows a "no significant pathway" note.
signor_network_widget <- function(nodes, edges, relations, colour_col, colour_label, hover_cols,
                                  colour_limit = max(abs(nodes[[colour_col]]), na.rm = TRUE),
                                  phenotype_min = NA, pathways = NULL,
                                  no_pathway_note = "No significant pathway.", pathway_note = NULL) {
  if (nrow(edges) == 0) {
    return(htmltools::p(htmltools::strong("No interactions among the input kinases in SIGNOR.")))
  }
  limit <- colour_limit
  hybrid <- !is.null(nodes$role)
  col <- function(n) if (is.null(nodes[[n]])) rep(NA, nrow(nodes)) else nodes[[n]]
  hover_lines <- lapply(names(hover_cols), function(l) {
    v <- nodes[[hover_cols[[l]]]]
    ifelse(is.na(v), NA_character_, paste0(l, ": ", signif(v, 3)))
  })
  if (hybrid) {
    hover_lines <- c(hover_lines, list(
      paste0("role: ", nodes$role, ifelse(is.na(col("round")), "", paste0(" (round ", col("round"), ")")),
             ifelse(is.na(col("module")), "", paste0(" (module ", col("module"), ")"))),
      paste0("type: ", nodes$type),
      ifelse(is.na(col("path")), NA_character_, paste0("path: ", esc(col("path"))))))
  }
  hover <- apply(do.call(cbind, hover_lines), 1, function(r) paste(r[!is.na(r)], collapse = "<br>"))
  if (is.null(nodes$compartment)) nodes$compartment <- "cytoplasm"
  not_known <- !(nodes$compartment_known %||% rep(TRUE, nrow(nodes)))   # drawn in the cytoplasm, marked *
  nodes$mark <- ifelse(not_known, " *", "")
  if (is.null(nodes$module)) nodes$module <- NA_integer_

  # Fixed layout (no physics): compartment bands top to bottom, x from signor_band_layout().
  lay <- SIGNOR_LAYOUT
  per_row <- signor_choose_per_row(nodes, lay)
  bands <- nodes %>%
    dplyr::count(compartment, name = "n") %>%
    dplyr::inner_join(COMPARTMENT_BANDS, ., by = "compartment") %>%
    dplyr::mutate(rows = ceiling(n / per_row), h = lay$band_pad + rows * lay$row_gap,
                  top = cumsum(dplyr::lag(h, default = 0)), y = top + h / 2)
  nodes <- signor_band_layout(nodes, edges, bands, per_row, lay)
  vn <- nodes %>%
    dplyr::transmute(id = uniprot, label = paste0(name, mark), x, y,
                     color.background = statistic_colours(.data[[colour_col]], limit),
                     color.border = "#404040",
                     title = sprintf("<b>%s</b> (%s)<br>%s<br>compartment: %s<br>degree: %d",
                                     esc(name), uniprot, hover, paste0(esc(compartment), ifelse(nzchar(mark), " (not known)", "")), degree),
                     shape = "ellipse", font.color = "#000000")
  if (hybrid) {
    st <- hybrid_node_style(nodes, vn$color.background)
    vn[names(st)] <- st
  }

  modules <- nodes %>%
    dplyr::filter(!is.na(module)) %>%
    dplyr::group_by(module) %>%
    dplyr::summarise(label = paste("Module", dplyr::first(module)), ids = list(uniprot))
  draw_bands <- sprintf("function(ctx) {
    var bands = %s;
    var modules = %s;
    var net = this;
    var pos = this.getPositions();
    var xs = Object.keys(pos).map(function(k) { return pos[k].x; });
    // bands span the nodes and the visible area; labels stay at the visible left edge
    var w = this.canvas.frame.canvas.clientWidth, s = this.getScale();
    var left = this.DOMtoCanvas({x: 0, y: 0}).x, right = this.DOMtoCanvas({x: w, y: 0}).x;
    var x0 = Math.min(Math.min.apply(null, xs) - 150, left), x1 = Math.max(Math.max.apply(null, xs) + 150, right);
    bands.forEach(function(b) {
      ctx.fillStyle = b.fill;
      ctx.fillRect(x0, b.top, x1 - x0, b.h);
      ctx.strokeStyle = '#c8c8c8'; ctx.lineWidth = 1 / s;
      ctx.strokeRect(x0, b.top, x1 - x0, b.h);
      ctx.fillStyle = '#555555'; ctx.font = 'bold ' + (14 / s) + 'px sans-serif'; ctx.textBaseline = 'top';
      ctx.fillText(b.label, Math.max(x0, left) + 8 / s, b.top + 6 / s);
    });
    // a dashed frame around each module
    modules.forEach(function(m) {
      var bx = m.ids.map(function(id) { return net.getBoundingBox(id); });
      var mx0 = Math.min.apply(null, bx.map(function(b) { return b.left; })) - 25,
          mx1 = Math.max.apply(null, bx.map(function(b) { return b.right; })) + 25,
          my0 = Math.min.apply(null, bx.map(function(b) { return b.top; })) - 30,
          my1 = Math.max.apply(null, bx.map(function(b) { return b.bottom; })) + 15;
      ctx.setLineDash([8 / s, 6 / s]); ctx.strokeStyle = '#6a3d9a'; ctx.lineWidth = 2 / s;
      ctx.strokeRect(mx0, my0, mx1 - mx0, my1 - my0);
      ctx.setLineDash([]); ctx.fillStyle = '#6a3d9a';
      ctx.font = 'bold ' + (13 / s) + 'px sans-serif'; ctx.textBaseline = 'top';
      ctx.fillText(m.label, mx0 + 6 / s, my0 + 4 / s);
    });
  }", jsonlite::toJSON(dplyr::select(bands, label, fill, top, h)),
  if (nrow(modules)) jsonlite::toJSON(modules) else "[]")

  # offset parallel edges (several effects between one pair) so all stay visible
  ve <- edges %>%
    dplyr::mutate(pair = paste(pmin(source, target), pmax(source, target))) %>%
    dplyr::group_by(pair) %>% dplyr::mutate(k = dplyr::row_number()) %>% dplyr::ungroup()
  ve$evidence <- vapply(seq_len(nrow(ve)), function(i) {
    rel <- dplyr::filter(relations, in_network, IDA == ve$source[i], IDB == ve$target[i],
                         EFFECT == ve$effect[i]) %>%
      dplyr::arrange(dplyr::desc(SCORE))
    evidence_html(rel, sprintf("%s &rarr; %s: %s (%d relation%s)", esc(ve$source_name[i]),
                               esc(ve$target_name[i]), esc(ve$effect[i]), nrow(rel),
                               if (nrow(rel) == 1) "" else "s"))
  }, character(1))
  look <- edge_look(ve$max_score, EFFECT_COLOURS[edge_colour_class(ve$effect)], ve$n_relations)
  ve$id <- paste0("e", seq_len(nrow(ve)))
  filter_controls <- signor_filter_controls(nodes, ve, relations, nodes[[colour_col]])   # needs the columns dropped below
  ve <- ve %>%
    dplyr::transmute(id, from = source, to = target, arrows = "to",
                     color = look$color, dashes = !any_direct,
                     width = look$width,
                     smooth.enabled = TRUE, smooth.type = "curvedCW", smooth.roundness = 0.1 + 0.15 * (k - 1),
                     title = sprintf("%s &rarr; %s<br>%s<br>%d relation(s), max score %s<br>%s",
                                     esc(source_name), esc(target_name), esc(effect), n_relations,
                                     signif(max_score, 3), esc(mechanisms)),
                     evidence)

  on_click <- "function(p) {
    var el = document.getElementById('signor-evidence');
    if (p.nodes.length === 0 && p.edges.length === 1) {
      el.innerHTML = this.body.data.edges.get(p.edges[0]).evidence;
    }
  }"

  edge_legend <- data.frame(
    label = c("up-regulates", "down-regulates", "forms complex", "unknown sign", "indirect"),
    color = c(unname(EFFECT_COLOURS), "#8c8c8c"), dashes = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    arrows = "to", font.align = "top")
  if (!any(edges$effect == "form complex")) edge_legend <- dplyr::filter(edge_legend, label != "forms complex")

  net <- visNetwork::visNetwork(vn, ve, width = "100%", height = "800px") %>%
    visNetwork::visEdges(arrows = list(to = list(scaleFactor = 0.6))) %>%
    visNetwork::visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = FALSE),
                           nodesIdSelection = list(enabled = TRUE, main = "Select kinase")) %>%
    visNetwork::visLegend(addEdges = edge_legend,
                          addNodes = if (hybrid) hybrid_node_legend(vn$shape, nodes$role, phenotype_min),
                          useGroups = FALSE, position = "right", width = if (hybrid) 0.2 else 0.15) %>%
    visNetwork::visPhysics(enabled = FALSE) %>%   # fixed layout: nothing moves unless dragged
    visNetwork::visInteraction(navigationButtons = TRUE, tooltipDelay = 100) %>%
    visNetwork::visEvents(click = on_click, beforeDrawing = draw_bands,
                          afterDrawing = "function() { if (!this.signorFitted) { this.signorFitted = true; this.fit({animation: false}); if (window.signorCaptureOriginals) signorCaptureOriginals(this); } }")

  stops <- statistic_colours(seq(-limit, limit, length.out = 11), limit)
  legend <- htmltools::div(
    style = "margin: 6px 0 2px 0; font-size: 90%;",
    htmltools::span(paste0("Node fill: ", colour_label, "  ")),
    htmltools::span(sprintf("%.2f", -limit)),
    htmltools::span(style = sprintf(
      "display:inline-block; width:220px; height:12px; vertical-align:middle; margin:0 6px; border:1px solid #888; background:linear-gradient(to right, %s);",
      paste(stops, collapse = ","))),
    htmltools::span(sprintf("%.2f", limit)),
    htmltools::span(style = "margin-left:12px;", "Edge: solid = direct, dashed = indirect. Click an edge for its evidence. Bands: compartments as drawn on the SIGNOR website."),
    if (any(not_known)) htmltools::span("* = compartment not known, drawn in the cytoplasm.")
  )

  htmltools::tagList(
    legend,
    edge_note(),
    filter_controls,
    if (!is.null(pathways) && !length(pathways))
      htmltools::p(style = "margin: 4px 0; color: #8a5a00;", htmltools::strong(no_pathway_note)),
    if (length(pathways) && !is.null(pathway_note))
      htmltools::p(style = "margin: 4px 0; font-size: 90%; color: #555;", pathway_note),
    if (length(pathways)) signor_pathway_select(pathways, vn$id[!startsWith(nodes$role %||% rep("kinase", nrow(nodes)), "bridge") &
                                                                 (nodes$role %||% rep("kinase", nrow(nodes))) != "phenotype"],
                                                vn$id[startsWith(nodes$role %||% rep("", nrow(nodes)), "bridge")]),
    net,
    htmltools::div(id = "signor-evidence", style = "margin-top: 10px;",
                   htmltools::em("Click an edge to show its SIGNOR evidence."))
  )
}

