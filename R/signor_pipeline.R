# SIGNOR causal networks as a step of the network pipeline (R/network_pipeline.R).
#
# For every input filter and comparison: the input kinases (R/signor_input.R, same filter as PCSF), the
# SIGNOR network (R/signor_hybrid.R: connect core + kinases reached through one bridge, terminal
# phenotypes), pathway enrichment (R/signor_pathways.R, by networkPlot), written as
#   <result_path>/networks_signor_<parameters>/       e.g. networks_signor_spec0.7_stat0.5
#     params.csv
#     network/signor_net_<comparison>.html, _nodes.csv, _edges.csv
#     pathways/signor_net_<comparison>_pathways.csv, _pw_params.csv
#     pathways/heatmaps/*.png                         by plot_signor_heatmaps(), R/network_pipeline.R
# and nothing else. Relations come from the SIGNOR snapshot in data/ (signor_source = "local") or from the
# SIGNOR API ("api", responses cached in signor_cache_dir()). Never calls networkGen.
# Needs networkPlot and R/signor_connect.R, R/signor_local.R, R/signor_hybrid.R, R/signor_input.R, R/signor_pathways.R.

SIGNOR_NETWORK_DIR <- "network"
SIGNOR_PATHWAY_DIR <- "pathways"
MAX_PATH_CHARS  <- 218   # Excel can't open files whose full path is longer (R32)

# R32: warn, naming the file, when an output's full path is longer than Excel can open; the file
# is still written.
signor_check_path_length <- function(path, max_chars = MAX_PATH_CHARS) {
  full <- normalizePath(path, winslash = "\\", mustWork = FALSE)
  if (nchar(full) > max_chars) {
    warning(sprintf("Output path has %d characters (> %d, Excel can't open it): %s", nchar(full), max_chars, full),
            call. = FALSE)
  }
  invisible(nchar(full))
}

# Pipeline names for the SIGNOR entity types of non-protein bridges (nodes CSV role bridge:<type>).
BRIDGE_ROLE_TYPES <- c("complex" = "complex", "proteinfamily" = "protein family", "chemical" = "metabolite",
                       "chemical_chebi" = "metabolite", "mirna" = "RNA", "ncrna" = "RNA", "snrna" = "RNA",
                       "trna" = "RNA", "rrna" = "RNA", "phenotype" = "phenotype", "pathway" = "pathway")

# Folder name of a SIGNOR parameter combination. Only settings that do something are in it: the
# percentile cutoff (and what it ranks on) when there is one, and the optional filters tax_id,
# min_edge_score and min_abs_statistic when used, and a SIGNOR source or organism other than the default,
# so such a network never overwrites the normal one.
signor_folder_name <- function(spec_cutoff, perc_cutoff = 0, rank_uka_abs = TRUE, tax_id = NULL, min_edge_score = 0,
                               min_abs_statistic = 0, signor_source = "local", organism = "human") {
  paste0("networks_signor_spec", format(spec_cutoff),
         if (perc_cutoff != 0) paste0("_perc", format(perc_cutoff), "_ukaabs", as.integer(rank_uka_abs)),
         if (!is.null(tax_id)) paste0("_tax", paste(dplyr::coalesce(as.character(tax_id), "none"), collapse = "_")),
         if (min_edge_score > 0) paste0("_score", format(min_edge_score)),
         if (min_abs_statistic > 0) paste0("_stat", format(min_abs_statistic)),
         if (organism != "human") paste0("_", organism), if (signor_source != "local") paste0("_", signor_source))
}

# The folder of a parameter combination (arguments as signor_folder_name()), created with its
# subfolders and params.csv.
signor_create_folder <- function(result_path, spec_cutoff, perc_cutoff = 0, rank_uka_abs = TRUE, tax_id = NULL,
                                 min_edge_score = 0, min_abs_statistic = 0, signor_source = "local", organism = "human") {
  dir <- file.path(result_path, signor_folder_name(spec_cutoff, perc_cutoff, rank_uka_abs, tax_id, min_edge_score, min_abs_statistic,
                                                   signor_source, organism))
  for (d in file.path(dir, c(SIGNOR_NETWORK_DIR, SIGNOR_PATHWAY_DIR))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(tibble::tribble(~parameter, ~value,
    "spec_cutoff", format(spec_cutoff), "perc_cutoff", format(perc_cutoff), "rank_uka_abs", as.character(rank_uka_abs),
    "tax_id", if (is.null(tax_id)) "no filter" else paste(dplyr::coalesce(as.character(tax_id), "none"), collapse = ";"),
    "min_edge_score", format(min_edge_score), "min_abs_statistic", format(min_abs_statistic),
    "signor_source", signor_source, "organism", organism), file.path(dir, "params.csv"))
  dir
}

# File name of a comparison without extension; the parameters are in the folder name.
signor_file_stem <- function(comparison) paste0("signor_net_", gsub("[/\\\\:*?\"<>|]", "_", comparison))

# Nodes CSV (R25): one row per node; role kinase / phenotype / bridge / bridge:<type>. The selector
# pathways each node belongs to are added by signor_add_pathways(), after the enrichment.
signor_nodes_table <- function(net) {
  net$nodes %>%
    dplyr::transmute(
      id = uniprot, name, signor_type = type,
      role = dplyr::case_when(role %in% c("core", "attached extra", "module") ~ "kinase",
                              role == "phenotype" ~ "phenotype",
                              type %in% BRIDGE_TYPES_PROTEIN ~ "bridge",
                              TRUE ~ paste0("bridge:", dplyr::coalesce(unname(BRIDGE_ROLE_TYPES[type]), type))),
      compartment = ifelse(compartment_known, compartment, paste(compartment, "(not known)")),
      kinase_statistic, specificity, degree)
}

# Adds selector_pathways (R31): the pathways of the page's selector each node belongs to.
signor_add_pathways <- function(nodes_tab, pathway_table, enrichment) {
  sel <- dplyr::filter(enrichment, in_selector)
  member_of <- function(id) {
    ids <- pathway_table$pathway_id[pathway_table$uniprot == id & pathway_table$pathway_id %in% sel$pw_id]
    paste(sort(unique(sel$pw_name[sel$pw_id %in% ids])), collapse = ";")
  }
  dplyr::mutate(nodes_tab, selector_pathways = vapply(id, member_of, character(1), USE.NAMES = FALSE), .after = compartment)
}

# Edges CSV (R26): one row per drawn relation (edge rule R13) with the evidence shown on click.
signor_edges_table <- function(net) {
  net$relations %>%
    dplyr::filter(in_network) %>%
    dplyr::transmute(source_id = IDA, source = ENTITYA, target_id = IDB, target = ENTITYB,
                     effect = EFFECT, mechanism = MECHANISM, residue = RESIDUE, sequence = SEQUENCE,
                     direct = DIRECT == "t", edge_tier = evidence_tier, edge_tier_label = TIER_LABELS[evidence_tier],
                     score = SCORE, tax_id = TAX_ID, pmid = PMID, sentence = SENTENCE, signor_id = SIGNOR_ID)
}

# HTML page: summary, network (pathway selector, legend, click-for-evidence) and the drawn
# relations, written as one self-contained file (no lib folder left next to it).
signor_write_html <- function(file, title, net, nodes_tab, enrichment, pathway_table, min_n_hits, tax_id = NULL,
                              min_edge_score = 0, min_abs_statistic = 0) {
  sel <- dplyr::filter(enrichment, in_selector)   # already sorted by p
  pathways <- stats::setNames(lapply(sel$pw_id, function(pid) {
    intersect(nodes_tab$id, pathway_table$uniprot[pathway_table$pathway_id == pid]) }), pathway_selector_label(sel))
  nodes <- dplyr::mutate(net$nodes, role = nodes_tab$role[match(uniprot, nodes_tab$id)], round = NA, path = NA)
  kin <- sum(nodes_tab$role == "kinase")
  summary <- sprintf(
    "%d input kinases, %d in the network (%d through a bridge); %d bridges, %d phenotypes; %d drawn relations. %d input kinases have no SIGNOR link to the network.",
    nrow(net$input_status), kin, sum(net$input_status$status %in% c("attached extra", "module")),
    sum(startsWith(nodes_tab$role, "bridge")), sum(nodes_tab$role == "phenotype"), sum(net$relations$in_network),
    sum(!net$input_status$status %in% c("core", "attached extra", "module")))
  if (!is.null(tax_id)) {
    summary <- paste0(summary, " Only relations observed in: ", paste(tax_label(tax_id), collapse = ", "), ".")
  }
  if (min_edge_score > 0) {
    summary <- paste0(summary, " Only relations with a SIGNOR score of at least ", format(min_edge_score), ".")
  }
  if (min_abs_statistic > 0) {
    summary <- paste0(summary, " Only kinases with |Kinase Statistic| of at least ", format(min_abs_statistic), ".")
  }
  widget <- signor_network_widget(
    nodes, net$edges, net$relations, "kinase_statistic", "UKA Kinase Statistic",
    c("Kinase Statistic" = "kinase_statistic", "Specificity" = "specificity"),
    colour_limit = max(abs(net$input_status$kinase_statistic), na.rm = TRUE),
    phenotype_min = net$phenotypes$min_used, pathways = pathways,
    pathway_note = htmltools::tagList(htmltools::strong("Pathways: "), pathway_selector_note(enrichment, min_n_hits)),
    no_pathway_note = sprintf("No tested pathway has p < 0.05 and \u2265 %d network kinases; pathways with p < 0.1 are in the pathways CSV.", min_n_hits))
  edges_dt <- DT::datatable(
    signor_edges_table(net) %>%
      dplyr::transmute(source, target, effect, mechanism, residue, direct, tier = edge_tier_label,
                       observed_in = tax_label(tax_id), score,
                       PMID = pmid_html(pmid), SIGNOR_ID = link_html(relation_url(signor_id), signor_id),
                       sentence = paste0("<div class='sentence'>", esc(sentence), "</div>")),
    escape = FALSE, rownames = FALSE, filter = "top", options = list(pageLength = 10, scrollX = TRUE))
  css <- "body { font-family: sans-serif; margin: 16px; } table.evidence { border-collapse: collapse; font-size: 85%; width: 100%; }
    table.evidence th, table.evidence td { border: 1px solid #ccc; padding: 3px 6px; vertical-align: top; }
    table.evidence th { background: #f2f2f2; } div.sentence { min-width: 420px; }"
  page <- htmltools::tagList(
    htmltools::tags$style(css),
    htmltools::h2(title), htmltools::p(summary), widget,
    htmltools::h3("Drawn relations"), edges_dt,
    htmltools::p(style = "font-size: 85%; color: #555;",
                 paste0("Data: ", net$source, " (signor.uniroma2.it, Lo Surdo et al., Nucleic Acids Res 2023), CC BY 4.0.")))
  # rendered through a throwaway Rmd in a temp folder: rmarkdown inlines every dependency into
  # one file (pandoc_self_contained_html on a hand-made page breaks the widget JSON)
  tmp <- tempfile("signor_html_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  saveRDS(page, file.path(tmp, "page.rds"))
  writeLines(c("---", paste0("pagetitle: ", deparse(title)), "output:", "  html_document:",
               "    self_contained: true", "    theme: null", "---", "",
               "```{r, echo = FALSE}", "readRDS(\"page.rds\")", "```"), file.path(tmp, "page.Rmd"))
  out <- rmarkdown::render(file.path(tmp, "page.Rmd"), output_dir = tmp, intermediates_dir = tmp,
                           knit_root_dir = tmp, envir = new.env(), quiet = TRUE)
  file.copy(out, file, overwrite = TRUE)
  invisible(file)
}

# All comparisons for one parameter combination. Failures and skips are reported per comparison
# (R27) and never stop the loop. Returns one status row per comparison.
run_signor_networks <- function(uka, result_path, spec_cutoff, perc_cutoff = 0, rank_uka_abs = TRUE,
                                comparisons = NULL, comparison_col = "Sgroup_contrast",
                                min_n_hits = 3, min_pw_kin = 3, include_disease = "specific", pathway_table = NULL, signor_ids = NULL,
                                cache_dir = signor_cache_dir(), min_kinases_per_phenotype = 2,
                                max_phenotypes = 10, tax_id = NULL, min_edge_score = 0, min_abs_statistic = 0,
                                signor_source = "local", organism = "human") {
  if (is.null(comparisons)) comparisons <- sort(unique(stats::na.omit(signor_uka_scores(uka, comparison_col)$comparison)))
  dir <- signor_create_folder(result_path, spec_cutoff, perc_cutoff, rank_uka_abs, tax_id, min_edge_score, min_abs_statistic, signor_source, organism)
  status <- function(cmp, st, msg = "", ...) tibble::tibble(param_folder = basename(dir), comparison = cmp,
                                                          spec_cutoff = spec_cutoff, status = st, message = msg, ...)
  dplyr::bind_rows(lapply(comparisons, function(cmp) {
    tryCatch({
      input <- signor_input_kinases(uka, cmp, spec_cutoff, perc_cutoff, rank_uka_abs, comparison_col) %>%
        dplyr::filter(abs(kinase_statistic) >= min_abs_statistic)   # SIGNOR step only; not part of the PCSF input filter
      if (nrow(input) < 2) return(status(cmp, "skipped", sprintf("%d input kinase(s) with a UniProt ID", nrow(input)),
                                         n_input = nrow(input)))
      if (is.null(pathway_table)) pathway_table <- networkPlot::reactome_v2_pathway_table()
      if (is.null(signor_ids)) signor_ids <- signor_known_proteins(signor_source, organism, cache_dir)
      net <- signor_hybrid_network(input, cache_dir, compartments = TRUE, terminal_phenotypes = TRUE,
                                   min_kinases_per_phenotype = min_kinases_per_phenotype, max_phenotypes = max_phenotypes,
                                   tax_id = tax_id, min_edge_score = min_edge_score, signor_source = signor_source, organism = organism)
      nodes_tab <- signor_nodes_table(net)
      enr <- signor_enrichment(nodes_tab, signor_ids, pathway_table, min_n_hits = min_n_hits, min_pw_kin = min_pw_kin,
                               include_disease = include_disease)
      nodes_tab <- signor_add_pathways(nodes_tab, pathway_table, enr$enrichment)
      out_file <- function(sub, suffix) file.path(dir, sub, paste0(signor_file_stem(cmp), suffix))
      out <- c(html = out_file(SIGNOR_NETWORK_DIR, ".html"), nodes = out_file(SIGNOR_NETWORK_DIR, "_nodes.csv"),
               edges = out_file(SIGNOR_NETWORK_DIR, "_edges.csv"), pathways = out_file(SIGNOR_PATHWAY_DIR, "_pathways.csv"),
               parameters = out_file(SIGNOR_PATHWAY_DIR, "_pw_params.csv"))
      for (f in out) signor_check_path_length(f)
      readr::write_csv(nodes_tab, out[["nodes"]], na = "")
      readr::write_csv(signor_edges_table(net), out[["edges"]], na = "")
      readr::write_csv(enr$pathways, out[["pathways"]], na = "")
      readr::write_csv(enr$params %>%
                         tibble::add_row(parameter = "tax_id",
                                         value = if (is.null(tax_id)) "no filter" else paste(tax_label(tax_id), collapse = "; "),
                                         meaning = "only SIGNOR relations observed in these experimental systems were used for the network") %>%
                         tibble::add_row(parameter = "min_edge_score", value = format(min_edge_score),
                                         meaning = "minimum SIGNOR score of every relation used for the network; 0 = no threshold") %>%
                         tibble::add_row(parameter = "min_abs_statistic", value = format(min_abs_statistic),
                                         meaning = "minimum absolute kinase statistic of an input kinase; 0 = no threshold") %>%
                         tibble::add_row(parameter = "signor_source", value = net$source, meaning = "where the SIGNOR relations come from"),
                       out[["parameters"]], na = "")
      signor_write_html(out[["html"]],
                        sprintf("SIGNOR network: %s (specificity \u2265 %s)", cmp, format(spec_cutoff)),
                        net, nodes_tab, enr$enrichment, pathway_table, min_n_hits, tax_id, min_edge_score, min_abs_statistic)
      status(cmp, "ok", "", n_input = nrow(input), n_kinases = sum(nodes_tab$role == "kinase"), n_nodes = nrow(nodes_tab),
             n_relations = sum(net$relations$in_network), n_phenotypes = sum(nodes_tab$role == "phenotype"),
             n_selector = sum(enr$enrichment$in_selector))
    }, error = function(e) {
      message("SIGNOR network failed for ", cmp, " (", basename(dir), "): ", conditionMessage(e))
      status(cmp, "failed", conditionMessage(e))
    })
  }))
}

# The SIGNOR networks for every combination of the (vector) input filters; `...` (e.g. tax_id,
# min_edge_score, min_abs_statistic) goes to run_signor_networks(). The pathway table (default Reactome v2)
# and the proteins SIGNOR knows (signor_ids, for the background) are loaded once; if SIGNOR can't be
# reached for them, one failed row is returned. signor_source = "local" needs no SIGNOR call for either.
run_signor_pipeline <- function(uka, result_path, spec_cutoff, perc_cutoff = 0, rank_uka_abs = TRUE,
                                pathway_table = NULL, signor_ids = NULL, cache_dir = signor_cache_dir(),
                                signor_source = "local", organism = "human", ...) {
  signor_source <- match.arg(signor_source, SIGNOR_SOURCES)
  organism <- match.arg(organism, names(SIGNOR_ORGANISMS))
  if (signor_source == "local") signor_snapshot(organism)   # stops with the builder command when it is missing
  if (is.null(pathway_table)) pathway_table <- networkPlot::reactome_v2_pathway_table()
  if (is.null(signor_ids)) {
    signor_ids <- tryCatch(signor_known_proteins(signor_source, organism, cache_dir), error = function(e) {
      message("SIGNOR protein list unavailable: ", conditionMessage(e)); NULL })
  }
  if (is.null(signor_ids)) {
    return(tibble::tibble(param_folder = NA_character_, comparison = NA_character_, status = "failed",
                          message = "SIGNOR protein list (for the pathway background) unavailable"))
  }
  grid <- tidyr::expand_grid(spec_cutoff = spec_cutoff, perc_cutoff = perc_cutoff, rank_uka_abs = rank_uka_abs)
  grid <- grid[!(grid$perc_cutoff == 0 & duplicated(grid[c("spec_cutoff", "perc_cutoff")])), ]   # nothing to rank for
  purrr::pmap_dfr(grid, function(spec_cutoff, perc_cutoff, rank_uka_abs) {
    run_signor_networks(uka, result_path, spec_cutoff, perc_cutoff, rank_uka_abs, pathway_table = pathway_table,
                        signor_ids = signor_ids, cache_dir = cache_dir, signor_source = signor_source, organism = organism, ...)
  })
}
