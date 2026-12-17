# The main pipeline, called by plot_networks.Rmd: UKA results -> networks -> pathways -> heatmaps, for
# SIGNOR networks, PCSF networks, or both.
#
#   run_network_pipeline()
#     1. the results folder of each parameter combination; every method has its own, named after its own
#        parameters: networks_signor_<...>/ (SIGNOR), spec<...>_b<b>_w<w>/ (PCSF, named by networkGen),
#        uka_pathways_<...>/ (no network)
#     2. networks and 3. pathways
#          SIGNOR: run_signor_pipeline()   R/signor_pipeline.R
#          PCSF:   networkGen::run_network_grid(), enrich_and_plot_runs()   R/network_runs.R
#          none:   run_uka_pathways()      pathways on the UKA input kinases, without a network
#        The network page shows the pathways, so it is written after the enrichment.
#     4. heatmaps from the selected pathways (hits) and the nodes (kinase statistic = colour):
#          plot_signor_heatmaps(), plot_heatmaps_runs(), run_uka_pathways()
#
# The methods don't need each other; SIGNOR needs neither networkGen nor STRING (ADR 0004, 0011).
# Every step reads its input from the results folder, so it can be called again on its own.
# Needs R/network_runs.R and the R/signor_*.R files.

NETWORK_METHODS <- c("signor", "pcsf")

# The folder networkGen writes a PCSF network into (the naming rule of networkGen::build_param_folder(),
# checked in tests/test_network_pipeline.R): run_network_grid() doesn't return it.
pcsf_folder_name <- function(spec_cutoff, perc_cutoff, rank_uka_abs, b, w, ppi_network) {
  paste(c(if (spec_cutoff != 0) paste0("spec", spec_cutoff), if (perc_cutoff != 0) paste0("perc", perc_cutoff),
          ppi_network, paste0("ukaabs", as.integer(rank_uka_abs)), paste0("b", b), paste0("w", w)), collapse = "_")
}

# Heatmaps of the SIGNOR networks in one folder (networks_signor_<...>), from pathways/*_pathways.csv and
# network/*_nodes.csv, into pathways/heatmaps/. Draws the pathways of the page's selector (in_selector).
plot_signor_heatmaps <- function(dir, min_kinases = 3, layout = "wrapped", pair_groups = NULL) {
  files <- list.files(file.path(dir, SIGNOR_PATHWAY_DIR), "^signor_net_.*_pathways[.]csv$", full.names = TRUE)
  if (!length(files)) stop("No SIGNOR pathways CSV in ", file.path(dir, SIGNOR_PATHWAY_DIR))
  stems <- sub("_pathways[.]csv$", "", basename(files))
  comparisons <- purrr::map2(files, stems, function(f, stem) {
    pathways <- readr::read_csv(f, show_col_types = FALSE,
                                col_types = readr::cols(p_value = "d", n_hits = "i", in_selector = "l", .default = "c"))
    nodes <- readr::read_csv(file.path(dir, SIGNOR_NETWORK_DIR, paste0(stem, "_nodes.csv")), show_col_types = FALSE)
    list(pathways = pathways,
         nodes = dplyr::filter(nodes, role == "kinase"))
  })
  names(comparisons) <- sub("^signor_net_", "", stems)
  if (length(pair_groups)) names(pair_groups) <- sub("^signor_net_", "", signor_file_stem(names(pair_groups)))
  networkPlot::plot_pathway_heatmaps(comparisons, file.path(dir, SIGNOR_PATHWAY_DIR, "heatmaps"),
                                     layout = layout, min_kinases = min_kinases, pair_groups = pair_groups)
}

# Pathways (+ heatmaps) on the UKA input kinases directly, without a network: one folder
# uka_pathways_<filter>/ per input filter. Needs networkGen (the UKA input filter of enrich_uka()).
run_uka_pathways <- function(uka, result_path, params, pair_groups = NULL, heatmaps = TRUE) {
  filters <- tidyr::expand_grid(spec_cutoff = params$spec_cutoff, perc_cutoff = params$perc_cutoff,
                                rank_uka_abs = params$rank_uka_abs)
  purrr::pmap(filters, function(spec_cutoff, perc_cutoff, rank_uka_abs) {
    dir <- file.path(result_path, sprintf("uka_pathways_spec%s_perc%s_ukaabs%d", spec_cutoff, perc_cutoff, rank_uka_abs))
    res <- networkPlot::enrich_uka(uka, out_dir = dir, comparison_col = params$comparison_col, spec_cutoff = spec_cutoff,
                                   perc_cutoff = perc_cutoff, rank_uka_abs = rank_uka_abs, min_n_hits = params$min_n_hits,
                                   include_disease = params$include_disease %||% "specific")
    if (heatmaps) networkPlot::plot_uka_pathway_heatmaps(res, file.path(dir, "heatmaps"), min_kinases = params$min_n_kin,
                                                         layout = params$heatmap_layout, pair_groups = pair_groups)
    res
  })
}

# PCSF networks (networkGen) with their pathways and pages. Returns one status row per network.
run_pcsf_pipeline <- function(uka, result_path, params) {
  if (length(params$ppi_network) != 1) stop("PCSF: give one ppi_network per run (it is also the pathway background)")
  res <- networkGen::run_network_grid(
    uka, clean_fn = function(x) networkGen::prep_uka(x, comparison_col = params$comparison_col),
    comparison_col = params$comparison_col, spec_cutoff = params$spec_cutoff, perc_cutoff = params$perc_cutoff,
    rank_uka_abs = params$rank_uka_abs, b = params$b, w = params$w, ppi_network = params$ppi_network,
    respath = result_path, art_nodes = params$art_nodes, art_lfc = params$art_lfc)
  status <- purrr::map_dfr(res, function(x) {
    m <- x$meta
    ok <- !is.null(x$result)
    tibble::tibble(param_folder = pcsf_folder_name(m$spec_cutoff, m$perc_cutoff, m$rank_uka_abs, m$b, m$w, m$ppi_network_name),
                   comparison = m$condition, spec_cutoff = m$spec_cutoff, status = if (ok) "ok" else "failed",
                   message = if (ok) "" else "no network, see the messages above",
                   n_nodes = if (ok) nrow(x$result$nodes) else NA_integer_)
  })
  runs <- list_network_runs(result_path)
  runs <- dplyr::semi_join(dplyr::mutate(runs, param_folder = basename(folder)), status, by = "param_folder")
  ppi <- params$ppi_network[[1]]
  if (nrow(runs)) enrich_and_plot_runs(dplyr::select(runs, -param_folder), interactome_ids = unique(c(ppi$head, ppi$tail)),
                                       min_n_hits = params$min_n_hits, include_disease = params$include_disease %||% "specific",
                                       theme = networkPlot::networkplot_theme(highlight_degree = params$highlight_degree))
  status
}

# The whole pipeline. `params`: see plot_networks.Rmd; `networks`: "signor", "pcsf" or both;
# `uka_pathways`: also test pathways without a network. A method that fails is reported and doesn't
# stop the others. Returns one status row per network.
run_network_pipeline <- function(uka, result_path, params, networks = "signor", heatmaps = TRUE, uka_pathways = FALSE) {
  networks <- match.arg(networks, NETWORK_METHODS, several.ok = TRUE)
  if (!nrow(uka)) stop("The UKA data has no rows: check the input files and the comparison filter")
  pair_groups <- uka_pair_groups(uka, params$comparison_col)
  attempt <- function(what, expr) tryCatch(expr, error = function(e) {
    message(what, " failed: ", conditionMessage(e))
    tibble::tibble(status = "failed", message = conditionMessage(e))
  })
  heat <- function(what, expr) if (heatmaps) tryCatch(expr, error = function(e) {
    message("No heatmaps for ", what, ": ", conditionMessage(e)) })

  made_folders <- function(st) unique(st$param_folder[st$status == "ok"])   # NULL when the method failed
  status <- list()
  if ("signor" %in% networks) {
    status$signor <- attempt("SIGNOR networks", run_signor_pipeline(
      uka, result_path, params$spec_cutoff, params$perc_cutoff, params$rank_uka_abs,
      comparison_col = params$comparison_col, min_n_hits = params$min_n_hits,
      include_disease = params$include_disease %||% "specific", tax_id = params$tax_id,
      min_edge_score = params$min_edge_score %||% 0, min_abs_statistic = params$min_abs_statistic %||% 0,
      signor_source = params$signor_source %||% "local", organism = params$organism %||% "human"))
    for (d in made_folders(status$signor)) heat(paste("SIGNOR,", d), plot_signor_heatmaps(
      file.path(result_path, d), min_kinases = params$min_n_kin, layout = params$heatmap_layout, pair_groups = pair_groups))
  }
  if ("pcsf" %in% networks) {
    status$pcsf <- attempt("PCSF networks", run_pcsf_pipeline(uka, result_path, params))
    runs <- list_network_runs(result_path)
    runs <- runs[basename(runs$folder) %in% made_folders(status$pcsf), ]
    if (nrow(runs)) heat("PCSF", plot_heatmaps_runs(runs, min_kinases = params$min_n_kin, layout = params$heatmap_layout,
                                                    pair_groups = pair_groups))
  }
  if (uka_pathways) attempt("Pathways without a network", run_uka_pathways(uka, result_path, params, pair_groups, heatmaps))
  dplyr::bind_rows(status, .id = "network")
}
