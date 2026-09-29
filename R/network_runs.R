# Thin orchestration over networkGen + networkPlot for plot_networks.Rmd.
#
# Networks are built by networkGen::run_network_grid(), which writes
# nodes_/edges_/wc_df_ CSVs into one parameter-encoded folder per parameter
# combination. Everything below works from those files on disk, so the
# enrichment / HTML / heatmap steps can be re-run without rebuilding networks.

# Find every built network under `result_path`.
# Returns one row per network: folder, label (<condition>_spec<cutoff>),
# condition, spec_cutoff and the CSV paths.
list_network_runs <- function(result_path) {
  nodes_files <- list.files(result_path, pattern = "^nodes_.*\\.csv$",
                            recursive = TRUE, full.names = TRUE)
  # skip enrichment output and files left over from the legacy pipeline
  nodes_files <- nodes_files[!grepl("Network_pathways", dirname(nodes_files)) &
                             !grepl("^nodes_clusters_", basename(nodes_files)) &
                             !grepl("_with_pathways\\.csv$", basename(nodes_files))]

  tibble::tibble(nodes_file = nodes_files) %>%
    dplyr::mutate(
      folder      = dirname(nodes_file),
      label       = sub("^nodes_", "", tools::file_path_sans_ext(basename(nodes_file))),
      spec_cutoff = as.numeric(stringr::str_match(label, "_spec([0-9.]+)$")[, 2]),
      condition   = sub("_spec[0-9.]+$", "", label),
      edges_file  = file.path(folder, paste0("edges_", label, ".csv")),
      wc_file     = file.path(folder, paste0("wc_df_", label, ".csv"))
    ) %>%
    dplyr::filter(file.exists(edges_file)) %>%
    dplyr::select(folder, label, condition, spec_cutoff, nodes_file, edges_file, wc_file)
}

# Enrich every network (Enrichr -> Reactome), reconcile pathway picks across
# comparisons, then write one interactive HTML per network into
# <folder>/Network_html/. Pathway CSVs go to <folder>/Network_pathways/.
# refresh = FALSE reuses existing pathway CSVs instead of re-querying Enrichr,
# so re-running only queries the networks whose enrichment is still missing.
# Each Enrichr query times out after `timeout` seconds and is tried `tries` times.
enrich_and_plot_runs <- function(runs, min_hits = 2, theme = networkPlot::networkplot_theme(),
                                 refresh = FALSE, timeout = 120, tries = 3) {
  refs <- networkPlot::reactome_postprocess(networkPlot::reactome_refs())
  read <- function(f) readr::read_csv(f, show_col_types = FALSE)
  pathways_file <- function(run) {
    file.path(run$folder, "Network_pathways", paste0("pathways_", run$label, ".csv"))
  }

  # enrichR queries via httr, which otherwise waits forever on a stalled request
  old_config <- httr::set_config(httr::timeout(timeout))
  on.exit(httr::set_config(old_config, override = TRUE), add = TRUE)

  # 1. enrich each network
  for (i in seq_len(nrow(runs))) {
    run <- runs[i, ]
    message("Enriching: ", run$label, "  [", basename(run$folder), "]")
    for (attempt in seq_len(tries)) {
      ok <- tryCatch({
        networkPlot::enrich_network(read(run$nodes_file), min_hits = min_hits, postprocess = refs,
                                    out_dir = run$folder, label = run$label, refresh = refresh)
        TRUE
      }, error = function(e) {
        message("  Attempt ", attempt, "/", tries, " failed: ", conditionMessage(e))
        FALSE
      })
      if (ok) break
    }
  }

  # 2. re-pick pathways so the same biology gets the same label across comparisons
  runs %>%
    dplyr::distinct(folder, spec_cutoff) %>%
    purrr::pwalk(function(folder, spec_cutoff) networkPlot::reconcile_pathways_dir(folder, spec_cutoff))

  # 3. plot each network with its (reconciled) pathways
  for (i in seq_len(nrow(runs))) {
    run <- runs[i, ]
    nodes <- read(run$nodes_file)
    if (file.exists(pathways_file(run))) {
      # reads the reconciled pathway CSV back; no Enrichr query
      nodes <- networkPlot::enrich_network(nodes, min_hits = min_hits, postprocess = refs,
                                           out_dir = run$folder, label = run$label)$nodes
    } else {
      message("  No pathways for ", run$label, " -- HTML without pathway selection. ",
              "Re-run this step to retry the enrichment.")
    }
    title <- paste0(run$condition, " - Network with specificity cutoff = ", run$spec_cutoff,
                    ", Number of nodes = ", nrow(nodes))
    clusters <- if (file.exists(run$wc_file)) read(run$wc_file) else NULL
    widget <- networkPlot::plot_network(nodes,read(run$edges_file), title,
                                        clusters = clusters, theme = theme)
    path <- networkPlot::save_network_html(
      widget, run$folder, paste0(gsub("[^A-Za-z0-9._-]", "_", run$label), ".html")
    )
    # the HTML is self-contained; saveWidget leaves its temp lib folder behind on Windows
    unlink(sub("\\.html$", "_files", path), recursive = TRUE)
    message("Saved: ", path)
  }
  invisible(runs)
}

# Kinase x pathway heatmaps, one set per parameter folder, written to
# <folder>/heatmaps/ -- not networkPlot's default
# kinase_pathway_heatmaps/spec_<cutoff>/, which pushes the pairwise-overlap
# PNG paths past Windows' 260-character limit. Each parameter folder holds a
# single spec_cutoff, so no spec subfolder is needed.
plot_heatmaps_runs <- function(runs, min_kinases = 3) {
  runs %>%
    dplyr::distinct(folder, spec_cutoff) %>%
    purrr::pwalk(function(folder, spec_cutoff) {
      tryCatch(
        networkPlot::plot_pathway_heatmaps_dir(folder, spec_cutoff, min_kinases = min_kinases,
                                               out_dir = file.path(folder, "heatmaps")),
        error = function(e) message("No heatmaps for ", folder, " spec ", spec_cutoff, ": ",
                                    conditionMessage(e))
      )
    })
}
