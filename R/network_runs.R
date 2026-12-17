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

# Pathway-enrich every network (networkPlot::enrich_network(): one-sided Fisher + BH on Reactome v2,
# input kinases only, background = UKAdb kinases in the interactome and in >= 1 tested pathway),
# then write one interactive HTML per network into <folder>/Network_html/.
# Pathway CSVs go to <folder>/Network_pathways/. `interactome_ids`: the proteins of the PPI network
# the networks were built on (NULL = no interactome restriction). `...` goes to enrich_network().
enrich_and_plot_runs <- function(runs, interactome_ids = NULL, theme = networkPlot::networkplot_theme(), ...) {
  read <- function(f) readr::read_csv(f, show_col_types = FALSE)
  pathway_table <- networkPlot::reactome_v2_pathway_table()
  for (i in seq_len(nrow(runs))) {
    run <- runs[i, ]
    message("Enriching + plotting: ", run$label, "  [", basename(run$folder), "]")
    nodes <- networkPlot::enrich_network(read(run$nodes_file), out_dir = run$folder, label = run$label,
                                         pathway_table = pathway_table, interactome_ids = interactome_ids, ...)$nodes
    title <- paste0(run$condition, " - Network with specificity cutoff = ", run$spec_cutoff,
                    ", Number of nodes = ", nrow(nodes))
    clusters <- if (file.exists(run$wc_file)) read(run$wc_file) else NULL
    widget <- networkPlot::plot_network(nodes, read(run$edges_file), title,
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

# Kinase x pathway heatmaps (layout "wrapped" or "classic"), one set per parameter folder, written to
# <folder>/heatmaps/ -- not networkPlot's default
# kinase_pathway_heatmaps/spec_<cutoff>/, which pushes the pairwise-overlap
# PNG paths past Windows' 260-character limit. Each parameter folder holds a
# single spec_cutoff, so no spec subfolder is needed.
# `pair_groups`: comparison -> group (uka_pair_groups()); pair figures only within one group.
plot_heatmaps_runs <- function(runs, min_kinases = 3, layout = "wrapped", pair_groups = NULL) {
  runs %>%
    dplyr::distinct(folder, spec_cutoff) %>%
    purrr::pwalk(function(folder, spec_cutoff) {
      tryCatch(
        networkPlot::plot_pathway_heatmaps_dir(folder, spec_cutoff, min_kinases = min_kinases, layout = layout,
                                               pair_groups = pair_groups,
                                               out_dir = file.path(folder, "heatmaps")),
        error = function(e) message("No heatmaps for ", folder, " spec ", spec_cutoff, ": ",
                                    conditionMessage(e))
      )
    })
}

# Comparison -> group for the pairwise heatmaps: UKA names a comparison `<group>_<contrast>`
# (`Sgroup_contrast`), the group being the Supergroup (or the file's other grouping column, e.g.
# `Test Condition`). Comparisons without that prefix get NA (no pair figures).
uka_pair_groups <- function(uka, comparison_col = "Sgroup_contrast") {
  if (!"contrast" %in% names(uka)) return(NULL)
  d <- dplyr::distinct(uka, cmp = .data[[comparison_col]], .data$contrast)
  suffix <- paste0("_", d$contrast)
  grp <- ifelse(endsWith(d$cmp, suffix), substr(d$cmp, 1, nchar(d$cmp) - nchar(suffix)), NA_character_)
  stats::setNames(grp, d$cmp)
}
