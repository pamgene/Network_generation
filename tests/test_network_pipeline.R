# Tests of R/network_pipeline.R: result folders and SIGNOR heatmaps (no API, no PCSF run).
# Run from the repo root with R 4.3.0: Rscript tests/test_network_pipeline.R
suppressPackageStartupMessages(library(tidyverse))
for (f in c("network_runs", "signor_connect", "signor_local", "signor_hybrid", "signor_input", "signor_pathways", "signor_pipeline", "network_pipeline"))
  source(file.path("R", paste0(f, ".R")))
failed <- 0
check <- function(what, ok) {
  ok <- isTRUE(ok); cat(if (ok) "PASS" else "FAIL", what, "\n"); if (!ok) failed <<- failed + 1
}

# ---- PCSF folder names = networkGen's ----
grid <- expand_grid(spec = c(0.7, 1), perc = c(0, 0.5), abs = c(TRUE, FALSE), b = c(1, 2), w = 2)
same <- pmap_lgl(grid, function(spec, perc, abs, b, w) {
  p <- networkGen::capture_params(spec_cutoff = spec, perc_cutoff = perc, b = b, w = w, rank_uka_abs = abs, uka = 1,
                                  ppi_network = data.frame(), .labels = list(ppi_network = "string_12.5", uka = "uka"))
  networkGen::build_param_folder(p) == pcsf_folder_name(spec, perc, abs, b, w, "string_12.5")
})
check("PCSF folder names are the ones networkGen makes", all(same))

# ---- SIGNOR folders ----
check("SIGNOR folder name: only settings that do something", identical(
  c(signor_folder_name(0.7), signor_folder_name(1, rank_uka_abs = FALSE), signor_folder_name(0.7, 0.1, FALSE),
    signor_folder_name(0.7, 0, TRUE, c(9606, -1, NA), 0.3, 0.5)),
  c("networks_signor_spec0.7", "networks_signor_spec1", "networks_signor_spec0.7_perc0.1_ukaabs0",
    "networks_signor_spec0.7_tax9606_-1_none_score0.3_stat0.5")))
out <- tempfile("np_"); dir.create(out)
params <- list(spec_cutoff = 0.7, perc_cutoff = 0, rank_uka_abs = TRUE, comparison_col = "Sgroup_contrast")
dir <- signor_create_folder(out, 0.7); dir_stat <- signor_create_folder(out, 0.7, min_abs_statistic = 0.5)
check("folder with network/, pathways/ and params.csv", setequal(list.files(dir), c("network", "pathways", "params.csv")))
pv <- read_csv(file.path(dir_stat, "params.csv"), show_col_types = FALSE, col_types = "cc")
check("params.csv has every setting", identical(pv$value, c("0.7", "0", "TRUE", "no filter", "0", "0.5", "local", "human")))

# ---- SIGNOR heatmaps ----
put <- function(dir, cmp, pws) {
  write_csv(tibble(id = paste0("P", 1:6), name = paste0("k", 1:6), role = c(rep("kinase", 5), "bridge"), kinase_statistic = c(1, -1, .5, 2, -2, NA)),
            file.path(dir, "network", paste0(signor_file_stem(cmp), "_nodes.csv")))
  write_csv(pws, file.path(dir, "pathways", paste0(signor_file_stem(cmp), "_pathways.csv")))
}
pws <- tibble(pw_id = c("A", "B", "C", "D"), pw_name = c("first", "same hits", "other", "not selected"), category = "Cat", n_hits = 3,
              hits = c("k1;k2;k3", "k1;k2;k3", "k3;k4;k5", "k1;k4;k5"), pw_size_ukadb = 5, p_value = c(.01, .02, .03, .04), fdr = .2,
              in_selector = c(TRUE, FALSE, TRUE, FALSE))
put(dir, "G_A vs C", pws); put(dir, "G_B/C vs C", pws); put(dir, "H_A vs C", pws); put(dir_stat, "G_A vs C", pws)
plot_signor_heatmaps(dir, pair_groups = c("G_A vs C" = "G", "G_B/C vs C" = "G", "H_A vs C" = "H"))
check("heatmaps in pathways/heatmaps: one per comparison, pairs only within a group",
      setequal(list.files(file.path(dir, "pathways", "heatmaps"), recursive = TRUE),
               c("G_A_vs_C_wrapped.png", "G_B_C_vs_C_wrapped.png", "H_A_vs_C_wrapped.png",
                 "pairwise_overlaps/G_A_vs_C_vs_G_B_C_vs_C_overlap_wrapped.png")))
check("network/ holds no pathway or heatmap files", !any(grepl("pathways|[.]png$", list.files(file.path(dir, "network")))))
plot_signor_heatmaps(dir_stat, pair_groups = character())   # empty = no pair figures
check("a filtered network has its heatmaps in its own folder",
      identical(list.files(file.path(dir_stat, "pathways", "heatmaps")), "G_A_vs_C_wrapped.png"))
check("no pathways CSV is an error that says so",
      grepl("No SIGNOR pathways CSV", try(plot_signor_heatmaps(signor_create_folder(out, 1)), silent = TRUE)))
check("an unknown network method is an error", inherits(try(run_network_pipeline(tibble(), out, params, networks = "string"), silent = TRUE), "try-error"))

check("empty UKA data is an error that says so", grepl("no rows", try(run_network_pipeline(tibble(), out, params), silent = TRUE)))

cat(if (failed) paste(failed, "FAILED\n") else "ALL PASS\n")
if (failed) quit(status = 1)
