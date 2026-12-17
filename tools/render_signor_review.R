# Renders the SIGNOR review networks and their heatmaps into review/networks_signor_spec<x>/ (git-ignored): the few networks looked at
# after every change of the SIGNOR pipeline. Add a row to REVIEW for more. Client networks are made
# with plot_networks.Rmd and go into results/.
#
# Run from the repo root with R 4.3.0:
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tools/render_signor_review.R [spec_cutoff, default 0.7]
suppressPackageStartupMessages(library(dplyr))
for (f in c("signor_connect", "signor_local", "signor_hybrid", "signor_input", "signor_pathways", "signor_pipeline", "network_pipeline"))
  source(file.path("R", paste0(f, ".R")))

REVIEW <- tibble::tribble(
  ~project,            ~comparison,
  "190143Conlon_Orla", "HMC3_T1Dato-DXd vs Control",   # the densest network
  "190117_PERKs",      "LNCaP_T3SD vs T2D",            # no pathway passes the selector
  "Blanco_MA_Pr01",    "Sg1TLR99_T1t30m vs Control",   # many selector pathways
  "Blanco_MA_Pr01",    "Sg1TLR99_T2t2h vs Control")    # 2nd comparison of this project: overlap heatmap
OUT <- "review"
spec <- as.numeric(c(commandArgs(TRUE), 0.7)[1])

# an export and its _all_columns version hold the same data: use the normal one
uka_files <- function(project) {
  f <- list.files(file.path("uka", project), "^UKA_(PTK|STK)_[0-9]+_.*[.]csv$", full.names = TRUE)
  f[!(grepl("_all_columns[.]csv$", f) & sub("_all_columns[.]csv$", ".csv", f) %in% f)]
}

status <- bind_rows(lapply(seq_len(nrow(REVIEW)), function(i) {
  run_signor_networks(signor_read_uka(uka_files(REVIEW$project[i])), OUT, spec_cutoff = spec, comparisons = REVIEW$comparison[i])
}))
print(as.data.frame(select(status, comparison, status, message, any_of(c("n_kinases", "n_nodes", "n_relations")))))
plot_signor_heatmaps(file.path(OUT, signor_folder_name(spec)), min_kinases = 5, pair_groups = setNames(REVIEW$project, REVIEW$comparison))   # overlap figures only within a project
if (any(status$status != "ok")) quit(status = 1)
