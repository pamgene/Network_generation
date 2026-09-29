
# Network generation from UKA with PCSF

This project generates networks from UKA files and a subset of the STRING db based on the PCSF algorithm. Then it enriches the network with pathways with EnrichR and generates kinase-to-pathway heatmaps.

See details: UKA_networks_interpretation_guide.pdf

The project was developed based on [Kinograte](https://github.com/CogDisResLab/Kinograte).

See how STRING db was downloaded and filtered [here](https://github.com/pamgene/STRING_download).

The analysis logic lives in three packages; this repo is the analysis workspace that runs them on new data:

- [networkGen](https://github.com/pamgene/networkGen) — builds the PCSF networks
- [networkPlot](https://github.com/pamgene/networkPlot) — pathway enrichment, network HTMLs, pathway heatmaps
- [networkScore](https://github.com/pamgene/networkScore) — golden / kinase-only permutation scores (not used by `plot_networks.Rmd`)

## Running on new data

1. Put the UKA exports (`UKA_<PTK|STK>_<nr>_<name>.csv`) in `uka/<project>/`.
2. Open `plot_networks.Rmd`, set `input_folder` and `params`, run the chunks in order.
3. Output lands in `results/<project>/<parameter folder>/`:
   - `nodes_*`, `edges_*`, `wc_df_*`, `missing_nodes_*` CSVs + `params.csv`
   - `Network_pathways/pathways_*.csv`
   - `Network_html/*.html`
   - `heatmaps/*.png` (pairwise overlaps in `heatmaps/pairwise_overlaps/`)

The enrichment/HTML/heatmap chunks read the network CSVs from disk, so they can be re-run without rebuilding the networks.

## Layout

| Path | What |
|---|---|
| `plot_networks.Rmd` | the workflow |
| `R/network_runs.R` | thin loops over built networks (enrich → HTML → heatmaps) |
| `_dependencies.R` | never run; lists runtime-only packages (`enrichR`, `ComplexHeatmap`, `circlize`, `networkScore`) so `renv::snapshot()` records them |
| `uka/`, `results/` | input / output (git-ignored) |

The pre-package scripts (`kinograte_PG.R`, `network_enrichment_and_vis.R`, …) and the reference data they loaded (`data/`) were removed once the packages were verified; they remain in git history before the commit that removed them.

## Environment

R **4.3.0** with renv (`renv.lock`). Use R 4.3.0 explicitly — on this machine another R version has a broken (uncompiled) PCSF install that makes every network build silently return nothing.

Install / update the packages into the renv library:

```r
renv::install(c("enrichR", "pamgene/networkGen", "pamgene/networkScore", "pamgene/networkPlot"))
```

PCSF (a dependency of networkGen) is compiled from source, so Rtools 4.3 is needed.
