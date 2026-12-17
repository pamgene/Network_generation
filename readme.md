# Kinase networks from UKA results

This project turns UKA results into kinase networks and shows which pathways they point to. For each comparison you get:

- **a SIGNOR network** (the default): an interactive page showing which of your kinases regulate each other, according to the literature;
- **pathways** that are over-represented among the kinases in the network;
- **a PCSF network**: the older alternative, based on protein interactions from STRING;
- **pathway heatmaps**: images of the kinases behind each pathway.

How to interpret networks and pathways: [UKA_networks_interpretation_guide.pdf](UKA_networks_interpretation_guide.pdf).

## Make networks

1. Put the UKA exports (`UKA_<PTK|STK>_<nr>_<name>.csv`) in `uka/<project>/`.
2. Open `plot_networks.Rmd` (R 4.3.0). Set `input_folder`, which `networks` you want (`"signor"`, the default, `"pcsf"`, or both) and the `params`.
3. Run the chunks in order.
4. Find the results in `results/<project>/`. Each kind of result has its own folder, named after the parameters it was made with:

```
results/<project>/
  networks_signor_spec0.7/              SIGNOR networks
    network/                            network pages (open the .html in a browser), nodes and edges
    pathways/                           pathway tables
      heatmaps/                         pathway heatmaps
  spec0.7_string_12.5_ukaabs1_b1_w2/    PCSF networks: nodes and edges
    Network_html/  Network_pathways/  heatmaps/
  uka_pathways_spec0.7_perc0_ukaabs1/   pathways without a network (optional)
```

If a network fails, the others continue; `status` in the notebook lists what went wrong.

## How the pipeline works

`run_network_pipeline()` does the same four steps for both kinds of network:

| Step | What happens |
|---|---|
| 1. Folders | One results folder per kind of network and combination of parameters |
| 2. Networks | Takes the input kinases of each comparison (those that pass `spec_cutoff`) and connects them with SIGNOR or PCSF |
| 3. Pathways | Tests which pathways are over-represented among the **network's kinases**, and writes the network page with the pathway list |
| 4. Heatmaps | Draws the selected pathways with their kinases, coloured by the kinase statistic |

SIGNOR and PCSF don't need each other: either can be run alone.

## SIGNOR network

[SIGNOR](https://signor.uniroma2.it) is a database of signalling relations curated from articles. Each relation has a direction and usually a sign: A up- or down-regulates B.

The network contains the input kinases (those that pass `spec_cutoff`) that are linked to each other directly, or through one other molecule, a *bridge*. Phenotypes linked to several kinases are added. Input kinases without such a link are left out; the top of the page says how many.

### Read the network

- **Node colour:** kinase statistic, red = up, blue = down.
- **Edge colour:** red = up-regulates, blue = down-regulates, purple = forms a complex, grey = unknown sign.
- **Edge line:** solid = direct, dashed = indirect.
- **Edge faintness = SIGNOR score:** the fainter, the lower the score.
- **Edge thickness = number of relations.** A relation is one finding from one article.
- **Click an edge** for its evidence: article, phosphorylation site, and the system it was observed in.
- **Select a pathway** to highlight its kinases. The list shows pathways with p < 0.05 and at least 3 network kinases. How to read p and FDR: [docs/signor_pathway_enrichment.md](docs/signor_pathway_enrichment.md).

### Make a large network readable

**Start with the filters in the page.** They act at once, without a new run:

| Filter in the page | What it hides |
|---|---|
| minimum \|Kinase Statistic\| | kinases that change little, up or down |
| minimum score | relations with a low SIGNOR score |
| observed in | relations observed in other systems, e.g. only mouse |

Nodes that lose their link to the network are hidden too.

**Then make the final network with the setting you chose.** The page only hides. A new run differs in two ways: it looks for another bridge when a kinase loses its link, so it keeps a few more kinases, and it recalculates the pathways. The settings are in `params`:

| Setting | What it does | Median network* |
|---|---|---|
| defaults at `spec_cutoff = 0.7` | | 107 nodes (77 kinases), 195 relations |
| `spec_cutoff = 1` | fewer input kinases: only those UKA assigns more specifically | 62 nodes (41 kinases), 109 relations |
| `min_abs_statistic` | only input kinases with at least this \|kinase statistic\| | depends on the project |
| `min_edge_score = 0.3` | leaves out low-score relations, and kinases that have no other link | 84 nodes (62 kinases), 164 relations |
| `tax_id = c(9606, -1)` | only relations observed in human or in vitro | 92 nodes, 174 relations |

*13 comparisons; each setting applied alone, at `spec_cutoff = 0.7`.

For a huge network, try `spec_cutoff` first: it always needs a new run, because it changes the input kinases.

**What you lose with each setting:**

- **`min_abs_statistic`** (default 0 = off): the scale of the kinase statistic differs between projects, so there is no general cutoff. Find a value with the slider.
- **`min_edge_score`** (default 0 = off): the SIGNOR score (0.1 to 1) is SIGNOR's confidence in a relation. It rises with the number of supporting articles and with how often the two partners occur together in SIGNOR pathways, Reactome and UniProt. A threshold therefore mainly **drops less studied interactions**. These are not necessarily wrong, and they can be the new finding.
- **`tax_id`** (default `NULL` = off): the system a relation was **observed** in, not the species of its proteins, which are human either way. A filter removes real relations that happened to be studied in, say, mouse cells. Values: human 9606, in vitro -1, mouse 10090, rat 10116. Relations without a tax ID are dropped by any filter; add `NA` to keep them.

A network made with one of these three settings gets its own folder, e.g. `networks_signor_spec0.7_stat0.5/` (or `_score0.3`, `_tax9606_-1`), next to the unfiltered one.

## PCSF network

PCSF connects the input kinases through the most reliable protein interactions in STRING and adds *hidden nodes*, proteins that were not measured, where they are needed to connect the kinases. Unlike in SIGNOR, the edges have no direction or sign. The main settings, `b` (higher = bigger network) and `w` (higher = isolated kinases dropped), are in `params`.

## Pathways

For each pathway, the question is: **are more of its kinases in the network than expected by chance?** Four numbers decide that. Example: "Cellular Senescence" in one SIGNOR network.

| | Meaning | Example |
|---|---|---|
| **N** | all kinases that could have been found: UKA can predict them, SIGNOR (or STRING) knows them, and they are in a tested pathway | 311 |
| **K** | how many of these are in the pathway | 26 |
| **n** | how many of the N are in the network | 65 |
| **k** | the hits: kinases in both the network and the pathway | 13 |

By chance you would expect 65 x 26 / 311 = 5.4 hits. There are 13, and the probability of that many or more is p = 0.0005 (one-sided Fisher test). The FDR corrects the p-value for testing about 130 pathways.

- **Only kinases are tested,** not the bridges, phenotypes or hidden nodes.
- **Pathways:** Reactome, summarised to a general level ("Reactome v2").
- **Selected pathways** have p < 0.05 and at least 3 hits. If there are more than 20, only those with FDR < 0.3 are kept. They are listed in the network page and drawn in the heatmaps.

More: [docs/signor_pathway_enrichment.md](docs/signor_pathway_enrichment.md) (the test, the CSV columns, how to read p and FDR, how the pathways were chosen).

### From the network, or directly from the UKA results?

**Default: from the network.** The pathways then match the network you show. The network step may also remove false positives of UKA: kinases that don't fit with the others.

But **read these p-values as optimistic.** The network mostly drops kinases that are little studied, and keeps well-studied ones, which also share more pathways. So part of the significance comes from that selection. In 13 SIGNOR networks, the network gave 191 selected pathways and the UKA results directly 165, with 150 in both.

**For a robust result, run both** (`uka_pathways <- TRUE`): a pathway selected in both is the most reliable. The tables and heatmaps go into `results/<project>/uka_pathways_<filter>/`. The full comparison: [docs/pathway_enrichment_network_vs_uka.md](docs/pathway_enrichment_network_vs_uka.md).

## Pathway heatmaps

The heatmaps (PNG) show which kinases are behind each selected pathway, and whether they go up or down. Each small panel is one pathway, with its hits side by side. The colour is the kinase statistic: red = up, blue = down.

| File | What it shows |
|---|---|
| `<comparison>_wrapped.png` | all selected pathways of one comparison |
| `pairwise_overlaps/<a>_vs_<b>_overlap_wrapped.png` | two comparisons under each other, for the pathways selected in both. Grey = the kinase is not a hit in that comparison. Only for comparisons of the same Supergroup |

- They are made for every kind of result: SIGNOR networks, PCSF networks, and pathways without a network.
- Only pathways with at least `min_n_kin` kinases are drawn (`params`, default 5). Of several pathways with exactly the same hits, only the one with the smallest p is selected; `also_matches` in the pathways CSV names the others.
- `heatmap_layout = "classic"` gives the older layout: one large pathway x kinase heatmap.

## More documentation

- SIGNOR networks, method: [docs/signor_networks.md](docs/signor_networks.md)
- Pathway test, CSV columns, how to read p and FDR: [docs/signor_pathway_enrichment.md](docs/signor_pathway_enrichment.md)
- Pathways from the network or directly from UKA: [docs/pathway_enrichment_network_vs_uka.md](docs/pathway_enrichment_network_vs_uka.md)
- Terms: [CONTEXT.md](CONTEXT.md)

---

## Technical details

### Installation

R **4.3.0** with renv (`renv.lock`). Use R 4.3.0 explicitly: on this machine another R version has a broken (uncompiled) PCSF install that makes every network build silently return nothing.

```r
renv::install(c("pamgene/networkGen", "pamgene/networkScore", "pamgene/networkPlot"))
```

PCSF (a dependency of networkGen) is compiled from source, so Rtools 4.3 is needed.

### Packages

This repo is the workspace that runs the analysis on new data. The SIGNOR code is in `R/`; the rest is in three packages:

- [networkGen](https://github.com/pamgene/networkGen): builds the PCSF networks
- [networkPlot](https://github.com/pamgene/networkPlot): pathway enrichment (also on UKA data without a network), PCSF network pages, pathway heatmaps
- [networkScore](https://github.com/pamgene/networkScore): golden / kinase-only permutation scores (not used by `plot_networks.Rmd`)

### How it works

- **Main pipeline:** `run_network_pipeline()` in `R/network_pipeline.R`; its header lists which function does which step.
- **SIGNOR step:** independent of networkGen and STRING. It uses the copy of SIGNOR (CC BY 4.0) in `data/`, so it runs offline and gives the same result every time; `signor_source = "api"` asks the SIGNOR server instead. The last line of the network page names the source and its date.
- **Heatmaps** (`networkPlot::plot_pathway_heatmaps()`) need two tables per comparison: the selected pathways with their hits, and the nodes with their kinase statistic.
- **Repeating one step:** every step reads its input from the results folder; see the last chunk of `plot_networks.Rmd`.
- **PCSF settings CSVs:** `Network_pathways/pathways_<comparison>_spec<x>.csv` holds all tested pathways with p < 0.1, the selected ones marked in `in_selector` (same columns as for SIGNOR); `_pw_params` the background and settings. Older folders have two tables: `_all` and the selected pathways only.
- **STRING:** how it was downloaded and filtered: [STRING_download](https://github.com/pamgene/STRING_download).

### Files

| Path | What |
|---|---|
| `plot_networks.Rmd` | the workflow |
| `R/network_pipeline.R`, `tests/test_network_pipeline.R` | the main pipeline: folders, networks, pathways, heatmaps |
| `R/network_runs.R` | PCSF: loops over built networks (pathways, pages, heatmaps) |
| `R/signor_connect.R` | SIGNOR API access + cache, relation filters, live filters of the page, edge rule, compartments, network widget and layout |
| `R/signor_hybrid.R`, `tests/test_signor_hybrid.R` | SIGNOR network builder (core + extra kinases via one bridge each, phenotype terminals), see `docs/signor_networks.md` and `plans/signor_hybrid_network.md` |
| `R/signor_input.R`, `R/signor_pathways.R`, `R/signor_pipeline.R`, `tests/test_signor_pipeline.R` | SIGNOR step of `plot_networks.Rmd`: input filter (mirrors networkGen `uka_top()`), pathways (by networkPlot), outputs into `networks_signor_<parameters>/` |
| `R/signor_local.R`, `tests/test_signor_local.R` | SIGNOR's search modes computed from the SIGNOR snapshot, and the switch between snapshot and API |
| `data/signor_human_snapshot.tsv.gz`, `data/signor_human_snapshot_info.txt` | SIGNOR snapshot: the downloaded human SIGNOR network, and its download date |
| `data/signor_compartments.csv`, `tools/build_signor_compartments.R` | saved SIGNOR compartments, used when the website lookup fails, and the script that updates them |
| `tools/build_signor_snapshot.R` | downloads a new SIGNOR snapshot; run by hand |
| `tools/check_signor_local_vs_api.R`, `tools/signor_drift_sets.csv` | local–API drift check: is the snapshot still up to date? Run by hand from time to time; result in `review/signor_drift/` |
| `tools/build_reactome_pathway_table.R` | rebuilds the Reactome v2 table and its annotation from the Reactome flat files and the Reactome ContentService; run by hand, not by the pipeline: `Rscript tools/build_reactome_pathway_table.R <reactome folder> [<release>]` |
| `docs/signor_pcsf_comparison/` | not in the repository (git-ignored, client data): transient SIGNOR vs PCSF comparisons: `checks/01–03` (connect checks), `checks/04` (input filter vs `uka_top()`), `hybrid_vs_pcsf.R` (hybrid vs rebuilt PCSF, 13 comparisons × spec 1 / 0.7); summary CSV/PNG in `output/`, working data in `work/` |
| `_dependencies.R` | never run; lists runtime-only packages (`ComplexHeatmap`, `circlize`, `networkScore`) and the SIGNOR prototype's packages so `renv::snapshot()` records them |
| `docs/signor_networks.md`, `docs/adr/`, `CONTEXT.md` | SIGNOR network methods; architecture decision records (accepted design decisions); project glossary |
| `uka/`, `results/` | input / client networks (git-ignored) |
| `review/`, `tools/render_signor_review.R` | a few SIGNOR networks for checking pipeline changes (git-ignored), and the script that renders them |

### History

The project was developed based on [Kinograte](https://github.com/CogDisResLab/Kinograte). The pre-package scripts (`kinograte_PG.R`, `network_enrichment_and_vis.R`, …) and the reference data they loaded were removed once the packages were verified; they remain in git history.
