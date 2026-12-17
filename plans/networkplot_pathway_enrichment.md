# networkPlot: pathway enrichment instead of Enrichr, and the wrapped pathway heatmap

## 1. Goal

Replace networkPlot's Enrichr-based `enrich_network()` with the pathway enrichment the SIGNOR step already uses: one-sided Fisher + BH on Reactome v2, against the kinase universe. It must work for any network whose nodes are split into input kinases and connector nodes: PCSF networks now, SIGNOR networks later. In addition, add a "wrapped" pathway heatmap with kinases × comparisons, one small matrix per pathway. It becomes the default if it works.

## 2. Key decisions

- **Nothing from the Enrichr path is worth keeping as a method.** Point by point:

  | Enrichr path | Verdict | Why |
  |---|---|---|
  | Enrichr query, genome-wide background | drop | background bias (kinases are 2.7 % of Reactome); no network call needed |
  | Hidden nodes left out of the query | keep the idea, generalise | test only input kinases (see next point) |
  | `min_hits` | keep → `min_n_hits` | |
  | Combined-score 25 % quantile cut | drop | arbitrary, relative to each run |
  | Reactome parent collapse + top-level drop (`reactome_postprocess`, `add_reactome_hierarchy`) | drop | Reactome v2's depth cut does this before testing |
  | WikiPathways ontology filter | drop | Enrichr-library specific; `include_disease` covers the disease case |
  | `reconcile_pathways()` across comparisons | drop | Reactome v2 labels are fixed, and the pick rule below gives the same pathway for the same hit list in every comparison |
  | per-node `pathway` column for `plot_network()`'s selector | keep | |
  | `_all` + selected-pathways CSVs (one per hit list) | one CSV | `in_selector` marks the selected pathways |
  | `category_pathway` label (`Group_Pw`) | keep as a `category` column | heatmap ordering |

- **Which nodes are tested:** input kinases only. Connector nodes (PCSF hidden nodes, SIGNOR bridges) are not drawn from the UKA kinase list, so counting them against a UKAdb background inflates hits. The rule comes from a `role` that `network_roles()` derives: PCSF `type == "Kinase"` → input, `"Hidden"` → connector; SIGNOR nodes CSV `role == "kinase"` → input, `bridge*` / `phenotype` → connector. Any other schema must bring its own `role` column, otherwise it is an error. The rule never depends on node type names.
- **Background = three-way overlap:** UKAdb kinases ∩ interactome ∩ pathway set. "Pathway set" means: in at least one *tested* pathway, i.e. one with ≥ 3 such kinases. A kinase outside every tested pathway can never be a hit, so it stays out of N, as in the SIGNOR step.
  - The interactome is the one the network was built on: STRING v12.5 from networkGen for PCSF, SIGNOR-known for SIGNOR. It is passed in as `interactome_ids`.
  - In UKA mode there is no network, so there is no interactome restriction: background = UKAdb ∩ pathway set.
  - The parameters CSV records which overlap was used.
- **Two entry points, one test:** `enrich_kinases()` runs the pathway enrichment on any list of kinases (with kinase statistic).
  - `enrich_network()` = `network_roles()` → input kinases → `enrich_kinases()`.
  - `enrich_uka()` = input filter on the UKA data, per comparison → `enrich_kinases()`, with no network involved.
  - Both write the same CSVs, so the heatmaps take either.
- **Input filter for UKA mode:** reuse networkGen's exported `uka_top()` (spec cutoff, percentile cutoff, absolute ranking) via `build_network_grid()`. That makes it the single definition shared by the PCSF network, the SIGNOR step and UKA mode. The alternative is a fourth copy of the filter in networkPlot; `R/signor_input.R` already mirrors it (check 04).
- **IDs:** Reactome v2 and UKAdb use UniProt; PCSF nodes use gene symbols. They are mapped through UKAdb `Kinase_Name → Kinase_UniprotID`; unmapped input kinases are counted in the parameters CSV.
- **One pathway per hit list is selected (`in_selector`):** smallest p wins. Ancestor-based "most general" has nothing to act on with Reactome v2. Checked on 44 past SIGNOR pathway CSVs: 12 of 741 hit lists (≥ 3 hits) match more than one pathway, and **none** of those pathway pairs are ancestor and descendant in Reactome. Only 4 ancestor pairs exist among all 706 Reactome v2 pathways. The duplicates are unrelated pathways from different categories (e.g. Toll-like Receptor Cascades vs Signaling by Interleukins), or sibling mutant pathways. Within one network the same hit list has the same k, n and N, so the smallest p is the smallest pathway, i.e. the best-covered one. That rule is intrinsic to the pathway, so the pick is the same in every comparison. On an exact tie (same K), the first by name is kept. The others stay visible in an `also_matches` column, so nothing is hidden.
- **Data and code ownership:** networkPlot becomes the home of the pathway enrichment and its data (Reactome v2 table, annotation, info file, UKAdb kinase list; the builder script follows with S12). The SIGNOR step in this repo switches to it in a separate, last chunk. Until then the two copies must not diverge.
- **Wrapped heatmap with ComplexHeatmap** (already used): each pathway panel is one `Heatmap` with fixed cell size. The panels of one row are concatenated with `+`, so they share the comparison rows and the comparison labels are drawn once per row. Rows are stacked in grid viewports. Figure size is computed from the content every time, never a fixed `w`/`h`.
- **Breaking API change** for networkPlot: version bump to 0.1.0, `enrichR` removed from Suggests, `reactome_postprocess()`, `reactome_refs()`, `download_reactome_refs()`, `reconcile_pathways()` and `reconcile_pathways_dir()` removed. The full Reactome files in `inst/extdata` are only kept if the builder needs them.

## 3. Requirements

### Pathway enrichment (`enrich_network()`)

- R1: The `enrich_network()` shall test only the network's input kinases, as given by `network_roles()`, and never connector nodes.
- R2: If a node table has neither the PCSF `type` nor the SIGNOR `role` schema and no `role` column, then `network_roles()` shall stop with an error naming the accepted schemas.
- R3: The `enrich_kinases()` shall run one-sided Fisher (`phyper(k - 1, K, N - K, n, lower.tail = FALSE)`) + BH over the tested pathways.
  - Tested = at least `min_pw_kin` (3) kinase-universe kinases in the pathway.
  - Background N = kinase universe ∩ kinases of at least one tested pathway.
  - Hits are counted only among the background, so n = input kinases ∩ background.
  - Same numbers as `pathway_enrichment()` in `R/signor_pathways.R`.
- R4: The `enrich_network()` shall use Reactome v2 with `include_disease = "specific"` by default (rule of ADR 0008, applied with the run's kinase universe: `filter_disease_pathways()` inside `enrich_kinases()`), and accept any pathway table (`pathway_id`, `pathway_name`, `uniprot`).
- R5: The background shall be UKAdb ∩ `interactome_ids` ∩ pathway set (kinases in ≥ 1 tested pathway). Where no `interactome_ids` is given (always in UKA mode), it shall be UKAdb ∩ pathway set.
- R6: The `enrich_network()` shall map gene-symbol node IDs to UniProt through UKAdb and report the number of unmapped input kinases.
- R7: The `enrich_network()` shall return and, with `out_dir`, write to `<out_dir>/Network_pathways/`:
  - `pathways_<label>.csv`: tested pathways with p < 0.1. Columns `pw_id`, `pw_name`, `category`, `n_hits`, `hits`, `pw_size_ukadb`, `p_value`, `fdr`, `in_selector`, `also_matches`. `in_selector` is TRUE for the selected pathways, once per distinct hit list.
  - `pathways_<label>_pw_params.csv`: n, N, tested count, cut-offs, pathway set, disease filter, universe source, unmapped count.
- R8: When the same hit list matches several pathways, the `enrich_network()` shall select the one with the smallest p; on equal p, the first by name. The other pathway names go into `also_matches`.
- R9: The `enrich_network()` shall return `nodes` with a `pathway` column listing the selector pathways each node belongs to (input kinases and connector nodes alike), for `plot_network()`'s pathway multi-select. Selector rule as in the SIGNOR step: p < 0.05 and ≥ 3 hits; FDR < 0.3 when more than 20 pass.
- R10: The networkPlot package shall not depend on `enrichR` or make any network call during enrichment.

### Pathway enrichment on UKA data (`enrich_uka()`)

- R19: When given UKA data (files or a data frame) and the input filter settings, the `enrich_uka()` shall run `enrich_kinases()` once per comparison on that comparison's input kinases. No network is built and no interactome restriction applies.
- R20: The `enrich_uka()` shall select input kinases with networkGen's `uka_top()`: specificity ≥ `spec_cutoff`, then percentile rank (|kinase statistic| when `rank_uka_abs = TRUE`, signed otherwise) ≥ `perc_cutoff`. That way the kinases tested are exactly the inputs a PCSF or SIGNOR network of the same settings starts from.
- R21: The `enrich_uka()` shall write the same two CSVs as R7 into `<out_dir>/UKA_pathways/`, named `pathways_uka_<comparison>_spec<cutoff>*.csv`. The parameters CSV states "UKA input kinases, no network".

### Wrapped pathway heatmap

- R11: The `plot_pathway_heatmaps()` shall accept `layout = c("wrapped", "classic")`, default `"wrapped"`. `"classic"` produces today's per-comparison / common / unique / pairwise heatmaps.
- R12: While `layout = "wrapped"`, the `plot_pathway_heatmaps()` shall draw one figure per comparison, `heatmaps/<comparison>_wrapped.png`:
  - one panel per pathway selected in that comparison, i.e. the one-pathway-per-hit-list table, with at least `min_kinases` hits;
  - each panel has one row (the comparison) and the pathway's hit kinases as columns;
  - fill = kinase statistic.
- R12b: While `layout = "wrapped"`, the `plot_pathway_heatmaps()` shall draw one figure per pair of comparisons (with `pair_groups`, only pairs of the same group; the notebook passes the Supergroup, the `<group>_` prefix of `Sgroup_contrast`), `heatmaps/pairwise_overlaps/wrapped_overlap_<comparison 1>__<comparison 2>.png`:
  - panels only for pathways selected in both comparisons;
  - panel rows = the two comparisons;
  - panel columns = the union of the pathway's hits in the two;
  - a kinase that is not a hit in one comparison is grey in that row.
  
  Pairs without a shared pathway get no figure; their names are reported in a message.
- R13: While `layout = "wrapped"`, a kinase in several pathways shall appear in each of their panels.
- R14: While `layout = "wrapped"`, panels shall be placed side by side and wrapped into rows of at most `max_row_cells` kinase columns. Panels never split across rows. Comparison labels are drawn once per row, at its left.
- R15: While `layout = "wrapped"`, the PNG width and height shall be computed from the content:
  - number of rows, comparisons and kinase columns per row;
  - longest kinase label, longest wrapped pathway title per row, comparison-label width, legend.
  
  No panel or label may be clipped for any number of pathways or hits.
- R16: While `layout = "wrapped"`, panels shall be ordered by pathway category, then by best p, the smaller p of the two in a pair figure. One colour scale (5th–95th percentile of |kinase statistic|) is shared by all wrapped figures of a parameter folder, so colours compare across figures.
- R22: Where the pathways come from `enrich_uka()`, the `plot_uka_pathway_heatmaps()` shall draw both layouts from its in-memory result (selected pathways + input kinases with their kinase statistic); `enrich_uka()` writes no nodes/input-kinases CSV.

### Consumers

- R17: The `Network_generation` `plot_networks.Rmd` shall run the new enrichment and the wrapped heatmaps on the PCSF networks without Enrichr. `R/network_runs.R` drops the reconcile step and the Enrichr timeout/retry.
- R18 (last chunk): The SIGNOR step in `Network_generation` shall call networkPlot's enrichment instead of `R/signor_pathways.R`'s copy, with byte-identical pathway CSVs on the SIGNOR review set.

## 4. Implementation

Chunk 1: enrichment in networkPlot

- S1 (R4, R5): Copy the Reactome v2 table, annotation, info file and UKAdb kinase list into `networkPlot/inst/extdata`. Add loaders. **Done.** The builder stays in `Network_generation/tools/`: it needs the SIGNOR code for its kinase columns. `networkPlot/data-raw/pathway-data.R` records where the files come from. It moves with S12.
- S2 (R1, R2): `network_roles()` + tests on a PCSF nodes CSV, a SIGNOR nodes CSV and a bad schema. **Done.**
- S3 (R3, R5, R6, R8, R10): Port `pathway_enrichment()` and the CSV/parameter tables as `enrich_kinases()`. Write the new `enrich_network()` on top of it. Remove the Enrichr, Reactome-postprocess and reconcile code, `enrichR` from Suggests, and the man pages. Add tests, including the duplicate-hit-list pick and a numeric match against `R/signor_pathways.R` on one network. **Done**; the numeric match is a one-off check, not a package test (V2).
- S4 (R7, R9): CSV writing, the `pathway` node column, and `enrich_and_plot_network()` + vignette updated. **Done.** PCSF hidden nodes get a `pathway` value only when their gene symbol is a UKAdb kinase, because there is no symbol→UniProt map for other proteins.
- S4b (R19–R21): Add `enrich_uka()` in networkPlot. It calls `networkGen::build_network_grid()` + `prep_uka()`, the same per-dataset path as the network build, so `uka_top()` applies. Test: the kinases tested equal `uka_top()`'s output. **Done.** networkGen needed no change: `uka_top()` and `prep_uka()` were already exported.
- S5: USER checkpoint: review/commit chunk 1 in networkPlot.

Chunk 2: wrapped heatmap

- S6 (R12, R12b, R13, R16): Long table (comparison, pathway, category, kinase, statistic) from the per-comparison filtered tables + nodes; one drawing function for any set of comparisons (1 = per-comparison figure, 2 = pair figure). Order panels.
- S7 (R14, R15): Row packing (greedy, in panel order), size computation from text widths (`ComplexHeatmap::max_text_width`), drawing with fixed cell size. Add `layout` to `plot_pathway_heatmaps()` / `_dir()`; adapt the classic layout to the new CSV columns. **Done**, with a fallback: a pair figure whose path would exceed 250 characters is named `<i>_vs_<j>_overlap_wrapped.png`, and a message names the pair.
- S8 (R11–R16, R22): **Done.** Tests, including a UKA-mode input: size grows with pathways/hits, nothing clipped (e.g. 1 pathway; 30 pathways with 3–40 kinases; long titles), a kinase duplicated across panels.
- S9: USER checkpoint: look at the wrapped PNGs of the review set; commit chunk 2.

Chunk 3: consumers

- S10 (R17, R19): `Network_generation`: `R/network_runs.R` + `plot_networks.Rmd` (plus an optional "pathway enrichment on UKA data" chunk) + readme / CONTEXT / ADR 0009 updated; networkPlot branch installed into renv (R 4.3.0). **Done**; `renv.lock` not yet updated.
- S11: USER checkpoint: review/commit chunk 3.
- S12 (R18): The SIGNOR step switches to networkPlot's enrichment. `R/signor_pathways.R` keeps only SIGNOR-specific pieces (SIGNOR pathway table, SIGNOR-known IDs). Docs and ADR updated. **Done** (2026-12-16); the Reactome and UKAdb files now exist only in networkPlot. The wrapped figures are now named `<comparison>_wrapped.png`.
- S13: USER checkpoint: review/commit chunk 4.

## 5. Verification

- V1 (R1–R10): `devtools::test()` and `devtools::check()` in networkPlot, with R 4.3.0 explicitly.
- V2 (R3, R18): p, FDR and hits identical to `R/signor_pathways.R` for the same inputs (test in S3); byte-identical SIGNOR pathway CSVs on the review set (Blanco_MA, PERKs, Conlon, spec 0.7) after S12.
- V3 (R11–R16): wrapped PNGs (per comparison + pairs) of the review set inspected by eye: no clipping, labels once per row, kinases duplicated where expected, pair figures only with shared pathways.
- V4 (R19–R22): `enrich_uka()` on the review-set UKA files: tested kinases = `uka_top()` output; CSVs and both heatmap layouts are written.
- V5 (R17): review-set PCSF run of `plot_networks.Rmd`: pathway CSVs, HTML selector, both heatmap layouts; full `_pipeline_test` re-render before the commit of chunk 3.

## 6. Open questions

None.

Decided: wrapped cells are filled only where the kinase is a hit in that comparison; `max_row_cells` = 40.

## 7. Rejected approaches

- **"Most general (ancestor) pathway wins" for an identical hit list:** Reactome v2 has almost no ancestor pairs (4 among 706), and the duplicates seen in practice are unrelated pathways. Smallest p is used instead (ADR 0009).
- **Two pathway tables (`_all` and the selected ones):** the second was a subset of the first; `in_selector` in one table says the same and keeps the page, the CSV and the heatmaps in step.
- **One wrapped figure with all comparisons as panel rows:** most rows were grey, and large projects gave figures over 1 m tall. Replaced by one figure per comparison plus one per pair with shared pathways.
- **Exporting `uka_top()` from networkGen:** not needed; it was already exported.

## 8. Glossary additions (added to CONTEXT.md)

- **Connector node**: a non-input node that a network method adds to connect input kinases (PCSF hidden node, SIGNOR bridge); never tested in pathway enrichment.
- **Hit list**: the tested kinases of one pathway in one network or one UKA comparison (`hits`).
- **UKA mode**: pathway enrichment on a comparison's input kinases directly, without building a network.
- **Wrapped heatmap**: the pathway heatmap with one small panel per pathway (kinases as columns, the comparison or the two compared comparisons as rows), panels wrapped into rows; one figure per comparison and one per pair of comparisons of the same Supergroup.
