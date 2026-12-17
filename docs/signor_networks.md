# SIGNOR networks

Directed, literature-curated kinase networks from UKA results, built from [SIGNOR](https://signor.uniroma2.it) (CC BY 4.0, cite SIGNOR) as an alternative to the PCSF/STRING networks.

**Status:** the SIGNOR network runs as a step of `plot_networks.Rmd` (`R/signor_pipeline.R`, section "SIGNOR in the network pipeline" below), with its own input filter (`R/signor_input.R`) and pathways (`R/signor_pathways.R`, tested by networkPlot); tests in `tests/`. The network itself is built by `R/signor_hybrid.R` ("hybrid" is the development name; outputs say "SIGNOR network"). The standalone report Rmds (`signor_networks.Rmd`, `signor_hybrid.Rmd`) and their xlsx / raw-response outputs were removed at plan step S16. The comparison with PCSF is in `docs/signor_pcsf_comparison/`. Terms: [CONTEXT.md](../CONTEXT.md). Keep this file in sync: update it in the same change as any rule or output.

**Decisions:** the accepted design decisions and their rejected alternatives are recorded in [docs/adr/](adr/) (0001 SIGNOR via the REST API, superseded by 0010, 0002 core + one bridge, 0003 score-first path choice, 0004 independence from networkGen, 0005 final-network-only outputs, 0006 Fisher enrichment on a UKAdb background, 0007 Reactome v2 as the default pathway set, 0008 mutant/defect pathways excluded only when their normal counterpart holds all their kinases, 0010 relations from a SIGNOR snapshot searched locally, 0011 one pipeline, each method with its own folder).

## Data source

| What | How | Documented? |
|---|---|---|
| Relations | **default:** the SIGNOR snapshot in `data/`, searched locally; with `signor_source = "api"`: REST API `getData.php?type=connect&proteins=<UniProt IDs>&level=<1/2/3>` | yes |
| Compartment layers (extracellular / receptor / cytoplasm / nucleus) | `data/signor_compartments.csv`, built offline from the website's relations pages (`relation_result.php`) by `tools/build_signor_compartments.R` | no |
| Kinases SIGNOR knows (background of the enrichment) | the proteins in the snapshot; with `"api"`: REST API `getUniprotIDs.php` | yes |
| SIGNOR pathways (alternative pathway set) | REST API `getPathwayData.php?description&relations` | yes |
| Reactome v2 (default pathway set) | Reactome flat files, built offline into `data/` by `tools/build_reactome_pathway_table.R` | yes |

API responses are cached per query: in `tools::R_user_dir("signor", "cache")`. There is no API key and no documented rate limit; requests are sent one at a time, 1 s apart.

### SIGNOR snapshot, local search and the source switch

- **Snapshot:** `data/signor_human_snapshot.tsv.gz`, the website's "download all data" export (download date in `data/signor_human_snapshot_info.txt`). `tools/build_signor_snapshot.R` downloads a new one. It writes nothing when the export is incomplete or has lost more than 5% of its relations.
- **Local search:** `signor_connect_local(ids, level)` in `R/signor_local.R` computes the three search modes below from the snapshot. Tests: `tests/test_signor_local.R`.
- **Local–API drift check:** `tools/check_signor_local_vs_api.R` compares local and API results for 9 input sets (`tools/signor_drift_sets.csv`) at levels 1–3, all fields, plus the proteins SIGNOR knows, and writes the result to `review/signor_drift/`. If it reports differences, rebuild the snapshot and run it again; what remains on a fresh snapshot is a changed rule. Result of 2026-12-16: all 27 comparisons identical, same kinase universe (415).
- **How fast SIGNOR changes:** between 2026-11-10 and 2026-12-16 it gained 110 relations, and the score of almost half the relations in the test sets changed.

- **Source switch:** `signor_source = "local"` (default) or `"api"` in `run_signor_pipeline()` and `params` of `plot_networks.Rmd` (`signor_search()` in `R/signor_local.R`). Everything after the search is the same. Checked 2026-12-17 on the 4 review networks at spec 0.7 and 1: same nodes, edges and pathways CSVs and the same page from both sources, except the line that names the source. A local run with the SIGNOR server blocked gives the same files.
- **Where it is stated:** the last line of the page, `signor_source` in `_pw_params.csv` (both with the date of the data), and `params.csv`. A run with `"api"` gets its own folder (`…_api`).
- **Organism:** `organism = "human"` (default), `"mouse"` or `"rat"` selects SIGNOR's network of that organism. Only the human snapshot is in the repo; another one is built with `tools/build_signor_snapshot.R mouse`. The pathway test is human only (UKAdb and Reactome v2 have human UniProt IDs).

### Compartments

Node compartments come from `data/signor_compartments.csv`: 3765 entities, with all 415 UKAdb kinases SIGNOR knows and 3731 of the 3733 entities a network of them can contain (the kinases and their direct partners). `tools/build_signor_compartments.R` collects them from SIGNOR's relations page of single proteins (`relation_result.php?id=<UniProt ID>`, which shows a protein with all its partners). Checked 2026-12-17: none of the 411 compartments from the October lookups changed, and all 847 proteins shared with SIGNOR's pathway pages agree. SIGNOR lists only extracellular, receptor and nuclear entities, so "cytoplasm" means "not listed"; 4 entities are listed on one page and not on another, and there the listed compartment is used. An isoform without its own entry gets the compartment of its protein.

A node not in the table is drawn in the cytoplasm and marked: `*` after its name, an explanation above the network, and `cytoplasm (not known)` in the nodes CSV.

The table is human only, so a mouse or rat network has all its nodes marked. Run the script again after a new SIGNOR snapshot; it fetches only what is missing. The pipeline itself doesn't use the website for compartments (it did until 2026-12-17; the website's multi-protein search page has returned HTTP 500 since at least 2026-11-10).

## SIGNOR search modes

| Mode | API | Result |
|---|---|---|
| connect | `level=1` | relations among the input proteins only |
| connect + add bridge proteins | `level=2` | adds every entity with ≥ 2 distinct (input, direction) links to inputs, plus all relations among the kept nodes (bridge–bridge included). Several records of the same directed pair count once, so A → X plus X → A is enough. |
| all | `level=3` | every relation touching an input |

The `level=2` rule was first reverse-engineered (it matched SIGNOR's output on 2 test inputs) and then confirmed from the API code by the SIGNOR authors (2026-11). Their further details, which also hold for a local re-implementation:

- **Relation types:** every relation type counts as a step, including indirect and "form complex". A form-complex record counts in its stored direction (ENTITYA → ENTITYB), like any other relation. Tested 2026-11-10 against the API: counting it in both directions, as one undirected link, or not at all did not reproduce `level=2`.
- **Entity types:** the API excludes none (chemicals, small molecules and antibodies included); the website may hide antibodies and chemicals.
- **Complexes and families** are separate entities: a query protein does not pull in the complexes or families it belongs to.
- **Self-loops:** `level=2` excludes them (to avoid bridges that are just self-regulation); `level=1` and `level=3` keep them. We drop all self-loops (e.g. autophosphorylation) everywhere.
- **Organism:** SIGNOR offers three versions of its network: human (default), mouse and rat (API `organism=9606/10090/10116`). Mouse and rat are the human network remapped by orthology, with that organism's UniProt IDs. `TAX_ID` is something else: the experimental system a relation was observed in (−1 = in vitro). The human query does not filter by it, so a relation between two human proteins may rest on evidence from mouse cells. In the human export of 2026-11-10, 77% of relations have `TAX_ID` 9606.
- **`SCORE`** (0.1–1): SIGNOR's confidence in a relation, the average of four partial scores: supporting articles (PMIDs), occurrences in SIGNOR pathways, occurrence in Reactome's human protein interactions, and co-mentions of the two entities in UniProt ([score page](https://signor.uniroma2.it/score.php)). It is not an effect size or a probability.
- **Data version:** the API and the website's "download all data" export read the live database (with `SCORE`); the stable release files (every 2–3 months) have no `SCORE`.

## Input kinases

The PTK + STK kinases of one UKA comparison that pass the **input filter** shared with PCSF (`R/signor_input.R`, `signor_input_kinases()`), which mirrors networkGen's `uka_top()` without calling networkGen:

1. specificity score ≥ `spec_cutoff`;
2. rows without a kinase statistic dropped; one row per kinase name (the first, as networkGen);
3. only when `perc_cutoff > 0`: percentile rank of |kinase statistic| (rank / n, average ties; signed `dplyr::percent_rank()` when `rank_uka_abs = FALSE`), keep rank ≥ `perc_cutoff`;
4. then one row per UniProt ID (needed for SIGNOR).

Columns are read per dataset (PTK + STK pair) as networkGen's `prep_uka()` does: "Specificity Score" / "Kinase Statistic" in csUKA exports, "Mean Specificity Score" / "Median Kinase Statistic" in older ones; Tercen column prefixes are stripped. Checked against `uka_top()` on 13 comparisons × spec {1, 0.7} × perc {0, 0.5} × `rank_uka_abs` {TRUE, FALSE}: all 104 input sets identical (`docs/signor_pcsf_comparison/checks/04_input_filter_vs_uka_top.R`). One deliberate difference: a dataset's own columns are used even when other datasets in the same load have the other export format (networkGen would pick by the merged column set).

## Edge rule (what is drawn between two nodes)

Per direction (A → B separately from B → A), only the relations of the best tier present are drawn. Up and down in the same tier are both kept. The edges CSV holds the drawn relations only.

| Tier | Relation |
|---|---|
| 1 | direct, up/down-regulates (any `up-regulates…` / `down-regulates…` EFFECT) |
| 2 | indirect, up/down-regulates |
| 3 | direct, unknown sign (`unknown`) |
| 4 | indirect, unknown sign |
| 5 | form complex (no direction) |

In the connect reports checked so far (180388, 190-103) every tier-3+ relation is "direct, unknown sign", so splitting the old tier 3 changed no drawn edge.

"Direct" is SIGNOR's `DIRECT` field: a physical interaction, as opposed to one through unshown intermediates. It says nothing about arrow direction: every SIGNOR relation has a source and a target, and only "form complex" (binding) is effectively undirected.

## Hybrid network (implemented)

The **core** (connect) is extended with the **extra kinases**: input kinases that only the bridged network reaches. Each is attached through one **bridge**, so the network stays readable.

Built by `signor_hybrid_network()` (`R/signor_hybrid.R`), rendered by the pipeline (below).

**Input kinases:** see "Input kinases" above (`signor_input_kinases()`, the same kinases as PCSF).

1. Core network = `level=1`; bridged network = `level=2` (no self-loops). Core kinases = inputs with at least one core relation.
2. Extra kinases = inputs in the bridged network but not in the core. Extra kinases never have a relation with each other or with a core kinase (that relation would be in the core), so they always need a bridge.
3. Candidate path for extra kinase E: E → X → T or T → X → E, where X is an allowed bridge (never an input kinase) and T a network kinase. Each path edge's score is the highest `SCORE` of the relations between its two nodes in path direction, its tier the best tier among them. "Form complex" relations are used only if E has no directed path; then they count in either orientation, and the path is logged as `form complex (last resort)`.
4. Path choice, in order:
   1. a bridge already in the network (at the start of the round);
   2. higher SIGNOR score of the weaker edge;
   3. higher score of the stronger edge;
   4. better tier of the weaker edge, then of the stronger edge (on equal edge scores the edge with the worse tier counts as the weaker one);
   5. bridge name, then target name, then direction (out before in), alphabetically.
5. With a protein bridge, also add the single best non-protein bridge (e.g. a metabolite) for the same E, T, direction and path mode. If E has only non-protein paths, choose among them the same way, without a companion.
6. Rounds: each round evaluates every unattached extra kinase against the network as it stood at the start of the round; extras attached in a round become targets in the next. Stops when a round attaches none. Two extras may pick the same new bridge in the same round independently.
7. Remaining extra kinases are each joined to their best other remaining extra kinase through one bridge (same rules, "already in the network" = bridges present after the last round). Connected groups are **modules**, numbered by size. Extras without such a path are listed as unreachable and not drawn.

**Hybrid relations** = core relations + the relations behind each chosen path's two edges (in path direction) + those of the companion bridge. Other level-2 relations among the drawn nodes are *not* added, so each attached extra kinase keeps exactly one path (+ companion). Every relation comes from the level-2 response (by `SIGNOR_ID`); the edge rule then picks what is drawn.

**`tax_id` filter (default `NULL` = none):** keeps only relations whose `TAX_ID` is in the given vector (`NA` also keeps relations without one), before core, bridges and phenotypes are determined. It is applied to the level-1 and level-2 responses, which gives the same network as filtering SIGNOR itself, because a bridge path always links two input kinases. The filter is stated in the HTML summary and in `_pw_params.csv`, and added to the file names (`_tax9606_-1`). Effect sizes and when to use it: [readme](../readme.md), "SIGNOR network options".

**Weakly connected input kinases:** an input kinase that would need two or more bridges in a row is not drawn. 

**`min_edge_score` (default 0 = no threshold):** keeps only relations with at least this SIGNOR score, applied together with `tax_id` (`filter_relations()`) before core, bridges and phenotypes are determined. It therefore also applies to relations directly between input kinases. A kinase that loses its link can still be attached through a bridge that passes. The value is recorded in `_pw_params.csv`, and when above 0 also in the HTML summary and the file names (`_score0.3`). Why the default is 0: a low score often means "little studied", so a threshold mainly removes less studied kinases. Median network at spec 0.7 with a threshold of 0 / 0.3 / 0.4 / 0.5: 77 / 62 / 54 / 48 kinases, 107 / 84 / 75 / 60 nodes.

**`min_abs_statistic` (default 0 = no threshold):** keeps only input kinases with at least this |kinase statistic|. It applies to the SIGNOR network only, after the input filter shared with PCSF, so the two networks no longer start from the same kinases when it is used. Recorded in `_pw_params.csv`, and when above 0 also in the HTML summary and the file names (`_stat0.5`).

**Live filters in the HTML** (`signor_filter_controls()`): sliders for the minimum |kinase statistic| and the minimum score, and a checkbox per experimental system. Kinases below the statistic are hidden. An edge is shown while at least one of its relations passes the score and the system. Nodes left without support are hidden too: bridges and phenotypes need two shown neighbours, kinases one. It only hides, so a kinase whose path fails is not given another bridge, and the pathway statistics and relation table stay those of the full network. Kinases shown by the live filter vs a re-render (median of 13 networks at spec 0.7): score 0.3: 60 vs 62; 0.4: 49 vs 54; 0.5: 40 vs 48; human + in vitro: 66 vs 71. The largest gap in one network was 13 kinases.

**Allowed bridge types:** protein, fusion protein, complex, protein family, metabolite (`chemical`, `chemical_chebi`), RNA (`mirna`, `ncrna`, `snrna`, `trna`, `rrna`), and since plan chunk 2 `phenotype` and `pathway`.
**Excluded:** drugs (`smallmolecule`, `smallmolecule_chebi`), `antibody`, `stimulus`, and any type not in the allowed list.
**Phenotype bridges happen:** in 190-103 `Control_Sg2TLR97 vs Sg1TLR99` (spec 0.7) LATS2 is now attached as PAK1 → F-actin_assembly → LATS2 (score-first beat the earlier PAK1 → NF2 → LATS2). The PCSF comparison numbers below predate this change.
**Caveat:** SIGNOR types some drugs as `chemical` (e.g. sorafenib, anisomycin in the 190-103 level-2 response), so they pass as "metabolite" bridges. None was chosen in the example so far.

**Drawing:** compartment bands as for connect (where they come from: "Compartments" above). Input kinases are ellipses filled by Kinase Statistic, border by role (core grey, attached extra blue, module purple). Protein bridges are text only (visNetwork shape `text`, as the PCSF hidden nodes in networkPlot); complex = hexagon, protein family = rounded box, metabolite = diamond, RNA = triangle, with a legend. Each module is placed right of the main network in a dashed frame.

**Layout (all SIGNOR network HTMLs):** fixed, no physics, the same picture on every open (`signor_band_layout()` in `R/signor_connect.R`, settings in `SIGNOR_LAYOUT`).
- y = the node's compartment band. Crowded bands get several rows, 110 px apart; the number of nodes per row is chosen so the drawing is about as wide as the canvas (width / height ≈ 1.75). Rows are interleaved, so every row spans the band.
- x: start from the left-to-right order of one Kamada–Kawai layout of the whole drawn network (igraph, deterministic), then 8 barycenter sweeps (top → bottom and back) order each row by the mean x of each node's neighbours, which cuts edge crossings and edge length.
- Within a row, nodes are spaced by their label width plus a 70 px gap (about one node width), so labels never overlap.
- The 800 px canvas opens fitted to the whole network; dragging moves only the dragged node.

(Physics with y pinned to the band never settled and kept the nodes swinging; the first fixed layout, 9 nodes per row, 70 px apart, was too dense.)

**Example** (190-103 `Control_Sg2TLR97 vs Sg1TLR99`, spec ≥ 0.7): 65 inputs → 29 core, 27 extra (9 inputs not in level 2); 20 attached in round 1, 1 in round 2, no module, 6 unreachable (MAP4K3, STK26, MUSK, MYLK2, PIM3, STK25). 18 bridges: 17 proteins + 1 protein family (AKT, companion of SRC → HRAS → BRAF). 68 nodes, 124 relations, 80 edges. Every chosen path's weaker edge is tier 1 (direct up/down); none needed form complex. "Bridge already in the network" never decided a path (all but one extra attach in round 1, when no bridge is in the network yet).

## SIGNOR in the network pipeline (implemented, plan chunk 2)

The SIGNOR step is one method of the main pipeline (`run_network_pipeline()` in `R/network_pipeline.R`, called by `plot_networks.Rmd`), next to PCSF, and **outputs only the SIGNOR network**, its pathways and their heatmaps. It needs no PCSF network and has its own results folder (ADR 0011). It never calls networkGen; the pathway test and the heatmaps are networkPlot's.

```r
for (f in c("signor_connect", "signor_hybrid", "signor_input", "signor_pathways", "signor_pipeline"))
  source(file.path("R", paste0(f, ".R")))
status <- run_signor_pipeline(uka, result_path, spec_cutoff = 0.7, perc_cutoff = 0, rank_uka_abs = TRUE,
                                     min_abs_statistic = 0.5)   # filters and other arguments of run_signor_networks()
```

- **Which folders:** one per combination of `spec_cutoff` / `perc_cutoff` / `rank_uka_abs` (each can be a vector). `signor_folder_name()` puts only settings in the name that do something: `networks_signor_spec0.7`, `networks_signor_spec0.7_perc0.1_ukaabs1_tax9606_-1_score0.3_stat0.5`. `_api` and `_mouse` / `_rat` are added for a SIGNOR source or organism other than the default. `params.csv` lists all of them.
- **Which comparisons:** all comparisons in `uka`, independent of whether PCSF built a network for them.
- **Failures (R27):** a comparison with < 2 input kinases is `skipped`; with `signor_source = "api"`, one where SIGNOR can't be reached is `failed`; both are listed in the returned status table (`status` in the notebook) and the loop continues. If even the list of SIGNOR-known proteins (needed for the background) can't be fetched, the whole SIGNOR step is reported as failed. PCSF outputs are never touched.
- **Cache:** SIGNOR responses (SIGNOR pathways; with `"api"` also relations and known proteins) are cached in `tools::R_user_dir("signor", "cache")` (on Windows `%LOCALAPPDATA%/R/cache/R/signor`), never in the results tree. Delete it to re-query. A SIGNOR server error page (PHP error, returned with HTTP 200) fails the comparison and isn't cached.

```
results/<project>/networks_signor_<parameters>/     (e.g. networks_signor_spec0.7/)
  params.csv
  network/
    signor_net_<comparison>.html
    signor_net_<comparison>_nodes.csv
    signor_net_<comparison>_edges.csv
  pathways/
    signor_net_<comparison>_pathways.csv
    signor_net_<comparison>_pw_params.csv
    heatmaps/<comparison>_wrapped.png, heatmaps/pairwise_overlaps/*.png
```

Nothing else is written (ADR 0005): no raw SIGNOR responses, no xlsx, no core network on its own.

**Path length (R32):** Excel can't open a file whose full path is longer than 218 characters. The pipeline warns, naming the file, when an output path is longer, and still writes it. Long comparison names in deep project folders can hit this.

- **Nodes CSV:** `id`, `name`, `signor_type`, `role`, `compartment`, `selector_pathways` (the only pathway information in `network/`; `;`-separated: the pathways of the HTML selector the node belongs to), `kinase_statistic`, `specificity`, `degree` (drawn edges). Role is `kinase` (network kinases are not distinguished), `phenotype`, `bridge` (protein / fusion protein) or `bridge:<type>` (`metabolite`, `complex`, `protein family`, `RNA`, `phenotype`, `pathway`).
- **Edges CSV:** one row per drawn relation (edge rule): `source_id`, `source`, `target_id`, `target`, `effect`, `mechanism`, `residue`, `sequence`, `direct`, `edge_tier`, `edge_tier_label`, `score`, `tax_id`, `pmid`, `sentence`, `signor_id`.
- **Pathways CSV (R36):** the tested pathways with p < 0.1, best first: `pw_id`, `pw_name`, `category`, `n_hits`, `hits`, `pw_size_ukadb`, `p_value`, `fdr`, `in_selector`, `also_matches`.
- **Heatmaps** (`plot_signor_heatmaps()`): drawn by networkPlot from the pathways CSV (rows with `in_selector`) and the kinases of the nodes CSV (kinase statistic = colour).
- **Pathway parameters CSV (`_pw_params.csv`, R33):** `parameter`, `value`, `meaning`: the values that are the same for all pathways of a network (e.g. `n_kin_tested`, `background_size`, `n_pw_tested`), the cut-offs and selector rule applied, the pathway set with its release, which mutant/defect pathways were left out, and the SIGNOR filters. Columns, test and how to read them: [signor_pathway_enrichment.md](signor_pathway_enrichment.md).
- **HTML:** a summary line, the network (compartment bands with the fixed layout above, node fill = kinase statistic, protein bridges as text, other bridges and phenotypes by shape, click an edge for its evidence; the evidence includes the system it was observed in (tax ID); edge colours: red = up-regulates, blue = down-regulates, purple = form complex, grey = unknown sign; faintness = SIGNOR score (highest of the edge's relations; faintest at ≤ 0.2, full colour from 0.7), thickness = number of relations (`edge_look()`); a note above the network explains both with sample lines, dashed = indirect; the form-complex legend entry appears only when such an edge is drawn), a pathway selector that highlights a pathway's member nodes (kinases and bridges), and the table of drawn relations. Selecting a pathway (R31): the network kinases in the pathway are highlighted; a bridge lights up only if it has edges to ≥ 2 highlighted kinases (its own pathway membership alone doesn't light it); an edge keeps its look only if both ends are highlighted, every other edge (also from a highlighted kinase to a non-member) is light grey and thin; all other nodes are dimmed but stay visible with a light grey label. "Select pathway" restores the normal view. Clicking a node still highlights its neighbours (visNetwork's highlightNearest) and resets the pathway selector, so the two never mix. The selector is a plain `<select>` with a few lines of JS (visNetwork's `selectedBy` can only grey whole nodes and leaves edges as they are). The selector (R37) lists every tested pathway with p < 0.05 and ≥ `min_n_hits` (3) network kinases, sorted by p, each as `NN. name (hits/pathway kinases | p | FDR)`; when more than 20 pass, only those that also have FDR < 0.3. A note next to it says which rule applied and what the numbers in brackets are (reading p and FDR: [signor_pathway_enrichment.md](signor_pathway_enrichment.md), "How to read p and FDR"). If no pathway qualifies, the page says so instead ("No tested pathway has p < 0.05 and ≥ 3 network kinases; pathways with p < 0.1 are in the pathways CSV."). The page is one self-contained file; it is rendered through a throwaway Rmd in a temp folder (pandoc's direct inlining of a hand-made page broke the network JSON).
- **Naming:** outputs say "SIGNOR network"; "hybrid" (development name) appears in no output name or text.

### Phenotype terminals

Phenotypes of the bridged network with relations to ≥ 2 network kinases (either direction) are added as end nodes with those relations (edge rule applies). While more than 10 qualify, the minimum rises by 1 (3, 4, …); the legend shows the minimum used. They are drawn as stars in their own "Phenotypes" band (compartment `phenotype`: the website gives compartments for molecules only). A phenotype that is already in the network as a bridge keeps role `bridge:phenotype` and is not counted again. Expect few: SIGNOR links phenotypes mostly to downstream effectors, not to kinases.

### Pathway enrichment

Method, columns and how to read the results: **[signor_pathway_enrichment.md](signor_pathway_enrichment.md)** (introduction for users, details for bioinformaticians). Decision records: ADR 0006 (test, background), ADR 0007 (Reactome v2 default, cut-offs). In short:

- SIGNOR has no enrichment API (its web tool is KEGG-only, ≤ 50 genes), so we run our own over-representation test: one-sided Fisher / hypergeometric, `phyper(k - 1, K, N - K, n, lower.tail = FALSE)`, Benjamini–Hochberg over the tested pathways. Only the network's kinases are tested; bridges and phenotypes are not counted.
- **The test is networkPlot's** (`enrich_network()`, also used for PCSF networks; ADR 0009). `R/signor_pathways.R` adds what is SIGNOR's: the background, SIGNOR's own pathways as an alternative set, and the selector texts of the page.
- **Pathway set (R34):** one per run. Default **Reactome v2** (bundled in networkPlot): Reactome cut at a curated depth per category, 706 pathways; built offline by `tools/build_reactome_pathway_table.R`, which writes into networkPlot's `inst/extdata` (Reactome release 97, downloaded 2026-10-22; depth table in `reactome_v2_pathway_table_info.txt` there). Alternative: SIGNOR's own pathways, `pathway_table = signor_pathway_table()`.
- **Pathways with mutant/defect or infection (R40–R42):** Reactome pathways flagged `is_in_disease`. By default (`include_disease = "specific"`), a mutant/defect pathway is dropped before testing when all its kinases are in its Reactome normal counterpart (it can only duplicate the normal pathway; kinase data say nothing about mutations); one with a kinase of its own, and pathways without a normal counterpart (infections), stay. `"all"` keeps all, `"none"` drops all. Tables without the flag (SIGNOR pathways) are used unfiltered. `_pw_params.csv` records the value. Rule and reasoning: [signor_pathway_enrichment.md](signor_pathway_enrichment.md), "Pathways with mutant/defect or infection".
- **Background (R35):** UKAdb kinases ∩ kinases SIGNOR knows (`getUniprotIDs.php`) ∩ members of a tested pathway: 311 for Reactome v2 (307 with `include_disease = "none"`), 120 for SIGNOR pathways.
- **Tested:** pathways with ≥ `min_pw_kin` (3) background kinases: 130 of Reactome v2 by default (147 with `"all"`, 119 with `"none"`), 80 of 155 SIGNOR pathways.
- **Cut-offs (R36, R37; fixed in `R/signor_pathways.R`):** pathways CSV p < 0.1; HTML selector and nodes CSV p < 0.05 and ≥ `min_n_hits` (3) network kinases, and when more than 20 pass that, also FDR < 0.3. Of several such pathways with the same hits only the smallest p is in the selector.
- **Parameters / defaults** (`run_signor_networks()` / `run_signor_pipeline()`):
  - `pathway_table` (`pathway_id`, `pathway_name`, `uniprot`), default `networkPlot::reactome_v2_pathway_table()`;
  - `signor_ids`, default `signor_uniprot_ids()`: the proteins SIGNOR knows; 415 of the 449 UKAdb 0.6.0 kinases (`networkPlot::ukadb_kinases()`) are among them;
  - `min_pw_kin` 3, `min_n_hits` 3;
  - `include_disease`, default `"specific"` (in `params` of `plot_networks.Rmd`).
- **Why Reactome v2:** on the 26 networks of `hybrid_vs_pcsf.R` (`docs/signor_pcsf_comparison/checks/09_pathway_db_compare_26.R`), SIGNOR pathways gave a median of 0 pathways at FDR < 0.3 and covered 12% of network kinases; Reactome v2 gave a median of 13 pathways at FDR < 0.3 (21 of 26 networks with at least one) and covered 57%. Checks 06–08 compare Reactome cut by hierarchy height, the depth cuts v1/v2, and the review set.
- **Earlier scan with SIGNOR pathways** (before chunk 3; `docs/signor_pcsf_comparison/checks/05_pathway_enrichment_scan.R`): over all 16 projects in `uka/` with UKA_PTK/STK exports (Heumen excluded), 56 comparisons × spec 1 / 0.7 = 112 networks, 100 had a pathway with p < 0.05 and ≥ 3 network kinases and 10 a pathway with FDR < 0.05, mostly small pathways whose few kinases were all hit (e.g. "Glucocorticoid receptor Signaling", 4 kinases). Background then: UKAdb ∩ any SIGNOR pathway (124).

### Example: 190-103, spec ≥ 0.7, `plot_networks.Rmd` defaults

Fresh PCSF + SIGNOR run (the test output itself is no longer kept; a real run writes into `results/<project>/networks_signor_spec0.7/`). Pathway set Reactome v2 with the default mutant/defect rule: 130 pathways tested, background 311 kinases.

| Comparison | inputs | network kinases | bridges | phenotypes | drawn relations | selector pathways (FDR < 0.05) |
|---|---|---|---|---|---|---|
| `Control_Sg2TLR97 vs Sg1TLR99` | 65 | 50 | 18 (16 protein, 1 protein family, 1 phenotype) | 0 | 124 | 3 (0) |
| `T1t30m_Sg2TLR97 vs Sg1TLR99` | 79 | 64 | 21 (18 protein, 2 protein family, 1 complex) | 0 | 191 | 10 (0) |
| `T2t2h_Sg2TLR97 vs Sg1TLR99` | 86 | 64 | 16 (protein) | 1 (Glycolysis, ≥ 2 kinases) | 111 | 2 (0) |

## SIGNOR vs PCSF comparison (`docs/signor_pcsf_comparison/`)

**The folder is not in the repository** (git-ignored, because the files contain client project names and results); it exists only on the developer's computer.

Transient analyses, run from the repo root with R 4.3.0. Summary CSVs and PNGs are in `docs/signor_pcsf_comparison/output/`. Working data (networks, caches, downloaded Reactome files) is in `docs/signor_pcsf_comparison/work/` (needed only to re-run the scripts). Check 08 can't be re-run as is: it compared against the full test render of October 2026, which is no longer kept.

| Script | Question | Output (`output/`) |
|---|---|---|
| `checks/01_connect_on_pcsf_kinases.R` | How many kinases of 20 existing PCSF networks does SIGNOR connect keep? | `signor_vs_pcsf_node_overlap_20.*` |
| `checks/02_connect_on_uka_inputs.R` | Does connect on the UKA inputs (spec ≥ 1) keep more, and how does it overlap PCSF? Needs check 1's CSV. | `signor_pcsf_vs_uka_inputs_20.*` |
| `checks/03_spec_thresholds_phosphosignor.R` | spec ≥ 1 vs ≥ 0.7, SIGNOR vs PhosphoSIGNOR (13 comparisons, no Heumen) | `signor_phospho_spec_scenarios_13.*` |
| `checks/04_input_filter_vs_uka_top.R` | Does the SIGNOR input filter select the same kinases as networkGen `uka_top()`? (13 comparisons × spec × perc × rank_uka_abs; all 104 identical) | `input_filter_vs_uka_top.csv` |
| `checks/05_pathway_enrichment_scan.R` | Which UKA comparisons get a significant SIGNOR pathway? (every project in `uka/` with UKA_PTK/STK exports, Heumen excluded; spec 1 and 0.7) | `signor_pathway_scan.csv`, `signor_pathway_scan_significant.csv` |
| `checks/06_reactome_collapse_levels.R` | Reactome collapsed by hierarchy height (levels 0–5): pathways tested, sizes, hits needed, real vs random signal | `reactome_levels*.csv`, `reactome_level1_tested_pathways.csv` |
| `checks/07_reactome_depth_cut.R` | Reactome cut at a curated depth per top-level category (v1, v2) vs level 1; writes the v2 pathway table to `docs/signor_pcsf_comparison/work/reactome/` | `reactome_depth_cut_*.csv` |
| `checks/08_pathway_db_compare_review_set.R` | SIGNOR pathways vs Reactome v2 on the 3 review networks (renders into `docs/signor_pcsf_comparison/work/pathway_db_compare/`) | `pathway_db_compare_review_set.csv` |
| `checks/09_pathway_db_compare_26.R` | SIGNOR pathways vs Reactome v2 on 26 networks (p < 0.05, FDR < 0.3 / 0.05, kinases covered); why axon guidance / Rho dominate genome-background tests | `pathway_db_compare_26*.csv` |
| `checks/10_network_first_vs_uka_signor.R` | Pathways from the SIGNOR network kinases vs directly from the UKA input kinases (13 comparisons) | `network_first_vs_uka_signor.csv` |
| `hybrid_vs_pcsf.R` | Hybrid vs rebuilt PCSF, 13 comparisons × spec {1, 0.7}, plus 5 example pairs | `hybrid_vs_pcsf.*`; examples in `docs/signor_pcsf_comparison/work/example_networks/` |

### Connect checks (checks 1–3)

- **connect keeps about half of the input kinases:** median 45% at specificity ≥ 1 and 50% at ≥ 0.7, over 13 comparisons. Lowering the threshold to 0.7 roughly doubles both inputs and kept kinases.
- **Losing half is not caused by PCSF:** connect on the raw UKA inputs keeps about as many kinases as connect on the PCSF kinases (median 49% vs 55%).
- **The connect network sits almost inside PCSF:** 92% of its kinases are in the PCSF network, but it covers only about 44% of the PCSF kinases.
- **PhosphoSIGNOR adds nothing:** it is a phosphorylation-only subset of SIGNOR, with no extra kinases and fewer kept. Not used.

### Hybrid network vs PCSF (`hybrid_vs_pcsf.R`)

13 comparisons (6 projects) × specificity {1, 0.7}. PCSF was rebuilt with the current networkGen and the `plot_networks.Rmd` defaults (perc_cutoff 0, rank by |statistic|, b 1, w 2, STRING 12.5), plus `seed = 1`. PCSF adds random noise to edge costs, so without a seed every rebuild differs. The rebuilt networks are in `docs/signor_pcsf_comparison/work/pcsf/<project>/`; all 26 builds succeeded.

| Median over 13 comparisons | spec ≥ 1 | spec ≥ 0.7 |
|---|---|---|
| input kinases | 53 | 95 |
| kinases in hybrid / in PCSF / in both | 41 / 39 / 34 | 77 / 63 / 56 |
| core / extra / attached extra kinases | 23 / 25 / 19 | 46 / 35 / 27 |
| unreachable extra kinases | 5 | 8 |
| bridges / PCSF hidden nodes | 17 / 4 | 24 / 7 |
| nodes hybrid / PCSF | 60 / 44 | 104 / 69 |
| % inputs kept: hybrid / PCSF | 80% / 63% | 80% / 71% |
| % hybrid kinases in PCSF | 74% | 78% |
| % PCSF kinases in hybrid | 90% | 89% |

- **The hybrid keeps more inputs than PCSF** (80% vs 63–71%) and contains ~90% of the PCSF kinases; about a quarter of its kinases are not in PCSF.
- **The hybrid is larger:** median 104 vs 69 nodes at 0.7, because it needs one bridge per attached extra kinase (24 bridges vs 7 hidden nodes).
- **Bridges and PCSF hidden nodes are different molecules:** 3 of 495 bridges are also PCSF hidden nodes (all in Mangoni `4DSN_Epi vs Control`, 0.7).
- **Score-first path choice rarely picks weak evidence:** of 569 chosen paths, the weaker edge is tier 1 in 517 (91%), tier 2 in 29 (5%), tier 3 (direct, unknown sign) in 23 (4%); no tier 4/5 and no form-complex path.
- **No modules, few rounds:** no comparison formed a module; 165 extra kinases (median 5 / 8) stay unreachable. 17 of 26 networks finish in one round, 8 need two, 1 needs three (190-103 at spec ≥ 1).
- **Bridge types:** 457 proteins, 23 protein families, 15 complexes; no metabolite or RNA was ever chosen, so the "drugs typed as `chemical`" caveat has not mattered so far.

### Review networks (`review/`, git-ignored)

The networks looked at after each change of the SIGNOR pipeline: 4 comparisons of 3 projects in `review/networks_signor_spec0.7/`, rendered by `tools/render_signor_review.R` (add a row to its `REVIEW` table for more). `results/` holds client networks only.

### Example networks of October 2026

The files of this test render are no longer kept; the table records its results.

Each project folder holds the rebuilt PCSF files (`nodes_` / `edges_` / … CSVs, PCSF HTMLs in `Network_html/` without enrichment) next to `causal_networks/` (the folder layout before ADR 0011) for the whole UKA dataset of the project, so PCSF and SIGNOR can be opened side by side. Mangoni has spec 0.7 and spec 1 (`params_spec0.7.csv`, `params_spec1.csv`). Longest output path: 217 characters. Pathway columns: Reactome v2 with the default mutant/defect rule (full re-render after plan step S24); selector = p < 0.05 and ≥ 3 network kinases, cut to FDR < 0.3 where more than 20 pass (rule column).

| Project | Comparison | spec | Selector pathways (rule) | Pathways CSV rows (p < 0.1) | Top selector pathway (hits/pathway kinases, p, FDR) |
|---|---|---|---|---|---|
| 190-103_Blanco-Liebler-Pr1 | `Control_Sg2TLR97 vs Sg1TLR99` | 0.7 | 3 (p < 0.05) | 7 | Signaling by Rho GTPases (13/45, 0.0032, 0.41) |
| 190-147_TaylorPK_Pr01Ox | `iPS_G2m vs D2wt` | 0.7 | 2 (p < 0.05) | 4 | MAPK1/MAPK3 signaling (10/41, 0.032, 1) |
| 190134_Kroemer | `Sgroup1_T1 vs Control` | 0.7 | 19 (p < 0.05) | 32 | Platelet activation, signaling and aggregation (11/23, 3.5e-04, 0.046) |
| 190143Conlon_Orla | `HMC3_T1Dato-DXd vs Control` | 0.7 | 16 (p < 0.05) | 27 | Interferon Signaling (12/19, 1.8e-04, 0.023) |
| Mangoni | `2D_Epi vs Control` | 0.7 | 15 (p < 0.05) | 22 | Cellular Senescence (12/26, 0.0014, 0.18) |
| Mangoni | `3SN_Epi vs Control` | 1 | 18 (p < 0.05) | 31 | Cellular Senescence (9/26, 5.0e-04, 0.043) |
| 190117_PERKs | `LNCaP_T3SD vs T2D` | 0.7 | 0 (p < 0.05) | 3 | none |
| Blanco_MA_Pr01 | `Sg1TLR99_T1t30m vs Control` | 0.7 | 16 (p < 0.05) | 25 | Cellular Senescence (13/26, 5.2e-04, 0.068) |
| 190-136_Calvanese-CP-Pr01 | `HSC_2DMSO vs 1Fresh` | 1 | 15 (p < 0.05) | 25 | Toll-like Receptor Cascades (11/35, 6.9e-06, 9.0e-04) |
| 260824_TAYLOR_JM_Pr05 NK | `2NkTa_KO2B vs Control` | 1 | 23 (p + FDR < 0.3) | 41 | Leishmania infection (9/22, 3.3e-05, 0.0035) |
