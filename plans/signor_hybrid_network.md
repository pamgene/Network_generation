# SIGNOR hybrid network

**Status:** finished; this is the method the SIGNOR networks use. What follows is in `plans/signor_local_network.md`. Where this plan calls the API, relations now come from the SIGNOR snapshot by default (ADR 0010).

**Output folders changed on 2026-12-16 (ADR 0011):** where this plan says `<parameter folder>/causal_networks/`, read `networks_signor_<parameters>/` with `network/` and `pathways/`.

## 1. Goal

Build a directed, literature-curated kinase network from UKA results that is easier to interpret than the PCSF/STRING network. It starts from SIGNOR's **core network** (connect) and adds the input kinases that only SIGNOR's **bridged network** reaches, each through at most one **bridge**. Then measure, at specificity ≥ 1 and ≥ 0.7, how the **hybrid network** compares with PCSF on the same UKA inputs. That comparison decides whether the SIGNOR network should complement PCSF or replace it.

## 2. Key decisions

- **No local copy of SIGNOR's algorithms.** Every node and relation comes from two SIGNOR API calls per input set: `connect` level 1 (core) and level 2 ("add bridge proteins"). Only the selection logic is ours.
- **Hybrid = core + extra kinases attached through one bridge each**, repeated in rounds. Extra kinases that never reach the network form separate **modules**.
- **Path choice: score first, then evidence tier.** SIGNOR score of the path's weaker edge first; tiers only break ties. Reason: it isn't clear whether "indirect up/down" beats "direct, unknown sign". To be revisited after looking at the example networks.
- **Bridges may be molecules but not drugs or abstract concepts.** Allowed: proteins, complexes, protein families, metabolites, RNAs. Excluded: small-molecule drugs, antibodies, phenotypes, stimuli, pathways.
- **PCSF networks are generated anew for the comparison:** the current networkGen package (unchanged) is run again on the same UKA inputs at both thresholds with the `plot_networks.Rmd` defaults, instead of reusing old network CSVs. Those come from mixed algorithm versions and are mostly spec 0.7 only. *(Confirmed at S4.)*
- **SIGNOR pipeline is independent of networkGen** (chunk 2). It may later be used for client projects without networkGen. It receives the same input-filtering parameters as PCSF (`spec_cutoff`, `perc_cutoff`, `rank_uka_abs`) and filters the UKA data itself, mirroring networkGen's `uka_top()`. It never calls networkGen.
- **Phenotypes as terminals:** SIGNOR phenotypes linked to ≥ 2 network kinases are added as end nodes, taken from the bridged network (`level=2`). To avoid crowding, the minimum rises (3, 4, …) until at most 10 remain. Expect few: in the 190-103 example only 1 phenotype has ≥ 2 kinase links, in `level=2` and in `level=3` ("all") alike, and none among the 554 phenotype relations of SIGNOR's pathways. SIGNOR links phenotypes mostly to downstream effectors (e.g. transcription factors), not to kinases. Reaching phenotypes through multi-step paths may be explored later.
- **Pathway enrichment, computed by us on a pathway-to-node table given as a parameter:** SIGNOR has no enrichment API; its web tool is KEGG-only and capped at 50 genes. Version 1's default table is built from SIGNOR's own curated pathways (documented `getPathwayData.php` API): one row per pathway–protein pair, taken from the proteins in the pathway's relations. A better pathway set will replace it later. No networkPlot or Enrichr. As with PCSF, enriched pathways can be selected in the HTML to highlight their member nodes.
- **Version 1 uses SIGNOR's own pathways only** (the default `pathway_table`).
- **Pathways with mutant/defect or infection (chunk 4, ADR 0008):** a Reactome mutant/defect pathway is left out of the enrichment when all its kinases are in its normal counterpart (it can only duplicate it; kinase data say nothing about mutations); with a kinase of its own, or without a normal counterpart (infections), it stays.
- **FDR is reported, not used as a filter** (decided 2026-10-21). Only pathways with ≥ 3 background kinases are tested. The HTML lists every tested pathway with p < 0.05 and ≥ `min_n_hits` network kinases, with p-value and FDR shown. Why FDR is too strict here: see "Why FDR is too strict for SIGNOR pathways" below.
- **Enrichment background = UKAdb kinases restricted to the pathway table:** the kinases the chip could have detected, which removes the kinase bias of a genome-wide background. With SIGNOR pathways that is 124 of the 449 UKAdb 0.6.0 kinases (28%). Only the network's kinases are tested; bridges are shown as pathway members but not counted.
- **Test: one-sided Fisher (classic ORA) + Benjamini–Hochberg, over the pathways with ≥ 3 background kinases; `min_n_hits` (3) for listing.** Pathways with fewer than 3 background kinases can never reach 3 hits, so testing them would only make the correction harsher; they are listed as "not tested". The restricted background already makes it strict. EASE (DAVID's Fisher with overlap − 1) was rejected, see section 6.
  - **Why FDR is too strict for SIGNOR pathways:**
    - **Few testable kinases per pathway.** Only 124 of the ~1,200 proteins in SIGNOR pathways are chip-detectable kinases (the background), and a typical pathway holds a median of 4 of them.
    - **Even a perfect hit is a weak p-value.** If all 4 are in the network, raw p is only about 0.001–0.01.
    - **The correction needs much more.** With ~80 pathways tested, BH needs roughly p < 0.0006 for the best pathway to reach FDR < 0.05.
    - **Chance overlaps are large.** The network itself holds 10–34% of the background kinases.
    - **Result:** in the 26 comparison networks, 25 had pathways with raw p < 0.05 and ≥ 3 hits, often recurring across projects (e.g. 4/4 or 6/7 kinases), but only 1–2 passed FDR < 0.05. In the scan of all UKA comparisons, 8 of 112 did.
    - **Consequence:** an FDR gate would hide most of the signal, so FDR is shown alongside hits and p-value for the user to judge, not used to remove pathways.
  - **Computation:** base R `phyper(k - 1, K, N - K, n, lower.tail = FALSE)`, then `p.adjust(p, method = "BH")`. This is the same hypergeometric over-representation p-value that clusterProfiler's `enricher()` computes for custom gene sets. Here k = network kinases in the pathway, K = background kinases in the pathway, N = background size, n = network kinases in the background.
  - **References:**
    - Hypergeometric / Fisher ORA as the standard enrichment test: Huang et al. 2009, *Nucleic Acids Res* ([PMID 19033363](https://pubmed.ncbi.nlm.nih.gov/19033363/)); Khatri et al. 2012, *PLoS Comput Biol* ([PMID 22383865](https://pubmed.ncbi.nlm.nih.gov/22383865/)).
    - The same calculation in clusterProfiler: Yu et al. 2012, *OMICS* ([PMID 22455463](https://pubmed.ncbi.nlm.nih.gov/22455463/)). In current clusterProfiler, `enricher()` ([R/enricher.R#L20](https://github.com/YuLab-SMU/clusterProfiler/blob/bec51e53d2fddc753d9c6a755549bc486dc0232f/R/enricher.R#L20)) calls `enrichit::ora_gson()` ([L33](https://github.com/YuLab-SMU/clusterProfiler/blob/bec51e53d2fddc753d9c6a755549bc486dc0232f/R/enricher.R#L33)). Its p-value is `R::phyper(count - 1, m, N - m, k, lower_tail = 0, log = 0)` ([enrichit src/enrichit.cpp#L103](https://github.com/YuLab-SMU/enrichit/blob/c495679bf408496df753d7c6e94164b524418f57/src/enrichit.cpp#L103)), followed by `p.adjust(pvalue, method = pAdjustMethod)` with default BH ([enrichit R/ora_gson.R#L177](https://github.com/YuLab-SMU/enrichit/blob/c495679bf408496df753d7c6e94164b524418f57/R/ora_gson.R#L177)). That is the same formula as ours.
    - Background = what could have been detected: Wijesooriya et al. 2022, *PLoS Comput Biol* ([PMID 35263338](https://pubmed.ncbi.nlm.nih.gov/35263338/)).
    - BH correction: Benjamini & Hochberg 1995, *J R Stat Soc B* 57:289–300 ([doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x); not indexed in PubMed).
- **Bias to note for SIGNOR pathways:** the network is built from SIGNOR relations, and SIGNOR pathways are built from those same relations, so densely curated pathways have a built-in advantage.

### Roadmap (after chunk 2)
1. **Version 1:** SIGNOR network with pathway enrichment (chunk 2).
2. **Best pathway dataset (chunk 3, decided 2026-10-22):** Reactome, collapsed with a curated depth per top-level category ("Reactome v2", 147 tested pathways, background 311 kinases), becomes the default. SIGNOR pathways stay available through the pathway-table parameter. Evidence (26 networks, check 09):
   - median 13 pathways at FDR < 0.3 per network vs 0 for SIGNOR pathways;
   - 21 / 26 networks with ≥ 1 such pathway vs 8 / 26;
   - 57% of network kinases inside a listed pathway vs 12%.
   SignaLink was checked and rejected (section 6).
3. **Pathway categorisation (next step after chunk 4):** use `parent_category` from the Reactome annotation table (R39) to group pathways in the outputs. Chunk 4 only stores the column; nothing uses it yet.
4. **Topology-based pathway analysis:** add a method that uses pathway wiring (e.g. SPIA-like), alongside ORA.
- **The pipeline outputs only the hybrid network:** one HTML and one nodes CSV + one edges CSV per comparison, inside the PCSF parameter folder (`causal_networks/`). No raw SIGNOR responses, no xlsx, no connect network.
- **Exploratory comparison, not part of the client pipeline:** the code lives in `docs/signor_pcsf_comparison/` and is rerunnable from the repo root, (with the earlier connect checks in `checks/`), summary CSV/PNG in `docs/signor_pcsf_comparison/output/`; networks, caches and examples in `docs/signor_pcsf_comparison/work/` (git-ignored). Network building lives in `R/signor_hybrid.R`.

### Terms

The project glossary is [CONTEXT.md](../CONTEXT.md). The table below is the plan's working shorthand. Where they differ, CONTEXT.md wins; e.g. outputs and docs for users say "SIGNOR network", not "hybrid network".

| Term | Meaning |
|---|---|
| input kinases | PTK + STK kinases of one `Sgroup_contrast` passing the input filter (chunk 1: Specificity Score ≥ threshold; chunk 2: R20), de-duplicated by UniProt ID |
| input filter | the UKA filtering parameters shared with PCSF: `spec_cutoff`, `perc_cutoff`, `rank_uka_abs` |
| parameter folder | the PCSF output folder of one parameter combination, e.g. `results/<project>/spec0.7_string_12.5_ukaabs1_b1_w2/` (name set by networkGen) |
| core network | SIGNOR `connect` (level 1): relations among input kinases |
| bridged network | SIGNOR "add bridge proteins" (level 2) |
| extra kinase | input kinase present in the bridged network but not in the core network |
| bridge | non-input node of the bridged network that lies on a path extra kinase – bridge – network kinase |
| network kinase | input kinase already in the hybrid network: a core kinase, or an extra kinase attached in an earlier round |
| module | extra kinases joined to each other through bridges but not to the hybrid network |
| edge tier | evidence class of one relation (table below) |

| Edge tier | Relation |
|---|---|
| 1 | direct, up/down-regulates |
| 2 | indirect, up/down-regulates |
| 3 | direct, unknown sign |
| 4 | indirect, unknown sign |
| 5 | form complex (no direction) |

## 3. Requirements

**Input and source networks**
- R1: The `HybridBuilder` shall use as input the input kinases of one UKA comparison at one specificity threshold.
- R2: The `HybridBuilder` shall take the core network from SIGNOR `getData.php?type=connect&level=1` and the bridged network from `level=2`, with self-loops removed from both.
- R3: The `HybridBuilder` shall only contain SIGNOR relations that are present in the bridged-network response (by `SIGNOR_ID`).

**Bridges and paths**
- R4: The `HybridBuilder` shall accept as bridges only SIGNOR entity types `protein`, `fusion protein`, `complex`, `proteinfamily`, `chemical`, `chemical_chebi`, `mirna`, `ncrna`, `snrna`, `trna`, `rrna`, `phenotype`, `pathway`. It shall never use `smallmolecule`, `smallmolecule_chebi`, `antibody` or `stimulus`. *(Phenotype and pathway added in chunk 2. In practice phenotypes are rarely bridges, since their links almost always point into them, and pathways don't occur as relation nodes.)*
- R5: A candidate path for an extra kinase E shall be E → X → T or T → X → E, with X an allowed bridge and T a network kinase.
- R6: If an extra kinase has no directed candidate path, then the `HybridBuilder` shall accept paths containing a `form complex` edge as a last resort.
- R7: Two nodes can be linked by several SIGNOR relations (e.g. E → X curated from 3 papers with scores 0.2, 0.35, 0.4). Each edge of a path shall be summarised from its own relations only: score = the highest `SCORE` among them (0.4 here), tier = the best tier among them. Values are never copied between the two edges of a path.

**Path selection, per extra kinase**
- R8: The `HybridBuilder` shall choose among candidate paths in this order:
  1. a bridge that is already in the network;
  2. higher score of the weaker edge (the lower of the path's two edge scores);
  3. if tied: higher score of the stronger edge (the other one);
  4. if still tied: better tier of the weaker edge;
  5. if still tied: better tier of the stronger edge;
  6. alphabetical bridge name.
- R9: When the chosen path has a protein bridge, the `HybridBuilder` shall also add the best-ranked (R8) non-protein bridge that connects the same E and T coherently, if one exists, and only that one.
- R10: While an extra kinase has only non-protein candidate paths, the `HybridBuilder` shall choose among them by R8.

**Rounds and modules**
- R11: The `HybridBuilder` shall attach extra kinases in rounds. Each round evaluates every unattached extra kinase against the network as it stood at the start of the round. It stops when a round attaches none.
- R12: After the last round, the `HybridBuilder` shall join each remaining extra kinase to its best-ranked (R5–R10) other remaining extra kinase through one bridge, forming modules. Extra kinases without such a path stay out of the network and are listed.

**Display and output**
- R13: Between two drawn nodes, the hybrid network shall draw only the relations of the best edge tier present (per direction). All non-self-loop relations stay in the `relations` sheet, flagged `in_network`.
- R14: The network HTML shall colour input kinases by Kinase Statistic. It shall draw protein bridges as text only (as hidden nodes in the PCSF plots), and other bridge types with distinct shapes and a legend: complex = hexagon, protein family = rounded box, metabolite = diamond, RNA = triangle. Modules shall be visibly separate.
- R15: The `nodes` sheet shall give each node a role (core / attached extra + round / module / bridge) and, for attached extras, the chosen path.

**Comparison with PCSF** (transient, `docs/signor_pcsf_comparison/`)
- R16: For the 13 UKA comparisons × thresholds {1, 0.7}, the analysis shall build a PCSF network with the current networkGen from the same input kinases, and the hybrid network.
- R17: The analysis shall write `docs/signor_pcsf_comparison/output/hybrid_vs_pcsf.csv` (per comparison and threshold: inputs, kinases kept by hybrid and PCSF, shared kinases, bridges, PCSF hidden nodes, bridges that are PCSF hidden nodes, rounds, modules). It shall also write a faceted histogram `hybrid_vs_pcsf.png`: rows = threshold; panels = % inputs kept by hybrid, % inputs kept by PCSF, % hybrid kinases in PCSF, % PCSF kinases in hybrid.
- R18: The analysis shall write 5 example comparisons at spec ≥ 0.7, hybrid HTML and PCSF HTML each, to `docs/signor_pcsf_comparison/work/example_networks/`.

**Documentation**
- R19: `docs/signor_networks.md` shall describe the current SIGNOR network methods, rules and outputs, and be updated in the same change as any rule or output change.

**Chunk 2: SIGNOR in the network pipeline**
- R20: The `SignorPipeline` shall select the input kinases of a comparison with its own filter, mirroring networkGen `uka_top()`:
  1. keep rows with Specificity Score ≥ `spec_cutoff`;
  2. drop rows without a Kinase Statistic and de-duplicate by kinase;
  3. only when `perc_cutoff > 0`: percentile-rank by |Kinase Statistic| (by the signed statistic when `rank_uka_abs = FALSE`) and keep rows with rank ≥ `perc_cutoff`. With `perc_cutoff = 0` no ranking is done, and `rank_uka_abs` has no effect.
  It reads the UKA columns the way networkGen does, older and newer export column names alike.
- R21: The `SignorPipeline` shall not call or depend on networkGen or networkPlot functions.
- R22: When `plot_networks.Rmd` runs, the `SignorPipeline` shall run as a separate step after the PCSF build. It shall use the same input-filter parameters and write into each built parameter folder.
- R23: For each comparison, the `SignorPipeline` shall write only the hybrid network:
  - `<parameter folder>/causal_networks/network_html_signor/signor_net_<comparison>_spec<x>.html`
  - `<parameter folder>/causal_networks/network_csvs_signor/signor_net_<comparison>_spec<x>_nodes.csv`
  - `<parameter folder>/causal_networks/network_csvs_signor/signor_net_<comparison>_spec<x>_edges.csv`

  The word "hybrid" (development name) shall not appear in any output name or text.
- R24: The `SignorPipeline` shall write no other files into the results tree than R23, the pathway CSV (R30) and the enrichment parameters CSV (R33): no raw SIGNOR responses, no xlsx, no connect network, no cache.
- R25: The nodes CSV shall hold per node: id, name, SIGNOR type, role, compartment, the selector pathways (R31) it belongs to, and UKA Kinase Statistic / Specificity Score for kinases. Role does not distinguish kinases from each other. It is `kinase`, `phenotype` or `bridge`, and for a non-protein bridge `bridge:<type>` (`bridge:metabolite`, `bridge:complex`, `bridge:protein family`, `bridge:RNA`, `bridge:phenotype`, `bridge:pathway`).
- R26: The edges CSV shall hold one row per drawn SIGNOR relation (R13), with everything the HTML shows when an edge is clicked: source, target, effect, mechanism, residue, sequence, direct, edge tier, SIGNOR score, PMID, supporting sentence, SIGNOR_ID.
- R28: The `SignorPipeline` shall add, from the bridged-network response, every phenotype that has relations with ≥ `min_kinases_per_phenotype` kinases of the final network (start 2), with those relations (edge rule R13). While more than `max_phenotypes` (default 10) phenotypes qualify, it shall raise the minimum by 1. The minimum used shall be shown in the HTML legend. Phenotypes are drawn with their own shape and have role `phenotype` in the nodes CSV.
- R29: The `SignorPipeline` shall take a `pathway_table` parameter (columns `pathway_id`, `pathway_name`, `uniprot`, one row per pathway–protein pair) and a `kinase_universe` parameter (UniProt IDs of the kinases the chip can detect).
  - **Default `pathway_table`:** built from the SIGNOR pathways (`getPathwayData.php?description&relations`), protein and fusion-protein members only; cached outside the results tree.
  - **Default `kinase_universe`:** the UKAdb 0.6.0 kinase table, copied into the repo as `data/ukadb_0.6.0_kinases.csv`.
  - **The test:** for each pathway, are the network's kinases over-represented? Background = `kinase_universe` ∩ proteins in `pathway_table`. Method: one-sided Fisher (hypergeometric) with Benjamini–Hochberg correction, applied only to the pathways with ≥ 3 background kinases (`min_pathway_kinases`, default 3).
- R30: The `SignorPipeline` shall write `network_csvs_signor/signor_net_<comparison>_spec<x>_pathways.csv`. It holds only tested pathways (≥ 3 background kinases) with p < 0.05, sorted by p, and has no `tested`/status or `in_selector` column. FDR is computed over all tested pathways before this row filter. Columns, in Fisher-test terms:

| Column | Meaning | Test symbol |
|---|---|---|
| `pw_id`, `pw_name` | the pathway | |
| `n_hits`, `hits` | network kinases in the pathway: count and names | k |
| `pw_size_ukadb` | the pathway's kinases that are in UKAdb, i.e. that UKA can predict | K |
| `p_value`, `fdr` | one-sided Fisher p, BH over the tested pathways | |

Values that are the same for every pathway of a network are not repeated per row. They go into R33.
- R33: The `SignorPipeline` shall write `network_csvs_signor/signor_net_<comparison>_spec<x>_pw_params.csv` with columns `parameter`, `value`, `meaning`, holding:
  - `n_net_kin_in_any_pw` (n): network kinases in at least one pathway;
  - `n_kin_in_any_pw` (N): UKAdb kinases in at least one pathway, the background;
  - `n_pw_tested`: pathways with ≥ `min_pw_kin` UKAdb kinases;
  - `min_pw_kin` (3), `min_n_hits` (3);
  - `test` (one-sided Fisher / hypergeometric) and `correction` (Benjamini–Hochberg over the tested pathways);
  - `pathway_set` (source and download date).

User-facing explanation: `docs/signor_pathway_enrichment.md` (basics first, test details second).
- R31: The network HTML shall offer a pathway selector listing every tested pathway with p < 0.05 and ≥ `min_n_hits` network kinases (the same `min_n_hits` parameter as for PCSF), sorted by p-value, each showing hits / background kinases, p-value and FDR. There is no FDR filter; p < 0.05 is the same cut as in the pathways CSV. Selecting a pathway does three things:
  - **Highlights** the network kinases that are in the pathway.
  - **Lights up a bridge** only if it lies between two highlighted kinases, i.e. it has edges to ≥ 2 of them. Pathway membership of a bridge alone does not light it.
  - **Keeps an edge at full strength** only when both its ends are highlighted (kinase–kinase, or kinase–bridge for a lit bridge). Every other edge, including those from a highlighted kinase to a non-member, is dimmed out, so no full-strength edge leads out of the pathway.
  All other nodes are dimmed but stay visible, and deselecting restores the normal view. A short note next to the selector says that FDR is shown but not used as a filter, and why.
- R32: If an output file's full path exceeds 218 characters (Excel can't open longer paths), the `SignorPipeline` shall warn and name the file. It still writes the file.
- R27: If SIGNOR cannot be reached or a comparison has fewer than 2 input kinases, the `SignorPipeline` shall report it per comparison and continue with the next one, without failing the PCSF results.

**Chunk 3: Reactome v2 as the default pathway set** (decided 2026-10-22; supersedes the SIGNOR-pathway default of R29 and the filters of R30/R31)
- R34: The `SignorPipeline` shall use the Reactome v2 pathway table as the default `pathway_table` and enrich only against that one set per run. SIGNOR pathways remain selectable through the same parameter. The pathway set used is recorded in `_pw_params.csv`.
- R35: The background shall be UKAdb kinases ∩ kinases known to SIGNOR ∩ proteins of the pathway table (Reactome v2: 311; SIGNOR pathways: 120). Only those kinases can be network kinases and pathway hits.
- R36: The pathways CSV shall keep tested pathways with **p < 0.1**, sorted by p. FDR is still computed over all tested pathways.
- R37: The HTML selector shall list tested pathways with **p < 0.05** and ≥ `min_n_hits` network kinases. If more than 20 pathways pass that, it shall list only those that also have **FDR < 0.3**. The 20 and 0.3 are hard-coded for now, and the selector note states which rule applied.
- R38: A builder script, not called by the pipeline, shall create the Reactome v2 pathway table from the Reactome flat files: `UniProt2Reactome_All_Levels.txt`, `ReactomePathwaysRelation.txt`, `ReactomePathways.txt`. It cuts the hierarchy at the curated depth per top-level category (check 07 v2; Signaling by WNT = 2) and writes the table with all human UniProt members, plus the Reactome release / download date, into the repo as the pipeline default.

**Chunk 4: pathways with mutant/defect or infection** (requested 2026-10-26; rule revised by the user the same day, ADR 0008)
- R39: The Reactome builder shall also write a pathway annotation table, `data/reactome_v2_pathway_annotation.csv`, with per pathway:
  - `pathway_id`, `pathway_name`, `category`;
  - `is_in_disease`, `disease`, `normal_pathway`: from the Reactome ContentService (`/data/query/<id>`: `isInDisease`, `disease`, `normalPathway`), fetched at build time, not at pipeline run time;
  - `disease_group` (disease pathways only), one of two groups:
    - `infectious_disease`: pathways under Reactome's "Infectious disease";
    - `mutated_proteins` ("pathways with mutated proteins"): every other disease pathway, i.e. mutants, fusions and other protein defects. These sit under the other "Disease" sub-categories, e.g. "Diseases of signal transduction by growth factor receptors and second messengers", "Diseases of Immune System" and "Diseases of mitotic cell cycle".
    In Reactome 97 the tested disease pathways are 7 `infectious_disease` + 21 `mutated_proteins`.
  - `parent_category`: the name of the pathway directly above the pathway in Reactome's hierarchy, for future categorisation. A top-level category (e.g. "Signal Transduction") is too broad and is left empty. Several parents are joined with "; ".
  - `normal_pathway_id`: the stable ID(s) of the normal counterpart (ContentService `normalPathway`);
  - `n_kin`, `min_3_kin`: members in the kinase universe (UKAdb ∩ SIGNOR-known) and whether there are ≥ 3, i.e. whether the pipeline tests the pathway. The builder reads the same kinase universe as the pipeline; the columns are for reading, the pipeline still counts itself;
  - `n_kin_not_in_normal`, `kin_not_in_normal`: kinase-universe members of a mutant/defect pathway that its normal counterpart lacks, counting all Reactome members of the normal counterpart, also when it lies below the depth cut;
  - `excluded_by_default`: flagged, has a normal counterpart, and no kinase of its own (R40).
- R40: By default, the `SignorPipeline` shall drop, before testing, every mutant/defect pathway whose kinases are all in its normal counterpart (`excluded_by_default`), so it is neither tested nor counted in BH or the background. Mutant/defect pathways with at least one kinase their normal counterpart lacks, and pathways with mutant/defect or infection without a normal counterpart (infections, the RB1-defect pathway), stay. Reactome 97: 17 of the 28 flagged tested pathways are dropped, 130 tested, background stays 311.
- R41: One parameter, `include_disease`, shall control this: `"specific"` (default, R40), `"all"` (keep every pathway with mutant/defect or infection: 147 tested) or `"none"` (drop all of them: 119 tested, background 307). `_pw_params.csv` records the value and how many pathways were excluded / kept.
- R42: SIGNOR pathways have no disease flag; `include_disease` applies to pathway tables that carry `is_in_disease`, and a table without it is used unfiltered (noted in `_pw_params.csv`).

## 4. Implementation

- S1 (R13, edge tiers): split tier 3 into tiers 3/4 and add tier 5 in `apply_tier_rule` (`R/signor_connect.R`). Re-render the existing connect reports and confirm the drawn edges change only where tier 3 was split. **Done** — no drawn edge changed (all old tier-3 relations were direct, unknown sign).
- S2 (R1–R12): `R/signor_hybrid.R`: build core and bridged networks (reusing `signor_get` / `signor_parse` / cache), work out extra kinases, enumerate and rank candidate paths, then run rounds and modules. Return relations, nodes with roles, and a log of the chosen paths. **Done** — V1 in `tests/test_signor_hybrid.R`; resolved details (hybrid relations = core + chosen paths only, tie-breaks, round-start "already in network") in `docs/signor_networks.md`.
- S3 (R13–R15): hybrid network HTML and xlsx. Extend `signor_network_widget` with node shapes, text-only protein bridges and modules. Render one comparison (190-103 `Control_Sg2TLR97 vs Sg1TLR99`, spec 0.7). **Done**, later superseded by the pipeline HTML (chunk 2). The standalone `signor_hybrid.Rmd`, its xlsx output and the `hybrid_dev/` example were removed in S16.
- S4: **USER checkpoint:** review the S3 example and the path log; confirm the PCSF rebuild decision; commit S1–S3. **Done** — approved, committed as `fa05f5a`; PCSF is rebuilt for all comparisons at spec 1 and 0.7 (no reuse of project networks).
- S5 (R16): `docs/signor_pcsf_comparison/hybrid_vs_pcsf.R`: PCSF runs via `run_network_grid` (spec 1 and 0.7, `plot_networks.Rmd` defaults) into `docs/signor_pcsf_comparison/work/pcsf/`, plus hybrid networks for all 13 comparisons. **Done** — all 26 PCSF builds succeeded; `seed = 1` added for reproducible PCSF; inputs identical to the hybrid's (by name) in all 26.
- S6 (R17): overlap CSV + faceted histogram. **Done** — `docs/signor_pcsf_comparison/output/hybrid_vs_pcsf.{csv,png}`.
- S7 (R18): 5 example comparisons (190-103 `Control_Sg2TLR97 vs Sg1TLR99`, 190-147 `iPS_G2m vs D2wt`, Kroemer `Sgroup1_T1 vs Control`, Conlon `HMC3_T1Dato-DXd vs Control`, Mangoni `2D_Epi vs Control`), hybrid and PCSF HTMLs at spec 0.7. **Done** — `docs/signor_pcsf_comparison/work/example_networks/` (PCSF via `networkPlot::plot_network`, no enrichment).
- S8 (R19): update `docs/signor_networks.md` and the readme. **Done** — findings in `docs/signor_networks.md`.
- S9: **USER checkpoint:** review histograms and examples; decide on the path-selection order (unknown-sign share), and on complementing vs replacing PCSF. **In progress** — comparison code moved to `docs/signor_pcsf_comparison/` (with checks 1–3); score-first kept for now; SIGNOR is to run alongside PCSF in the pipeline (chunk 2).

**Chunk 2: SIGNOR in the network pipeline**
- S10 (R20, R21): `R/signor_input.R`: UKA reader and input filter `signor_input_kinases(uka, comparison, spec_cutoff, perc_cutoff, rank_uka_abs)`, no networkGen calls. The hybrid builder takes its input from here. **Done** — `signor_input_kinases()` equals networkGen `uka_top()` on all 104 input sets (V8, `docs/signor_pcsf_comparison/checks/04_input_filter_vs_uka_top.R`); de-duplicates by kinase name first (as networkGen), then by UniProt ID. `signor_hybrid.Rmd` and `hybrid_vs_pcsf.R` now use it too.
- S11 (R23–R26): `R/signor_pipeline.R`: `run_signor_networks(uka, param_dir, params)` builds the hybrid per comparison and writes only the HTML and the nodes/edges CSVs. The SIGNOR response cache moves out of the results tree, into the R user cache directory (`tools::R_user_dir("signor", "cache")`). **Done** — `run_signor_networks(uka, param_dir, ...)` reads the folder's input filter from its `params.csv`; HTML rendered via a throwaway Rmd in a temp folder (pandoc's direct inlining broke the widget JSON).
- S11b (R4, R28): allow phenotype/pathway bridges; add terminal phenotypes from the bridged-network response with the rising minimum; give phenotypes a shape and legend entry. **Done** — phenotypes get their own "Phenotypes" band; a phenotype already in the network as a bridge keeps role `bridge:phenotype`.
- S11c (R29–R31): `R/signor_pathways.R`:
  - `signor_pathway_table()` builds the default pathway-to-protein table from the SIGNOR pathways;
  - `pathway_enrichment(network_kinases, pathway_table, kinase_universe)` runs one-sided Fisher with BH;
  - write the pathway CSV, and add the pathway selector to the HTML;
  - copy the UKAdb 0.6.0 kinase table to `data/`.
  **Done** — 155 SIGNOR pathways, background 124 / 449 UKAdb kinases; BH over the pathways with ≥ 1 background kinase (others listed without p-value). **Rework (2026-10-21):** test only pathways with ≥ 3 background kinases; selector without FDR filter (R31); the "why FDR is too strict" note in the docs and the HTML. **Rework done** — 80 of 155 SIGNOR pathways tested; toy test covers BH over the tested pathways only; selector labels `NN. name (hits/background | p | FDR)`, no commas (visNetwork splits on them).
- S12 (R22, R27): `plot_networks.Rmd`: a separate "SIGNOR causal networks" chunk after the PCSF build. It loops over the built parameter folders and passes the same input-filter parameters; failures are reported per comparison. **Done** — `run_signor_pipeline()` only processes parameter folders whose `params.csv` matches the chunk's input-filter parameters.
- S13: run the pipeline on one project (190-103) and show the resulting folder tree. **Done** — fresh PCSF + SIGNOR run (output no longer kept; tree and counts in `docs/signor_networks.md`).
- S14 (R19): update `docs/signor_networks.md` (pipeline, outputs, input filter) and the readme. **Done**.
- S15: **USER checkpoint:** review the folder tree and outputs; decide what happens to the standalone report Rmds (`signor_networks.Rmd`, `signor_hybrid.Rmd`) and their xlsx/raw outputs; commit. **Decided:**
  - delete both standalone Rmds, the code that only serves them (xlsx writer, raw-response writing, `render_signor_connect*`, `render_signor_hybrid`), and the old `docs/signor_pcsf_comparison/work/example_networks/hybrid_*.html`;
  - rename the K column to `pw_size_ukadb`, and move per-network constants into the enrichment parameters CSV (R33);
  - the enrichment doc headings become "Introduction" and "Details";
  - the user reviews more examples before the commit.
- S16: implement the S15 decisions; re-render the examples; the user reviews them; commit. **Done** — committed as `a4e5926`.

**Chunk 3: Reactome v2 default**
- S17 (R38): `tools/build_reactome_pathway_table.R`, from check 07 v2 → `data/reactome_v2_pathway_table.csv` + `data/reactome_v2_pathway_table_info.txt` (Reactome release, download date, depth table). **Done** — reproduces check 07's v2 table byte for byte (706 pathways, 34,410 rows; Reactome release 97, downloaded 2026-10-22); Signaling by WNT = 2 is listed explicitly.
- S18 (R34–R37): pipeline default pathway table = Reactome v2; background ∩ SIGNOR; CSV p < 0.1; selector p < 0.05 (+ FDR < 0.3 when > 20); selector note and "no pathway" message no longer say "SIGNOR"; `_pw_params.csv` gets the pathway set and the selector rule. Update tests. **Done** — background = UKAdb ∩ SIGNOR-known ∩ kinases of a *tested* pathway (gives 311 / 120; kinases only in untested pathways can't be hits); `_pw_params.csv` adds `csv_p_cutoff` and `selector_rule`; tests incl. V16 toy switch and V17.
- S19: re-render the review set (Blanco_MA, PERKs, Conlon, spec 0.7); V14/V15/V16. **Done** — selector 22 / 0 / 17 (Blanco_MA and Conlon with the FDR < 0.3 rule); V14/V15/V16 pass.
- S20: docs (`docs/signor_pathway_enrichment.md`, `docs/signor_networks.md`, readme), ADR 0007; **USER checkpoint:** review the examples, then a full re-render and commit. **Done** — docs updated, user approved; full re-render of all pipeline_test projects (sayer excluded) with Reactome v2.

**Chunk 4: disease-variant pathways**
- S21 (R39): extend `tools/build_reactome_pathway_table.R` to write `data/reactome_v2_pathway_annotation.csv` (disease flags from the ContentService, with polite calls and retries; `disease_group` and `parent_category` from the hierarchy file).
- S22 (R40–R42): pipeline filter + `include_disease` parameter; `_pw_params.csv`; tests (toy table with pathways of both disease groups: excluded with "none", one group included, "all").
- S23: re-render the review set; report what disappears or appears per review network; docs (the "Disease-variant pathways" section becomes "excluded by default", parameter usage); **USER checkpoint**, then full re-render and commit. **S21–S23 done** (first version: all flagged pathways out, 119 tested over 307 kinases); superseded by S24.
- S24 (R39–R41 revised, ADR 0008): mutant/defect rule. Builder adds `normal_pathway_id`, `n_kin`, `min_3_kin`, `n_kin_not_in_normal`, `kin_not_in_normal`, `excluded_by_default`; `include_disease` = `"specific"` (default) / `"all"` / `"none"`; tests; docs (rule and reasoning in `docs/signor_pathway_enrichment.md`, CONTEXT.md terms); review set re-rendered. **Done** — 17 of 28 flagged tested pathways excluded (kept: ALK fusions, LTK in cancer, FLT3 ITD, RB1 defects, 7 infections); 130 tested over 311 kinases. Review set vs no filter: Blanco_MA selector 22 → 16 (6 RAF/RAS/BRAF mutant and fusion pathways out), Conlon 17 → 16 (5 out, 4 normal pathways in as the FDR < 0.3 cut no longer applies), PERKs 0 → 0.
- S25: **USER checkpoint:** review the examples; then a full re-render of all pipeline_test projects and commit. **Re-render done** (2026-10-26, user approved) — 41 / 41 networks built (sayer excluded), 130 tested pathways and background 311 in every `_pw_params.csv`, no excluded mutant/defect pathway in any output; selector p < 0.05, FDR < 0.3 where > 20 pass (3 networks), CSV max p < 0.1, longest path 217. Commit pending.

## 5. Verification

- V1 (R5–R12): toy relation table with known answers: tie cascade, already-in bridge, form complex last resort, non-protein companion bridge, two rounds, one module, one unreachable extra kinase.
- V2 (R3, R4): every hybrid `SIGNOR_ID` is in the level-2 response; no node of an excluded type; no self-loops.
- V3 (R2, R11): core ⊆ hybrid; every attached extra kinase has exactly one protein-or-other bridge path to a network kinase (plus at most one non-protein companion).
- V4 (S1): existing connect reports re-rendered; counts unchanged except for edges affected by the tier split.
- V5 (R14, R18): open the example HTMLs and check shapes, text-only bridges, modules and legend.
- V6 (R16, R17): PCSF build summary has no failed comparison, and the histogram panels match the CSV.
- V7 (R19): docs match the code (rules, types, outputs).
- V8 (R20): in `docs/signor_pcsf_comparison/`, which may use networkGen, the SIGNOR input kinases equal networkGen `uka_top()` output for the 13 comparisons × spec {1, 0.7} × perc {0, 0.5} × `rank_uka_abs` {TRUE, FALSE}.
- V9 (R21): `R/signor_input.R` and `R/signor_pipeline.R` contain no `networkGen::` / `networkPlot::` calls, and the pipeline runs in a session where those packages are not loaded.
- V10 (R23, R24): after S13, `causal_networks/` contains exactly the HTML files plus the nodes/edges CSVs per comparison, nothing else.
- V12 (R28): every phenotype in the network has relations with ≥ the reported minimum of network kinases; at most 10 phenotypes per network; a toy case with 12 qualifying phenotypes raises the minimum.
- V13 (R29, R30): on a toy pathway table, enrichment gives the hand-computed Fisher p-values and BH FDRs. Swapping in a different `pathway_table` changes the results without code changes. On 190-103, the pathway CSV holds exactly the tested pathways with p < 0.05, has no tested/status column, and its kinase counts match the nodes CSV.
- V14 (R31): in the 190-103 HTML, the selector lists exactly the tested pathways with p < 0.05 and ≥ 3 network kinases, sorted by p, with FDR shown. Selecting one highlights exactly its member kinases, plus the bridges that link ≥ 2 of them. Every edge drawn at full strength connects two highlighted nodes; no full-strength edge goes to a non-member kinase. Checked by JS on node/edge states and with screenshots. BH is computed over the pathways with ≥ 3 background kinases only, and the toy test covers that.
- V11 (R27): a comparison with < 2 input kinases, and an unreachable SIGNOR (simulated), are both reported and skipped; the PCSF outputs are unchanged.
- V15 (R14, layout): every SIGNOR network HTML is static after load: physics is off and node positions read via JS are identical 2 s apart; dragging one node moves only that node; no overlapping node labels (gap between neighbouring labels in a row ≥ the layout gap); opens fitted to the whole network. Run on the 190-103 HTMLs and the 5 example projects.

- V16 (R35–R37):
  - pathways CSV: max p < 0.1;
  - selector: every entry has p < 0.05; when > 20 pass p < 0.05, every entry also has FDR < 0.3 and the note says so;
  - `_pw_params.csv` names the pathway set; background = UKAdb ∩ SIGNOR ∩ table (311 for Reactome v2);
  - a toy test covers the > 20 switch.
- V17 (R38): the builder script reproduces the committed table from the Reactome files (same rows), and the pipeline runs with `pathway_table` = SIGNOR pathways as an alternative.

- V18 (R39–R42):
  - the annotation table covers all 706 pathways and flags exactly 28 among the 147 tested (7 `infectious_disease`, 21 `mutated_proteins`; Reactome 97);
  - `min_3_kin` equals the pipeline's tested set and `n_kin` its K;
  - `excluded_by_default` marks exactly the 17 mutant/defect pathways with a normal counterpart and no kinase of their own; ALK fusions, LTK in cancer and FLT3 ITD are kept;
  - default (`"specific"`): those 17 appear in no CSV or selector and count neither in the background nor in BH (130 tested); `"none"`: 119 tested; `"all"`: 147;
  - a toy table covers the three values, the background, a table without `is_in_disease` (unfiltered, noted) and the `_pw_params.csv` row.

## 6. Rejected approaches

- **SIGNOR "add bridge proteins" as is:** adds too many nodes that don't help interpretation (22 inputs → 100 nodes, 727 relations).
- **PhosphoSIGNOR:** a phosphorylation-only subset of SIGNOR. It found no kinase that SIGNOR misses, and kept fewer.
- **Re-implementing SIGNOR's bridge rule locally:** the rule is reverse-engineered, not documented, and could drift from SIGNOR. The API stays the source.
- **Sum of path scores:** a strong edge could mask a weak one; the weaker edge decides instead.
- **Tier before score:** unclear whether an indirect signed edge is better evidence than a direct unsigned one.
- **PCSF on the SIGNOR interactome:** needs the full SIGNOR dataset (bulk endpoint broken), treats edges as undirected, and reintroduces chains of hidden nodes.
- **OmniPath copy of SIGNOR:** older snapshot, and most evidence fields are missing.
- **Physics layout with y pinned to the compartment band:** never settles (nodes in a row push each other only along x), so the network kept swinging; replaced by a fixed, deterministic layout.
- **EASE score (DAVID) for enrichment:** Fisher with one gene removed from the overlap. On top of the small UKAdb-kinase background it would often leave no pathway at all (e.g. 3 of 3 kinases hit: Fisher p 0.03, EASE p 0.24). Fisher + BH + min 3 hits is strict enough.
- **Enrichr:** genome-wide background inflates kinase-rich pathways, and SIGNOR pathways can't be loaded as a custom library.
- **SignaLink 3 pathways:** better coverage (324 / 449 UKAdb kinases vs 124), but only 13 very broad pathways (RTK alone holds 229 of the 317 background kinases). On the 26 comparison networks only 3 had a significant pathway, and its broad categories add little interpretation.
- **Excluding every pathway with mutant/defect or infection by default** (first version of chunk 4): also removes mutant pathways whose kinases could specifically point to the mutant situation (e.g. ALK fusions with 7 kinases that Signaling by ALK lacks) and infection pathways, which have no normal pathway to duplicate. Replaced by the normal-counterpart rule (ADR 0008).
- **Group switches (`infectious_disease` / `mutated_proteins`) for `include_disease`:** with infections kept by default, a group switch no longer adds anything over `"all"` / `"none"`.
- **Writing the tested-pathway list at pipeline run time:** it depends only on the pathway set and the kinase universe, not on the UKA data, so it would be rewritten identically on every run; the builder writes it once (`min_3_kin`).
- **Genome-wide or all-pathway-protein background:** both favour kinase-heavy pathways for a kinase-only list; the UKAdb kinases are what the chip could detect.
