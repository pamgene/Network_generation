---
status: accepted
date: 2026-10-30
---

# networkPlot's pathway enrichment replaces Enrichr, tests input kinases only, and picks one pathway per hit list by smallest p

The PCSF networks used Enrichr: a genome-wide background, all non-hidden nodes, a combined-score quantile cut, Reactome parent collapsing and a cross-comparison reconcile step. The SIGNOR step's pathway enrichment (ADR 0006, 0007, 0008) replaces all of it. It moves into networkPlot (`enrich_kinases()`), so PCSF networks, SIGNOR networks and UKA data without a network ("UKA mode", `enrich_uka()`) use one test:
- **Test and pathway set:** one-sided Fisher + BH, Reactome v2, `include_disease = "specific"`.
- **What is tested:** the input kinases only. A connector node (PCSF hidden node, SIGNOR bridge) is not drawn from the UKA kinase list, so counting it against a UKAdb background would inflate hits. The rule is generic (`network_roles()`), not tied to a node type name.
- **Background:** UKAdb ∩ interactome ∩ kinases of at least one tested pathway. The interactome is STRING for PCSF and SIGNOR-known for SIGNOR; UKA mode has none.
- **One pathway CSV** (changed 2026-12-16): every tested pathway with p < 0.1, the selected ones marked in `in_selector`. **One pathway per hit list** is selected: the smallest p; its `also_matches` names the others. The network page and the heatmaps both show the selected pathways, for PCSF, SIGNOR and UKA mode. Until then PCSF and UKA mode wrote two tables (`_all` and the selection); one table with a marker holds the same information.
- **Heatmaps:** a "wrapped" layout, the new default. One small kinase panel per pathway, one figure per comparison, and one per pair of comparisons of the same Supergroup (`pair_groups`) with the pathways selected in both.

## Considered options

- **Keep Enrichr, change the background** (rejected): Enrichr libraries can't take a custom background; the hosted API always uses its genome-wide one.
- **"Most general pathway" (ancestor) wins for an identical hit list** (rejected): the old rule for full Reactome. In Reactome v2 only 4 ancestor pairs exist among 706 pathways. In 44 past SIGNOR pathway CSVs, 12 of 741 hit lists matched more than one pathway, and none of them were ancestor-related. The duplicates are unrelated pathways, so there is no "general" one to prefer.
- **Smallest p** (chosen): with the same hits in one network, the smallest p is the smallest, best-covered pathway. That property belongs to the pathway, so the pick is the same in every comparison, and the reconcile step is no longer needed.
- **One wrapped figure with all comparisons as rows** (rejected after a prototype): most pathways are selected in only a few comparisons, so most rows were grey and large projects gave figures over 1 m tall.

## Consequences

networkPlot 0.1.0 broke its API (0.2.0 changed it again: one pathway table, `pathways`, instead of `all` and `short`):
- removed: `reactome_refs()`, `download_reactome_refs()`, `reactome_postprocess()`, `reconcile_pathways()`, `reconcile_pathways_dir()`, the `enrichR` dependency;
- new pathway CSV columns: `pw_id`, `pw_name`, `category`, `n_hits`, `hits`, `pw_size_ukadb`, `p_value`, `fdr`, `in_selector`, `also_matches`.

Since 2026-12-16 the SIGNOR step uses networkPlot too, and the Reactome v2 and UKAdb data exist only in `networkPlot/inst/extdata/`. Fewer pathways are reported than with Enrichr; that is the intended effect of the honest background.
