---
status: accepted
date: 2026-10-22
---

# Reactome, collapsed at a curated depth per category, is the default pathway set

SIGNOR's own pathways cover only 120 of the kinases UKA can predict, and rarely give a usable result. In check 09 (26 networks), they gave a median of 0 pathways at FDR < 0.3, and only 12% of network kinases fell inside a listed pathway.

Full Reactome has too many nested, niche pathways. So we cut its hierarchy at a curated depth per top-level category ("Reactome v2"), for example Immune System at depth 3 and Signaling by Rho GTPases at depth 2. The result is a general pathway set (147 tested pathways, background 311 kinases) usable across model systems. On the same networks it gave a median of 13 pathways at FDR < 0.3, 21 of 26 networks with at least one, and 57% of network kinases covered.

Only the default set is enriched in a run. SIGNOR pathways stay selectable through the `pathway_table` parameter.

Thresholds (amends ADR 0006):
- the pathways CSV keeps p < 0.1;
- the HTML selector shows p < 0.05, plus FDR < 0.3 when more than 20 pathways pass;
- background = UKAdb ∩ SIGNOR-known kinases ∩ pathway table.

FDR < 0.05, as used for differential expression, is too strict for these small kinase pathway tests.

## Considered options

- **SIGNOR pathways as default** (rejected): too few kinases per pathway, too little coverage.
- **Reactome collapsed by hierarchy height** (levels 0–5, check 06; rejected): level 1 has 277 pathways, many niche and redundant.
- **Statistical de-redundancy** (identical-hit merging, elim, overlap clustering; rejected): the user prefers a pathway set that is general by construction.
- **SignaLink** (rejected): 13 very broad pathways.

## Consequences

- The Reactome table is built offline by `tools/build_reactome_pathway_table.R` and versioned in `data/`. Updating Reactome is a deliberate rebuild, not automatic.
- The depth per category is a curated choice and can be revised.
