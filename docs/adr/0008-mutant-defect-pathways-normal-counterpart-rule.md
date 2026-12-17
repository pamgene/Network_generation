---
status: accepted
date: 2026-10-26
---

# Mutant/defect pathways are excluded only when their normal counterpart holds all their kinases

Reactome flags pathways that only apply with a mutated, fused or defective protein, or a pathogen (`isInDisease`: everything under "Disease"). Most mutant/defect pathways name the normal pathway they derive from (`normalPathway`), e.g. "Signaling by RAS mutants" → RAF/MAP kinase cascade.

Kinase activity data carry no information on mutations. A mutant/defect pathway whose kinases are all in its normal counterpart can only come out "enriched" by duplicating that normal pathway with fewer kinases, so it is left out and only the normal pathway is tested. A mutant/defect pathway with at least one kinase its normal counterpart lacks is kept: that set of kinases could specifically point to the mutant situation, even when nobody knew the samples carried the mutation. Pathways without a normal counterpart (infections, the RB1-defect pathway) have nothing to duplicate and are kept.

Details:
- "Kinases" = the kinase universe (UKAdb kinases that SIGNOR knows). The normal counterpart counts with all its Reactome members, also when it lies below the Reactome v2 depth cut (e.g. RAF/MAP kinase cascade inside MAPK1/MAPK3 signaling).
- The comparison is made at build time (`tools/build_reactome_pathway_table.R`, column `excluded_by_default` in `reactome_v2_pathway_annotation.csv`); networkPlot applies the same rule at run time and drops these pathways before testing, so they count neither in the background nor in BH.
- `include_disease`: `"specific"` (default, this rule), `"all"`, `"none"`.
- Reactome 97: of the 147 tested pathways, 28 are flagged; 17 are excluded, 11 kept (ALK fusions, LTK in cancer, FLT3 ITD, RB1 defects, 7 infections); 130 tested, background unchanged at 311.

## Considered options

- **Exclude every flagged pathway by default** (first version, rejected): also drops mutant pathways with kinases of their own (ALK fusions: 7 kinases that Signaling by ALK lacks) and infection pathways, which can't duplicate a normal pathway.
- **Keep every flagged pathway** (rejected): duplicates of normal pathways crowd the selector; in Blanco_MA `Sg1TLR99_T1t30m vs Control` 6 RAF/RAS/BRAF mutant pathways repeat the kinases of MAPK1/MAPK3 signaling.
- **Exclude only when the kinase sets are exactly identical** (rejected): a mutant pathway with a subset of its normal counterpart's kinases has no kinase of its own either.
- **Group switches by disease group** (`infectious_disease` / `mutated_proteins`; rejected): with infections kept by default they add nothing over `"all"` / `"none"`.
- **Decide by pathway name** (rejected): names don't always reveal the assumption ("Signaling by LTK in cancer" holds only the CLIP1-LTK fusion events).

## Consequences

- The rule depends on Reactome's curated `normalPathway` links; a missing link keeps the pathway.
- `excluded_by_default` applies the rule with the SIGNOR network's universe (UKAdb ∩ SIGNOR) and is only informative since 2026-12-16; before, the SIGNOR step used it. networkPlot (`filter_disease_pathways()`, called in `enrich_kinases()`) applies the same rule at run time with each run's universe (UKAdb ∩ STRING for PCSF networks, UKAdb only in UKA mode), from the bundled members of the normal counterparts (`reactome_v2_normal_counterpart_members.csv`, written by the build script). Under the SIGNOR universe it drops exactly the stored pathways; under the STRING and UKAdb universes the same 17 tested pathways are dropped (Reactome 97, checked 2026-10-30).
- A changed kinase universe (UKAdb or SIGNOR list) needs a rebuild for `excluded_by_default` to stay correct; networkPlot's run-time rule doesn't.
