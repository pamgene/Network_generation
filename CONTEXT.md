# Kinase network generation

Turns PamGene UKA results (upstream kinase activity per comparison) into networks that help interpret which kinases are active and how they connect: PCSF networks on STRING, and causal SIGNOR networks.

## Language

### UKA input

**UKA comparison**:
One contrast in a UKA export, identified by its `Sgroup_contrast` value; networks are built per UKA comparison.
_Avoid_: contrast (alone), condition

**Supergroup**:
The grouping factor of a UKA analysis that comparisons are made within, the `<group>_` prefix of `Sgroup_contrast` (e.g. Sg1TLR99 in "Sg1TLR99_T1t30m vs Control"); in an export comparing supergroups against each other the prefix is the other factor (e.g. `Test Condition`). Pair heatmaps are drawn only within one Supergroup.

**Specificity score**:
UKA's per-kinase score of how specifically the peptide data point to that kinase; the main input filter.
_Avoid_: fscore, spec

**Kinase statistic**:
UKA's signed per-kinase activity change for a comparison; used to colour kinase nodes.
_Avoid_: LogFC (the column name in PCSF outputs), fold change

**Input kinases**:
The kinases of one UKA comparison (PTK and STK together) that pass the input filter.
_Avoid_: seeds, query proteins

**Input filter**:
The UKA filtering settings shared by PCSF and SIGNOR networks: specificity cutoff, percentile cutoff and absolute ranking.

**Kinase universe**:
The kinases that could be network kinases: those UKA can predict (the UKAdb kinase list) that the network's interactome knows (SIGNOR for SIGNOR networks, STRING for PCSF networks; no restriction in UKA mode). Intersected with the tested pathways of the pathway set, it is the background for pathway enrichment.
_Avoid_: kinome, background genes

### SIGNOR network

**SIGNOR network**:
The causal network built from SIGNOR for one UKA comparison: the core network plus attached extra kinases, their bridges and phenotypes.
_Avoid_: hybrid network (development name only), signor net

**Core network**:
SIGNOR's direct relations among the input kinases ("connect").
_Avoid_: connect network, level-1 network

**Bridged network**:
SIGNOR's "add bridge proteins" result for the input kinases; the pool the extra kinases and bridges are taken from.
_Avoid_: level-2 network

**Extra kinase**:
An input kinase that the bridged network reaches but the core network doesn't.

**Network kinase**:
An input kinase that is part of the SIGNOR network.

**Bridge**:
A non-input node that links an extra kinase to a network kinase in one step.
_Avoid_: bridge protein (a bridge can be a metabolite, complex, family or RNA), hidden node (the PCSF term)

**Module**:
Extra kinases linked to each other through bridges but not to the rest of the SIGNOR network.

**Phenotype terminal**:
A SIGNOR phenotype linked to at least two network kinases, shown as an end node.

**Relation**:
One curated SIGNOR statement (source, target, effect, evidence), identified by its SIGNOR ID.
_Avoid_: interaction (alone)

**Edge**:
A drawn link between two nodes, summarising one or more relations.

**Edge tier**:
The evidence class of a relation: direct or indirect, signed (up/down) or unknown sign, or complex formation.

**Direct**:
SIGNOR's flag that a relation is a physical interaction rather than an effect through unshown intermediates; it says nothing about arrow direction.

**SIGNOR score**:
SIGNOR's confidence in a relation (0.1–1, field `SCORE`), based on supporting articles and on how often the relation or its two entities occur together in SIGNOR pathways, Reactome and UniProt. It says nothing about effect size; we use it to choose between bridge paths.
_Avoid_: score (alone; UKA has a specificity score), probability

**SIGNOR snapshot**:
The downloaded SIGNOR network (website "download all data", human) stored in `data/` with its download date; the source of relations for a local run.
_Avoid_: SIGNOR release (the quarterly stable release files, which lack `SCORE`), local copy

**SIGNOR source**:
Where a run takes its relations from: `local` (the SIGNOR snapshot) or `api` (the live SIGNOR REST API).

**Local–API drift check**:
The comparison of local and API results for SIGNOR's search modes (levels 1–3) on fixed input sets. It shows when the SIGNOR snapshot is outdated or SIGNOR's rule has changed.
_Avoid_: drift check (alone), validation

**Compartment table**:
Saved SIGNOR website compartments (extracellular / receptor / cytoplasm / nucleus) per UniProt ID, for the UKAdb kinases and their direct SIGNOR partners; the source of every node's compartment.

### PCSF network

**PCSF network**:
The network built by networkGen with prize-collecting Steiner forest on STRING for one UKA comparison.

**Hidden node**:
A non-input protein that PCSF adds to connect input kinases.

**Parameter folder**:
The results folder of one network method and one parameter combination, named after the settings of that method (`networks_signor_spec0.7`, `spec0.7_string_12.5_ukaabs1_b1_w2`).

### Pathways

**Pathway set**:
The pathway collection one run enriches against: Reactome v2 by default, SIGNOR pathways as the alternative. Exactly one per run.
_Avoid_: pathway database (when the specific collection is meant), library

**Reactome v2**:
Reactome with its hierarchy cut at a curated depth per top-level category (version 2 of the depth list), so that each pathway is general but not an umbrella category.
_Avoid_: collapsed Reactome, Reactome level 1 (the rejected height-based cut)

**Pathway with mutant/defect or infection**:
A Reactome pathway that only applies when the sample carries a mutated, fused or otherwise defective protein, or a pathogen (Reactome's `isInDisease` flag; everything under Reactome's "Disease" category).
_Avoid_: disease-variant pathway, disease pathway (too vague: a normal pathway can be relevant to a disease)

**Mutant/defect pathway**:
A pathway with mutant/defect or infection that assumes a mutated, fused or defective protein (cancer mutants and fusions, inherited defects); disease group `mutated_proteins`.

**Infection pathway**:
A pathway with mutant/defect or infection that assumes a pathogen (under Reactome's "Infectious disease"); disease group `infectious_disease`.

**Normal counterpart**:
The normal pathway a mutant/defect pathway derives from, as curated by Reactome (`normalPathway`), e.g. RAF/MAP kinase cascade for "Signaling by RAS mutants".

**Pathway table**:
The pathway-to-protein membership list of a pathway set (`pathway_id`, `pathway_name`, `uniprot`); exchangeable through the `pathway_table` parameter.

**Selector**:
The pathway list next to a SIGNOR network HTML: tested pathways with p < 0.05 and at least 3 network kinases, cut to FDR < 0.3 when more than 20 pass.

**Pathway enrichment**:
The over-representation test of network kinases (or, in UKA mode, input kinases) in each pathway against the kinase universe.
_Avoid_: ORA (fine in methods text), pathway analysis (too broad)

**UKA mode**:
Pathway enrichment on a comparison's input kinases directly, without building a network (`enrich_uka()`).

**Connector node**:
A non-input node that a network method adds to connect input kinases: a PCSF hidden node or a SIGNOR bridge. Never tested in pathway enrichment.
_Avoid_: hidden node / bridge when both are meant

**Hit list**:
The tested kinases of one pathway in one network or one UKA comparison (`hits`). Of selected pathways with an identical hit list, only the one with the smallest p stays selected.

**Wrapped heatmap**:
The pathway heatmap with one small panel per pathway (hit kinases as columns; the comparison, or the two compared comparisons, as rows), panels wrapped into rows. One figure per comparison and one per pair of comparisons of the same Supergroup, with the pathways selected in both.
