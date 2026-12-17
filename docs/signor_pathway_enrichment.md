# Pathway enrichment in the SIGNOR networks

Each SIGNOR network comes with a pathway enrichment. It answers one question: **are the kinases in this network concentrated in particular pathways, more than expected by chance?**

## Introduction

### What is tested

- **Kinases only.** Only the network's kinases count. Bridges and phenotypes are shown in the network but are not part of the test.
- **Against what could have been found.** A kinase is only counted if UKA can predict it (it is in the UKA kinase database, UKAdb), SIGNOR knows it (otherwise it can never be in a SIGNOR network), and it belongs to at least one tested pathway. We don't compare against all human genes, because then any list of kinases would look enriched in kinase-rich pathways.
- **One pathway set per run.** By default **Reactome v2**: Reactome's pathways, with the hierarchy cut at a curated depth per category (see "What Reactome v2 is" below). Mutant/defect pathways that only duplicate their normal pathway are left out by default (see "Pathways with mutant/defect or infection" below), so 130 of its pathways are tested (147 with all of them). SIGNOR's own pathways can be chosen instead (80 tested).

### What Reactome v2 is

Reactome organises its pathways as a tree: top-level categories (e.g. Immune System, Signal Transduction) split into ever more specific sub-pathways. Full Reactome has too many nested, niche pathways for a ~70-kinase network; the top level alone is too broad. "Reactome v2" cuts each category at a depth chosen by hand: e.g. Immune System at depth 3 (Innate Immune System → Toll-like receptor cascades), Signaling by Rho GTPases at depth 2. Everything below the cut is merged into the pathway at the cut. The result is a general pathway set that works across model systems. "v2" is the second version of the depth list (one level deeper than v1 for Gene expression, Developmental Biology, Cellular responses to stimuli, Disease and Rho GTPases, where v1 gave very broad umbrella pathways).

### What you get

- **In the network HTML,** the pathway selector lists the tested pathways with **p < 0.05** and at least 3 kinases in the network, best first. If more than 20 pathways pass that, only those that also have **FDR < 0.3** are listed; the note next to the selector says which rule applied. Each entry shows hits / pathway kinases, p-value and FDR. Selecting a pathway highlights:
  - its kinases;
  - the bridges between them;
  - the edges between highlighted nodes.
  Everything else is dimmed.
- **In `signor_net_<comparison>_spec<x>_pathways.csv`,** the tested pathways with **p < 0.1**, best first: a wider list to browse than the selector.
- **In `signor_net_<comparison>_spec<x>_pw_params.csv`,** the numbers and settings that are the same for every pathway of this network, including the pathway set and the selector rule applied.

### How to read the numbers

Pathways CSV, one row per pathway:

| Column | In plain words |
|---|---|
| `pw_id`, `pw_name` | the pathway |
| `n_hits`, `hits` | how many (and which) network kinases are in the pathway |
| `pw_size_ukadb` | how many of the pathway's kinases are in the background, i.e. could have been network kinases |
| `category` | the top-level Reactome category (empty for SIGNOR pathways) |
| `p_value` | how surprising the number of hits is by chance; smaller = more surprising |
| `fdr` | the p-value corrected for testing many pathways at once |
| `in_selector` | TRUE = listed in the page's selector and drawn in the heatmaps. Of several pathways with exactly the same kinases only the one with the smallest p is TRUE |
| `also_matches` | the other pathways that pass the selector cut-offs with exactly the same kinases |

Parameters CSV, one row per parameter (`parameter`, `value`, `meaning`):

| Parameter | In plain words |
|---|---|
| `n_kin_tested` | network kinases in the background |
| `background_size` | the background: UKAdb kinases that SIGNOR knows and that belong to at least one tested pathway (Reactome v2: 311; SIGNOR pathways: 120) |
| `n_pw_tested` | pathways that were tested (at least `min_pw_kin` background kinases) |
| `min_pw_kin`, `min_n_hits` | the minimum background kinases for a pathway to be tested, and the minimum hits for the selector (both 3) |
| `csv_p_cutoff` | the p cut of the pathways CSV (0.1) |
| `selector_rule` | the selector rule applied to this network (p < 0.05 only, or p < 0.05 and FDR < 0.3) |
| `test`, `correction` | one-sided Fisher (hypergeometric) test; Benjamini–Hochberg correction |
| `pathway_set` | which pathway set was used, with its release and download date |
| `disease_filter`, `disease_excluded` | how pathways with mutant/defect or infection were handled (`include_disease`; by default only mutant/defect pathways without a kinase of their own are excluded), how many were excluded / kept, and which |
| `universe`, `source`, `n_kin_unmapped` | how many UKAdb kinases SIGNOR knows; what was tested; tested kinases without a UniProt ID |
| `tax_id`, `min_edge_score`, `min_abs_statistic` | the SIGNOR network filters used |

**Example:** Blanco_MA `Sg1TLR99_T1t30m vs Control`, "Cellular Senescence": 13 hits of 26 pathway kinases, p = 0.0005, FDR = 0.07. Half of the senescence kinases that could have been found are in the network, more than twice the 5.4 expected by chance.

### How to read p and FDR

The selector uses p, not FDR. UKA can predict only a few kinases of each pathway, so even a strong overlap gives a moderate p-value, and after correction for about 130 pathways almost nothing has FDR < 0.05. How to read the levels:
- **p < 0.05 with several hits** points to biology worth a look: that is the selector.
- **FDR < 0.3** is a stronger signal. It is used to shorten the selector only when more than 20 pathways pass p < 0.05, so the list stays readable.
- **FDR < 0.05** is strong evidence.
- **p < 0.1** (the CSV) is for browsing: weak signals, or pathways close to the cut.
- **Read the hits too.** A pathway with 4 of 4 kinases hit is more convincing than one with 3 of 15.

### Pathways with mutant/defect or infection

Some Reactome pathways only apply when a specific situation is present in the sample:
- a mutation or fusion, e.g. "Signaling by BRAF and RAF1 fusions";
- an inherited defect, e.g. "IKBKB deficiency causes SCID";
- an infection, e.g. "HIV Infection".

Reactome flags them (`isInDisease`); in Reactome they are exactly the pathways under "Disease". Most mutant/defect pathways name the **normal counterpart** they derive from (Reactome's `normalPathway`), e.g. RAF/MAP kinase cascade for "Signaling by RAS mutants". A name doesn't always reveal the assumption: "Signaling by LTK in cancer" contains only the events of the CLIP1-LTK fusion protein. That's why the rule relies on Reactome's flag and links, not on names.

**Rule (default):** a mutant/defect pathway is excluded when all its kinases are also in its normal counterpart. It is kept when it has at least one kinase its normal counterpart lacks. Pathways with mutant/defect or infection that have no normal counterpart (the infection pathways, the RB1-defect pathway) are kept.

**Why:** kinase activity data carry no information on mutations. If the normal counterpart holds every kinase of the mutant/defect pathway, the mutant pathway can only come out "enriched" by duplicating the normal pathway with fewer kinases, so only the normal pathway is kept and the mutant/defect pathway is left out. If the normal counterpart is different, i.e. the mutant/defect pathway contains kinases of its own, that set of kinases could specifically point to the mutant situation, even when nobody knew there was a mutation in the samples. So it stays in.

"Kinases" here are the kinases that could be network kinases (UKAdb kinases that SIGNOR knows). The normal counterpart counts with all its members, also when it sits below the Reactome v2 depth cut and is merged into a larger pathway (e.g. RAF/MAP kinase cascade inside MAPK1/MAPK3 signaling, TAK1-dependent IKK and NF-kappa-B activation inside Toll-like Receptor Cascades and Signaling by Interleukins). The excluded pathways are removed before testing, so they count neither in the number of tested pathways nor in the FDR correction. Their kinases are all in their normal counterparts, so the background doesn't change (311).

Of the 28 tested pathways with mutant/defect or infection (Reactome 97), **17 are excluded** by default and 11 kept: Signaling by ALK fusions and activated point mutants, Signaling by LTK in cancer, Signaling by FLT3 ITD and TKD mutants (kinases of their own), the RB1-defect pathway and the 7 infection pathways (no normal counterpart). 130 pathways are tested.

**Parameter `include_disease`** (in `params` of `plot_networks.Rmd`, `run_signor_pipeline()`, `run_signor_networks()`):
- `"specific"` (default): the rule above;
- `"all"`: keep every pathway with mutant/defect or infection (147 tested);
- `"none"`: drop every pathway with mutant/defect or infection (119 tested, background 307).

```r
status <- run_signor_pipeline(uka, result_path, spec_cutoff = 0.7, include_disease = "all")
```

`_pw_params.csv` records the value and how many pathways were excluded / kept. SIGNOR pathways carry no flag and are used unfiltered (also noted there).

What the default changes on the review set (spec 0.7), compared with no filter:
- Blanco_MA `Sg1TLR99_T1t30m vs Control`: selector 22 → 16. The 6 RAF/RAS/BRAF mutant and fusion pathways left; HIV Infection, Leishmania infection, ALK fusions and the RB1-defect pathway stay.
- Conlon `HMC3_T1Dato-DXd vs Control`: selector 17 → 16. 5 RAF/RAS/BRAF pathways left; with fewer than 20 left at p < 0.05, the FDR < 0.3 cut no longer applies and 4 normal pathways appear (Signaling by Interleukins, Growth hormone receptor signaling, Mitotic Spindle Checkpoint, Generic Transcription Pathway).
- PERKs `LNCaP_T3SD vs T2D`: no change (no selector pathway).

The per-pathway data are in networkPlot's `reactome_v2_pathway_annotation.csv` (`normal_pathway`, `kin_not_in_normal`, `excluded_by_default`).

There are two **groups**:
- **Infection pathways** (`infectious_disease`): the pathways under Reactome's "Infectious disease".
- **Mutant/defect pathways** (`mutated_proteins`): all other pathways with mutant/defect or infection. They assume a mutated, fused or otherwise defective protein.

Below are the 28 tested pathways with mutant/defect or infection (Reactome release 97), per group. Kinases = UKAdb kinases in the pathway; Default = what the rule does.

#### Pathways with mutated proteins (`mutated_proteins`, 21)

##### Mutant and fusion signalling (Reactome: "Diseases of signal transduction by growth factor receptors and second messengers", 17)

These assume a specific mutation, fusion or constitutively active protein.

| Reactome ID | Pathway | Kinases | Disease (Reactome) | Normal counterpart | Default |
|---|---|---|---|---|---|
| R-HSA-2219530 | Constitutive Signaling by Aberrant PI3K in Cancer | 19 | cancer | PIP3 activates AKT signaling | excluded: all kinases in the normal counterpart |
| R-HSA-6802955 | Paradoxical activation of RAF signaling by kinase inactive BRAF | 16 | cancer | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-6802949 | Signaling by RAS mutants | 16 | cancer; Noonan syndrome | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-6802946 | Signaling by moderate kinase activity BRAF mutants | 16 | cancer | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-9656223 | Signaling by RAF1 mutants | 15 | Noonan, Costello and LEOPARD syndromes; cancer; hypertrophic cardiomyopathy | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-6802952 | Signaling by BRAF and RAF1 fusions | 15 | cancer | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-6802948 | Signaling by high-kinase activity BRAF mutants | 10 | cancer | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-9725370 | Signaling by ALK fusions and activated point mutants | 9 | cancer | Signaling by ALK | kept: EIF2AK3, MAPK1, MAPK3, MAPK8, MAPK9, TYK2, ZAP70 not in the normal counterpart |
| R-HSA-5674400 | Constitutive Signaling by AKT1 E17K in Cancer | 9 | cancer | PIP3 activates AKT signaling | excluded: all kinases in the normal counterpart |
| R-HSA-9670439 | Signaling by phosphorylated juxtamembrane, extracellular and kinase domain KIT mutants | 8 | cancer | Signaling by SCF-KIT | excluded: all kinases in the normal counterpart |
| R-HSA-9664565 | Signaling by ERBB2 KD Mutants | 5 | cancer | Signaling by ERBB2 | excluded: all kinases in the normal counterpart |
| R-HSA-9665686 | Signaling by ERBB2 TMD/JMD mutants | 4 | cancer | Signaling by ERBB2 | excluded: all kinases in the normal counterpart |
| R-HSA-9652169 | Signaling by MAP2K mutants | 4 | cancer; cardiofaciocutaneous syndrome | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-9665348 | Signaling by ERBB2 ECD mutants | 3 | cancer | Signaling by ERBB2 | excluded: all kinases in the normal counterpart |
| R-HSA-9660537 | Signaling by MRAS-complex mutants | 3 | Noonan syndrome; esophageal carcinoma | RAF/MAP kinase cascade | excluded: all kinases in the normal counterpart |
| R-HSA-9842640 | Signaling by LTK in cancer | 3 | cancer; non-small cell lung carcinoma | Signaling by LTK | kept: MAPK1, MAPK3 not in the normal counterpart |
| R-HSA-9703648 | Signaling by FLT3 ITD and TKD mutants | 3 | cancer | FLT3 Signaling | kept: PIM1 not in the normal counterpart |

##### Inherited immunodeficiency (Reactome: "Diseases of Immune System", 3)

These assume a germline variant.

| Reactome ID | Pathway | Kinases | Disease (Reactome) | Normal counterpart | Default |
|---|---|---|---|---|---|
| R-HSA-5603027 | IKBKG deficiency causes anhidrotic ectodermal dysplasia with immunodeficiency (EDA-ID) (via TLR) | 3 | primary immunodeficiency disease | TAK1-dependent IKK and NF-kappa-B activation | excluded: all kinases in the normal counterpart |
| R-HSA-5602636 | IKBKB deficiency causes SCID | 3 | severe combined immunodeficiency | TAK1-dependent IKK and NF-kappa-B activation | excluded: all kinases in the normal counterpart |
| R-HSA-5603029 | IkBA variant leads to EDA-ID | 3 | primary immunodeficiency disease | TAK1-dependent IKK and NF-kappa-B activation | excluded: all kinases in the normal counterpart |

##### Cell-cycle defects (Reactome: "Diseases of mitotic cell cycle", 1)

This assumes a loss of RB1 function.

| Reactome ID | Pathway | Kinases | Disease (Reactome) | Default |
|---|---|---|---|---|
| R-HSA-9659787 | Aberrant regulation of mitotic G1/S transition in cancer due to RB1 defects | 4 | cancer | kept: no normal counterpart |

#### Infectious disease (`infectious_disease`, 7)

These assume a pathogen is present.

| Reactome ID | Pathway | Kinases | Disease (Reactome) | Default |
|---|---|---|---|---|
| R-HSA-9679506 | SARS-CoV Infections | 28 | coronavirus infectious disease | kept: no normal counterpart |
| R-HSA-9658195 | Leishmania infection | 22 | cutaneous leishmaniasis | kept: no normal counterpart |
| R-HSA-9839923 | Dengue Virus Infection | 15 | dengue disease | kept: no normal counterpart |
| R-HSA-9820952 | Respiratory Syncytial Virus Infection Pathway | 10 | RSV infectious disease | kept: no normal counterpart |
| R-HSA-5339562 | Uptake and actions of bacterial toxins | 7 | primary bacterial infectious disease | kept: no normal counterpart |
| R-HSA-162906 | HIV Infection | 6 | HIV infectious disease | kept: no normal counterpart |
| R-HSA-9635486 | Infection with Mycobacterium tuberculosis | 3 | tuberculosis | kept: no normal counterpart |

### Limitations

- **Coverage.** Reactome v2 covers 311 of the 415 UKAdb kinases that SIGNOR knows (307 with `include_disease = "none"`; SIGNOR pathways: 120). Kinases outside all tested pathways can never contribute.
- **Curated cut.** The depth per category is a choice; another cut gives other pathway sizes and other results.
- **Circularity (SIGNOR pathways only).** The network and the SIGNOR pathways are built from the same SIGNOR interactions, so well-curated SIGNOR pathways have a built-in advantage. Reactome is independent of SIGNOR.

## Details

### Test

One-sided hypergeometric test (Fisher's exact test for over-representation), per pathway:

`p = P(X ≥ k)`, with `X ~ Hypergeometric(N, K, n)`, computed as `phyper(k - 1, K, N - K, n, lower.tail = FALSE)`.

| Symbol | Where | Definition |
|---|---|---|
| N | parameters CSV, `background_size` | background: UKAdb kinases (UniProt) known to SIGNOR that are members of at least one tested pathway |
| K | pathways CSV, `pw_size_ukadb` | background kinases in this pathway |
| n | parameters CSV, `n_kin_tested` | network kinases (input kinases kept in the SIGNOR network) that are in the background |
| k | pathways CSV, `n_hits` | network kinases in this pathway |

- **Tested pathways:** K ≥ 3 (`min_pw_kin`). Pathways with K < 3 can never reach the 3-hit minimum, so they are not tested, not counted in the correction, and kinases that are only in such pathways are not in the background.
- **Multiple testing:** Benjamini–Hochberg over all tested pathways.
- **What is written:**
  - the HTML selector lists tested pathways with p < 0.05 and k ≥ 3 (`min_n_hits`), sorted by p; when more than 20 pass, only those with FDR < 0.3 (20 and 0.3 are fixed in `R/signor_pathways.R`); then one pathway per hit list (smallest p);
  - the CSV keeps tested pathways with p < 0.1;
  - the FDR values come from the correction over all tested pathways, not just the rows shown.

### Pathway table

- **Default: Reactome v2** (`reactome_v2_pathway_table.csv` in networkPlot, 706 pathways, all human UniProt members; 147 tested; 130 with the default rule for pathways with mutant/defect or infection). Built offline by `tools/build_reactome_pathway_table.R` from the Reactome flat files (`ReactomePathways.txt`, `ReactomePathwaysRelation.txt`, `UniProt2Reactome_All_Levels.txt`; Reactome release 97, downloaded 2026-10-22); the depth per category and the counts are in `data/reactome_v2_pathway_table_info.txt`. A pathway's members are all proteins annotated to it or to any pathway below it (`All_Levels`). Isoform suffixes are removed. Updating Reactome means re-running the builder and committing the new table.
- **Annotation** (`reactome_v2_pathway_annotation.csv` in networkPlot, written by the same builder), per pathway:
  - `category` (top-level Reactome category) and `parent_category` (direct parent pathway; stored for the planned pathway categorisation, not used in the outputs yet);
  - `is_in_disease`, `disease`, `normal_pathway`, `normal_pathway_id`: from the Reactome ContentService (`/data/query/<id>`), fetched at build time with pacing and retries, responses cached next to the flat files;
  - `disease_group`: `infectious_disease` under Reactome's "Infectious disease", `mutated_proteins` for the other flagged pathways;
  - `n_kin`, `min_3_kin`: kinases that could be network kinases (UKAdb kinases that SIGNOR knows), and whether there are ≥ 3 (= tested by the pipeline);
  - `n_kin_not_in_normal`, `kin_not_in_normal`: those kinases of a mutant/defect pathway that its normal counterpart (all its Reactome members) lacks;
  - `excluded_by_default`: the rule above (flagged, has a normal counterpart, no kinase of its own).
  Of the 706 pathways, 292 are flagged (11 infectious_disease, 281 mutated_proteins); of the 147 tested, 28 (7 + 21), 17 of them excluded by default. The pipeline applies the rule through `filter_disease_pathways()` before testing; `n_kin` / `min_3_kin` are for reading only (the pipeline counts itself, so another background is respected).
- **Cut rule:** depth is counted from the top, 1 = the top-level category. Pathways at the category's depth become the pathways of the set; leaves above that depth are kept as they are. Signal Transduction is cut per subcategory (e.g. Signaling by NOTCH at depth 1 = the subcategory itself, Signaling by Receptor Tyrosine Kinases and Signaling by WNT at depth 2). Reactome is not a strict tree: a pathway reachable on several routes is kept once.
- **Alternative: SIGNOR pathways** (`signor_pathway_table()`, from `getPathwayData.php?description&relations`, documented SIGNOR API): the `protein` and `fusion protein` entities appearing as source or target of a pathway's relations. Protein families, complexes, chemicals and phenotypes are not expanded. Pass it as `pathway_table`.
- **Replaceable:** the table is a parameter (`pathway_id`, `pathway_name`, `uniprot`), so another pathway collection can be used without code changes. Only one set is used per run.

### Kinase universe

The UKAdb 0.6.0 kinase table (`networkPlot::ukadb_kinases()`, 449 kinases: the kinases UKA can predict from the peptides on the chip), restricted to the 415 that SIGNOR knows (`getUniprotIDs.php`, cached). Intersected with the tested pathways of the pathway table (after the disease filter), this gives the background N.

### Why this background

Over-representation results depend strongly on the background. It should contain exactly the genes that could have ended up in the tested list (Wijesooriya et al. 2022, [PMID 35263338](https://pubmed.ncbi.nlm.nih.gov/35263338/)). Network kinases can only be UKA-predictable kinases that SIGNOR knows, and only kinases in a tested pathway can be hits. A genome-wide background would make kinase-rich pathways look enriched for any kinase list.

### Why not EASE, Enrichr or a genome-wide background

- **EASE (DAVID)** subtracts one hit before testing. On this small background it would remove almost everything (e.g. 3 of 3 hits: Fisher p 0.03, EASE p 0.24).
- **Enrichr** uses a genome-wide background, so kinase-dense pathways (e.g. axon guidance, Rho GTPases) dominate any kinase list.

Decision records: `docs/adr/0006-pathway-enrichment-fisher-ukadb-background.md` (test, background), `docs/adr/0007-reactome-v2-default-pathway-set.md` (pathway set, cut-offs), `docs/adr/0008-mutant-defect-pathways-normal-counterpart-rule.md` (pathways with mutant/defect or infection).

### References

- Hypergeometric / Fisher over-representation analysis:
  - Huang et al. 2009, *Nucleic Acids Res* ([PMID 19033363](https://pubmed.ncbi.nlm.nih.gov/19033363/))
  - Khatri et al. 2012, *PLoS Comput Biol* ([PMID 22383865](https://pubmed.ncbi.nlm.nih.gov/22383865/))
- **The same calculation in clusterProfiler:** `enricher()` → `enrichit::ora_gson()`, p-value via `R::phyper(count - 1, m, N - m, k, 0, 0)` ([source](https://github.com/YuLab-SMU/enrichit/blob/c495679bf408496df753d7c6e94164b524418f57/src/enrichit.cpp#L103)). Yu et al. 2012, *OMICS* ([PMID 22455463](https://pubmed.ncbi.nlm.nih.gov/22455463/)).
- **Benjamini–Hochberg:** Benjamini & Hochberg 1995, *J R Stat Soc B* 57:289–300 ([doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)).
- **Reactome:** Milacic et al. 2024, "The Reactome Pathway Knowledgebase 2024", *Nucleic Acids Res*; data CC BY 4.0 ([reactome.org](https://reactome.org)).
