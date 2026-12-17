# Pathway enrichment: network first, or directly on UKA data?

The same pathway enrichment (one-sided Fisher + BH, Reactome v2, `networkPlot::enrich_kinases()`) runs in two places:

- **Network first:** on the input kinases that are still in the PCSF (or SIGNOR) network (`enrich_network()`).
- **UKA mode:** on all input kinases of a comparison, without a network (`enrich_uka()`).

Both start from the same input kinases (same input filter, `networkGen::uka_top()`).

## What changes between the two

The test uses four numbers per pathway: N (background), K (the pathway's kinases in the background, `pw_size_ukadb`), n (tested kinases in the background) and k (hits, `n_hits`).

- **N and K hardly change.** The background is UKAdb ∩ interactome ∩ tested pathways in both. STRING knows 445 of the 449 UKAdb kinases, so N is 312 for PCSF networks and 313 in UKA mode, and K is the same.
- **n and k change.** The network step removes input kinases, so n is smaller. For every pathway, the network's hits are a subset of the UKA-mode hits.
- **So the network step does not change the background. It changes the tested list,** and not at random (see below).

## What the network step removes

Measured on 10 comparisons (Blanco_MA_Pr01: 9, Oxford_Taylor_PK_Pr01: 1; spec 0.7, STRING 12.5), 2026-10-30. PCSF dropped 181 of 792 input kinases (23 %):

| | dropped by PCSF | kept |
|---|---|---|
| median STRING degree | 74 | 198 |
| in ≥ 1 Reactome v2 pathway | 55 % | 84 % |
| another kinase of the same UKA family is in the network | 34 % | 73 % |

Dropped kinases are poorly connected and poorly annotated: e.g. WNK4, CILK1, CIT, MAP3K15, PIM3, TXK, NEK11, STK32C. 45 % of them aren't in any tested pathway, so they never counted in the test anyway.

Effect on the selected pathways (selector: p < 0.05, ≥ 3 hits):

| | pathways selected |
|---|---|
| network first | 111 |
| UKA mode | 89 |
| in both | 84 |
| network first only | 27 (e.g. TCR signaling, Platelet activation, Signaling by NTRKs, Signaling by ALK fusions, S Phase, Mitochondrial biogenesis) |
| UKA mode only | 5 (MAPK1/MAPK3 signaling, Neutrophil degranulation, Caspase activation via extrinsic apoptotic signalling, Signaling by CSF3, Dengue Virus Infection) |

Network first is more lenient in practice, but not always: in one comparison UKA mode selects more (5 vs 4).

## SIGNOR networks

The tables above are for PCSF. The same comparison for SIGNOR networks (13 comparisons, spec 0.7, 2026-12-16, `docs/signor_pcsf_comparison/checks/10_network_first_vs_uka_signor.R`), with the same background for both:

- **The network step removes 230 of 1163 input kinases (20 %).** SIGNOR doesn't know 96 of them at all. 47 % of the dropped kinases are in a Reactome v2 pathway, against 83 % of the kept ones.
- **Selected pathways:** network first 191, UKA mode 165, in both 150. Only network first: 41 (e.g. Generic Transcription Pathway, ESR-mediated signaling). Only UKA mode: 15 (e.g. Signaling by Rho GTPases, in 4 comparisons).

So the pattern is the same as for PCSF, and so is the advice below.

## Why network first is more lenient

The same holds for SIGNOR, which is curated from articles: little-studied kinases have few or no relations in it. PCSF keeps kinases that are well connected in STRING. STRING's edges come partly from curated pathway databases (Reactome among them) and from text mining. So the kinases PCSF keeps are, by construction, the ones that share pathways. Removing kinases outside the pathways raises k/n for the pathways the remaining kinases share. The test assumes the tested kinases are a random draw from the background; after the network step they are not. Network-first p-values are therefore optimistic: part of the extra significance comes from the selection, not from the data.

## The trade-off

- **Pro network first: it may remove UKA false positives.** UKA has no information on the model system. Similar kinases can both score as specific when only one makes sense for the sample. For poorly characterised kinases, UKA's kinase-substrate links rely more on predictions. 34 % of the dropped kinases have a family member that stays in the network, which fits "one of two similar kinases removed".
- **Against network first: what it removes is chosen by annotation, not by relevance.** PCSF has no model-system information either. It removes poorly studied kinases whether they are wrong or real. Enrichment then rests on the well-studied hub kinases, which also dominate Reactome, so the literature bias is counted twice.
- **Against network first, for the enrichment: lost kinases matter less than they seem.** A dropped kinase outside every tested pathway never counted. The cost is mainly the circularity above, not the lost kinases.
- **Against UKA mode: similar kinases inflate it too.** Similar kinases usually sit in the same pathways, so two co-predicted similar kinases count as two hits. This happens in both modes, and the network step only partly removes it.

## Which to use

- **Default: network first.** The pipeline's pathway result is the enrichment of the network's input kinases (`enrich_network()`). It is the same enrichment the network HTML's pathway selector and the heatmaps show. The network step may remove UKA false positives (see "The trade-off").
- **Read its p-values as optimistic.** The network step selects kinases that share pathways, so the test's null is not exact. A pathway selected only network-first may come from hub kinases.
- **UKA mode as a check (`uka_pathways <- TRUE` in `plot_networks.Rmd`).** A pathway selected in both is the most robust. One selected only in UKA mode rests on kinases the network dropped.
- **If model-system false positives are the concern, address them directly:** filter the input kinases by expression in the model system, or count each kinase family once per pathway. The network step doesn't use that information.

## Planned

Later, the default should be the pathways selected **in both**: from the network and directly from UKA (decided 2026-12-16, not built yet). Until then: network first, with UKA mode as an optional check.
