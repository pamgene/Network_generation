---
status: accepted
date: 2026-10-21
---

# Pathway enrichment: our own one-sided Fisher + BH on a UKAdb-kinase background, SIGNOR pathways in version 1

SIGNOR offers no enrichment API, so we compute it ourselves:
- **Test:** `phyper` + Benjamini–Hochberg, ≥ 3 hits; the same calculation as clusterProfiler's `enricher()`.
- **What is tested:** the network's kinases only.
- **Background:** the UKAdb kinases that appear in the pathway table, i.e. what the chip could have detected.
- **Pathway table:** a parameter. Version 1 uses SIGNOR's own pathways, which cover only 124 of the 449 UKAdb 0.6.0 kinases.

This strict setup rarely finds anything: only 1 of 26 test networks had a significant SIGNOR pathway. We accept that as the honest result rather than inflating significance.

**Amendment, 2026-10-21: FDR is reported, not used as a filter.** Only pathways with ≥ 3 background kinases are tested; smaller ones can never reach 3 hits and would only make BH harsher. The HTML lists every tested pathway with p < 0.05 and ≥ 3 network kinases, sorted by p, with FDR shown.

Why FDR is too strict here:
- **Weak p-values even for perfect hits.** SIGNOR pathways hold a median of only 4 of the 124 background kinases, so a pathway fully present in the network still only reaches p ≈ 0.001–0.01.
- **A harsh correction.** BH over ~80 tested pathways needs p < ~0.0006.
- **The signal is there but hidden.** In the 26 test networks, 25 had pathways with raw p < 0.05 and ≥ 3 hits, often recurring across projects, but only 1–2 passed FDR < 0.05 (8 of 112 networks in the full UKA scan).

An FDR gate would hide most of that signal.

## Considered options

- **Enrichr / genome-wide background** (rejected): makes any kinase list look enriched in kinase-rich pathways; SIGNOR pathways can't be loaded as a library.
- **All proteins in SIGNOR pathways as background** (rejected): still favours kinase-heavy pathways for a kinase-only list.
- **EASE score (DAVID)** (rejected): on this small background it would usually leave no pathway at all (3 of 3 hits: Fisher p 0.03 vs EASE 0.24).
- **SignaLink 3 pathways** (rejected): 72% kinase coverage, but only 13 very broad pathways; 3 of 26 networks significant.

## Consequences

Expect empty pathway selectors in most projects until a better pathway set is chosen; that comes next on the roadmap, followed by a topology-based method. Known bias: the network and the SIGNOR pathways are built from the same SIGNOR relations.
