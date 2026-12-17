---
status: accepted
date: 2026-10-21
---

# The pipeline writes only the final SIGNOR network into the results tree

Per comparison, the SIGNOR results folder (layout: ADR 0011) gets:
- an HTML file and the nodes and edges CSVs in `network/`;
- the pathways and pathway-enrichment-parameters CSVs, and since ADR 0011 the pathway heatmaps (PNG), in `pathways/`.

Nothing else is written: no raw SIGNOR responses (not even for traceability), no xlsx, no separate connect network. The response cache lives in the R user cache directory. Evidence stays traceable because the edges CSV has one row per SIGNOR relation, with PMID, sentence and SIGNOR ID. Output names say `signor_net`; "hybrid" is only the development name.

## Considered options

- **Raw level-1/level-2 responses and an xlsx next to the network** (rejected): clutter for the user. The edges CSV already carries the evidence.
