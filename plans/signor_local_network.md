# SIGNOR local network

**Status:** accepted 2026-12-16. Chunk 1 approved 2026-12-17. Chunk 2 and the compartment fallback of chunk 3 are built and wait for review (S8). Open: compartments of the remaining kinases, once the SIGNOR website works again (S9).

## 1. Goal

Build the same **SIGNOR network** as today (core network + extra kinases attached through one bridge each, phenotypes, pathway selector; developed as the "hybrid network") without depending on live SIGNOR calls. Once verified, the local version replaces the API-based pilot as the pipeline default. Reproducing SIGNOR itself is not the goal: its search modes are only the input step, and the selection rules of the hybrid (ADR 0002, 0003) do not change.

How: take the relations from a **SIGNOR snapshot** (the downloaded SIGNOR network, stored in the repo) instead of live API calls, so runs are reproducible and work offline. SIGNOR's three search modes (connect, add bridge proteins, all) are computed locally with the rule the SIGNOR authors confirmed from their code (2026-11). The API stays available as a switchable source and as the reference for a **local–API drift check**, which shows when the snapshot or the rule needs refreshing.

## 2. Key decisions

- **Snapshot in the repo:** `data/`, gzipped (~7 MB), written by a builder script that is not called by the pipeline (like the Reactome v2 table). Source: the website's "download all data" export, human, tsv. It reads the live database and has `SCORE`, so it matches the API. The quarterly stable release files have no `SCORE` and are not used.
- **Switchable source:** `signor_source = "local"` (default) or `"api"`. Both give the same relation table, so everything downstream (hybrid, edge rule, enrichment, HTML) stays unchanged.
- **Local–API drift check, run by hand from time to time:** compares local and API results for levels 1–3 on fixed input sets. If they differ, rebuild the snapshot and rerun the check. A difference that remains after a fresh snapshot means the rule drifted.
- **Local rule = the SIGNOR authors' description of their code** (recorded in `docs/signor_networks.md`, "SIGNOR search modes"): no entity- or relation-type filter, no filter on `TAX_ID` (see "Organism"), self-loops removed only at level 2. The SIGNOR user guide says the same in other words: bridge mode searches all interactions of the seed entities, then "prunes nodes with degree one".
- **Organism is a parameter, default human:** `organism = "human" | "mouse" | "rat"`, the three networks SIGNOR offers (mouse and rat are the human network remapped by orthology). Only the human snapshot is built and stored now, because UKA inputs have human UniProt IDs. This is separate from the `tax_id` filter on the `TAX_ID` column: that is the experimental system of the evidence, and the human network's proteins are human whatever it says. Keeping only `TAX_ID` 9606 would drop 23% of the human relations (10,254 of 43,889, export of 2026-11-10) and no longer match the API.
- **`tax_id` filter, default none** (built 2026-12-16, works with both sources): keeps only relations observed in the given experimental systems. Applied to the level-1 and level-2 relations after they are read, so `LocalConnect` and the drift check stay unfiltered.
- **`min_edge_score`, default 0** (built 2026-12-16): optional minimum SIGNOR score for every relation, between input kinases as well as in bridges. No threshold by default, because a low score often means "little studied", not "wrong". The score is shown as edge faintness instead.
- **`min_abs_statistic`, default 0** (built 2026-12-16): optional minimum |kinase statistic| of an input kinase, for the SIGNOR network only. Not part of the input filter shared with PCSF. No general cutoff, because the scale differs between projects.
- **Live filters in the HTML** (built 2026-12-16): |kinase statistic| slider, score slider and tax ID checkboxes, for trying a filter without re-rendering. It only hides; a re-render also looks for other bridges and recalculates the pathway statistics. `spec_cutoff` is not in the page, because it changes the input kinases.
- **"Form complex" counts as stored** (tested 2026-11-10): a form-complex record ENTITYA → ENTITYB counts like any directed relation, (q, out) or (q, in). Of the four candidate counts, only "as stored" and "one undirected link" reproduced the API on 14 sets (8 random UKAdb-kinase sets of 10–80, plus 6 targeted). On 4 sets built to tell those two apart, only "as stored" matched. Counting form complex in both directions, or leaving it out, failed. The 4 deciding cases all have a complex as the query, so for kinase-only inputs the two readings give the same result.
- **Kinase universe from the snapshot:** "kinases known to SIGNOR" is currently one `getUniprotIDs.php` call. In local mode it becomes the UniProt IDs in the snapshot, provided the drift check shows the two sets are equal. The pathway enrichment itself is already local (Reactome v2 in `data/`). `getPathwayData.php` is only used when SIGNOR pathways are chosen as the pathway set, and stays an API call.
- **Compartments:** the website search page stays the source for the final node set. In addition, a saved **compartment table** for at least the UKAdb kinases goes into `data/`, built by script. Compartments don't depend on the other IDs in the query: in 38 saved lookups, 356 proteins appear more than once, always with the same compartment. The table is therefore built from the saved lookups.
- **Unknown compartment default:** a node without a known compartment (website offline and not in the compartment table, typically a bridge) is drawn in the cytoplasm band and marked as "compartment not known". The HTML legend explains the mark. This replaces today's separate "Compartment unknown" band, which today takes *every* node when the lookup fails.
- **Decision record:** ADR 0010 supersedes ADR 0001 ("SIGNOR via the REST API, no local copy"). ADR 0001 keeps its text; only its status changed, so the earlier decision and its reasons stay visible.

### Terms

Project terms are in [CONTEXT.md](../CONTEXT.md). The component names used in the requirements:

| Component | Meaning |
|---|---|
| `SignorPipeline` | our R code that turns the UKA results into SIGNOR networks and writes the HTML and CSVs: `run_signor_pipeline()` in `R/signor_pipeline.R`, a step of `run_network_pipeline()` (ADR 0011), including the hybrid builder in `R/signor_hybrid.R` |
| `LocalConnect` | new: computes SIGNOR's search modes from the SIGNOR snapshot (`R/signor_local.R`) |
| `SignorSnapshotBuilder` | new: script that downloads the SIGNOR snapshot |
| `CompartmentBuilder` | new: script that builds the compartment table |
| `LocalApiDriftCheck` | new: script that runs the local–API drift check |

| Term | Meaning |
|---|---|
| SIGNOR score | SIGNOR's confidence in a relation (field `SCORE`, 0.1–1); decides between bridge paths |
| SIGNOR snapshot | the downloaded SIGNOR network ("download all data", human) in `data/`, with its download date |
| SIGNOR source | where relations come from in a run: `local` (snapshot) or `api` |
| Local–API drift check | comparison of local and API results for levels 1–3 on fixed input sets |
| Compartment table | saved website compartments per UniProt ID, at least for the UKAdb kinases |

## 3. Requirements

### Snapshot
- R1: The `SignorSnapshotBuilder` (`tools/build_signor_snapshot.R`) shall download the "download all data" export of one organism (default human) and write `data/signor_human_snapshot.tsv.gz` and `data/signor_human_snapshot_info.txt` (download date, source URL, row count). It shall fail and write nothing if the export does not have the expected columns, `SCORE` and `SIGNOR_ID` included.
- R2: The `SignorPipeline` shall read the snapshot by column name and return the same columns and types as `signor_parse()` of an API response.

### Local search modes
- R3: For a set of query IDs, `LocalConnect` level 1 shall return every snapshot relation with both ends in the set, self-loops included.
- R4: `LocalConnect` level 2 shall keep as bridge every non-query entity with ≥ 2 distinct (query ID, direction) links: each relation X → q adds (q, in), q → X adds (q, out), several relations of the same directed pair count once, and a "form complex" record counts in its stored direction. It shall return every relation among query IDs and bridges, bridge–bridge included, with self-loops removed. Every entity type and relation type counts.
- R5: `LocalConnect` level 3 shall return every relation touching a query ID, self-loops included.
- R6: `LocalConnect` shall not filter by `TAX_ID`, entity type or relation type.
- R16: The `SignorPipeline` shall take `organism = "human" | "mouse" | "rat"` (default `"human"`) and use that organism's SIGNOR network, from the snapshot or through the API's `organism` parameter. If no local snapshot exists for the organism, then it shall stop and name the builder command.

### `tax_id` filter and edge display
- R17: Where `tax_id` is given, the `SignorPipeline` shall use only relations with one of these `TAX_ID` values, and state the filter in the HTML, `_pw_params.csv` and the file names. Default: no filter.
- R18: The network HTML shall show the `TAX_ID` of each relation when its edge is clicked, and the edges CSV shall have a `tax_id` column.
- R19: The network HTML shall draw up-regulation red, down-regulation blue, complex formation purple and unknown sign grey.
- R20: Where `min_edge_score` is above 0, the `SignorPipeline` shall only use relations that reach it, and state it in the HTML, `_pw_params.csv` and the file names.
- R21: The network HTML shall draw edges fainter the lower their SIGNOR score and thicker the more relations they have, and explain both and the score in a short note.
- R22: When a filter in the network HTML changes, the page shall hide the kinases below the minimum |kinase statistic|, the edges without a relation that passes both the minimum score and the tax ID checkboxes, and the nodes left without support (bridges and phenotypes: fewer than 2 shown neighbours; kinases: none), and state how many nodes and edges are shown.
- R23: Where `min_abs_statistic` is above 0, the `SignorPipeline` shall only use input kinases with at least this |kinase statistic|, and state it in the HTML, `_pw_params.csv` and the file names.

### Source switch
- R7: The `SignorPipeline` shall take `signor_source = "local" | "api"` (default `"local"`), and the hybrid builder shall get its level-1 and level-2 relations from that source.
- R8: The network HTML shall state the SIGNOR source used: snapshot download date, or API retrieval date.
- R9: While `signor_source = "local"`, the `SignorPipeline` shall need no SIGNOR API call for relations or for the kinase universe.

### Kinase universe
- R10: While `signor_source = "local"`, the kinase universe shall be UKAdb kinases ∩ UniProt IDs in the snapshot.

### Compartments
- R11: The `CompartmentBuilder` (`tools/build_signor_compartments.R`) shall write `data/signor_compartments.csv` (`uniprot`, `compartment`, retrieval date) from the saved website lookups, keeping proteins already in the table. Once the website works again, it shall also fetch the UKAdb kinases still missing (S9).
- R12: The `SignorPipeline` shall take each node's compartment from the website lookup if it succeeds, otherwise from the compartment table.
- R13: If a node's compartment is known from neither source, then the network HTML shall draw it in the cytoplasm band with a "compartment not known" mark, and the legend shall explain the mark. The nodes CSV shall say `compartment = cytoplasm (not known)`.

### Local–API drift check
- R14: The `LocalApiDriftCheck` (`tools/check_signor_local_vs_api.R`) shall compare, for fixed input sets (the 3 review networks, the 2 inputs the rule was first verified on, and the 4 form-complex test sets), local and API results for levels 1–3 by `SIGNOR_ID`, and the snapshot's UniProt IDs with `getUniprotIDs.php`. It shall write a dated summary (relations only local / only API / equal, per level and input set) to `review/signor_drift/` and say whether a snapshot rebuild is needed.

### Docs
- R15: `docs/signor_networks.md` shall describe the snapshot, the source switch, the drift check, and the compartment fallback.

## 4. Implementation

### Chunk 1: snapshot and local search modes
- S1 (R1): `tools/build_signor_snapshot.R`; run it and commit the snapshot + info file. **Done** (2026-12-16, 43,999 relations).
- S2 (R2–R6): `R/signor_local.R`: `signor_snapshot()` (read, cached in the session) and `signor_connect_local(ids, level)`. Tests in `tests/` on a toy relation table: bridge with two inputs, with A → X + X → A, with duplicate records of one pair only (rejected), bridge–bridge relation returned, self-loops per level. **Done** (`tests/test_signor_local.R`).
- S3 (R14): `tools/check_signor_local_vs_api.R`; run it on today's snapshot. **Done:** 27 of 27 comparisons identical to the API in all 28 fields; on the snapshot of 2026-11-10 it reports the relations added since.
- S4: **USER checkpoint:** review the drift result, commit chunk 1. **Approved** (2026-12-17).

### Chunk 2: source switch and kinase universe
- S5 (R7, R9, R10, R16): `signor_source` and `organism` in `run_signor_pipeline()` / `signor_hybrid_network()`; local kinase universe. The web-compartment cross-check compares against the same source's level 1. **Done** (`signor_search()`, `signor_known_proteins()` in `R/signor_local.R`).
- S6 (R8): source line in the HTML. **Done**; also in `_pw_params.csv` and `params.csv`.
- S7: re-render the review set with `"local"` and `"api"`; outputs must be identical apart from the source line. **Done** (spec 0.7 and 1); relations are sorted by SIGNOR ID so that row order and drawing match too.
- S8: **USER checkpoint:** review, commit chunk 2.

### Chunk 3: compartments
- S9 (R11): `tools/build_signor_compartments.R` on the saved lookups. **Done:** 411 proteins, 312 of 415 kinases. **Open:** once the website search page works again (still HTTP 500 on 2026-12-17): find the largest batch the page accepts and fetch the 103 missing kinases.
- S10 (R12, R13): fallback order + "not known" mark in layout, legend and nodes CSV; tests. **Done.**
- S11: re-render the review set once online and once with the website blocked. **Done** for blocked; online waits for the website.
- S12 (R15): docs; **USER checkpoint**, then commit.

### Done ahead of chunk 1
- S0 (R17–R23): `tax_id` filter, tax ID on edges, edge colours, `min_edge_score`, `min_abs_statistic`, score as edge faintness, live filters; readme, docs and `plot_networks.Rmd`.

## 5. Verification

- V1 (R1): the builder on a truncated or column-shifted export fails without writing files.
- V2 (R3–R6): toy-table tests in `tests/` pass (R 4.3.0).
- V3 (R3–R5, R14): drift check: local = API by `SIGNOR_ID` for levels 1–3 on all fixed input sets (or each difference explained).
- V4 (R10, R14): snapshot UniProt IDs = `getUniprotIDs.php`, or the difference listed and the kinase universe unchanged on the review set.
- V5 (R7, R8): review set rendered with `"local"` and `"api"` gives identical nodes / edges CSVs; HTML differs only in the source line.
- V9 (R17–R23): `tests/test_signor_pipeline.R`; the review set keeps the same nodes without a filter; the live filter shows the same number of nodes as the same rule computed in R.
- V8 (R16): `organism = "mouse"` without a snapshot stops with the builder command; an API connect query with `organism = "mouse"` and mouse UniProt IDs returns relations.
- V6 (R9): a `"local"` run with signor.uniroma2.it blocked builds all review networks.
- V7 (R12, R13): with the website blocked, UKAdb kinases keep their saved compartments; other nodes are in the cytoplasm band with the mark and legend entry.

## 6. Rejected approaches

- **Stable release files as the snapshot:** no `SCORE` column (needed for path choice), and older than the live data the API returns.
- **Snapshot in the user cache only:** each machine could hold a different SIGNOR version, so runs would not be reproducible.
- **Local only, API dropped:** without the API there is no way to notice rule drift.
- **Edge score as line width ("bolder"):** high-score edges dominate and cover the labels in dense networks; opacity makes them lighter instead.
- **Filtering relations by `TAX_ID` = human by default** (available as an option): it would remove relations between human proteins that were observed in mouse, rat or in-vitro experiments, not foreign proteins.
- **Counting "form complex" in both directions, or not at all, for bridges:** neither reproduced the API (tested 2026-11-10).
- **Separate "Compartment unknown" band:** when the website lookup failed, it moved *every* node there, so the layout loses all bands.
