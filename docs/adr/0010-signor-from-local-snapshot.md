---
status: accepted
date: 2026-12-16
supersedes: 0001
---

# SIGNOR relations come from a snapshot in the repo, searched locally; the API becomes the reference

The SIGNOR network is built from a downloaded copy of SIGNOR (`data/signor_human_snapshot.tsv.gz`, the website's "download all data" export). SIGNOR's search modes (connect, add bridge proteins, all) are computed by our own code (`R/signor_local.R`). ADR 0001 rejected this because the bridge rule was undocumented and could drift silently. Both objections are answered: the SIGNOR authors confirmed the rule from their code (2026-11), and a local–API drift check (`tools/check_signor_local_vs_api.R`) compares our results with the API whenever we run it. On the first snapshot, all 27 comparisons (9 input sets, 3 search modes) were identical to the API in every field.

## Considered options

- **API only** (ADR 0001, superseded): runs need the SIGNOR server, and results change without notice. Between 2026-11-10 and 2026-12-16 SIGNOR changed the score of almost half the relations in our test sets, and the score decides which bridge is chosen.
- **Local only, API dropped** (rejected): nothing would show when the rule changes.
- **Snapshot in the user cache** (rejected): each machine could hold a different SIGNOR version.
- **Stable SIGNOR release files as the snapshot** (rejected): they have no score, which the path choice needs.

## Consequences

- The relation source becomes a setting, `signor_source = "local"` (default) or `"api"`. Until that switch is built (`plans/signor_local_network.md`, chunk 2), the pipeline still uses the API.
- Runs are reproducible for a given snapshot. Someone has to refresh it: run the drift check from time to time, and the builder when it reports differences.
- The snapshot adds about 7 MB to the repo per refresh.
- Node compartments still come from the SIGNOR website, with a saved table as fallback (chunk 3).
