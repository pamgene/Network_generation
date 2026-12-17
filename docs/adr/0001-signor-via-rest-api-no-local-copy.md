---
status: superseded by ADR 0010
date: 2026-10-21
---

# SIGNOR data comes from its REST API; we don't re-implement SIGNOR's algorithms

Every SIGNOR node and relation comes from SIGNOR's own API: `getData.php?type=connect`, level 1 (connect) and level 2 ("add bridge proteins"). Only our selection logic on top of those responses is local. We reverse-engineered SIGNOR's bridge rule and it matched SIGNOR's output exactly on 2 test inputs, but the rule is not documented and could change, so we don't run it ourselves.

## Considered options

- **Local re-implementation of the bridge rule** (rejected): exact today, but would silently drift when SIGNOR changes its server code.
- **OmniPath's copy of SIGNOR** (rejected): an older snapshot that lacks most evidence fields (residue, sentence, score, SIGNOR ID) and maps families/complexes differently.
- **PhosphoSIGNOR** (rejected): a phosphorylation-only subset of SIGNOR. On 13 UKA comparisons it found no kinase SIGNOR missed, and it kept fewer.

## Consequences

The pipeline needs network access to signor.uniroma2.it. Results can change with SIGNOR releases (roughly quarterly).
