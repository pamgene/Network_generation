---
status: accepted
date: 2026-10-21
---

# The SIGNOR pipeline is independent of networkGen and filters the UKA data itself

The SIGNOR step runs next to PCSF in `plot_networks.Rmd`, but it doesn't call networkGen, because client projects may later drop networkGen. It receives the same input-filter parameters (`spec_cutoff`, `perc_cutoff`, `rank_uka_abs`) and applies its own copy of networkGen's `uka_top()` filtering. This duplication is deliberate. A check in `docs/signor_pcsf_comparison/` confirms that both filters select the same kinases. The other PCSF parameters (b, w, STRING version) don't apply to SIGNOR.

## Consequences

If networkGen's input filtering changes, the SIGNOR filter must be changed to match, and the equivalence check rerun.

Until 2026-12-16 the SIGNOR step didn't call networkPlot either. Now it uses networkPlot for the pathway enrichment and the heatmaps (ADR 0009). networkPlot itself doesn't need networkGen for that.
