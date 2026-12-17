---
status: accepted
date: 2026-12-16
---

# One pipeline runs SIGNOR and PCSF independently, each with its own results folder

`run_network_pipeline()` goes through the same steps for every network method: folders, networks, pathways, heatmaps. Before, the SIGNOR step wrote into folders that only a PCSF build created, so SIGNOR, the default network, couldn't be made alone.

- **Own folder per method,** next to each other in `results/<project>/`, named only after the method's own settings: `networks_signor_spec0.7/` for SIGNOR; PCSF keeps the name networkGen gives (`spec0.7_string_12.5_ukaabs1_b1_w2/`).
- **SIGNOR folder:** `network/` holds everything from network generation (HTML, nodes, edges), `pathways/` the pathway CSVs and `heatmaps/`. Filters (`_stat0.5`, ...) are in the folder name, not in the file names.
- **Methods don't need each other.** A SIGNOR network needs neither networkGen nor a PCSF network (ADR 0004); both methods use networkPlot for pathways and heatmaps.
- **Heatmaps for every method.** They are drawn by networkPlot from the selected pathways and the nodes' kinase statistic. The SIGNOR pathways CSV got the columns `category` and `in_selector` for this.

## Considered options

- **One folder shared by SIGNOR and PCSF, with networkGen's name** (rejected): the name held PCSF settings (STRING version, `b`, `w`) that mean nothing for SIGNOR, and trying several `b` or `w` values copied the same SIGNOR network into each folder.
- **Enrich again in the heatmap step** (rejected): the heatmap could then show other pathways than the network page.

## Consequences

- SIGNOR and PCSF networks of the same input kinases are in neighbouring folders, not in one.
- Results made before 2026-12-16 keep the old layout (`<parameter folder>/causal_networks/`); `plot_signor_heatmaps()` doesn't read them.
