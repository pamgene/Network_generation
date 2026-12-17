# Network_generation

User guide: [readme.md](readme.md). Terms: [CONTEXT.md](CONTEXT.md). Decisions: [docs/adr/](docs/adr/).

## Refreshing the SIGNOR data

After downloading a new SIGNOR snapshot (`tools/build_signor_snapshot.R`), also run `tools/build_signor_compartments.R`: it fetches the compartments of proteins not yet in `data/signor_compartments.csv`. Without it, new proteins are drawn in the cytoplasm and marked `*`. Commit both data files together.

## Planned, not built yet

- **Default pathways = selected in both** (user decision, 2026-12-16). Pathways selected from the network *and* directly from the UKA results should become the default. Now the default is network only, and `uka_pathways <- TRUE` in `plot_networks.Rmd` adds the UKA result separately; nothing combines the two yet. Remind the user when work on the pathway step starts. Why: [docs/pathway_enrichment_network_vs_uka.md](docs/pathway_enrichment_network_vs_uka.md).

## Known duplicated code (checked 2026-12-16)

| What | Where | Decision |
|---|---|---|
| Reading and filtering UKA files | `R/signor_input.R` and networkGen (`load_uka_dataset_files()`, `prep_uka()`, `uka_top()`) | Keep: SIGNOR must run without networkGen ([ADR 0004](docs/adr/0004-signor-pipeline-independent-of-networkgen.md)). Change both together. |
| PCSF folder name | `pcsf_folder_name()` in `R/network_pipeline.R` and networkGen's `build_param_folder()` | Keep: networkGen doesn't return the name; `tests/test_network_pipeline.R` checks that both match. |
| `prep_sens()` (drug sensitivity data) | networkGen and networkScore | Merge later: same main part, but they expect different column names. |
| `make_golden_score_kinase()` and `make_golden_score_full()` share several identical blocks | networkScore | Merge when next working on the scores. |
