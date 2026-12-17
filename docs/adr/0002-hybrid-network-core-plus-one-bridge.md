---
status: accepted
date: 2026-10-21
---

# The SIGNOR network is SIGNOR's connect core plus extra kinases attached through one bridge each

SIGNOR "connect" keeps only about half of the UKA input kinases. Its "add bridge proteins" mode keeps more but floods the network: 22 inputs gave 100 nodes and 727 relations. So we start from the connect core and attach each **extra kinase** (input kinase reached only by the bridged network) through exactly one bridge. This runs in rounds; leftover extra kinases form separate modules. On 13 comparisons the result kept a median of 80% of inputs.

## Considered options

- **SIGNOR bridge mode as is** (rejected): too many nodes that don't help interpretation.
- **PCSF on the SIGNOR interactome** (rejected): needs the full SIGNOR dataset (the bulk endpoint is broken), treats edges as undirected, and brings back chains of hidden nodes.
- **Shortest-path or propagation methods** (rejected): established, but much harder to explain why a protein is in the network.
