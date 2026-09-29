# Never sourced -- only here so renv::snapshot() records packages the
# workflow needs at runtime but no script loads directly.

# networkPlot Suggests, required for enrichment and heatmaps
library(enrichR)
library(ComplexHeatmap)
library(circlize)

# golden / kinase-only permutation scores
library(networkScore)
