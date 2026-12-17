# Never sourced -- only here so renv::snapshot() records packages the
# workflow needs at runtime but no script loads directly.

# networkPlot Suggests, required for the heatmaps
library(ComplexHeatmap)
library(circlize)

# golden / kinase-only permutation scores
library(networkScore)

# SIGNOR causal networks (R/signor_*.R) -- called via pkg::,
# listed so the set stays explicit
library(httr)
library(digest)
library(visNetwork)
library(DT)
