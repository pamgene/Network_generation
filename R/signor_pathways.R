# Pathways of the SIGNOR networks. The test itself is networkPlot's enrich_network(), the same as for PCSF
# networks (ADR 0009): one-sided Fisher + BH on Reactome v2, only the network's kinases are tested.
# This file holds what is SIGNOR's: the background (UKAdb kinases that SIGNOR knows), SIGNOR's own
# pathways as an alternative pathway set, and the texts of the pathway selector in the network page.
# Needs networkPlot (>= 0.2.0) and R/signor_connect.R (signor_get).

SIGNOR_PATHWAY_URL <- "https://signor.uniroma2.it/getPathwayData.php?description&relations"
SIGNOR_UNIPROT_URL <- "https://signor.uniroma2.it/getUniprotIDs.php"

# Cut-offs (R36, R37), passed to networkPlot; the selector note in the page names them
PATHWAY_CSV_P <- 0.1        # pathways CSV: p < 0.1
SELECTOR_P    <- 0.05       # HTML selector: p < 0.05 and >= min_n_hits network kinases ...
SELECTOR_MAX  <- 20         # ... and, when more than 20 pass that,
SELECTOR_FDR  <- 0.3        # ... also FDR < 0.3

# Pathway enrichment of a SIGNOR network: networkPlot::enrich_network() on its nodes table (id = UniProt
# ID, name, role; only role "kinase" is tested). signor_ids: the proteins SIGNOR knows; the background is
# the UKAdb kinases among them that are in a tested pathway. `...`: min_n_hits, min_pw_kin,
# include_disease, universe. Returns enrich_network()'s list: enrichment (every pathway), pathways (the
# pathways CSV: tested, p < 0.1; in_selector = selected, one per hit list), params (the parameters CSV).
signor_enrichment <- function(nodes_tab, signor_ids, pathway_table = networkPlot::reactome_v2_pathway_table(), ...) {
  networkPlot::enrich_network(nodes_tab, pathway_table = pathway_table, interactome_ids = signor_ids,
                              source = "kinases of the SIGNOR network", csv_p_cutoff = PATHWAY_CSV_P,
                              selector_p = SELECTOR_P, selector_max = SELECTOR_MAX, selector_fdr = SELECTOR_FDR, ...)
}

# Alternative pathway table: SIGNOR's curated pathways, one row per pathway-protein pair, from the
# proteins (and fusion proteins) in each pathway's relations. Cached in cache_dir.
# Columns: pathway_id, pathway_name, uniprot. A pathway without an ID uses its name as ID.
signor_pathway_table <- function(cache_dir = signor_cache_dir()) {
  res <- signor_get(SIGNOR_PATHWAY_URL, cache_dir, timeout = 300)
  body <- res$body
  lines <- sub("\r$", "", strsplit(body, "\n", fixed = TRUE)[[1]])
  head <- grep("^pathway_id\tpathway_name\tentitya\t", lines)
  if (length(head) != 1) stop("unexpected getPathwayData.php response (no relation table header)")
  cols <- strsplit(lines[head], "\t", fixed = TRUE)[[1]]
  rows <- strsplit(lines[(head + 1):length(lines)], "\t", fixed = TRUE)
  # descriptions / sentences may contain line breaks: keep rows that start a full relation
  rows <- lapply(rows[lengths(rows) >= 12 & lengths(rows) <= length(cols)], function(r) {
    r <- r[seq_along(cols)]; r[is.na(r)] <- ""; r })
  rel <- stats::setNames(as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE), cols)
  side <- function(type, id, db) tibble::tibble(pathway_id = rel$pathway_id, pathway_name = rel$pathway_name,
                                               type = rel[[type]], uniprot = rel[[id]], db = rel[[db]])
  tab <- dplyr::bind_rows(side("typea", "ida", "databasea"), side("typeb", "idb", "databaseb")) %>%
    dplyr::filter(type %in% c("protein", "fusion protein"), db == "UNIPROT", nzchar(uniprot)) %>%
    dplyr::mutate(pathway_id = ifelse(nzchar(pathway_id), pathway_id, pathway_name)) %>%
    dplyr::distinct(pathway_id, pathway_name, uniprot)
  attr(tab, "pathway_set") <- sprintf("SIGNOR pathways (%s), downloaded %s", SIGNOR_PATHWAY_URL,
                                      substr(res$retrieved, 1, 10))
  tab
}

# UniProt IDs of every protein SIGNOR knows (one call, cached).
signor_uniprot_ids <- function(cache_dir = signor_cache_dir()) {
  ids <- strsplit(signor_get(SIGNOR_UNIPROT_URL, cache_dir)$body, "[\r\n\t ,]+")[[1]]
  unique(ids[nzchar(ids)])
}

# The kinases a SIGNOR network can contain: UKAdb kinases that SIGNOR knows.
signor_kinase_universe <- function(cache_dir = signor_cache_dir()) {
  intersect(networkPlot::ukadb_kinases()$uniprot, signor_uniprot_ids(cache_dir))
}

# Selector label of a pathway: rank by p, name, hits / pathway's background kinases, p and FDR. The
# rank prefix keeps the selector in p-value order; commas are removed because visNetwork splits
# multi-pathway node values on ",".
pathway_selector_label <- function(enrichment) {
  sprintf("%02d. %s (%d/%d | p %s | FDR %s)", seq_len(nrow(enrichment)), gsub(",", " ", enrichment$pw_name),
          enrichment$n_hits, enrichment$pw_size_ukadb,
          trimws(formatC(enrichment$p_value, digits = 2, format = "g")),
          trimws(formatC(enrichment$fdr, digits = 2, format = "g")))
}

# Note next to the HTML selector: which rule applied (R37) and what the numbers are.
pathway_selector_note <- function(enrichment, min_n_hits = 3) {
  pass <- enrichment$status == "tested" & enrichment$n_hits >= min_n_hits & enrichment$p_value < SELECTOR_P
  n_pass <- sum(pass, na.rm = TRUE)
  rule <- if (n_pass > SELECTOR_MAX) {
    sprintf("%d pathways have p < %g and at least %d network kinases. As these are more than %d, only those with FDR < %g are listed, lowest p first.",
            n_pass, SELECTOR_P, min_n_hits, SELECTOR_MAX, SELECTOR_FDR)
  } else sprintf("The list shows pathways with p < %g and at least %d network kinases, lowest p first. FDR is shown but not used to select them.",
                 SELECTOR_P, min_n_hits)
  paste(rule, if (any(!is.na(enrichment$also_matches))) "Pathways with exactly the same kinases are listed once; the pathways CSV names the others (also_matches).",
        "Example: (12/19 | p | FDR) = 12 of the pathway's 19 kinases that UKA can predict are in this network.",
        "All pathways with p < 0.1 are in the pathways CSV.")
}
