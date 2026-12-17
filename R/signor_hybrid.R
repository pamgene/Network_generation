# SIGNOR hybrid network: the connect core (level 1) plus the "extra kinases" that only the
# bridged network (level 2) reaches, each attached through one bridge. Spec and rules:
# plans/signor_hybrid_network.md (R1-R15), docs/signor_networks.md.
#
# Every node and relation comes from the two SIGNOR API responses; only the selection is ours.
# hybrid_build() is the pure selection step (no API), so it can be tested on a hand-built
# relation table (tests/test_signor_hybrid.R). Needs R/signor_connect.R to be sourced first.

# R4: entity types a bridge may have. Anything else (drugs, antibodies, stimuli, unknown future
# types) is never a bridge. Phenotype and pathway were added in plan chunk 2.
BRIDGE_TYPES_ALLOWED  <- c("protein", "fusion protein", "complex", "proteinfamily", "chemical", "chemical_chebi",
                           "mirna", "ncrna", "snrna", "trna", "rrna", "phenotype", "pathway")
BRIDGE_TYPES_EXCLUDED <- c("smallmolecule", "smallmolecule_chebi", "antibody", "stimulus")
BRIDGE_TYPES_PROTEIN  <- c("protein", "fusion protein")
PATH_MODE_DIRECTED <- "directed"
PATH_MODE_COMPLEX  <- "form complex (last resort)"

# All entities of a relation table: id, name, type (first seen).
hybrid_entities <- function(rel) {
  dplyr::bind_rows(dplyr::select(rel, id = IDA, name = ENTITYA, type = TYPEA),
                   dplyr::select(rel, id = IDB, name = ENTITYB, type = TYPEB)) %>%
    dplyr::distinct(id, .keep_all = TRUE)
}

# Path edges (R7). `directed`: u -> v over relations of tiers 1-4, score = max SCORE, tier = best.
# `any`: the same plus form complex relations (tier 5), usable in either orientation.
hybrid_edge_tables <- function(rel) {
  summarise_edges <- function(x) x %>%
    dplyr::group_by(from, to) %>%
    dplyr::summarise(score = max(score), tier = min(tier), .groups = "drop")
  r <- dplyr::transmute(rel, from = IDA, to = IDB, score = dplyr::coalesce(SCORE, 0), tier = evidence_tier)
  directed <- summarise_edges(dplyr::filter(r, tier <= 4))
  cx <- dplyr::filter(r, tier == 5)
  any <- summarise_edges(dplyr::bind_rows(directed, cx, dplyr::rename(cx, from = to, to = from)))
  list(directed = directed, any = any)
}

# Candidate paths E -> X -> T ("out") and T -> X -> E ("in") (R5) over one edge table, with the
# R8 ranking columns. On equal edge scores the edge with the worse tier counts as the weaker one.
hybrid_candidates <- function(edges, extras, targets, bridge_ok, bridges_in, ent, mode) {
  e1 <- function(f, t) dplyr::filter(edges, from %in% f, to %in% t)
  out <- dplyr::inner_join(
    dplyr::rename(e1(extras, bridge_ok), E = from, X = to, s1 = score, t1 = tier),
    dplyr::rename(e1(bridge_ok, targets), X = from, T = to, s2 = score, t2 = tier),
    by = "X", relationship = "many-to-many") %>% dplyr::mutate(direction = "out")
  inn <- dplyr::inner_join(
    dplyr::rename(e1(targets, bridge_ok), T = from, X = to, s1 = score, t1 = tier),
    dplyr::rename(e1(bridge_ok, extras), X = from, E = to, s2 = score, t2 = tier),
    by = "X", relationship = "many-to-many") %>% dplyr::mutate(direction = "in")
  nm <- function(id) ent$name[match(id, ent$id)]
  dplyr::bind_rows(out, inn) %>%
    dplyr::filter(E != T) %>%
    dplyr::mutate(
      mode = mode,
      bridge_in_network = X %in% bridges_in,
      weaker_score   = pmin(s1, s2), stronger_score = pmax(s1, s2),
      weaker_tier    = dplyr::case_when(s1 < s2 ~ t1, s2 < s1 ~ t2, TRUE ~ pmax(t1, t2)),
      stronger_tier  = dplyr::case_when(s1 < s2 ~ t2, s2 < s1 ~ t1, TRUE ~ pmin(t1, t2)),
      bridge_name = nm(X), target_name = nm(T), extra_name = nm(E),
      bridge_type = ent$type[match(X, ent$id)],
      bridge_protein = bridge_type %in% BRIDGE_TYPES_PROTEIN)
}

# R8 order (then target name and direction, so the choice is always unique).
hybrid_rank <- function(cand) {
  dplyr::arrange(cand, E, dplyr::desc(bridge_in_network), dplyr::desc(weaker_score), dplyr::desc(stronger_score),
                 weaker_tier, stronger_tier, bridge_name, target_name, direction)
}

# One choice per extra kinase against `targets` (R5-R10): directed paths first, form complex
# paths only for extras without any directed path (R6); with a protein bridge also the best
# non-protein companion for the same E, T, direction and mode (R9). Returns list(chosen,
# companions, n_candidates) -- chosen/companions are one-row-per-path candidate tables.
hybrid_choose <- function(edges, extras, targets, bridge_ok, bridges_in, ent) {
  dirc <- hybrid_candidates(edges$directed, extras, targets, bridge_ok, bridges_in, ent, PATH_MODE_DIRECTED)
  rest <- setdiff(extras, dirc$E)
  lr <- if (length(rest)) hybrid_candidates(edges$any, rest, targets, bridge_ok, bridges_in, ent, PATH_MODE_COMPLEX) else dirc[0, ]
  cand <- hybrid_rank(dplyr::bind_rows(dirc, lr))
  chosen <- dplyr::slice(dplyr::group_by(cand, E), 1) %>% dplyr::ungroup()
  companions <- cand %>%
    dplyr::filter(!bridge_protein) %>%
    dplyr::semi_join(dplyr::filter(chosen, bridge_protein), by = c("E", "T", "direction", "mode")) %>%
    dplyr::group_by(E) %>% dplyr::slice(1) %>% dplyr::ungroup()
  list(chosen = chosen, companions = companions, n_candidates = dplyr::count(cand, E, name = "n_candidates"))
}

# SIGNOR_IDs of the relations behind a chosen path's two edges, in path direction
# (plus form complex relations between the same nodes for last-resort paths).
hybrid_path_relations <- function(rel, paths) {
  if (nrow(paths) == 0) return(character())
  pairs <- dplyr::bind_rows(
    dplyr::transmute(paths, u = ifelse(direction == "out", E, T), v = X, mode),
    dplyr::transmute(paths, u = X, v = ifelse(direction == "out", T, E), mode))
  dirs <- dplyr::inner_join(dplyr::filter(rel, evidence_tier <= 4), pairs, by = c(IDA = "u", IDB = "v"),
                            relationship = "many-to-many")$SIGNOR_ID
  cxp <- dplyr::filter(pairs, mode == PATH_MODE_COMPLEX)
  cx <- dplyr::filter(rel, evidence_tier == 5) %>%
    dplyr::filter(paste(IDA, IDB) %in% c(paste(cxp$u, cxp$v), paste(cxp$v, cxp$u)))
  unique(c(dirs, cx$SIGNOR_ID))
}

# Pure hybrid selection (R2-R12) on parsed level-1 / level-2 responses.
# Returns list(relations = hybrid relations from l2 with column hybrid_part,
#   roles = one row per hybrid node (role, round, module, path), path_log, extra_status).
hybrid_build <- function(l1, l2, input_ids) {
  l1 <- dplyr::filter(l1, IDA != IDB)
  l2 <- dplyr::filter(l2, IDA != IDB) %>% dplyr::mutate(evidence_tier = relation_tier(EFFECT, DIRECT))
  ent <- hybrid_entities(l2)
  core <- intersect(unique(c(l1$IDA, l1$IDB)), input_ids)
  extras <- setdiff(intersect(ent$id, input_ids), core)
  bridge_ok <- ent$id[ent$type %in% BRIDGE_TYPES_ALLOWED & !ent$id %in% input_ids]
  edges <- hybrid_edge_tables(l2)

  network <- core; bridges_in <- character(); left <- extras
  log <- list(); comp <- list(); roles_extra <- list(); round <- 0
  repeat {                                   # R11: rounds against the network at round start
    round <- round + 1
    ch <- hybrid_choose(edges, left, network, bridge_ok, bridges_in, ent)
    if (nrow(ch$chosen) == 0) break
    log[[round]]  <- dplyr::mutate(dplyr::left_join(ch$chosen, ch$n_candidates, by = "E"), stage = "round", round = round)
    comp[[round]] <- dplyr::mutate(ch$companions, stage = "round", round = round)
    network <- c(network, ch$chosen$E)
    bridges_in <- unique(c(bridges_in, ch$chosen$X, ch$companions$X))
    left <- setdiff(left, ch$chosen$E)
  }
  n_rounds <- round - 1

  # R12: remaining extras joined to their best other remaining extra -> modules
  modules <- tibble::tibble(E = character(), module = integer())
  if (length(left) > 1) {
    ch <- hybrid_choose(edges, left, left, bridge_ok, bridges_in, ent)
    if (nrow(ch$chosen)) {
      log[["module"]]  <- dplyr::mutate(dplyr::left_join(ch$chosen, ch$n_candidates, by = "E"), stage = "module", round = NA_real_)
      comp[["module"]] <- dplyr::mutate(ch$companions, stage = "module", round = NA_real_)
      modules <- hybrid_components(ch$chosen$E, ch$chosen$T)
    }
  }
  # zero-row template so an empty log / companion table still has every column
  empty <- hybrid_candidates(edges$directed, character(), character(), bridge_ok, character(), ent,
                             PATH_MODE_DIRECTED)[0, ] %>%
    dplyr::mutate(n_candidates = integer(), stage = character(), round = numeric())
  path_log  <- dplyr::bind_rows(empty, dplyr::bind_rows(log))
  companion <- dplyr::bind_rows(empty, dplyr::bind_rows(comp))
  unreachable <- setdiff(left, modules$E)

  # relations: core (by SIGNOR_ID, from the level-2 response, R3) + chosen paths + companions
  core_ids <- intersect(l1$SIGNOR_ID, l2$SIGNOR_ID)
  path_ids <- hybrid_path_relations(l2, path_log)
  comp_ids <- hybrid_path_relations(l2, companion)
  relations <- l2 %>%
    dplyr::filter(SIGNOR_ID %in% c(core_ids, path_ids, comp_ids)) %>%
    dplyr::mutate(hybrid_part = dplyr::case_when(SIGNOR_ID %in% core_ids ~ "core",
                                                 SIGNOR_ID %in% path_ids ~ "bridge path",
                                                 TRUE ~ "companion bridge path")) %>%
    dplyr::select(-evidence_tier)

  path_text <- function(p) ifelse(p$direction == "out",
                                  sprintf("%s -> %s -> %s", p$extra_name, p$bridge_name, p$target_name),
                                  sprintf("%s -> %s -> %s", p$target_name, p$bridge_name, p$extra_name))
  path_log$path  <- as.character(path_text(path_log))
  companion$path <- as.character(path_text(companion))
  path_log <- dplyr::left_join(path_log,
                               dplyr::select(companion, E, companion_bridge = bridge_name, companion_path = path),
                               by = "E")

  module_of <- function(id) modules$module[match(id, modules$E)]
  roles <- dplyr::bind_rows(
    tibble::tibble(id = core, role = "core"),
    dplyr::transmute(dplyr::filter(path_log, stage == "round"), id = E, role = "attached extra", round),
    tibble::tibble(id = modules$E, role = "module", module = modules$module),
    dplyr::transmute(path_log, id = X, role = "bridge", module = module_of(E)),
    dplyr::transmute(companion, id = X, role = "bridge", module = module_of(E))
  ) %>%
    dplyr::group_by(id) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%  # a bridge used twice keeps its first row
    dplyr::left_join(dplyr::select(path_log, id = E, path, mode, companion_bridge), by = "id") %>%
    dplyr::left_join(ent, by = "id")

  extra_status <- tibble::tibble(id = extras) %>%
    dplyr::mutate(status = dplyr::case_when(id %in% path_log$E[path_log$stage == "round"] ~ "attached",
                                            id %in% modules$E ~ "module",
                                            TRUE ~ "unreachable")) %>%
    dplyr::left_join(ent, by = "id")

  list(relations = relations, roles = roles, path_log = path_log, extra_status = extra_status,
       core = core, extras = extras, n_rounds = n_rounds, modules = modules, unreachable = unreachable,
       l1 = l1, l2 = l2, entities = ent)
}

# Connected components of the module graph (undirected E - T links): tibble(E, module).
hybrid_components <- function(a, b) {
  ids <- unique(c(a, b)); comp <- stats::setNames(seq_along(ids), ids)
  repeat {
    changed <- FALSE
    for (i in seq_along(a)) {
      m <- min(comp[a[i]], comp[b[i]])
      if (comp[a[i]] != m || comp[b[i]] != m) { comp[c(a[i], b[i])] <- m; changed <- TRUE }
    }
    if (!changed) break
  }
  # module numbers 1..k by size (largest first), then by first member name
  tibble::tibble(E = names(comp), c = unname(comp)) %>%
    dplyr::add_count(c) %>%
    dplyr::arrange(dplyr::desc(n), E) %>%
    dplyr::mutate(module = match(c, unique(c))) %>%
    dplyr::select(E, module)
}

# R28: terminal phenotypes from the level-2 response. Every phenotype not yet in the network with
# relations to >= min_kinases network kinases (either direction) is added with those relations;
# while more than max_phenotypes qualify, the minimum rises by 1. Returns list(ids, min_used,
# signor_ids, counts = tibble(id, n_kinases)).
hybrid_terminal_phenotypes <- function(hb, min_kinases = 2, max_phenotypes = 10) {
  kin <- hb$roles$id[hb$roles$role %in% c("core", "attached extra", "module")]
  ph <- hb$entities$id[hb$entities$type == "phenotype" & !hb$entities$id %in% hb$roles$id]
  links <- dplyr::filter(hb$l2, (IDA %in% ph & IDB %in% kin) | (IDB %in% ph & IDA %in% kin)) %>%
    dplyr::mutate(ph = ifelse(IDA %in% ph, IDA, IDB), kin = ifelse(IDA %in% ph, IDB, IDA))
  counts <- dplyr::summarise(dplyr::group_by(links, id = ph), n_kinases = dplyr::n_distinct(kin), .groups = "drop")
  m <- min_kinases
  while (sum(counts$n_kinases >= m) > max_phenotypes) m <- m + 1
  ids <- counts$id[counts$n_kinases >= m]
  list(ids = ids, min_used = m, signor_ids = unique(links$SIGNOR_ID[links$ph %in% ids]), counts = counts)
}

# ---- API wrapper ----------------------------------------------------------------------------------

# Fetch level 1 and level 2 for the input kinases (cached), build the hybrid and its tables: relations (+ tier rule), drawn edges, nodes (roles, input stats, compartments).
# compartments = FALSE skips the website lookup (bulk analyses that don't draw the network).
# terminal_phenotypes = TRUE adds phenotypes linked to several network kinases (R28); they get
# role "phenotype" and compartment "phenotype" (the website gives compartments for molecules only).
# tax_id, min_edge_score: which relations may be used, see filter_relations(). Filtering the responses gives the same network as filtering SIGNOR itself: a bridge path links two input kinases,
# so its bridge is in the level-2 response either way.
signor_hybrid_network <- function(input, cache_dir, compartments = TRUE, terminal_phenotypes = FALSE,
                                  min_kinases_per_phenotype = 2, max_phenotypes = 10, tax_id = NULL,
                                  min_edge_score = 0) {
  res1 <- signor_get(signor_connect_url(input$uniprot, level = 1), cache_dir)
  res2 <- signor_get(signor_connect_url(input$uniprot, level = 2), cache_dir)
  hb <- hybrid_build(filter_relations(signor_parse(res1$body), tax_id, min_edge_score),
                     filter_relations(signor_parse(res2$body), tax_id, min_edge_score), input$uniprot)
  pheno <- list(ids = character(), min_used = NA_integer_)
  if (terminal_phenotypes) {
    pheno <- hybrid_terminal_phenotypes(hb, min_kinases_per_phenotype, max_phenotypes)
    if (length(pheno$ids)) {
      hb$relations <- dplyr::bind_rows(
        hb$relations,
        dplyr::filter(hb$l2, SIGNOR_ID %in% pheno$signor_ids, !SIGNOR_ID %in% hb$relations$SIGNOR_ID) %>%
          dplyr::select(-evidence_tier) %>% dplyr::mutate(hybrid_part = "phenotype"))
      hb$roles <- dplyr::bind_rows(hb$roles, dplyr::left_join(tibble::tibble(id = pheno$ids, role = "phenotype"),
                                                              hb$entities, by = "id"))
    }
  }

  relations <- apply_tier_rule(hb$relations)
  edges <- collapse_edges(dplyr::filter(relations, in_network))
  deg <- dplyr::bind_rows(dplyr::count(edges, id = source, name = "out_degree"),
                          dplyr::count(edges, id = target, name = "in_degree")) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(out_degree = sum(out_degree, na.rm = TRUE), in_degree = sum(in_degree, na.rm = TRUE))
  nodes <- hb$roles %>%
    dplyr::left_join(deg, by = "id") %>%
    dplyr::mutate(dplyr::across(c(out_degree, in_degree), ~ dplyr::coalesce(.x, 0L)), degree = in_degree + out_degree) %>%
    dplyr::left_join(dplyr::rename(input, id = uniprot), by = "id") %>%
    dplyr::rename(uniprot = id)

  # compartments: website search page for the hybrid node set, cross-checked against the
  # API connect response for the same set
  ids <- nodes$uniprot[nodes$role != "phenotype"]
  if (compartments) {
    web <- signor_web_compartments(ids, cache_dir)
    check_raw <- signor_parse(signor_get(signor_connect_url(ids, level = 1), cache_dir)$body)
    check <- signor_web_cross_check(web, check_raw)
  } else {
    web <- list(ok = FALSE, compartments = tibble::tibble(uniprot = ids, compartment = "not looked up"),
                url = SIGNOR_SEARCH_URL, retrieved = NA_character_)
    check <- list(ok = TRUE, text = "not run (compartments = FALSE)")
  }
  if (!check$ok) {
    warning("SIGNOR web compartments not used (", check$text, ")", call. = FALSE)
    web$compartments$compartment <- COMPARTMENT_UNKNOWN
  }
  nodes <- nodes %>%
    dplyr::left_join(web$compartments, by = "uniprot") %>%
    dplyr::mutate(compartment = dplyr::case_when(role == "phenotype" ~ "phenotype",
                                                 !is.na(compartment) ~ compartment,
                                                 check$ok ~ "cytoplasm", TRUE ~ COMPARTMENT_UNKNOWN)) %>%
    dplyr::arrange(factor(role, c("core", "attached extra", "module", "bridge", "phenotype")), round, module, name)

  input_status <- input %>%
    dplyr::mutate(status = dplyr::case_when(
      uniprot %in% hb$core ~ "core",
      uniprot %in% hb$extra_status$id[hb$extra_status$status == "attached"] ~ "attached extra",
      uniprot %in% hb$modules$E ~ "module",
      uniprot %in% hb$unreachable ~ "extra, unreachable (no bridge path)",
      TRUE ~ "not in the bridged network"))
  stopifnot(!any(relations$IDA == relations$IDB))
  list(res1 = res1, res2 = res2, hb = hb, relations = relations, edges = edges, nodes = nodes,
       input_status = input_status, web = web, web_check = check, phenotypes = pheno)
}

