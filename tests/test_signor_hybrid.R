# V1 (plans/signor_hybrid_network.md): hybrid_build() on a hand-built relation table with known
# answers. Run from the repo root with R 4.3.0:
#   "C:\Program Files\R\R-4.3.0\bin\Rscript.exe" tests/test_signor_hybrid.R
suppressMessages(library(dplyr))
source("R/signor_connect.R")
source("R/signor_hybrid.R")

types <- c(K = "protein", E = "protein", P = "protein", C = "complex", M = "chemical", F = "proteinfamily",
           D = "smallmolecule", S = "stimulus")
type_of <- function(id) unname(types[substr(id, 1, 1)])
n_rel <- 0
rel <- function(a, b, score, effect = "up-regulates", direct = "t") {
  n_rel <<- n_rel + 1
  tibble(ENTITYA = a, TYPEA = type_of(a), IDA = a, ENTITYB = b, TYPEB = type_of(b), IDB = b,
         EFFECT = effect, DIRECT = direct, SCORE = score, SIGNOR_ID = sprintf("SIGNOR-T%03d", n_rel))
}

l2 <- bind_rows(
  rel("K1", "K2", 0.9),                                   # core
  rel("K1", "K1", 0.9),                                   # self-loop, dropped
  # round 1 ---------------------------------------------------------------------------------
  rel("K1", "P10", 0.8), rel("P10", "E1", 0.8),           # E1: K1 -> P10 -> E1 (only path)
  rel("E1", "E1", 0.5),                                   # self-loop, dropped
  rel("E2", "P1", 0.6), rel("P1", "K1", 0.8),             # E2: weaker tie 0.6 -> stronger 0.8 wins
  rel("E2", "P2", 0.6), rel("P2", "K1", 0.7),
  rel("E3", "P3", 0.5, direct = "f"), rel("P3", "K1", 0.5),  # E3: equal scores, P3 weaker edge is tier 2
  rel("E3", "P4", 0.5), rel("P4", "K1", 0.5),             #     P4 tiers 1/1 -> P4
  rel("E4", "P5", 0.5), rel("P5", "K2", 0.5),             # E4: full tie -> alphabetical P5
  rel("E4", "P6", 0.5), rel("P6", "K2", 0.5),
  rel("E5", "P7", 0.7, "unknown"), rel("P7", "K2", 0.7, "unknown"),  # E5: score first: P7 (0.7, tier 3)
  rel("E5", "P8", 0.6), rel("P8", "K2", 0.9),                        #     beats P8 (0.6, tier 1)
  rel("E7", "C1", 0.9, "form complex"), rel("C1", "K2", 0.8),        # E7: only a form complex path
  rel("E8", "P11", 0.2), rel("P11", "K2", 0.2),                      # E8: directed P11 beats
  rel("P12", "E8", 0.9, "form complex"), rel("P12", "K2", 0.9),      #     form complex P12
  rel("E9", "P13", 0.8), rel("P13", "K1", 0.8),           # E9: protein P13 chosen
  rel("E9", "C2", 0.6), rel("C2", "K1", 0.6),             #     companion: best non-protein, same E/T/dir
  rel("E9", "M1", 0.5), rel("M1", "K1", 0.5),             #     (C2 over M1)
  rel("E9", "M2", 0.7), rel("M2", "K2", 0.7),             #     M2 ranks higher but other target
  rel("E10", "M3", 0.4), rel("M3", "K1", 0.6),            # E10: non-protein only -> F1 (0.5 > 0.4)
  rel("E10", "F1", 0.5), rel("F1", "K1", 0.5),
  rel("E11", "D1", 0.9), rel("D1", "K1", 0.9),            # E11: only through a drug / stimulus
  rel("K1", "S1", 0.9), rel("S1", "E11", 0.9),            #      -> unreachable
  # round 2 ---------------------------------------------------------------------------------
  rel("E6", "P10", 0.3), rel("P9", "E1", 0.9), rel("E6", "P9", 0.9),  # E6 -> P10 -> E1 (P10 in network)
  # module ----------------------------------------------------------------------------------
  rel("E12", "P14", 0.6), rel("P14", "E13", 0.6)          # E12 -> P14 -> E13
)
l1 <- filter(l2, IDA %in% c("K1", "K2"), IDB %in% c("K1", "K2"))
inputs <- c("K1", "K2", paste0("E", 1:14))                 # E14 is not in the bridged network

hb <- hybrid_build(l1, l2, inputs)
pl <- hb$path_log
chosen <- function(e) pl$X[pl$E == e]
fails <- 0
check <- function(desc, ok) {
  cat(if (isTRUE(ok)) "PASS" else { fails <<- fails + 1; "FAIL" }, desc, "\n")
}

check("core = K1, K2", setequal(hb$core, c("K1", "K2")))
check("extras = E1..E13 (E14 not in level 2)", setequal(hb$extras, paste0("E", 1:13)))
check("E1 via P10 (only path)", chosen("E1") == "P10")
check("E2: weaker-score tie broken by stronger score -> P1", chosen("E2") == "P1")
check("E3: score tie broken by weaker-edge tier -> P4", chosen("E3") == "P4")
check("E4: full tie broken alphabetically -> P5", chosen("E4") == "P5")
check("E5: score before tier -> P7 (unknown sign)", chosen("E5") == "P7")
check("E7: form complex as last resort -> C1", chosen("E7") == "C1" && pl$mode[pl$E == "E7"] == PATH_MODE_COMPLEX)
check("E8: directed path preferred over form complex -> P11", chosen("E8") == "P11" && pl$mode[pl$E == "E8"] == PATH_MODE_DIRECTED)
check("E9: protein P13 + companion C2", chosen("E9") == "P13" && identical(pl$companion_bridge[pl$E == "E9"], "C2"))
check("E10: non-protein only -> F1, no companion", chosen("E10") == "F1" && is.na(pl$companion_bridge[pl$E == "E10"]))
check("round 1 attaches E1-E5, E7-E10", setequal(pl$E[pl$round %in% 1], c(paste0("E", 1:5), paste0("E", 7:10))))
check("E6 in round 2 via the bridge already in the network (P10, not P9)",
      chosen("E6") == "P10" && pl$round[pl$E == "E6"] == 2 && pl$bridge_in_network[pl$E == "E6"])
check("2 rounds", hb$n_rounds == 2)
check("module: E12 + E13 via P14", setequal(hb$modules$E, c("E12", "E13")) && all(chosen("E12") == "P14", chosen("E13") == "P14")
      && dplyr::n_distinct(hb$modules$module) == 1)
check("unreachable: E11 (drug / stimulus bridges excluded)", identical(hb$unreachable, "E11"))
check("no excluded type among nodes", !any(hb$roles$type %in% BRIDGE_TYPES_EXCLUDED))
check("no self-loops in relations", !any(hb$relations$IDA == hb$relations$IDB))
check("all relations from the level-2 response", all(hb$relations$SIGNOR_ID %in% l2$SIGNOR_ID))
kept <- with(hb$relations, paste(IDA, IDB))
check("relations = core + chosen paths + companion only",
      setequal(kept, c("K1 K2", "K1 P10", "P10 E1", "E2 P1", "P1 K1", "E3 P4", "P4 K1", "E4 P5", "P5 K2",
                       "E5 P7", "P7 K2", "E7 C1", "C1 K2", "E8 P11", "P11 K2", "E9 P13", "P13 K1", "E9 C2", "C2 K1",
                       "E10 F1", "F1 K1", "E6 P10", "E12 P14", "P14 E13")))
check("companion relations flagged", all(hb$relations$hybrid_part[kept %in% c("E9 C2", "C2 K1")] == "companion bridge path"))
check("roles: bridges P10/P1/P4/P5/P7/C1/P11/P13/C2/F1/P14",
      setequal(hb$roles$id[hb$roles$role == "bridge"], c("P10", "P1", "P4", "P5", "P7", "C1", "P11", "P13", "C2", "F1", "P14")))
check("module bridge P14 carries the module number", hb$roles$module[hb$roles$id == "P14"] == 1)
check("path text E6", pl$path[pl$E == "E6"] == "E6 -> P10 -> E1")

# no extra kinase at all: empty path log with all columns, core only
hb0 <- hybrid_build(l1, filter(l2, IDA %in% c("K1", "K2"), IDB %in% c("K1", "K2")), inputs)
check("no extras: empty path log keeps its columns",
      nrow(hb0$path_log) == 0 && all(c("path", "E", "X", "companion_bridge") %in% names(hb0$path_log)) &&
        setequal(hb0$roles$id, c("K1", "K2")))

cat(if (fails == 0) "\nALL PASS\n" else sprintf("\n%d FAILED\n", fails))
quit(status = if (fails == 0) 0 else 1)
