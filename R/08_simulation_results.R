# Summary tables and figures of the Monte Carlo study.

source("R/00_setup.R")
design <- readRDS(PATHS$design); CELLS <- design$CELLS; EXACT <- design$EXACT
cell_ids <- if (nzchar(MC_CELLS)) strsplit(MC_CELLS, ",")[[1]] else CELLS$id

files <- file.path(PATHS$replicates, sprintf("%s_R%d.rds", cell_ids, MC_REPS))
if (!all(file.exists(files)))
  stop("Missing replication files for: ", paste(cell_ids[!file.exists(files)], collapse = ", "),
       ". Run R/07_monte_carlo_simulations.R with the same MC_REPS.")
raw <- setNames(lapply(files, readRDS), cell_ids)

summaries <- lapply(cell_ids, function(id) summarise_cell(id, raw[[id]], EXACT[id, ]))
EST <- do.call(rbind, lapply(summaries, `[[`, "estimators")); rownames(EST) <- NULL
TESTS <- do.call(rbind, lapply(summaries, `[[`, "tests")); rownames(TESTS) <- NULL
write_table(EST, "estimator_performance.csv", PATHS$simulation)
write_table(TESTS, "test_performance.csv", PATHS$simulation)

signif_df <- function(x) { num <- vapply(x, is.numeric, TRUE); x[num] <- lapply(x[num], signif, 4); x }
print(signif_df(EST[, c("cell", "estimator", "R_valid", "pseudo_true", "bias_pseudo", "mc_se_bias", "sd_emp",
                        "ratio_meanSE_sdEmp", "coverage_pseudo")]), row.names = FALSE)
print(signif_df(TESTS[, c("cell", "failure_rate", "rejection_Hansen", "power_Hansen_asy", "rejection_Sargan",
                          "size_Sargan_asy", "rejection_zdiff", "twins_mean", "cond_S_max")]), row.names = FALSE)

if ("A" %in% TESTS$cell) {
  tol <- CRIT_95 * sqrt(0.05 * 0.95 / MC_REPS); size_A <- TESTS$rejection_Hansen[TESTS$cell == "A"]
  cat(sprintf("\nHansen size in A: %.2f%% (5%% +/- %.2f points: 1.96 binomial standard errors for R = %d)\n",
              100 * size_A, 100 * tol, MC_REPS))
}
if (any(TESTS$interpretation_blocked))
  cat("Failure rate above 1% in:", paste(TESTS$cell[TESTS$interpretation_blocked], collapse = ", "), "\n")

if (HAS_GGPLOT) {
  library(ggplot2)
  base_theme <- theme_minimal(base_size = 9)
  EST$estimator <- c("2SLS joint" = "2SLS conjoint", "GMM joint" = "GMM conjoint",
                     "GMM joint (correct-specification variance)" = "GMM conj. (variance spéc. correcte)",
                     "IV samesex" = "IV samesex", "IV multi2nd" = "IV multi2nd")[EST$estimator]
  g1 <- ggplot(EST, aes(x = coverage_pseudo, y = cell)) + geom_vline(xintercept = 0.95, colour = "grey50") +
    geom_pointrange(aes(xmin = coverage_pseudo - CRIT_95 * mc_se_coverage, xmax = coverage_pseudo + CRIT_95 * mc_se_coverage), size = 0.3) +
    facet_wrap(~estimator, nrow = 1) +
    labs(x = "Couverture empirique de l'intervalle à 95 % (cible : pseudo-vraie valeur ; barres : 1,96 erreur-type Monte Carlo)", y = NULL,
         title = "Couverture des intervalles de confiance à 95 %") + base_theme
  ggsave(file.path(PATHS$figures, "mc_coverage.png"), g1, width = 11, height = 7, dpi = 200)

  g2 <- ggplot(EST, aes(x = pmin(ratio_meanSE_sdEmp, 1.2), y = cell)) + geom_vline(xintercept = 1, colour = "grey50") +
    geom_point(size = 1) + facet_wrap(~estimator, nrow = 1) +
    labs(x = "Erreur-type estimée moyenne / écart-type empirique", y = NULL,
         title = "Calibrage des erreurs-types (1 = idéal)") + base_theme
  ggsave(file.path(PATHS$figures, "mc_se_calibration.png"), g2, width = 11, height = 7, dpi = 200)

  lambda <- seq(0, max(TESTS$lambda_J, 8), length.out = 200)
  curve <- data.frame(lambda_J = lambda, p = 1 - pchisq(J_CRITICAL, 1, ncp = lambda))
  TP <- merge(TESTS, CELLS[, c("id", "group", "variant")], by.x = "cell", by.y = "id")
  g3 <- ggplot() + geom_line(data = curve, aes(lambda_J, p), colour = "grey40") +
    geom_pointrange(data = TP, aes(lambda_J, rejection_Hansen, ymin = rejection_Hansen - CRIT_95 * mc_se_Hansen,
                                   ymax = rejection_Hansen + CRIT_95 * mc_se_Hansen, colour = group, shape = variant), size = 0.3) +
    labs(x = "Paramètre de non-centralité théorique lambda (population)", y = "Taux de rejet du test de Hansen (5 %)",
         title = "Test de Hansen : puissance empirique (points) et prédiction du khi-deux non centré (courbe)",
         subtitle = "B : effets locaux hétérogènes ; C : exclusion violée ; E3 : paires appariées") + theme_minimal(base_size = 10)
  ggsave(file.path(PATHS$figures, "mc_hansen_power.png"), g3, width = 9, height = 5.5, dpi = 200)

  size_cells <- TP[TP$group %in% c("A", "D1", "D2", "sensitivity"), ]
  size_long <- rbind(
    data.frame(cell = size_cells$cell, test = "Hansen", rate = size_cells$rejection_Hansen, se = size_cells$mc_se_Hansen, asy = 0.05),
    data.frame(cell = size_cells$cell, test = "Sargan", rate = size_cells$rejection_Sargan, se = size_cells$mc_se_Sargan, asy = size_cells$size_Sargan_asy))
  g4 <- ggplot(size_long, aes(cell, rate, colour = test)) +
    geom_pointrange(aes(ymin = rate - CRIT_95 * se, ymax = rate + CRIT_95 * se), position = position_dodge(0.4), size = 0.3) +
    geom_point(aes(y = asy, shape = "asymptotique"), position = position_dodge(0.4), colour = "black", size = 1.5) +
    geom_hline(yintercept = 0.05, colour = "grey50") +
    labs(x = NULL, y = "Taux de rejet sous H0", shape = NULL,
         title = "Taille des tests de Hansen et de Sargan (point noir : valeur asymptotique prédite)") + theme_minimal(base_size = 10)
  ggsave(file.path(PATHS$figures, "mc_hansen_sargan_size.png"), g4, width = 8, height = 5, dpi = 200)
}
