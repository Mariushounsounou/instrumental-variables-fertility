# Two-step GMM, Hansen and Sargan tests, equality of the two IV estimates, heteroskedasticity diagnostics.

source("R/00_setup.R")
d <- load_sample()
D <- d$morekids; S <- d$samesex; Tt <- d$multi2nd

gmm_rows <- eq_rows <- diag_rows <- list()
for (set in names(CONTROL_SETS)) {
  C <- cbind(const = 1, as.matrix(d[CONTROL_SETS[[set]]]))
  X <- cbind(C, morekids = D); K <- ncol(X); n <- nrow(X)
  Z_S <- cbind(C, S); Z_T <- cbind(C, Tt); Z_J <- cbind(C, S, Tt); L <- ncol(Z_J)
  for (y in OUTCOMES) {
    Y <- d[[y]]
    fS <- iv_hc1(X, Z_S, Y); fT <- iv_hc1(X, Z_T, Y); fJ <- iv_hc1(X, Z_J, Y)
    g <- gmm_two_step(X, Z_J, Y, first_step = fJ)
    sargan <- sargan_statistic(Z_J, fJ$u)

    gmm_rows[[length(gmm_rows) + 1]] <- data.frame(
      controls = set, outcome = y, n = n, K = K, L = L,
      b_2SLS = fJ$b[K], se_2SLS = sqrt(fJ$V[K, K]),
      b_GMM = g$b[K], se_GMM = sqrt(g$V_spec[K, K]), se_GMM_robust = sqrt(g$V_robust[K, K]),
      J = g$J, p_J = pchisq(g$J, L - K, lower.tail = FALSE),
      Sargan = sargan, p_Sargan = pchisq(sargan, L - K, lower.tail = FALSE))

    eq <- equality_test(X, Z_S, Z_T, fS, fT)
    wald_common <- equality_wald_common_residual(X, Z_S, Z_T, fS, fT, fJ$u)
    eq_rows[[length(eq_rows) + 1]] <- data.frame(
      controls = set, outcome = y, diff = eq$diff, se_diff = eq$se, z = eq$z,
      p = 2 * pnorm(-abs(eq$z)), mde80 = (qnorm(0.975) + qnorm(0.80)) * eq$se, corr = eq$corr,
      J = g$J, Wald_common_residual = wald_common)

    kt <- koenker_test(Z_J, fJ$u); cond <- moment_conditioning(Z_J, fJ$u)
    diag_rows[[length(diag_rows) + 1]] <- data.frame(
      controls = set, outcome = y, Koenker = kt["statistic"], Koenker_df = kt["df"],
      Koenker_p = kt["p"], eig_min = cond["eig_min"], eig_max = cond["eig_max"],
      condition = cond["condition"])
  }
}
gmm_table <- do.call(rbind, gmm_rows); eq_table <- do.call(rbind, eq_rows)
diag_table <- do.call(rbind, diag_rows)
rownames(gmm_table) <- rownames(eq_table) <- rownames(diag_table) <- NULL

print(gmm_table[gmm_table$controls == "reference", ], digits = 5, row.names = FALSE)
write_table(gmm_table, "gmm_estimates.csv")
write_table(eq_table, "instrument_equality_test.csv")
write_table(diag_table, "moment_diagnostics.csv")

if (HAS_GGPLOT) {
  library(ggplot2)
  iv <- read.csv(file.path(PATHS$tables, "iv_estimates.csv"))
  iv <- iv[iv$controls == "reference", ]
  gm <- gmm_table[gmm_table$controls == "reference", ]
  est <- c("samesex seul", "multi2nd seul", "2SLS conjoint", "GMM conjoint")
  long <- do.call(rbind, lapply(seq_len(nrow(iv)), function(i) data.frame(
    outcome = iv$outcome[i], estimator = est,
    coef = c(iv$b_S[i], iv$b_T[i], iv$b_2SLS[i], gm$b_GMM[i]),
    se = c(iv$se_S[i], iv$se_T[i], iv$se_2SLS[i], gm$se_GMM[i]))))
  long$estimator <- factor(long$estimator, rev(est))
  long$outcome <- factor(long$outcome, OUTCOMES,
                         c("worked (probabilité de travailler)", "weeks (semaines par an)", "hours (heures par semaine)"))
  p <- ggplot(long, aes(coef, estimator)) + geom_vline(xintercept = 0, colour = "grey40") +
    geom_errorbarh(aes(xmin = coef - CRIT_95 * se, xmax = coef + CRIT_95 * se), height = 0.22, colour = "#1f4e8c") +
    geom_point(size = 2.2, colour = "#1f4e8c") + facet_wrap(~outcome, scales = "free_x") +
    labs(x = "Effet estimé de morekids et intervalle de confiance à 95 % (erreurs-types robustes)", y = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"))
  ggsave(file.path(PATHS$figures, "estimates_comparison.png"), p, width = 7.4, height = 3.1, dpi = 300)
}
