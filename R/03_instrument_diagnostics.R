# First-stage strength and covariate balance of the two instruments.

source("R/00_setup.R")
d <- load_sample()

# First stage: morekids on controls and instrument(s), robust Wald F tests.
# partial_R2 is the share of the residual variance of morekids (after the
# controls) explained by the instruments in the model.
first_stage <- list()
for (set in names(CONTROL_SETS)) {
  C <- cbind(const = 1, as.matrix(d[CONTROL_SETS[[set]]]))
  D <- d$morekids
  rss_controls <- sum(ols_hc1(C, D)$u^2)
  models <- list(samesex = cbind(C, samesex = d$samesex),
                 multi2nd = cbind(C, multi2nd = d$multi2nd),
                 both = cbind(C, samesex = d$samesex, multi2nd = d$multi2nd))
  for (m in names(models)) {
    Z <- models[[m]]; fit <- ols_hc1(Z, D)
    r2p <- 1 - sum(fit$u^2) / rss_controls
    for (j in (ncol(C) + 1):ncol(Z)) {
      w <- wald_test(fit, j)
      first_stage[[length(first_stage) + 1]] <- data.frame(
        controls = set, model = m, instrument = colnames(Z)[j], coef = fit$b[j],
        se = sqrt(fit$V[j, j]), F = w["F"], df2 = w["df2"], p = w["p"], partial_R2 = r2p)
    }
    if (m == "both") {
      w <- wald_test(fit, (ncol(C) + 1):ncol(Z))
      first_stage[[length(first_stage) + 1]] <- data.frame(
        controls = set, model = m, instrument = "joint", coef = NA, se = NA,
        F = w["F"], df2 = w["df2"], p = w["p"], partial_R2 = r2p)
    }
  }
}
first_stage <- do.call(rbind, first_stage); rownames(first_stage) <- NULL
print(first_stage, digits = 5, row.names = FALSE)

# Balance of observed covariates across the values of each instrument.
# Holm correction is applied within each instrument.
covariates <- list(samesex  = c("age", "agefstm", "educ", "black", "hispan"),
                   multi2nd = c("age", "agefstm", "educ", "black", "hispan", "boy1st", "boy2nd"))
balance <- do.call(rbind, lapply(names(covariates), function(z) {
  res <- data.frame(instrument = z, covariate = covariates[[z]],
                    t(sapply(covariates[[z]], function(v) covariate_balance(d[[v]], d[[z]]))))
  res$p_holm <- p.adjust(res$p_welch, method = "holm")
  res
}))
rownames(balance) <- NULL

joint <- rbind(
  joint_balance_test(d, "samesex", covariates$samesex),
  joint_balance_test(d, "multi2nd", covariates$multi2nd),
  joint_balance_test(d, "samesex", setdiff(covariates$samesex, "educ")),
  joint_balance_test(d, "multi2nd", setdiff(covariates$multi2nd, c("educ", "boy2nd"))))
print(balance, digits = 3, row.names = FALSE); print(joint, digits = 4, row.names = FALSE)

write_table(first_stage, "first_stage.csv")
write_table(balance, "covariate_balance.csv")
write_table(joint, "balance_joint_tests.csv")

if (HAS_GGPLOT) {
  library(ggplot2)
  plot_data <- balance
  plot_data$instrument <- factor(plot_data$instrument, c("samesex", "multi2nd"),
                                 c("samesex (composition par sexe)", "multi2nd (naissance gémellaire)"))
  plot_data$covariate <- factor(plot_data$covariate, rev(c("age", "agefstm", "educ", "black", "hispan", "boy1st", "boy2nd")))
  p <- ggplot(plot_data, aes(std_difference, covariate)) +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, colour = "grey30") +
    geom_point(size = 2.4, colour = "#1f4e8c") + facet_wrap(~instrument) +
    scale_x_continuous(limits = c(-0.25, 0.25)) +
    labs(x = "Différence standardisée des moyennes", y = "Covariable") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"))
  ggsave(file.path(PATHS$figures, "covariate_balance.png"), p, width = 7.2, height = 3.4, dpi = 300)
}
