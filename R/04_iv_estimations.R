# OLS, reduced forms, single-instrument IV, joint 2SLS, endogeneity tests and instrument weights.

source("R/00_setup.R")
d <- load_sample()
D <- d$morekids; S <- d$samesex; Tt <- d$multi2nd

ols_rows <- iv_rows <- cf_rows <- weight_rows <- list()
for (set in names(CONTROL_SETS)) {
  C <- cbind(const = 1, as.matrix(d[CONTROL_SETS[[set]]]))
  X <- cbind(C, morekids = D); K <- ncol(X); kc <- ncol(C)
  Z_S <- cbind(C, S); Z_T <- cbind(C, Tt); Z_J <- cbind(C, S, Tt)
  for (y in OUTCOMES) {
    Y <- d[[y]]
    ols <- ols_hc1(X, Y); r2 <- 1 - sum(ols$u^2) / sum((Y - mean(Y))^2)
    rf_S <- ols_hc1(Z_S, Y); rf_T <- ols_hc1(Z_T, Y); rf_J <- ols_hc1(Z_J, Y)
    ols_rows[[length(ols_rows) + 1]] <- data.frame(
      controls = set, outcome = y, coef_OLS = ols$b[K], se_OLS = sqrt(ols$V[K, K]), R2 = r2,
      rf_S = rf_S$b[kc + 1], rf_S_se = sqrt(rf_S$V[kc + 1, kc + 1]),
      rf_T = rf_T$b[kc + 1], rf_T_se = sqrt(rf_T$V[kc + 1, kc + 1]),
      rf_S_joint = rf_J$b[kc + 1], rf_S_joint_se = sqrt(rf_J$V[kc + 1, kc + 1]),
      rf_T_joint = rf_J$b[kc + 2], rf_T_joint_se = sqrt(rf_J$V[kc + 2, kc + 2]))

    fS <- iv_hc1(X, Z_S, Y); fT <- iv_hc1(X, Z_T, Y); fJ <- iv_hc1(X, Z_J, Y)
    iv_rows[[length(iv_rows) + 1]] <- data.frame(
      controls = set, outcome = y, n = nrow(X), K = K, L = ncol(Z_J),
      b_S = fS$b[K], se_S = sqrt(fS$V[K, K]), b_T = fT$b[K], se_T = sqrt(fT$V[K, K]),
      b_2SLS = fJ$b[K], se_2SLS = sqrt(fJ$V[K, K]))

    for (inst in c("samesex", "multi2nd", "joint")) {
      Z <- switch(inst, samesex = Z_S, multi2nd = Z_T, joint = Z_J)
      cf_rows[[length(cf_rows) + 1]] <- data.frame(
        controls = set, outcome = y, instruments = inst,
        t(control_function_test(X, Z, D, Y)))
    }
    weight_rows[[length(weight_rows) + 1]] <- data.frame(
      controls = set, outcome = y, instrument_weights(C, S, Tt, D, Y), b_2SLS = unname(fJ$b[K]))
  }
}
ols_table <- do.call(rbind, ols_rows); iv_table <- do.call(rbind, iv_rows)
cf_table <- do.call(rbind, cf_rows); weight_table <- do.call(rbind, weight_rows)
names(cf_table)[4:7] <- c("coef_v", "se", "z", "p")
rownames(cf_table) <- NULL

print(iv_table[iv_table$controls == "reference", ], digits = 4, row.names = FALSE)
write_table(ols_table, "ols_reduced_forms.csv")
write_table(iv_table, "iv_estimates.csv")
write_table(cf_table, "endogeneity_tests.csv")
write_table(weight_table, "late_weights.csv")
