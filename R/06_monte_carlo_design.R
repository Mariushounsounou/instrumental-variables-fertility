# Monte Carlo design: calibration of the data-generating process, 27 configurations, exact asymptotic limits.
# No random numbers are drawn here.

source("R/00_setup.R")
d <- load_sample()
stopifnot(nrow(d) == N_EXPECTED, sum(d$multi2nd) == N_TWINS_EXPECTED)

checks <- list()
register_check <- function(name, value, tolerance, ok, remark = "", info = FALSE)
  checks[[length(checks) + 1]] <<- data.frame(check = name, value = value, tolerance = tolerance,
    status = if (info) "INFO" else if (ok) "OK" else "FAILED", remark = remark)
assert_checks <- function() {
  status <- vapply(checks, function(z) z$status, "")
  if (!all(status %in% c("OK", "INFO"))) stop("A calibration check failed; see design_checks.csv.")
}

# ---- Type and instrument model -----------------------------------------------
dgp <- build_dgp(d, CONTROLS_REFERENCE); n <- dgp$n
cat("Empirical targets:", paste(names(dgp$targets), signif(dgp$targets, 5), sep = " = ", collapse = " | "), "\n")
cat(sprintf("Types: a0 = %.5f, gc = %.5f (logit estimate %.5f) | mean shares AT/CS/NT = %s | pi_CS(x) in [%.4f, %.4f]\n",
            dgp$a0, dgp$gc, dgp$gc_mle, paste(round(colMeans(dgp$P), 4), collapse = " / "),
            min(dgp$P[, "CS"]), max(dgp$P[, "CS"])))
tg <- dgp$targets; st <- dgp$stats
register_check("E[pT] equals twin frequency", mean(dgp$pT), 1e-8, abs(mean(dgp$pT) - tg["P_T"]) < 1e-8)
register_check("P(D = 1) equals target", unname(st["PD"]), 1e-6, abs(st["PD"] - tg["P_D"]) < 1e-6)
register_check("first stage of samesex equals target", unname(st["piS"]), 1e-6, abs(st["piS"] - tg["pi_S"]) < 1e-6)
register_check("first stage of multi2nd close to target", dgp$pi_T_dgp, 1e-3,
               abs(dgp$pi_T_dgp - tg["pi_T"]) < 1e-3, paste("target", round(tg["pi_T"], 4)))
register_check("type probabilities valid and pi_CS > 0 (minimum of pi_CS)", min(dgp$P), NA,
               all(dgp$P >= 0) && all(dgp$P <= 1) && all(abs(rowSums(dgp$P) - 1) < 1e-12) && all(dgp$P[, "CS"] > 0),
               "bound check, not a residual")
register_check("pT in (0, 1) (minimum of pT)", min(dgp$pT), NA, all(dgp$pT > 0 & dgp$pT < 1), "bound check, not a residual")
assert_checks()

# ---- Outcome parameters, with and without orthogonalised type intercepts -------
PAR <- list(orth = calibrate_outcome(dgp, d, TRUE), cst = calibrate_outcome(dgp, d, FALSE))
cat(sprintf("Outcome: beta0 = %.6f | kappa_AT (orthogonalised) = %.7f | kappa_AT (constant) = %.7f | sigma = %.4f | tau = %.3f\n",
            PAR$orth$beta0, PAR$orth$kappa[1], PAR$cst$kappa[1], MC_SIGMA, MC_TAU))
ref_cell <- cell_as_list(make_cell("ref", "ref"))
for (version in c("orth", "cst")) {
  cl <- ref_cell; cl$orth <- version == "orth"
  b_ols <- ols_population(dgp, cl, PAR[[version]]); m_y <- mean_outcome(dgp, cl, PAR[[version]])
  register_check(paste0("population OLS equals empirical OLS (", version, ")"), b_ols, 1e-6, abs(b_ols - tg["OLS"]) < 1e-6)
  register_check(paste0("E[Y] equals mean of worked (", version, ")"), m_y, 1e-8, abs(m_y - mean(d$worked)) < 1e-8)
}
km <- cell_kernel(dgp, ref_cell, PAR$orth)$kmat
gap_types <- max(abs((km[, 1] - km[, 3]) - (PAR$orth$kappa[1] - PAR$orth$kappa[3])))
register_check("differences between type intercepts preserved (max abs gap)", gap_types, 1e-12, gap_types < 1e-12)
kbar <- rowSums(dgp$P * km)
res_lin <- max(abs(kbar - dgp$Cs %*% solve(crossprod(dgp$Cs), crossprod(dgp$Cs, kbar))))
register_check("E[kappa_G | x] linear in the controls (max abs projection residual)", res_lin, 1e-10, res_lin < 1e-10)
res_AT <- km[, 1] - dgp$Cs %*% solve(crossprod(dgp$Cs), crossprod(dgp$Cs, km[, 1]))
register_check("kappa_AT(x) given the type is not linear in x (sd of projection residual)", sd(res_AT), NA, TRUE,
               "expected > 0: only the average over types is linear", info = TRUE)
assert_checks()

# ---- Grid of configurations ---------------------------------------------------
# A: baseline. B: heterogeneous local effects (Delta). C+/C-: violation of the
# exclusion restriction by multi2nd (gamma). D1: binary outcome. D2:
# heteroskedasticity linked to twins (etaT). A_kcst: constant type intercepts.
# E3: pairs matched on the non-centrality lambda of the Hansen test.
CELLS <- rbind(
  make_cell("A", "A"),
  do.call(rbind, lapply(c(0.05, 0.11, 0.20, 0.30), function(D)
    make_cell(sprintf("B_%03d", round(D * 100)), "B", Delta = D))),
  do.call(rbind, lapply(c(0.01, 0.027, 0.054, 0.10, 0.15), function(g)
    make_cell(paste0("Cp_", g), "C+", gamma = g))),
  do.call(rbind, lapply(c(-0.027, -0.054, -0.10), function(g)
    make_cell(paste0("Cm_", abs(g)), "C-", gamma = g))),
  make_cell("D1", "D1", variant = "binary"),
  do.call(rbind, lapply(c(0.5, 1, 2), function(e)
    make_cell(paste0("D2_", e), "D2", etaT = e,
              note = "heteroskedasticity stress test (observed twin/non-twin variance ratio: 0.95 to 1.02)"))),
  make_cell("A_kcst", "sensitivity", orth = FALSE,
            note = "constant type intercepts: sensitivity check distinct from A"))

# Matched configurations: for each heterogeneity level Delta, solve for the
# exclusion-violation gamma that gives the same d* = beta_T* - beta_S* (column
# gamma_equal_d) and the same lambda (gamma_equal_lambda).
matched <- list()
for (variant in c("gaussian", "binary"))
  for (D in if (variant == "gaussian") c(0.11, 0.20, 0.30) else c(0.11, 0.30)) {
    suffix <- if (variant == "gaussian") "h" else "D1"
    cB <- make_cell(sprintf("B_%s_%03d", suffix, round(D * 100)), "E3", Delta = D, variant = variant)
    aB <- exact_estimands(dgp, PAR, cell_as_list(cB))
    diff_to_B <- function(g, target)
      exact_estimands(dgp, PAR, cell_as_list(make_cell("x", "x", gamma = g, variant = variant)))[[target]] - aB[[target]]
    g_d <- uniroot(function(g) diff_to_B(g, "d"), c(0, 0.6), tol = 1e-10)$root
    g_l <- uniroot(function(g) diff_to_B(g, "lambda_J"), c(0, 0.6), tol = 1e-10)$root
    new <- rbind(
      if (variant == "binary") cB,
      make_cell(sprintf("Cd_%s_%03d", suffix, round(D * 100)), "E3", gamma = g_d, variant = variant,
                note = paste("gamma matched on d* at Delta =", D)),
      make_cell(sprintf("Cl_%s_%03d", suffix, round(D * 100)), "E3", gamma = g_l, variant = variant,
                note = paste("gamma matched on lambda at Delta =", D)))
    # In the Gaussian case the B cells are already in the grid, and gamma matched
    # on d* is close to the C+ grid; only the lambda-matched cell is added.
    if (variant == "gaussian") new <- new[grepl("^Cl_", new$id), ]
    CELLS <- rbind(CELLS, new)
    cC_d <- exact_estimands(dgp, PAR, cell_as_list(make_cell("x", "x", gamma = g_d, variant = variant)))
    cC_l <- exact_estimands(dgp, PAR, cell_as_list(make_cell("x", "x", gamma = g_l, variant = variant)))
    matched[[length(matched) + 1]] <- data.frame(variant = variant, Delta = D, d_B = aB[["d"]],
      lambda_B = aB[["lambda_J"]], power_B = aB[["power_J_asy"]], gamma_equal_d = g_d,
      lambda_C_at_same_d = cC_d[["lambda_J"]], gamma_equal_lambda = g_l,
      d_C_at_same_lambda = cC_l[["d"]], power_C_at_same_lambda = cC_l[["power_J_asy"]])
  }
matched <- do.call(rbind, matched); rownames(CELLS) <- CELLS$id
stopifnot(!anyDuplicated(CELLS$id))
print(signif(matched[, -1], 4))

# ---- Exact asymptotic limits (enumeration of the 12 (S, T, G) cells) ------------
cat("\nExact estimands for", nrow(CELLS), "configurations\n")
EXACT <- t(vapply(seq_len(nrow(CELLS)), function(i) exact_estimands(dgp, PAR, cell_as_list(CELLS[i, ])), numeric(17)))
EXACT <- data.frame(id = CELLS$id, EXACT, row.names = CELLS$id)
EXACT <- cbind(EXACT, t(vapply(seq_len(nrow(CELLS)), function(i) structural_targets(dgp, PAR, cell_as_list(CELLS[i, ])), numeric(3))))

a_ref <- EXACT["A", ]; a_k <- EXACT["A_kcst", ]; a_D1 <- EXACT["D1", ]
register_check("A: beta_S* - tau", a_ref$beta_S - MC_TAU, 1e-8, abs(a_ref$beta_S - MC_TAU) < 1e-8, "exact: S independent of x")
register_check("A: beta_T* - tau (orthogonalised intercepts)", a_ref$beta_T - MC_TAU, 1e-8, abs(a_ref$beta_T - MC_TAU) < 1e-8, "exact by construction")
register_check("A: beta_2SLS* - tau", a_ref$beta_2SLS - MC_TAU, 1e-8, abs(a_ref$beta_2SLS - MC_TAU) < 1e-8)
register_check("A: lambda_J under H0", a_ref$lambda_J, 1e-12, a_ref$lambda_J < 1e-12)
register_check("A_kcst: beta_T* - tau (constant intercepts)", a_k$beta_T - MC_TAU, NA, TRUE, "numerical approximation, non-zero", info = TRUE)
register_check("A_kcst: lambda_J", a_k$lambda_J, NA, TRUE, info = TRUE)
register_check("Q_ST = 0 (max over configurations)", max(abs(EXACT$Q_ST)), 1e-12, max(abs(EXACT$Q_ST)) < 1e-12)
register_check("beta_2SLS* = w_S beta_S* + w_T beta_T* (max abs gap)", max(abs(EXACT$decomp_gap)), 1e-9, max(abs(EXACT$decomp_gap)) < 1e-9)
gauss <- CELLS$variant == "gaussian"
register_check("weights w_S constant across Gaussian configurations (range)", diff(range(EXACT$w_S[gauss])), 1e-9, diff(range(EXACT$w_S[gauss])) < 1e-9)
gap_D1 <- max(abs(c(a_D1$beta_S, a_D1$beta_T, a_D1$beta_2SLS) - MC_TAU))
register_check("D1: max |beta* - tau| (clipping of probabilities)", gap_D1, 1e-4, gap_D1 < 1e-4)
kD1 <- cell_kernel(dgp, cell_as_list(CELLS["D1", ]), PAR$orth)
clipped_share <- mean(rowSums(kD1$pr * (kD1$mu_lin != kD1$mu_clipped)))
register_check("D1: weighted share of clipped cells", clipped_share, 2e-3, clipped_share < 2e-3)
register_check("D1: lambda_J (non-centrality due to clipping)", a_D1$lambda_J, 1e-6, a_D1$lambda_J < 1e-6)
assert_checks()
cat("\nAsymptotic standard errors in A: se_S =", signif(a_ref$se_S, 4), "| se_T =", signif(a_ref$se_T, 4),
    "| se_2SLS =", signif(a_ref$se_2SLS, 4), "| se_diff =", signif(a_ref$se_diff, 4), "\n")

checks_df <- do.call(rbind, checks)
print(checks_df[, c("check", "value", "tolerance", "status")], row.names = FALSE, digits = 4)

parameters <- data.frame(
  parameter = c("p_S", "a0", "gc", "kappa_AT_orth", "kappa_AT_const", "beta0_orth", "beta0_const", "sigma", "tau",
                paste0("delta_", CONTROLS_REFERENCE), paste0("theta_T_", c("const", CONTROLS_REFERENCE))),
  value = c(dgp$pS, dgp$a0, dgp$gc, PAR$orth$kappa[1], PAR$cst$kappa[1], PAR$orth$beta0, PAR$cst$beta0,
            MC_SIGMA, MC_TAU, dgp$delta_y, dgp$theta_T))
write_table(checks_df, "design_checks.csv", PATHS$simulation)
write_table(parameters, "design_parameters.csv", PATHS$simulation)
write_table(cbind(CELLS, EXACT[, -1]), "exact_estimands.csv", PATHS$simulation)
write_table(matched, "matched_configurations.csv", PATHS$simulation)
saveRDS(list(dgp = dgp, PAR = PAR, CELLS = CELLS, EXACT = EXACT), PATHS$design)
