# Data-generating process, exact population quantities and replication
# machinery for the Monte Carlo study. See docs/methodology.md for the model.
#
# Design: the 31,857 rows of controls c_i are held fixed. In each replication
# the instruments S (samesex) and T (multi2nd), the latent compliance type
# G in {AT, CS, NT} and the outcome are redrawn.
#   AT: always treated, CS: complier with respect to S, NT: never treated.
#   D = T + (1 - T) [1{G = AT} + 1{G = CS} S]   (twins always have D = 1)

# The 12 cells (S, T, G) and the treatment value in each.
CELL12 <- expand.grid(s = 0:1, t = 0:1, g = 1:3)
D12 <- with(CELL12, ifelse(t == 1, 1, ifelse(g == 1, 1, ifelse(g == 2, s, 0))))

REPLICATION_OUTPUTS <- c("failed", "failed_gmm", "n_twins", "b_2sls", "se_2sls",
                         "b_gmm", "se_gmm", "se_gmm_spec", "b_S", "se_S",
                         "b_T", "se_T", "J", "sargan", "z_diff", "cond_S")

# ---- Calibration of the type and instrument model --------------------------

# Fits P(T | x) and the type probabilities P(G | x) to the empirical targets
# (twin frequency, P(D = 1), first-stage coefficients of samesex and multi2nd).
# Controls are rescaled to unit standard deviation; the coefficient on D does
# not depend on this scaling.
build_dgp <- function(d, controls) {
  n <- nrow(d)
  raw_c <- cbind(1, as.matrix(d[controls]))
  scale_c <- apply(raw_c, 2, sd); scale_c[1] <- 1
  Cs <- unname(sweep(raw_c, 2, scale_c, "/"))
  pS <- mean(d$samesex); Y <- d$worked; D <- d$morekids
  first_stage <- coef(lm(D ~ d$samesex + d$multi2nd + Cs[, -1]))
  targets <- c(P_T = sum(d$multi2nd) / n, P_D = mean(D),
               pi_S = unname(first_stage[2]), pi_T = unname(first_stage[3]),
               OLS = unname(coef(lm(Y ~ D + Cs[, -1]))[2]))

  # P(T | x): logit fitted by maximum likelihood, intercept shifted so that
  # the mean equals the observed twin frequency.
  theta_T <- suppressWarnings(unname(coef(glm(d$multi2nd ~ Cs - 1, family = binomial))))
  theta_T[1] <- theta_T[1] + uniroot(
    function(a) mean(plogis(Cs %*% theta_T + a)) - targets["P_T"], c(-2, 2), tol = 1e-12)$root
  pT <- drop(plogis(Cs %*% theta_T))
  ell <- drop(Cs %*% solve(crossprod(Cs), crossprod(Cs, pT)))   # linear projection of pT on the controls

  # P(G | x): P(AT | x) = expit(c'a + a0), P(AT or CS | x) = expit(c'a + a0 + gc)
  # with gc > 0 (monotonicity). The slope a comes from a logit of D on (x, S)
  # among non-twins; (a0, gc) are solved to match P(D = 1) and pi_S.
  non_twin <- d$multi2nd == 0
  logit_D <- suppressWarnings(glm(d$morekids[non_twin] ~ Cs[non_twin, ] + d$samesex[non_twin] - 1,
                                  family = binomial))
  a_slope <- unname(coef(logit_D))[1:ncol(Cs)]
  type_probs <- function(a0, gc) {
    p_at <- drop(plogis(Cs %*% a_slope + a0))
    p_atcs <- drop(plogis(Cs %*% a_slope + a0 + gc))
    cbind(AT = p_at, CS = p_atcs - p_at, NT = 1 - p_atcs)
  }
  population_stats <- function(a0, gc) {
    Pm <- type_probs(a0, gc); a <- Pm[, "AT"] + Pm[, "CS"] * pS
    c(PD = mean(pT + (1 - pT) * a), piS = mean((1 - pT) * Pm[, "CS"]),
      mT = mean(pT - ell * (pT + (1 - pT) * a)), QTT = mean(pT - 2 * pT * ell + ell^2))
  }
  a0_given_gc <- function(gc)
    uniroot(function(a0) population_stats(a0, gc)["PD"] - targets["P_D"], c(-2, 2), tol = 1e-12)$root
  gc <- uniroot(function(g) population_stats(a0_given_gc(g), g)["piS"] - targets["pi_S"],
                c(0.01, 1.5), tol = 1e-12)$root
  a0 <- a0_given_gc(gc)
  stats <- population_stats(a0, gc)

  list(n = n, Cs = Cs, controls = controls, pS = pS, pT = pT, ell = ell,
       P = type_probs(a0, gc), targets = targets, theta_T = theta_T,
       a0 = a0, gc = gc, gc_mle = unname(coef(logit_D))[length(coef(logit_D))],
       stats = stats, pi_T_dgp = unname(stats["mT"] / stats["QTT"]),
       delta_y = unname(coef(lm(Y ~ D + Cs[, -1]))[-(1:2)]))
}

# ---- Cell definitions -------------------------------------------------------

make_cell <- function(id, group, Delta = 0, gamma = 0, variant = "gaussian",
                      etaT = 0, orth = TRUE, note = "")
  data.frame(id = id, group = group, Delta = Delta, gamma = gamma, variant = variant,
             etaT = etaT, orth = orth, note = note, stringsAsFactors = FALSE)

cell_as_list <- function(row) as.list(row[c("Delta", "gamma", "variant", "etaT", "orth")])

# ---- Population kernel of a cell ---------------------------------------------

# For each row x_i and each (S, T, G) cell: probability, conditional mean and
# conditional variance of the outcome.
#   Delta: effect heterogeneity (tau_AT = tau_NT = tau + Delta, tau_CS = tau)
#   gamma: direct effect of twins on the outcome (violation of exclusion)
#   etaT : heteroskedasticity, Var(eps | T) proportional to exp(etaT T)
# With orth = TRUE the type intercepts are kappa_G(x) - kbar(x) + P_c[kbar](x),
# where kbar(x) = sum_G P(G | x) kappa_G and P_c is the least-squares projection
# on the controls. The added term is common to all types, so differences
# between types are unchanged, while E[kappa_G | x] becomes linear in the
# controls and the multi2nd moment condition holds exactly when gamma = 0.
cell_kernel <- function(dgp, cell, par) {
  n <- dgp$n; Cs <- dgp$Cs; P <- dgp$P; pS <- dgp$pS; pT <- dgp$pT
  base <- drop(par$beta0 + Cs[, -1] %*% par$delta)
  kmat <- matrix(rep(par$kappa, each = n), n, 3)
  if (isTRUE(cell$orth)) {
    kbar <- drop(P %*% par$kappa)
    proj <- drop(Cs %*% solve(crossprod(Cs), crossprod(Cs, kbar)))
    kmat <- kmat - kbar + proj
  }
  tau <- c(AT = MC_TAU + cell$Delta, CS = MC_TAU, NT = MC_TAU + cell$Delta)
  pr <- mu <- v <- matrix(0, n, 12)
  normT <- 1 + mean(pT) * (exp(cell$etaT) - 1)
  for (k in 1:12) {
    s <- CELL12$s[k]; t <- CELL12$t[k]; g <- CELL12$g[k]
    pr[, k] <- (if (s == 1) pS else 1 - pS) * (if (t == 1) pT else 1 - pT) * P[, g]
    mu[, k] <- base + kmat[, g] + tau[g] * D12[k] + cell$gamma * t
  }
  mu_clipped <- pmin(pmax(mu, 0.01), 0.99)
  for (k in 1:12)
    v[, k] <- if (cell$variant == "binary") mu_clipped[, k] * (1 - mu_clipped[, k])
              else par$sigma^2 * exp(cell$etaT * CELL12$t[k]) / normT
  list(pr = pr, mu = if (cell$variant == "binary") mu_clipped else mu, mu_lin = mu,
       mu_clipped = mu_clipped, v = v, base = base, kmat = kmat, tau = tau, normT = normT)
}

# ---- Exact population quantities ------------------------------------------------

# Population second moments of w = (c, S, T), D and Y (dimension 9).
population_moments <- function(dgp, E) {
  n <- dgp$n; Q <- matrix(0, 9, 9); gD <- gY <- numeric(9)
  for (k in 1:12) {
    W <- cbind(dgp$Cs, CELL12$s[k], CELL12$t[k]); p <- E$pr[, k] / n
    Q <- Q + crossprod(W * sqrt(p))
    gD <- gD + drop(crossprod(W, p * D12[k]))
    gY <- gY + drop(crossprod(W, p * E$mu[, k]))
  }
  list(Q = Q, gD = gD, gY = gY)
}

# Population (pseudo-true) IV coefficients for the instrument columns idx of w.
iv_population <- function(M, idx) {
  Gam <- cbind(M$Q[idx, 1:7], M$gD[idx]); gy <- M$gY[idx]
  if (length(idx) == 8) drop(solve(Gam, gy))
  else { Qi <- solve(M$Q[idx, idx]); drop(solve(t(Gam) %*% Qi %*% Gam, t(Gam) %*% Qi %*% gy)) }
}

# S* = E[u^2 w w'] (restricted to idx) and sigma^2 = E[u^2] at coefficients b.
moment_variance_population <- function(dgp, E, b, idx) {
  n <- dgp$n; S <- matrix(0, 9, 9); s2 <- 0
  for (k in 1:12) {
    W <- cbind(dgp$Cs, CELL12$s[k], CELL12$t[k])
    u <- E$mu[, k] - D12[k] * b[8] - drop(dgp$Cs %*% b[1:7])
    pk <- E$pr[, k] / n * (u^2 + E$v[, k])
    S <- S + crossprod(W * sqrt(pk)); s2 <- s2 + sum(pk)
  }
  list(S = S[idx, idx], s2 = s2)
}

# Asymptotic limits of every estimator and test statistic in a cell.
analyse_cell <- function(dgp, cell, par) {
  n <- dgp$n
  E <- cell_kernel(dgp, cell, par); M <- population_moments(dgp, E)
  iS <- c(1:7, 8); iT <- c(1:7, 9); iJ <- 1:9
  bS <- iv_population(M, iS); bT <- iv_population(M, iT); bJ <- iv_population(M, iJ)
  SJ <- moment_variance_population(dgp, E, bJ, iJ)
  GamJ <- cbind(M$Q[, 1:7], M$gD)
  Wg <- solve(SJ$S)
  bG <- drop(solve(t(GamJ) %*% Wg %*% GamJ, t(GamJ) %*% Wg %*% M$gY))
  Qi <- solve(M$Q); A <- solve(t(GamJ) %*% Qi %*% GamJ)
  V2 <- A %*% t(GamJ) %*% Qi %*% SJ$S %*% Qi %*% GamJ %*% A
  VG <- solve(t(GamJ) %*% Wg %*% GamJ)
  GS <- cbind(M$Q[iS, 1:7], M$gD[iS]); GT <- cbind(M$Q[iT, 1:7], M$gD[iT])
  h <- numeric(9); h[iT] <- h[iT] + solve(GT)[8, ]; h[iS] <- h[iS] - solve(GS)[8, ]
  hSh <- drop(t(h) %*% SJ$S %*% h)
  d_star <- bT[8] - bS[8]
  lambda <- n * d_star^2 / hSh
  se_iv <- function(idx, b) {
    S_ <- moment_variance_population(dgp, E, b, idx)$S
    G_ <- cbind(M$Q[idx, 1:7], M$gD[idx]); r <- solve(G_)[8, ]
    sqrt(drop(r %*% S_ %*% r) / n)
  }
  # Sargan: under H0 the statistic converges to nu * chi2(1)
  hn <- svd(GamJ, nu = 9)$u[, 9]
  nu <- drop(t(hn) %*% SJ$S %*% hn) / (SJ$s2 * drop(t(hn) %*% M$Q %*% hn))
  # Instrument weights after partialling out the controls
  Qcc <- M$Q[1:7, 1:7]; Qzc <- M$Q[8:9, 1:7]
  QR <- M$Q[8:9, 8:9] - Qzc %*% solve(Qcc) %*% t(Qzc)
  m <- M$gD[8:9] - drop(Qzc %*% solve(Qcc) %*% M$gD[1:7])
  q <- M$gY[8:9] - drop(Qzc %*% solve(Qcc) %*% M$gY[1:7])
  pi_ <- solve(QR, m); w <- pi_ * m / sum(pi_ * m)
  c(beta_S = bS[8], beta_T = bT[8], beta_2SLS = bJ[8], beta_GMM = bG[8],
    d = d_star, lambda_J = lambda, power_J_asy = 1 - pchisq(J_CRITICAL, 1, ncp = lambda),
    se_S = se_iv(iS, bS), se_T = se_iv(iT, bT), se_2SLS = sqrt(V2[8, 8] / n),
    se_GMM = sqrt(VG[8, 8] / n), se_diff = sqrt(hSh / n), nu_Sargan = nu,
    size_Sargan_asy = 1 - pchisq(J_CRITICAL / nu, 1), w_S = w[1], Q_ST = QR[1, 2],
    decomp_gap = sum(w * q / m) - bJ[8])
}

exact_estimands <- function(dgp, PAR, cell) {
  analyse_cell(dgp, cell, if (isTRUE(cell$orth)) PAR$orth else PAR$cst)
}

# Population OLS coefficient on D and population mean of Y.
ols_population <- function(dgp, cell, par) {
  n <- dgp$n; E <- cell_kernel(dgp, cell, par); M <- population_moments(dgp, E)
  EDD <- sum(vapply(1:12, function(k) sum(E$pr[, k] / n) * D12[k]^2, 0))
  EDY <- sum(vapply(1:12, function(k) sum(E$pr[, k] / n * E$mu[, k]) * D12[k], 0))
  drop(solve(rbind(cbind(M$Q[1:7, 1:7], M$gD[1:7]), c(M$gD[1:7], EDD)),
             c(M$gY[1:7], EDY)))[8]
}
mean_outcome <- function(dgp, cell, par) {
  E <- cell_kernel(dgp, cell, par); sum(E$pr * E$mu) / dgp$n
}

# Outcome parameters: beta0 reproduces mean(worked); kappa_AT is solved so that
# the population OLS coefficient equals the empirical one (selection into treatment).
calibrate_outcome <- function(dgp, d, orth) {
  ref <- make_cell("ref", "ref", orth = orth)
  cell <- cell_as_list(ref)
  make_par <- function(kAT) {
    p <- list(beta0 = 0, delta = dgp$delta_y, kappa = c(kAT, 0, 0), sigma = MC_SIGMA)
    p$beta0 <- uniroot(function(b) { p$beta0 <- b; mean_outcome(dgp, cell, p) - mean(d$worked) },
                       c(-2, 2), tol = 1e-12)$root
    p
  }
  kAT <- uniroot(function(k) ols_population(dgp, cell, make_par(k)) - dgp$targets["OLS"],
                 c(-0.4, 0.2), tol = 1e-12)$root
  make_par(kAT)
}

# Structural targets of each estimator (effect of D on the probability scale).
structural_targets <- function(dgp, PAR, cell) {
  n <- dgp$n; P <- dgp$P; pS <- dgp$pS
  par <- if (isTRUE(cell$orth)) PAR$orth else PAR$cst
  E <- cell_kernel(dgp, cell, par)
  effect <- function(g) {
    if (cell$variant == "binary") {
      b <- E$base + E$kmat[, g]
      pmin(pmax(b + E$tau[g], .01), .99) - pmin(pmax(b, .01), .99)
    } else rep(E$tau[g], n)
  }
  c(target_S = sum(P[, "CS"] * effect(2)) / sum(P[, "CS"]),
    target_T = (sum(P[, "NT"] * effect(3)) + sum((1 - pS) * P[, "CS"] * effect(2))) /
               (sum(P[, "NT"]) + sum((1 - pS) * P[, "CS"])),
    target_joint = if (abs(cell$Delta) < 1e-12) { if (cell$variant == "binary") NA_real_ else MC_TAU } else NA_real_)
}

# ---- Replications ------------------------------------------------------------

# Everything one replication needs, in a small serialisable object.
replication_object <- function(dgp, PAR, cell_row, kernel) {
  cell <- cell_as_list(cell_row)
  list(n = dgp$n, Cs = dgp$Cs, pS = dgp$pS, pT = dgp$pT,
       P1 = dgp$P[, 1], P12 = dgp$P[, 1] + dgp$P[, 2], base = kernel$base,
       kmat = kernel$kmat, tau = kernel$tau, gamma = cell$gamma, variant = cell$variant,
       sigma = MC_SIGMA, etaT = cell$etaT, normT = kernel$normT)
}

generate_replication <- function(co) {
  nn <- co$n
  S <- rbinom(nn, 1, co$pS); Tt <- rbinom(nn, 1, co$pT); u <- runif(nn)
  G <- 1L + (u >= co$P1) + (u >= co$P12)
  D <- as.numeric(Tt == 1 | G == 1L | (G == 2L & S == 1))
  mu <- co$base + co$kmat[cbind(seq_len(nn), G)] + co$tau[G] * D + co$gamma * Tt
  Y <- if (co$variant == "binary") as.numeric(runif(nn) <= pmin(pmax(mu, 0.01), 0.99))
       else mu + rnorm(nn) * co$sigma * sqrt(exp(co$etaT * Tt) / co$normT)
  list(Y = Y, D = D, S = S, T = Tt)
}

# All estimators and statistics for one simulated sample. Regressors and
# instruments are rescaled to unit standard deviation for numerical
# conditioning; coefficients and standard errors are mapped back.
estimate_replication <- function(dat, Cs) {
  nn <- length(dat$Y)
  out <- setNames(rep(NA_real_, length(REPLICATION_OUTPUTS)), REPLICATION_OUTPUTS)
  out["failed"] <- 0; out["failed_gmm"] <- 0; out["n_twins"] <- sum(dat$T)
  if (sum(dat$T) < 1 || sum(dat$S) < 1) stop("constant_instrument")
  X <- cbind(Cs, dat$D); sx <- apply(X, 2, sd); sx[sx == 0] <- 1
  Xs <- sweep(X, 2, sx, "/"); K <- ncol(Xs); kD <- sx[K]
  zS <- dat$S / sd(dat$S); zT <- dat$T / sd(dat$T)
  ZJ <- cbind(Cs, zS, zT); ZS <- cbind(Cs, zS); ZT <- cbind(Cs, zT); Y <- dat$Y
  fJ <- iv_hc1(Xs, ZJ, Y); fS <- iv_hc1(Xs, ZS, Y); fT <- iv_hc1(Xs, ZT, Y)
  out[c("b_2sls", "se_2sls")] <- c(fJ$b[K] / kD, sqrt(fJ$V[K, K]) / kD)
  out[c("b_S", "se_S")] <- c(fS$b[K] / kD, sqrt(fS$V[K, K]) / kD)
  out[c("b_T", "se_T")] <- c(fT$b[K] / kD, sqrt(fT$V[K, K]) / kD)
  out["z_diff"] <- equality_test(Xs, ZS, ZT, fS, fT)$z
  out["sargan"] <- sargan_statistic(ZJ, fJ$u)
  gmm <- tryCatch({
    f <- gmm_two_step(Xs, ZJ, Y, first_step = fJ)
    c(f$b[K] / kD, sqrt(f$V_robust[K, K]) / kD, sqrt(f$V_spec[K, K]) / kD, f$J, f$cond_S)
  }, error = function(e) e)
  if (inherits(gmm, "error")) {
    out["failed_gmm"] <- 1; out["failed"] <- 1; attr(out, "cause") <- conditionMessage(gmm)
  } else out[c("b_gmm", "se_gmm", "se_gmm_spec", "J", "cond_S")] <- gmm
  out
}

# One replication from a given RNG state; failures are recorded, not dropped.
run_replication <- function(seed, co) {
  assign(".Random.seed", seed, envir = globalenv())
  tryCatch(estimate_replication(generate_replication(co), co$Cs), error = function(e) {
    o <- setNames(rep(NA_real_, length(REPLICATION_OUTPUTS)), REPLICATION_OUTPUTS)
    o["failed"] <- 1; attr(o, "cause") <- conditionMessage(e); o
  })
}

# Consecutive RNG substreams (L'Ecuyer-CMRG) starting from 'seed0'.
replication_seeds <- function(R, seed0) {
  s <- seed0; out <- vector("list", R)
  for (r in seq_len(R)) { out[[r]] <- s; s <- parallel::nextRNGSubStream(s) }
  out
}

run_cell <- function(co, seeds, cluster = NULL, n_cores = 1L) {
  res <- if (is.null(cluster)) lapply(seeds, run_replication, co = co) else {
    blocks <- split(seq_along(seeds), cut(seq_along(seeds), n_cores, labels = FALSE))
    unlist(parallel::parLapply(cluster, lapply(blocks, function(ix) seeds[ix]),
                               function(ss, co) lapply(ss, run_replication, co = co), co = co),
           recursive = FALSE)
  }
  list(mat = do.call(rbind, lapply(res, function(o) o[REPLICATION_OUTPUTS])),
       cause = vapply(res, function(o) { z <- attr(o, "cause"); if (is.null(z)) "" else z }, ""))
}

# ---- Summaries -----------------------------------------------------------------

# Performance of the estimators and tests in one configuration.
summarise_cell <- function(id, raw, exact) {
  m <- raw$mat; R <- nrow(m); n_failed <- sum(m[, "failed"])
  gmm_ok <- !is.na(m[, "failed_gmm"]) & m[, "failed_gmm"] == 0
  specs <- list(
    c("2SLS joint", "2sls", "beta_2SLS", "target_joint", "se_2SLS", "b_2sls", "se_2sls"),
    c("GMM joint", "gmm", "beta_GMM", "target_joint", "se_GMM", "b_gmm", "se_gmm"),
    c("GMM joint (correct-specification variance)", "gmm_spec", "beta_GMM", "target_joint", "se_GMM", "b_gmm", "se_gmm_spec"),
    c("IV samesex", "S", "beta_S", "target_S", "se_S", "b_S", "se_S"),
    c("IV multi2nd", "T", "beta_T", "target_T", "se_T", "b_T", "se_T"))
  est <- do.call(rbind, lapply(specs, function(e) {
    b <- m[, e[6]]; se <- m[, e[7]]; ok <- is.finite(b) & is.finite(se); b <- b[ok]; se <- se[ok]
    Rv <- length(b); pseudo <- exact[[e[3]]]; target <- exact[[e[4]]]
    cov_p <- mean(abs(b - pseudo) <= CRIT_95 * se)
    cov_s <- if (is.na(target)) NA_real_ else mean(abs(b - target) <= CRIT_95 * se)
    data.frame(cell = id, estimator = e[1], R_valid = Rv, pseudo_true = pseudo, mean = mean(b),
      bias_pseudo = mean(b) - pseudo, mc_se_bias = sd(b) / sqrt(Rv), sd_emp = sd(b),
      rmse_pseudo = sqrt(mean((b - pseudo)^2)),
      se_theoretical = if (e[2] == "gmm" && abs(exact$d) > 1e-5) NA_real_ else exact[[e[5]]],
      mean_se_est = mean(se), ratio_meanSE_sdEmp = mean(se) / sd(b),
      coverage_pseudo = cov_p, mc_se_coverage = sqrt(cov_p * (1 - cov_p) / Rv),
      structural_target = target, bias_struct = if (is.na(target)) NA_real_ else mean(b) - target,
      rmse_struct = if (is.na(target)) NA_real_ else sqrt(mean((b - target)^2)),
      coverage_struct = cov_s, stringsAsFactors = FALSE)
  }))
  rate <- function(x, crit) { v <- is.finite(x); r <- mean(x[v] > crit); c(r, sqrt(r * (1 - r) / sum(v))) }
  rJ <- rate(m[, "J"], J_CRITICAL); rS <- rate(m[, "sargan"], J_CRITICAL)
  rZ <- rate(abs(m[, "z_diff"]), CRIT_95)
  tw <- m[, "n_twins"]; cs <- m[, "cond_S"]
  tests <- data.frame(cell = id, R = R, failures = n_failed, failures_gmm = sum(!gmm_ok),
    failure_rate = n_failed / R, interpretation_blocked = n_failed / R > 0.01,
    rejection_Hansen = rJ[1], mc_se_Hansen = rJ[2], rejection_Sargan = rS[1], mc_se_Sargan = rS[2],
    rejection_zdiff = rZ[1], mc_se_zdiff = rZ[2], d_star = exact$d, lambda_J = exact$lambda_J,
    power_Hansen_asy = exact$power_J_asy, nu_Sargan = exact$nu_Sargan, size_Sargan_asy = exact$size_Sargan_asy,
    twins_mean = mean(tw, na.rm = TRUE), twins_sd = sd(tw, na.rm = TRUE), twins_min = min(tw, na.rm = TRUE),
    twins_max = max(tw, na.rm = TRUE), twins_q05 = unname(quantile(tw, .05, na.rm = TRUE)),
    twins_q95 = unname(quantile(tw, .95, na.rm = TRUE)), cond_S_median = median(cs, na.rm = TRUE),
    cond_S_q99 = unname(quantile(cs, .99, na.rm = TRUE)), cond_S_max = max(cs, na.rm = TRUE),
    share_cond_above_1e8 = mean(cs > 1e8, na.rm = TRUE),
    sd_ratio_GMM_to_2SLS = sd(m[is.finite(m[, "b_gmm"]), "b_gmm"]) / sd(m[is.finite(m[, "b_2sls"]), "b_2sls"]),
    se_ratio_theory_GMM_to_2SLS = exact$se_GMM / exact$se_2SLS, stringsAsFactors = FALSE)
  list(estimators = est, tests = tests)
}
