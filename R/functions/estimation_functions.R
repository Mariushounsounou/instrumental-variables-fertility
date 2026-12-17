# Estimators and variance formulas shared by the empirical analysis and the
# simulation study. All variance estimators are heteroskedasticity-robust.

# OLS with HC1 variance: n/(n-K) (X'X)^-1 [sum u_i^2 x_i x_i'] (X'X)^-1.
ols_hc1 <- function(X, y) {
  n <- nrow(X); K <- ncol(X)
  A <- solve(crossprod(X))
  b <- drop(A %*% crossprod(X, y))
  u <- drop(y - X %*% b)
  list(b = b, V = n / (n - K) * A %*% crossprod(X * u) %*% A, u = u, n = n, K = K)
}

# 2SLS with HC1 variance. The residual is computed with the observed
# regressors X, not with the first-stage fitted values.
iv_hc1 <- function(X, Z, y) {
  n <- nrow(X); K <- ncol(X)
  Xh <- Z %*% solve(crossprod(Z), crossprod(Z, X))
  A <- solve(crossprod(Xh, X))
  b <- drop(A %*% crossprod(Xh, y))
  u <- drop(y - X %*% b)
  list(b = b, V = n / (n - K) * A %*% crossprod(Xh * u) %*% A, u = u, n = n, K = K)
}

# Robust Wald test that the coefficients in idx are jointly zero,
# reported as an F statistic with (q, n - K) degrees of freedom.
wald_test <- function(fit, idx) {
  b <- fit$b[idx]
  W <- drop(t(b) %*% solve(fit$V[idx, idx, drop = FALSE]) %*% b)
  q <- length(idx); df2 <- fit$n - fit$K
  c(F = W / q, q = q, df2 = df2, p = pf(W / q, q, df2, lower.tail = FALSE))
}

# Sargan statistic: n times the uncentred R^2 of the 2SLS residual on Z.
# Valid under conditional homoskedasticity only.
sargan_statistic <- function(Z, u) {
  g <- crossprod(Z, u)
  nrow(Z) * sum(g * solve(crossprod(Z), g)) / sum(u^2)
}

# Two-step efficient GMM for y = X b + u with instruments Z.
# Weighting matrix: inverse of the uncentred S = (1/n) sum u_i^2 z_i z_i',
# evaluated at the 2SLS residuals.
# Returns two variance estimates for the coefficients:
#   V_spec   (Gamma' W Gamma)^-1 / n, valid when the moment conditions hold;
#   V_robust variance of the estimator without assuming E[z u] = 0, obtained
#            from the influence function of the first-order condition
#            (terms in the moments, in Gamma, and in the estimated weighting
#            matrix, which itself depends on the first-step 2SLS estimate).
# The Hansen statistic is J = n g' W g, with g the second-step sample moments.
gmm_two_step <- function(X, Z, y, first_step = NULL) {
  n <- nrow(X); L <- ncol(Z)
  if (is.null(first_step)) first_step <- iv_hc1(X, Z, y)
  u1 <- first_step$u
  S <- crossprod(Z * u1) / n
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  rank_S <- sum(ev > max(ev) * L * .Machine$double.eps)
  if (!all(is.finite(S)) || rank_S < L || rcond(S) < .Machine$double.eps)
    stop("singular_weighting_matrix")
  W <- solve(S)
  Gamma <- crossprod(Z, X) / n
  Zy <- crossprod(Z, y) / n
  A <- t(Gamma) %*% W %*% Gamma
  b <- drop(solve(A, t(Gamma) %*% W %*% Zy))
  u2 <- drop(y - X %*% b)
  g <- crossprod(Z, u2) / n
  Ai <- solve(A)

  # Influence of the first-step 2SLS estimate
  Qi <- solve(crossprod(Z) / n)
  A1 <- t(Gamma) %*% Qi %*% Gamma
  g1 <- drop(crossprod(Z, u1) / n)
  r1 <- drop(Z %*% (Qi %*% g1))
  psi_1 <- ((Z * u1) %*% Qi %*% Gamma + X * r1 - (Z %*% Qi %*% Gamma) * r1) %*% t(solve(A1))

  # Influence of the second-step estimate
  a <- drop(Z %*% (W %*% g))
  s <- Z %*% W %*% Gamma
  t4 <- (u1^2 * a) * s
  t4 <- sweep(t4, 2, colMeans(t4))
  M2 <- crossprod(s * (u1 * a), X) / n
  psi <- ((Z * u2) %*% W %*% Gamma + X * a - t4 + psi_1 %*% t(2 * M2)) %*% t(Ai)
  psi <- sweep(psi, 2, colMeans(psi))

  list(b = b, V_spec = Ai / n, V_robust = crossprod(psi) / n^2,
       J = n * drop(t(g) %*% W %*% g), cond_S = max(ev) / min(ev),
       u = u2, A = A, W = W)
}

# Influence of the just-identified IV estimator of the last coefficient
# (the endogenous regressor) for instrument set Z and residual u.
iv_influence <- function(X, Z, u) {
  K <- ncol(X)
  drop((Z * u) %*% solve(crossprod(Z, X) / nrow(X))[K, ])
}

# Test of equality of the two just-identified IV estimates of the coefficient
# on the endogenous regressor. Each estimate uses its own residual; the
# covariance comes from the joint influence functions. fit_S and fit_T are
# iv_hc1 fits with instrument matrices Z_S and Z_T.
equality_test <- function(X, Z_S, Z_T, fit_S, fit_T) {
  n <- nrow(X); K <- ncol(X)
  psi_S <- iv_influence(X, Z_S, fit_S$u)
  psi_T <- iv_influence(X, Z_T, fit_T$u)
  cov_ST <- n / (n - K) * sum(psi_S * psi_T) / n^2
  V_S <- fit_S$V[K, K]; V_T <- fit_T$V[K, K]
  diff <- fit_T$b[K] - fit_S$b[K]
  se <- sqrt(V_S + V_T - 2 * cov_ST)
  list(diff = diff, se = se, z = diff / se, corr = cov_ST / sqrt(V_S * V_T))
}

# Wald statistic for the same difference computed with the common 2SLS
# residual u. It is numerically identical to the Hansen J statistic
# (J is a Wald test of equality of the two just-identified estimates).
equality_wald_common_residual <- function(X, Z_S, Z_T, fit_S, fit_T, u) {
  n <- nrow(X)
  diff <- fit_T$b[ncol(X)] - fit_S$b[ncol(X)]
  psi <- iv_influence(X, Z_T, u) - iv_influence(X, Z_S, u)
  (diff / (sqrt(sum(psi^2)) / n))^2
}
