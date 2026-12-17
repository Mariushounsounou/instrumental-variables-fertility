# Diagnostics for instrument validity, heteroskedasticity and identification.

# Covariate balance across the two values of a binary instrument z:
# difference in means, standardised difference (pooled standard deviation
# from the average of the two group variances) and Welch p-value.
covariate_balance <- function(x, z) {
  x1 <- x[z == 1]; x0 <- x[z == 0]
  c(difference = mean(x1) - mean(x0),
    std_difference = (mean(x1) - mean(x0)) / sqrt((var(x1) + var(x0)) / 2),
    p_welch = t.test(x1, x0)$p.value)
}

# Robust (HC1) F test that all coefficients of the regression of z on the
# covariates are zero.
joint_balance_test <- function(d, z, covariates) {
  X <- cbind(1, as.matrix(d[covariates]))
  fit <- ols_hc1(X, d[[z]])
  w <- wald_test(fit, seq_along(covariates) + 1)
  data.frame(instrument = z, covariates = paste(covariates, collapse = ", "),
             q = length(covariates), F_robust = unname(w["F"]),
             df2 = unname(w["df2"]), p = unname(w["p"]))
}

# Koenker (1981) test of conditional homoskedasticity: n R^2 from the
# regression of the squared residual on the non-constant instruments
# (a constant is included). Z must have the constant in its first column.
koenker_test <- function(Z, u) {
  fit <- lm(I(u^2) ~ Z[, -1])
  stat <- length(u) * summary(fit)$r.squared
  df <- ncol(Z) - 1
  c(statistic = stat, df = df, p = pchisq(stat, df, lower.tail = FALSE))
}

# Eigenvalues of the moment covariance matrix S = (1/n) sum u_i^2 z_i z_i'
# computed with instrument columns rescaled to unit standard deviation
# (the constant is kept), and the implied condition number.
moment_conditioning <- function(Z, u) {
  scale_z <- c(1, apply(Z[, -1], 2, sd))
  ev <- eigen(crossprod(sweep(Z, 2, scale_z, "/") * u) / nrow(Z),
              symmetric = TRUE, only.values = TRUE)$values
  c(eig_min = min(ev), eig_max = max(ev), condition = max(ev) / min(ev))
}

# Hausman-type endogeneity test by control function: the coefficient on the
# first-stage residual in the outcome equation, with robust variance.
# Only the endogenous-regressor coefficient is tested, so the test inherits
# the validity assumptions of the instruments used.
control_function_test <- function(X, Z, D, y) {
  v <- ols_hc1(Z, D)$u
  fit <- ols_hc1(cbind(X, v), y)
  k <- ncol(X) + 1
  se <- sqrt(fit$V[k, k])
  c(coef = fit$b[k], se = se, z = fit$b[k] / se, p = 2 * pnorm(-abs(fit$b[k] / se)))
}

# Decomposition of the joint 2SLS coefficient into instrument-specific IV
# coefficients. After partialling out the controls C, with residualised
# instruments R = (S, T), first-stage coefficients pi = (R'R)^-1 R'D and
# covariances m = R'D/n, q = R'Y/n:
#   beta_j = q_j / m_j  and  beta_2SLS = sum_j w_j beta_j,  w_j = pi_j m_j / (pi'm).
instrument_weights <- function(C, S, Tt, D, Y) {
  resid_C <- function(v) resid(lm(v ~ 0 + C))
  Rz <- cbind(resid_C(S), resid_C(Tt)); Dr <- resid_C(D); Yr <- resid_C(Y)
  n <- length(D)
  pi_ <- solve(crossprod(Rz), crossprod(Rz, Dr))
  m <- crossprod(Rz, Dr) / n
  q <- crossprod(Rz, Yr) / n
  w <- (pi_ * m) / sum(pi_ * m)
  beta_j <- drop(q / m)
  data.frame(instrument = c("samesex", "multi2nd"), pi = unname(drop(pi_)), m = unname(drop(m)),
             beta_j = unname(beta_j), weight = unname(drop(w)), reconstruction = sum(w * beta_j))
}
