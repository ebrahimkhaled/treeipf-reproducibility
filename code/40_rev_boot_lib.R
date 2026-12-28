# ==============================================================================
# 40_rev_boot_lib.R  --  bootstrap correction in rounds (additions of 25 December 2026). Source 00, 01 (or 00 only) and 21 first.
#
# Round 1 is the bootstrap of the paper: cohorts from (Q*, mu-hat), retraining, TreeIPF.
#   m1 = mean of the refitted estimates.  Correction by subtraction: 2 est - m1.
# Round 2 repeats it with the mean function moved so that its working model has the
#   corrected coefficients:  link(mu) + (theta1 - est)'z + constant (same mean outcome).
#   m2 = mean of the refitted estimates.  New value: theta1 + (est - m2).
# The fixed point is the coefficient vector for which retraining gives, on average,
# the estimate read from the file.
# ==============================================================================

# mean function of a world whose coefficients are moved from fit$est to theta
tilt_world <- function(forest, fit, theta) {
  d <- (theta - fit$est)[-1]; d[is.na(d)] <- 0
  lp <- as.vector(fit$Z %*% d); q <- fit$q
  if (forest$family == "gaussian") {
    mu <- fit$mu + lp - sum(q * lp)
    v <- function(a) sum(q * a^2) - sum(q * a)^2
    s2 <- if (!is.na(fit$sigma2)) fit$sigma2 else forest$sigma2
    # the total variance of the outcome is fixed, so a larger signal leaves less noise
    s2 <- max(s2 - (v(mu) - v(fit$mu)), 0.25 * s2)
    return(list(mu = mu, sigma2 = s2))
  }
  eta <- qlogis(clamp(fit$mu)) + lp; m0 <- sum(q * fit$mu)
  a <- uniroot(function(a) sum(q * sig(eta + a)) - m0, c(-30, 30))$root
  list(mu = sig(eta + a), sigma2 = NA_real_)
}

# refitted estimates of B cohorts drawn from one world
world_draws <- function(forest, fit, world, refit, analyse, B = 30L, jitter = FALSE) {
  n <- forest$n_hat; M <- nrow(fit$Z)
  draws <- matrix(NA_real_, B, length(fit$est), dimnames = list(NULL, names(fit$est)))
  for (r in seq_len(B)) {
    idx <- sample.int(M, n, TRUE, prob = fit$q)
    Zs <- fit$Z[idx, , drop = FALSE]
    if (jitter) Zs <- jitter_cells(Zs, fit$grid)
    ys <- if (forest$family == "gaussian") world$mu[idx] + rnorm(n, 0, sqrt(world$sigma2)) else
      if (forest$family == "poisson") rpois(n, world$mu[idx]) else rbinom(n, 1, world$mu[idx])
    fs <- tryCatch(refit(Zs, ys), error = function(e) NULL)
    if (is.null(fs)) next
    e <- tryCatch(analyse(fs), error = function(e) NULL)
    if (!is.null(e)) draws[r, names(e)] <- e
  }
  draws
}

# move every drawn patient uniformly inside its knot interval (continuous predictors);
# no leaf box is left, so no leaf share changes, but the ties disappear
jitter_cells <- function(Z, grid) {
  for (j in which(grid$var_type == "continuous")) {
    kn <- grid_knots(grid$sets[[j]]); k <- findInterval(Z[, j], kn, all.inside = TRUE)
    Z[, j] <- kn[k] + runif(nrow(Z)) * (kn[k + 1L] - kn[k])
  }
  Z
}

draw_means <- function(D) {
  # a predictor that a refit never splits has no estimate in that world and is left out there
  list(m = colMeans(D, na.rm = TRUE), s = apply(D, 2, sd, na.rm = TRUE), k = colSums(!is.na(D)))
}
