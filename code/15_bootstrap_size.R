# ==============================================================================
# 15_bootstrap_size.R  --  is B* = 30 enough?  (reads the run of 07b)
#
# 1. the first 30 of the 200 draws must give the published B = 30 results
# 2. bias reduction, coverage and RMSE of the corrected estimate for
#    B = 30, 50, 100 and 200 draws (first B draws of the same run)
# 3. how far the per-cohort bootstrap SE and bias at B move from their B = 200
#    values (Monte Carlo error of the bootstrap itself)
# 4. residual variance: the inflation of sigma^2-hat in the real world against
#    the inflation the bootstrap world shows (linear outcome)
# usage: Rscript 15_bootstrap_size.R
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
res_dir <- file.path(root_dir, "results")
B_SET <- c(30L, 50L, 100L, 200L)

files <- list.files(file.path(res_dir, "reps", "S6_B200"), "\\.rds$", full.names = TRUE)
runs <- Filter(function(x) is.null(x$error), lapply(files, readRDS))
cat(sprintf("%d cohorts read, %d failed\n", length(runs), length(files) - length(runs)))

# per cohort and term, for every B
per_b <- rbindlist(lapply(runs, function(x) {
  tk <- x$task; terms <- names(x$est)
  rbindlist(lapply(B_SET, function(B) {
    d <- x$draws[seq_len(B), , drop = FALSE]
    data.table(family = tk$family, scenario = tk$scenario, n = tk$n, rho = tk$rho, rep = tk$rep,
               B = B, term = terms, est = x$est, se_model = x$se_model, target = x$target,
               se_boot = apply(d, 2, sd, na.rm = TRUE), bias_boot = colMeans(d, na.rm = TRUE) - x$est,
               q025 = apply(d, 2, quantile, 0.025, na.rm = TRUE),
               q975 = apply(d, 2, quantile, 0.975, na.rm = TRUE))
  }))
}))
per_b <- per_b[term != "(Intercept)"]

# 1. check against the published B = 30 run
old <- rbindlist(lapply(list.files(file.path(res_dir, "reps", "S6"), "\\.rds$", full.names = TRUE),
                        function(f) { x <- readRDS(f); if (is.data.table(x)) x else NULL }))
chk <- merge(per_b[B == 30], old[, .(family, scenario, n, rho, rep, term, se_old = se_boot,
                                     bias_old = bias_boot, est_old = est)],
             by = c("family", "scenario", "n", "rho", "rep", "term"))
cat(sprintf("check vs published B = 30: %d rows, max |est diff| %.2e, max |SE diff| %.2e, max |bias diff| %.2e\n",
            nrow(chk), max(abs(chk$est - chk$est_old)), max(abs(chk$se_boot - chk$se_old), na.rm = TRUE),
            max(abs(chk$bias_boot - chk$bias_old), na.rm = TRUE)))

# 2. the Study 6 summaries for every B (same rules as 10_summarise_results.R)
per_b[, se_use := pmax(se_boot, se_model)]
per_b[, est_bc := est - bias_boot]
cv <- function(lo, hi, t) { x <- lo <= t & t <= hi; x[is.na(x)] <- FALSE; mean(x) }
sm <- per_b[, .(bias = mean(est - target), bias_bc = mean(est_bc - target, na.rm = TRUE),
                rmse = sqrt(mean((est - target)^2)), rmse_bc = sqrt(mean((est_bc - target)^2, na.rm = TRUE)),
                cov_model = cv(est - 1.96 * se_model, est + 1.96 * se_model, target),
                cov_bc = cv(est_bc - 1.96 * se_use, est_bc + 1.96 * se_use, target),
                cov_basic = cv(2 * est - q975, 2 * est - q025, target),
                mean_se_boot = mean(se_boot, na.rm = TRUE), R = .N),
            by = .(B, family, scenario, n, rho, term)]
sm[, mcse_cov := sqrt(cov_bc * (1 - cov_bc) / R)]
fwrite(sm, file.path(res_dir, "sim_S6_bootstrap_by_B.csv"))

nonnull <- c("X1", "X2", "X3", "X4")
# same definitions as the text of the paper: medians over the non-null terms,
# RMSE ratio over the settings with a correct working model
headline <- sm[term %in% nonnull, .(red_linear = median((1 - abs(bias_bc) / abs(bias))[scenario == "linear"]),
                   red_nonlinear = median((1 - abs(bias_bc) / abs(bias))[scenario == "nonlinear"]),
                   cov_model = median(cov_model), cov_bc = median(cov_bc),
                   cov_bc_gauss = median(cov_bc[family == "gaussian"]),
                   cov_bc_binom = median(cov_bc[family == "binomial"]),
                   cov_bc_min = min(cov_bc), cov_basic = median(cov_basic),
                   rmse_ratio = median((rmse_bc / rmse)[scenario == "linear"])), by = B]
headline <- merge(headline, sm[term == "X5", .(t1_x5_min = min(1 - cov_bc), t1_x5_max = max(1 - cov_bc)), by = B], by = "B")
fwrite(headline, file.path(res_dir, "sim_S6_bootstrap_by_B_headline.csv"))
print(headline)

# 3. Monte Carlo error of the bootstrap: distance of the B-draw values from B = 200
ref <- per_b[B == 200, .(family, scenario, n, rho, rep, term, se200 = se_boot, bias200 = bias_boot)]
mc <- merge(per_b, ref, by = c("family", "scenario", "n", "rho", "rep", "term"))
mc <- mc[, .(se_rel_dev_median = median(abs(se_boot / se200 - 1), na.rm = TRUE),
             se_rel_dev_p90 = quantile(abs(se_boot / se200 - 1), 0.9, na.rm = TRUE),
             bias_dev_over_se_median = median(abs(bias_boot - bias200) / se_model, na.rm = TRUE),
             bias_dev_over_se_p90 = quantile(abs(bias_boot - bias200) / se_model, 0.9, na.rm = TRUE)), by = B]
fwrite(mc, file.path(res_dir, "sim_S6_bootstrap_mc_error.csv"))
print(mc)

# 4. residual variance (linear outcome only: there the true sigma^2 is 1.5^2).
# Because of a bookkeeping slip in the run only the last bootstrap world kept its
# sigma^2, so this compares averages over cohorts, not single cohorts.
s2 <- rbindlist(lapply(runs, function(x) {
  if (x$task$family != "gaussian") return(NULL)
  sd <- x$sigma2_draws; last <- if (length(sd)) sd[length(sd)] else NA_real_
  data.table(scenario = x$task$scenario, n = x$task$n, rho = x$task$rho, rep = x$task$rep,
             s2_hat = x$sigma2, s2_star = last)
}))
s2_sum <- s2[, .(real_world = mean(s2_hat) / 2.25, boot_world = mean(s2_star / s2_hat, na.rm = TRUE),
                 k = sum(!is.na(s2_star))), by = .(scenario, n, rho)]
fwrite(s2_sum, file.path(res_dir, "sim_S6_sigma2_inflation.csv"))
print(s2_sum)

# with a linear outcome, how often does the bootstrap SE decide the corrected interval?
# (when it does, the residual variance does not enter the interval at all)
print(per_b[B == 200 & family == "gaussian", .(boot_se_larger = mean(se_boot > se_model, na.rm = TRUE)), by = scenario])
