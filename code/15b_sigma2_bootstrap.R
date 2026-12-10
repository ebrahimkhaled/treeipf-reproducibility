# ==============================================================================
# 15b_sigma2_bootstrap.R  --  can the bootstrap remove the upward bias of sigma^2?
#
# Reads the linear-outcome cohorts of 07b run with B = 30 (results/reps/S6_B30),
# which keep the residual variance re-estimated in every bootstrap world.
# The bootstrap world shows the inflation  k = mean(sigma2*) / sigma2-hat;
# the corrected estimate is sigma2-hat / k.  We compare both with the truth
# (2.25) and see what the correction does to the coverage of the intervals.
# usage: Rscript 15b_sigma2_bootstrap.R
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
res_dir <- file.path(root_dir, "results")
SIGMA2 <- 1.5^2

files <- list.files(file.path(res_dir, "reps", "S6_B30"), "^gaussian_linear.*\\.rds$", full.names = TRUE)
runs <- Filter(function(x) is.null(x$error), lapply(files, readRDS))
cat(sprintf("%d cohorts\n", length(runs)))

d <- rbindlist(lapply(runs, function(x) {
  k <- mean(x$sigma2_draws, na.rm = TRUE) / x$sigma2
  dr <- x$draws
  data.table(n = x$task$n, rho = x$task$rho, rep = x$task$rep, term = names(x$est),
             est = x$est, se_model = x$se_model, target = x$target,
             se_boot = apply(dr, 2, sd, na.rm = TRUE), bias_boot = colMeans(dr, na.rm = TRUE) - x$est,
             s2 = x$sigma2, k = k, n_s2 = sum(!is.na(x$sigma2_draws)))
}))
d <- d[term != "(Intercept)"]

# residual variance against the truth
s <- unique(d[, .(n, rho, rep, s2, k, n_s2)])
s_sum <- s[, .(plain = mean(s2) / SIGMA2, corrected = mean(s2 / k) / SIGMA2,
               sd_plain = sd(s2) / SIGMA2, sd_corrected = sd(s2 / k) / SIGMA2,
               draws = mean(n_s2), R = .N), by = .(n, rho)]
fwrite(s_sum, file.path(res_dir, "sim_S6_sigma2_correction.csv"))
print(s_sum)

# coverage: model-based interval, and the corrected interval of the paper
# (bias-corrected estimate, larger of bootstrap and model-based SE), with and without
# the corrected residual variance in the model-based SE
d[, se_model_c := se_model / sqrt(k)]
d[, est_bc := est - bias_boot]
cv <- function(e, s, t) mean(abs(e - t) <= 1.96 * s, na.rm = TRUE)
c_sum <- d[, .(model = cv(est, se_model, target), model_c = cv(est, se_model_c, target),
               corr = cv(est_bc, pmax(se_boot, se_model), target), corr_c = cv(est_bc, pmax(se_boot, se_model_c), target),
               se_sd = mean(se_model) / sd(est), se_sd_c = mean(se_model_c) / sd(est), R = .N), by = .(n, rho, term)]
fwrite(c_sum, file.path(res_dir, "sim_S6_sigma2_coverage.csv"))
print(c_sum)
print(c_sum[term != "X5", .(model = median(model), model_c = median(model_c), corr = median(corr), corr_c = median(corr_c))])
print(c_sum[term == "X5", .(t1 = range(1 - corr), t1_c = range(1 - corr_c))])
