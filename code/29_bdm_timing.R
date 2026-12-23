# ==============================================================================
# 29_bdm_timing.R  --  computing time on one core, by number of predictors
# XGBoost files of Study 9 (logistic outcome, n = 1500), first three cohorts per setting
# run it alone on the machine: Rscript 29_bdm_timing.R
# ==============================================================================
Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/"), OMP_NUM_THREADS = "1")
source(file.path(Sys.getenv("TREEIPF_ROOT"), "code", "23_bdm_studies.R"))
data.table::setDTthreads(1)
sec <- function(x) system.time(x)[["elapsed"]]
out <- rbindlist(lapply(c(5L, 12L, 25L, 50L, 100L), function(p0) rbindlist(lapply(1:3, function(r0) {
  t <- as.list(tasks_bdm("many")[family == "binomial" & p == p0 & rep == r0]); set.seed(t$seed)
  X <- draw_many(t$n, t$rho, t$p); b <- beta_many(t$family, t$p); y <- rbinom(t$n, 1, sig(as.vector(cbind(1, X) %*% b)))
  a <- sec(g <- xgb_cv_fit(X, y, t$family)); fo <- g$forest
  d <- sec(tree_ipf2(fo, M = 5000L)); e <- sec(f <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE))
  k <- sec(boot_any(fo, f, xgb_refit(t$family, g$rounds, NA_real_), function(z) tree_ipf2(z, M = 2500L, region = "relax", refine = N_REFINE)$est, 5L))
  data.table(p = p0, rep = r0, trees = g$rounds, train = a, fit_plain = d, fit_refined = e, boot30 = 6 * k)
}))))
fwrite(out[, lapply(.SD, median), by = p, .SDcols = c("trees", "train", "fit_plain", "fit_refined", "boot30")], file.path(Sys.getenv("TREEIPF_ROOT"), "results", "bdm_timing.csv"))
print(out)
