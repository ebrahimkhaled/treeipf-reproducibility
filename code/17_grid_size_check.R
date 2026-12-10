# ==============================================================================
# 17_grid_size_check.R  --  how many grid points M does TreeIPF need?
#
#   A. Study 1 cohorts (n = 1500, rho = 0 and 0.7, both outcomes, first 25
#      replicates): M = 500, 1000, 2200, 5000, 10000, three grids each
#   B. PhysioNet (the ensemble of the PhysioNet extras, seed 1001, p = 10):
#      M = 1000, 2500, 5000, 10000, 20000, five grids each
# For each M: mean estimate and SE, and the SD across grids divided by the SE
# (the share of the SE that the grid's own randomness adds).
# usage: Rscript 17_grid_size_check.R [workers]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
sim_file <- file.path(root_dir, "code", "01_run_simulations.R")
source(sim_file)
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 6L
out_dir <- file.path(root_dir, "results")
M_SIM <- c(500L, 1000L, 2200L, 5000L, 10000L)
M_PHY <- c(1000L, 2500L, 5000L, 10000L, 20000L)

tasks_m <- tasks_for(1)[n == 1500L & rho %in% c(0, 0.7) & rep <= 25]

m_one <- function(i, tasks) {
  task <- as.list(tasks[i])
  set.seed(task$seed)
  X <- draw_x(task$n, task$rho, 0L); y <- draw_y(X, task$family, "linear", 0)
  gbt <- gbt_for(task, X, y, max(8L, round(task$n / 60)))
  target <- setNames(c(BETA[[task$family]][1:5], 0), c("(Intercept)", colnames(X)))
  rbindlist(lapply(M_SIM, function(M) rbindlist(lapply(1:3, function(g) {
    set.seed(task$seed + 300L + g)
    t0 <- proc.time()[["elapsed"]]
    f <- tree_ipf(gbt, M = M, alpha = 0.05)
    data.table(family = task$family, rho = task$rho, rep = task$rep, M = M, grid = g,
               term = names(f$est), est = f$est, se = f$se, target = target[names(f$est)],
               rho12 = f$moments$cor[1, 2], secs = proc.time()[["elapsed"]] - t0)
  }))))
}

if (sys.nframe() == 0L) {
  cl <- makeCluster(workers)
  clusterExport(cl, c("sim_file"))
  clusterCall(cl, function(p) invisible(.libPaths(p)), .libPaths())
  clusterEvalQ(cl, { suppressPackageStartupMessages(library(data.table)); source(sim_file); NULL })
  clusterExport(cl, c("m_one", "tasks_m", "M_SIM"))
  res <- rbindlist(parLapplyLB(cl, seq_len(nrow(tasks_m)), m_one, tasks = tasks_m))

  # B. PhysioNet: same ensemble as 12_checks.R part D
  suppressPackageStartupMessages(library(arrow))
  raw <- as.data.table(read_parquet(file.path(root_dir, "data", "physionet_ihd.parquet")))
  v <- c("age", "female", "hr_max", "sbp_min", "temp_max", "gcs_min", "bun_max", "creat_max", "wbc_max", "mechvent")
  s <- na.omit(raw[, c("y", v), with = FALSE])
  X <- as.matrix(data.frame(age10 = s$age / 10, female = s$female, hr10 = s$hr_max / 10, sbp10 = s$sbp_min / 10,
                            temp_max = s$temp_max, gcs_min = s$gcs_min, bun10 = s$bun_max / 10,
                            creat_max = s$creat_max, wbc10 = s$wbc_max / 10, mechvent = s$mechvent))
  set.seed(1001L)
  gbt <- fit_cv_gbt(X, as.integer(s$y), "binomial", B_max = 160L, lr = 0.06, maxdepth = 3L,
                    minbucket = 20L, subsample = 0.80, lambda = 2.0, nfolds = 5L)
  jobs <- CJ(M = M_PHY, grid = 1:5)
  clusterExport(cl, c("gbt", "jobs"))
  ph <- rbindlist(parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
    set.seed(5150L + jobs$grid[i]); t0 <- proc.time()[["elapsed"]]
    f <- tree_ipf(gbt, M = jobs$M[i], alpha = 0.02)
    data.table(M = jobs$M[i], grid = jobs$grid[i], term = names(f$est), est = f$est, se = f$se,
               secs = proc.time()[["elapsed"]] - t0)
  }))
  stopCluster(cl)
  fwrite(res, file.path(out_dir, "checks_grid_size_raw.csv"))
  fwrite(ph, file.path(out_dir, "checks_grid_size_physionet_raw.csv"))

  # summaries: grid SD relative to the SE, and the mean estimate, by M
  sm <- res[term != "(Intercept)", .(est = mean(est), se = mean(se), gsd = sd(est), target = target[1],
                                     secs = mean(secs)), by = .(family, rho, rep, M, term)]
  sm <- sm[, .(rel_bias = mean((est - target) / ifelse(target == 0, NA, target)), mean_se = mean(se),
               grid_sd_over_se = mean(gsd / se), secs = mean(secs)), by = .(family, rho, M, term)]
  fwrite(sm, file.path(out_dir, "checks_grid_size.csv"))
  sp <- ph[term != "(Intercept)", .(est = mean(est), se = mean(se), grid_sd_over_se = sd(est) / mean(se),
                                    secs = mean(secs)), by = .(M, term)]
  fwrite(sp, file.path(out_dir, "checks_grid_size_physionet.csv"))
  cat("grid size check done\n")
}
