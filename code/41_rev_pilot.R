# ==============================================================================
# 41_rev_pilot.R  --  PILOT for the bootstrap correction (seeds 7,100,000 and up, not used
# by any study). Used only to choose the rule; no number of it is reported as evidence.
# usage: Rscript 41_rev_pilot.R [workers] [cohorts] [minutes]
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "1")
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
Sys.setenv(TREEIPF_ROOT = root_dir)
me_file <- file.path(root_dir, "code", "41_rev_pilot.R")
source(file.path(root_dir, "code", "01_run_simulations.R"))
source(file.path(root_dir, "code", "21_bdm_lib.R"))
source(file.path(root_dir, "code", "40_rev_boot_lib.R"))
setDTthreads(1)
B <- 30L

# leak: the predictor without effect has correlation 0.7 with X1
draw_pilot <- function(n, rho, setting) {
  X <- draw_x(n, rho, 0L)
  if (setting == "leak") X[, 5] <- 0.7 * X[, 1] + sqrt(1 - 0.49) * X[, 5]
  X
}
one_pilot <- function(t) {
  set.seed(t$seed); fam <- t$family
  X <- draw_pilot(t$n, t$rho, t$setting)
  y <- draw_y(X, fam, if (t$setting == "rare") "rare" else "linear", 0)
  b <- if (t$setting == "rare") c(-2.9, BETA[[fam]][2:6]) else BETA[[fam]]
  names(b) <- c("(Intercept)", colnames(X))
  fo <- gbt_for(list(family = fam, depth = 3L), X, y, max(8L, round(t$n / 60)))
  fit <- tree_ipf(fo, M = 2200L, alpha = 0.05)
  full <- ipd_glm(X, y, fam, in_box(X, fit$cuts))
  refit <- function(Z, ys) refit_like(fo, Z, ys)
  an <- function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est
  w1 <- list(mu = fit$mu, sigma2 = if (!is.na(fit$sigma2)) fit$sigma2 else fo$sigma2)
  r1 <- draw_means(world_draws(fo, fit, w1, refit, an, B))
  bias <- r1$m - fit$est; k <- pmin(pmax(-bias / fit$est, 0), 0.5)
  add <- fit$est - bias; hyb <- ifelse(bias / fit$est > 0, add, fit$est / (1 - k))
  rA <- draw_means(world_draws(fo, fit, tilt_world(fo, fit, add), refit, an, B))
  rH <- draw_means(world_draws(fo, fit, tilt_world(fo, fit, hyb), refit, an, B))
  data.table(family = fam, setting = t$setting, n = t$n, rho = t$rho, rep = t$rep, term = names(b), target = b,
             est = fit$est, se = fit$se, m1 = r1$m, s1 = r1$s, add = add, hyb = hyb,
             mA = rA$m, sA = rA$s, mH = rH$m, sH = rH$s, full = full$est[names(b)], full_se = full$se[names(b)], n_hat = fo$n_hat)
}
tasks <- rbind(CJ(family = c("gaussian", "binomial"), n = c(600L, 1500L), rho = 0.7, setting = "main"),
               CJ(family = c("gaussian", "binomial"), n = 600L, rho = 0, setting = "main"),
               CJ(family = c("gaussian", "binomial"), n = 1500L, rho = 0.9, setting = "main"),
               CJ(family = c("gaussian", "binomial"), n = 1500L, rho = 0.4, setting = "leak"),
               data.table(family = "binomial", n = 1500L, rho = 0.4, setting = "rare"))
tasks[, cell := .I]
file_of <- function(t) file.path(root_dir, "results", "reps", "rev_pilot", sprintf("c%02d_%03d.rds", t$cell, t$rep))
run_pilot <- function(i, tk, stop_at) {
  t <- as.list(tk[i]); f <- file_of(t); if (file.exists(f) || Sys.time() > stop_at) return(NULL)
  t0 <- proc.time()[3]; r <- tryCatch(one_pilot(t), error = function(e) list(error = conditionMessage(e)))
  if (is.data.table(r)) r[, sec := proc.time()[3] - t0]
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); saveRDS(r, paste0(f, ".part")); file.rename(paste0(f, ".part"), f); NULL
}
if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE); workers <- if (length(a)) as.integer(a[1]) else 5L
  R <- if (length(a) > 1) as.integer(a[2]) else 24L; mins <- if (length(a) > 2) as.numeric(a[3]) else 600
  rmin <- if (length(a) > 3) as.integer(a[4]) else 1L
  tk <- tasks[rep(seq_len(nrow(tasks)), R)]; tk[, rep := rep(seq_len(R), each = nrow(tasks))]
  tk[, seed := 7100000L + 1000L * cell + rep]
  if (rmin > 1L) tk <- tk[rep >= rmin][order(-rep)]          # a second machine works from the other end
  stop_at <- Sys.time() + 60 * mins
  if (workers == 1L) { for (i in seq_len(nrow(tk))) run_pilot(i, tk, stop_at) } else {
    cl <- makeCluster(workers); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL })
    invisible(parLapplyLB(cl, seq_len(nrow(tk)), run_pilot, tk = tk, stop_at = stop_at, chunk.size = 1)); stopCluster(cl)
  }
  cat(format(Sys.time(), "%H:%M"), "pilot files:", length(list.files(file.path(root_dir, "results", "reps", "rev_pilot"), "rds$")), "of", nrow(tk), "\n")
}
