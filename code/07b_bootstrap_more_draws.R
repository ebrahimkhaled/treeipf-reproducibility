# ==============================================================================
# 07b_bootstrap_more_draws.R  --  Study 6 again with more bootstrap draws
#
# Same cohorts, same ensembles and the same bootstrap seed as 07_run_bootstrap.R,
# but B_BOOT draws (default 200) and the full matrix of draws is kept, so the
# summaries can be recomputed for B = 30, 50, 100 and 200 from one run.
# Because the bootstrap loop is sequential and uses the same seed, the first 30
# draws repeat the B = 30 run exactly (a check, see 15_bootstrap_size.R).
#
# usage: Rscript 07b_bootstrap_more_draws.R [workers] [B_BOOT] [R]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
sim_file <- file.path(root_dir, "code", "01_run_simulations.R")
source(sim_file)

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 8L
B_BOOT  <- if (length(args) >= 2) as.integer(args[2]) else 200L
R_BOOT  <- if (length(args) >= 3) as.integer(args[3]) else 100L

t1 <- tasks_for(1)[n %in% c(600L, 1500L) & rho %in% c(0, 0.7) & rep <= R_BOOT]
t5 <- tasks_for(5)[scenario == "nonlinear" & n == 1500L & rep <= R_BOOT]
tasks_b <- rbind(t1, t5)
# optional 4th argument: only these outcome / working-model cells, e.g. "gaussian_linear"
# (used to rerun the linear cohorts once the residual variance of every bootstrap world was kept)
if (length(args) >= 4) tasks_b <- tasks_b[paste(family, scenario, sep = "_") %in% strsplit(args[4], ",")[[1]]]

draws_file <- function(task) {
  file.path(root_dir, "results", "reps", sprintf("S6_B%d", B_BOOT),
            sprintf("%s_%s_n%d_r%.1f_%03d.rds", task$family, task$scenario, task$n, task$rho, task$rep))
}

draws_one <- function(i, tasks) {
  task <- as.list(tasks[i])
  f <- draws_file(task)
  if (file.exists(f)) return(f)
  res <- tryCatch({
    set.seed(task$seed)
    X <- draw_x(task$n, task$rho, 0L)
    y <- draw_y(X, task$family, task$scenario, task$b5)
    minb <- if (task$study == "S1") max(8L, round(task$n / 60)) else 10L
    gbt <- gbt_for(task, X, y, minb)
    fit <- tree_ipf(gbt, M = 2200L, alpha = task$alpha)
    theta_I <- if (task$scenario == "linear") {
      setNames(c(BETA[[task$family]][1:5], 0), names(fit$est))
    } else true_projection(task$family, task$scenario, task$rho, 0L, fit$cuts)
    set.seed(task$seed + 5000000L)
    bt <- tree_ipf_boot(gbt, fit, B_boot = B_BOOT, M = 1500L, alpha = task$alpha)
    list(task = task, est = fit$est, se_model = fit$se,
         target = as.numeric(theta_I[names(fit$est)]), draws = bt$draws,
         sigma2 = fit$sigma2, sigma2_draws = bt$sigma2)
  }, error = function(e) list(error = conditionMessage(e)))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  f
}

if (sys.nframe() == 0L) {
  todo <- which(!file.exists(vapply(seq_len(nrow(tasks_b)), function(i) draws_file(as.list(tasks_b[i])), "")))
  cat(sprintf("[%s] bootstrap draws: %d cohorts, %d to run, B = %d, %d workers\n",
              format(Sys.time(), "%H:%M"), nrow(tasks_b), length(todo), B_BOOT, workers))
  if (length(todo)) {
    cl <- makeCluster(workers)
    clusterExport(cl, c("sim_file", "root_dir", "B_BOOT"))
    clusterEvalQ(cl, { suppressPackageStartupMessages(library(data.table)); source(sim_file); NULL })
    clusterExport(cl, c("draws_file", "draws_one", "tasks_b"))
    invisible(parLapplyLB(cl, todo, draws_one, tasks = tasks_b))
    stopCluster(cl)
  }
  cat(sprintf("[%s] bootstrap draws done\n", format(Sys.time(), "%H:%M")))
}
