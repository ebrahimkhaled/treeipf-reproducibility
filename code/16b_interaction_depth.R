# ==============================================================================
# 16b_interaction_depth.R  --  a second, whole-model diagnostic:
# average interaction depth = number of different predictors on a root-to-leaf
# path, weighted by the training mass of the leaf, averaged over trees.
# It describes the whole model, not one pair, so we set it beside the pair
# measures of 16_pair_diagnostic.R and ask which predicts the rebuilt correlation.
# Same ensembles and seeds as 16_pair_diagnostic.R.
# usage: Rscript 16b_interaction_depth.R [workers] [R]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
sim_file <- file.path(root_dir, "code", "01_run_simulations.R")
source(sim_file)

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 6L
R_DIAG  <- if (length(args) >= 2) as.integer(args[2]) else 100L
out_dir <- file.path(root_dir, "results")
rep_dir <- file.path(out_dir, "reps", "depth")

interaction_depth <- function(forest) {
  per_tree <- vapply(forest$trees, function(tr) {
    K <- length(tr$feat); p <- length(forest$var_names)
    on <- matrix(FALSE, K, p)
    for (r in seq_len(K)) if (tr$feat[r] > 0L) {
      fl <- on[r, ]; fl[tr$feat[r]] <- TRUE
      on[tr$left[r], ] <- fl; on[tr$right[r], ] <- fl
    }
    lv <- which(tr$feat == 0L)
    sum(tr$size[lv] / tr$size[1] * rowSums(on[lv, , drop = FALSE]))
  }, 0)
  mean(per_tree)
}

tasks_p <- rbind(tasks_for(1)[rho > 0 & rep <= R_DIAG], tasks_for(2)[rep <= R_DIAG])

sim_one <- function(i, tasks) {
  task <- as.list(tasks[i])
  f <- file.path(rep_dir, sprintf("%s_%s_n%d_r%.1f_d%d_%03d.rds", task$study, task$family,
                                  task$n, task$rho, task$depth, task$rep))
  if (file.exists(f)) return(f)
  res <- tryCatch({
    set.seed(task$seed)
    X <- draw_x(task$n, task$rho, 0L)
    y <- draw_y(X, task$family, task$scenario, task$b5)
    minb <- if (task$study == "S1") max(8L, round(task$n / 60)) else 10L
    gbt <- gbt_for(task, X, y, minb)
    data.table(study = task$study, family = task$family, n = task$n, rho = task$rho,
               depth = task$depth, rep = task$rep, int_depth = interaction_depth(gbt))
  }, error = function(e) list(error = conditionMessage(e)))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  f
}

clin_one <- function(i, grid) {
  g <- as.list(grid[i])
  f <- file.path(rep_dir, sprintf("clin_%s_%03d.rds", g$cohort, g$seed))
  if (file.exists(f)) return(f)
  res <- tryCatch({
    dat <- if (g$cohort == "Pima") load_pima() else load_physionet()
    cfg <- AUDIT[[g$cohort]]
    X <- as.matrix(dat$X); y <- dat$y
    set.seed(1000L * (g$cohort == "PhysioNet") + g$seed)
    gl <- ipd_glm(X, y, "binomial")           # keeps the random stream as in the audit
    gbt <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L,
                      minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
    data.table(cohort = g$cohort, seed = g$seed, B = length(gbt$trees), int_depth = interaction_depth(gbt))
  }, error = function(e) list(error = conditionMessage(e)))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  f
}

if (sys.nframe() == 0L) {
  clin_env <- new.env()
  lines <- readLines(file.path(root_dir, "code", "02_run_clinical_studies.R"))
  stop_at <- grep("^# A. one audit run", lines)[1] - 2L
  eval(parse(text = lines[1:stop_at]), envir = clin_env)
  load_pima <- clin_env$load_pima; load_physionet <- clin_env$load_physionet
  AUDIT <- clin_env$AUDIT; data_dir <- clin_env$data_dir
  grid_c <- CJ(cohort = c("Pima", "PhysioNet"), seed = 1:50)

  cl <- makeCluster(workers)
  clusterExport(cl, c("sim_file", "root_dir"))
  clusterCall(cl, function(p) invisible(.libPaths(p)), .libPaths())
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(data.table); library(arrow) })
                     source(sim_file); NULL })
  clusterExport(cl, c("interaction_depth", "rep_dir", "sim_one", "clin_one", "tasks_p", "grid_c",
                      "load_pima", "load_physionet", "AUDIT", "data_dir"))
  invisible(parLapplyLB(cl, seq_len(nrow(grid_c)), clin_one, grid = grid_c))
  invisible(parLapplyLB(cl, seq_len(nrow(tasks_p)), sim_one, tasks = tasks_p))
  stopCluster(cl)

  rd <- function(f) { x <- readRDS(f); if (is.list(x) && !is.null(x$error)) NULL else x }
  sims <- rbindlist(lapply(list.files(rep_dir, "^S[12]_", full.names = TRUE), rd))
  ps <- fread(file.path(out_dir, "pair_diagnostic_sim.csv"))
  sims <- merge(ps, sims, by = c("study", "family", "n", "rho", "depth", "rep"))
  sims[, share := rec / emp]
  fwrite(sims, file.path(out_dir, "pair_diagnostic_sim_depth.csv"))
  clin <- rbindlist(lapply(list.files(rep_dir, "^clin_", full.names = TRUE), rd))
  pc <- fread(file.path(out_dir, "pair_diagnostic_clinical.csv"))
  clin <- merge(pc, clin[, .(cohort, seed, int_depth)], by = c("cohort", "seed"))
  clin[, share := rec / emp]
  fwrite(clin, file.path(out_dir, "pair_diagnostic_clinical_depth.csv"))

  # which measure predicts the share of the correlation rebuilt?
  cat("simulation: correlation with share rebuilt\n")
  print(sims[, .(co_split_mass = cor(cos_mass, share), co_split_trees = cor(cos_trees, share),
                 interaction_depth = cor(int_depth, share))])
  print(sims[, .(share = mean(share), int_depth = mean(int_depth), mass = mean(cos_mass)), by = .(study, n, depth)][order(study, depth, n)])
  cc <- clin[abs(emp) >= 0.1]
  cat("clinical (pairs with |r| >= 0.1): Spearman correlation with share rebuilt\n")
  print(cc[, .(co_split_mass = cor(cos_mass, share, method = "spearman"),
               co_split_trees = cor(cos_trees, share, method = "spearman"),
               interaction_depth = cor(int_depth, share, method = "spearman"),
               depth_mean = mean(int_depth), depth_sd = sd(int_depth)), by = cohort])
}
