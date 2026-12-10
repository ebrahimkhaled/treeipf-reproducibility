# ==============================================================================
# 16_pair_diagnostic.R  --  can a correlation be rebuilt?  A check on the file
#
# Proposition 1(c): the correlation of X_j and X_k can only be rebuilt from
# trees whose paths split on both.  Two numbers, read from the file alone:
#   co-split mass   share of training mass whose path splits on both X_j and X_k,
#                   averaged over trees (the pair version of split-routed mass)
#   co-split trees  share of trees with at least one such path
# We rebuild the ensembles of Study 1 (rho = 0.4, 0.7), Study 2 (depth 1-5) and
# the Pima / PhysioNet audits with their original seeds, compute both numbers
# and set them against how much of the true correlation TreeIPF rebuilt.
#
# usage: Rscript 16_pair_diagnostic.R [workers] [R]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
sim_file <- file.path(root_dir, "code", "01_run_simulations.R")
source(sim_file)

args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 6L
R_DIAG  <- if (length(args) >= 2) as.integer(args[2]) else 100L
out_dir <- file.path(root_dir, "results")
rep_dir <- file.path(out_dir, "reps", "pairs")

# co-split mass and co-split trees for every pair of predictors
pair_cosplit <- function(forest) {
  p <- length(forest$var_names)
  mass <- matrix(0, p, p); trees <- matrix(0, p, p)
  for (tr in forest$trees) {
    K <- length(tr$feat)
    on <- matrix(FALSE, K, p)
    for (r in seq_len(K)) if (tr$feat[r] > 0L) {
      fl <- on[r, ]; fl[tr$feat[r]] <- TRUE
      on[tr$left[r], ] <- fl; on[tr$right[r], ] <- fl
    }
    lv <- which(tr$feat == 0L)
    w <- tr$size[lv] / tr$size[1]
    L <- on[lv, , drop = FALSE] * 1
    both <- crossprod(L * w, L)              # mass of leaves whose path has j and k
    mass <- mass + both
    trees <- trees + (crossprod(L) > 0)
  }
  nt <- length(forest$trees)
  dimnames(mass) <- dimnames(trees) <- list(forest$var_names, forest$var_names)
  list(mass = mass / nt, trees = trees / nt)
}

# --- simulated cohorts --------------------------------------------------------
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
    cs <- pair_cosplit(gbt)
    data.table(study = task$study, family = task$family, n = task$n, rho = task$rho,
               depth = task$depth, rep = task$rep, B = length(gbt$trees),
               emp = cor(X[, 1], X[, 2]), cos_mass = cs$mass[1, 2], cos_trees = cs$trees[1, 2])
  }, error = function(e) list(error = conditionMessage(e)))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  f
}

# --- clinical audits (same seeds and settings as 02_run_clinical_studies.R) ---
clin_one <- function(i, grid) {
  g <- as.list(grid[i])
  f <- file.path(rep_dir, sprintf("clin_%s_%03d.rds", g$cohort, g$seed))
  if (file.exists(f)) return(f)
  res <- tryCatch({
    dat <- if (g$cohort == "Pima") load_pima() else load_physionet()
    cfg <- AUDIT[[g$cohort]]
    X <- as.matrix(dat$X); y <- dat$y
    set.seed(1000L * (g$cohort == "PhysioNet") + g$seed)
    gl <- ipd_glm(X, y, "binomial")
    gbt <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L,
                      minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
    cs <- pair_cosplit(gbt)
    up <- upper.tri(cs$mass)
    data.table(cohort = g$cohort, seed = g$seed, B = length(gbt$trees),
               pair = outer(colnames(X), colnames(X), paste, sep = ":")[up],
               cos_mass = cs$mass[up], cos_trees = cs$trees[up])
  }, error = function(e) list(error = conditionMessage(e)))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, f)
  f
}

if (sys.nframe() == 0L) {
  clin_env <- new.env()
  lines <- readLines(file.path(root_dir, "code", "02_run_clinical_studies.R"))
  stop_at <- grep("^# A. one audit run", lines)[1] - 2L
  eval(parse(text = lines[1:stop_at]), envir = clin_env)   # data loaders and AUDIT only
  load_pima <- clin_env$load_pima; load_physionet <- clin_env$load_physionet
  AUDIT <- clin_env$AUDIT; data_dir <- clin_env$data_dir
  grid_c <- CJ(cohort = c("Pima", "PhysioNet"), seed = 1:50)

  cat(sprintf("[%s] pair diagnostic: %d simulated, %d clinical, %d workers\n",
              format(Sys.time(), "%H:%M"), nrow(tasks_p), nrow(grid_c), workers))
  cl <- makeCluster(workers)
  clusterExport(cl, c("sim_file", "root_dir"))
  clusterCall(cl, function(p) invisible(.libPaths(p)), .libPaths())
  clusterEvalQ(cl, { suppressPackageStartupMessages({ library(data.table); library(arrow) })
                     source(sim_file); NULL })
  clusterExport(cl, c("pair_cosplit", "rep_dir", "sim_one", "clin_one", "tasks_p", "grid_c",
                      "load_pima", "load_physionet", "AUDIT", "data_dir"))
  invisible(parLapplyLB(cl, seq_len(nrow(grid_c)), clin_one, grid = grid_c))
  invisible(parLapplyLB(cl, seq_len(nrow(tasks_p)), sim_one, tasks = tasks_p))
  stopCluster(cl)

  # merge with what TreeIPF rebuilt (cached replicates)
  rd <- function(f) { x <- readRDS(f); if (is.list(x) && !is.null(x$error)) NULL else x }
  sims <- rbindlist(lapply(list.files(rep_dir, "^S[12]_", full.names = TRUE), rd))
  rec <- rbindlist(lapply(seq_len(nrow(tasks_p)), function(i) {
    task <- as.list(tasks_p[i]); x <- readRDS(rep_file(task))
    if (!is.null(x$error)) return(NULL)
    e <- x$est[x$est$method == "TreeIPF" & x$est$term == "X1", ]
    data.table(study = task$study, family = task$family, n = task$n, rho = task$rho,
               depth = task$depth, rep = task$rep, B_cached = e$B, rec = e$rho12,
               x1_est = e$est, x1_se = e$se, x1_target = e$target)
  }))
  sims <- merge(sims, rec, by = c("study", "family", "n", "rho", "depth", "rep"))
  fwrite(sims, file.path(out_dir, "pair_diagnostic_sim.csv"))

  clin <- rbindlist(lapply(list.files(rep_dir, "^clin_", full.names = TRUE), rd))
  cors <- fread(file.path(out_dir, "clinical_audit_correlations.csv"))
  meta <- rbindlist(lapply(list.files(file.path(out_dir, "reps", "clinical"), "^(Pima|PhysioNet)_",
                                      full.names = TRUE), function(f) readRDS(f)$meta))
  clin <- merge(clin, cors, by = c("cohort", "seed", "pair"))
  clin <- merge(clin, meta[, .(cohort, seed, B_cached = B)], by = c("cohort", "seed"))
  fwrite(clin, file.path(out_dir, "pair_diagnostic_clinical.csv"))
  cat(sprintf("[%s] pair diagnostic done; ensembles match cache: sim %.3f, clinical %.3f\n",
              format(Sys.time(), "%H:%M"), mean(sims$B == sims$B_cached), mean(clin$B == clin$B_cached)))
}
