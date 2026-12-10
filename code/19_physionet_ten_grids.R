# ==============================================================================
# 19_physionet_ten_grids.R  --  PhysioNet audits with the ten-grid rule
#
# PhysioNet has 11,607 patients, and there the variance across grids is larger
# than the model-based SE (Table S19). The analyst rule of the paper is to run
# TreeIPF on ten grids, average the estimates and add the variance across grids,
# divided by ten, to the squared SE. This script applies that rule to the 50
# PhysioNet audit runs and to the PhysioNet XGBoost file.
#
# Each run rebuilds the same ensemble as 02_run_clinical_studies.R (same seed);
# the script checks this. The trimming budget is the default of the paper, 0.05
# (the first single-grid PhysioNet runs used 0.02).
# Every method that uses a grid (TreeIPF, Marg-IPF, Unif-rootn, Naive-Unif, PD,
# ALE) is averaged over the same ten grids.
#
# usage: Rscript 19_physionet_ten_grids.R [workers]
# ==============================================================================

root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
clin_file <- file.path(root_dir, "code", "02_run_clinical_studies.R")
source(clin_file)                       # defines the loaders, AUDIT, and sources the library
suppressPackageStartupMessages({ library(data.table); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 8L
K_GRIDS <- 10L
ALPHA <- 0.05
rep10 <- file.path(out_dir, "reps", "clinical10")
dir.create(rep10, recursive = TRUE, showWarnings = FALSE)

# combine K fits of one method: mean estimate, SE^2 = mean(SE^2) + var(est)/K
combine <- function(est, se) {
  k <- ncol(est)
  list(est = rowMeans(est), se = sqrt(rowMeans(se^2) + apply(est, 1, var) / k),
       grid_sd = apply(est, 1, sd))
}

audit_ten <- function(seed) {
  f <- file.path(rep10, sprintf("PhysioNet_%03d.rds", seed))
  if (file.exists(f)) return(readRDS(f))
  out <- tryCatch({
    dat <- load_physionet(); cfg <- AUDIT$PhysioNet
    X <- as.matrix(dat$X); y <- dat$y
    set.seed(1000L + seed)
    gl <- ipd_glm(X, y, "binomial")
    gbt <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L,
                      minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
    p <- ncol(X); terms <- names(gl$est)
    meth <- c("TreeIPF", "Naive-Unif", "Unif-rootn", "Marg-IPF", "PD", "ALE")
    E <- S <- setNames(lapply(meth, function(m) matrix(NA_real_, length(terms), K_GRIDS)), meth)
    mom_mean <- mom_sd <- matrix(NA_real_, p, K_GRIDS)
    cor_rec <- NULL
    for (k in seq_len(K_GRIDS)) {
      ft <- tree_ipf(gbt, M = cfg$M, alpha = ALPHA, effects = TRUE)
      ab <- ablation_grid(gbt, ft, ALPHA)
      fits <- list(TreeIPF = ft, `Naive-Unif` = ab[["uniform|full|grid"]],
                   `Unif-rootn` = ab[["uniform|trim|rootn"]], `Marg-IPF` = ab[["marginal|trim|rootn"]])
      for (m in names(fits)) { E[[m]][, k] <- as.numeric(fits[[m]]$est); S[[m]][, k] <- as.numeric(fits[[m]]$se) }
      # PD and ALE have no SE of their own; the paper pairs them with the TreeIPF SE
      E$PD[, k] <- ft$effects$pd; E$ALE[, k] <- ft$effects$ale
      S$PD[, k] <- S$ALE[, k] <- as.numeric(ft$se)
      mom_mean[, k] <- ft$moments$mean; mom_sd[, k] <- ft$moments$sd
      up <- upper.tri(ft$moments$cor)
      cor_rec <- cbind(cor_rec, ft$moments$cor[up])
      if (k == 1L) first <- list(est = as.numeric(ft$est), n_splits = ft$n_splits,
                                 routed_mass = ft$routed_mass, var_type = ft$grid$var_type)
    }
    coef <- rbindlist(lapply(meth, function(m) {
      cb <- combine(E[[m]], S[[m]])
      data.table(cohort = "PhysioNet", seed = seed, method = m, term = terms,
                 est = cb$est, se = cb$se, grid_sd = cb$grid_sd,
                 est_grid1 = E[[m]][, 1], se_grid1 = S[[m]][, 1])
    }))
    coef <- rbind(coef, data.table(cohort = "PhysioNet", seed = seed, method = "glm", term = terms,
                                   est = gl$est, se = gl$se, grid_sd = 0,
                                   est_grid1 = gl$est, se_grid1 = gl$se))
    emp_cor <- cor(X); up <- upper.tri(emp_cor)
    mom <- data.table(cohort = "PhysioNet", seed = seed, term = colnames(X),
                      var_type = first$var_type, emp_mean = colMeans(X), rec_mean = rowMeans(mom_mean),
                      emp_sd = apply(X, 2, sd), rec_sd = rowMeans(mom_sd),
                      n_splits = first$n_splits, routed_mass = first$routed_mass)
    cors <- data.table(cohort = "PhysioNet", seed = seed, emp = emp_cor[up], rec = rowMeans(cor_rec),
                       pair = outer(colnames(X), colnames(X), paste, sep = ":")[up])
    list(coef = coef, moments = mom, cors = cors, grid1_est = first$est, n_hat = gbt$n_hat,
         B = length(gbt$trees), error = NA_character_)
  }, error = function(e) list(error = conditionMessage(e)))
  saveRDS(out, f)
  out
}

xgb_ten <- function() {
  suppressPackageStartupMessages(library(xgboost))
  dat <- load_physionet(); X <- as.matrix(dat$X); y <- dat$y
  gl <- ipd_glm(X, y, "binomial")
  xp <- file.path(out_dir, "libmodels", "physionet_xgboost.json")
  fx <- read_xgb_json(xp, subsample = 0.8)
  run_mode <- function(mode) {
    set.seed(4243L)
    fits <- lapply(seq_len(K_GRIDS), function(k) tree_ipf(fx, M = 5000L, alpha = ALPHA, cover_mode = mode))
    combine(sapply(fits, function(f) as.numeric(f$est)), sapply(fits, function(f) as.numeric(f$se)))
  }
  h <- run_mode("hessian"); cnt <- run_mode("count")
  data.table(term = names(gl$est), glm = gl$est, glm_se = gl$se,
             xgb_ipf = h$est, xgb_se = h$se, xgb_grid_sd = h$grid_sd,
             xgb_count = cnt$est, xgb_count_se = cnt$se, n_hat = fx$n_hat, grids = K_GRIDS)
}

if (sys.nframe() == 0L) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
  todo <- seq_len(N_SEEDS)
  if (length(args) >= 2) todo <- as.integer(strsplit(args[2], ",")[[1]])
  cat(sprintf("[%s] PhysioNet ten-grid audit: %d runs, %d workers\n", format(Sys.time(), "%H:%M"), length(todo), workers))
  cl <- makeCluster(workers)
  clusterExport(cl, c("clin_file", "root_dir", "rep10", "K_GRIDS", "ALPHA", "combine", "audit_ten"))
  clusterEvalQ(cl, { Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
                     source(clin_file); suppressPackageStartupMessages(library(data.table)); NULL })
  res <- parLapplyLB(cl, todo, audit_ten, chunk.size = 1)
  stopCluster(cl)
  errs <- sapply(res, function(r) !is.na(r$error))
  cat(sprintf("[%s] done, %d errors\n", format(Sys.time(), "%H:%M"), sum(errs)))
  if (any(errs)) print(sapply(res[errs], `[[`, "error"))
  if (length(todo) < N_SEEDS) quit(save = "no")

  # every run must rebuild the published ensemble (same cohort size read, same number of trees)
  chk <- sapply(seq_len(N_SEEDS), function(s) {
    old <- readRDS(file.path(rep_dir, sprintf("PhysioNet_%03d.rds", s)))$meta
    abs(old$n_hat - res[[s]]$n_hat) + abs(old$B - res[[s]]$B)
  })
  cat(sprintf("ensembles that differ from the published runs: %d of %d\n", sum(chk > 1e-8), N_SEEDS))
  stopifnot(all(chk < 1e-8))

  # replace the PhysioNet rows; keep the single-grid files for the record
  for (nm in c("coefficients", "moments", "correlations")) {
    f <- file.path(out_dir, sprintf("clinical_audit_%s.csv", nm))
    f1 <- file.path(out_dir, sprintf("clinical_audit_%s_onegrid.csv", nm))
    if (!file.exists(f1)) file.copy(f, f1)
    old <- fread(f1)
    key <- c(coefficients = "coef", moments = "moments", correlations = "cors")[[nm]]
    new <- rbindlist(lapply(res, `[[`, key))
    if (nm == "coefficients") new <- new[, .(cohort, seed, method, term, est, se)]
    fwrite(rbind(old[cohort != "PhysioNet"], new, fill = TRUE), f)
  }
  fwrite(rbindlist(lapply(res, `[[`, "coef")), file.path(out_dir, "physionet_ten_grids.csv"))

  fx1 <- file.path(out_dir, "physionet_xgboost_onegrid.csv")
  if (!file.exists(fx1)) file.copy(file.path(out_dir, "physionet_xgboost.csv"), fx1)
  fwrite(xgb_ten(), file.path(out_dir, "physionet_xgboost.csv"))
  cat("ten-grid PhysioNet results written\n")
}
