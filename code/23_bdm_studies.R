# ==============================================================================
# 23_bdm_studies.R  --  later simulation studies
# the rules were written down before the first run: rules/Rules of the later studies.md
#
#   many      number of predictors: p = 5, 12, 25, 50, 100, XGBoost files, n = 1500
#   libs      bootstrap correction on files of XGBoost, LightGBM, scikit-learn, ranger
#             (the 100 Study 7 cohorts of each outcome)
#   rivals    three more rivals on the Study 1 cohorts: leaf-box mixture, "Table 1"
#             design, recursion partial dependence
#   margboot  product of the rebuilt marginals with its own bootstrap (Study 1, rho = 0.7)
#   hard      bootstrap correction in harder settings: rare outcome, rho = 0.9
#   missing   XGBoost files trained with 20% missing predictor values
#
# usage:  Rscript 23_bdm_studies.R <study[,study]> [workers] [first rep] [last rep] [settings]
# every replicate goes to results/reps/bdm_<study>/ and is skipped on a rerun
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
Sys.setenv(TREEIPF_ROOT = root_dir)
sim_file <- file.path(root_dir, "code", "01_run_simulations.R")
lib_two  <- file.path(root_dir, "code", "21_bdm_lib.R")
me_file  <- file.path(root_dir, "code", "23_bdm_studies.R")
source(sim_file); source(lib_two)
suppressPackageStartupMessages(library(xgboost))

B_BOOT <- 30L

# ------------------------------------------------------------------------------
# many predictors
# ------------------------------------------------------------------------------

# X1-X12 as in Study 5 (p = 12); further predictors have no effect and come in blocks of
# four with correlation 0.5 inside a block
draw_many <- function(n, rho, p) {
  X <- draw_x(n, rho, if (p > 5) 7L else 0L)
  while (ncol(X) < p) {
    f <- rnorm(n); k <- min(4L, p - ncol(X))
    X <- cbind(X, vapply(seq_len(k), function(i) sqrt(0.5) * f + sqrt(0.5) * rnorm(n), numeric(n)))
  }
  colnames(X) <- paste0("X", seq_len(ncol(X))); X
}
beta_many <- function(fam, p) {
  extra <- if (fam == "gaussian") c(0.3, -0.3, 0.4, 0, 0, 0, 0) else c(0.25, -0.25, 0.4, 0, 0, 0, 0)
  b <- c(BETA[[fam]], if (p > 5) extra); setNames(c(b, rep(0, p + 1L - length(b))), c("(Intercept)", paste0("X", seq_len(p))))
}

xgb_par <- function(fam) list(objective = if (fam == "gaussian") "reg:squarederror" else "binary:logistic", eta = 0.1,
  max_depth = 3, subsample = 0.8, lambda = 1, min_child_weight = if (fam == "gaussian") 10 else 2, nthread = 1)

# settings of Study 7: rounds by five-fold cross-validation, early stopping after 20 rounds
xgb_cv_fit <- function(X, y, fam) {
  par <- xgb_par(fam); dm <- xgb.DMatrix(X, label = y)
  cv <- xgb.cv(par, dm, nrounds = 400, nfold = 5, early_stopping_rounds = 20, verbose = 0)
  best <- cv$early_stop$best_iteration; if (is.null(best)) best <- cv$best_iteration
  s2 <- if (fam == "gaussian") as.data.frame(cv$evaluation_log)$test_rmse_mean[best]^2 else NA_real_
  list(forest = xgb_to_forest(xgb.train(par, dm, nrounds = best, verbose = 0), 0.8, s2), rounds = best, sigma2 = s2)
}
xgb_refit <- function(fam, rounds, sigma2) function(X, y)
  xgb_to_forest(xgb.train(xgb_par(fam), xgb.DMatrix(X, label = y), nrounds = rounds, verbose = 0), 0.8, sigma2)

rows_of <- function(task, method, est, se, target, extra = list()) {
  d <- data.table(study = task$study, family = task$family, p = task$p, n = task$n, rho = task$rho, setting = task$setting,
                  rep = task$rep, method = method, term = names(est), est = as.numeric(est), se = as.numeric(se),
                  target = as.numeric(target[names(est)]))
  for (k in names(extra)) d[[k]] <- extra[[k]]
  d
}
corrected <- function(fit, bt) list(est = fit$est - bt$bias, se = pmax(bt$se, fit$se, na.rm = FALSE))

one_many <- function(task) {
  set.seed(task$seed)
  X <- draw_many(task$n, task$rho, task$p); b <- beta_many(task$family, task$p)
  eta <- as.vector(cbind(1, X) %*% b)
  y <- if (task$family == "binomial") rbinom(task$n, 1, sig(eta)) else eta + rnorm(task$n, 0, 1.5)
  g <- xgb_cv_fit(X, y, task$family); fo <- g$forest
  o <- ipd_glm(X, y, task$family); out <- list(rows_of(task, "Oracle", o$est, o$se, b))
  add <- function(m, e, s, x = list()) out[[length(out) + 1L]] <<- rows_of(task, m, e, s, b, x)
  up <- upper.tri(diag(task$p)); ec <- cor(X)
  info <- function(r) list(w = r$w_alpha, w_strict = r$w_strict, w_true = mean(in_box(X, r$cuts)), ess = r$ess, ess_in = r$ess_inside,
    fallback = r$fallback, n_dropped = sum(r$cuts$dropped), rho12 = r$moments$cor[1, 2], cor_all = cor(r$moments$cor[up], ec[up]),
    mean_err = mean(abs(r$moments$mean - colMeans(X)) / apply(X, 2, sd)), n_hat = fo$n_hat, rounds = g$rounds, kl = r$kl, miss = r$miss_mass)
  set.seed(task$seed + 77L); old <- tree_ipf2(fo, M = 5000L)
  add("TreeIPF, plain grid, strict region", old$est, old$se, info(old))
  set.seed(task$seed + 78L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
  add("TreeIPF", r$est, r$se, c(info(r), list(routed = c(NA, r$routed_mass), n_splits = c(NA, r$n_splits))))
  add("Ensemble on true X", fhat_on_true_x(fo, X, r$cuts), rep(NA_real_, task$p + 1L))
  for (dt in c("marginal", "uniform")) {
    d <- design_variant(fo, r, dt)
    cu <- if (dt == "marginal") r$cuts else relax_cuts(interior_cuts(d$Z, d$q, r$grid$sets, r$grid$var_type, 0.05), d$Z, d$q, r$routed_mass)
    e <- project_box(fo, d$Z, d$q, d$mu, r$grid, cu)
    add(if (dt == "marginal") "Marg-IPF" else "Unif-rootn", e$est, e$se)
  }
  if (task$rep <= 100L) {
    set.seed(task$seed + 5000000L)
    bt <- boot_any(fo, r, xgb_refit(task$family, g$rounds, g$sigma2), function(f) tree_ipf2(f, M = 2500L, region = "relax", refine = N_REFINE)$est, B_BOOT)
    cc <- corrected(r, bt); add("TreeIPF + bootstrap", cc$est, cc$se, list(se_boot = bt$se, bias_boot = bt$bias, bias0 = bt$bias0, n_ok = bt$n_ok))
  }
  rbindlist(out, fill = TRUE)
}

# ------------------------------------------------------------------------------
# library files with bootstrap
# ------------------------------------------------------------------------------

lgb_par <- function(fam) list(objective = if (fam == "gaussian") "regression" else "binary", learning_rate = 0.1, max_depth = 3L, num_leaves = 8L,
  bagging_fraction = 0.8, bagging_freq = 1L, lambda_l2 = 1, min_data_in_leaf = 10L, num_threads = 1L, verbosity = -1L)
lgb_file_fit <- function(X, y, fam, rounds, path, seed = 1L) {
  m <- lightgbm::lgb.train(c(lgb_par(fam), seed = seed), lightgbm::lgb.Dataset(X, label = y), nrounds = rounds)
  lightgbm::lgb.save(m, path); invisible(path)
}
lgb_cv_fit <- function(X, y, fam, path, seed = 1L) {
  cv <- lightgbm::lgb.cv(c(lgb_par(fam), seed = 1L, metric = if (fam == "gaussian") "l2" else "binary_logloss"),
                         lightgbm::lgb.Dataset(X, label = y), nrounds = 400L, nfold = 5L, early_stopping_rounds = 20L)
  best <- max(cv$best_iter, 15L)
  lgb_file_fit(X, y, fam, best, path, seed = seed)
  list(rounds = best, sigma2 = if (fam == "gaussian") cv$best_score else NA_real_)
}

one_lib <- function(task) {
  fam <- task$family; tag <- sprintf("%s_%03d", fam, task$rep); lm <- file.path(root_dir, "results", "libmodels")
  set.seed(task$seed); X <- draw_x(1500L, 0.4, 0L); y <- draw_y(X, fam, "linear", 0)
  target <- setNames(c(BETA[[fam]][1:5], 0), c("(Intercept)", colnames(X)))
  out <- list(); add <- function(m, e, s, x = list()) out[[length(out) + 1L]] <<- rows_of(task, m, e, s, target, x)
  lib <- task$setting
  if (lib == "XGBoost") {
    fo <- read_xgb_json(file.path(lm, "xgboost", paste0(tag, ".json")), subsample = 0.8)
    refit <- xgb_refit(fam, length(fo$trees), fo$sigma2)
  } else if (lib == "LightGBM") {
    dir.create(file.path(lm, "lightgbm"), showWarnings = FALSE)
    pth <- file.path(lm, "lightgbm", paste0(tag, ".txt")); set.seed(task$seed + 55L)
    inf <- lgb_cv_fit(X, y, fam, pth, seed = task$seed)
    fo <- read_lightgbm(pth, sigma2 = inf$sigma2)
    k <- 0L
    refit <- function(X, y) { k <<- k + 1L; f <- tempfile(fileext = ".txt"); on.exit(unlink(f))
      lgb_file_fit(X, y, fam, inf$rounds, f, seed = 100L + k); read_lightgbm(f, sigma2 = inf$sigma2) }
  } else if (lib == "ranger") {
    rf <- readRDS(file.path(lm, "ranger", paste0(tag, ".rds"))); fo <- read_ranger(rf, colnames(X))
    if (fam == "gaussian") fo$sigma2 <- rf$prediction.error
    refit <- function(X, y) {
      d <- data.frame(y = if (fam == "binomial") factor(y, levels = 0:1) else y, X)
      r2 <- ranger::ranger(y ~ ., d, num.trees = 200, mtry = 2, min.node.size = 10, probability = fam == "binomial", node.stats = TRUE, num.threads = 1)
      f2 <- read_ranger(r2, colnames(X)); f2$sigma2 <- fo$sigma2; f2
    }
  } else fo <- read_sklearn_json(file.path(lm, "sklearn", paste0(tag, ".json")))

  # the archived tree_ipf() does not know that a LightGBM file has its starting value inside the first tree
  # (only the intercept differs)
  one_fit <- if (lib == "LightGBM") tree_ipf2 else tree_ipf
  Mg <- if (fo$mode == "bagged") 5000L else 2200L; Mb <- if (fo$mode == "bagged") 3000L else 1500L
  set.seed(task$seed + 77L); r <- one_fit(fo, M = Mg)                        # same call as in 08_real_libraries.R
  add("TreeIPF", r$est, r$se, list(n_hat = fo$n_hat, sigma2 = r$sigma2, rho12 = r$moments$cor[1, 2], B = length(fo$trees), w = r$w_alpha))
  an <- function(f) one_fit(f, M = Mb)$est
  set.seed(task$seed + 5000000L)
  if (lib != "sklearn") bt <- boot_any(fo, r, refit, an, B_BOOT) else {
    # draw all bootstrap cohorts, train them in one python call, read the files back
    td <- file.path(tempdir(), tag); dir.create(td, showWarnings = FALSE); on.exit(unlink(td, recursive = TRUE), add = TRUE)
    s2 <- r$sigma2
    for (k in seq_len(B_BOOT)) {
      idx <- sample.int(nrow(r$Z), fo$n_hat, TRUE, prob = r$q)
      ys <- if (fam == "gaussian") r$mu[idx] + rnorm(length(idx), 0, sqrt(s2)) else rbinom(length(idx), 1, r$mu[idx])
      fwrite(data.table(r$Z[idx, ], y = ys), file.path(td, sprintf("b_%03d.csv", k)))
    }
    system2("python", c(shQuote(file.path(root_dir, "code", "sklearn_boot.py")), shQuote(td), if (fam == "gaussian") "regression" else "classification", task$rep * 100L))
    dr <- t(vapply(seq_len(B_BOOT), function(k) {
      e <- tryCatch(an(read_sklearn_json(file.path(td, sprintf("b_%03d.json", k)))), error = function(e) rep(NA_real_, 6)); as.numeric(e) }, numeric(6)))
    colnames(dr) <- names(r$est)
    bt <- list(se = apply(dr, 2, sd, na.rm = TRUE), bias = colMeans(dr, na.rm = TRUE) - r$est, n_ok = sum(!is.na(dr[, 2])))
  }
  cc <- corrected(r, bt); add("TreeIPF + bootstrap", cc$est, cc$se, list(se_boot = bt$se, bias_boot = bt$bias, n_ok = bt$n_ok))
  rbindlist(out, fill = TRUE)
}

# ------------------------------------------------------------------------------
# rivals on the Study 1 cohorts; bootstrap for Marg-IPF; harder settings
# ------------------------------------------------------------------------------

# rebuild the cohort, the ensemble and the TreeIPF fit of a stored replicate (same random numbers)
replay <- function(task, effects = FALSE) {
  set.seed(task$seed)
  X <- draw_x(task$n, task$rho, 0L); y <- draw_y(X, task$family, task$scenario, task$b5)
  minb <- if (task$study == "S1") max(8L, round(task$n / 60)) else 10L
  g <- gbt_for(task, X, y, minb)
  list(X = X, y = y, forest = g, fit = tree_ipf(g, M = 2200L, alpha = 0.05, effects = effects))
}
stored <- function(task) { r <- readRDS(rep_file(task))$est; r }
same_fit <- function(fit, st) { a <- st[method == "TreeIPF"]; max(abs(fit$est[a$term] - a$est), na.rm = TRUE) < 1e-6 }

one_rivals <- function(task) {
  st <- stored(task); w <- replay(task); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  target <- setNames(c(BETA[[task$family]][1:5], 0), names(r$est))
  task$p <- 5L; task$setting <- "linear"; out <- list()
  add <- function(m, e, s) out[[length(out) + 1L]] <<- rows_of(task, m, e, s, target)
  add("TreeIPF", r$est, r$se)
  set.seed(task$seed + 11L)
  d <- leaf_box_design(fo, r$grid, 2200L)
  e <- project_design(fo, d$Z, d$q, d$mu, r$grid, 0.05); add("Leaf-box mixture", e$est, e$se)
  mm <- weighted_moments(d$Z, d$q)
  d <- table1_design(fo, r$grid, colMeans(w$X), apply(w$X, 2, sd), 2200L)
  e <- project_design(fo, d$Z, d$q, d$mu, r$grid, 0.05); add("Table 1 design", e$est, e$se)
  add("Recursion PD", recursion_pd_slopes(fo, r$grid$sets, r$grid$var_type), rep(NA_real_, 6))
  res <- rbindlist(out, fill = TRUE); res[, `:=`(rho12_box = mm$cor[1, 2], rho12 = r$moments$cor[1, 2])]; res
}

one_margboot <- function(task) {
  st <- stored(task); w <- replay(task, effects = TRUE); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  e <- ablation_grid(fo, r, 0.05)[["marginal|trim|rootn"]]
  s0 <- st[method == "A:marginal|trim|rootn"]
  if (max(abs(e$est[s0$term] - s0$est), na.rm = TRUE) > 1e-6) stop("Marg-IPF replay differs")
  target <- setNames(c(BETA[[task$family]][1:5], 0), names(r$est)); task$p <- 5L; task$setting <- "linear"
  # the bootstrap cohorts come from one product design; the bias is measured against the
  # Marg-IPF estimate on that same design, so no design noise enters the correction
  set.seed(task$seed + 5000000L); M <- nrow(r$Z); Z <- r$Z
  for (j in seq_len(ncol(Z))) Z[, j] <- sample(r$Z[, j], M, TRUE, prob = r$q)
  q <- rep(1 / M, M); mu <- forest_mean(fo, Z); e0 <- project_design(fo, Z, q, mu, r$grid, 0.05)
  fit <- list(Z = Z, q = q, mu = mu, est = e0$est, sigma2 = e$sigma2)
  an <- function(f) { a <- tree_ipf(f, M = 1500L); d <- design_variant(f, a, "marginal"); project_design(f, d$Z, d$q, d$mu, a$grid, 0.05)$est }
  bt <- boot_any(fo, fit, function(X, y) refit_like(fo, X, y), an, B_BOOT, law = "joint")
  cc <- corrected(e, bt)
  rbind(rows_of(task, "Marg-IPF", e$est, e$se, target), rows_of(task, "Marg-IPF + bootstrap", cc$est, cc$se, target, list(se_boot = bt$se, bias_boot = bt$bias)), fill = TRUE)
}

# the design made from the published means and SDs, with its own bootstrap (added after the review of 23 December)
one_tableboot <- function(task) {
  st <- stored(task); w <- replay(task, effects = TRUE); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  target <- setNames(c(BETA[[task$family]][1:5], 0), names(r$est)); task$p <- 5L; task$setting <- "linear"
  set.seed(task$seed + 6000000L); d <- table1_design(fo, r$grid, colMeans(w$X), apply(w$X, 2, sd), nrow(r$Z))
  e <- project_design(fo, d$Z, d$q, d$mu, r$grid, 0.05)
  # cohorts are drawn from the design; every refit is read at the same design points
  fit <- list(Z = d$Z, q = d$q, mu = d$mu, est = e$est, sigma2 = e$sigma2)
  an <- function(f) { ss <- split_sets(f); project_design(f, d$Z, d$q, forest_mean(f, d$Z), list(sets = ss$sets, var_type = var_types(ss$sets, at_values(f))), 0.05)$est }
  bt <- boot_any(fo, fit, function(X, y) refit_like(fo, X, y), an, B_BOOT, law = "joint"); cc <- corrected(e, bt)
  rbind(rows_of(task, "Table 1 design", e$est, e$se, target), rows_of(task, "Table 1 design + bootstrap", cc$est, cc$se, target, list(se_boot = bt$se, bias_boot = bt$bias)), fill = TRUE)
}

one_hard <- function(task) {
  st <- stored(task); w <- replay(task, effects = task$study %in% c("S1", "S5")); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  b <- if (task$scenario == "rare") c(-2.9, BETA[[task$family]][2:6]) else c(BETA[[task$family]][1:5], 0)
  target <- setNames(b, names(r$est)); task$p <- 5L; task$setting <- if (task$scenario == "rare") "rare" else "rho09"
  set.seed(task$seed + 5000000L)
  bt <- tree_ipf_boot(fo, r, B_boot = B_BOOT, M = 1500L, alpha = 0.05)      # same call as in Study 6
  cc <- corrected(r, bt)
  rbind(rows_of(task, "TreeIPF", r$est, r$se, target), rows_of(task, "TreeIPF + bootstrap", cc$est, cc$se, target, list(se_boot = bt$se, bias_boot = bt$bias)), fill = TRUE)
}

# ------------------------------------------------------------------------------
# missing predictor values in the training data (XGBoost sends them down a learned side)
# ------------------------------------------------------------------------------

one_missing <- function(task) {
  fam <- task$family; set.seed(task$seed)
  X <- draw_x(1500L, 0.4, 0L); y <- draw_y(X, fam, "linear", 0)
  target <- setNames(c(BETA[[fam]][1:5], 0), c("(Intercept)", colnames(X)))
  Xm <- X; set.seed(task$seed + 33L)
  for (j in c(1, 2, 3, 5)) Xm[sample.int(1500L, 300L), j] <- NA
  out <- list(); add <- function(m, e, s, x = list()) out[[length(out) + 1L]] <<- rows_of(task, m, e, s, target, x)
  for (k in 1:2) {
    set.seed(task$seed + 44L); g <- xgb_cv_fit(if (k == 1) X else Xm, y, fam)
    set.seed(task$seed + 77L); r <- tree_ipf2(g$forest, M = 5000L)
    add(c("complete", "20% missing")[k], r$est, r$se, list(n_hat = g$forest$n_hat, rho12 = r$moments$cor[1, 2], rounds = g$rounds,
        mean_err = mean(abs(r$moments$mean - colMeans(X)) / apply(X, 2, sd)), sigma2 = r$sigma2))
  }
  rbindlist(out, fill = TRUE)
}

# ------------------------------------------------------------------------------
# tasks
# ------------------------------------------------------------------------------

fams <- c("gaussian", "binomial")
tasks_bdm <- function(s) {
  if (s == "many") {
    g <- CJ(family = fams, p = c(5L, 12L, 25L, 50L, 100L), rep = 1:200); g[, `:=`(n = 1500L, rho = 0.4, setting = "sparse")]
    g[, seed := 3000000L + .I]
  } else if (s == "libs") {
    t1 <- tasks_for(1)[n == 1500L & rho == 0.4 & rep <= 100L, .(family, rep, seed, n, rho)]
    g <- t1[CJ(family = fams, rep = 1:100, setting = c("XGBoost", "LightGBM", "ranger", "sklearn")), on = c("family", "rep")]; g[, p := 5L]
  } else if (s == "rivals") g <- tasks_for(1)
  else if (s %in% c("margboot", "tableboot")) g <- tasks_for(1)[n %in% c(600L, 1500L) & rho == 0.7 & rep <= 100L]
  else if (s == "hard") { g <- rbind(tasks_for(5)[scenario == "rare" & rep <= 100L], tasks_for(9)[rep <= 100L], fill = TRUE); g[is.na(dir), dir := study] }
  else if (s == "missing") { g <- tasks_for(1)[n == 1500L & rho == 0.4 & rep <= 100L, .(family, rep, seed, n, rho)]; g[, `:=`(p = 5L, setting = "mcar20")] }
  else stop("unknown study ", s)
  if (is.null(g$study)) g[, study := s]
  g[, job := s]; g
}
bdm_file <- function(t) {
  tag <- if (t$job == "many") sprintf("%s_p%03d_%03d", t$family, t$p, t$rep) else if (t$job == "libs") sprintf("%s_%s_%03d", t$setting, t$family, t$rep) else
    if (t$job == "missing") sprintf("%s_%03d", t$family, t$rep) else sprintf("%s_%s_n%d_r%.1f_%03d", t$family, t$scenario, t$n, t$rho, t$rep)
  file.path(root_dir, "results", "reps", paste0("bdm_", t$job), paste0(tag, ".rds"))
}
RUN <- list(many = one_many, libs = one_lib, rivals = one_rivals, margboot = one_margboot, tableboot = one_tableboot, hard = one_hard, missing = one_missing)
N_REFINE <- 3L          # number of grid refinements (chosen in the exploration, see the rules file)

run_bdm <- function(i, tasks) {
  t <- as.list(tasks[i]); f <- bdm_file(t); if (file.exists(f)) return(f)
  t0 <- proc.time()[3]
  res <- tryCatch(RUN[[t$job]](t), error = function(e) list(error = conditionMessage(e), task = t))
  if (is.data.table(res)) res[, sec := proc.time()[3] - t0]
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(f, ".part"); saveRDS(res, tmp); file.rename(tmp, f); f
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  studies <- strsplit(a[1], ",")[[1]]; workers <- if (length(a) > 1) as.integer(a[2]) else 8L
  r1 <- if (length(a) > 2) as.integer(a[3]) else 1L; r2 <- if (length(a) > 3) as.integer(a[4]) else 10000L
  for (s in studies) {
    tasks <- tasks_bdm(s)[rep >= r1 & rep <= r2]
    if (length(a) > 4) tasks <- tasks[setting %in% strsplit(a[5], ",")[[1]]]      # only these settings (libs)
    todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(i) bdm_file(as.list(tasks[i])), "")))
    # long tasks first, so that the last minutes are not spent on one worker
    if (s == "many") todo <- todo[order(-tasks$p[todo], tasks$rep[todo] > 100)]
    cat(sprintf("[%s] %s: %d tasks, %d to run, %d workers\n", format(Sys.time(), "%H:%M"), s, nrow(tasks), length(todo), workers))
    if (!length(todo)) next
    cl <- makeCluster(workers); clusterExport(cl, "me_file")
    clusterEvalQ(cl, { source(me_file); NULL }); clusterExport(cl, "tasks")
    invisible(parLapplyLB(cl, todo, run_bdm, tasks = tasks, chunk.size = 1)); stopCluster(cl)
    bad <- vapply(seq_len(nrow(tasks)), function(i) { f <- bdm_file(as.list(tasks[i])); !file.exists(f) || !is.data.table(readRDS(f)) }, TRUE)
    cat(sprintf("[%s] %s done, %d failed\n", format(Sys.time(), "%H:%M"), s, sum(bad)))
  }
}
