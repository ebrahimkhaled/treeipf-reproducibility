# ==============================================================================
# 44_rev_studies.R  --  runs added on 25 December 2026
# rules: rules/Rules of the bootstrap with two rounds.md (written before the main runs)
#
#   round2    second round of the bootstrap correction for the stored cohorts of Study 6
#             (ten settings), the rare outcome and rho = 0.9; cohorts and first fits are
#             rebuilt from their seeds and checked against the stored ones
#   libs2     the same for the library files of Study 7
#   many2     the same for Study 9 (first 100 cohorts of every setting)
#   marg2     the same for the product of the marginals and the baseline-table design
#   weights   files trained with class weights (LightGBM, XGBoost, scikit-learn), rare outcome,
#             read as they are and with the weight undone
#   leak      a predictor without effect that is correlated (0.7) with X1
#   default   library files with the default training settings, both rounds
#   markov    depth-two files in which X2 and X3 never share a path, and a control
#   wrong2    Study 8: bootstrap with wrong training settings, both rounds (the first version had one round of 20 refits)
#
# usage: Rscript 44_rev_studies.R <study[,study]> [workers] [minutes] [first rep] [last rep] [reverse]
# every replicate goes to results/reps/rev_<study>/ and is skipped on a rerun
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "1")
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
Sys.setenv(TREEIPF_ROOT = root_dir)
source(file.path(root_dir, "code", "23_bdm_studies.R"))
source(file.path(root_dir, "code", "40_rev_boot_lib.R")); source(file.path(root_dir, "code", "42_rev_lib.R"))
me44 <- file.path(root_dir, "code", "44_rev_studies.R"); setDTthreads(1)
B_BOOT <- 30L

# both rounds; `first` holds bias and SE of a stored first round
two_rounds <- function(fo, fit, refit, an, seed, first = NULL, B = B_BOOT) {
  if (is.null(first)) {
    set.seed(seed)
    w1 <- list(mu = fit$mu, sigma2 = if (!is.na(fit$sigma2)) fit$sigma2 else fo$sigma2)
    a <- draw_means(world_draws(fo, fit, w1, refit, an, B)); first <- list(bias = a$m - fit$est, se = a$s, k = a$k)
  }
  bias <- first$bias; bias[is.na(bias) | (!is.null(first$k) & first$k < B / 3)] <- 0     # split in fewer than a third of the refits: no correction
  th1 <- fit$est - bias
  set.seed(seed + 500000L)
  b <- draw_means(world_draws(fo, fit, tilt_world(fo, fit, th1), refit, an, B))
  data.table(term = names(fit$est), est = as.numeric(fit$est), se = as.numeric(fit$se), bias1 = as.numeric(first$bias), s1 = as.numeric(first$se),
             theta1 = as.numeric(th1), m2 = as.numeric(b$m), s2 = as.numeric(b$s), k2 = as.numeric(b$k))
}
lab <- function(t, d, ...) { x <- c(list(...), t[c("family", "setting", "n", "rho", "p", "rep")]); d <- copy(d); for (k in names(x)) set(d, j = k, value = x[[k]]); d[] }

# ---- second round for stored cohorts --------------------------------------------------------
one_round2 <- function(t) {
  st <- stored(t); w <- replay(t, effects = t$study %in% c("S1", "S5")); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  if (t$src == "S6") {
    f <- readRDS(file.path(root_dir, "results", "reps", "S6", sprintf("%s_%s_n%d_r%.1f_%03d.rds", t$family, t$scenario, t$n, t$rho, t$rep)))
    first <- list(bias = setNames(f$bias_boot, f$term), se = setNames(f$se_boot, f$term)); target <- setNames(f$target, f$term)
  } else {
    f <- readRDS(file.path(root_dir, "results", "reps", "bdm_hard", sprintf("%s_%s_n%d_r%.1f_%03d.rds", t$family, t$scenario, t$n, t$rho, t$rep)))[method == "TreeIPF + bootstrap"]
    first <- list(bias = setNames(f$bias_boot, f$term), se = setNames(f$se_boot, f$term)); target <- setNames(f$target, f$term)
  }
  o <- two_rounds(fo, r, function(X, y) refit_like(fo, X, y), function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est, t$seed + 5000000L, first)
  t$setting <- t$scenario; t$p <- 5L; full <- ipd_glm(w$X, w$y, t$family, in_box(w$X, r$cuts))
  lab(t, o, target = as.numeric(target[o$term]), full = as.numeric(full$est[o$term]), full_se = as.numeric(full$se[o$term]))
}

one_libs2 <- function(t) {
  f1 <- readRDS(bdm_file(c(t[setdiff(names(t), "job")], job = "libs"))); a <- f1[method == "TreeIPF"]; b <- f1[method == "TreeIPF + bootstrap"]
  fam <- t$family; tag <- sprintf("%s_%03d", fam, t$rep); lm <- file.path(root_dir, "results", "libmodels"); lib <- t$setting
  if (lib == "XGBoost") { fo <- read_xgb_json(file.path(lm, "xgboost", paste0(tag, ".json")), subsample = 0.8); refit <- xgb_refit(fam, length(fo$trees), fo$sigma2) }
  if (lib == "LightGBM") {
    fo <- read_lightgbm(file.path(lm, "lightgbm", paste0(tag, ".txt")), sigma2 = a$sigma2[1]); s2 <- fo$sigma2; k <- 100L
    rounds <- length(fo$trees)
    refit <- function(X, y) { k <<- k + 1L; f <- tempfile(fileext = ".txt"); on.exit(unlink(f)); lgb_file_fit(X, y, fam, rounds, f, seed = 100L + k); read_lightgbm(f, sigma2 = s2) }
  }
  if (lib == "ranger") {
    set.seed(t$seed); X <- draw_x(1500L, 0.4, 0L)
    rf <- readRDS(file.path(lm, "ranger", paste0(tag, ".rds"))); fo <- read_ranger(rf, colnames(X)); if (fam == "gaussian") fo$sigma2 <- rf$prediction.error
    refit <- function(X, y) { d <- data.frame(y = if (fam == "binomial") factor(y, levels = 0:1) else y, X)
      r2 <- ranger::ranger(y ~ ., d, num.trees = 200, mtry = 2, min.node.size = 10, probability = fam == "binomial", node.stats = TRUE, num.threads = 1); f2 <- read_ranger(r2, colnames(X)); f2$sigma2 <- fo$sigma2; f2 }
  }
  if (lib == "sklearn") { fo <- read_sklearn_json(file.path(lm, "sklearn", paste0(tag, ".json"))); refit <- skl_refit(fam, t$rep * 100L + 50L) }
  one_fit <- if (lib == "LightGBM") tree_ipf2 else tree_ipf; bag <- fo$mode == "bagged"
  set.seed(t$seed + 77L); r <- one_fit(fo, M = if (bag) 5000L else 2200L)
  dif <- max(abs(r$est[a$term] - a$est), na.rm = TRUE)
  first <- if (dif < 1e-5) list(bias = setNames(b$bias_boot, b$term), se = setNames(b$se_boot, b$term)) else NULL       # another forest than the stored one: both rounds are run
  o <- two_rounds(fo, r, refit, function(f) one_fit(f, M = if (bag) 3000L else 1500L)$est, t$seed + 5000000L, first)
  lab(t, o, target = a$target[match(o$term, a$term)], replay_diff = dif, n_hat = fo$n_hat)
}
# one scikit-learn forest per call. A small python process waits for requests in its own folder; if
# no answer comes within three minutes (the process has died) a new one takes over
SKL <- new.env()
skl_start <- function() {
  if (!is.null(SKL$box)) file.create(file.path(SKL$box, "stop"))
  SKL$i <- if (is.null(SKL$i)) 1L else SKL$i + 1L
  SKL$box <- file.path(tempdir(), sprintf("skl_%d_%d", Sys.getpid(), SKL$i)); dir.create(SKL$box, showWarnings = FALSE)
  system2("python", c("-u", shQuote(file.path(root_dir, "code", "45_rev_sklearn_worker.py")), shQuote(SKL$box)), wait = FALSE, stdout = FALSE, stderr = FALSE)
}
skl_refit <- function(fam, seed, settings = "study7", weight = "none") {
  k <- 0L
  function(X, y) {
    k <<- k + 1L
    for (try in 1:4) {
      if (is.null(SKL$box)) skl_start()
      f <- file.path(SKL$box, c("one.csv", "one.json", "one.json.ok", "request.part", "request.txt")); unlink(f); fwrite(data.table(X, y = y), f[1])
      writeLines(sprintf("%s\t%s\t%s\t%d\t%s\t%s", f[1], f[2], if (fam == "gaussian") "regression" else "classification", seed + k, settings, weight), f[4]); file.rename(f[4], f[5])
      t0 <- Sys.time(); while (!file.exists(f[3]) && difftime(Sys.time(), t0, units = "secs") < 180) Sys.sleep(0.01)
      if (file.exists(f[3])) return(read_sklearn_json(f[2]))
      skl_start()
    }
    stop("no answer from scikit-learn")
  }
}

one_many2 <- function(t) {
  f1 <- readRDS(bdm_file(c(t[setdiff(names(t), "job")], job = "many"))); a <- f1[method == "TreeIPF"]; b <- f1[method == "TreeIPF + bootstrap"]
  set.seed(t$seed); X <- draw_many(t$n, t$rho, t$p); bt <- beta_many(t$family, t$p); eta <- as.vector(cbind(1, X) %*% bt)
  y <- if (t$family == "binomial") rbinom(t$n, 1, sig(eta)) else eta + rnorm(t$n, 0, 1.5)
  g <- xgb_cv_fit(X, y, t$family); fo <- g$forest
  set.seed(t$seed + 78L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); dif <- max(abs(r$est[a$term] - a$est), na.rm = TRUE)
  first <- if (dif < 1e-5) list(bias = setNames(b$bias_boot, b$term), se = setNames(b$se_boot, b$term)) else NULL
  o <- two_rounds(fo, r, xgb_refit(t$family, g$rounds, g$sigma2), function(f) tree_ipf2(f, M = 2500L, region = "relax", refine = N_REFINE)$est, t$seed + 5000000L, first)
  lab(t, o, target = as.numeric(bt[o$term]), replay_diff = dif)
}

one_marg2 <- function(t) {
  st <- stored(t); w <- replay(t, effects = TRUE); fo <- w$forest; r <- w$fit
  if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  target <- setNames(c(BETA[[t$family]][1:5], 0), names(r$est)); t$p <- 5L; t$setting <- t$method; M <- nrow(r$Z)
  tag <- sprintf("%s_%s_n%d_r%.1f_%03d.rds", t$family, t$scenario, t$n, t$rho, t$rep)
  if (t$method == "marginal") {
    e <- ablation_grid(fo, r, 0.05)[["marginal|trim|rootn"]]
    set.seed(t$seed + 5000000L); Z <- r$Z; for (j in seq_len(ncol(Z))) Z[, j] <- sample(r$Z[, j], M, TRUE, prob = r$q)
    q <- rep(1 / M, M); mu <- forest_mean(fo, Z); e0 <- project_design(fo, Z, q, mu, r$grid, 0.05)
    fit <- list(Z = Z, q = q, mu = mu, est = e0$est, se = e$se, sigma2 = e$sigma2)
    an <- function(f) { a <- tree_ipf(f, M = 1500L); d <- design_variant(f, a, "marginal"); project_design(f, d$Z, d$q, d$mu, a$grid, 0.05)$est }
    f1 <- readRDS(file.path(root_dir, "results", "reps", "bdm_margboot", tag))[method == "Marg-IPF + bootstrap"]
  } else {
    set.seed(t$seed + 6000000L); d <- table1_design(fo, r$grid, colMeans(w$X), apply(w$X, 2, sd), M); e <- project_design(fo, d$Z, d$q, d$mu, r$grid, 0.05)
    fit <- list(Z = d$Z, q = d$q, mu = d$mu, est = e$est, se = e$se, sigma2 = e$sigma2)
    an <- function(f) { ss <- split_sets(f); project_design(f, d$Z, d$q, forest_mean(f, d$Z), list(sets = ss$sets, var_type = var_types(ss$sets, at_values(f))), 0.05)$est }
    f1 <- readRDS(file.path(root_dir, "results", "reps", "bdm_tableboot", tag))[method == "Table 1 design + bootstrap"]
  }
  first <- list(bias = setNames(f1$bias_boot, f1$term), se = setNames(f1$se_boot, f1$term))
  o <- two_rounds(fo, fit, function(X, y) refit_like(fo, X, y), an, t$seed + 5000000L, first)
  if (t$method == "marginal") { o[, shift := as.numeric(e$est[term]) - est]; o[, `:=`(est = est + shift, theta1 = theta1 + shift, m2 = m2 + shift)][, shift := NULL] }      # corrections are applied to the reported Marg-IPF estimate
  lab(t, o, target = as.numeric(target[o$term]))
}

# ---- class weights --------------------------------------------------------------------------
wt_fit <- function(lib, X, y, w, rounds, seed) {
  if (lib == "LightGBM") {
    f <- tempfile(fileext = ".txt"); on.exit(unlink(f))
    m <- lightgbm::lgb.train(c(lgb_par("binomial"), seed = seed, scale_pos_weight = w), lightgbm::lgb.Dataset(X, label = y), nrounds = rounds); lightgbm::lgb.save(m, f)
    fo <- read_lightgbm(f); fo$file_weight <- as.numeric(lgb_pos_weight(f)); return(fo)
  }
  if (lib == "XGBoost") {
    f <- tempfile(fileext = ".json"); on.exit(unlink(f))
    xgb.save(xgb.train(c(xgb_par("binomial"), scale_pos_weight = w), xgb.DMatrix(X, label = y), nrounds = rounds, verbose = 0), f)
    fo <- read_xgb_json(f, subsample = 0.8); fo$file_weight <- xgb_pos_weight(f); return(fo)
  }
  skl_refit("binomial", seed, "study7", "balanced")(X, y)
}
wt_rounds <- function(lib, X, y, w) {
  if (lib == "LightGBM") return(max(lightgbm::lgb.cv(c(lgb_par("binomial"), seed = 1L, metric = "auc", scale_pos_weight = w), lightgbm::lgb.Dataset(X, label = y), nrounds = 400L, nfold = 5L, early_stopping_rounds = 20L)$best_iter, 15L))
  if (lib == "XGBoost") { cv <- xgb.cv(c(xgb_par("binomial"), scale_pos_weight = w, eval_metric = "auc"), xgb.DMatrix(X, label = y), nrounds = 400, nfold = 5, early_stopping_rounds = 20, maximize = TRUE, verbose = 0)
    b <- cv$early_stop$best_iteration; if (is.null(b)) b <- cv$best_iteration; return(max(b, 15L)) }
  200L
}
one_weights <- function(t) {
  set.seed(t$seed); X <- draw_x(t$n, 0.4, 0L); y <- draw_y(X, "binomial", "rare", 0); ys <- mean(y); w <- (1 - ys) / ys
  target <- setNames(c(-2.9, BETA$binomial[2:6]), c("(Intercept)", colnames(X))); lib <- t$setting
  rounds <- wt_rounds(lib, X, y, w); fo <- wt_fit(lib, X, y, w, rounds, t$seed)
  Mg <- if (lib == "sklearn") 5000L else 2200L; Mb <- if (lib == "sklearn") 3000L else 1500L
  # the weight comes from the file (LightGBM, XGBoost) or from the recipe "balanced"; the share of events is the published one
  wf <- if (lib == "sklearn") w else fo$file_weight
  set.seed(t$seed + 77L); a <- tree_ipf2(fo, M = Mg); set.seed(t$seed + 77L); r <- tree_ipf_cw(fo, wf, ys, M = Mg); full <- ipd_glm(X, y, "binomial")
  k <- 0L
  refit <- function(Z, ys2) { k <<- k + 1L; f <- wt_fit(lib, Z, ys2, w, rounds, 1000L * k + 7L); f$share <- mean(ys2); f$wt <- if (lib == "sklearn") (1 - f$share) / f$share else f$file_weight; f }
  o <- two_rounds(r$forest, r, refit, function(f) tree_ipf_cw(f, f$wt, f$share, M = Mb)$est, t$seed + 5000000L)
  o[, `:=`(est_asis = as.numeric(a$est), se_asis = as.numeric(a$se), full = as.numeric(full$est[term]), full_se = as.numeric(full$se[term]))]
  lab(t, o, target = as.numeric(target[o$term]), n_asis = fo$n_hat, n_hat = r$forest$n_hat, events = ys, risk_asis = sum(a$q * a$mu), risk = sum(r$q * r$mu), shift = if (is.null(r$forest$shift)) NA_real_ else r$forest$shift, rounds = rounds, weight = w)
}

# ---- null predictor correlated with an active one ----------------------------------------------
one_leak <- function(t) {
  set.seed(t$seed); X <- draw_x(t$n, 0.4, 0L); X[, 5] <- 0.7 * X[, 1] + sqrt(1 - 0.49) * X[, 5]; y <- draw_y(X, t$family, "linear", 0)
  target <- setNames(BETA[[t$family]], c("(Intercept)", colnames(X)))
  fo <- gbt_for(list(family = t$family, depth = 3L), X, y, max(8L, round(t$n / 60))); r <- tree_ipf(fo, M = 2200L, alpha = 0.05); full <- ipd_glm(X, y, t$family, in_box(X, r$cuts))
  o <- two_rounds(fo, r, function(Z, ys) refit_like(fo, Z, ys), function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est, t$seed + 5000000L)
  lab(t, o, target = as.numeric(target[o$term]), full = as.numeric(full$est[o$term]), full_se = as.numeric(full$se[o$term]), rho15 = r$moments$cor[1, 5])
}

# ---- default training settings ---------------------------------------------------------------
def_fit <- function(lib, fam, X, y, seed, sigma2 = NA_real_) {
  if (lib == "XGBoost") { fo <- xgb_to_forest(xgb.train(list(objective = if (fam == "gaussian") "reg:squarederror" else "binary:logistic", nthread = 1, seed = seed), xgb.DMatrix(X, label = y), nrounds = 100, verbose = 0), 1, sigma2) }
  if (lib == "LightGBM") { f <- tempfile(fileext = ".txt"); on.exit(unlink(f)); lightgbm::lgb.save(lightgbm::lgb.train(list(objective = if (fam == "gaussian") "regression" else "binary", num_threads = 1L, verbosity = -1L, seed = seed), lightgbm::lgb.Dataset(X, label = y), nrounds = 100L), f); fo <- read_lightgbm(f, sigma2 = sigma2) }
  if (lib == "ranger") { rf <- ranger::ranger(y ~ ., data.frame(y = if (fam == "binomial") factor(y, levels = 0:1) else y, X), probability = fam == "binomial", node.stats = TRUE, num.threads = 1, seed = seed); fo <- read_ranger(rf, colnames(X)); if (fam == "gaussian") fo$sigma2 <- if (is.na(sigma2)) rf$prediction.error else sigma2 }
  if (lib == "sklearn") fo <- skl_refit(fam, seed, "default")(X, y)
  fo
}
def_sigma2 <- function(lib, X, y) {                    # validation error of the default model, five folds
  k <- sample(rep(1:5, length.out = nrow(X))); e <- numeric(nrow(X))
  for (i in 1:5) { f <- def_fit(lib, "gaussian", X[k != i, ], y[k != i], i, 1); e[k == i] <- y[k == i] - forest_mean(f, X[k == i, ]) }
  mean(e^2)
}
one_default <- function(t) {
  fam <- t$family; lib <- t$setting; set.seed(t$seed); X <- draw_x(1500L, 0.4, 0L); y <- draw_y(X, fam, "linear", 0); target <- setNames(BETA[[fam]], c("(Intercept)", colnames(X)))
  s2 <- if (fam == "gaussian" && lib %in% c("XGBoost", "LightGBM")) def_sigma2(lib, X, y) else NA_real_
  fo <- def_fit(lib, fam, X, y, 1L, s2); if (is.na(s2)) s2 <- fo$sigma2
  set.seed(t$seed + 77L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); k <- 0L
  o <- two_rounds(fo, r, function(Z, ys) { k <<- k + 1L; def_fit(lib, fam, Z, ys, 1L + k, s2) }, function(f) tree_ipf2(f, M = 2500L, region = "relax", refine = 1L)$est, t$seed + 5000000L)
  true_x <- fhat_on_true_x(fo, X, r$cuts)
  lab(t, o, target = as.numeric(target[o$term]), n_hat = fo$n_hat, rho12 = r$moments$cor[1, 2], w = r$w_alpha, miss = r$miss_mass, on_true_x = as.numeric(true_x[o$term]), leaves = mean(vapply(fo$trees, function(z) sum(z$feat == 0L), 0)))
}

# ---- which correlations come back --------------------------------------------------------------
mk_tree <- function(X, r, rows, a, b, c) {
  qs <- function(v) as.numeric(quantile(v, runif(1, 0.05, 0.95)))
  t1 <- qs(X[rows, a]); L <- rows[X[rows, a] < t1]; R <- rows[X[rows, a] >= t1]; t2 <- qs(X[L, b]); t3 <- qs(X[R, c])
  lv <- list(L[X[L, b] < t2], L[X[L, b] >= t2], R[X[R, c] < t3], R[X[R, c] >= t3])
  list(feat = c(a, b, c, 0L, 0L, 0L, 0L), thr = c(t1, t2, t3, NA, NA, NA, NA), left = c(2L, 4L, 6L, NA, NA, NA, NA), right = c(3L, 5L, 7L, NA, NA, NA, NA),
       value = c(0, 0, 0, vapply(lv, function(i) mean(r[i]), 0)), size = c(length(rows), length(L), length(R), lengths(lv)), le = FALSE)
}
one_markov <- function(t) {
  n <- 3000L; B <- 200L; set.seed(t$seed); x1 <- rnorm(n); e2 <- rnorm(n); X <- cbind(X1 = x1, X2 = 0.3 * x1 + e2, X3 = 0.3 * x1 + 0.8 * e2 + 0.6 * rnorm(n))
  y <- as.vector(1 + X %*% c(0.5, 1, -0.8)) + rnorm(n); sh <- list(c(1L, 2L, 3L), c(1L, 3L, 2L)); cs <- list(c(2L, 3L, 3L), c(3L, 2L, 2L)); ns <- round(t$share * B)
  shapes <- c(rep(cs, length.out = ns), rep(sh, length.out = B - ns)); shapes <- shapes[sample.int(B)]
  f <- rep(mean(y), n); trees <- vector("list", B)
  for (b in seq_len(B)) { rows <- sample.int(n, 0.8 * n); s <- shapes[[b]]; tr <- mk_tree(X, y - f, rows, s[1], s[2], s[3]); trees[[b]] <- tr; f <- f + 0.1 * tr$value[route_tree(tr, X)] }
  fo <- new_forest(trees, colnames(X), "gaussian", "boosted", mean(y), lr = 0.1, n_hat = n, tss = sum((y - mean(y))^2))
  r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); C <- cosplit_matrix(fo)
  data.table(share = t$share, rep = t$rep, cosplit = C[2, 3], true = cor(X)[2, 3], rebuilt = r$moments$cor[2, 3], true12 = cor(X)[1, 2], rebuilt12 = r$moments$cor[1, 2])
}

# ---- wrong training settings in the bootstrap (Study 8) -------------------------------------------
one_wrong2 <- function(t) {
  set.seed(t$seed); X <- draw_x(1500L, 0.4, 0L); y <- draw_y(X, "binomial", "linear", 0); target <- setNames(BETA$binomial, c("(Intercept)", colnames(X)))
  fo <- fit_cv_gbt(X, y, "binomial", B_max = 110L, lr = 0.07, maxdepth = 3L, minbucket = 25L, subsample = 0.8, lambda = 2, nfolds = 3L)
  if (t$setting == "tau1") { fo$hyper$subsample <- 1; fo$n_hat <- round(fo$trees[[1]]$size[1]) }
  if (t$setting == "lambda0") fo$hyper$lambda <- 0
  if (t$setting == "halfB") fo$hyper$B <- max(5L, round(fo$hyper$B / 2))
  set.seed(t$seed + 7L); r <- tree_ipf(fo, M = 2200L); st <- readRDS(file.path(root_dir, "results", "reps", "S8", sprintf("wrong_binomial_%03d.rds", t$rep)))[arm == t$setting]
  dif <- max(abs(r$est[st$term] - st$est), na.rm = TRUE); if (dif > 1e-6) stop("replay differs by ", signif(dif, 2))
  o <- two_rounds(fo, r, function(Z, ys) refit_like(fo, Z, ys), function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est, t$seed + 5000000L)
  lab(t, o, target = as.numeric(target[o$term]))
}

# ---- tasks ------------------------------------------------------------------------------------
tasks_rev <- function(s) {
  if (s == "round2") {
    a <- rbind(tasks_for(1)[n %in% c(600L, 1500L) & rho %in% c(0, 0.7) & rep <= 100L], tasks_for(5)[scenario == "nonlinear" & n == 1500L & rep <= 100L])[, src := "S6"]
    g <- rbind(a, tasks_bdm("hard")[, src := "hard"], fill = TRUE); g[is.na(dir), dir := study]
    g[, tag := sprintf("%s_%s_n%d_r%.1f_%03d", family, scenario, n, rho, rep)]
  } else if (s == "libs2") { g <- tasks_bdm("libs"); g[, tag := sprintf("%s_%s_%03d", setting, family, rep)] }
  else if (s == "many2") { g <- tasks_bdm("many")[rep <= 100L]; g[, tag := sprintf("%s_p%03d_%03d", family, p, rep)] }
  else if (s == "marg2") { a <- tasks_for(1)[n %in% c(600L, 1500L) & rho == 0.7 & rep <= 100L]; g <- rbind(copy(a)[, method := "marginal"], copy(a)[, method := "table"]); g[, tag := sprintf("%s_%s_n%d_%03d", method, family, n, rep)] }
  else if (s == "weights") { g <- CJ(setting = c("LightGBM", "XGBoost", "sklearn"), rep = 1:100); g[, `:=`(family = "binomial", n = 1500L, rho = 0.4, p = 5L, seed = 7500000L + rep, tag = sprintf("%s_%03d", setting, rep))] }
  else if (s == "leak") { g <- CJ(family = fams, n = c(600L, 1500L), rep = 1:100); g[, `:=`(setting = "leak", rho = 0.4, p = 5L, seed = 7600000L + .I, tag = sprintf("%s_n%d_%03d", family, n, rep))] }
  else if (s == "default") { t1 <- tasks_for(1)[n == 1500L & rho == 0.4 & rep <= 100L, .(family, rep, seed, n, rho)]; g <- t1[CJ(family = fams, rep = 1:100, setting = c("XGBoost", "LightGBM", "ranger", "sklearn")), on = c("family", "rep")]; g[, `:=`(p = 5L, tag = sprintf("%s_%s_%03d", setting, family, rep))] }
  else if (s == "markov") { g <- CJ(share = c(0, 0.1, 0.25, 0.5, 1), rep = 1:50); g[, `:=`(family = "gaussian", seed = 7700000L + .I, tag = sprintf("s%03d_%03d", round(100 * share), rep))] }
  else if (s == "wrong2") { g <- tasks_for(1)[n == 1500L & rho == 0.4 & family == "binomial" & rep <= 50L, .(family, rep, seed, n, rho)][CJ(rep = 1:50, setting = c("correct", "tau1", "lambda0", "halfB")), on = "rep"]; g[, `:=`(p = 5L, tag = sprintf("%s_%03d", setting, rep))] }
  else stop("unknown study ", s)
  g[, job := s]; g
}
RUN44 <- list(round2 = one_round2, libs2 = one_libs2, many2 = one_many2, marg2 = one_marg2, weights = one_weights, leak = one_leak, default = one_default, markov = one_markov, wrong2 = one_wrong2)
rev_file <- function(t) file.path(root_dir, "results", "reps", paste0("rev_", t$job), paste0(t$tag, ".rds"))
run44 <- function(i, tasks, stop_at) {
  t <- as.list(tasks[i]); f <- rev_file(t); if (file.exists(f) || Sys.time() > stop_at) return(NULL)
  t0 <- proc.time()[3]; r <- tryCatch(RUN44[[t$job]](t), error = function(e) list(error = conditionMessage(e), task = t))
  if (is.data.table(r)) r[, sec := proc.time()[3] - t0]
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); saveRDS(r, paste0(f, ".part")); file.rename(paste0(f, ".part"), f); NULL
}
if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE); workers <- if (length(a) > 1) as.integer(a[2]) else 5L; mins <- if (length(a) > 2) as.numeric(a[3]) else 1e5
  r1 <- if (length(a) > 3) as.integer(a[4]) else 1L; r2 <- if (length(a) > 4) as.integer(a[5]) else 1000L; stop_at <- Sys.time() + 60 * mins
  for (s in strsplit(a[1], ",")[[1]]) {
    tasks <- tasks_rev(s)[rep >= r1 & rep <= r2]; if (length(a) > 5 && a[6] == "reverse") tasks <- tasks[.N:1]
    todo <- which(!file.exists(vapply(seq_len(nrow(tasks)), function(i) rev_file(as.list(tasks[i])), "")))
    if (s == "many2") todo <- todo[order(-tasks$p[todo])]
    cat(sprintf("[%s] %s: %d tasks, %d to run, %d workers\n", format(Sys.time(), "%H:%M"), s, nrow(tasks), length(todo), workers)); if (!length(todo)) next
    if (workers == 1L) for (i in todo) run44(i, tasks, stop_at) else {
      cl <- makeCluster(workers); clusterExport(cl, "me44"); clusterEvalQ(cl, { source(me44); NULL }); clusterExport(cl, "tasks")
      invisible(parLapplyLB(cl, todo, run44, tasks = tasks, stop_at = stop_at, chunk.size = 1)); stopCluster(cl)
    }
    fl <- vapply(seq_len(nrow(tasks)), function(i) rev_file(as.list(tasks[i])), ""); h <- fl[file.exists(fl)]
    bad <- h[!vapply(h, function(f) is.data.table(readRDS(f)), TRUE)]
    cat(sprintf("[%s] %s: %d of %d there, %d failed\n", format(Sys.time(), "%H:%M"), s, length(h), length(fl), length(bad)))
    if (length(bad)) print(unique(vapply(bad, function(f) substr(readRDS(f)$error, 1, 150), "")))
  }
}
