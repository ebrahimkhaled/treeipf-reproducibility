# ==============================================================================
# 43_rev_node_values.R  --  what a file still discloses when only its counts are deleted
# (review point A4). The value of an inner node is the (penalised) mean of its patients, so the
# shares of its two children follow from three stored values, and in boosted files the root
# cover follows from the gain of the first split.
#
# files: XGBoost and LightGBM (settings of Study 7), scikit-learn forest and our own boosting code,
# each trained on PhysioNet and on Pima; and the published diabetes file.
# -> results/rev_node_values.csv      usage: Rscript 43_rev_node_values.R [physio|pima|diabetes|published]
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", TREEIPF_ROOT = Sys.getenv("TREEIPF_ROOT", "."))
root_dir <- Sys.getenv("TREEIPF_ROOT")
what <- { a <- commandArgs(TRUE); if (length(a)) a[1] else "pima" }
source(file.path(root_dir, "code", "24_bdm_real_data.R")); source(file.path(root_dir, "code", "42_rev_lib.R"))
res_file <- file.path(root_dir, "results", paste0("rev_node_values_", what, ".csv"))

stats_of <- function(fo, X) {                          # rebuilt means and correlations against the true ones
  set.seed(4711L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
  u <- r$n_splits > 0; up <- upper.tri(diag(sum(u)))
  list(mean_err = mean(abs(r$moments$mean - colMeans(X))[u] / apply(X, 2, sd)[u]), cor_r = cor(r$moments$cor[u, u][up], cor(X)[u, u][up]))
}
with_shares <- function(fo, H, n_hat) { for (b in seq_along(fo$trees)) fo$trees[[b]]$size <- H[[b]]; fo$n_hat <- n_hat; fo }
report <- function(file, lib, fo, H_true, H_est, n_true, n_est, X = NULL) {
  sh <- function(H) lapply(H, function(h) h / h[1])
  st <- unlist(sh(H_true)); se <- unlist(sh(H_est)); ok <- is.finite(se)
  out <- data.table(file = file, library = lib, trees = length(H_true), nodes = length(st), share_error_median = median(abs(se - st)[ok]), share_error_99 = quantile(abs(se - st)[ok], 0.99, names = FALSE), share_error_max = max(abs(se - st)[ok]),
                    not_computed = mean(!ok), n = n_true, n_from_counts = fo$n_hat, n_from_values = n_est)
  if (!is.null(X)) {
    s0 <- stats_of(fo, X); H2 <- lapply(H_est, function(h) { h[!is.finite(h)] <- 0; pmax(h, 1e-9) }); s1 <- stats_of(with_shares(fo, H2, if (is.na(n_est)) fo$n_hat else n_est), X)
    out[, `:=`(mean_err_counts = s0$mean_err, mean_err_values = s1$mean_err, cor_counts = s0$cor_r, cor_values = s1$cor_r)]
  }
  out
}
# values of all nodes of an XGBoost JSON file (inner nodes: base_weights; leaves: leaf value / learning rate)
xgb_nodes <- function(path, eta) lapply(jsonlite::fromJSON(path, simplifyDataFrame = FALSE)$learner$gradient_booster$model$trees, function(t) {
  lf <- unlist(t$left_children) < 0; v <- unlist(t$base_weights); v[lf] <- unlist(t$split_conditions)[lf] / eta; list(v = v, gain = unlist(t$loss_changes)) })
xgb_back <- function(path, fo, eta, lambda, h0, tau, n_true, file, X = NULL) {
  nd <- xgb_nodes(path, eta)
  roots <- mapply(function(t, d) root_from_gain(d$v[1], d$v[t$left[1]], d$v[t$right[1]], d$gain[1], lambda), fo$trees, nd)
  H <- mapply(function(t, d, r) shares_from_values(t, d$v, lambda, r), fo$trees, nd, roots, SIMPLIFY = FALSE)
  o <- report(file, "XGBoost", fo, lapply(fo$trees, `[[`, "size"), H, n_true, roots[1] / (tau * h0), X)
  o[, root_rel_error := median(abs(roots / vapply(fo$trees, function(t) t$size[1], 0) - 1))][]
}

# Hessian sum of a node from its value, the values of its two children and the gain of its split.
# G = -v (H + lambda) - sign(v) alpha with the squared penalty lambda and the L1 penalty alpha, and G adds up over the children
node_hessian <- function(v, vl, vr, gain, lambda, alpha = 0) {
  a <- solve(rbind(c(vl - v, vr - v), c(vl^2 - v^2, vr^2 - v^2)), c(-v * lambda + alpha * (sign(v) - sign(vl) - sign(vr)), gain - v^2 * lambda)); sum(a) - 2 * lambda
}
# rows in the first tree of a LightGBM file: `num` reads a line of a tree, s0 is the starting value, w the weight of an event.
# The file does not print the step of the root itself, so the sum comes from the splits of its two children (from its own split if a child is a leaf).
# Older versions print the inner values without the starting value and the learning rate (root value 0).
lgb_first_rows <- function(num, s0, rate, lambda, alpha = 0, w = 1) {
  iv <- num("internal_value", 1L); lv <- num("leaf_value", 1L); lc <- num("left_child", 1L); rc <- num("right_child", 1L); gn <- num("split_gain", 1L); old <- iv[1] == 0; p <- sig(s0)
  at <- function(k) if (k < 0) (lv[-k] - s0) / rate else if (old) iv[k + 1L] else (iv[k + 1L] - s0) / rate
  H_of <- function(k, v) node_hessian(v, at(lc[k + 1L]), at(rc[k + 1L]), gn[k + 1L], lambda, alpha)
  H <- if (lc[1] >= 0 && rc[1] >= 0) H_of(lc[1], at(lc[1])) + H_of(rc[1], at(rc[1])) else H_of(0, 0)
  H / (p * (1 - p) * (1 + (w - 1) * p))
}
# a share of events is a ratio of whole numbers: smallest denominator of every root, then the smallest common multiple
denominator <- function(v, most = 2e5) { d <- seq_len(most); d[which(abs(v * d - round(v * d)) < 1e-10)[1]] }
gcd <- function(a, b) if (b == 0) a else gcd(b, a %% b)
size_from_shares <- function(v) Reduce(function(a, b) a / gcd(a, b) * b, vapply(v, denominator, 0))

if (what %in% c("physio", "pima")) {
  co <- if (what == "pima") load_pima() else load_physionet(); X <- as.matrix(co$X); y <- as.integer(co$y); n <- nrow(X); out <- list()
  set.seed(8100001L)
  # XGBoost
  g <- xgb.cv(xgb_par("binomial"), xgb.DMatrix(X, label = y), nrounds = 400, nfold = 5, early_stopping_rounds = 20, verbose = 0); best <- g$early_stop$best_iteration; if (is.null(best)) best <- g$best_iteration
  f <- tempfile(fileext = ".json"); xgb.save(xgb.train(xgb_par("binomial"), xgb.DMatrix(X, label = y), nrounds = best, verbose = 0), f)
  fo <- read_xgb_json(f, subsample = 0.8); p0 <- sig(fo$base_score); out$x <- xgb_back(f, fo, 0.1, 1, p0 * (1 - p0), 0.8, n, what, X)
  # LightGBM: the text file keeps six digits of inner values; the first tree also holds the starting value
  f <- tempfile(fileext = ".txt"); lgb_file_fit(X, y, "binomial", best, f, seed = 1L); fo <- read_lightgbm(f); fc <- fo; tx <- readLines(f); num <- function(k, i) as.numeric(strsplit(sub("^[^=]*=", "", grep(paste0("^", k, "="), tx, value = TRUE)[i]), " ")[[1]])
  fo$size_type <- "cover"; H <- Ht <- vector("list", length(fo$trees)); s0 <- 0
  for (b in seq_along(fo$trees)) { t <- fo$trees[[b]]; v <- c(num("internal_value", b), num("leaf_value", b)); if (b == 1L) s0 <- lgb_start(f); st <- if (b == 1L) s0 else 0
    ht <- c(num("internal_weight", b), num("leaf_weight", b)); ht[1] <- sum(num("leaf_weight", b)); Ht[[b]] <- ht; H[[b]] <- shares_from_values(t, (v - st) / 0.1, 1, ht[1]) }
  o <- report(what, "LightGBM", fo, Ht, H, n, lgb_first_rows(num, s0, 0.1, 1) / 0.8); a <- stats_of(fc, X); H2 <- lapply(H, function(h) pmax(ifelse(is.finite(h), h, 0), 1e-9)); b <- stats_of(with_shares(fo, H2, o$n_from_values), X)
  o[, `:=`(first_tree_count = num("internal_count", 1L)[1] / 0.8, mean_err_counts = a$mean_err, mean_err_values = b$mean_err, cor_counts = a$cor_r, cor_values = b$cor_r)]; out$l <- o
  # scikit-learn forest (settings of Study 7) and our own boosting code
  d <- file.path(tempdir(), "sk"); dir.create(d, showWarnings = FALSE); fwrite(data.table(X, y = y), file.path(d, "b_001.csv"))
  system2("python", c(shQuote(file.path(root_dir, "code", "sklearn_boot.py")), shQuote(d), "classification", 1L))
  j <- jsonlite::fromJSON(file.path(d, "b_001.json"), simplifyDataFrame = FALSE); fo <- read_sklearn_json(file.path(d, "b_001.json"))
  H <- lapply(seq_along(fo$trees), function(b) shares_from_values(fo$trees[[b]], unlist(j$trees[[b]]$value), 0, 1))
  out$s <- report(what, "scikit-learn", fo, lapply(fo$trees, `[[`, "size"), H, n, NA_real_, X)[, n_from_values := size_from_shares(vapply(j$trees, function(t) unlist(t$value)[1], 0))]
  o <- rbindlist(out, fill = TRUE); fwrite(o, res_file); print(o)
}
# published LightGBM files: rows in the first tree, stored and computed from the values and the gain
if (what == "published") {
  pub <- file.path(root_dir, "data", "public_models"); F <- c(clif = file.path(pub, "clif", "lgbm_model_20240628-092136.txt"), setNames(file.path(pub, "ecg_ai", sprintf("HF_LGBM%d10_year.txt", 0:4)), paste0("ecg_ai_", 0:4)),
    covid_il_all = file.path(pub, "covid_il", "lgbm_model_all_features.txt"), covid_il_balanced = file.path(pub, "covid_il", "lgbm_model_balanced_features.txt"), lung = file.path(root_dir, "results", "reps", "bdm_public", "lung_model.txt"))
  o <- rbindlist(lapply(names(F), function(k) { tx <- readLines(F[[k]], warn = FALSE); num <- function(v, i) as.numeric(strsplit(sub("^[^=]*=", "", grep(paste0("^", v, "="), tx, value = TRUE)[i]), " ")[[1]])
    s0 <- lgb_start(F[[k]]); w <- if (isTRUE(lgb_param(F[[k]], "is_unbalance") == 1)) exp(-s0) else 1
    r <- tryCatch(lgb_first_rows(num, s0, lgb_param(F[[k]], "learning_rate"), lgb_param(F[[k]], "lambda_l2"), lgb_param(F[[k]], "lambda_l1"), w), error = function(e) NA_real_); data.table(file = k, root_value = num("internal_value", 1L)[1], stored = num("internal_count", 1L)[1], computed = r) }))
  fwrite(o, res_file); print(o)
}
if (what == "diabetes") {
  p <- file.path(root_dir, "data", "public_models", "diabetes_cn", "xgboost_model.json"); fo <- tidy_xgb_thresholds(read_xgb_json(p, subsample = 0.8)); p0 <- sig(fo$base_score)
  o <- xgb_back(p, fo, 0.03, 1, p0 * (1 - p0), 0.8, 148283, "diabetes (published)"); fwrite(o, res_file); print(o)
}
