# ==============================================================================
# 22_bdm_checks.R  --  quick checks of 21_bdm_lib.R (about one minute)
#   1. tree_ipf2(strict, no refinement) = tree_ipf() for the same seed
#   2. LightGBM reader: predictions equal the library's own, counts add up, n exact
#   3. XGBoost round trip: predictions equal the library's own
#   4. leaf-box design: leaf shares of one tree are reproduced when only that tree is used
#   5. recursion partial dependence equals the brute-force weighted traversal on scikit-learn's
#      definition for a single stump and for a depth-2 tree worked out by hand
# ==============================================================================
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
source(file.path(root_dir, "code", "00_tree_ipf_lib.R")); source(file.path(root_dir, "code", "21_bdm_lib.R"))
ok <- function(x, what) { cat(if (isTRUE(x)) "ok   " else "FAIL ", what, "\n"); invisible(isTRUE(x)) }
set.seed(11); n <- 1500
X12 <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .4, .4, 1), 2))
X <- cbind(X1 = X12[, 1], X2 = X12[, 2], X3 = rexp(n) - 1, X4 = rbinom(n, 1, .4), X5 = rpois(n, 2))
eta <- -0.4 + 0.9 * X[, 1] - 0.7 * X[, 2] + 0.6 * X[, 3] + 0.8 * X[, 4]
yb <- rbinom(n, 1, sig(eta)); yg <- eta + rnorm(n)

for (fam in c("gaussian", "binomial")) {
  y <- if (fam == "gaussian") yg else yb
  set.seed(5); g <- fit_cv_gbt(X, y, fam, fixed_B = 40L, lr = 0.07, subsample = 0.8, lambda = 1)
  set.seed(6); a <- tree_ipf(g, M = 2200L); set.seed(6); b <- tree_ipf2(g, M = 2200L)
  ok(max(abs(a$est - b$est), na.rm = TRUE) < 1e-8 && max(abs(a$se - b$se), na.rm = TRUE) < 1e-8, paste("same fit as the archived code,", fam))
  r <- tree_ipf2(g, M = 5000L, refine = TRUE, region = "relax")
  cat("      refined grid: effective size", round(r$ess), "of 5000, first grid", round(b$ess), "of 2200\n")

  # LightGBM
  ds <- lightgbm::lgb.Dataset(X, label = y)
  set.seed(1)
  m <- lightgbm::lgb.train(list(objective = if (fam == "gaussian") "regression" else "binary", num_leaves = 8L, max_depth = 3L,
         learning_rate = 0.1, bagging_fraction = 0.8, bagging_freq = 1L, min_data_in_leaf = 10L, num_threads = 1L, verbosity = -1L), ds, nrounds = 50L)
  f <- tempfile(fileext = ".txt"); lightgbm::lgb.save(m, f)
  fo <- read_lightgbm(f, sigma2 = 1)
  p1 <- predict(m, X, type = "raw"); p2 <- forest_link(fo, X)
  ok(max(abs(p1 - p2)) < 1e-6, paste("LightGBM predictions agree,", fam, format(max(abs(p1 - p2)), digits = 2)))
  ok(all(vapply(fo$trees, function(t) sum(t$size[t$feat == 0L]) == t$size[1], TRUE)), "LightGBM leaf counts add up to the root")
  ok(abs(fo$n_hat - n) <= 15, paste("LightGBM cohort size within 1%:", fo$n_hat, "of", n))
  ty <- var_types(split_sets(fo)$sets, at_values(fo)); cat("      types:", paste(colnames(X), ty), "\n")
  lt <- tree_ipf2(fo, M = 3000L); cat("      slopes:", paste(round(lt$est[-1], 2), collapse = " "), "\n")

  # XGBoost
  set.seed(2)
  par <- list(objective = if (fam == "gaussian") "reg:squarederror" else "binary:logistic", eta = 0.1, max_depth = 3, subsample = 0.8,
              lambda = 1, min_child_weight = if (fam == "gaussian") 10 else 2, nthread = 1)
  bx <- xgboost::xgb.train(par, xgboost::xgb.DMatrix(X, label = y), nrounds = 50, verbose = 0)
  fx <- xgb_to_forest(bx, 0.8, 1)
  # XGBoost compares in single precision and splits at observed values, so training rows that
  # sit exactly on a split need the same rounding before they are routed
  # (the JSON file prints the shortest decimal of a single-precision threshold: round both sides)
  f32 <- function(v) readBin(writeBin(as.vector(v), raw(), size = 4), "numeric", length(v), size = 4)
  X32 <- matrix(f32(X), n, dimnames = dimnames(X))
  fx32 <- fx; fx32$trees <- lapply(fx$trees, function(t) { t$thr <- f32(t$thr); t })
  p1 <- predict(bx, X, outputmargin = TRUE); p2 <- forest_link(fx32, X32)
  cat("      rows that change leaf without the rounding:", sum(abs(p1 - forest_link(fx, X)) > 1e-4), "of", n, "\n")
  ok(max(abs(p1 - p2)) < 1e-4, paste("XGBoost predictions agree,", fam, format(max(abs(p1 - p2)), digits = 2), " n-hat", fx$n_hat))
}

# leaf boxes of one tree
one <- g; one$trees <- g$trees[1]
info <- build_grid(g, 1000L)
d <- leaf_box_design(one, info, 40000L)
lf <- route_tree(one$trees[[1]], d$Z); lv <- which(one$trees[[1]]$feat == 0L)
sh <- tabulate(lf, length(one$trees[[1]]$feat))[lv] / length(lf)
ok(max(abs(sh - one$trees[[1]]$size[lv] / one$trees[[1]]$size[1])) < 0.012, "leaf boxes: shares of the tree reproduced")

# recursion partial dependence, by hand: root splits x1 < 0 (30 / 70), right child splits x2 < 1 (20 / 50)
tr <- list(feat = c(1L, 0L, 2L, 0L, 0L), thr = c(0, NA, 1, NA, NA), left = c(2L, NA, 4L, NA, NA), right = c(3L, NA, 5L, NA, NA),
           value = c(0, 1, 0, 2, 4), size = c(100, 30, 70, 20, 50), le = FALSE)
h <- new_forest(list(tr), c("x1", "x2"), "gaussian", "boosted", 0, 1, n_hat = 100, sigma2 = 1)
s <- recursion_pd_slopes(h, list(c(-1, 1), c(0, 2)), c("continuous", "continuous"), n_pts = 2L)
# x1: left 1, right (20*2 + 50*4)/70 = 24/7; x2: 0.3*1 + 0.7*2 = 1.7 and 0.3*1 + 0.7*4 = 3.1
ok(abs(s[2] - (24 / 7 - 1) / 2) < 1e-10 && abs(s[3] - (3.1 - 1.7) / 2) < 1e-10, "recursion partial dependence by hand")
