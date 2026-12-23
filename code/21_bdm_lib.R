# ==============================================================================
# 21_bdm_lib.R  --  additions: refined grid, region rule, LightGBM reader, comparison methods
#
# source 00_tree_ipf_lib.R first. The archived library is not changed; with the
# default arguments (region = "strict", refine = FALSE) tree_ipf2() gives the same
# numbers as tree_ipf() for the same random seed (checked in 22_bdm_checks.R).
#
#   1. region rule for many predictors, grid refined around the rebuilt marginals
#   2. readers: LightGBM text files, xgb.Booster objects
#   3. rivals: mixture of leaf boxes, "Table 1" design, recursion partial dependence
#   4. bootstrap with any refit function
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. region and grid
# ------------------------------------------------------------------------------

# same result as the archived split_sets(), without growing vectors split by split
split_sets <- function(forest) {
  f <- unlist(lapply(forest$trees, function(t) t$feat[t$feat > 0L]))
  h <- unlist(lapply(forest$trees, function(t) t$thr[t$feat > 0L]))
  by <- split(h, factor(f, levels = seq_along(forest$var_names)))
  list(sets = unname(lapply(by, function(s) if (length(s)) sort(unique(s)) else numeric(0))), n_splits = unname(lengths(by)))
}

# If the box between the outer splits holds less than `trigger` of the rebuilt mass,
# drop the bounds of the predictor with the smallest split-routed mass, one predictor
# at a time, until the box holds at least `keep`.
relax_cuts <- function(cuts, Z, q, routed, trigger = 0.20, keep = 0.50) {
  w <- sum(q[in_box(Z, cuts)])
  cuts$dropped <- FALSE
  if (w >= trigger) return(cuts)
  while (w < keep && any(cuts$trimmed)) {
    cand <- which(cuts$trimmed)
    j <- cand[which.min(routed[cand])]
    cuts$trimmed[j] <- FALSE; cuts$dropped[j] <- TRUE
    cuts$lo[j] <- -Inf; cuts$hi[j] <- Inf
    w <- sum(q[in_box(Z, cuts)])
  }
  cuts
}

# steps 2 and 3 for a given box (same algebra as project_design)
project_box <- function(forest, Z, q, mu, info, cuts, se_mode = c("rootn", "grid")) {
  se_mode <- match.arg(se_mode)
  keep <- which(info$var_type != "unsplit")
  inside <- in_box(Z, cuts)
  fallback <- sum(inside) < 5L * (length(keep) + 1L)
  if (fallback) inside <- rep(TRUE, nrow(Z))
  w_a <- sum(q[inside]); qi <- q[inside] / w_a
  D <- cbind(1, Z[inside, keep, drop = FALSE])
  # a column without variation inside the box cannot be fitted (rare; reported as NA)
  v <- colSums(qi * D^2) - colSums(qi * D)^2
  ok <- c(TRUE, v[-1] > 1e-10)
  keep <- keep[ok[-1]]; D <- D[, ok, drop = FALSE]
  b <- wls_glm(D, qi, mu[inside], forest$family)
  n_hat <- forest$n_hat; s2 <- NA_real_
  if (se_mode == "rootn") {
    n_int <- n_hat * w_a
    if (forest$family == "gaussian") {
      Zk <- Z[, keep, drop = FALSE]
      Zc <- sweep(Zk, 2, colSums(q * Zk)); S <- crossprod(Zc, q * Zc)
      if (!is.na(forest$tss)) {
        s2 <- (forest$tss - n_hat * drop(t(b[-1]) %*% S %*% b[-1])) / max(n_hat - length(keep) - 1, 10)
        if (s2 <= 0) s2 <- forest$tss / (n_hat - 1)
      } else s2 <- forest$sigma2
      V <- s2 * solve(n_int * crossprod(D, qi * D))
    } else {
      pm <- sig(as.vector(D %*% b))
      V <- solve(n_int * crossprod(D, (qi * pm * (1 - pm)) * D))
    }
  } else {
    Mi <- sum(inside); wi <- qi * Mi
    if (forest$family == "gaussian") {
      r <- mu[inside] - as.vector(D %*% b)
      s2 <- sum(wi * r^2) / max(Mi - ncol(D), 1)
      V <- s2 * solve(crossprod(D, wi * D))
    } else {
      pm <- sig(as.vector(D %*% b)); V <- solve(crossprod(D, (wi * pm * (1 - pm)) * D))
    }
  }
  p <- ncol(Z)
  est <- se <- setNames(rep(NA_real_, p + 1L), c("(Intercept)", forest$var_names))
  est[keep + 1L] <- b[-1]; se[keep + 1L] <- sqrt(pmax(diag(V)[-1], 0))
  # intercept: reproduce the cohort's mean outcome over the whole rebuilt law
  root_mean <- if (forest$family == "gaussian") {
    if (forest$mode == "boosted" && !(forest$source %in% "lightgbm")) forest$base_score else sum(q * mu)
  } else {
    if (forest$mode == "boosted" && !(forest$source %in% c("xgboost", "lightgbm"))) sig(forest$base_score) else sum(q * mu)
  }
  lp <- as.vector(Z[, keep, drop = FALSE] %*% b[-1])
  est[1] <- if (forest$family == "gaussian") root_mean - sum(q * lp) else
    tryCatch(uniroot(function(a) sum(q * sig(a + lp)) - root_mean, c(-50, 50))$root, error = function(e) b[1])
  list(est = est, se = se, cuts = cuts, w_alpha = w_a, fallback = fallback, sigma2 = s2,
       n_inside = sum(inside), ess = 1 / sum(q^2), ess_inside = 1 / sum(qi^2))
}

# same update as smart_fit(), without rebuilding the pattern matrix in every step
smart_fit2 <- function(forest, leaves, H = NULL, max_iter = 150L, tol = 1e-6) {
  M <- nrow(leaves$leaf); B <- ncol(leaves$leaf)
  offs <- c(0L, cumsum(vapply(forest$trees, function(t) length(t$feat), 1L)))
  gid <- leaves$leaf + rep(offs[-length(offs)], each = M)
  target <- unlist(lapply(forest$trees, function(t) t$size / t$size[1]))
  nl <- length(target)
  hit <- which(tabulate(gid, nl) > 0)
  lv_all <- unlist(lapply(seq_len(B), function(b) offs[b] + which(forest$trees[[b]]$feat == 0L)))
  miss <- setdiff(lv_all, hit)
  A <- Matrix::sparseMatrix(i = as.vector(gid), j = rep(seq_len(M), B),
                            x = if (is.null(H)) rep(1, M * B) else as.vector(H), dims = c(nl, M))
  tree_of <- findInterval(seq_len(nl) - 1, offs[-1]) + 1L
  q <- rep(1 / M, M); kl_old <- Inf
  for (it in seq_len(max_iter)) {
    mass <- as.vector(A %*% q)
    if (!is.null(H)) mass <- mass / rowsum(mass, tree_of, reorder = TRUE)[tree_of, 1]
    kl <- sum(mass[hit] * log((mass[hit] + 1e-12) / (target[hit] + 1e-12))) / B
    lr <- log((target + 1e-9) / (mass + 1e-9))
    q <- q * exp(rowSums(matrix(lr[gid], M, B)) / B); q <- q / sum(q)
    if (abs(kl_old - kl) < tol * max(kl, 1e-4)) break
    kl_old <- kl
  }
  list(q = q, kl = kl, iter = it, miss_leaves = length(miss), miss_mass = sum(target[miss]) / B)
}

grid_knots <- function(s) {
  if (length(s) >= 4L) {
    iqr <- diff(quantile(s, c(0.25, 0.75), names = FALSE))
    if (iqr <= 0) iqr <- max(diff(range(s)) * 0.5, 0.5)
    pad <- getOption("treeipf.pad", 0.25) * iqr
  } else pad <- 2 * getOption("treeipf.pad", 0.25) * max(diff(range(s)), 1)
  c(s[1] - pad, s, s[length(s)] + pad)
}

# second grid: points drawn from the product of the marginals rebuilt on a first grid
# (mixed with a share `eps` of the plain design, so that no interval is left empty)
refine_grid <- function(forest, first, q, M, eps = 0.10) {
  vt <- first$var_type; sets <- first$sets; Z1 <- first$Z; p <- ncol(Z1)
  Z <- matrix(0, M, p, dimnames = list(NULL, forest$var_names))
  for (j in seq_len(p)) {
    if (vt[j] == "unsplit") next
    if (vt[j] == "binary") {
      p1 <- (1 - eps) * sum(q * Z1[, j]) + eps * 0.5
      Z[, j] <- rbinom(M, 1, p1)
    } else if (vt[j] == "integer") {
      v <- seq(first$lo[j], first$hi[j])
      a <- vapply(v, function(u) sum(q[Z1[, j] == u]), 0)
      Z[, j] <- v[sample.int(length(v), M, TRUE, prob = (1 - eps) * a / sum(a) + eps / length(v))]
    } else {
      kn <- grid_knots(sets[[j]]); K <- length(kn) - 1L
      tb <- rowsum(q, findInterval(Z1[, j], kn, all.inside = TRUE))
      a <- numeric(K); a[as.integer(rownames(tb))] <- tb[, 1]
      k <- sample.int(K, M, TRUE, prob = (1 - eps) * a + eps / K)
      Z[, j] <- kn[k] + runif(M) * (kn[k + 1L] - kn[k])
    }
  }
  list(Z = Z, sets = sets, var_type = vt, lo = first$lo, hi = first$hi)
}

tree_ipf2 <- function(forest, M = 2200L, alpha = 0.05, region = c("strict", "relax", "full"),
                      refine = FALSE, M_first = min(M, 5000L), max_iter = 150L,
                      cover_mode = c("hessian", "count"), trigger = 0.20, keep = 0.50) {
  region <- match.arg(region); cover_mode <- match.arg(cover_mode)
  ss <- split_sets(forest)
  one_grid <- function(gr) {
    lv <- forest_leaves(forest, gr$Z)
    H <- if (cover_mode == "hessian") cover_weights(forest, lv$vals) else NULL
    c(smart_fit2(forest, lv, H, max_iter), list(mu = forest_mean(forest, gr$Z, lv$vals)))
  }
  n_ref <- as.integer(refine)                      # FALSE = 0, TRUE = 1, or the number of refinements
  gr <- build_grid(forest, if (n_ref) M_first else M, ss$sets)
  sm <- one_grid(gr)
  for (k in seq_len(n_ref)) { gr <- refine_grid(forest, gr, sm$q, if (k == n_ref) M else M_first); sm <- one_grid(gr) }
  routed <- split_routed_mass(forest)
  cuts <- interior_cuts(gr$Z, sm$q, gr$sets, gr$var_type, if (region == "full") 0 else alpha)
  w_strict <- sum(sm$q[in_box(gr$Z, cuts)])
  if (region == "relax") cuts <- relax_cuts(cuts, gr$Z, sm$q, routed, trigger, keep)
  fit <- project_box(forest, gr$Z, sm$q, sm$mu, gr, cuts)
  mo <- weighted_moments(gr$Z, sm$q)
  c(fit, list(Z = gr$Z, q = sm$q, mu = sm$mu, grid = gr, moments = mo, kl = sm$kl, iter = sm$iter,
              miss_leaves = sm$miss_leaves, miss_mass = sm$miss_mass, n_splits = ss$n_splits,
              routed_mass = routed, w_strict = w_strict))
}

# ------------------------------------------------------------------------------
# 2. readers
# ------------------------------------------------------------------------------

# LightGBM text file (lgb.save / booster_.save_model). Leaf counts are stored as such.
# The starting value is already inside the leaf values of the first tree.
read_lightgbm <- function(path, sigma2 = NA_real_, subsample = NULL, var_names = NULL) {
  x <- readLines(path, warn = FALSE)
  key <- function(k, lines) {
    hit <- grep(paste0("^", k, "="), lines, value = TRUE)
    if (length(hit)) sub(paste0("^", k, "="), "", hit[1]) else NA_character_
  }
  num <- function(s) if (is.na(s) || s == "") numeric(0) else as.numeric(strsplit(s, " ")[[1]])
  starts <- grep("^Tree=", x)
  head <- x[seq_len(starts[1] - 1L)]
  fn <- strsplit(key("feature_names", head), " ")[[1]]
  obj <- key("objective", head)
  family <- if (grepl("^binary", obj)) "binomial" else "gaussian"
  if (is.null(var_names)) var_names <- fn
  par <- function(k) {
    hit <- grep(paste0("^\\[", k, ": "), x, value = TRUE)
    if (length(hit)) as.numeric(sub("\\]$", "", sub(paste0("^\\[", k, ": "), "", hit[1]))) else NA_real_
  }
  if (is.null(subsample)) {
    frac <- par("bagging_fraction"); freq <- par("bagging_freq")
    subsample <- if (is.na(frac) || is.na(freq) || freq == 0) 1 else frac
  }
  ends <- c(starts[-1] - 1L, length(x))
  trees <- lapply(seq_along(starts), function(t) {
    tx <- x[starts[t]:ends[t]]
    nl <- as.integer(key("num_leaves", tx))
    lv <- num(key("leaf_value", tx)); lc <- num(key("leaf_count", tx))
    if (nl == 1L) return(list(feat = 0L, thr = NA_real_, left = NA_integer_, right = NA_integer_,
                              value = lv[1], size = if (length(lc)) lc[1] else NA_real_, le = TRUE))
    if (as.integer(key("num_cat", tx)) > 0) stop("LightGBM file with categorical splits is not supported")
    sf <- num(key("split_feature", tx)) + 1; th <- num(key("threshold", tx))
    L <- num(key("left_child", tx)); R <- num(key("right_child", tx)); ic <- num(key("internal_count", tx))
    ni <- nl - 1L                                   # inner nodes 0..ni-1, leaf l is coded as -(l + 1)
    idx <- function(ch) ifelse(ch >= 0, ch + 1L, ni + (-ch))
    list(feat = as.integer(c(match(fn[sf], var_names), rep(0L, nl))), thr = c(th, rep(NA_real_, nl)),
         left = as.integer(c(idx(L), rep(NA, nl))), right = as.integer(c(idx(R), rep(NA, nl))),
         value = c(rep(0, ni), lv), size = c(ic, lc), le = TRUE)
  })
  ok <- vapply(trees, function(t) length(t$feat) > 1L, TRUE)
  base <- sum(vapply(trees[!ok], function(t) t$value, 0))   # trees without a split only add a constant
  trees <- trees[ok]
  if (!length(trees)) stop("the LightGBM file has no split")
  tidy_lgb_thresholds(
    # each tree draws its own rows, so the mean root count is steadier than the first one
    new_forest(trees, var_names, family, "boosted", base, lr = 1,
               n_hat = round(mean(vapply(trees, function(t) t$size[1], 0)) / subsample),
               sigma2 = sigma2, source = "lightgbm", hyper = list(subsample = subsample)))
}

# XGBoost has two conventions: with histograms (the default now) a split sits at an observed
# value, a 0/1 predictor at 1; with the exact search (older files) it sits halfway between two
# observed values, a 0/1 predictor at 0.5. The file shows which one was used. In files of the
# second kind, thresholds of whole-number predictors are put on k + 0.5 ("x < 1" and "x < 0.5"
# are the same split for whole numbers), and the rules for variable types of rpart files apply.
at_values <- function(forest) identical(forest$source, "xgboost") && !identical(forest$split_rule, "midpoint")
tidy_xgb_thresholds <- function(forest) {
  sets <- split_sets(forest)$sets; only <- function(v) any(vapply(sets, function(s) length(s) == 1L && abs(s - v) < 1e-5, TRUE))
  if (!only(0.5) || only(1)) return(forest)
  half <- vapply(sets, function(s) length(s) > 0 && all(abs(2 * s - round(2 * s)) < 1e-5) && diff(range(s)) <= 250, TRUE)
  forest$trees <- lapply(forest$trees, function(t) { k <- which(t$feat > 0L); k <- k[half[t$feat[k]]]; w <- k[abs(t$thr[k] - round(t$thr[k])) < 1e-5]; t$thr[w] <- round(t$thr[w]) - 0.5; t })
  forest$split_rule <- "midpoint"; forest
}

xgb_to_forest <- function(bst, subsample, sigma2 = NA_real_) {
  f <- tempfile(fileext = ".json"); on.exit(unlink(f))
  xgboost::xgb.save(bst, f)
  read_xgb_json(f, subsample = subsample, sigma2 = sigma2)
}

# LightGBM keeps zero in a bin of its own, so a split between 0 and 1 is printed as
# 1e-35. For 0/1 and integer predictors (all other splits at k + 0.5) it is moved to the
# midpoint, and the rules for variable types then apply as for rpart files.
tidy_lgb_thresholds <- function(forest) {
  half <- function(s) abs((s - 0.5) - round(s - 0.5)) < 1e-5
  for (j in seq_along(forest$var_names)) {
    s <- unlist(lapply(forest$trees, function(t) t$thr[t$feat == j]))
    zero <- abs(s) < 1e-20
    if (!any(zero) || !all(half(s[!zero]))) next
    forest$trees <- lapply(forest$trees, function(t) {
      k <- which(t$feat == j & abs(t$thr) < 1e-20)
      t$thr[k] <- ifelse(t$thr[k] >= 0, 0.5, -0.5); t
    })
  }
  forest
}

# ------------------------------------------------------------------------------
# 3. rivals
# ------------------------------------------------------------------------------

# mixture of leaf boxes: pick a tree, pick a leaf by its training share, draw a point
# uniformly in the leaf's box (inside the padded split range); every tree counts equally
leaf_box_design <- function(forest, info, M) {
  stopifnot(!at_values(forest))          # XGBoost writes "x < 1" for a 0/1 predictor; not handled here
  p <- length(forest$var_names); B <- length(forest$trees)
  lo0 <- info$lo; hi0 <- info$hi; vt <- info$var_type
  tb <- tabulate(sample.int(B, M, TRUE), B)
  out <- vector("list", B)
  for (b in which(tb > 0)) {
    tr <- forest$trees[[b]]; K <- length(tr$feat)
    lo <- matrix(rep(lo0, each = K), K); hi <- matrix(rep(hi0, each = K), K)
    for (r in seq_len(K)) if (tr$feat[r] > 0L) {
      j <- tr$feat[r]; L <- tr$left[r]; R <- tr$right[r]
      lo[L, ] <- lo[r, ]; hi[L, ] <- hi[r, ]; lo[R, ] <- lo[r, ]; hi[R, ] <- hi[r, ]
      hi[L, j] <- min(hi[r, j], tr$thr[r]); lo[R, j] <- max(lo[r, j], tr$thr[r])
    }
    lv <- which(tr$feat == 0L)
    k <- lv[sample.int(length(lv), tb[b], TRUE, prob = tr$size[lv])]
    U <- matrix(runif(tb[b] * p), tb[b])
    out[[b]] <- lo[k, , drop = FALSE] + U * (hi[k, , drop = FALSE] - lo[k, , drop = FALSE])
  }
  Z <- do.call(rbind, out); colnames(Z) <- forest$var_names
  for (j in seq_len(p)) {
    if (vt[j] == "binary") {
      # the box side tells 0 or 1; an open side is a coin toss
      cut <- if (at_values(forest)) 1 else 0.5
      Z[, j] <- as.numeric(Z[, j] >= if (at_values(forest)) 0.5 else cut)
    } else if (vt[j] == "integer") Z[, j] <- pmin(pmax(round(Z[, j]), lo0[j]), hi0[j])
    else if (vt[j] == "unsplit") Z[, j] <- 0
  }
  Z <- Z[sample.int(nrow(Z)), , drop = FALSE]
  list(Z = Z, q = rep(1 / nrow(Z), nrow(Z)), mu = forest_mean(forest, Z))
}

# "Table 1" design: independent predictors with the published means and SDs (or shares);
# needs numbers from the paper, not from the file
table1_design <- function(forest, info, means, sds, M) {
  vt <- info$var_type; p <- length(vt)
  Z <- sapply(seq_len(p), function(j) if (vt[j] == "unsplit") rep(0, M) else
    if (vt[j] == "binary") rbinom(M, 1, min(max(means[j], 0), 1)) else rnorm(M, means[j], sds[j]))
  colnames(Z) <- forest$var_names
  list(Z = Z, q = rep(1 / M, M), mu = forest_mean(forest, Z))
}

# partial dependence by recursion (as in scikit-learn): follow the split on j, average over
# the other splits with the stored training shares; slope = least squares over equally
# spaced values between the outer splits (binary: difference between 1 and 0)
recursion_pd_slopes <- function(forest, sets, var_type, n_pts = 50L) {
  p <- length(forest$var_names); out <- rep(NA_real_, p)
  walk <- function(tr, r, j, v) {
    if (tr$feat[r] == 0L) return(rep(tr$value[r], length(v)))
    L <- tr$left[r]; R <- tr$right[r]
    a <- walk(tr, L, j, v); b <- walk(tr, R, j, v)
    if (tr$feat[r] == j) { go <- if (tr$le) v <= tr$thr[r] else v < tr$thr[r]; ifelse(go, a, b) }
    else { w <- tr$size[L] / (tr$size[L] + tr$size[R]); w * a + (1 - w) * b }
  }
  for (j in seq_len(p)) {
    if (var_type[j] == "unsplit") next
    s <- sets[[j]]
    v <- if (var_type[j] == "binary") c(0, 1) else seq(min(s), max(s), length.out = n_pts)
    m <- Reduce(`+`, lapply(forest$trees, function(tr) walk(tr, 1L, j, v)))
    f <- if (forest$mode == "boosted") forest$base_score + forest$lr * m else {
      m <- m / length(forest$trees); if (forest$family == "binomial") qlogis(clamp(m)) else m
    }
    if (var_type[j] == "binary") out[j] <- f[2] - f[1] else if (length(unique(v)) > 1) out[j] <- cov(v, f) / var(v)
  }
  setNames(c(NA, out), c("(Intercept)", forest$var_names))
}

# ------------------------------------------------------------------------------
# 4. bootstrap with any refit function
# ------------------------------------------------------------------------------

# refit(X, y) returns a forest trained with the released hyperparameters.
# law: "joint" (TreeIPF) or "marginal" (product of the rebuilt marginals); the analysis
# of every bootstrap file then uses the same law. several analyses can share the refits.
boot_any <- function(forest, fit, refit, analyse, B_boot = 30L, law = "joint") {
  n <- forest$n_hat; M <- nrow(fit$Z)
  Z <- fit$Z; q <- fit$q; mu <- fit$mu
  if (law == "marginal") {
    for (j in seq_len(ncol(Z))) Z[, j] <- sample(fit$Z[, j], M, TRUE, prob = fit$q)
    q <- rep(1 / M, M); mu <- forest_mean(forest, Z)
  }
  s2 <- if (!is.na(fit$sigma2)) fit$sigma2 else forest$sigma2
  draws <- matrix(NA_real_, B_boot, length(fit$est), dimnames = list(NULL, names(fit$est)))
  for (r in seq_len(B_boot)) {
    idx <- sample.int(M, n, TRUE, prob = q)
    ys <- if (forest$family == "gaussian") mu[idx] + rnorm(n, 0, sqrt(s2)) else rbinom(n, 1, mu[idx])
    fs <- tryCatch(refit(Z[idx, , drop = FALSE], ys), error = function(e) NULL)
    if (is.null(fs)) next
    e <- tryCatch(analyse(fs), error = function(e) NULL)
    if (!is.null(e)) draws[r, names(e)] <- e
  }
  # predictors that a refit never splits have slope 0 in that bootstrap world
  d0 <- draws; ok <- rowSums(!is.na(draws)) > 0
  d0[ok, ][is.na(d0[ok, ])] <- 0
  list(draws = draws, se = apply(draws, 2, sd, na.rm = TRUE), bias = colMeans(draws, na.rm = TRUE) - fit$est,
       bias0 = colMeans(d0[ok, , drop = FALSE]) - fit$est, se0 = apply(d0[ok, , drop = FALSE], 2, sd), n_ok = sum(ok),
       n_term = colSums(!is.na(draws)))
}
