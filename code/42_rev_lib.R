# ==============================================================================
# 42_rev_lib.R  --  additions of 25 December 2026
# source 00_tree_ipf_lib.R and 21_bdm_lib.R first (01 for the data generators)
#
#   1. class weights: put a model that was trained with a weight for the events back on
#      the scale of the unweighted cohort (LightGBM, XGBoost, scikit-learn forests)
#   2. node values: compute the node shares of a file whose counts were deleted
#   3. diagnostics: co-split mass of every pair
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. class weights
# ------------------------------------------------------------------------------
# A model trained with weight w on the events estimates logit P(Y=1|x) + log w.
# Boosting: subtract log w from the prediction. Leaf counts of LightGBM are plain counts.
# XGBoost multiplies the Hessian of an event by w, so a patient with risk mu enters the
# covers with the expected factor 1 + (w - 1) mu.
# Forests with weights w1 (events) and w0: a node with weighted count N and weighted event
# share v holds N v / w1 events and N (1 - v) / w0 others, exactly.

lgb_param <- function(path, k) {
  x <- readLines(path, warn = FALSE); h <- grep(paste0("^\\[", k, ": "), x, value = TRUE)
  if (length(h)) suppressWarnings(as.numeric(sub("\\]$", "", sub(paste0("^\\[", k, ": "), "", h[1])))) else NA_real_
}
# the starting value (log odds of the event share of the cohort) from the first tree of a LightGBM
# file. Newer versions print it as the root value. Older ones print raw inner values (root 0): value of a
# leaf = start + rate * raw value, and raw values of children add up to their parent. With class weights
# newer versions print start + rate * root step; then the mean Hessian of the first tree,
# p (1 - p) {1 + (w - 1) p}, gives the share p (up to the noise of the row subsample).
lgb_start <- function(path) {
  x <- readLines(path, warn = FALSE); i <- grep("^Tree=", x); tx <- x[i[1]:(if (length(i) > 1) i[2] - 1L else length(x))]
  num <- function(k) { h <- grep(paste0("^", k, "="), tx, value = TRUE); if (length(h)) as.numeric(strsplit(sub(paste0("^", k, "="), "", h[1]), " ")[[1]]) else NA_real_ }
  iv <- num("internal_value"); iw <- num("internal_weight"); lv <- num("leaf_value"); lw <- num("leaf_weight"); lc <- num("leaf_count")
  unb <- isTRUE(lgb_param(path, "is_unbalance") == 1); w <- lgb_param(path, "scale_pos_weight"); if (is.na(w)) w <- 1
  if (iv[1] != 0 && !unb && w == 1) return(iv[1])
  if (iv[1] != 0) {
    h <- sum(lw) / sum(lc); g <- function(p) p * (1 - p) * (if (unb) 2 * (1 - p) else 1 + (w - 1) * p) - h
    return(qlogis(uniroot(g, c(1e-7, 0.33))$root))
  }
  rate <- lgb_param(path, "learning_rate"); lam <- lgb_param(path, "lambda_l2"); if (is.na(lam)) lam <- 0
  L <- num("left_child"); R <- num("right_child")
  k <- which(L < 0 & R < 0 & seq_along(L) > 1L); if (!length(k)) return(NA_real_)
  k <- k[which.max(iw[k])]; a <- -L[k]; b <- -R[k]
  (lv[a] * (lw[a] + lam) + lv[b] * (lw[b] + lam) - rate * iv[k] * (iw[k] + lam)) / (lw[a] + lw[b] + 2 * lam)
}
xgb_pos_weight <- function(path) {
  o <- jsonlite::fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE)$learner$objective
  w <- o$reg_loss_param$scale_pos_weight; if (is.null(w)) 1 else as.numeric(w)
}
lgb_pos_weight <- function(path) {
  w <- lgb_param(path, "scale_pos_weight"); if (is.na(w)) w <- 1
  if (isTRUE(lgb_param(path, "is_unbalance") == 1)) { p <- sig(lgb_start(path)); w <- (1 - p) / p; attr(w, "event_share") <- p }
  w
}

# w: weight of an event relative to a non-event. event_share: share of events in the cohort (published, or
# from the starting value of the file). A model that was trained to the end has moved its log odds by log w;
# with few rounds it has moved less. So the shift is chosen such that the mean risk over the rebuilt
# distribution equals the share of events (recalibration in the large); log w is used when no share is known.
undo_class_weight <- function(forest, w, event_share = NA_real_, shift = log(w)) {
  stopifnot(forest$family == "binomial")
  w <- as.numeric(w); forest$pos_weight <- w; forest$event_share <- event_share
  if (forest$mode == "bagged") {
    # weights up to a constant: events w * c, others c, with c so that the counts add up to the cohort
    c0 <- if (!is.na(event_share)) 1 / (1 - event_share + w * event_share) else 1
    forest$trees <- lapply(forest$trees, function(t) {
      n1 <- t$size * t$value / (w * c0); n0 <- t$size * (1 - t$value) / c0
      t$size <- n1 + n0; t$value <- n1 / (n1 + n0); t })
    forest$n_hat <- round(mean(vapply(forest$trees, function(t) t$size[1], 0)))
    return(forest)
  }
  forest$base_score_raw <- forest$base_score; forest$shift <- shift; forest$base_score <- forest$base_score - shift
  if (forest$size_type == "cover" && !is.na(event_share)) forest$n_hat <- round(forest$n_hat / (1 + (w - 1) * event_share))
  forest
}

# covers of a weighted XGBoost file: Hessian on the weighted scale times the expected case weight
cover_weights_w <- function(forest, vals) {
  if (forest$size_type != "cover") return(NULL)
  w <- if (is.null(forest$pos_weight)) 1 else forest$pos_weight
  b0 <- if (is.null(forest$base_score_raw)) forest$base_score else forest$base_score_raw
  eta <- b0 + forest$lr * cbind(0, t(apply(vals, 1, cumsum)))[, seq_len(ncol(vals)), drop = FALSE]
  p <- sig(eta); h <- p * (1 - p)
  if (w != 1) h <- h * (1 + (w - 1) * sig(forest$base_score + forest$lr * rowSums(vals)))
  h
}
cover_weights <- cover_weights_w                      # used by tree_ipf2(); identical without a weight

# TreeIPF for a file trained with class weights (event_share must be known for the recalibration)
tree_ipf_cw <- function(forest, w, event_share, ...) {
  if (forest$mode == "bagged") { u <- undo_class_weight(forest, w, event_share); r <- tree_ipf2(u, ...); r$forest <- u; return(r) }
  find <- function(r, u) { eta <- qlogis(clamp(r$mu, 1e-9)); uniroot(function(a) sum(r$q * sig(eta - a)) - event_share, c(-15, 15))$root }
  u <- undo_class_weight(forest, w, event_share); seed <- .Random.seed
  r <- tree_ipf2(u, ...)
  if (forest$size_type == "cover") {                  # the shift enters the covers: once more with the better shift, same grid
    u <- undo_class_weight(forest, w, event_share, u$shift + find(r, u)); .Random.seed <<- seed; r <- tree_ipf2(u, ...)
  }
  a <- find(r, u); u <- undo_class_weight(forest, w, event_share, u$shift + a)
  pr <- project_box(u, r$Z, r$q, sig(qlogis(clamp(r$mu, 1e-9)) - a), r$grid, r$cuts)
  r[names(pr)] <- pr; r$mu <- sig(qlogis(clamp(r$mu, 1e-9)) - a); r$forest <- u; r
}

# ------------------------------------------------------------------------------
# 2. node shares without counts
# ------------------------------------------------------------------------------
# the value of a node is the (penalised) mean of its patients, so for a node P with children L, R
#   v_P (H_P + lambda) = v_L (H_L + lambda) + v_R (H_R + lambda),  H_P = H_L + H_R
# gives H_L from H_P and three values. Without lambda (forests, rpart) the shares need no root count.
shares_from_values <- function(tree, value_all, lambda = 0, root = 1) {
  H <- rep(NA_real_, length(tree$feat)); H[1] <- root
  for (r in which(tree$feat > 0L)) {                  # parents come before children in all formats used here
    L <- tree$left[r]; R <- tree$right[r]; d <- value_all[L] - value_all[R]
    H[L] <- if (abs(d) < 1e-14) NA_real_ else (value_all[r] * (H[r] + lambda) - value_all[L] * lambda - value_all[R] * (H[r] + lambda)) / d
    H[R] <- H[r] - H[L]
  }
  H
}
# root cover of a boosted tree from the gain of its first split and three node values
root_from_gain <- function(vP, vL, vR, gain, lambda) {
  A <- rbind(c(vL - vP, vR - vP), c(vL^2 - vP^2, vR^2 - vP^2)); b <- c(-vP * lambda, gain - vP^2 * lambda)
  ab <- tryCatch(solve(A, b), error = function(e) c(NA_real_, NA_real_)); sum(ab) - 2 * lambda
}

# ------------------------------------------------------------------------------
# 3. co-split mass
# ------------------------------------------------------------------------------
cosplit_matrix <- function(forest) {
  p <- length(forest$var_names); S <- matrix(0, p, p, dimnames = list(forest$var_names, forest$var_names))
  for (tr in forest$trees) {
    K <- length(tr$feat); on <- matrix(FALSE, K, p)
    for (r in seq_len(K)) if (tr$feat[r] > 0L) { f <- on[r, ]; f[tr$feat[r]] <- TRUE; on[tr$left[r], ] <- f; on[tr$right[r], ] <- f }
    lv <- which(tr$feat == 0L); a <- on[lv, , drop = FALSE] * 1
    S <- S + crossprod(a, a * (tr$size[lv] / tr$size[1]))
  }
  S / length(forest$trees)
}
