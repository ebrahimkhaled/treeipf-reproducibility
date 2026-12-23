# ==============================================================================
# 26_bdm_summaries.R  --  one summary file per new study (results/bdm_*.csv)
# usage: Rscript 26_bdm_summaries.R [study,...]     default: every study with files
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
res <- file.path(root_dir, "results")
a <- commandArgs(trailingOnly = TRUE)
studies <- if (length(a)) strsplit(a[1], ",")[[1]] else c("rivals", "missing", "hard", "margboot", "tableboot", "many", "libs")

load_study <- function(s) {
  f <- list.files(file.path(res, "reps", paste0("bdm_", s)), pattern = "\\.rds$", full.names = TRUE)
  r <- lapply(f, readRDS); bad <- !vapply(r, is.data.table, TRUE)
  cat(sprintf("%s: %d files, %d failed\n", s, length(f), sum(bad)))
  if (any(bad)) print(unique(vapply(r[bad], function(x) as.character(x$error), "")))
  rbindlist(r[!bad], fill = TRUE)
}
# never split = not covered and not rejected, as in the paper
perf <- function(d, by) d[, {
  ok <- !is.na(est); e <- est[ok]; tg <- target[1]; s <- se[ok]
  has_se <- any(!is.na(s)); R <- .N
  cov <- if (has_se) ifelse(is.na(est) | is.na(se), FALSE, abs(est - target) <= qnorm(0.975) * se) else NA
  rej <- if (has_se) ifelse(is.na(est) | is.na(se), FALSE, abs(est) > qnorm(0.975) * se) else NA
  .(R = R, target = tg, mean_est = mean(e), bias = mean(e) - tg, rel_bias = if (tg != 0) mean(e) / tg - 1 else NA_real_,
    sd = sd(e), mean_se = if (has_se) mean(s, na.rm = TRUE) else NA_real_, se_sd = if (has_se) mean(s, na.rm = TRUE) / sd(e) else NA_real_,
    rmse = sqrt(mean((e - tg)^2)), coverage = if (has_se) mean(cov) else NA_real_, reject = if (has_se) mean(rej) else NA_real_,
    unsplit = mean(!ok), mcse_bias = sd(e) / sqrt(sum(ok)), mcse_cov = if (has_se) sqrt(mean(cov) * (1 - mean(cov)) / R) else NA_real_)
}, by = by]

for (s in studies) {
  if (!dir.exists(file.path(res, "reps", paste0("bdm_", s)))) next
  d <- load_study(s)
  if (s == "many") {
    d[fallback == TRUE, w := w_strict]          # a fit that used the full grid is stored with mass 1
    # error of the rebuilt means over the predictors that were split: take the never-split ones out again
    source(file.path(root_dir, "code", "23_bdm_studies.R")); a <- unique(d[method == "TreeIPF", .(family, p, rep, seed = NA_integer_)]); td <- tasks_bdm("many")
    a[, seed := td[a, on = c("family", "p", "rep"), x.seed]]
    fix <- a[, { set.seed(seed); X <- draw_many(1500L, 0.4, p); e0 <- abs(colMeans(X)) / apply(X, 2, sd); .(term = colnames(X), e0 = e0) }, by = .(family, p, rep)]
    ns <- merge(d[method == "TreeIPF" & term != "(Intercept)", .(family, p, rep, term, n_splits)], fix, by = c("family", "p", "rep", "term"))
    ns <- ns[, .(k = sum(n_splits > 0), e = sum(e0[n_splits == 0])), by = .(family, p, rep)]
    d <- merge(d, ns, by = c("family", "p", "rep"), all.x = TRUE); d[, mean_err := (p * mean_err - e) / k]
    d[, group := ifelse(term %in% paste0("X", 1:4), term, ifelse(target == 0 & term != "(Intercept)", "null", ifelse(term == "(Intercept)", "intercept", "weak")))]
    fwrite(perf(d[group %in% paste0("X", 1:4)], c("family", "p", "method", "term")), file.path(res, "bdm_many_performance.csv"))
    # null predictors: average over all of them within a cohort, then over cohorts
    n1 <- d[group == "null", .(rej = mean(ifelse(is.na(est) | is.na(se), FALSE, abs(est) > qnorm(0.975) * se)), unsplit = mean(is.na(est)), any_se = any(!is.na(se))), by = .(family, p, method, rep)]
    fwrite(n1[, .(R = .N, type1 = if (any(any_se)) mean(rej) else NA_real_, mcse = if (any(any_se)) sd(rej) / sqrt(.N) else NA_real_, unsplit = mean(unsplit)), by = .(family, p, method)], file.path(res, "bdm_many_null.csv"))
    i1 <- d[term == "X1" & !is.na(w), .(R = .N, w = median(w), w_strict = median(w_strict), w_true = median(w_true), w_true_low = mean(w_true < 0.01), ess = median(ess), ess_in = median(ess_in), fallback = mean(fallback),
             relaxed = mean(n_dropped > 0), dropped = mean(n_dropped), rho12 = mean(rho12), mean_err = mean(mean_err), cor_all = mean(cor_all, na.rm = TRUE), n_hat = mean(n_hat), n_hat_sd = sd(n_hat), rounds = mean(rounds), kl = mean(kl), miss = mean(miss)), by = .(family, p, method)]
    fwrite(i1, file.path(res, "bdm_many_info.csv"))
  } else {
    by <- intersect(c("family", "setting", "n", "rho", "method", "term"), names(d))
    fwrite(perf(d[term != "(Intercept)"], by), file.path(res, sprintf("bdm_%s_performance.csv", s)))
    inf <- intersect(c("n_hat", "rho12", "rho12_box", "sigma2", "rounds", "mean_err", "w", "B"), names(d))
    i1 <- if (length(inf)) d[term == "X1" & rowSums(!is.na(d[, ..inf])) > 0] else d[0]
    if (nrow(i1)) fwrite(i1[, c(list(R = .N), setNames(lapply(.SD, mean, na.rm = TRUE), paste0(inf, "_mean")), setNames(lapply(.SD, sd, na.rm = TRUE), paste0(inf, "_sd"))), by = setdiff(by, "term"), .SDcols = inf], file.path(res, sprintf("bdm_%s_info.csv", s)))
  }
}
