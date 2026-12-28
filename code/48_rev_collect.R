# ==============================================================================
# 48_rev_collect.R  --  summaries of the bootstrap correction with two rounds
#
# Reads the replicates of 44_rev_studies.R and 46_rev_real.R and writes the summary files
# from which the tables and figures are made. The files of the first version (one round) are
# kept in results/one_round/. In the summary files the method name "TreeIPF + bootstrap" now
# means two rounds; "TreeIPF + bootstrap, one round" is the first version.
#
# usage: Rscript 48_rev_collect.R <part[,part]>
#   S6 hard libs many marg leak weights default markov wrong metabric physio ist coef ties
# ==============================================================================
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
root_dir <- Sys.getenv("TREEIPF_ROOT", "."); res <- file.path(root_dir, "results"); one <- file.path(res, "one_round"); dir.create(one, showWarnings = FALSE)
z95 <- qnorm(0.975); B_MIN <- 10L

keep_old <- function(f) if (file.exists(file.path(res, f)) && !file.exists(file.path(one, f))) file.copy(file.path(res, f), file.path(one, f))
load_rev <- function(s) {
  f <- list.files(file.path(res, "reps", paste0("rev_", s)), "\\.rds$", full.names = TRUE); r <- lapply(f, readRDS); ok <- vapply(r, is.data.table, TRUE)
  cat(sprintf("%s: %d files, %d failed\n", s, length(f), sum(!ok))); if (any(!ok)) print(unique(vapply(r[!ok], function(x) substr(x$error, 1, 120), "")))
  rbindlist(r[ok], fill = TRUE)
}
# corrected estimate and SE after two rounds. est0: the estimate that the refits were compared with
# (first grid), est: the reported estimate (average over grids where there are several)
correct2 <- function(d, est = d$est, se = d$se) {
  k2 <- if (is.null(d$k2)) 30 else d$k2; sh1 <- d$theta1 - d$est; few <- is.na(d$m2) | k2 < B_MIN
  sh2 <- ifelse(few, sh1, sh1 + d$est - d$m2); e2 <- est + sh2; f <- pmin(pmax(abs(e2 / est), 1), 2); s <- ifelse(few | is.na(d$s2), ifelse(is.na(d$s1), 0, d$s1), d$s2)
  e1 <- est + sh1
  data.table(est1 = e1, se1 = pmax(se, ifelse(is.na(d$s1), 0, d$s1)), est2 = e2, se2 = pmax(se, s) * f)
}
# never split = not covered and not rejected, as in the paper
perf <- function(d, by) d[, {
  ok <- !is.na(est); e <- est[ok]; tg <- target[1]; s <- se[ok]; has <- any(!is.na(s)); R <- .N
  cov <- if (has) ifelse(is.na(est) | is.na(se), FALSE, abs(est - target) <= z95 * se) else NA
  rej <- if (has) ifelse(is.na(est) | is.na(se), FALSE, abs(est) > z95 * se) else NA
  .(R = R, target = tg, mean_est = mean(e), bias = mean(e) - tg, rel_bias = if (tg != 0) mean(e) / tg - 1 else NA_real_, sd = sd(e),
    mean_se = if (has) mean(s, na.rm = TRUE) else NA_real_, se_sd = if (has) mean(s, na.rm = TRUE) / sd(e) else NA_real_, rmse = sqrt(mean((e - tg)^2)),
    coverage = if (has) mean(cov) else NA_real_, reject = if (has) mean(rej) else NA_real_, unsplit = mean(!ok), mcse_bias = sd(e) / sqrt(sum(ok)), mcse_cov = if (has) sqrt(mean(cov) * (1 - mean(cov)) / R) else NA_real_) }, by = by]
long <- function(d, base = "TreeIPF", more = NULL) {
  o <- correct2(d); id <- d[, setdiff(names(d), c("est", "se", "bias1", "s1", "theta1", "m2", "s2", "k2")), with = FALSE]
  L <- list(cbind(id, method = base, est = d$est, se = d$se), cbind(id, method = paste(base, "+ bootstrap, one round"), est = o$est1, se = o$se1), cbind(id, method = paste(base, "+ bootstrap"), est = o$est2, se = o$se2))
  for (m in names(more)) L[[length(L) + 1L]] <- cbind(id, method = m, est = d[[more[[m]][1]]], se = d[[more[[m]][2]]])
  rbindlist(L, fill = TRUE)
}
headline <- function(p, tag, eff = paste0("X", 1:4)) {
  a <- p[term %in% eff]; r <- merge(a, a[method == "TreeIPF", .(k = seq_len(.N), family, setting, n, rho, term, r0 = rmse)], by = intersect(c("family", "setting", "n", "rho", "p", "term"), names(a)), all.x = TRUE)
  print(r[, .(cells = .N, med_cov = round(median(coverage), 3), low = round(min(coverage), 2), below90 = sum(coverage < 0.9), med_bias = round(100 * median(rel_bias), 1), med_absb = round(100 * median(abs(rel_bias)), 1), rmse_ratio = round(median(rmse / r0), 2), worse = sum(rmse > r0), se_sd = round(median(se_sd), 2)), by = method])
  if (any(p$term == "X5")) print(p[term == "X5", .(typeI_low = round(min(reject), 3), typeI_high = round(max(reject), 3), rmse = round(median(rmse), 3)), by = method])
}

parts <- strsplit(c(commandArgs(TRUE), "S6")[1], ",")[[1]]
if (any(c("S6", "hard") %in% parts)) {
  d <- load_rev("round2")[term != "(Intercept)"]; d[, src := ifelse(setting == "rare" | rho > 0.8, "hard", "S6")]
  if ("S6" %in% parts) {
    keep_old("sim_S6_bootstrap.csv"); x <- d[src == "S6"]; o <- correct2(x); x <- cbind(x, o); old <- fread(file.path(one, "sim_S6_bootstrap.csv"))
    cv <- function(e, s, t) { a <- abs(e - t) <= 1.96 * s; a[is.na(a)] <- FALSE; mean(a) }
    s <- x[, .(R = .N, bias = mean(est - target), bias_bc = mean(est2 - target, na.rm = TRUE), emp_sd = sd(est), emp_sd_bc = sd(est2, na.rm = TRUE), mean_se_model = mean(se), mean_se_boot = mean(s2, na.rm = TRUE), mean_se_bc = mean(se2, na.rm = TRUE),
                 rmse = sqrt(mean((est - target)^2)), rmse_bc = sqrt(mean((est2 - target)^2, na.rm = TRUE)), cov_model = cv(est, se, target), cov_bc = cv(est2, se2, target), reject_bc = mean(abs(est2) > 1.96 * se2, na.rm = TRUE),
                 bias_bc1 = mean(est1 - target, na.rm = TRUE), rmse_bc1 = sqrt(mean((est1 - target)^2, na.rm = TRUE)), cov_bc1 = cv(est1, se1, target), rmse_full = sqrt(mean((full - target)^2)), cov_full = cv(full, full_se, target)), by = .(family, scenario = setting, n, rho, term)]
    s[, mcse_cov_bc := sqrt(cov_bc * (1 - cov_bc) / R)]; s <- merge(s, old[, .(family, scenario, n, rho, term, cov_boot, cov_basic, n_ok, old_bc = cov_bc)], by = c("family", "scenario", "n", "rho", "term")); stopifnot(max(abs(s$old_bc - s$cov_bc1)) < 0.011); s[, old_bc := NULL]
    fwrite(s, file.path(res, "sim_S6_bootstrap.csv")); L <- long(d[src == "S6"], more = list("Full data inside" = c("full", "full_se"))); p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "rev_S6_performance.csv")); cat("\nStudy 6, ten settings\n"); headline(p)
  }
  if ("hard" %in% parts) { keep_old("bdm_hard_performance.csv"); L <- long(d[src == "hard"], more = list("Full data inside" = c("full", "full_se"))); L[, setting := ifelse(setting == "rare", "rare", "rho09")]; p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "bdm_hard_performance.csv")); for (s in c("rare", "rho09")) { cat("\n", s, "\n"); headline(p[setting == s]) }; print(p[setting == "rho09" & term %in% c("X1", "X2") & method != "Full data inside", .(low = min(coverage), high = max(coverage), bias = round(100 * median(rel_bias))), by = method]) }
}
if ("libs" %in% parts) { keep_old("bdm_libs_performance.csv"); L <- long(load_rev("libs2")[term != "(Intercept)"]); p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "bdm_libs_performance.csv")); cat("\nStudy 7\n"); headline(p) }
if ("marg" %in% parts) {
  d <- load_rev("marg2")[term != "(Intercept)"]
  for (m in c("marginal", "table")) { f <- c(marginal = "bdm_margboot_performance.csv", table = "bdm_tableboot_performance.csv")[[m]]; keep_old(f); b <- c(marginal = "Marg-IPF", table = "Table 1 design")[[m]]; L <- long(d[setting == m], base = b); L[, setting := "linear"]
    p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, f)); print(p[term %in% c("X1", "X2"), .(low = min(coverage), high = max(coverage), med = median(coverage)), by = method]) }
}
if ("many" %in% parts) {
  keep_old("bdm_many_performance.csv"); keep_old("bdm_many_null.csv"); L <- long(load_rev("many2")[term != "(Intercept)"])[method != "TreeIPF"]
  L[, group := ifelse(term %in% paste0("X", 1:4), term, ifelse(target == 0, "null", "weak"))]; old <- fread(file.path(one, "bdm_many_performance.csv"))[method != "TreeIPF + bootstrap"]
  p <- perf(L[group %in% paste0("X", 1:4)], c("family", "p", "method", "term")); fwrite(rbind(old, p, fill = TRUE), file.path(res, "bdm_many_performance.csv"))
  n1 <- L[group == "null", .(rej = mean(ifelse(is.na(est) | is.na(se), FALSE, abs(est) > z95 * se)), unsplit = mean(is.na(est))), by = .(family, p, method, rep)]
  n2 <- n1[, .(R = .N, type1 = mean(rej), mcse = sd(rej) / sqrt(.N), unsplit = mean(unsplit)), by = .(family, p, method)]; fwrite(rbind(fread(file.path(one, "bdm_many_null.csv"))[method != "TreeIPF + bootstrap"], n2, fill = TRUE), file.path(res, "bdm_many_null.csv"))
  cat("\nStudy 9\n"); print(p[, .(med = median(coverage), low = min(coverage), bias = round(100 * median(rel_bias), 1)), by = .(family, p, method)][order(family, p)]); print(p[, .(med = median(coverage), low = min(coverage)), by = method]); print(n2)
  # null predictors: RMSE after the correction
  nr <- load_rev("many2")[term != "(Intercept)" & target == 0]; o <- correct2(nr); nr <- cbind(nr, o); w <- nr[, .(r0 = sqrt(mean(est^2, na.rm = TRUE)), r1 = sqrt(mean(est1^2, na.rm = TRUE)), r2 = sqrt(mean(est2^2, na.rm = TRUE))), by = .(family, p, term)]; print(w[, .(one = round(median(r1 / r0), 2), two = round(median(r2 / r0), 2), up = sum(r2 > r0), of = .N), by = .(family, p)])
}
if ("leak" %in% parts) {
  d <- load_rev("leak")[term != "(Intercept)"]; L <- long(d, more = list("Full data inside" = c("full", "full_se"))); p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "rev_leak_performance.csv")); cat("\nnull predictor correlated with X1\n"); headline(p); print(p[term == "X5", .(family, n, method, bias = round(bias, 3), sd = round(sd, 3), se_sd = round(se_sd, 2), reject)])
}
if ("weights" %in% parts) {
  d <- load_rev("weights")[term != "(Intercept)"]; L <- long(d, more = list("TreeIPF, weights ignored" = c("est_asis", "se_asis"), "Oracle" = c("full", "full_se"))); p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "rev_weights_performance.csv"))
  i <- d[term == "X1", .(R = .N, n_asis = mean(n_asis), n_asis_sd = sd(n_asis), n_hat = mean(n_hat), n_hat_sd = sd(n_hat), events = mean(events), risk_asis = mean(risk_asis), risk = mean(risk), shift = mean(shift), log_w = mean(log(weight)), rounds = mean(rounds), weight = mean(weight)), by = setting]; fwrite(i, file.path(res, "rev_weights_info.csv")); print(i)
  for (s in unique(p$setting)) { cat("\n", s, "\n"); headline(p[setting == s]) }
}
if ("default" %in% parts) {
  d <- load_rev("default")[term != "(Intercept)"]; L <- long(d); L <- rbind(L, cbind(d[, .(family, setting, n, rho, p, rep, term, target)], method = "Ensemble on true X", est = d$on_true_x, se = NA_real_), fill = TRUE); p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(res, "rev_default_performance.csv"))
  i <- d[term == "X1", .(R = .N, n_hat = mean(n_hat), n_hat_sd = sd(n_hat), rho12 = mean(rho12), w = mean(w), miss = mean(miss), leaves = mean(leaves)), by = .(family, setting)]; fwrite(i, file.path(res, "rev_default_info.csv")); print(i); cat("\ndefault settings\n"); headline(p[method != "Ensemble on true X"])
  print(p[term %in% paste0("X", 1:4), .(bias = round(100 * median(rel_bias), 1), cov = median(coverage), low = min(coverage)), by = .(family, setting, method)][order(setting, family)])
}
if ("markov" %in% parts) { d <- load_rev("markov"); i <- d[, .(R = .N, cosplit = mean(cosplit), true = mean(true), rebuilt = mean(rebuilt), sd = sd(rebuilt), true12 = mean(true12), rebuilt12 = mean(rebuilt12)), by = share][order(share)]; fwrite(i, file.path(res, "rev_markov.csv")); print(i) }

# Study 8, second part: the bootstrap with wrong training settings. X5 has no effect, so it gets rejection rates only
if ("wrong" %in% parts) {
  keep_old("sim_S8_wrong_hyper.csv"); d <- load_rev("wrong2")[term != "(Intercept)"]; d <- cbind(d, correct2(d))
  cv <- function(e, s, t) { a <- abs(e - t) <= 1.96 * s; a[is.na(a)] <- FALSE; mean(a) }; rj <- function(e, s) { a <- abs(e) > 1.96 * s; a[is.na(a)] <- FALSE; mean(a) }
  rb <- function(e, t) if (t[1] != 0) mean(e - t, na.rm = TRUE) / t[1] else NA_real_
  s <- d[, .(R = .N, rel_bias = rb(est, target), rel_bias_bc1 = rb(est1, target), rel_bias_bc = rb(est2, target), cov_model = cv(est, se, target), cov_bc1 = cv(est1, se1, target), cov_bc = cv(est2, se2, target),
             reject = rj(est, se), reject_bc = rj(est2, se2), sd_bc = sd(est2), se_sd_bc = mean(se2) / sd(est2)), by = .(arm = setting, term)]
  s <- s[order(match(arm, c("correct", "tau1", "lambda0", "halfB")), term)]; fwrite(s, file.path(res, "sim_S8_wrong_hyper.csv")); print(s)
  print(s[term != "X5", .(bias_low = min(rel_bias_bc), bias_high = max(rel_bias_bc), cov_low = min(cov_bc), cov_med = median(cov_bc)), by = arm])
}

# ---- real data -------------------------------------------------------------------------------
load_real <- function(p) { f <- list.files(file.path(res, "reps", "rev_real"), sprintf("^%s_[0-9]+\\.rds$", p), full.names = TRUE); r <- lapply(f, readRDS); ok <- vapply(r, is.data.table, TRUE); cat(p, ":", length(f), "files,", sum(!ok), "failed\n"); if (any(!ok)) print(unique(vapply(r[!ok], function(x) x$error, ""))); rbindlist(r[ok], fill = TRUE) }
ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }
# replaces the rows of the corrected estimate in a file of coefficients
swap_rows <- function(file, key, new) {
  keep_old(file); a <- fread(file.path(one, file)); a <- a[method != "TreeIPF + bootstrap, one round"]; b1 <- a[method == "TreeIPF + bootstrap"][, method := "TreeIPF + bootstrap, one round"]
  i <- merge(a[method == "TreeIPF + bootstrap"][, ord := .I], new, by = c(key, "term"), all.x = TRUE); i <- i[order(ord)]; cat("rows replaced:", sum(!is.na(i$est2)), "of", nrow(i), " one round, largest difference to the stored file:", signif(max(abs(i$est - i$est1), na.rm = TRUE), 2), "\n")
  i[!is.na(est2), `:=`(est = est2, se = se2)]; i <- i[, names(a), with = FALSE]; o <- rbind(a[method != "TreeIPF + bootstrap"], i, b1); fwrite(o, file.path(res, file)); o
}
if ("metabric" %in% parts) {
  d <- load_real("metabric"); d <- cbind(d, correct2(d)); cf <- swap_rows("bdm_metabric_coef.csv", c("set", "file"), d[, .(set, file, term, est1, est2, se2)])[term != "(Intercept)"]
  mo <- fread(file.path(res, "bdm_metabric_mom.csv")); sdv <- unique(mo[, .(set, term, sd)]); g <- cf[method == "glm", .(set, file, term, g = est, gs = se)]; q <- merge(merge(cf[method != "glm"], g, by = c("set", "file", "term")), sdv, by = c("set", "term"))
  s <- q[!is.na(est), .(ccc = ccc(est * sd, g * sd), sign = sum(sign(est) == sign(g)), z = median(abs(est - g) / gs), inside = if (all(is.na(se))) NA_real_ else as.numeric(sum(!is.na(se) & abs(est - g) < z95 * se)), sr = median(se / gs), k = .N), by = .(set, method, file)]
  s <- s[, .(files = .N, ccc = median(ccc), sign = median(sign), z = median(z), inside = median(inside), se_ratio = median(sr), estimated = median(k)), by = .(set, method)]; keep_old("bdm_metabric_methods.csv"); fwrite(s, file.path(res, "bdm_metabric_methods.csv")); print(s[order(set, -ccc)])
}
if ("physio" %in% parts) {
  d <- load_real("physio"); d <- cbind(d, correct2(d, est = d$est10, se = d$se10)); cf <- swap_rows("bdm_physio_coef.csv", "seed", d[, .(seed = k, term, est1, est2, se2)])[file == "xgb" & term != "(Intercept)"]
  sdv <- unique(fread(file.path(res, "clinical_audit_moments.csv"))[cohort == "PhysioNet" & seed == 1, .(term, f = ifelse(var_type == "binary", 1, emp_sd))]); g <- cf[method == "glm", .(seed, term, g = est, gs = se)]; q <- merge(merge(cf[method != "glm"], g, by = c("seed", "term")), sdv, by = "term")
  s <- q[!is.na(est), .(ccc = ccc(est * f, g * f), z = median(abs(est - g) / gs), inside = as.numeric(sum(!is.na(se) & abs(est - g) < z95 * se)), sr = median(se / gs), sg = sum(sign(est) == sign(g))), by = .(method, seed)][, .(files = .N, ccc = median(ccc), z = median(z), inside = median(inside), se_ratio = median(sr), sign = as.numeric(median(sg))), by = method]; print(s[order(-ccc)])
}
if ("ist" %in% parts) {
  source(file.path(root_dir, "code", "24_bdm_real_data.R")); root_dir <- Sys.getenv("TREEIPF_ROOT"); res <- file.path(root_dir, "results"); one <- file.path(res, "one_round")
  put <- function(file, part) { keep_old(file); ce <- fread(file.path(one, file)); d <- load_real(part); d <- cbind(d, correct2(d)); i <- merge(ce[, ord := .I], d[, .(rank_id = k, term, est1, est2, se2)], by = c("rank_id", "term"), all.x = TRUE)[order(ord)]
    cat(part, "one round, largest difference to the stored correction:", signif(max(abs(i$ipf_est - i$boot_bias - i$est1), na.rm = TRUE), 2), "\n"); i[!is.na(est2), `:=`(boot_bias1 = boot_bias, boot_se1 = boot_se, boot_bias = ipf_est - est2, boot_se = se2)]; i[, c("ord", "est1", "est2", "se2") := NULL]; if ("n_term" %in% names(i)) i[!is.na(boot_bias1), n_term := 30L]; setcolorder(i, intersect(names(ce), names(i))); fwrite(i, file.path(res, file)); i }
  a <- put("ist_country_estimates.csv", "istown"); keep_old("ist_meta_analysis.csv"); m <- meta_all(a); fwrite(m, file.path(res, "ist_meta_analysis.csv")); b <- put("bdm_ist_xgb_countries.csv", "istxgb"); keep_old("bdm_ist_xgb_meta.csv"); x <- ist_pool(b); fwrite(x, file.path(res, "bdm_ist_xgb_meta.csv"))
  z <- rbind(m, x, fill = TRUE); w <- dcast(z[strategy %in% c("Gold: GLM in all 12", "All 12 from ensembles: TreeIPF", "All 12 from ensembles: TreeIPF + bootstrap", "XGBoost files: TreeIPF", "XGBoost files: TreeIPF + bootstrap")][!duplicated(paste(term, strategy))], term ~ strategy, value.var = c("pooled", "lb", "ub"))
  g <- w[["pooled_Gold: GLM in all 12"]]; for (s in c("All 12 from ensembles: TreeIPF", "All 12 from ensembles: TreeIPF + bootstrap", "XGBoost files: TreeIPF", "XGBoost files: TreeIPF + bootstrap")) { p <- w[[paste0("pooled_", s)]]
    print(data.table(strategy = s, term = w$term, OR_full = round(exp(g), 2), OR = round(exp(p), 2), OR_dif_pct = round(100 * (exp(p - g) - 1), 1), logodds_pct = round(100 * (p / g - 1), 1), inside = g > w[[paste0("lb_", s)]] & g < w[[paste0("ub_", s)]])) }
}
if ("coef" %in% parts) {
  lu <- load_real("lung"); lu <- cbind(lu, correct2(lu, est = lu$est10, se = lu$se10)); f <- "bdm_public_coef_lung.csv"; keep_old(f); a <- fread(file.path(one, f)); i <- match(a$term, lu$term); a[, `:=`(est_bc1 = est_bc, se_bc1 = se_bc, est_bc = lu$est2[i], se_bc = lu$se2[i])]; fwrite(a, file.path(res, f))
  show <- function(a, bin, tag) { z <- a[-1]; z[, u := ifelse(term %in% bin, 1, sd)]; for (v in list(c("est", "se"), c("est_bc1", "se_bc1"), c("est_bc", "se_bc"))) { e <- z[[v[1]]]; s <- z[[v[2]]]; cat(sprintf("%s %-8s concordance %.3f, signs %d of %d, inside %d\n", tag, v[1], ccc(e * z$u, z$glm * z$u), sum(sign(e) == sign(z$glm)), nrow(z), sum(abs(e - z$glm) < 1.96 * s))) } }
  vt <- readRDS(file.path(res, "reps", "bdm_public", "lung.rds"))$forest; ss <- function(fo) { s <- split(unlist(lapply(fo$trees, function(t) t$thr[t$feat > 0])), factor(unlist(lapply(fo$trees, function(t) t$feat[t$feat > 0])), seq_along(fo$var_names))); fo$var_names[vapply(s, function(v) length(unique(v)) == 1L && abs(abs(v[1] - 0.75) - 0.25) < 1e-5, TRUE)] }
  show(a, ss(vt), "lung")
  di <- load_real("diabetes"); s <- di[, .(est = est[1], theta1 = est[1] - bias1[1], bias1 = bias1[1], s1 = s1[1], m2 = mean(second, na.rm = TRUE), s2 = sd(second, na.rm = TRUE), k2 = sum(!is.na(second)), tied = mean(tied, na.rm = TRUE), jit = mean(jittered, na.rm = TRUE), sj = sd(jittered, na.rm = TRUE)), by = term]
  f <- "bdm_public_coef_diabetes.csv"; keep_old(f); b <- fread(file.path(one, f)); i <- match(b$term, s$term); s <- s[i]; o <- correct2(s, est = b$est, se = b$se); b[, `:=`(est_bc1 = est_bc, se_bc1 = se_bc, est_bc = o$est2, se_bc = o$se2)]; fwrite(b, file.path(res, f)); show(b, ss(readRDS(file.path(res, "reps", "bdm_public", "diabetes_cn.rds"))$forest), "diabetes")
  cat("diabetes, ties: change of the first-round mean in units of its Monte Carlo SE:", round((s$jit - s$tied) / sqrt((s$s1^2 + s$sj^2) / 30), 1)[-1], "\n in units of the SE of the corrected estimate, median and largest:", round(c(median(abs((s$jit - s$tied) / o$se2)[-1]), max(abs((s$jit - s$tied) / o$se2)[-1])), 2), "\n")
}
if ("ties" %in% parts) { d <- load_real("ties")[term != "(Intercept)"]; d[, z := (moved - tied) / pmax(se, s_tied)]; print(d[, .(R = .N, mean = round(mean(z), 3), se = round(sd(z) / sqrt(.N), 3), sd_ratio = round(mean(s_moved) / mean(s_tied), 2)), by = .(family, rho, term)]); s <- d[, .(m = mean(z), v = var(z) / .N), by = .(family, rho, term)]; cat("mean change over cells", round(mean(s$m), 3), " largest", round(max(abs(s$m)), 2), " chi-squared", round(sum(s$m^2 / s$v), 1), "on", nrow(s), "\n"); fwrite(s, file.path(res, "rev_ties.csv")) }
