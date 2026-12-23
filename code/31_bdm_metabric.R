# ==============================================================================
# 31_bdm_metabric.R  --  gene-expression example: 16 genes in METABRIC breast tumours
# rules: rules/Rules of the later studies.md, section "Gene-expression example"
# data: cBioPortal web API, study brca_metabric (see data/metabric/), ODbL
#
# usage: Rscript 31_bdm_metabric.R prep | run [workers] | collect
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "23_bdm_studies.R")); me_file <- file.path(root_dir, "code", "31_bdm_metabric.R")
dm_dir <- file.path(root_dir, "data", "metabric"); panel <- file.path(dm_dir, "metabric_panel.csv"); rm_dir <- file.path(root_dir, "results", "reps", "bdm_metabric"); dir.create(rm_dir, recursive = TRUE, showWarnings = FALSE)
GENES <- c("MKI67", "AURKA", "BIRC5", "CCNB1", "MYBL2", "GRB7", "ERBB2", "ESR1", "PGR", "BCL2", "SCUBE2", "MMP11", "CTSV", "GSTM1", "CD68", "BAG1")

prep <- function() {
  js <- function(f) as.data.table(jsonlite::fromJSON(file.path(dm_dir, f))); g <- unlist(jsonlite::fromJSON(file.path(dm_dir, "genes.json")))
  e <- js("expression.json"); e[, gene := names(g)[match(entrezGeneId, g)]]; x <- dcast(e, patientId ~ gene, value.var = "value"); stopifnot(!anyDuplicated(e[, .(patientId, gene)]))
  m <- js("RFS_MONTHS.json")[, .(patientId, months = as.numeric(value))]; s <- js("RFS_STATUS.json")[, .(patientId, relapse = as.integer(sub(":.*", "", value)))]; er <- js("ER_STATUS.json")[, .(patientId, er = value)]
  d <- merge(merge(merge(x, m, by = "patientId", all.x = TRUE), s, by = "patientId", all.x = TRUE), er, by = "patientId", all.x = TRUE)
  flow <- list(expression = nrow(d), no_follow_up = d[is.na(months) | is.na(relapse), .N]); d <- d[!is.na(months) & !is.na(relapse)]
  H <- 60; cl <- function(H) d[, .(ev = sum(relapse == 1 & months <= H), free = sum(months > H))]; if (min(unlist(cl(H))) < 160) H <- 120
  flow$censored_early <- d[relapse == 0 & months <= H, .N]; d <- d[!(relapse == 0 & months <= H)]; d[, y := as.integer(relapse == 1 & months <= H)]
  flow$analysed <- nrow(d); flow$events <- sum(d$y); flow$horizon <- H; flow$missing_genes <- sum(is.na(d[, ..GENES])); flow$er_positive <- d[er == "Positive", .N]; flow$er_events <- d[er == "Positive", sum(y)]
  fwrite(d[, c("patientId", "y", "er", "months", "relapse", GENES), with = FALSE], panel); fwrite(as.data.table(flow), file.path(root_dir, "results", "bdm_metabric_flow.csv")); print(as.data.table(flow))
  C <- cor(as.matrix(d[, ..GENES])); cat("largest correlations:\n"); u <- which(upper.tri(C), arr.ind = TRUE); z <- data.table(a = GENES[u[, 1]], b = GENES[u[, 2]], r = C[u])[order(-abs(r))]; print(z[1:8]); cat("median |r|", round(median(abs(z$r)), 2), "\n")
}

one_file <- function(set, k) {
  f <- file.path(rm_dir, sprintf("%s_%03d.rds", set, k)); if (file.exists(f)) return(f)
  d <- fread(panel); if (set == "er") d <- d[er == "Positive"]
  X <- as.matrix(d[, ..GENES]); y <- d$y; gl <- ipd_glm(X, y, "binomial"); off <- if (set == "er") 500L else 0L
  set.seed(9300000L + off + k); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest
  set.seed(9310000L + off + k); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
  out <- list(); add <- function(m, e, s) out[[length(out) + 1L]] <<- data.table(set = set, file = k, method = m, term = names(gl$est), est = as.numeric(e), se = as.numeric(s))
  add("glm", gl$est, gl$se); add("TreeIPF", r$est, r$se); add("Ensemble on true X", fhat_on_true_x(fo, X, r$cuts), NA)
  cuts_for <- function(d2) relax_cuts(interior_cuts(d2$Z, d2$q, r$grid$sets, r$grid$var_type, 0.05), d2$Z, d2$q, r$routed_mass)
  a <- design_variant(fo, r, "marginal"); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, r$cuts); add("Marg-IPF", p$est, p$se)
  a <- table1_design(fo, r$grid, colMeans(X), apply(X, 2, sd), 5000L); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, cuts_for(a)); add("Table 1 design", p$est, p$se)
  a <- design_variant(fo, r, "uniform"); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, cuts_for(a)); add("Unif-rootn", p$est, p$se)
  full <- data.frame(var = colnames(X), lo = -Inf, hi = Inf, trimmed = FALSE); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, full, se_mode = "grid"); add("Naive-Unif", p$est, p$se)
  add("Recursion PD", recursion_pd_slopes(fo, r$grid$sets, r$grid$var_type), NA)
  set.seed(9320000L + off + k); bt <- boot_any(fo, r, xgb_refit("binomial", g$rounds, NA_real_), function(z) tree_ipf2(z, M = 2500L, region = "relax", refine = N_REFINE)$est, B_BOOT)
  few <- bt$n_term < 10; b <- bt$bias; b[few] <- 0; s <- pmax(bt$se, r$se); s[few] <- r$se[few]; add("TreeIPF + bootstrap", r$est - b, s)
  ec <- cor(X); up <- upper.tri(ec); cs <- co_split(fo)
  o <- list(coef = rbindlist(out), mom = data.table(set = set, file = k, term = colnames(X), mean = colMeans(X), rec_mean = r$moments$mean, sd = apply(X, 2, sd), rec_sd = r$moments$sd, n_splits = r$n_splits, routed = r$routed_mass, n_term = bt$n_term[-1]),
    cors = data.table(set = set, file = k, pair = outer(GENES, GENES, paste, sep = ":")[up], emp = ec[up], rec = r$moments$cor[up], cos = cs[up]),
    meta = data.table(set = set, file = k, n = nrow(X), events = sum(y), n_hat = fo$n_hat, rounds = g$rounds, w = r$w_alpha, w_strict = r$w_strict, dropped = sum(r$cuts$dropped), ess = r$ess, few = sum(few[-1])))
  saveRDS(o, paste0(f, ".part")); file.rename(paste0(f, ".part"), f); f
}
# share of training mass whose path splits on both predictors, averaged over trees
co_split <- function(fo) {
  p <- length(fo$var_names); S <- matrix(0, p, p)
  for (tr in fo$trees) { K <- length(tr$feat); on <- matrix(FALSE, K, p)
    for (i in seq_len(K)) if (tr$feat[i] > 0L) { fl <- on[i, ]; fl[tr$feat[i]] <- TRUE; on[tr$left[i], ] <- fl; on[tr$right[i], ] <- fl }
    lv <- which(tr$feat == 0L); O <- on[lv, , drop = FALSE] * 1; S <- S + crossprod(O, O * (tr$size[lv] / tr$size[1])) }
  S / length(fo$trees)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  if (a[1] == "prep") prep()
  if (a[1] == "run") {
    jobs <- c(lapply(1:50, function(k) list("all", k)), lapply(1:20, function(k) list("er", k))); jobs <- Filter(function(j) !file.exists(file.path(rm_dir, sprintf("%s_%03d.rds", j[[1]], j[[2]]))), jobs)
    if (length(a) > 2) jobs <- jobs[seq_len(min(length(jobs), as.integer(a[3])))]
    cl <- makeCluster(as.integer(a[2])); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL }); r <- parLapplyLB(cl, jobs, function(j) tryCatch(one_file(j[[1]], j[[2]]), error = function(e) paste("ERROR", conditionMessage(e))), chunk.size = 1); stopCluster(cl)
    cat("files:", length(r), " errors:", sum(grepl("^ERROR", unlist(r))), "\n"); print(unique(grep("^ERROR", unlist(r), value = TRUE)))
  }
  if (a[1] == "collect") {
    R <- lapply(list.files(rm_dir, "\\.rds$", full.names = TRUE), readRDS); for (z in c("coef", "mom", "cors", "meta")) fwrite(rbindlist(lapply(R, `[[`, z)), file.path(root_dir, "results", sprintf("bdm_metabric_%s.csv", z)))
    cf <- rbindlist(lapply(R, `[[`, "coef"))[term != "(Intercept)"]; mo <- rbindlist(lapply(R, `[[`, "mom")); sdv <- unique(mo[, .(set, term, sd)]); g <- cf[method == "glm", .(set, file, term, g = est, gs = se)]
    d <- merge(merge(cf[method != "glm"], g, by = c("set", "file", "term")), sdv, by = c("set", "term")); ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }
    s <- d[!is.na(est), .(ccc = ccc(est * sd, g * sd), sign = sum(sign(est) == sign(g)), z = median(abs(est - g) / gs), inside = if (all(is.na(se))) NA_real_ else as.numeric(sum(!is.na(se) & abs(est - g) < qnorm(0.975) * se)), sr = median(se / gs), k = .N), by = .(set, method, file)]
    s <- s[, .(files = .N, ccc = median(ccc), sign = median(sign), z = median(z), inside = median(inside), se_ratio = median(sr), estimated = median(k)), by = .(set, method)]; fwrite(s, file.path(root_dir, "results", "bdm_metabric_methods.csv")); options(width = 160); print(s[order(set, -ccc)])
    cc <- rbindlist(lapply(R, `[[`, "cors")); print(cc[, .(r = cor(emp, rec), mae = mean(abs(emp - rec))), by = .(set, file)][, .(r = median(r), mae = median(mae)), by = set]); me <- rbindlist(lapply(R, `[[`, "meta")); print(me[, lapply(.SD, median), by = set, .SDcols = c("n", "events", "n_hat", "rounds", "w", "w_strict", "dropped", "ess", "few")]); print(me[, .(n_hat_min = min(n_hat), n_hat_max = max(n_hat)), by = set])
  }
}
