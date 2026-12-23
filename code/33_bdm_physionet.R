# ==============================================================================
# 33_bdm_physionet.R  --  PhysioNet read with the settings that the paper recommends
# rules: rules/Rules of the later studies.md, "Additions after the review"
#
#   own      the 50 ensembles of the clinical audit (own boosting code, same seeds)
#   xgb      50 XGBoost files, with the bootstrap (30 refits)
#            both: ten refined grids (M = 5,000, three refinements, relaxation rule), averaged
#   collect  tables of all runs -> results/bdm_physio_*.csv
#
# usage: Rscript 33_bdm_physionet.R own|xgb|collect [workers] [first] [last]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "24_bdm_real_data.R")); me_file <- file.path(root_dir, "code", "33_bdm_physionet.R")
rep33 <- file.path(root_dir, "results", "reps", "bdm_physionet"); dir.create(rep33, recursive = TRUE, showWarnings = FALSE)
K_GRIDS <- 10L

# ten grids for one file: every method that uses the rebuilt distribution, averaged over the same grids
read_ten <- function(fo, X, gl, effects = FALSE) {
  tn <- names(gl$est); me <- c("TreeIPF", "Marg-IPF", "Table 1 design", "Unif-rootn", "Naive-Unif", "Ensemble on true X", if (effects) c("PD", "ALE"))
  E <- S <- lapply(setNames(me, me), function(m) matrix(NA_real_, length(tn), K_GRIDS, dimnames = list(tn, NULL)))
  full <- data.frame(var = colnames(X), lo = -Inf, hi = Inf, trimmed = FALSE); m0 <- colMeans(X); s0 <- apply(X, 2, sd); mm <- ms <- NULL; cc <- 0; mt <- NULL
  for (k in seq_len(K_GRIDS)) {
    r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); if (k == 1L) r1 <- r
    put <- function(m, est, se = NA_real_) { E[[m]][, k] <<- as.numeric(est); S[[m]][, k] <<- as.numeric(se) }
    own_cuts <- function(d) relax_cuts(interior_cuts(d$Z, d$q, r$grid$sets, r$grid$var_type, 0.05), d$Z, d$q, r$routed_mass)
    put("TreeIPF", r$est, r$se); put("Ensemble on true X", fhat_on_true_x(fo, X, r$cuts))
    a <- design_variant(fo, r, "marginal"); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, r$cuts); put("Marg-IPF", p$est, p$se)
    a <- table1_design(fo, r$grid, m0, s0, 5000L); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, own_cuts(a)); put("Table 1 design", p$est, p$se)
    a <- design_variant(fo, r, "uniform"); p <- project_box(fo, a$Z, a$q, a$mu, r$grid, own_cuts(a)); put("Unif-rootn", p$est, p$se)
    p <- project_box(fo, a$Z, a$q, a$mu, r$grid, full, se_mode = "grid"); put("Naive-Unif", p$est, p$se)
    if (effects) { g <- global_effects(fo, r); put("PD", g$pd, r$se); put("ALE", g$ale, r$se) }
    mm <- cbind(mm, r$moments$mean); ms <- cbind(ms, r$moments$sd); cc <- cc + r$moments$cor / K_GRIDS
    mt <- rbind(mt, data.table(w = r$w_alpha, w_strict = r$w_strict, dropped = sum(r$cuts$dropped), ess = r$ess, kl = r$kl, miss = r$miss_mass))
  }
  cf <- rbindlist(lapply(me, function(m) data.table(method = m, term = tn, est = rowMeans(E[[m]]), se = sqrt(rowMeans(S[[m]]^2) + apply(E[[m]], 1, var) / K_GRIDS), grid_sd = apply(E[[m]], 1, sd))))
  cf <- rbind(cf, data.table(method = "Recursion PD", term = tn, est = as.numeric(recursion_pd_slopes(fo, r1$grid$sets, r1$grid$var_type)), se = NA_real_, grid_sd = 0), data.table(method = "glm", term = tn, est = gl$est, se = gl$se, grid_sd = 0))
  ec <- cor(X); up <- upper.tri(ec)
  list(first = r1, coef = cf, meta = mt[, lapply(.SD, mean)],
       mom = data.table(term = colnames(X), mean = m0, rec_mean = rowMeans(mm), sd = s0, rec_sd = rowMeans(ms), n_splits = r1$n_splits, routed = r1$routed_mass),
       cors = data.table(pair = outer(colnames(X), colnames(X), paste, sep = ":")[up], emp = ec[up], rec = cc[up]))
}
save_run <- function(o, f, what, k, extra) {
  for (z in c("coef", "meta", "mom", "cors")) o[[z]] <- data.table(file = what, seed = k, o[[z]])
  o$meta <- cbind(o$meta, extra); o$first <- NULL; tmp <- paste0(f, ".part"); saveRDS(o, tmp); file.rename(tmp, f); f
}

one_own <- function(k) {
  f <- file.path(rep33, sprintf("own_%03d.rds", k)); if (file.exists(f)) return(f)
  t0 <- proc.time()[3]; dat <- load_physionet(); cfg <- AUDIT$PhysioNet; X <- as.matrix(dat$X); y <- dat$y
  set.seed(1000L + k); gl <- ipd_glm(X, y, "binomial")
  g <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L, minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
  r0 <- tree_ipf(g, M = cfg$M, alpha = 0.05)
  st <- readRDS(file.path(root_dir, "results", "reps", "clinical10", sprintf("PhysioNet_%03d.rds", k)))$coef[method == "TreeIPF"]
  if (max(abs(r0$est[st$term] - st$est_grid1), na.rm = TRUE) > 1e-6) stop("not the ensemble of the stored audit")
  set.seed(9950000L + k); o <- read_ten(g, X, gl, effects = TRUE)
  save_run(o, f, "own", k, data.table(n = nrow(X), n_hat = g$n_hat, trees = length(g$trees), n_ok = NA_integer_, few = NA_integer_, sec = proc.time()[3] - t0))
}

one_xgb <- function(k) {
  f <- file.path(rep33, sprintf("xgb_%03d.rds", k)); if (file.exists(f)) return(f)
  t0 <- proc.time()[3]; dat <- load_physionet(); X <- as.matrix(dat$X); y <- dat$y; gl <- ipd_glm(X, y, "binomial")
  set.seed(9960000L + k); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest
  set.seed(9970000L + k); o <- read_ten(fo, X, gl); r <- o$first
  set.seed(9980000L + k); bt <- boot_any(fo, r, xgb_refit("binomial", g$rounds, NA_real_), function(z) tree_ipf2(z, M = 2500L, region = "relax", refine = N_REFINE)$est, B_BOOT)
  few <- bt$n_term < 10; b <- bt$bias; b[few] <- 0; a <- o$coef[method == "TreeIPF"]; s <- pmax(bt$se, a$se); s[few] <- a$se[few]
  o$coef <- rbind(o$coef, data.table(method = "TreeIPF + bootstrap", term = a$term, est = a$est - b, se = s, grid_sd = a$grid_sd))
  save_run(o, f, "xgb", k, data.table(n = nrow(X), n_hat = fo$n_hat, trees = g$rounds, n_ok = bt$n_ok, few = sum(few[-1]), sec = proc.time()[3] - t0))
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  if (a[1] %in% c("own", "xgb")) {
    k1 <- if (length(a) > 2) as.integer(a[3]) else 1L; k2 <- if (length(a) > 3) as.integer(a[4]) else 50L; todo <- k1:k2; todo <- todo[!file.exists(file.path(rep33, sprintf("%s_%03d.rds", a[1], todo)))]
    cat(sprintf("[%s] %s: %d files\n", format(Sys.time(), "%H:%M"), a[1], length(todo))); cl <- makeCluster(as.integer(a[2])); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL })
    r <- parLapplyLB(cl, todo, if (a[1] == "own") function(k) tryCatch(one_own(k), error = function(e) paste("ERROR", conditionMessage(e))) else function(k) tryCatch(one_xgb(k), error = function(e) paste("ERROR", conditionMessage(e))), chunk.size = 1); stopCluster(cl)
    e <- grep("^ERROR", unlist(r), value = TRUE); cat(sprintf("[%s] %s done, %d failed\n", format(Sys.time(), "%H:%M"), a[1], length(e))); print(unique(e))
  }
  if (a[1] == "collect") {
    R <- lapply(list.files(rep33, "\\.rds$", full.names = TRUE), readRDS); for (z in c("coef", "meta", "mom", "cors")) fwrite(rbindlist(lapply(R, `[[`, z)), file.path(root_dir, "results", sprintf("bdm_physio_%s.csv", z)))
    cat("files:", length(R), "\n")
  }
}
