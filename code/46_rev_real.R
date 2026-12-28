# ==============================================================================
# 46_rev_real.R  --  second round of the bootstrap correction for the real data and the
# published files (rules: rules/Rules of the bootstrap with two rounds.md, section 1), and
# the check of tied patients in the bootstrap cohorts (section 6)
#
#   physio    50 XGBoost files of PhysioNet        metabric  50 + 20 files of the gene data
#   istxgb    stroke trial, XGBoost files          istown    stroke trial, own boosting code
#   lung      published LightGBM file              diabetes  published XGBoost file
#   ties      first round with and without moving the drawn patients inside their knot intervals
#
# first fits are rebuilt from the seeds of the first runs and compared with the stored ones
# usage: Rscript 46_rev_real.R <part[,part]> [workers] [minutes]
# results: results/reps/rev_real/<part>_<k>.rds
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "1", TREEIPF_ROOT = Sys.getenv("TREEIPF_ROOT", ".")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "24_bdm_real_data.R")); source(file.path(root_dir, "code", "44_rev_studies.R")); setDTthreads(1)
me46 <- file.path(root_dir, "code", "46_rev_real.R"); rep46 <- file.path(root_dir, "results", "reps", "rev_real"); dir.create(rep46, recursive = TRUE, showWarnings = FALSE)
an25 <- function(z) tree_ipf2(z, M = 2500L, region = "relax", refine = N_REFINE)$est
same <- function(a, b, tol = 1e-5) { d <- max(abs(a - b), na.rm = TRUE); if (d > tol) stop("replay differs by ", signif(d, 3)); d }
GENES <- c("MKI67", "AURKA", "BIRC5", "CCNB1", "MYBL2", "GRB7", "ERBB2", "ESR1", "PGR", "BCL2", "SCUBE2", "MMP11", "CTSV", "GSTM1", "CD68", "BAG1")

real_one <- list(
  physio = function(k) {
    dat <- load_physionet(); X <- as.matrix(dat$X); y <- dat$y; st <- readRDS(file.path(root_dir, "results", "reps", "bdm_physionet", sprintf("xgb_%03d.rds", k)))
    set.seed(9960000L + k); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest; stopifnot(g$rounds == st$meta$trees, fo$n_hat == st$meta$n_hat)
    set.seed(9970000L + k); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
    a <- st$coef[method == "TreeIPF"]; b <- st$coef[method == "TreeIPF + bootstrap"]; first <- list(bias = setNames(a$est - b$est, a$term), se = setNames(b$se, a$term))
    o <- two_rounds(fo, r, xgb_refit("binomial", g$rounds, NA_real_), an25, 9980000L + k, first)
    o[, `:=`(est10 = a$est[match(term, a$term)], se10 = a$se[match(term, a$term)])][] },
  metabric = function(k) {
    set <- if (k > 50L) "er" else "all"; i <- if (k > 50L) k - 50L else k; off <- if (set == "er") 500L else 0L
    d <- fread(file.path(root_dir, "data", "metabric", "metabric_panel.csv")); if (set == "er") d <- d[er == "Positive"]; X <- as.matrix(d[, ..GENES]); y <- d$y
    st <- readRDS(file.path(root_dir, "results", "reps", "bdm_metabric", sprintf("%s_%03d.rds", set, i)))$coef
    set.seed(9300000L + off + i); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest
    set.seed(9310000L + off + i); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); a <- st[method == "TreeIPF"]; b <- st[method == "TreeIPF + bootstrap"]; same(r$est[a$term], a$est)
    o <- two_rounds(fo, r, xgb_refit("binomial", g$rounds, NA_real_), an25, 9320000L + off + i, list(bias = setNames(a$est - b$est, a$term), se = setNames(b$se, a$term))); o[, `:=`(set = set, file = i)][] },
  istxgb = function(k) {
    L <- load_ist(); sub <- L$cc[country == L$top$country[k]]; X <- as.matrix(sub[, ..IST_VARS]); y <- as.integer(sub$y); st <- readRDS(file.path(root_dir, "results", "reps", "bdm_real", sprintf("ist_xgb_%02d.rds", k)))
    set.seed(505000L + k); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest; set.seed(506000L + k); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); same(r$est[st$term], st$ipf_est)
    o <- two_rounds(fo, r, xgb_refit("binomial", g$rounds, NA_real_), an25, 507000L + k, list(bias = setNames(st$boot_bias, st$term), se = setNames(st$boot_se, st$term), k = setNames(st$n_term, st$term)))
    o[, `:=`(glm = st$glm_est[match(term, st$term)], glm_se = st$glm_se[match(term, st$term)], k1 = st$n_term[match(term, st$term)])][] },
  istown = function(k) {
    L <- load_ist(); sub <- L$cc[country == L$top$country[k]]; X <- as.matrix(sub[, ..IST_VARS]); y <- as.integer(sub$y); st <- readRDS(file.path(root_dir, "results", "reps", "clinical", sprintf("IST_%02d.rds", k)))
    set.seed(303600L + k); fo <- fit_cv_gbt(X, y, "binomial", B_max = 150L, lr = 0.06, maxdepth = 3L, minbucket = max(10L, round(nrow(X) / 50)), subsample = 0.80, lambda = 2.0, nfolds = 5L)
    r <- tree_ipf(fo, M = 4000L, alpha = 0.05); same(r$est[st$term], st$ipf_est)
    o <- two_rounds(fo, r, function(Z, ys) refit_like(fo, Z, ys), function(f) tree_ipf(f, M = 2000L, alpha = 0.05)$est, 304600L + k, list(bias = setNames(st$boot_bias, st$term), se = setNames(st$boot_se, st$term)))
    o[, `:=`(glm = st$glm_est[match(term, st$term)], glm_se = st$glm_se[match(term, st$term)])][] },
  lung = function(k) {
    fo <- readRDS(file.path(root_dir, "results", "reps", "bdm_public", "lung.rds"))$forest; st <- fread(file.path(root_dir, "results", "bdm_public_coef_lung.csv"))
    set.seed(781001L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
    par <- list(objective = "binary", learning_rate = 0.01, num_leaves = 15L, max_depth = 3L, min_data_in_leaf = 20L, feature_fraction = 0.7, bagging_fraction = 1, bagging_freq = 0L, num_threads = 1L, verbosity = -1L); b <- 100L
    refit <- function(Z, ys) { b <<- b + 1L; f <- tempfile(fileext = ".txt"); on.exit(unlink(f)); lightgbm::lgb.save(lightgbm::lgb.train(c(par, seed = b), lightgbm::lgb.Dataset(Z, label = ys), nrounds = 300L), f); read_lightgbm(f) }
    o <- two_rounds(fo, r, refit, an25, 782000L, list(bias = setNames(st$est - st$est_bc, st$term), se = setNames(st$se_bc, st$term)))
    o[, `:=`(est10 = st$est[match(term, st$term)], se10 = st$se[match(term, st$term)], glm = st$glm[match(term, st$term)], glm_se = st$glm_se[match(term, st$term)], sd = st$sd[match(term, st$term)])][] },
  # the refits of the large file are run one by one, so that they can be spread over workers: k = 1 to 30
  diabetes = function(k) {
    fo <- readRDS(file.path(root_dir, "results", "reps", "bdm_public", "diabetes_cn.rds"))$forest; st <- fread(file.path(root_dir, "results", "bdm_public_coef_diabetes.csv"))
    set.seed(783001L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); D <- do.call(rbind, lapply(1:30, function(b) readRDS(file.path(root_dir, "results", "reps", "bdm_public", sprintf("boot_diabetes_%02d.rds", b)))))
    b1 <- colMeans(D, na.rm = TRUE) - r$est; same(setNames(st$est - st$est_bc, st$term), b1[st$term], 1e-4); w <- tilt_world(fo, r, r$est - b1)
    par <- list(objective = "binary:logistic", eta = 0.03, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5, tree_method = "hist", nthread = 1); n <- round(fo$n_hat)
    one <- function(seed, mu, jit) { set.seed(seed); i <- sample.int(nrow(r$Z), n, TRUE, prob = r$q); Z <- r$Z[i, , drop = FALSE]; if (jit) Z <- jitter_cells(Z, r$grid); yb <- rbinom(n, 1, mu[i])
      an25(xgb_to_forest(xgb.train(c(par, seed = k), xgb.DMatrix(Z, label = yb), nrounds = 359L, verbose = 0), 0.8)) }
    e2 <- one(785000L + k, w$mu, FALSE); ej <- one(784000L + k, r$mu, TRUE)
    data.table(term = names(r$est), draw = k, est = as.numeric(r$est), bias1 = as.numeric(b1), s1 = apply(D, 2, sd, na.rm = TRUE), second = as.numeric(e2), jittered = as.numeric(ej), tied = as.numeric(D[k, names(r$est)])) },
  ties = function(k) {
    g <- tasks_rev("round2")[src == "S6" & scenario == "linear" & n == 1500L & rep <= 25L]; t <- as.list(g[k]); w <- replay(t); fo <- w$forest; r <- w$fit
    refit <- function(Z, ys) refit_like(fo, Z, ys); an <- function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est; w1 <- list(mu = r$mu, sigma2 = r$sigma2)
    set.seed(7800000L + k); a <- draw_means(world_draws(fo, r, w1, refit, an)); set.seed(7810000L + k); b <- draw_means(world_draws(fo, r, w1, refit, an, jitter = TRUE))
    data.table(family = t$family, rho = t$rho, rep = t$rep, term = names(r$est), est = as.numeric(r$est), se = as.numeric(r$se), tied = as.numeric(a$m), s_tied = as.numeric(a$s), moved = as.numeric(b$m), s_moved = as.numeric(b$s)) }
)
N46 <- c(physio = 50L, metabric = 70L, istxgb = 12L, istown = 12L, lung = 1L, diabetes = 30L, ties = 100L)
file46 <- function(p, k) file.path(rep46, sprintf("%s_%03d.rds", p, k))
run46 <- function(j, stop_at) {
  f <- file46(j[[1]], j[[2]]); if (file.exists(f) || Sys.time() > stop_at) return(NULL); t0 <- proc.time()[3]
  r <- tryCatch(real_one[[j[[1]]]](j[[2]]), error = function(e) list(error = conditionMessage(e)))
  if (is.data.table(r)) { r <- copy(r); r[, `:=`(part = j[[1]], k = j[[2]], sec = proc.time()[3] - t0)] }
  saveRDS(r, paste0(f, ".part")); file.rename(paste0(f, ".part"), f); NULL
}
if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); parts <- strsplit(a[1], ",")[[1]]; workers <- if (length(a) > 1) as.integer(a[2]) else 5L; mins <- if (length(a) > 2) as.numeric(a[3]) else 1e5; stop_at <- Sys.time() + 60 * mins
  jobs <- unlist(lapply(parts, function(p) lapply(seq_len(N46[[p]]), function(k) list(p, k))), recursive = FALSE); jobs <- Filter(function(j) !file.exists(file46(j[[1]], j[[2]])), jobs)
  cat(format(Sys.time(), "%H:%M"), length(jobs), "jobs,", workers, "workers\n")
  if (workers == 1L) for (j in jobs) run46(j, stop_at) else { cl <- makeCluster(workers); clusterExport(cl, "me46"); clusterEvalQ(cl, { source(me46); NULL }); invisible(parLapplyLB(cl, jobs, run46, stop_at = stop_at, chunk.size = 1)); stopCluster(cl) }
  for (p in parts) { h <- Filter(file.exists, file46(p, seq_len(N46[[p]]))); bad <- h[!vapply(h, function(f) is.data.table(readRDS(f)), TRUE)]; cat(format(Sys.time(), "%H:%M"), p, ":", length(h), "of", N46[[p]], "there,", length(bad), "failed\n"); if (length(bad)) print(unique(vapply(bad, function(f) substr(readRDS(f)$error, 1, 150), ""))) }
}
