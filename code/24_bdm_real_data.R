# ==============================================================================
# 24_bdm_real_data.R  --  later runs on real data
# rules: rules/Rules of the later studies.md
#
#   ist      stroke trial with an XGBoost file in every country, 30 bootstrap refits
#   small    disclosure grid of 09_privacy_leakage.R, same files: leaves with fewer than
#            5 and 10 patients, and the count-free guess of the means from the splits
#   default  files trained with the default settings of XGBoost, LightGBM, scikit-learn, ranger
#   nhat     cohort size from the mean root count over all trees
#   noise    grid noise on PhysioNet: plain and refined grid
#   audit    leaf-box mixture, "Table 1" design and recursion partial dependence on the 50
#            Pima and 50 PhysioNet files of the clinical audits (same files, checked)
#
# usage: Rscript 24_bdm_real_data.R <part[,part]> [workers]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
Sys.setenv(TREEIPF_ROOT = root_dir)
source(file.path(root_dir, "code", "00_tree_ipf_lib.R"))              # sets the library paths
suppressPackageStartupMessages(library(arrow))
source(file.path(root_dir, "code", "02_run_clinical_studies.R"))     # loaders, pooling
source(file.path(root_dir, "code", "09_privacy_leakage.R"))          # load_cohort, leak_scores, grid
source(file.path(root_dir, "code", "23_bdm_studies.R"))              # XGBoost and LightGBM helpers, boot_any
me_file <- file.path(root_dir, "code", "24_bdm_real_data.R")         # after source(): script 23 sets me_file too
out_bdm <- file.path(root_dir, "results"); rep_bdm <- file.path(out_bdm, "reps", "bdm_real")
dir.create(rep_bdm, recursive = TRUE, showWarnings = FALSE)
keep_file <- function(tag, expr) {
  f <- file.path(rep_bdm, paste0(tag, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  r <- tryCatch(expr, error = function(e) list(error = conditionMessage(e), tag = tag))
  if (is.data.table(r)) { tmp <- paste0(f, ".part"); saveRDS(r, tmp); file.rename(tmp, f) }
  r
}

# ---- stroke trial from XGBoost files --------------------------------------------------------
ist_xgb <- function(k) keep_file(sprintf("ist_xgb_%02d", k), {
  L <- load_ist(); sub <- L$cc[country == L$top$country[k]]
  X <- as.matrix(sub[, ..IST_VARS]); y <- as.integer(sub$y); gl <- ipd_glm(X, y, "binomial")
  set.seed(505000L + k); g <- xgb_cv_fit(X, y, "binomial"); fo <- g$forest
  set.seed(506000L + k); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE)
  d <- design_variant(fo, r, "marginal"); m <- project_box(fo, d$Z, d$q, d$mu, r$grid, r$cuts)
  set.seed(507000L + k)
  bt <- boot_any(fo, r, xgb_refit("binomial", g$rounds, NA_real_), function(f) tree_ipf2(f, M = 2500L, region = "relax", refine = N_REFINE)$est, B_BOOT)
  data.table(rank_id = k, country_code = L$top$country_code[k], n = nrow(X), n_hat = fo$n_hat, rounds = g$rounds, w = r$w_alpha, term = names(gl$est),
             glm_est = gl$est, glm_se = gl$se, ipf_est = r$est, ipf_se = r$se, marg_est = m$est, marg_se = m$se, boot_se = bt$se, boot_bias = bt$bias, n_ok = bt$n_ok, n_term = bt$n_term)
})
ist_pool <- function(ce) rbindlist(lapply(IST_VARS, function(tm) {
  d <- ce[term == tm][order(rank_id)]; ok <- !is.na(d$ipf_est)
  # rule: with fewer than 10 of 30 refits that split the predictor, no correction is applied
  few <- d$n_term < 10; d$boot_bias[few] <- 0; d$boot_se[few] <- d$ipf_se[few]
  rbind(pool(d$glm_est, d$glm_se, "Gold: GLM in all 12", tm), pool(d$ipf_est[ok], d$ipf_se[ok], "XGBoost files: TreeIPF", tm),
        pool(d$marg_est[ok], d$marg_se[ok], "XGBoost files: Marg-IPF", tm),
        pool((d$ipf_est - d$boot_bias)[ok], pmax(d$boot_se, d$ipf_se)[ok], "XGBoost files: TreeIPF + bootstrap", tm))
}))

# ---- small leaves and a guess without counts ------------------------------------------------
# guess without counts: mean of the split thresholds of a predictor (0.5 for a 0/1 predictor)
split_guess <- function(fo, info) {
  s <- lapply(seq_along(fo$var_names), function(j) unlist(lapply(fo$trees, function(t) t$thr[t$feat == j])))
  vapply(seq_along(s), function(j) if (info$var_type[j] == "unsplit") NA_real_ else if (info$var_type[j] == "binary") 0.5 else mean(s[[j]]), 0)
}
mean_scores <- function(X, fo, r, base_design) {
  es <- apply(X, 2, sd); em <- colMeans(X); err <- function(m) abs(m - em) / es
  use <- r$grid$var_type != "unsplit"
  base <- mean(err(colMeans(base_design$Z))[use]); g <- split_guess(fo, r$grid)
  up <- upper.tri(diag(sum(use))); ec <- cor(X[, use]); rc <- r$moments$cor[use, use]
  list(L_mean = 1 - mean(err(r$moments$mean)[use]) / base, L_split = 1 - mean(err(g)[use]) / base,
       mae_mean = mean(err(r$moments$mean)[use]), mae_split = mean(err(g)[use]), mae_uniform = base,
       cor_r = cor(ec[up], rc[up]), cor_mae = mean(abs(ec[up] - rc[up])), n_used = sum(use))
}
leaf_stats <- function(fo) {
  s <- unlist(lapply(fo$trees, function(t) t$size[t$feat == 0L]))
  list(leaves = length(s) / length(fo$trees), below5 = mean(s < 5), below10 = mean(s < 10), single = mean(s < 1.5), n_below5 = sum(s < 5))
}
small_one <- function(i) {
  g <- as.list(grid[i])
  if (g$cohort == "Pima" && g$minleaf > 100) return(NULL)
  keep_file(sprintf("small_%s_d%d_m%d_s%d", g$cohort, g$depth, g$minleaf, g$seed), {
    co <- load_cohort(g$cohort); set.seed(2000L + 10L * g$seed + g$depth)
    fo <- fit_cv_gbt(co$X, co$y, "binomial", lr = 0.1, maxdepth = g$depth, minbucket = g$minleaf, subsample = 0.8, lambda = 2, fixed_B = 100L)
    r <- tree_ipf(fo, M = 5000L, alpha = 0.05); un <- design_variant(fo, r, "uniform")
    data.table(cohort = g$cohort, depth = g$depth, minleaf = g$minleaf, seed = g$seed, n = nrow(co$X), n_hat = fo$n_hat,
               as.data.table(leaf_stats(fo)), as.data.table(mean_scores(co$X, fo, r, un)))
  })
}

# the same files read with the refined grid, as the default files and the published files are (added after the review of 23 December)
smallref_one <- function(i) {
  g <- as.list(grid[i])
  if (g$cohort == "Pima" && g$minleaf > 100) return(NULL)
  keep_file(sprintf("smallref_%s_d%d_m%d_s%d", g$cohort, g$depth, g$minleaf, g$seed), {
    co <- load_cohort(g$cohort); set.seed(2000L + 10L * g$seed + g$depth)
    fo <- fit_cv_gbt(co$X, co$y, "binomial", lr = 0.1, maxdepth = g$depth, minbucket = g$minleaf, subsample = 0.8, lambda = 2, fixed_B = 100L)
    set.seed(79L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); un <- design_variant(fo, r, "uniform")
    data.table(cohort = g$cohort, depth = g$depth, minleaf = g$minleaf, seed = g$seed, n = nrow(co$X), n_hat = fo$n_hat,
               as.data.table(leaf_stats(fo)), as.data.table(mean_scores(co$X, fo, r, un)))
  })
}

# ---- default files --------------------------------------------------------------------------
default_one <- function(co_name, lib) keep_file(sprintf("default_%s_%s", co_name, lib), {
  co <- load_cohort(co_name); X <- co$X; y <- co$y; set.seed(77L)
  f32 <- function(v) readBin(writeBin(as.vector(v), raw(), size = 4), "numeric", length(v), size = 4)
  if (lib == "XGBoost") {
    b <- xgb.train(list(objective = "binary:logistic", nthread = 2), xgb.DMatrix(X, label = y), nrounds = 100, verbose = 0)
    fo <- xgb_to_forest(b, 1)
    # patients per leaf, by routing the cohort (single precision, as XGBoost does); used for the leaf statistics only
    ft <- fo; Xs <- matrix(f32(X), nrow(X)); ft$trees <- lapply(fo$trees, function(t) { t$thr <- f32(t$thr); t$size <- tabulate(route_tree(t, Xs), length(t$feat)); t })
    ls <- leaf_stats(ft)
  } else if (lib == "LightGBM") {
    m <- lightgbm::lgb.train(list(objective = "binary", num_threads = 2L, verbosity = -1L), lightgbm::lgb.Dataset(X, label = y), nrounds = 100L)
    p <- tempfile(fileext = ".txt"); lightgbm::lgb.save(m, p); fo <- read_lightgbm(p); ls <- leaf_stats(fo)
  } else if (lib == "ranger") {
    rf <- ranger::ranger(y ~ ., data.frame(y = factor(y), X), probability = TRUE, node.stats = TRUE, num.threads = 2, keep.inbag = TRUE)
    fo <- read_ranger(rf, colnames(X)); ft <- fo
    ft$trees <- Map(function(t, ib) { t$size <- tabulate(route_tree(t, X)[ib > 0], length(t$feat)); t }, fo$trees, rf$inbag.counts)
    ls <- leaf_stats(ft)                                     # different patients, as for scikit-learn
  } else {
    td <- tempfile("skl"); dir.create(td); fwrite(data.table(X, y = y), file.path(td, "d.csv"))
    system2("python", c(shQuote(file.path(root_dir, "code", "sklearn_default.py")), shQuote(file.path(td, "d.csv")), shQuote(file.path(td, "d.json"))))
    fo <- read_sklearn_json(file.path(td, "d.json"))
    nd <- jsonlite::fromJSON(file.path(td, "d.json"), simplifyDataFrame = FALSE)
    ft <- fo; ft$trees <- Map(function(t, j) { t$size <- unlist(j$n); t }, fo$trees, nd$trees); ls <- leaf_stats(ft)   # distinct patients
  }
  set.seed(78L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); un <- design_variant(fo, r, "uniform")
  data.table(cohort = co_name, library = lib, trees = length(fo$trees), n = nrow(X), n_hat = fo$n_hat, as.data.table(ls), as.data.table(mean_scores(X, fo, r, un)), miss = r$miss_mass, kl = r$kl)
})

# ---- cohort size from all roots -------------------------------------------------------------
nhat_all <- function() {
  lm <- file.path(out_bdm, "libmodels"); one <- function(fo) c(first = fo$trees[[1]]$size[1], all = mean(vapply(fo$trees, function(t) t$size[1], 0))) / 0.8
  a <- t(vapply(1:100, function(i) one(read_xgb_json(file.path(lm, "xgboost", sprintf("gaussian_%03d.json", i)), 0.8)), c(0, 0)))
  res <- data.table(file = "XGBoost, squared error", rule = c("first tree", "all trees"), mean = colMeans(a), sd = apply(a, 2, sd), max_dev = apply(abs(a - 1500), 2, max))
  lg <- list.files(file.path(lm, "lightgbm"), full.names = TRUE)
  if (length(lg) >= 100) {
    b <- t(vapply(lg, function(f) one(read_lightgbm(f, sigma2 = 1)), c(0, 0)))
    res <- rbind(res, data.table(file = "LightGBM, both outcomes", rule = c("first tree", "all trees"), mean = colMeans(b), sd = apply(b, 2, sd), max_dev = apply(abs(b - 1500), 2, max)))
  }
  # class weights: the root cover then counts weighted patients
  t1 <- as.list(tasks_for(1)[n == 1500 & rho == 0.4 & family == "binomial" & rep == 1]); set.seed(t1$seed)
  X <- draw_x(1500L, 0.4, 0L); y <- draw_y(X, "binomial", "linear", 0)
  w <- vapply(c(1, 3, 10), function(s) xgb_to_forest(xgb.train(c(xgb_par("binomial"), scale_pos_weight = s, base_score = 0.5), xgb.DMatrix(X, label = y), nrounds = 5, verbose = 0), 0.8)$n_hat, 0)
  rbind(res, data.table(file = sprintf("XGBoost, logistic, class weight %d, starting probability 0.5", c(1, 3, 10)), rule = "first tree", mean = w, sd = NA, max_dev = NA))
}

# ---- grid noise on PhysioNet ----------------------------------------------------------------
noise_one <- function(cfg, k) keep_file(sprintf("noise_%s_M%d_r%d_%02d", cfg$file, cfg$M, cfg$ref, k), {
  fo <- if (cfg$file == "xgb") read_xgb_json(file.path(out_bdm, "libmodels", "physionet_xgboost.json"), subsample = 0.8) else readRDS(file.path(rep_bdm, "physionet_inhouse_forest.rds"))
  t0 <- proc.time()[3]; set.seed(880000L + k); r <- tree_ipf2(fo, M = cfg$M, refine = cfg$ref)
  data.table(file = cfg$file, M = cfg$M, refine = cfg$ref, grid = k, term = names(r$est), est = r$est, se = r$se, ess = r$ess, w = r$w_alpha, kl = r$kl, sec = proc.time()[3] - t0)
})

# ---- three more rivals on the files of the clinical audits -----------------------------------
audit_rivals <- function(name, seed) keep_file(sprintf("audit_%s_%03d", name, seed), {
  dat <- if (name == "Pima") load_pima() else load_physionet(); cfg <- AUDIT[[name]]
  X <- as.matrix(dat$X); y <- dat$y
  set.seed(1000L * (name == "PhysioNet") + seed)
  gl <- ipd_glm(X, y, "binomial")
  g <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L, minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
  r <- tree_ipf(g, M = cfg$M, alpha = cfg$alpha)
  # PhysioNet: the present audits are the ten-grid runs; their first grid is this fit
  st <- readRDS(file.path(root_dir, "results", "reps", if (name == "PhysioNet") "clinical10" else "clinical", sprintf("%s_%03d.rds", name, seed)))$coef[method == "TreeIPF"]
  if (name == "PhysioNet") st[, est := est_grid1]
  same <- max(abs(r$est[st$term] - st$est), na.rm = TRUE) < 1e-6
  K <- if (name == "PhysioNet") 10L else 1L
  avg <- function(f) { z <- lapply(seq_len(K), function(k) f()); e <- vapply(z, function(a) a$est, gl$est); v <- vapply(z, function(a) a$se^2, gl$est)
    list(est = rowMeans(e), se = sqrt(rowMeans(v) + if (K > 1) apply(e, 1, var) / K else 0)) }
  set.seed(990000L + seed); m <- colMeans(X); sdv <- apply(X, 2, sd)
  b <- avg(function() { d <- leaf_box_design(g, r$grid, cfg$M); project_design(g, d$Z, d$q, d$mu, r$grid, cfg$alpha) })
  t1 <- avg(function() { d <- table1_design(g, r$grid, m, sdv, cfg$M); project_design(g, d$Z, d$q, d$mu, r$grid, cfg$alpha) })
  rc <- recursion_pd_slopes(g, r$grid$sets, r$grid$var_type)
  rbind(data.table(method = "glm", term = names(gl$est), est = gl$est, se = gl$se), data.table(method = "Leaf-box mixture", term = names(gl$est), est = b$est, se = b$se),
        data.table(method = "Table 1 design", term = names(gl$est), est = t1$est, se = t1$se), data.table(method = "Recursion PD", term = names(gl$est), est = rc, se = NA_real_))[, `:=`(cohort = name, seed = seed, same_file = same)]
})

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE); parts <- strsplit(a[1], ",")[[1]]; workers <- if (length(a) > 1) as.integer(a[2]) else 6L
  cl <- makeCluster(workers); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL })
  say <- function(...) cat(format(Sys.time(), "[%H:%M]"), ..., "\n")
  if ("ist" %in% parts) {
    ce <- rbindlist(parLapplyLB(cl, 1:12, function(k) ist_xgb(k), chunk.size = 1))
    fwrite(ce, file.path(out_bdm, "bdm_ist_xgb_countries.csv")); fwrite(ist_pool(ce), file.path(out_bdm, "bdm_ist_xgb_meta.csv")); say("stroke trial done; country-by-predictor pairs without correction:", ce[term != "(Intercept)" & !is.na(ipf_est) & n_term < 10, .N], "; without an estimate:", ce[term != "(Intercept)" & is.na(ipf_est), .N])
  }
  if ("default" %in% parts) {
    j <- expand.grid(co = c("Pima", "PhysioNet"), lib = c("XGBoost", "LightGBM", "ranger", "sklearn"), stringsAsFactors = FALSE)
    r <- parLapplyLB(cl, split(j, seq_len(nrow(j))), function(z) default_one(z$co, z$lib), chunk.size = 1)
    bad <- !vapply(r, is.data.table, TRUE); if (any(bad)) print(r[bad]); fwrite(rbindlist(r[!bad], fill = TRUE), file.path(out_bdm, "bdm_default_files.csv")); say("default files done")
  }
  if ("smallref" %in% parts) {
    r <- parLapplyLB(cl, seq_len(nrow(grid)), function(i) smallref_one(i), chunk.size = 1); r <- Filter(Negate(is.null), r)
    bad <- !vapply(r, is.data.table, TRUE); if (any(bad)) print(head(r[bad], 3)); fwrite(rbindlist(r[!bad]), file.path(out_bdm, "bdm_small_leaves_refined.csv")); say("small leaves, refined grid, done,", sum(bad), "failed")
  }
  if ("small" %in% parts) {
    r <- parLapplyLB(cl, seq_len(nrow(grid)), function(i) small_one(i), chunk.size = 1); r <- Filter(Negate(is.null), r)
    bad <- !vapply(r, is.data.table, TRUE); if (any(bad)) print(head(r[bad], 3)); fwrite(rbindlist(r[!bad]), file.path(out_bdm, "bdm_small_leaves.csv")); say("small leaves done,", sum(bad), "failed")
  }
  if ("nhat" %in% parts) { fwrite(nhat_all(), file.path(out_bdm, "bdm_nhat.csv")); say("cohort size done") }
  if ("noise" %in% parts) {
    ff <- file.path(rep_bdm, "physionet_inhouse_forest.rds")
    if (!file.exists(ff)) {
      ph <- load_physionet(); set.seed(1001L)
      saveRDS(fit_cv_gbt(as.matrix(ph$X), ph$y, "binomial", B_max = 160L, lr = 0.06, maxdepth = 3L, minbucket = 20L, subsample = 0.80, lambda = 2.0, nfolds = 5L), ff)
    }
    cf <- expand.grid(file = c("xgb", "inhouse"), M = c(5000L, 20000L), ref = c(0L, 3L), k = 1:10, stringsAsFactors = FALSE)
    r <- rbindlist(parLapplyLB(cl, split(cf, seq_len(nrow(cf))), function(z) noise_one(as.list(z), z$k), chunk.size = 1))
    fwrite(r, file.path(out_bdm, "bdm_grid_noise_raw.csv"))
    fwrite(r[term != "(Intercept)", .(sd = sd(est), se = mean(se), ess = mean(ess), w = mean(w), sec = mean(sec)), by = .(file, M, refine, term)][, .(sd_over_se = median(sd / se), max_sd_over_se = max(sd / se), ess = mean(ess), w = mean(w), sec = mean(sec)), by = .(file, M, refine)],
           file.path(out_bdm, "bdm_grid_noise.csv")); say("grid noise done")
  }
  if ("audit" %in% parts) {
    j <- c(lapply(1:50, function(k) list("Pima", k)), lapply(1:50, function(k) list("PhysioNet", k)))
    r <- parLapplyLB(cl, j, function(z) audit_rivals(z[[1]], z[[2]]), chunk.size = 1); bad <- !vapply(r, is.data.table, TRUE); if (any(bad)) print(head(r[bad], 2))
    fwrite(rbindlist(r[!bad]), file.path(out_bdm, "bdm_audit_rivals.csv")); say("audit rivals done,", sum(bad), "failed, same files:", all(vapply(r[!bad], function(a) a$same_file[1], TRUE)))
  }
  stopCluster(cl)
}
