# ==============================================================================
# 34_bdm_thresholds.R  --  thresholds of the relaxation rule: trigger 10, 20, 30%; target 40, 50, 60%
# rules: rules/Rules of the later studies.md, "Additions after the review"
# files: the 50 METABRIC files and the first 50 cohorts of each outcome of Study 9 with 50 predictors,
#        made again from their seeds; one refined fit per file, then nine projections
# usage: Rscript 34_bdm_thresholds.R [workers] [cohorts]
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(data.table) })
Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "31_bdm_metabric.R")); me_file <- file.path(root_dir, "code", "34_bdm_thresholds.R")
rep34 <- file.path(root_dir, "results", "reps", "bdm_thresholds"); dir.create(rep34, recursive = TRUE, showWarnings = FALSE)
TH <- CJ(trigger = c(0.1, 0.2, 0.3), keep = c(0.4, 0.5, 0.6))

nine <- function(fo, r) {                       # the same rebuilt distribution, nine regions
  ct <- interior_cuts(r$Z, r$q, r$grid$sets, r$grid$var_type, 0.05)
  rbindlist(lapply(seq_len(nrow(TH)), function(i) { cu <- relax_cuts(ct, r$Z, r$q, r$routed_mass, TH$trigger[i], TH$keep[i]); p <- project_box(fo, r$Z, r$q, r$mu, r$grid, cu)
    data.table(trigger = TH$trigger[i], keep = TH$keep[i], term = names(p$est), est = as.numeric(p$est), se = as.numeric(p$se), w = p$w_alpha, dropped = sum(cu$dropped)) }))
}
one_gene <- function(k) {
  f <- file.path(rep34, sprintf("gene_%03d.rds", k)); if (file.exists(f)) return(f)
  d <- fread(panel); X <- as.matrix(d[, ..GENES]); y <- d$y; gl <- ipd_glm(X, y, "binomial")
  set.seed(9300000L + k); g <- xgb_cv_fit(X, y, "binomial"); set.seed(9310000L + k); r <- tree_ipf2(g$forest, M = 5000L, region = "relax", refine = N_REFINE)
  z <- nine(g$forest, r); a <- z[trigger == 0.2 & keep == 0.5]; same <- max(abs(a$est - r$est), na.rm = TRUE) < 1e-10
  o <- merge(z, data.table(term = names(gl$est), target = gl$est, target_se = gl$se, sd = c(NA, apply(X, 2, sd))), by = "term"); o[, `:=`(what = "gene", family = "binomial", file = k, same = same)]; saveRDS(o, f); f
}
one_sim <- function(fam, k) {
  f <- file.path(rep34, sprintf("%s_%03d.rds", fam, k)); if (file.exists(f)) return(f)
  t <- as.list(tasks_bdm("many")[family == fam & p == 50L & rep == k]); set.seed(t$seed); X <- draw_many(t$n, t$rho, t$p); b <- beta_many(t$family, t$p); eta <- as.vector(cbind(1, X) %*% b)
  y <- if (fam == "gaussian") eta + rnorm(t$n, 0, 1.5) else rbinom(t$n, 1, sig(eta)); g <- xgb_cv_fit(X, y, fam)
  set.seed(t$seed + 78L); r <- tree_ipf2(g$forest, M = 5000L, region = "relax", refine = N_REFINE); z <- nine(g$forest, r)      # seed of Study 9
  st <- readRDS(bdm_file(t))[method == "TreeIPF"]; same <- max(abs(r$est[st$term] - st$est), na.rm = TRUE) < 1e-5
  o <- merge(z, data.table(term = names(r$est), target = as.numeric(b), target_se = NA_real_, sd = NA_real_), by = "term"); o[, `:=`(what = "study9", family = fam, file = k, same = same)]; saveRDS(o, f); f
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); w <- if (length(a)) as.integer(a[1]) else 4L; n <- if (length(a) > 1) as.integer(a[2]) else 50L
  jobs <- c(lapply(seq_len(n), function(k) list("gene", k)), lapply(seq_len(n), function(k) list("gaussian", k)), lapply(seq_len(n), function(k) list("binomial", k)))
  cl <- makeCluster(w); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL })
  r <- parLapplyLB(cl, jobs, function(j) tryCatch(if (j[[1]] == "gene") one_gene(j[[2]]) else one_sim(j[[1]], j[[2]]), error = function(e) paste("ERROR", conditionMessage(e))), chunk.size = 1); stopCluster(cl)
  cat("failed:", sum(grepl("^ERROR", unlist(r))), "\n"); print(unique(grep("^ERROR", unlist(r), value = TRUE)))
  d <- rbindlist(lapply(list.files(rep34, "\\.rds$", full.names = TRUE), readRDS)); d <- d[term != "(Intercept)"]; cat("same as the stored fits:", all(d$same), "\n")
  ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }
  g <- d[what == "gene" & !is.na(est), .(ccc = ccc(est * sd, target * sd), inside = sum(abs(est - target) < 1.96 * se), w = w[1], dropped = dropped[1]), by = .(trigger, keep, file)][, .(setting = "METABRIC", files = .N, concordance = median(ccc), inside = median(inside), w = median(w), dropped = mean(dropped)), by = .(trigger, keep)]
  s <- d[what == "study9" & term %in% paste0("X", 1:4)]; s[is.na(est), `:=`(est = 0, se = 0)]
  s <- s[, .(bias = mean(est - target) / target[1], rmse = sqrt(mean((est - target)^2)), cover = mean(abs(est - target) < 1.96 * se), se_sd = mean(se) / sd(est), w = median(w), dropped = mean(dropped), n = .N), by = .(family, trigger, keep, term)][, .(files = n[1], bias = median(bias), rmse = median(rmse), coverage = median(cover), se_sd = median(se_sd), w = median(w), dropped = mean(dropped)), by = .(setting = paste("Study 9,", family), trigger, keep)]
  o <- rbind(g, s, fill = TRUE); fwrite(o, file.path(root_dir, "results", "bdm_thresholds.csv")); options(width = 160); print(o)
}
