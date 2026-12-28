# ==============================================================================
# 51_rev_corr04.R  --  the two closest methods and TreeIPF, each with its own bootstrap in
# two rounds, at a correlation of 0.4 (44_rev_studies.R, study marg2, has 0.7)
# cohorts: the first 100 of Study 1 with rho = 0.4, n = 600 and 1500, both outcomes
# rules: rules/Rules of the bootstrap with two rounds.md (written before the runs)
#
# usage: Rscript 51_rev_corr04.R run [workers]     results/reps/rev_corr04/<cohort>.rds
#        Rscript 51_rev_corr04.R collect           results/rev_corr04_performance.csv
# ==============================================================================
source(file.path(Sys.getenv("TREEIPF_ROOT", "."), "code", "44_rev_studies.R"))
me51 <- file.path(root_dir, "code", "51_rev_corr04.R"); rep51 <- file.path(root_dir, "results", "reps", "rev_corr04"); dir.create(rep51, recursive = TRUE, showWarnings = FALSE)
tasks51 <- function() { g <- tasks_for(1)[n %in% c(600L, 1500L) & rho == 0.4 & rep <= 100L]; g[, tag := sprintf("%s_n%d_%03d", family, n, rep)]; g }

one_corr04 <- function(t) {
  st <- stored(t); w <- replay(t, effects = TRUE); fo <- w$forest; r <- w$fit; if (!same_fit(r, st)) stop("replay differs from the stored replicate")
  target <- setNames(c(BETA[[t$family]][1:5], 0), names(r$est)); t$p <- 5L; M <- nrow(r$Z); s0 <- t$seed + 5000000L; refit <- function(X, y) refit_like(fo, X, y); out <- list()
  run <- function(name, fit, an, shift = NULL) {
    o <- two_rounds(fo, fit, refit, an, s0); if (!is.null(shift)) { d <- as.numeric(shift[o$term]) - o$est; for (k in c("est", "theta1", "m2")) set(o, j = k, value = o[[k]] + d) }
    t$setting <- name; lab(t, o, target = as.numeric(target[o$term]))
  }
  out$joint <- run("joint", r, function(f) tree_ipf(f, M = 1500L, alpha = 0.05)$est)
  # product of the rebuilt marginals, as in marg2: the corrections are applied to the reported Marg-IPF estimate
  e <- ablation_grid(fo, r, 0.05)[["marginal|trim|rootn"]]; set.seed(s0); Z <- r$Z; for (j in seq_len(ncol(Z))) Z[, j] <- sample(r$Z[, j], M, TRUE, prob = r$q)
  q <- rep(1 / M, M); mu <- forest_mean(fo, Z); e0 <- project_design(fo, Z, q, mu, r$grid, 0.05)
  out$marginal <- run("marginal", list(Z = Z, q = q, mu = mu, est = e0$est, se = e$se, sigma2 = e$sigma2),
                      function(f) { a <- tree_ipf(f, M = 1500L); d <- design_variant(f, a, "marginal"); project_design(f, d$Z, d$q, d$mu, a$grid, 0.05)$est }, e$est)
  # baseline-table method: normal and binary draws with the means and SDs of the cohort
  set.seed(t$seed + 6000000L); d <- table1_design(fo, r$grid, colMeans(w$X), apply(w$X, 2, sd), M); e <- project_design(fo, d$Z, d$q, d$mu, r$grid, 0.05)
  out$table <- run("table", list(Z = d$Z, q = d$q, mu = d$mu, est = e$est, se = e$se, sigma2 = e$sigma2),
                   function(f) { ss <- split_sets(f); project_design(f, d$Z, d$q, forest_mean(f, d$Z), list(sets = ss$sets, var_type = var_types(ss$sets, at_values(f))), 0.05)$est })
  rbindlist(out)
}
run51 <- function(i, g) {
  t <- as.list(g[i]); f <- file.path(rep51, paste0(t$tag, ".rds")); if (file.exists(f)) return(NULL); t0 <- proc.time()[3]
  r <- tryCatch(one_corr04(t), error = function(e) list(error = conditionMessage(e), task = t)); if (is.data.table(r)) r[, sec := proc.time()[3] - t0]
  saveRDS(r, paste0(f, ".part")); file.rename(paste0(f, ".part"), f); NULL
}
if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); g <- tasks51()
  if (a[1] == "run") {
    W <- if (length(a) > 1) as.integer(a[2]) else 5L; todo <- which(!file.exists(file.path(rep51, paste0(g$tag, ".rds")))); cat(format(Sys.time(), "%H:%M"), "corr04:", nrow(g), "cohorts,", length(todo), "to run,", W, "workers\n")
    if (W == 1L) for (i in todo) run51(i, g) else { cl <- makeCluster(W); clusterExport(cl, c("me51", "g")); clusterEvalQ(cl, { source(me51); NULL }); invisible(parLapplyLB(cl, todo, run51, g = g, chunk.size = 1)); stopCluster(cl) }
    r <- lapply(list.files(rep51, "rds$", full.names = TRUE), readRDS); bad <- !vapply(r, is.data.table, TRUE); cat(format(Sys.time(), "%H:%M"), "corr04:", length(r), "there,", sum(bad), "failed\n"); if (any(bad)) print(unique(vapply(r[bad], function(x) x$error, "")))
  }
  if (a[1] == "collect") {
    L0 <- readLines(file.path(root_dir, "code", "48_rev_collect.R")); eval(parse(text = L0[seq_len(grep("^parts <- strsplit", L0)[1] - 1L)]))
    r <- lapply(list.files(rep51, "rds$", full.names = TRUE), readRDS); d <- rbindlist(r[vapply(r, is.data.table, TRUE)])[term != "(Intercept)"]; cat("cohorts:", uniqueN(d[, .(family, n, rep)]), " refits per round at least", min(d[term %in% paste0("X", 1:4)]$k2), "\n")
    b <- c(joint = "TreeIPF", marginal = "Marg-IPF", table = "Table 1 design"); L <- rbindlist(lapply(names(b), function(m) long(d[setting == m], base = b[[m]]))); L[, setting := "linear"]
    p <- perf(L, c("family", "setting", "n", "rho", "method", "term")); fwrite(p, file.path(root_dir, "results", "rev_corr04_performance.csv"))
    print(p[term %in% c("X1", "X2"), .(low = min(coverage), high = max(coverage), med = median(coverage), bias_lo = round(100 * min(rel_bias)), bias_hi = round(100 * max(rel_bias)), sesd = round(median(se_sd), 2)), by = method])
    print(dcast(p[term %in% c("X1", "X2") & grepl("bootstrap$", method)], family + n + term ~ method, value.var = "coverage"))
    w <- merge(p[term %in% paste0("X", 1:4) & grepl("bootstrap$", method) & method != "TreeIPF + bootstrap", .(family, n, term, method, rmse)], p[method == "TreeIPF + bootstrap", .(family, n, term, r0 = rmse)], by = c("family", "n", "term"))
    print(w[, .(lo = round(min(rmse / r0), 2), hi = round(max(rmse / r0), 2)), by = .(method, term)]); print(p[term == "X5" & grepl("bootstrap$", method), .(family, n, method, reject)])
  }
}
