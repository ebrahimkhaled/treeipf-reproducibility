# ==============================================================================
# 50_rev_leak_parts.R  --  where the estimate of a null predictor comes from when it is
# correlated with X1 (study `leak` of 44_rev_studies.R): the working model fitted to the
# ensemble's predictions at the real predictor values (model part) against TreeIPF.
# The cohorts and ensembles are rebuilt from their seeds.   -> results/rev_leak_parts.csv
# usage: Rscript 50_rev_leak_parts.R [workers]
# ==============================================================================
source(file.path(Sys.getenv("TREEIPF_ROOT", "."), "code", "44_rev_studies.R"))
W <- { a <- commandArgs(TRUE); if (length(a)) as.integer(a[1]) else 2L }
part_of <- function(i, g) {
  t <- as.list(g[i]); set.seed(t$seed); X <- draw_x(t$n, 0.4, 0L); X[, 5] <- 0.7 * X[, 1] + sqrt(1 - 0.49) * X[, 5]; y <- draw_y(X, t$family, "linear", 0)
  fo <- gbt_for(list(family = t$family, depth = 3L), X, y, max(8L, round(t$n / 60))); r <- tree_ipf(fo, M = 2200L, alpha = 0.05); e <- fhat_on_true_x(fo, X, r$cuts)
  st <- readRDS(rev_file(t)); data.table(family = t$family, n = t$n, rep = t$rep, term = names(r$est), est = as.numeric(r$est), stored = st$est[match(names(r$est), st$term)], model = as.numeric(e[names(r$est)]), rho15 = r$moments$cor[1, 5], true15 = cor(X)[1, 5])
}
g <- tasks_rev("leak"); cl <- makeCluster(W); clusterExport(cl, c("me44", "g")); clusterEvalQ(cl, { source(me44); NULL })
d <- rbindlist(parLapplyLB(cl, seq_len(nrow(g)), part_of, g = g, chunk.size = 5)); stopCluster(cl)
cat("largest difference to the stored first fit:", signif(max(abs(d$est - d$stored), na.rm = TRUE), 2), "\n")
b <- c(X1 = NA, X5 = 0); s <- d[term %in% c("X1", "X5"), .(R = .N, treeipf = mean(est, na.rm = TRUE), model = mean(model, na.rm = TRUE), se = sd(est - model, na.rm = TRUE) / sqrt(.N), rho_rebuilt = mean(rho15), rho_true = mean(true15)), by = .(family, n, term)]
fwrite(s, file.path(root_dir, "results", "rev_leak_parts.csv")); print(s)
