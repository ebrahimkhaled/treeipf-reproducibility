# second round of the bootstrap correction for the worked example of Figure 1 (stored in results/reps/bdm_real/toy_overview.rds)
source(file.path(Sys.getenv("TREEIPF_ROOT", "."), "code", "44_rev_studies.R"))
f <- file.path(root_dir, "results", "reps", "bdm_real", "toy_overview.rds"); o <- readRDS(f); gb <- o$gb; fg <- o$fg
r <- two_rounds(gb, fg, function(X, y) refit_like(gb, X, y), function(z) tree_ipf(z, M = 5000L, alpha = 0.05)$est, 12L, list(bias = o$bt$bias, se = o$bt$se))
e2 <- r$theta1 + r$est - r$m2; k <- pmin(pmax(abs(e2 / r$est), 1), 2); s2 <- pmax(r$se, r$s2, na.rm = FALSE) * k
out <- data.table(term = r$term, uncorrected = r$est, one_round = r$theta1, est = e2, se = s2, full = as.numeric(o$full$est[r$term])); saveRDS(out, sub("\\.rds$", "_round2.rds", f)); print(out)
