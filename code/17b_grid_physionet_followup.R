# ==============================================================================
# 17b_grid_physionet_followup.R  --  PhysioNet: grid noise with more grids
#   M = 5000 and 20000, 20 grids each; at M = 20000 also 500 SMART updates
#   instead of 150, to see whether the grid noise is a convergence effect.
# usage: Rscript 17b_grid_physionet_followup.R [workers]
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(data.table) })
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
lib_file <- file.path(root_dir, "code", "00_tree_ipf_lib.R")
source(lib_file)
suppressPackageStartupMessages(library(arrow))
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else 4L
raw <- as.data.table(read_parquet(file.path(root_dir, "data", "physionet_ihd.parquet")))
v <- c("age", "female", "hr_max", "sbp_min", "temp_max", "gcs_min", "bun_max", "creat_max", "wbc_max", "mechvent")
s <- na.omit(raw[, c("y", v), with = FALSE])
X <- as.matrix(data.frame(age10 = s$age / 10, female = s$female, hr10 = s$hr_max / 10, sbp10 = s$sbp_min / 10,
                          temp_max = s$temp_max, gcs_min = s$gcs_min, bun10 = s$bun_max / 10,
                          creat_max = s$creat_max, wbc10 = s$wbc_max / 10, mechvent = s$mechvent))
set.seed(1001L)
gbt <- fit_cv_gbt(X, as.integer(s$y), "binomial", B_max = 160L, lr = 0.06, maxdepth = 3L,
                  minbucket = 20L, subsample = 0.80, lambda = 2.0, nfolds = 5L)
jobs <- rbind(CJ(M = c(5000L, 20000L), iters = 150L, grid = 1:20), CJ(M = 20000L, iters = 500L, grid = 1:20))
cl <- makeCluster(workers)
clusterCall(cl, function(p) invisible(.libPaths(p)), .libPaths())
clusterExport(cl, c("lib_file", "gbt", "jobs"))
clusterEvalQ(cl, { suppressPackageStartupMessages(library(data.table)); source(lib_file); NULL })
res <- rbindlist(parLapplyLB(cl, seq_len(nrow(jobs)), function(i) {
  set.seed(7000L + jobs$grid[i])
  f <- tree_ipf(gbt, M = jobs$M[i], alpha = 0.02, max_iter = jobs$iters[i])
  data.table(M = jobs$M[i], iters = jobs$iters[i], grid = jobs$grid[i], term = names(f$est),
             est = f$est, se = f$se, iter_used = f$iter, kl = f$kl)
}))
stopCluster(cl)
fwrite(res, file.path(root_dir, "results", "checks_grid_physionet_followup_raw.csv"))
cat("follow-up done\n")
