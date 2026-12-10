# Share of the rebuilt mass that lies inside the fitting region, PhysioNet audit.
# Rebuilds the 50 audit ensembles (same seeds as 02_run_clinical_studies.R) and
# records w_alpha at the trimming budget of the paper (0.05) on one grid.
# Output: results/physionet_inside_mass.csv
#
# Usage: Rscript code/19b_physionet_inside_mass.R [workers]

root_dir <- Sys.getenv("TREEIPF_ROOT", ".")
clin_file <- file.path(root_dir, "code", "02_run_clinical_studies.R")
args <- commandArgs(trailingOnly = TRUE)
n_workers <- if (length(args) >= 1) as.integer(args[1]) else 4L

inside_mass <- function(seed) {
  source(clin_file)
  out <- tryCatch({
    dat <- load_physionet(); cfg <- AUDIT$PhysioNet
    X <- as.matrix(dat$X); y <- dat$y
    set.seed(1000L + seed)
    gl <- ipd_glm(X, y, "binomial")   # same RNG path as the audit
    gbt <- fit_cv_gbt(X, y, "binomial", B_max = cfg$B_max, lr = cfg$lr, maxdepth = 3L,
                      minbucket = cfg$minbucket, subsample = 0.80, lambda = 2.0, nfolds = 5L)
    ft <- tree_ipf(gbt, M = cfg$M, alpha = 0.05)
    data.frame(seed = seed, B = length(gbt$trees), n_hat = gbt$n_hat, w_alpha = ft$w_alpha, error = NA)
  }, error = function(e) data.frame(seed = seed, B = NA, n_hat = NA, w_alpha = NA, error = conditionMessage(e)))
  out
}

library(parallel)
cl <- makeCluster(n_workers)
clusterExport(cl, c("clin_file", "root_dir"))
res <- do.call(rbind, parLapplyLB(cl, 1:50, inside_mass, chunk.size = 1))
stopCluster(cl)

out_dir <- file.path(root_dir, "results")
write.csv(res, file.path(out_dir, "physionet_inside_mass.csv"), row.names = FALSE)
cat(sprintf("errors: %d; median share inside the region %.3f (10th-90th percentile %.3f-%.3f)\n",
            sum(!is.na(res$error)), median(res$w_alpha, na.rm = TRUE),
            quantile(res$w_alpha, 0.1, na.rm = TRUE), quantile(res$w_alpha, 0.9, na.rm = TRUE)))
