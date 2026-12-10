# ==============================================================================
# 18_rho09_summary.R  --  Study 1 at rho = 0.9,
# next to the published rho = 0.7 cells at the same n. Writes
# results/sim_S1_rho09_performance.csv and results/sim_S1_rho09_compare.csv
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
Sys.setenv(TREEIPF_ROOT = Sys.getenv("TREEIPF_ROOT", "."))
source("code/10_summarise_results.R")

s9 <- summarise_study("S1_rho09")
fwrite(s9$perf, file.path(res_dir, "sim_S1_rho09_performance.csv"))
if (!is.null(s9$decomp)) fwrite(s9$decomp, file.path(res_dir, "sim_S1_rho09_decomposition.csv"))
if (!is.null(s9$info)) fwrite(s9$info, file.path(res_dir, "sim_S1_rho09_info.csv"))

s1 <- fread(file.path(res_dir, "sim_S1_performance.csv"))
both <- rbind(s1[rho == 0.7 & n %in% c(600, 1500)], s9$perf, fill = TRUE)
cmp <- both[method %in% c("TreeIPF", "Oracle", "Oracle-interior", "Ensemble on true X",
                          "A:marginal|trim|rootn", "A:uniform|full|grid") &
              term %in% paste0("X", 1:5),
            .(family, n, rho, method, term, R, n_na,
              rel_bias = round(100 * rel_bias), se_sd = round(se_sd, 2),
              coverage = round(coverage, 2), reject = round(reject, 3))]
setorder(cmp, family, term, method, n, rho)
fwrite(cmp, file.path(res_dir, "sim_S1_rho09_compare.csv"))
print(cmp[method == "TreeIPF"], nrows = 200)
if (!is.null(s9$info)) print(s9$info[, .(family, n, rho12 = round(rho12, 2), B = round(B))])
