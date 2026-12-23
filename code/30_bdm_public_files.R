# ==============================================================================
# 30_bdm_public_files.R  --  model files published by other groups
# rules: rules/Rules of the later studies.md (written before the files were downloaded)
#
#   step 1  cohort size and rebuilt means from the files only  -> results/bdm_public_rebuilt.csv
#   step 2  comparison with the published numbers              -> results/bdm_public_compare.csv
#           (data/public_models/published_numbers.csv, collected without sight of step 1)
#   step 3  correlations and coefficients where the patient records are public or a
#           regression on the same people is published         -> results/bdm_public_cor.csv, _coef.csv
#
# the files are not redistributed; addresses and check sums: data/public_models/SHA256SUMS.txt
# usage: Rscript 30_bdm_public_files.R [1,2,3]
# ==============================================================================

Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/"))
root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "23_bdm_studies.R"))
pub <- file.path(root_dir, "data", "public_models"); res <- file.path(root_dir, "results"); rp <- file.path(res, "reps", "bdm_public"); dir.create(rp, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(TRUE); steps <- if (length(args)) as.integer(strsplit(args[1], ",")[[1]]) else 1:3
N_GRIDS <- 10L

# the LightGBM text is cut out of the pickle; the pickle itself is never loaded
lung_txt <- file.path(rp, "lung_model.txt")
if (!file.exists(lung_txt)) {
  b <- readBin(file.path(pub, "lung", "single_lgb.pkl"), "raw", 1e7); a <- grepRaw("tree\nversion=", b); e <- grepRaw("end of parameters", b, offset = a)
  writeBin(b[a:(e + 16L)], lung_txt)
}
param <- function(path, k) { x <- readLines(path, warn = FALSE); h <- grep(paste0("^\\[", k, ": "), x, value = TRUE); if (length(h)) sub("\\]$", "", sub(paste0("^\\[", k, ": "), "", h[1])) else NA_character_ }
lgb <- function(...) file.path(pub, ...)

# subsample: from the file when it is stored there (LightGBM), else from the repository or paper
XGB_SUB <- list(covid_za = 1, diabetes_cn = 0.8, liver_semantic = NA, liver_clinical = NA)
fx <- file.path(root_dir, "data", "public_models", "public_subsample.csv")           # filled in from the blind extraction
if (file.exists(fx)) { z <- fread(fx); for (i in seq_len(nrow(z))) XGB_SUB[[z$file[i]]] <- z$subsample[i] }
files <- list(
  covid_za       = list(path = lgb("covid_za", "model.json"), kind = "xgb"),
  clif           = list(path = lgb("clif", "lgbm_model_20240628-092136.txt"), kind = "lgb"),
  ecg_ai_0       = list(path = lgb("ecg_ai", "HF_LGBM010_year.txt"), kind = "lgb"), ecg_ai_1 = list(path = lgb("ecg_ai", "HF_LGBM110_year.txt"), kind = "lgb"),
  ecg_ai_2       = list(path = lgb("ecg_ai", "HF_LGBM210_year.txt"), kind = "lgb"), ecg_ai_3 = list(path = lgb("ecg_ai", "HF_LGBM310_year.txt"), kind = "lgb"),
  ecg_ai_4       = list(path = lgb("ecg_ai", "HF_LGBM410_year.txt"), kind = "lgb"),
  covid_il_all   = list(path = lgb("covid_il", "lgbm_model_all_features.txt"), kind = "lgb"), covid_il_balanced = list(path = lgb("covid_il", "lgbm_model_balanced_features.txt"), kind = "lgb"),
  diabetes_cn    = list(path = lgb("diabetes_cn", "xgboost_model.json"), kind = "xgb"),
  liver_semantic = list(path = lgb("liver", "clinical_semantic_xgboost_model.json"), kind = "xgb"), liver_clinical = list(path = lgb("liver", "clinical_only_xgboost_model.json"), kind = "xgb"),
  lung           = list(path = lung_txt, kind = "lgb"))
read_public <- function(nm) { f <- files[[nm]]; if (f$kind == "lgb") read_lightgbm(f$path) else { s <- XGB_SUB[[nm]]; tidy_xgb_thresholds(read_xgb_json(f$path, subsample = if (is.na(s)) 1 else s)) } }

# several grids for the same file, results averaged
fit_public <- function(nm) {
  f <- file.path(rp, paste0(nm, ".rds")); if (file.exists(f)) return(readRDS(f))
  fo <- read_public(nm); t0 <- proc.time()[3]
  g <- lapply(seq_len(N_GRIDS), function(k) { set.seed(770000L + k); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); r[c("est", "se", "moments", "n_splits", "routed_mass", "w_alpha", "ess", "kl", "miss_mass")] })
  o <- list(forest = fo, fits = g, sec = proc.time()[3] - t0); saveRDS(o, f); o
}

if (1L %in% steps) {
  out <- list(); sm <- list()
  for (nm in names(files)) {
    f <- files[[nm]]; o <- fit_public(nm); fo <- o$forest; roots <- vapply(fo$trees, function(t) t$size[1], 0)
    tau <- if (f$kind == "lgb") fo$hyper$subsample else XGB_SUB[[nm]]
    avg <- function(g) rowMeans(vapply(o$fits, g, numeric(length(fo$var_names))))
    out[[nm]] <- data.table(file = nm, predictor = fo$var_names, type = var_types(split_sets(fo)$sets, at_values(fo)), mean = avg(function(z) z$moments$mean), sd = avg(function(z) z$moments$sd), n_splits = o$fits[[1]]$n_splits, routed = o$fits[[1]]$routed_mass)
    sm[[nm]] <- data.table(file = nm, kind = f$kind, trees = length(fo$trees), leaves = mean(vapply(fo$trees, function(t) sum(t$feat == 0L), 0)), predictors = length(fo$var_names), split = sum(o$fits[[1]]$n_splits > 0),
      subsample = tau, first_root = roots[1], n_first = roots[1] / (if (f$kind == "xgb") sig(fo$base_score) * (1 - sig(fo$base_score)) else 1) / tau, n_hat = if (f$kind == "lgb") mean(roots) / tau else roots[1] / (sig(fo$base_score) * (1 - sig(fo$base_score))) / tau,
      start_prob = if (f$kind == "xgb") sig(fo$base_score) else NA_real_, below5 = if (f$kind == "lgb") mean(unlist(lapply(fo$trees, function(t) t$size[t$feat == 0L])) < 5) else NA_real_, missing_branch = f$kind == "lgb" && any(grepl("^decision_type=.*\\b(8|10)\\b", readLines(f$path, warn = FALSE))),
      weights = if (f$kind == "lgb") paste0("is_unbalance ", param(f$path, "is_unbalance"), ", scale_pos_weight ", param(f$path, "scale_pos_weight")) else NA_character_, ess = mean(vapply(o$fits, function(z) z$ess, 0)), kl = mean(vapply(o$fits, function(z) z$kl, 0)), w = mean(vapply(o$fits, function(z) z$w_alpha, 0)), sec = o$sec)
    cat(nm, "done\n")
  }
  fwrite(rbindlist(out), file.path(res, "bdm_public_rebuilt.csv")); s <- rbindlist(sm); fwrite(s, file.path(res, "bdm_public_summary.csv"))
  options(width = 200); print(s[, .(file, trees, leaves = round(leaves, 1), predictors, split, subsample, first_root = round(first_root, 1), n_hat = round(n_hat, 1), start_prob = signif(start_prob, 4), missing_branch, ess = round(ess), kl = signif(kl, 2), sec = round(sec))])
}
