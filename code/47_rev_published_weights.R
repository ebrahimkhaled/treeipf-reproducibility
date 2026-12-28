# ==============================================================================
# 47_rev_published_weights.R  --  share of events that a published file implies
#   1. starting value of the boosted model (first tree of LightGBM files, base_score of XGBoost files)
#   2. the two COVID-19 test files were trained with class weights (is_unbalance): mean risk over the
#      rebuilt distribution before and after the weight is undone
# -> results/rev_public_events.csv
# ==============================================================================
Sys.setenv(OMP_NUM_THREADS = "1", TREEIPF_ROOT = Sys.getenv("TREEIPF_ROOT", ".")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "23_bdm_studies.R")); source(file.path(root_dir, "code", "42_rev_lib.R"))
pub <- file.path(root_dir, "data", "public_models"); rp <- file.path(root_dir, "results", "reps", "bdm_public")
F <- list(clif = file.path(pub, "clif", "lgbm_model_20240628-092136.txt"), ecg_ai_0 = file.path(pub, "ecg_ai", "HF_LGBM010_year.txt"), ecg_ai_1 = file.path(pub, "ecg_ai", "HF_LGBM110_year.txt"),
  ecg_ai_2 = file.path(pub, "ecg_ai", "HF_LGBM210_year.txt"), ecg_ai_3 = file.path(pub, "ecg_ai", "HF_LGBM310_year.txt"), ecg_ai_4 = file.path(pub, "ecg_ai", "HF_LGBM410_year.txt"),
  covid_il_all = file.path(pub, "covid_il", "lgbm_model_all_features.txt"), covid_il_balanced = file.path(pub, "covid_il", "lgbm_model_balanced_features.txt"), lung = file.path(rp, "lung_model.txt"))
out <- lapply(names(F), function(nm) {
  fo <- readRDS(file.path(rp, paste0(nm, ".rds")))$forest; p <- sig(lgb_start(F[[nm]])); w <- as.numeric(lgb_pos_weight(F[[nm]]))
  d <- data.table(file = nm, n_hat = fo$n_hat, start_share = p, events = p * fo$n_hat, weight = w)
  if (w != 1) {
    set.seed(791001L); a <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); set.seed(791001L); b <- tree_ipf_cw(fo, w, p, M = 5000L, region = "relax", refine = N_REFINE)
    d[, `:=`(risk_as_is = sum(a$q * a$mu), risk_undone = sum(b$q * b$mu), constant = b$forest$shift, log_weight = log(w), se_ratio = median((b$se / a$se)[-1], na.rm = TRUE))]
  }
  d })
out <- rbindlist(out, fill = TRUE); x <- jsonlite::fromJSON(file.path(pub, "diabetes_cn", "xgboost_model.json"), simplifyDataFrame = FALSE)$learner$learner_model_param$base_score
out <- rbind(out, data.table(file = "diabetes_cn", n_hat = 148186, start_share = as.numeric(gsub("\\[|\\]", "", x)), events = as.numeric(gsub("\\[|\\]", "", x)) * 148186, weight = 1), fill = TRUE)
# XGBoost 2.1.4 (liver files) stores one Newton step from 0.5, which is inverted; n: the published 365 lesions
for (k in c("clinical_semantic", "clinical_only")) {
  s <- as.numeric(gsub("\\[|\\]", "", jsonlite::fromJSON(file.path(pub, "liver", paste0(k, "_xgboost_model.json")), simplifyDataFrame = FALSE)$learner$learner_model_param$base_score)); s <- 0.5 + qlogis(s) / 4
  out <- rbind(out, data.table(file = paste0("liver_", sub("clinical_only", "clinical", sub("clinical_semantic", "semantic", k))), n_hat = 365, start_share = s, events = s * 365, weight = 1), fill = TRUE)
}
fwrite(out, file.path(root_dir, "results", "rev_public_events.csv")); options(width = 200); print(out)
