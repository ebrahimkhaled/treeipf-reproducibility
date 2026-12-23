# ==============================================================================
# 30b_bdm_public_compare.R  --  published model files against what their authors published
# rules: rules/Rules of the later studies.md; needs step 1 of 30_bdm_public_files.R
#
#   size   cohort size read from every file against the published training size
#   means  rebuilt predictor means against published ones (data/public_models/published_numbers.csv,
#          collected without sight of the files)
#   rows   Israel and lung nodules: means and correlations of the public patient records
#   coef   lung nodules: coefficients against a logistic regression on the public rows, 30 refits
#   dcoef  diabetes: coefficients against the published logistic regression on the same people, 30 refits
#
# usage: Rscript 30b_bdm_public_compare.R <part[,part]> [workers] [name of the outcome column, for coef]
# ==============================================================================

Sys.setenv(TREEIPF_ROOT = normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")); root_dir <- Sys.getenv("TREEIPF_ROOT")
source(file.path(root_dir, "code", "23_bdm_studies.R")); me_file <- file.path(root_dir, "code", "30b_bdm_public_compare.R")
pub <- file.path(root_dir, "data", "public_models"); res <- file.path(root_dir, "results"); rp <- file.path(res, "reps", "bdm_public")
get_fit <- function(nm) readRDS(file.path(rp, paste0(nm, ".rds")))
pooled <- function(o) { p <- length(o$forest$var_names); a <- function(g) rowMeans(vapply(o$fits, g, numeric(p)))
  list(mean = a(function(z) z$moments$mean), sd = a(function(z) z$moments$sd), cor = Reduce(`+`, lapply(o$fits, function(z) z$moments$cor)) / length(o$fits), used = o$fits[[1]]$n_splits > 0,
       est = rowMeans(vapply(o$fits, function(z) z$est, numeric(p + 1))), se = sqrt(rowMeans(vapply(o$fits, function(z) z$se^2, numeric(p + 1))) + apply(vapply(o$fits, function(z) z$est, numeric(p + 1)), 1, var) / length(o$fits))) }
co_mass <- function(fo) { p <- length(fo$var_names); S <- matrix(0, p, p)
  for (tr in fo$trees) { K <- length(tr$feat); on <- matrix(FALSE, K, p)
    for (i in seq_len(K)) if (tr$feat[i] > 0L) { fl <- on[i, ]; fl[tr$feat[i]] <- TRUE; on[tr$left[i], ] <- fl; on[tr$right[i], ] <- fl }
    lv <- which(tr$feat == 0L); O <- on[lv, , drop = FALSE] * 1; S <- S + crossprod(O, O * (tr$size[lv] / tr$size[1])) }
  S / length(fo$trees) }
ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }

read_israel <- function() {
  z <- file.path(pub, "covid_il", "corona_tested_individuals_ver_006.english.csv.zip"); td <- tempfile("il"); dir.create(td); on.exit(unlink(td, recursive = TRUE)); unzip(z, exdir = td)
  d <- fread(list.files(td, full.names = TRUE)[1], colClasses = "character"); d <- d[test_date >= "2020-03-22" & test_date <= "2020-03-31"]
  b <- function(v, one, zero) ifelse(v %in% one, 1, ifelse(v %in% zero, 0, NA))
  d[, .(Cough = b(cough, "1", "0"), Fever = b(fever, "1", "0"), Sore_throat = b(sore_throat, "1", "0"), Shortness_of_breath = b(shortness_of_breath, "1", "0"), Headache = b(head_ache, "1", "0"),
        `Age_60+` = b(age_60_and_above, "Yes", "No"), Male = b(gender, "male", "female"), Contact_with_confirmed = b(test_indication, "Contact with confirmed", c("Other", "Abroad")), y = b(corona_result, "positive", c("negative", "other")))]
}
read_lung <- function() { x <- as.data.table(readxl::read_excel(file.path(pub, "lung", "train_data.xlsx"))); x }

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); parts <- strsplit(a[1], ",")[[1]]; workers <- if (length(a) > 1) as.integer(a[2]) else 4L; options(width = 170)
  if ("rows" %in% parts) {
    out <- list(); me <- list()
    il <- read_israel(); lu <- read_lung(); nm_l <- get_fit("lung")$forest$var_names; key <- function(s) tolower(gsub("[^A-Za-z0-9]+", "_", s)); names(lu) <- key(names(lu))
    X <- list(covid_il_all = as.matrix(il[, !"y"]), covid_il_balanced = as.matrix(il[, !"y"]), lung = { m <- as.matrix(lu[, key(nm_l), with = FALSE]); colnames(m) <- nm_l; m })
    for (f in names(X)) { o <- get_fit(f); q <- pooled(o); v <- o$forest$var_names[q$used]; Z <- X[[f]][, v]; storage.mode(Z) <- "double"; ec <- cor(Z, use = "pairwise.complete.obs"); i <- match(v, o$forest$var_names); rc <- q$cor[i, i]; up <- upper.tri(ec); cs <- co_mass(o$forest)[i, i]
      out[[f]] <- data.table(file = f, pair = outer(v, v, paste, sep = ":")[up], emp = ec[up], rec = rc[up], cos = cs[up]); s <- apply(Z, 2, sd, na.rm = TRUE)
      me[[f]] <- data.table(file = f, predictor = v, n = nrow(Z), true = colMeans(Z, na.rm = TRUE), sd = s, rebuilt = q$mean[i], rsd = q$sd[i])
      cat(f, ": rows", nrow(Z), " file says", o$forest$n_hat, "| mean abs error of means (SD)", round(mean(abs(me[[f]]$rebuilt - me[[f]]$true) / s), 3), "| correlations: r", round(cor(ec[up], rc[up]), 2), " MAE", round(mean(abs(ec[up] - rc[up])), 3), " largest true |r|", round(max(abs(ec[up])), 2), "\n") }
    fwrite(rbindlist(out), file.path(res, "bdm_public_cor.csv")); fwrite(rbindlist(me), file.path(res, "bdm_public_rows_means.csv")); print(rbindlist(me)[, .(file, predictor, true = round(true, 3), rebuilt = round(rebuilt, 3), sd = round(sd, 3), rsd = round(rsd, 3))])
  }
  if ("means" %in% parts) {
    # margins fixed before the download: 0.1 published SD, 5 percentage points for yes/no predictors
    p <- fread(file.path(root_dir, "data", "public_models", "published_numbers.csv"))[!is.na(value)]; b <- fread(file.path(res, "bdm_public_rebuilt.csv")); sm <- fread(file.path(res, "bdm_public_summary.csv"))
    src <- c(covid_za = "covid_za", clif = "clif", setNames(rep("ecg_ai", 5), paste0("ecg_ai_", 0:4)), covid_il_all = "covid_il_all_features", covid_il_balanced = "covid_il_balanced_features", diabetes_cn = "diabetes_cn", liver_semantic = "liver_clinical_semantic", liver_clinical = "liver_clinical_only", lung = "lung")
    # South Africa: the seven numeric inputs, identified by the range of their splits
    za <- c(f16 = "Age", f2 = "rr", f3 = "hr", f4 = "temperature", f5 = "sbp", f6 = "saturation", f7 = "f7"); b[file == "covid_za", predictor := ifelse(predictor %in% names(za), za[predictor], NA_character_)]
    b[, source := src[file]]; b <- b[n_splits > 0]          # a predictor that is never split has no rebuilt mean
    m <- merge(b[!is.na(predictor)], p[, .(source, predictor, ptype = type, value, psd = sd)], by = c("source", "predictor"))
    m[, `:=`(pub = ifelse(ptype == "percent", value / 100, value))]; m[, yn := ptype == "percent" | (is.na(psd) & predictor %in% c("current_smoker", "former_smoker"))]
    m[, unit := ifelse(is.na(psd), sd, psd)]; m[, `:=`(diff = mean - pub, dsd = abs(mean - pub) / unit)]; m[, agree := ifelse(yn, abs(diff) <= 0.05, dsd <= 0.1)]
    fwrite(m[, .(file, predictor, yes_no = yn, published = pub, published_sd = psd, rebuilt = mean, rebuilt_sd = sd, difference = diff, difference_sd = dsd, agree, n_splits)], file.path(res, "bdm_public_compare.csv"))
    r <- m[, .(k = .N, ok = sum(agree), med = median(dsd), worst = max(dsd), who = predictor[which.max(dsd)]), by = file]; r <- merge(r, sm[, .(file, trees, split, predictors, subsample, n_hat, first_root, start_prob)], by = "file"); print(r)
    n_pub <- c(covid_za = 282051, clif = 17139, setNames(rep(9352, 5), paste0("ecg_ai_", 0:4)), covid_il_all = 41465, covid_il_balanced = 41465, diabetes_cn = 148283, liver_semantic = 365, liver_clinical = 365, lung = 1810); r[, n_pub := n_pub[file]]
    fwrite(r, file.path(res, "bdm_public_table.csv")); cat("all files: compared", sum(r$k), " agree", sum(r$ok), " median difference", round(median(m$dsd), 3), "SD; within 0.3 SD:", sum(m$dsd <= 0.3), "\n")
    big <- function(x) ifelse(is.na(x), "?", gsub(",", "\\,", format(round(x), big.mark = ",", trim = TRUE), fixed = TRUE))      # no commas in the numbers of a main table
    lab <- c(clif = "Death in intensive care \\cite{Rojas2025CLIF}", ecg = "Heart failure \\cite{Akbilgic2021ECGAI}", covid_za = "COVID-19, South Africa \\cite{Fuller2023WesternCape}", covid_il_all = "COVID-19 test, 8 predictors \\cite{Zoabi2021COVID}", covid_il_balanced = "COVID-19 test, 5 predictors \\cite{Zoabi2021COVID}", lung = "Lung nodules \\cite{Lung2026Zenodo}", liver_semantic = "Liver nodules, with imaging \\cite{Yuce2026Liver}", liver_clinical = "Liver nodules, clinical \\cite{Yuce2026Liver}", diabetes_cn = "Diabetes \\cite{Diabetes2026GitHub}")
    e <- r[grepl("^ecg", file)]; r2 <- rbind(r[!grepl("^ecg", file)], data.table(file = "ecg", k = sum(e$k), ok = sum(e$ok), med = median(m[grepl("^ecg", file)]$dsd), worst = max(e$worst), who = e$who[which.max(e$worst)], trees = NA, split = e$split[1], predictors = e$predictors[1], subsample = e$subsample[1], n_hat = e$n_hat[1], first_root = NA, start_prob = NA, n_pub = 9352), fill = TRUE)
    kind <- c(clif = "LightGBM", ecg = "LightGBM ($\\times5$)", covid_za = "XGBoost", covid_il_all = "LightGBM", covid_il_balanced = "LightGBM", lung = "LightGBM", liver_semantic = "XGBoost", liver_clinical = "XGBoost", diabetes_cn = "XGBoost"); r2 <- r2[match(names(lab), file)]
    L <- c("\\begin{table*}[!t]", "\\caption{Cohorts read from model files that other groups published}\\label{tab:public}", "\\footnotesize\\setlength{\\tabcolsep}{2pt}", "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}llrrrrrr@{}}", "\\toprule",
      " & & & \\multicolumn{2}{c}{Cohort size} & \\multicolumn{3}{c}{Predictor means} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(l){6-8}", "Outcome and source & File & Trees & published & from file & agree & median & largest \\\\", "\\midrule",
      vapply(seq_len(nrow(r2)), function(i) with(r2[i], paste(lab[file], kind[file], if (file == "ecg") paste(range(e$trees), collapse = "--") else trees, if (file %in% c("ecg", "covid_il_all", "covid_il_balanced")) paste0(big(n_pub), "$^{a}$") else big(n_pub), if (is.na(n_hat)) "--$^{b}$" else if (file == "covid_za") paste0(big(n_hat), "$^{c}$") else big(n_hat), sprintf("%d of %d", ok, k), sprintf("%.2f", med), sprintf("%.2f", worst), sep = " & ")), "") |> paste("\\\\"), "\\botrule", "\\end{tabular*}",
      "\\par\\vspace{2pt}\\noindent{\\scriptsize Published: number of patients (or admissions, lesions) used for training. Predictor means: number of rebuilt means that agree with the published value, within 0.1 SD or, for yes/no predictors, within 5 percentage points (margins fixed before the files were downloaded), out of the predictors with a published value; median and largest absolute difference in SD units. The published summaries describe the training set for the intensive care, diabetes, liver and lung files, and a larger group that contains it for the others (Additional file~1, Table~\\ref{SUPpublic}). $^{a}$Computed from the described split of the data. $^{b}$The row-subsampling fraction was not published; with 365 lesions the root covers imply 0.76 and 0.66. $^{c}$Exactly twice the published number. The publication does not name the 17 inputs of this file; the seven numeric ones could be matched. The clinical liver file consists of trees with a single split.}", "\\end{table*}")
    dir.create(file.path(root_dir, "tables"), showWarnings = FALSE); writeLines(L, file.path(root_dir, "tables", "tab_public.tex"))
  }
  if ("coef" %in% parts) {
    # lung nodules: logistic regression without penalty on the public rows; bootstrap with the settings printed in the file
    lu <- read_lung(); o <- get_fit("lung"); fo <- o$forest; nm <- fo$var_names; key <- function(s) tolower(gsub("[^A-Za-z0-9]+", "_", s)); names(lu) <- key(names(lu)); X <- as.matrix(lu[, key(nm), with = FALSE]); colnames(X) <- nm
    yc <- setdiff(names(lu), c(key(nm), "id", "no", "patient_id")); cat("other columns:", yc, "\n"); y <- as.integer(lu[[a[3]]]); stopifnot(!anyNA(X), all(y %in% 0:1)); g <- ipd_glm(X, y, "binomial"); q <- pooled(o)
    set.seed(781001L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); par <- list(objective = "binary", learning_rate = 0.01, num_leaves = 15L, max_depth = 3L, min_data_in_leaf = 20L, feature_fraction = 0.7, bagging_fraction = 1, bagging_freq = 0L, num_threads = 1L, verbosity = -1L)
    cl <- makeCluster(workers); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL }); clusterExport(cl, c("fo", "r", "par"))
    dr <- parLapplyLB(cl, 1:30, function(b) { set.seed(782000L + b); i <- sample.int(nrow(r$Z), fo$n_hat, TRUE, prob = r$q); yb <- rbinom(length(i), 1, r$mu[i]); f <- tempfile(fileext = ".txt")
      m <- lightgbm::lgb.train(c(par, seed = b), lightgbm::lgb.Dataset(r$Z[i, , drop = FALSE], label = yb), nrounds = 300L); lightgbm::lgb.save(m, f); e <- tree_ipf2(read_lightgbm(f), M = 2500L, region = "relax", refine = N_REFINE)$est; unlink(f); e }, chunk.size = 1); stopCluster(cl)
    D <- do.call(rbind, dr); k <- colSums(!is.na(D)); b <- colMeans(D, na.rm = TRUE) - r$est; b[k < 10] <- 0; s <- pmax(apply(D, 2, sd, na.rm = TRUE), q$se); s[k < 10] <- q$se[k < 10]
    d <- data.table(file = "lung", term = names(g$est), glm = g$est, glm_se = g$se, est = q$est, se = q$se, est_bc = q$est - b, se_bc = s, sd = c(NA, apply(X, 2, sd)), splits = c(NA, o$fits[[1]]$n_splits)); fwrite(d, file.path(res, "bdm_public_coef_lung.csv")); print(d[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
    z <- d[-1]; ty <- var_types(split_sets(fo)$sets, at_values(fo)); z[, sd := ifelse(ty == "binary", 1, sd)]; cat("lung: concordance before", round(ccc(z$est * z$sd, z$glm * z$sd), 2), " after", round(ccc(z$est_bc * z$sd, z$glm * z$sd), 2), "| same sign", sum(sign(z$est) == sign(z$glm), na.rm = TRUE), "of", nrow(z), "| inside before", sum(abs(z$est - z$glm) < 1.96 * z$se), " after", sum(abs(z$est_bc - z$glm) < 1.96 * z$se_bc), "\n")
  }
  if ("dcoef" %in% parts) {
    # diabetes: the source publishes a logistic regression with the same 13 predictors on the same 148,283 people;
    # refits with the settings in the source's training script (359 trees, depth 3, rate 0.03, rows 0.8, columns 0.8, min. cover 5)
    o <- get_fit("diabetes_cn"); fo <- o$forest; nm <- fo$var_names; q <- pooled(o); j <- jsonlite::fromJSON(file.path(pub, "diabetes_cn", "logistic_3y.json"))
    g <- unlist(j$coefficients)[nm]; ci <- t(vapply(j$odds_ratio_95ci[nm], function(v) log(as.numeric(v)), c(0, 0))); gs <- (ci[, 2] - ci[, 1]) / (2 * qnorm(0.975)); stopifnot(max(abs(rowMeans(ci) - g)) < 1e-6)
    par <- list(objective = "binary:logistic", eta = 0.03, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5, tree_method = "hist", nthread = 1)
    set.seed(783001L); r <- tree_ipf2(fo, M = 5000L, region = "relax", refine = N_REFINE); n <- round(fo$n_hat); t0 <- proc.time()[3]
    cl <- makeCluster(workers); clusterExport(cl, "me_file"); clusterEvalQ(cl, { source(me_file); NULL }); clusterExport(cl, c("r", "par", "n"))
    dr <- parLapplyLB(cl, 1:30, function(b) { f <- file.path(rp, sprintf("boot_diabetes_%02d.rds", b)); if (file.exists(f)) return(readRDS(f)); set.seed(784000L + b); i <- sample.int(nrow(r$Z), n, TRUE, prob = r$q); yb <- rbinom(n, 1, r$mu[i])
      m <- xgb.train(c(par, seed = b), xgb.DMatrix(r$Z[i, , drop = FALSE], label = yb), nrounds = 359L, verbose = 0); e <- tree_ipf2(xgb_to_forest(m, 0.8), M = 2500L, region = "relax", refine = N_REFINE)$est; saveRDS(e, f); e }, chunk.size = 1); stopCluster(cl)
    D <- do.call(rbind, dr); k <- colSums(!is.na(D)); b <- colMeans(D, na.rm = TRUE) - r$est; b[k < 10] <- 0; s <- pmax(apply(D, 2, sd, na.rm = TRUE), q$se); s[k < 10] <- q$se[k < 10]
    d <- data.table(file = "diabetes_cn", term = c("(Intercept)", nm), glm = c(j$intercept_original, g), glm_se = c(NA, gs), est = q$est, se = q$se, est_bc = q$est - b, se_bc = s, sd = c(NA, q$sd), splits = c(NA, o$fits[[1]]$n_splits)); fwrite(d, file.path(res, "bdm_public_coef_diabetes.csv")); print(d[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
    z <- d[-1]; ty <- var_types(split_sets(fo)$sets, at_values(fo)); z[, sd := ifelse(ty == "binary", 1, sd)]; cc <- function(z) c(ccc(z$est * z$sd, z$glm * z$sd), ccc(z$est_bc * z$sd, z$glm * z$sd)); cat("diabetes: concordance before and after", round(cc(z), 3), "| without glucose", round(cc(z[term != "fpg"]), 3), "| same sign", sum(sign(z$est) == sign(z$glm)), sum(sign(z$est_bc) == sign(z$glm)), "of", nrow(z),
      "| inside", sum(abs(z$est - z$glm) < 1.96 * z$se), sum(abs(z$est_bc - z$glm) < 1.96 * z$se_bc), "| seconds", round(proc.time()[3] - t0), "\n")
  }
}
