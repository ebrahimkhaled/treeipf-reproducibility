# ==============================================================================
# 27_bdm_tables.R  --  tables of the article and of Additional file 1, written from the result files
# output: tables/. Tables S1 to S20 keep their numbers; the new ones follow.
# usage: Rscript 27_bdm_tables.R
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
Sys.setenv(TREEIPF_ROOT = root_dir)
# helpers and labels of 11_make_tables.R, without its final loop
for (e in parse(file.path(root_dir, "code", "11_make_tables.R"))) if (!(is.call(e) && identical(e[[1]], as.name("for")))) eval(e, globalenv())
tab_dir <- file.path(root_dir, "tables"); dir.create(tab_dir, showWarnings = FALSE)
X4 <- paste0("X", 1:4); rng <- function(x, d = 0) if (all(is.na(x))) "--" else { a <- nz(formatC(100 * range(x, na.rm = TRUE), format = "f", digits = d)); if (a[1] == a[2]) a[1] else paste0(a[1], "--", a[2]) }
append_tab <- function(parts, name) { write_tab(unlist(lapply(parts, function(f) readLines(file.path(tab_dir, f)))), name); file.remove(file.path(tab_dir, setdiff(parts, name))) }
one <- function(d, ...) longtab(d, ...)

# ---- main text: methods that use the same file (Study 1) ------------------------------------------
tab_rivals <- function() {
  p <- rbind(rd("sim_S1_performance.csv")[, .(family, n, rho, method, term, rel_bias, rmse, se_sd, coverage, reject)],
             rd("bdm_rivals_performance.csv")[method != "TreeIPF", .(family, n, rho, method, term, rel_bias, rmse, se_sd, coverage, reject)], fill = TRUE)
  m <- data.table(method = c("Oracle", "TreeIPF", "A:marginal|trim|rootn", "Table 1 design", "PD", "ALE", "Recursion PD", "Leaf-box mixture", "A:uniform|trim|rootn", "A:uniform|full|grid"),
    lab = c("Full-data regression", "\\TreeIPF{}", "Marg-IPF", "Baseline-table method", "PD slope", "ALE slope", "Recursion PD", "Leaf-box mixture", "Unif-size", "Naive-Unif"),
    law = c("the patient data", "joint, from all trees", "product of its marginals", "published means and SDs", "joint, from all trees", "joint, from all trees", "tree by tree", "tree by tree", "uniform", "uniform"), own_se = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE))
  L <- c("\\begin{table*}[!t]", "\\caption{Comparison of methods that use the same model file (Study~1, before bootstrap correction)}\\label{tab:rivals}", "\\footnotesize\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}llrrrrr@{}}", "\\toprule",
         " & & & & SE/SD, & Coverage: & Type I \\\\",
         "Method & Predictor distribution & Bias \\% & RMSE & $\\rho=0.7$ & median (lowest) & error, \\% \\\\")
  for (fam in c("gaussian", "binomial")) {
    L <- c(L, "\\midrule", sprintf("\\multicolumn{7}{@{}l}{\\textit{%s outcome}} \\\\", c(gaussian = "Continuous", binomial = "Binary")[fam]))
    for (k in seq_len(nrow(m))) {
      a <- p[family == fam & method == m$method[k] & term %in% X4]; z <- p[family == fam & method == m$method[k] & term == "X5"]
      s7 <- a[rho == 0.7 & term %in% c("X1", "X2")]
      L <- c(L, paste(m$lab[k], m$law[k], neg(pct(median(a$rel_bias))), f3(median(a$rmse), 3), if (m$own_se[k]) f3(median(s7$se_sd), 2) else "--",
                      if (m$own_se[k]) sprintf("%s (%s)", f3(median(a$coverage), 2), f3(min(a$coverage), 2)) else "--", if (m$own_se[k]) rng(z$reject, 1) else "--", sep = " & ") |> paste("\\\\"))
    }
  }
  L <- c(L, "\\botrule", "\\end{tabular*}",
         "\\par\\vspace{2pt}\\noindent{\\scriptsize Full-data regression: fitted to the patient data, for reference. Bias, RMSE and coverage: medians over nine settings and the four predictors with an effect (lowest coverage in brackets). SE/SD: mean estimated SE divided by the empirical SD of the estimates at $\\rho=0.7$, median over the correlated pair $X_1$, $X_2$ and three cohort sizes. Type I error: range over nine settings (nominal 5\\%). PD, ALE and recursion PD have no SE of their own. 200 cohorts per setting. Results by setting: Additional file~1, Tables~S1 and \\ref{SUPrivals}.}",
         "\\end{table*}")
  write_tab(L, "tab_rivals.tex")
}

# ---- main text: library files with and without bootstrap --------------------------------------------
tab_libs_boot <- function() {
  p <- rd("bdm_libs_performance.csv"); inf <- rd("bdm_libs_info.csv"); o <- rd("sim_S7_libraries.csv")
  if (is.null(p)) return(invisible())
  lib <- c(XGBoost = "XGBoost", LightGBM = "LightGBM", sklearn = "scikit-learn", ranger = "ranger")
  L <- c("\\begin{table*}[!t]", "\\caption{Files written by four libraries, before and after bootstrap correction (Study~7)}\\label{tab:libs}", "\\footnotesize\\setlength{\\tabcolsep}{2pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}llrrrrrrrrr@{}}", "\\toprule",
         " & & & \\multicolumn{3}{c}{Before correction} & \\multicolumn{4}{c}{After correction} & \\\\", "\\cmidrule(lr){4-6}\\cmidrule(lr){7-10}",
         "Outcome & File & $\\hat n$ (SD) & Bias \\% & Coverage & Type I & Bias \\% & Coverage & Lowest & Type I & RMSE ratio \\\\", "\\midrule")
  for (fam in c("gaussian", "binomial")) {
    for (k in seq_along(lib)) {
      a <- p[family == fam & setting == names(lib)[k] & method == "TreeIPF"]; b <- p[family == fam & setting == names(lib)[k] & method == "TreeIPF + bootstrap"]
      if (!nrow(a)) next
      i <- inf[family == fam & setting == names(lib)[k] & method == "TreeIPF"]
      A <- a[term %in% X4]; B <- b[term %in% X4]; rr <- merge(A[, .(term, r0 = rmse)], B[, .(term, r1 = rmse)], by = "term")
      L <- c(L, paste(if (k == 1) fam_lab[fam] else "", lib[k], sprintf("%s (%s)", f3(i$n_hat_mean, 0), f3(i$n_hat_sd, 0)), neg(pct(median(A$rel_bias))), f3(median(A$coverage), 2), f3(a[term == "X5"]$reject, 2),
                      neg(pct(median(B$rel_bias))), f3(median(B$coverage), 2), f3(min(B$coverage), 2), f3(b[term == "X5"]$reject, 2), f3(median(rr$r1 / rr$r0), 2), sep = " & ") |> paste("\\\\"))
    }
    if (fam == "gaussian") L <- c(L, "\\midrule")
  }
  L <- c(L, "\\botrule", "\\end{tabular*}",
         "\\par\\vspace{2pt}\\noindent{\\scriptsize $n=1500$, $\\rho=0.4$, 100 cohorts per row, 30 refits by the same library. $\\hat n$: cohort size read from the file. Bias, coverage and RMSE ratio (after/before): medians over the four predictors with an effect; Lowest: lowest of the four coverages. Type I: rejection rate for the null predictor $X_5$. Monte Carlo SE of a coverage near 0.95: 0.022. All predictors one by one: Additional file~1, Table~\\ref{SUPlibs}.}",
         "\\end{table*}")
  write_tab(L, "tab_libs_boot.tex")
}

# ---- main text: what files with default settings disclose ------------------------------------------------
tab_default <- function() {
  d <- rd("bdm_default_files.csv"); if (is.null(d)) return(invisible())
  lib <- c(sklearn = "scikit-learn", ranger = "ranger", LightGBM = "LightGBM", XGBoost = "XGBoost")
  d[, cohort := factor(cohort, c("PhysioNet", "Pima"))]; d[, library := factor(library, names(lib))]; setorder(d, cohort, library)
  L <- c("\\begin{table*}[!t]", "\\caption{Cohort statistics disclosed by files with default training settings}\\label{tab:default}", "\\footnotesize\\setlength{\\tabcolsep}{2pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}llrrrrrrr@{}}", "\\toprule",
         " & & & Leaves & \\multicolumn{2}{c}{Leaves (\\%) with} & \\multicolumn{2}{c}{Error of means (SD)} & Correlations: \\\\", "\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
         "Data & File & $\\hat n$ & per tree & 1 patient & $<5$ & counts & splits only & Pearson $r$ \\\\", "\\midrule")
  for (k in seq_len(nrow(d))) { r <- d[k]; first <- k == 1 || d$cohort[k - 1] != r$cohort
    if (first && k > 1) L <- c(L, "\\midrule")
    L <- c(L, paste(if (first) sprintf("%s ($n=%s$)", r$cohort, sub(",", "\\,", format(r$n, big.mark = ","), fixed = TRUE)) else "", lib[as.character(r$library)], sub(",", "\\,", format(r$n_hat, big.mark = ","), fixed = TRUE), f3(r$leaves, 0), pct(r$single, 0), pct(r$below5, 0), f3(r$mae_mean, 2), f3(r$mae_split, 2), f3(r$cor_r, 2), sep = " & ") |> paste("\\\\")) }
  L <- c(L, "\\botrule", "\\end{tabular*}",
         "\\par\\vspace{2pt}\\noindent{\\scriptsize One file per row, trained with the default settings of the library (100 trees; ranger: 500 trees, probability forest, with \\texttt{node.stats = TRUE}, which is not a default). $\\hat n$: cohort size read from the file. Error of means: mean absolute error of the predictor means in SD units, from \\TreeIPF{} with the refined grid (counts) and from the average of the split thresholds of each predictor (splits only). Correlations: agreement of the true and the rebuilt pairwise correlations. Small leaves: different patients are counted, so a patient drawn twice by the bootstrap counts once. LightGBM checks its minimum leaf size of 20 on estimated counts, so smaller leaves occur. In the default forests of PhysioNet, 13\\% (scikit-learn) and 9\\% (ranger) of the training mass lay in leaves that no grid point reached.}",
         "\\end{table*}")
  write_tab(L, "tab_default.tex")
}

# ---- Additional file 1, new tables ----------------------------------------------------------------------
new_tabs <- list(
  decomposition = function() {
    d <- rd("sim_S1_decomposition.csv")[term %in% X4]; tg <- unique(rd("sim_S1_performance.csv")[method == "TreeIPF", .(family, term, target)])
    d <- merge(d, tg, by = c("family", "term")); d[, `:=`(e = ensemble_part / target, r = reconstruction_part / target)]
    s <- d[, .(e = median(e), el = min(e), eh = max(e), r = median(r), rl = min(r), rh = max(r)), by = .(family, term)]; s[, family := factor(fam_lab[family], fam_lab)]; setorder(s, family, term)
    s[, `:=`(a = neg(pct(e)), b = sprintf("%s to %s", neg(pct(el)), neg(pct(eh))), c = neg(pct(r)), d = sprintf("%s to %s", neg(pct(rl)), neg(pct(rh))), family = as.character(family))]
    one(s, c("family", "term", "a", "b", "c", "d"), c("Outcome", "Term", h2("Model part,", "median (\\%)"), "Range", h2("Rebuilding part,", "median (\\%)"), "Range"),
        "Study 1: the two parts of the bias of \\TreeIPF{}, relative to the true coefficient, over the nine settings per outcome (before correction).", "tab:Sdecomp", "tab_n_decomposition.tex", "llrrrr") },
  rho09 = function() {
    p <- rd("sim_S1_rho09_performance.csv")[method == "TreeIPF" & term != "(Intercept)"]; i <- rd("sim_S1_rho09_info.csv"); dc <- rd("sim_S1_rho09_decomposition.csv")
    p <- merge(p, i[, .(family, n, rho12)], by = c("family", "n")); p <- merge(p, dc[, .(family, n, term, ens = ensemble_part)], by = c("family", "n", "term"), all.x = TRUE)
    h <- rd("bdm_hard_performance.csv"); if (!is.null(h)) p <- merge(p, h[setting == "rho09" & method == "TreeIPF + bootstrap", .(family, n, term, bb = rel_bias, cb = coverage, rb = reject)], by = c("family", "n", "term"), all.x = TRUE) else p[, `:=`(bb = NA_real_, cb = NA_real_, rb = NA_real_)]
    p[, family := factor(fam_lab[family], fam_lab)]; setorder(p, family, n, term)
    p[, `:=`(a = neg(pct(ens / target)), b = neg(pct(rel_bias)), c = f3(coverage, 2), t = f3(ifelse(term == "X5", reject, NA), 3), r = f3(rho12, 2), b2 = neg(pct(bb)), c2 = f3(cb, 2), t2 = f3(ifelse(term == "X5", rb, NA), 3), family = as.character(family))]
    p[term == "X5", `:=`(a = "--", b = "--", b2 = "--")]
    one(p, c("family", "n", "r", "term", "a", "b", "c", "t", "b2", "c2", "t2"), c("Outcome", "$n$", h2("Rebuilt", "$\\rho$"), "Term", h2("Model", "part (\\%)"), h2("Bias", "(\\%)"), "Cover", "Type I", h2("Bias, corr.", "(\\%)"), h2("Cover,", "corr."), h2("Type I,", "corr.")),
        "Strong correlation, $\\rho=0.9$: \\TreeIPF{} before correction (200 cohorts) and after bootstrap correction (100 cohorts, two rounds of 30 refits).", "tab:Srho", "tab_n_rho09.tex", "lrrlrrrrrrr", pre = "\\setlength{\\tabcolsep}{3.5pt}") },
  power = function() {
    p <- rd("sim_S4_performance.csv")[term == "X5" & method %in% c("Oracle", "Oracle-interior", "TreeIPF", "A:marginal|trim|rootn", "A:uniform|trim|rootn", "PD")]
    w <- dcast(p, family + b5 ~ method, value.var = "reject"); w[, family := factor(fam_lab[family], fam_lab)]; setorder(w, family, b5); w[, family := as.character(family)]
    setnames(w, c("A:marginal|trim|rootn", "A:uniform|trim|rootn", "Oracle-interior"), c("mg", "un", "oi")); for (v in c("Oracle", "oi", "TreeIPF", "mg", "un", "PD")) w[, (v) := f3(get(v), 3)]; w[, b := formatC(b5, format = "f", digits = 3)]
    one(w, c("family", "b", "Oracle", "oi", "TreeIPF", "mg", "un", "PD"), c("Outcome", "$\\beta_5$", "Oracle", h2("Oracle", "inside"), "TreeIPF", "Marg-IPF", "Unif-rootn", "PD"),
        "Study 4: rejection rate of the test of $X_5$ against the size of its effect ($n=600$, $\\rho=0.4$, 200 cohorts per row; $\\beta_5=0$ gives the Type~I error). PD uses the SE of \\TreeIPF{}. Before bootstrap correction.", "tab:Spower", "tab_n_power.tex", "lrrrrrrr") },
  rivals = function() {
    p <- rd("bdm_rivals_performance.csv")[method != "TreeIPF"]; m <- rd("bdm_margboot_performance.csv")
    p[, family := factor(fam_lab[family], fam_lab)]; setorder(p, family, method, rho, n, term)
    w <- dcast(p, family + method + rho + n ~ term, value.var = c("rel_bias", "coverage", "reject"))
    for (v in X4) { w[, paste0("b", v) := neg(pct(get(paste0("rel_bias_", v))))]; w[, paste0("c", v) := f3(get(paste0("coverage_", v)), 2)] }
    w[, `:=`(t = f3(reject_X5, 3), family = as.character(family), r = f3(rho, 1), method = sub("Table 1 design", "Baseline-table design", method, fixed = TRUE))]
    one(w, c("family", "method", "r", "n", "bX1", "cX1", "bX2", "cX2", "bX3", "cX3", "bX4", "cX4", "t"),
        c("Outcome", "Method", "$\\rho$", "$n$", h2("$X_1$", "bias"), "cov", h2("$X_2$", "bias"), "cov", h2("$X_3$", "bias"), "cov", h2("$X_4$", "bias"), "cov", h2("$X_5$", "Type I")),
        "Three further methods on the ensembles of Study 1 (200 cohorts per row): relative bias (\\%), coverage and Type I error. Recursion PD has no SE.", "tab:Srivals", "tab_n_rivals.tex", "llrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{2.6pt}")
    if (!is.null(m)) {
      b6 <- rd("sim_S6_bootstrap.csv")[scenario == "linear" & rho == 0.7 & term %in% c(X4, "X5")]
      tb <- rd("bdm_tableboot_performance.csv"); pk <- function(x, meth, k) { y <- x[method == meth, .(family, n, term, b = rel_bias, c = coverage, r = rmse)]; setnames(y, c("b", "c", "r"), paste0(c("b", "c", "r"), k)); y }
      z <- merge(pk(m, "Marg-IPF", 0), pk(m, "Marg-IPF + bootstrap", 1), by = c("family", "n", "term")); z <- merge(z, pk(tb, "Table 1 design", 2), by = c("family", "n", "term")); z <- merge(z, pk(tb, "Table 1 design + bootstrap", 3), by = c("family", "n", "term"))
      z <- merge(z, b6[, .(family, n, term, tbias = bias_bc, c4 = cov_bc, r4 = rmse_bc)], by = c("family", "n", "term")); tg <- c(gaussian.X1 = 1.2, gaussian.X2 = -0.9, gaussian.X3 = 0.7, gaussian.X4 = 0.8, binomial.X1 = 0.9, binomial.X2 = -0.7, binomial.X3 = 0.6, binomial.X4 = 0.8)
      z[, b4 := tbias / tg[paste(family, term, sep = ".")]]; z[, family := factor(fam_lab[family], fam_lab)]; setorder(z, family, n, term)
      for (k in 0:4) { z[, paste0("B", k) := ifelse(term == "X5", "--", neg(pct(get(paste0("b", k)))))]; z[, paste0("C", k) := f3(get(paste0("c", k)), 2)]; z[, paste0("R", k) := f3(get(paste0("r", k)), 3)] }; z[, family := as.character(family)]
      one(z, c("family", "n", "term", "B0", "C0", "B1", "C1", "R1", "B2", "C2", "B3", "C3", "R3", "B4", "C4", "R4"), c("Outcome", "$n$", "Term", h2("Marg-IPF", "bias \\%"), "cover", h2("+ boot.", "bias \\%"), "cover", "RMSE", h2("Table meth.", "bias \\%"), "cover", h2("+ boot.", "bias \\%"), "cover", "RMSE", h2("TreeIPF+b.", "bias \\%"), "cover", "RMSE"),
          "Marg-IPF and the baseline-table method (table method) with their own bootstrap (+ boot.), against \\TreeIPF{} with bootstrap (TreeIPF+b.), two rounds each. Bootstrap cohorts are drawn from the product of the rebuilt marginals (Marg-IPF) or from the published means and SDs (table method). Same 100 cohorts per setting, $\\rho=0.7$.", "tab:Smargboot", "tmp6.tex", "lrlrrrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{1.2pt}\\scriptsize")
      append_tab(c("tab_n_rivals.tex", "tmp6.tex"), "tab_n_rivals.tex")
    } },
  hard = function() {
    h <- rd("bdm_hard_performance.csv"); if (is.null(h)) return(invisible()); h <- h[setting == "rare"]
    z <- merge(h[method == "TreeIPF"], h[method == "TreeIPF + bootstrap"], by = "term"); setorder(z, term)
    z[, `:=`(a = neg(pct(rel_bias.x)), b = f3(coverage.x, 2), c = neg(pct(rel_bias.y)), d = f3(coverage.y, 2), e = f3(rmse.x, 3), f = f3(rmse.y, 3), g = f3(ifelse(term == "X5", reject.x, NA), 2), i = f3(ifelse(term == "X5", reject.y, NA), 2))]; z[term == "X5", `:=`(a = "--", c = "--")]
    one(z, c("term", "a", "b", "e", "g", "c", "d", "f", "i"), c("Term", h2("Bias", "(\\%)"), "Cover", "RMSE", "Type I", h2("Bias, corr.", "(\\%)"), h2("Cover,", "corr."), h2("RMSE,", "corr."), h2("Type I,", "corr.")),
        "Rare outcome (about 11\\% events, $n=1500$, $\\rho=0.4$, 100 cohorts): \\TreeIPF{} before and after bootstrap correction (two rounds).", "tab:Srare", "tab_n_rare.tex", "lrrrrrrrr") },
  many = function() {
    p <- rd("bdm_many_performance.csv"); if (is.null(p)) return(invisible()); nl <- rd("bdm_many_null.csv"); i <- rd("bdm_many_info.csv")
    mm <- c("Oracle", "TreeIPF, plain grid, strict region", "TreeIPF", "TreeIPF + bootstrap", "Marg-IPF", "Unif-rootn")
    q <- p[method %in% mm]; q[, method := factor(method, mm)]; q[, family := factor(fam_lab[family], fam_lab)]
    w <- dcast(q, family + p + method ~ term, value.var = c("rel_bias", "coverage")); nl[, family := factor(fam_lab[family], fam_lab)]; w <- merge(w, nl[, .(family, p, method, type1, unsplit)], by = c("family", "p", "method")); w[, method := factor(method, mm)]; setorder(w, family, p, method)
    for (v in X4) { w[, paste0("b", v) := neg(pct(get(paste0("rel_bias_", v))))]; w[, paste0("c", v) := f3(get(paste0("coverage_", v)), 2)] }
    w[, `:=`(t = pct(type1, 1), family = as.character(family), m2 = c("Oracle", "TreeIPF, old rules", "TreeIPF", "TreeIPF + bootstrap", "Marg-IPF", "Unif-rootn")[as.integer(method)])]
    one(w, c("family", "p", "m2", "bX1", "cX1", "bX2", "cX2", "bX3", "cX3", "bX4", "cX4", "t"), c("Outcome", "$p$", "Method", h2("$X_1$", "bias"), "cov", h2("$X_2$", "bias"), "cov", h2("$X_3$", "bias"), "cov", h2("$X_4$", "bias"), "cov", h2("Type I", "(\\%)")),
        "Study 9: number of predictors ($n=1500$, $\\rho=0.4$, XGBoost files; 200 cohorts, 100 for the bootstrap). Relative bias (\\%) and coverage of the four main predictors; Type I error averaged over all predictors without effect. Old rules: plain grid and no relaxation of the region.", "tab:Smany", "tab_n_many.tex", "lrlrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{2.8pt}")
    i <- i[method %in% mm[2:3]]; i[, family := factor(fam_lab[family], fam_lab)]; i[, method := factor(method, mm)]; i <- merge(i, nl[method == "TreeIPF", .(family, p, uns = unsplit)], by = c("family", "p")); setorder(i, family, p, method)
    i[, `:=`(a = f3(w, 2), b = f3(w_true, 2), c = f3(ess, 0), d = pct(relaxed), e = f3(rho12, 2), f = f3(mean_err, 3), g = f3(rounds, 0), h = pct(uns, 0), fb = pct(fallback), family = as.character(family), m2 = c("", "old", "new")[as.integer(method)])]
    one(i, c("family", "p", "m2", "g", "h", "a", "b", "fb", "d", "c", "e", "f"), c("Outcome", "$p$", "Rules", "Trees", h2("Null never", "split (\\%)"), h2("Rebuilt mass", "inside"), h2("Patients", "inside"), h2("Full grid", "used (\\%)"), h2("Region", "relaxed (\\%)"), h2("Effective", "grid size"), h2("Rebuilt", "$\\rho$"), h2("Error of", "means (SD)")),
        "Study 9: region and grid. Medians over 200 cohorts for the masses and the effective grid size ($1/\\sum q_m^2$, of 5{,}000 points), means otherwise. Full grid used: fewer than $5(p+1)$ grid points inside the region. Error of means: mean absolute error of the rebuilt predictor means in SD units, over the predictors that were split.", "tab:Smanyinfo", "tmp7.tex", "lrlrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{1.8pt}\\footnotesize")
    append_tab(c("tab_n_many.tex", "tmp7.tex"), "tab_n_many.tex") },
  libs = function() {
    p <- rd("bdm_libs_performance.csv"); if (is.null(p)) return(invisible()); lib <- c(XGBoost = "XGBoost", LightGBM = "LightGBM", sklearn = "scikit-learn", ranger = "ranger")
    z <- merge(p[method == "TreeIPF"], p[method == "TreeIPF + bootstrap"], by = c("family", "setting", "term")); z[, family := factor(fam_lab[family], fam_lab)]; z[, s := factor(lib[setting], lib)]; setorder(z, family, s, term)
    z[, `:=`(a = neg(pct(rel_bias.x)), b = f3(se_sd.x, 2), c = f3(coverage.x, 2), d = neg(pct(rel_bias.y)), e = f3(se_sd.y, 2), f = f3(coverage.y, 2), g = f3(ifelse(term == "X5", reject.x, NA), 2), h = f3(ifelse(term == "X5", reject.y, NA), 2), family = as.character(family), s = as.character(s))]; z[term == "X5", `:=`(a = "--", d = "--")]
    one(z, c("family", "s", "term", "a", "b", "c", "g", "d", "e", "f", "h"), c("Outcome", "File", "Term", h2("Bias", "(\\%)"), "SE/SD", "Cover", "Type I", h2("Bias, corr.", "(\\%)"), h2("SE/SD,", "corr."), h2("Cover,", "corr."), h2("Type I,", "corr.")),
        "Study 7, all predictors: \\TreeIPF{} on files of four libraries before and after bootstrap correction with two rounds of 30 refits by the same library (100 cohorts per setting).", "tab:Slibs", "tab_n_libs.tex", "lllrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3pt}")
    m <- rd("bdm_missing_performance.csv"); mi <- rd("bdm_missing_info.csv")
    if (!is.null(m)) {
      w <- dcast(m, family + method ~ term, value.var = c("rel_bias", "coverage")); w <- merge(w, mi[, .(family, method, nh = n_hat_mean, r = rho12_mean)], by = c("family", "method")); w[, family := factor(fam_lab[family], fam_lab)]; setorder(w, family, -method)
      for (v in X4) { w[, paste0("b", v) := neg(pct(get(paste0("rel_bias_", v))))]; w[, paste0("c", v) := f3(get(paste0("coverage_", v)), 2)] }; w[, `:=`(nh = f3(nh, 0), r = f3(r, 2), family = as.character(family), mm = c("20% missing" = "20\\% missing", complete = "complete")[method])]
      one(w, c("family", "mm", "nh", "r", "bX1", "cX1", "bX2", "cX2", "bX3", "cX3", "bX4", "cX4"), c("Outcome", "Training data", "$\\hat n$", h2("Rebuilt", "$\\rho$"), h2("$X_1$", "bias"), "cov", h2("$X_2$", "bias"), "cov", h2("$X_3$", "bias"), "cov", h2("$X_4$", "bias"), "cov"),
          "XGBoost files trained on data with 20\\% of the values of $X_1$, $X_2$, $X_3$ and $X_5$ missing at random, against files trained on the same cohorts without missing values (100 cohorts per row, $n=1500$, $\\rho=0.4$): relative bias (\\%) and coverage before correction.", "tab:Smissing", "tmp8.tex", "llrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3pt}")
      append_tab(c("tab_n_libs.tex", "tmp8.tex"), "tab_n_libs.tex")
    } },
  pairs = function() {
    d <- rd("pair_diagnostic_sim_depth.csv"); s <- d[, .(k = .N, cos = mean(cos_mass), sh = mean(share), idp = mean(int_depth)), by = .(study, depth, n, rho)]; setorder(s, study, depth, n, rho)
    s[, `:=`(study = sub("S", "", study), a = f3(cos, 2), b = f3(sh, 2), c = f3(idp, 1), r = f3(rho, 1), kk = as.character(k))]
    s <- s[, .(study, depth, n, r, kk, a, b, c)]
    one(s, names(s), c("Study", "Depth", "$n$", "$\\rho$", "Cohorts", h2("Co-split mass", "of $X_1$, $X_2$"), h2("Share of $\\rho$", "rebuilt"), h2("Interaction", "depth")),
        "Co-split mass of the correlated pair, share of its correlation that was rebuilt, and mean interaction depth of the model (mean number of different predictors on a path, weighted by patients); both outcomes together.", "tab:Spairs", "tab_n_pairs.tex", "lrrrrrrr") },
  clinical = function() {
    # PhysioNet: ten refined grids, own boosting files and XGBoost files (script 33); Pima: the first audit, one plain grid
    ph <- rd("bdm_physio_coef.csv"); if (is.null(ph)) return(invisible()); lb <- c(xgb = "PhysioNet, XGBoost files", own = "PhysioNet, own boosting", Pima = "Pima, own boosting")
    old <- rd("clinical_audit_coefficients.csv")[cohort == "Pima"]; ar <- rd("bdm_audit_rivals.csv"); mo0 <- rd("clinical_audit_moments.csv"); mo <- rd("bdm_physio_mom.csv"); cn <- c("cohort", "seed", "method", "term", "est", "se")
    leaf <- ar[cohort == "PhysioNet" & method == "Leaf-box mixture"][, cohort := "own"]                    # does not use the rebuilt distribution
    cf <- rbind(ph[, .(cohort = file, seed, method, term, est, se)], leaf[, ..cn], old[, ..cn], ar[cohort == "Pima" & method != "glm", ..cn])[term != "(Intercept)"]
    sdv <- unique(mo0[seed == 1, .(co = cohort, term, emp_sd, var_type)]); cf[, co := ifelse(cohort == "Pima", "Pima", "PhysioNet")]
    g <- cf[method == "glm", .(cohort, seed, term, g = est, gs = se)]; d <- merge(merge(cf[method != "glm"], g, by = c("cohort", "seed", "term")), sdv, by = c("co", "term")); d[, f := ifelse(var_type == "binary", 1, emp_sd)]
    ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }
    a <- d[!is.na(est), .(ccc = ccc(est * f, g * f), inside = if (all(is.na(se))) NA_real_ else as.numeric(sum(!is.na(se) & abs(est - g) < qnorm(0.975) * se)), sr = median(se / gs, na.rm = TRUE), z = median(abs(est - g) / gs), sg = sum(sign(est) == sign(g))), by = .(cohort, method, seed)]
    a <- a[, .(files = .N, ccc = median(ccc), inside = median(inside), sr = median(sr, na.rm = TRUE), z = median(z), sg = as.numeric(median(sg))), by = .(cohort, method)]
    o <- c("TreeIPF", "TreeIPF + bootstrap, one round", "TreeIPF + bootstrap", "Marg-IPF", "Table 1 design", "PD", "ALE", "Recursion PD", "Leaf-box mixture", "Unif-rootn", "Naive-Unif", "Ensemble on true X")
    a[, `:=`(k1 = match(cohort, names(lb)), k2 = match(method, o))]; setorder(a, k1, k2); kk <- c(xgb = 10, own = 10, Pima = 7); fwrite(a[, .(data = lb[cohort], method, files, ccc, same_sign = sg, distance = z, inside, se_ratio = sr)], file.path(res, "bdm_clinical_methods.csv"))
    md <- function(x) format(x, drop0trailing = TRUE, trim = TRUE)
    a[, `:=`(c1 = f3(ccc, 2), c2 = ifelse(is.na(inside), "--", paste(md(inside), "of", kk[cohort])), c3 = f3(sr, 2), c4 = f3(z, 2), c5 = paste(md(sg), "of", kk[cohort]), data = ifelse(duplicated(cohort), "", lb[cohort]), mm = vapply(method, function(m) if (m == "Table 1 design") "Baseline-table design" else if (m == "TreeIPF + bootstrap, one round") "TreeIPF + boot., one round" else if (m == "Ensemble on true X") "Model on the real values" else m, ""))]
    one(a, c("data", "mm", "c1", "c5", "c4", "c2", "c3"), c("Data and files", "Method", h2("Concordance", "with full data"), h2("Same", "sign"), h2("Difference /", "full-data SE"), h2("Full-data estimate", "inside the interval"), h2("SE", "ratio")),
        "Clinical datasets: every method that uses the model file against the full-data regression, medians over 50 runs. PhysioNet: ten refined grids, averaged. Pima: one plain grid. Concordance: Lin's coefficient on standardised coefficients (binary predictors unchanged). Difference: median absolute difference over the predictors, in units of the full-data SE. SE ratio: median ratio to the full-data SE. PD and ALE use the SE of \\TreeIPF{}. Model on the real values: the working model fitted to the ensemble's predictions at the patients' own values. The patients are the same for all methods, so the intervals are not independent tests.", "tab:Sclin", "tab_n_clinical.tex", "llrrrrr", pre = "\\setlength{\\tabcolsep}{2pt}\\footnotesize")
    # signs, predictor by predictor
    sg <- d[co == "PhysioNet" & !method %in% c("ALE", "TreeIPF + bootstrap, one round"), .(s = mean(sign(est) == sign(g), na.rm = TRUE), g = g[1]), by = .(cohort, term, method)]; v <- setdiff(o, c("ALE", "TreeIPF + bootstrap, one round"))
    w <- dcast(sg, cohort + term + g ~ factor(method, v), value.var = "s", drop = c(TRUE, FALSE)); w[, `:=`(k1 = match(cohort, names(lb)), k = match(term, names(phys_lab)))]; setorder(w, k1, k)
    for (x in v) { if (is.null(w[[x]])) w[, (x) := NA_real_]; w[, (x) := pct(get(x))] }
    w[, `:=`(grp = cohort, term = paste0("\\quad ", lab_or_code(term, phys_lab)), g = neg(f3(g, 3)))]
    sh <- list("TreeIPF" = c("TreeIPF", ""), "TreeIPF + bootstrap" = c("TreeIPF", "+ boot."), "Marg-IPF" = c("Marg-", "IPF"), "Table 1 design" = c("Baseline", "table"), "PD" = c("PD", ""), "Recursion PD" = c("Recur-", "sion"), "Leaf-box mixture" = c("Leaf", "boxes"), "Unif-rootn" = c("Unif-", "rootn"), "Naive-Unif" = c("Naive-", "Unif"), "Ensemble on true X" = c("Model,", "real $x$"))
    hd <- function(m) vapply(m, function(k) h2(sh[[k]][1], sh[[k]][2]), "")
    w2 <- rbindlist(lapply(split(w, w$k1), function(z) rbind(data.table(term = paste0("@@GROUP@@", lb[z$grp[1]])), z, fill = TRUE))); for (x in c("g", v)) w2[is.na(get(x)), (x) := ""]
    one(w2, c("term", "g", v), c("Predictor", h2("Full-data", "coefficient"), hd(v)), "PhysioNet: percentage of the 50 runs in which the coefficient read from the file has the sign of the full-data coefficient (ten refined grids, averaged).", "tab:Ssign", "tmp9.tex", paste0("lr", strrep("r", length(v))), pre = "\\setlength{\\tabcolsep}{1.4pt}\\scriptsize")
    L <- readLines(file.path(tab_dir, "tmp9.tex")); write_tab(sub("^@@GROUP@@(.*?) & .*$", sprintf("\\\\multicolumn{%d}{@{}l}{\\\\textit{\\1}} \\\\\\\\", length(v) + 2L), L, perl = TRUE), "tmp9.tex")
    # means and SDs
    m <- rbind(mo[file == "xgb", .(cohort = "PhysioNet", emp_mean = mean[1], rec_mean = median(rec_mean), emp_sd = sd[1], rec_sd = median(rec_sd), n_splits = as.numeric(median(n_splits)), routed_mass = median(routed)), by = term], rd("clinical_moments_summary.csv")[cohort == "Pima", .(term, cohort, emp_mean, rec_mean, emp_sd, rec_sd, n_splits, routed_mass)], use.names = TRUE)
    m[, `:=`(k1 = match(cohort, c("PhysioNet", "Pima")), k = match(term, c(names(phys_lab), names(pima_lab))))]; setorder(m, k1, k)
    m[, `:=`(term = ifelse(cohort == "Pima", lab_or_code(term, pima_lab), lab_or_code(term, phys_lab)), a = f3(emp_mean, 2), b = f3(rec_mean, 2), c = f3(emp_sd, 2), d = f3(rec_sd, 2), e = f3(n_splits, 0), f = f3(routed_mass, 3))]
    one(m, c("cohort", "term", "a", "b", "c", "d", "e", "f"), c("Data", "Predictor", h2("True", "mean"), h2("Rebuilt", "mean"), h2("True", "SD"), h2("Rebuilt", "SD"), "Splits", h2("Split-routed", "mass")), "Clinical datasets: predictor means and SDs in the data and rebuilt from the file, number of splits and split-routed mass (medians over 50 runs; PhysioNet: XGBoost files, refined grid; Pima: own boosting, plain grid).", "tab:Smoments", "tmp10.tex", "llrrrrrr", pre = "\\setlength{\\tabcolsep}{3.5pt}")
    # XGBoost files of PhysioNet, predictor by predictor
    x <- d[cohort == "xgb" & method %in% c("Ensemble on true X", "TreeIPF", "TreeIPF + bootstrap"), .(md = median(est, na.rm = TRUE), lo = quantile(est, 0.05, na.rm = TRUE), hi = quantile(est, 0.95, na.rm = TRUE), inn = mean(abs(est - g) < qnorm(0.975) * se), g = g[1], gs = gs[1]), by = .(term, method)]
    ce <- function(z) sprintf("%s (%s, %s)", neg(f3(z$md)), neg(f3(z$lo)), neg(f3(z$hi))); x[, k := match(term, names(phys_lab))]; setorder(x, k); q <- unique(x[, .(k, term, g, gs)])
    pick <- function(m) x[method == m][match(q$term, term)]; q[, `:=`(t = lab_or_code(term, phys_lab), a = neg(f3(g)), b = f3(gs), c = ce(pick("Ensemble on true X")), d = ce(pick("TreeIPF")), e = pct(pick("TreeIPF")$inn), f = ce(pick("TreeIPF + bootstrap")), h = pct(pick("TreeIPF + bootstrap")$inn))]
    one(q, c("t", "a", "b", "d", "e", "f", "h"), c("Predictor", h2("Full-data", "coefficient"), "SE", "TreeIPF", h2("Inside", "(\\%)"), "TreeIPF + bootstrap", h2("Inside", "(\\%)")), "PhysioNet, 50 XGBoost files: log odds ratios, medians over the files (5th and 95th percentile). Inside: percentage of files in which the full-data estimate lies inside the 95\\% interval.", "tab:Sphysxgb", "tmp11.tex", "lrrrrrr", pre = "\\setlength{\\tabcolsep}{2.4pt}\\scriptsize")
    # co-split mass and share of the correlation rebuilt, all data with known correlations
    pd <- rd("pair_diagnostic_clinical.csv"); pc <- rd("bdm_physio_cors.csv")[file == "own"]; pc <- merge(pc, pd[cohort == "PhysioNet", .(seed, pair, cos = cos_mass)], by = c("seed", "pair")); pc[, lab := "PhysioNet, own boosting"]
    z <- rbind(pc[, .(lab, emp, rec, cos)], pd[cohort == "Pima", .(lab = "Pima, own boosting", emp, rec, cos = cos_mass)], rd("bdm_metabric_cors.csv")[set == "all", .(lab = "METABRIC, XGBoost files", emp, rec, cos)], rd("bdm_public_cor.csv")[, .(lab = "Published files with public records", emp, rec, cos)])[abs(emp) >= 0.1]
    z[, `:=`(bin = cut(cos, c(-1, 0, 0.05, 0.1, 1), labels = c("b0", "b1", "b2", "b3")), kept = rec / emp)]; z <- z[, .(n = .N, med = median(kept)), by = .(lab, bin)]; fwrite(z, file.path(res, "bdm_cosplit_kept.csv"))
    z[, v := sprintf("%s (%s)", neg(f3(med, 2)), sub(",", "{,}", format(n, big.mark = ",", trim = TRUE))), by = .(lab, bin)]; y <- dcast(z, lab ~ bin, value.var = "v", fill = "--"); y <- y[match(c("PhysioNet, own boosting", "Pima, own boosting", "METABRIC, XGBoost files", "Published files with public records"), lab)]
    one(y, c("lab", "b0", "b1", "b2", "b3"), c("Data and files", "0", "0 to 0.05", "0.05 to 0.10", "above 0.10"), "Share of the true correlation that was rebuilt, by co-split mass: median (number of pairs in all files). Pairs with a true correlation of at least 0.1 in absolute value. PhysioNet and METABRIC: 50 files each, refined grid; Pima: 50 files, plain grid; published files: the COVID-19 test (two files) and the lung nodules.", "tab:Skept", "tmp12b.tex", "lrrrr", pre = "\\setlength{\\tabcolsep}{5pt}")
    append_tab(c("tab_n_clinical.tex", "tmp9.tex", "tmp10.tex", "tmp11.tex", "tmp12b.tex"), "tab_n_clinical.tex") },
  genes = function() {
    m <- rd("bdm_metabric_methods.csv"); if (is.null(m)) return(invisible()); cf <- rd("bdm_metabric_coef.csv")[term != "(Intercept)"]; mo <- rd("bdm_metabric_mom.csv"); cc <- rd("bdm_metabric_cors.csv"); me <- rd("bdm_metabric_meta.csv")
    o <- c("TreeIPF", "TreeIPF + bootstrap, one round", "TreeIPF + bootstrap", "Marg-IPF", "Table 1 design", "Recursion PD", "Unif-rootn", "Naive-Unif", "Ensemble on true X"); m[, k := match(method, o)]; setorder(m, set, k); m[, first := !duplicated(set)]
    m[, `:=`(a = ifelse(first, c(all = "All tumours", er = "ER-positive")[set], ""), meth = ifelse(method == "Ensemble on true X", "Model on the real values", ifelse(method == "Table 1 design", "Baseline-table design", ifelse(method == "TreeIPF + bootstrap, one round", "TreeIPF + boot., one round", method))), c1 = f3(ccc, 2), c2 = sprintf("%.0f of 16", sign), c3 = f3(z, 2), c4 = ifelse(is.na(inside), "--", sprintf("%s of 16", format(inside))), c5 = f3(se_ratio, 2))]
    one(m, c("a", "meth", "c1", "c2", "c3", "c4", "c5"), c("Tumours", "Method", h2("Concordance", "with full data"), h2("Same", "sign"), h2("Difference /", "full-data SE"), h2("Full-data estimate", "inside the interval"), h2("SE", "ratio")),
        sprintf("Gene expression (METABRIC), 16 genes, relapse within five years: every method that uses the XGBoost file against the full-data logistic regression. Medians over %d files (all %s tumours, 495 relapses) and %d files (1{,}392 oestrogen-receptor-positive tumours, 315 relapses). Columns as in Table~\\ref{tab:Sclin}. Model on the real values: the working model fitted to the ensemble's predictions at the patients' own values.", me[set == "all", .N], "1{,}835", me[set == "er", .N]), "tab:Sgenes", "tab_n_genes.tex", "llrrrrr", pre = "\\setlength{\\tabcolsep}{3pt}")
    a <- cf[set == "all"]; a <- merge(a, unique(mo[set == "all", .(term, sd)]), by = "term"); w <- dcast(a[, .(b = median(est * sd, na.rm = TRUE)), by = .(term, method)], term ~ method, value.var = "b"); g <- a[method == "glm" & file == 1, .(term, z = est / se)]
    q <- merge(merge(w, g, by = "term"), mo[set == "all", .(mean = mean[1], rm = median(rec_mean), sd = sd[1], rs = median(rec_sd), sp = median(n_splits), ro = median(routed), nev = mean(n_splits == 0)), by = term], by = "term"); setorder(q, -z); q <- q[order(-abs(z))]
    q[, `:=`(gene = sprintf("\\textit{%s}", term), g1 = neg(f3(glm, 2)), g2 = neg(f3(z, 1)), g3 = neg(f3(TreeIPF, 2)), g4 = neg(f3(`TreeIPF + bootstrap`, 2)), g5 = neg(f3(`Ensemble on true X`, 2)), m1 = f3(mean, 2), m2 = f3(rm, 2), s1 = f3(sd, 2), s2 = f3(rs, 2), p1 = f3(sp, 0), p2 = f3(ro, 2))]
    one(q, c("gene", "g1", "g2", "g5", "g3", "g4", "m1", "m2", "s1", "s2", "p1", "p2"), c("Gene", h2("Full", "data"), "$z$", h2("Model, real", "values"), "TreeIPF", h2("TreeIPF", "+ boot."), h2("True", "mean"), h2("Rebuilt", "mean"), h2("True", "SD"), h2("Rebuilt", "SD"), "Splits", h2("Split-routed", "mass")),
        "Gene expression, gene by gene (all tumours): log odds ratio per SD in the full-data regression ($z$: divided by its SE), in the model, and read from the file; true and rebuilt mean and SD of the log$_2$ expression; number of splits and split-routed mass. Medians over 50 files; \\textit{MYBL2} was never split in one of them.", "tab:Sgenes2", "tmp14.tex", "lrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3pt}")
    b <- cc[set == "all", .(emp = emp[1], rec = median(rec), cos = median(cos)), by = pair][order(-abs(emp))][1:12]; b[, `:=`(p = gsub(":", "}, \\textit{", sprintf("\\textit{%s}", pair), fixed = TRUE), e = f3(emp, 2), r = neg(f3(rec, 2)), c = f3(cos, 3))]
    one(b, c("p", "e", "r", "c"), c("Pair", "True correlation", "Rebuilt", "Co-split mass"), "Gene expression: the twelve strongest correlations, what \\TreeIPF{} rebuilt of them, and the co-split mass that the file shows (medians over 50 files).", "tab:Sgenes3", "tmp15.tex", "lrrr")
    append_tab(c("tab_n_genes.tex", "tmp14.tex", "tmp15.tex"), "tab_n_genes.tex") },
  public = function() {
    d <- rd("bdm_public_compare.csv"); if (is.null(d)) return(invisible())
    nm <- c(clif = "Intensive care", ecg_ai_0 = "Heart failure, file 1", covid_za = "COVID-19, South Africa", covid_il_all = "COVID-19 test, all", covid_il_balanced = "COVID-19 test, five", lung = "Lung nodules", liver_semantic = "Liver, clinical and imaging", liver_clinical = "Liver, clinical", diabetes_cn = "Diabetes")
    e <- d[grepl("^ecg", file), .(lo = min(rebuilt), hi = max(rebuilt)), by = predictor]; d <- d[file %in% names(nm)]; d[, k := match(file, names(nm))]; setorder(d, k); d[, first := !duplicated(file)]; dg <- function(x, y) ifelse(abs(y) >= 100, f3(x, 1), ifelse(abs(y) >= 1, f3(x, 2), f3(x, 3)))
    d[, `:=`(a = ifelse(first, nm[file], ""), pr = ifelse(predictor == "f7", "consciousness", predictor), p1 = dg(published, published), p2 = ifelse(is.na(published_sd), "--", dg(published_sd, published)), r1 = dg(rebuilt, published), z = f3(difference_sd, 2), ok = ifelse(agree, "yes", "no"), sp = as.character(n_splits))]
    d <- merge(d, e, by = "predictor", all.x = TRUE); d[file == "ecg_ai_0", r1 := paste0(dg(lo, published), "--", dg(hi, published))]; setorder(d, k)
    one(d, c("a", "pr", "p1", "p2", "r1", "z", "sp", "ok"), c("Source", "Predictor", h2("Published", "mean"), h2("Published", "SD"), h2("Rebuilt", "from file"), h2("Difference", "(SD)"), "Splits", "Agree"),
        "Published model files: every predictor mean that could be compared. Heart failure: range over the five files (difference and splits of the first one). Yes/no predictors are given as shares. Agree: within 0.1 published SD, or within 5 percentage points for yes/no predictors. Groups described by the published tables: intensive care, diabetes, liver and lung, the training set; heart failure, all 14{,}613 participants (80\\% were used for training); South Africa, 305{,}564 patients before incomplete records were removed; COVID-19 test, all 99{,}232 people tested in the training and test periods. Liver: published means after clipping at the 1st and 99th percentiles. The South African publication does not name the 17 inputs of the file; the seven numeric ones were identified by the range of their splits. In the intensive care file sex was never split, so the published share of women (47.5\\%) has no rebuilt counterpart. Diabetes: the published SDs are those of all 211{,}833 people of the source, and the three log$_2$ predictors, which have none, were judged by their rebuilt SD. Its two smoking predictors hold imputed fractions; they were judged as yes/no predictors.", "tab:Spublic", "tab_n_public.tex", "llrrrrrl", pre = "\\setlength{\\tabcolsep}{2.2pt}\\footnotesize")
    y <- rd("bdm_public_rows_means.csv"); if (!is.null(y)) { y[, `:=`(a = nm[file], first = !duplicated(file))]; y[, `:=`(a = ifelse(first, a, ""), pr = predictor, t1 = dg(true, true), r1 = dg(rebuilt, true), s1 = dg(sd, true), s2 = dg(rsd, true))]
      one(y, c("a", "pr", "t1", "r1", "s1", "s2"), c("Source", "Predictor", h2("True", "mean"), h2("Rebuilt", "mean"), h2("True", "SD"), h2("Rebuilt", "SD")), "Published model files whose patient records are public: means and SDs in the records and rebuilt from the file. COVID-19 test: 53{,}843 records of 22 to 31 March 2020 in a later release of the data than the one used for training. Lung nodules: the 1{,}810 training rows.", "tab:Srows", "tmp16.tex", "llrrrr", pre = "\\setlength{\\tabcolsep}{5pt}"); append_tab(c("tab_n_public.tex", "tmp16.tex"), "tab_n_public.tex") }
    x <- rd("bdm_public_coef_lung.csv"); if (!is.null(x)) { x <- x[term != "(Intercept)"]; sg <- function(v) neg(formatC(signif(v, 2), format = "fg", digits = 2, flag = "#")); sg <- function(v) neg(f3(v, 3)); x[, `:=`(c1 = sg(glm), c2 = f3(glm_se, 3), c3 = sg(est), c4 = f3(se, 3), c5 = sg(est_bc), c6 = f3(se_bc, 3), sp = as.character(splits))]
      one(x, c("term", "c1", "c2", "c3", "c4", "c5", "c6", "sp"), c("Predictor", h2("Public rows:", "coefficient"), "SE", h2("From the file:", "TreeIPF"), "SE", h2("TreeIPF", "+ bootstrap"), "SE", "Splits"), "Lung nodules: log odds ratios of malignancy from a logistic regression on the 1{,}810 public training rows and from the published LightGBM file (two rounds of 30 refits with the settings printed in the file).", "tab:Slung", "tmp17.tex", "lrrrrrrr", pre = "\\setlength{\\tabcolsep}{4pt}"); append_tab(c("tab_n_public.tex", "tmp17.tex"), "tab_n_public.tex") }
    x <- rd("bdm_public_coef_diabetes.csv"); if (!is.null(x)) { x <- x[term != "(Intercept)"]; sg <- function(v) neg(f3(v, 3)); x[, `:=`(c1 = sg(glm), c2 = f3(glm_se, 3), c3 = sg(est), c4 = f3(se, 3), c5 = sg(est_bc), c6 = f3(se_bc, 3), sp = as.character(splits))]
      dl <- c(age_10 = "Age (per 10 years)", sex = "Male sex", bmi = "Body mass index (per kg/m$^2$)", sbp_10 = "Systolic pressure (per 10 mmHg)", dbp_10 = "Diastolic pressure (per 10 mmHg)", fpg = "Fasting glucose (per mmol/L)", tc = "Total cholesterol (per mmol/L)", tg_log2 = "Triglycerides (per doubling)", hdl = "HDL cholesterol (per mmol/L)", alt_log2 = "ALT (per doubling)", ast_log2 = "AST (per doubling)", current_smoker = "Current smoker", former_smoker = "Former smoker"); stopifnot(all(x$term %in% names(dl))); x[, term := dl[term]]
      one(x, c("term", "c1", "c2", "c3", "c4", "c5", "c6", "sp"), c("Predictor", h2("Published", "regression"), "SE", h2("From the file:", "TreeIPF"), "SE", h2("TreeIPF", "+ bootstrap"), "SE", "Splits"), "Diabetes within three years: log odds ratios of the published logistic regression on the 148{,}283 people of the training set (SEs from its 95\\% intervals) and read from the published XGBoost file (two rounds of 30 refits with the settings of the authors' script). ALT: alanine aminotransferase; AST: aspartate aminotransferase; HDL: high-density lipoprotein. The two smoking predictors hold imputed fractions between 0 and 1 in this file.", "tab:Sdiab", "tmp18.tex", "lrrrrrrr", pre = "\\setlength{\\tabcolsep}{4pt}"); append_tab(c("tab_n_public.tex", "tmp18.tex"), "tab_n_public.tex") } },
  stroke = function() {
    ma <- rd("ist_meta_analysis.csv"); xm <- rd("bdm_ist_xgb_meta.csv"); cell <- function(e) if (nrow(e)) sprintf("%s (%s, %s)", f3(e$OR, 2), f3(e$OR_lb, 2), f3(e$OR_ub, 2)) else "--"
    st <- c("Gold: GLM in all 12" = "Full-data regressions", "All 12 from ensembles: TreeIPF" = "Own boosting: TreeIPF", "All 12 from ensembles: TreeIPF + bootstrap" = "Own boosting: TreeIPF + bootstrap", "All 12 from ensembles: Marg-IPF" = "Own boosting: Marg-IPF", "All 12 from ensembles: Unif-rootn" = "Own boosting: Unif-rootn", "All 12 from ensembles: Naive-Unif" = "Own boosting: Naive-Unif",
            "XGBoost files: TreeIPF" = "XGBoost: TreeIPF", "XGBoost files: TreeIPF + bootstrap" = "XGBoost: TreeIPF + bootstrap", "XGBoost files: Marg-IPF" = "XGBoost: Marg-IPF")
    if (!is.null(xm)) ma <- rbind(ma, xm[strategy != "Gold: GLM in all 12"], fill = TRUE)
    d <- rbindlist(lapply(names(ist_lab), function(tm) { g <- ma[term == tm & strategy == names(st)[1]]$pooled
      rbindlist(c(list(data.table(a = paste0("@@GROUP@@", ist_lab[tm]), o = "", l = "", i = "")), lapply(names(st), function(s) { e <- ma[term == tm & strategy == s]; if (!nrow(e)) return(NULL); data.table(a = paste0("\\quad ", st[s]), o = cell(e), l = neg(f3(e$pooled, 3)), i = f3(e$I2, 0)) }))) }))
    one(d, c("a", "o", "l", "i"), c("Predictor and source", "OR (95\\% CI)", "log OR", "$I^2$"), "International Stroke Trial: pooled odds ratios (random-effects models, REML, 12 countries, 15{,}580 patients) when every country enters through its patient data or through its model file.", "tab:Sist", "tab_n_stroke.tex", "lrrr")
    L <- readLines(file.path(tab_dir, "tab_n_stroke.tex")); write_tab(sub("^@@GROUP@@(.*?) & .*$", "\\\\multicolumn{4}{l}{\\\\textit{\\1}} \\\\\\\\", L, perl = TRUE), "tab_n_stroke.tex") },
  disclosure = function() {
    s <- rd("bdm_small_leaves_refined.csv"); if (is.null(s)) return(invisible())
    a <- s[, .(m = mean(L_mean), r = mean(cor_r), mae = mean(cor_mae), sp = mean(L_split), b5 = mean(below5), b10 = mean(below10)), by = .(cohort, depth, minleaf)]
    a[, cohort := factor(cohort, c("PhysioNet", "Pima"))]; setorder(a, cohort, depth, minleaf); a[, `:=`(c1 = neg(f3(m, 2)), c2 = neg(f3(r, 2)), c3 = f3(mae, 2), c4 = neg(f3(sp, 2)), c5 = pct(b10), cohort = as.character(cohort))]
    one(a, c("cohort", "depth", "minleaf", "c1", "c2", "c3", "c4", "c5"), c("Data", "Depth", h2("Minimum", "leaf size"), h2("Score,", "means"), h2("Correlations,", "Pearson $r$"), h2("Correlations,", "mean abs.\\ error"), h2("Score, means,", "splits only"), h2("Leaves below", "10 patients (\\%)")),
        "Disclosure, own boosting code, 100 trees (means of three files): score for the predictor means (1: exact, 0: no better than the centre of the split range), agreement between true and rebuilt pairwise correlations, the score that the split thresholds alone reach without any counts, and small leaves. Predictors that a file never splits are left out.", "tab:Sdisc", "tab_n_disclosure.tex", "lrrrrrrr", pre = "\\setlength{\\tabcolsep}{4pt}")
    nh <- rd("bdm_nhat.csv")
    if (!is.null(nh)) { nh[, `:=`(a = f3(mean, 0), b = f3(sd, 1), c = f3(max_dev, 0), file = gsub("%", "\\\\%", file))]
      one(nh, c("file", "rule", "a", "b", "c"), c("File", "Root count from", "Mean $\\hat n$", "SD", h2("Largest", "error")), "Cohort size read from the files of Study 7 ($n=1500$), from the first root or from the mean over all roots; and what class weights do to it (one cohort each: the root cover counts weights, not patients).", "tab:Snhat", "tmp12.tex", "llrrr"); append_tab(c("tab_n_disclosure.tex", "tmp12.tex"), "tab_n_disclosure.tex") } },
  settings = function() {
    g <- rd("bdm_grid_noise.csv"); if (is.null(g)) return(invisible()); g[, file := c(xgb = "XGBoost", inhouse = "Own boosting")[file]]; setorder(g, file, M, refine)
    g[, `:=`(m = format(M, big.mark = ","), r = c("plain", "refined")[1 + (refine > 0)], e = f3(ess, 0), a = f3(sd_over_se, 2), b = f3(max_sd_over_se, 2), w2 = f3(w, 2))]
    one(g, c("file", "m", "r", "e", "a", "b", "w2"), c("File", "$M$", "Grid", h2("Effective", "grid size"), h2("Grid SD / SE,", "median"), "largest", h2("Rebuilt mass", "inside")), "Grid noise on PhysioNet ($n=11{,}607$, ten predictors): SD of a coefficient over ten grids for the same file, divided by the model-based SE; plain grid and grid refined three times. At $M=5{,}000$ the averages over ten plain and ten refined grids differed by a median of 0.70 SE (own boosting; largest 1.33) and 0.45 SE (XGBoost; largest 0.95). The averages over refined grids of 5{,}000 and 20{,}000 points differed by at most 0.11 and 0.26 SE.", "tab:Snoise", "tab_n_noise.tex", "lrlrrrr")
    h <- rd("bdm_thresholds.csv")
    if (!is.null(h)) { key <- function(x) x[, .(trigger, keep)]; m <- h[setting == "METABRIC"]; s1 <- h[setting == "Study 9, gaussian"]; s2 <- h[setting == "Study 9, binomial"]; stopifnot(identical(key(m), key(s1)), identical(key(m), key(s2)))
      z <- data.table(a = pct(m$trigger), b = pct(m$keep), c = f3(m$concordance, 2), d = f3(m$w, 2), e = neg(f3(100 * s1$bias, 1)), f = f3(s1$rmse, 3), g = f3(s1$coverage, 2), h = f3(s1$se_sd, 2), i = neg(f3(100 * s2$bias, 1)), j = f3(s2$rmse, 3), k = f3(s2$coverage, 2), l = f3(s2$se_sd, 2))
      one(z, letters[1:12], c(h2("Trigger", "(\\%)"), h2("Target", "(\\%)"), h2("METABRIC,", "concordance"), h2("Mass", "inside"), h2("Linear:", "bias \\%"), "RMSE", "cover", "SE/SD", h2("Logistic:", "bias \\%"), "RMSE", "cover", "SE/SD"),
          "Thresholds of the relaxation rule. Trigger: the rule applies when less than this share of the rebuilt mass is inside the region. Target: cuts are removed until this share is inside. METABRIC: medians over 50 files. Study 9 with 50 predictors: 50 cohorts for each outcome, medians over $X_1$ to $X_4$, before bootstrap correction. The rule of the article is 20\\% and 50\\%.", "tab:Sthresh", "tmp14.tex", "rrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3.5pt}"); append_tab(c("tab_n_noise.tex", "tmp14.tex"), "tab_n_noise.tex") }
    t <- rd("bdm_timing.csv")
    if (!is.null(t)) { t[, `:=`(a = f3(train, 1), b = f3(fit_plain, 1), c = f3(fit_refined, 1), d = f3(boot30, 0))]; one(t, c("p", "trees", "a", "b", "c", "d"), c("$p$", "Trees", h2("Training", "(XGBoost)"), h2("Fit,", "plain grid"), h2("Fit,", "refined grid"), h2("One round,", "30 refits")), attr(t, "cap") %||% "Computing time in seconds on one core of a desktop computer (AMD Ryzen~9 3900X, $n=1500$, logistic outcome, $M=5{,}000$; medians of three files). The second round of the bootstrap takes as long as the first.", "tab:Stime", "tmp13.tex", "rrrrrr"); append_tab(c("tab_n_noise.tex", "tmp13.tex"), "tab_n_noise.tex") } }
)
`%||%` <- function(a, b) if (is.null(a)) b else a
`%|na|%` <- function(a, b) unname(ifelse(is.na(a), b, a))

# ---- wording of the tables that were taken over from the first version (script 11) --------------
patch_old <- function() {
  ch <- list(c("tab_study1.tex", "in Study 1: bias, SE/SD ratio", "in Study 1 before bootstrap correction: bias, SE/SD ratio"), c("tab_s8_hyper.tex", "Ensemble part", "Model part"),
             c("tab_s9_revision.tex", "coverage of the basic percentile interval", "coverage of the basic bootstrap interval"), c("tab_s9_revision.tex", "Percentile\\\\cover", "Basic\\\\cover"),
             c("tab_s5_clinical.tex", "\\caption{Clinical audits over 50 seeds:", "\\caption{Clinical datasets, first version (own boosting code; Pima: one plain grid, PhysioNet: ten plain grids), over 50 seeds:"),
             c("tab_s9_revision.tex", "\\caption{Pair diagnostic:", "\\caption{Pair diagnostic (plain grid):"))
  for (z in ch) { f <- file.path(tab_dir, z[1]); L <- readLines(f); if (any(grepl(z[3], L, fixed = TRUE))) next; if (!any(grepl(z[2], L, fixed = TRUE))) stop(z[1], ": text not found: ", z[2]); write_tab(gsub(z[2], z[3], L, fixed = TRUE), z[1]) }
}

# ---- stroke trial: meta-regression on the source of the estimates, both splits -------------------
tab_hybrid <- function() {
  .libPaths(c(file.path(root_dir, "rlib"), .libPaths())); suppressPackageStartupMessages(library(metafor))
  ce <- rd("ist_country_estimates.csv")[term != "(Intercept)"]; mr <- rd("ist_meta_regression.csv")
  one_fit <- function(y, s, x) { m <- rma(yi = y, sei = s, mods = ~ x, method = "REML"); data.table(b = m$beta[2], se = m$se[2], p = m$pval[2]) }
  r <- rbindlist(lapply(names(ist_lab), function(tm) { e <- ce[term == tm][order(rank_id)]; odd <- as.integer(e$rank_id %% 2 == 1)
    a <- one_fit(ifelse(odd == 1, e$ipf_est, e$glm_est), ifelse(odd == 1, e$ipf_se, e$glm_se), odd); b <- one_fit(ifelse(odd == 0, e$ipf_est, e$glm_est), ifelse(odd == 0, e$ipf_se, e$glm_se), 1L - odd); g <- one_fit(e$glm_est, e$glm_se, odd)
    data.table(term = tm, odd_shift = a$b, odd_se = a$se, odd_p = a$p, even_shift = b$b, even_se = b$se, even_p = b$p, regressions_odd_minus_even = g$b, regressions_se = g$se, regressions_p = g$p) }))
  stopifnot(max(abs(r$odd_shift - mr$ml_shift[match(r$term, mr$term)])) < 1e-4)                 # same as the stored analysis
  fwrite(r, file.path(res, "bdm_ist_meta_regression.csv")); pv <- function(p) formatC(p, format = "g", digits = 2)
  r[, `:=`(t = ist_lab[term], a1 = sprintf("%s (%s)", neg(f3(odd_shift, 2)), f3(odd_se, 2)), a2 = pv(odd_p), b1 = sprintf("%s (%s)", neg(f3(even_shift, 2)), f3(even_se, 2)), b2 = pv(even_p), c1 = sprintf("%s (%s)", neg(f3(regressions_odd_minus_even, 2)), f3(regressions_se, 2)), c2 = pv(regressions_p))]
  longtab(r, c("t", "a1", "a2", "b1", "b2", "c1", "c2"), c("Predictor", h2("Odd ranks from", "ensembles"), "$p$", h2("Even ranks from", "ensembles"), "$p$", h2("Regressions only,", "odd minus even"), "$p$"),
          "Meta-regression in the hybrid analysis: shift (SE) of the estimates from ensembles against those from regressions on the log-odds scale, when the countries with odd or with even rank enter through their ensembles; and, for comparison, the difference between the two groups of countries when all 12 enter through their regressions.", "tab:s7b", "tmp2.tex", "lrrrrrr", pre = "\\setlength{\\tabcolsep}{3.6pt}")
  f <- file.path(tab_dir, "tab_s7_hybrid.tex"); L <- readLines(f); k <- grep("Meta-regression in the hybrid analysis", L); st <- max(grep("begin\\{longtable\\}", L)[grep("begin\\{longtable\\}", L) < k[1]]); en <- min(grep("end\\{longtable\\}", L)[grep("end\\{longtable\\}", L) > k[1]])
  while (st > 1 && !grepl("end\\{longtable\\}|^$", L[st - 1])) st <- st - 1
  n2 <- readLines(file.path(tab_dir, "tmp2.tex")); while (en < length(L) && grepl("^\\}?\\\\?(endgroup|normalsize)?\\}?$", L[en + 1]) && nzchar(L[en + 1])) en <- en + 1
  write_tab(c(L[seq_len(st - 1)], n2, if (en < length(L)) L[(en + 1):length(L)]), "tab_s7_hybrid.tex"); invisible(file.remove(file.path(tab_dir, "tmp2.tex")))
}

go <- function(nm, f) tryCatch({ f(); cat(nm, "ok\n") }, error = function(e) message(nm, ": ", conditionMessage(e)))
go("study1", tab_study1); go("rivals (main)", tab_rivals); go("libs (main)", tab_libs_boot); go("default (main)", tab_default); go("hybrid", tab_hybrid); go("older tables", patch_old)
for (nm in names(new_tabs)) go(nm, new_tabs[[nm]])
