# ==============================================================================
# 27b_rev_tables.R  --  tables of the runs of 25 December 2026 (run after 27_bdm_tables.R)
# new tables: class weights, null predictor correlated with X1, default settings, rebuilt correlations,
# node values, number of events; new version of the Study 6 table and of the main table on library files
# usage: Rscript 27b_rev_tables.R        then 36_bdm_names.py, the supplement twice, 28, 20
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/"); Sys.setenv(TREEIPF_ROOT = root_dir)
# definitions of 27 without its calls
for (e in parse(file.path(root_dir, "code", "27_bdm_tables.R"))) if (!(is.call(e) && (identical(e[[1]], as.name("for")) || identical(e[[1]], as.name("go"))))) eval(e, globalenv())
# (the loop of 27 that reads the helpers of 11 is a "for" as well)
for (e in parse(file.path(root_dir, "code", "11_make_tables.R"))) if (!(is.call(e) && identical(e[[1]], as.name("for")))) eval(e, globalenv())
tab_dir <- file.path(root_dir, "tables")
out_lab <- c(gaussian = "Continuous", binomial = "Binary"); lib_lab <- c(XGBoost = "XGBoost", LightGBM = "LightGBM", sklearn = "scikit-learn", ranger = "ranger")
sgn <- function(x, d = 0) neg(pct(x, d)); two <- function(x) f3(x, 2)

rev_tabs <- list(
  s8 = function() tab_s8(), s9 = function() tab_s9(),          # defined in 11: wrong training settings (two rounds); one round with 30 to 200 draws
  s3 = function() {
    b <- rd("sim_S6_bootstrap.csv"); b[, family := factor(out_lab[family], out_lab)]; b[, wm := c(linear = "correct", nonlinear = "misspecified")[scenario]]; setorder(b, wm, family, n, rho, term); b[, family := as.character(family)]
    b[, `:=`(r = f3(rho, 1), b0 = neg(f3(bias)), b1 = neg(f3(bias_bc1)), b2 = neg(f3(bias_bc)), m0 = f3(rmse), m1 = f3(rmse_bc1), m2 = f3(rmse_bc), m3 = f3(rmse_full), c0 = two(cov_model), c1 = two(cov_bc1), c2 = two(cov_bc), c3 = two(cov_full))]
    longtab(b, c("wm", "family", "n", "r", "term", "b0", "b1", "b2", "m0", "m1", "m2", "m3", "c0", "c1", "c2", "c3"),
      c("Model", "Outcome", "$n$", "$\\rho$", "Term", h2("Bias:", "0"), "1", "2", h2("RMSE:", "0"), "1", "2", "full", h2("Cover:", "0"), "1", "2", "full"),
      "Study 6: \\TreeIPF{} without bootstrap correction (0) and after one or two rounds of 30 refits (1, 2), 100 cohorts per setting. Full: full-data regression inside the region of \\TreeIPF{}. Model: working model, correct (outcome models of Study 1) or misspecified (nonlinear setting of Study 5). For X5, which has no effect, one minus the coverage is the Type I error.",
      "tab:s3", "tab_s3_bootstrap.tex", "lllllrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{2pt}\\scriptsize") },
  libs_main = function() {
    # same layout as the edited main table; blocks: tuned models, default settings, class weights
    p <- rd("bdm_libs_performance.csv"); inf <- rd("bdm_libs_info.csv"); q <- rd("rev_default_performance.csv"); qi <- rd("rev_default_info.csv"); w <- rd("rev_weights_performance.csv"); wi <- rd("rev_weights_info.csv")
    line <- function(d, lab, nh, ns) { A <- d[method == "TreeIPF" & term %in% X4]; B <- d[method == "TreeIPF + bootstrap" & term %in% X4]; rr <- merge(A[, .(term, r0 = rmse)], B[, .(term, r1 = rmse)], by = "term")
      paste(lab, sprintf("%s (%s)", f3(nh, 0), f3(ns, 0)), sgn(median(A$rel_bias)), two(median(A$coverage)), pct(d[method == "TreeIPF" & term == "X5"]$reject), sgn(median(B$rel_bias)), two(median(B$coverage)), two(min(B$coverage)), pct(d[method == "TreeIPF + bootstrap" & term == "X5"]$reject), two(median(rr$r1 / rr$r0)), sep = " & ") |> paste("\\\\") }
    hd <- function(s) sprintf("\\multicolumn{10}{@{}l}{\\textit{%s}} \\\\", s); L <- c("\\begin{table*}[!t]", "\\caption{Results for files of four libraries before and after bootstrap correction (Study~7)}\\label{tab:libs}", "\\footnotesize\\setlength{\\tabcolsep}{2pt}",
      "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}lrrrrrrrrr@{}}", "\\toprule", " & & \\multicolumn{3}{c}{Before correction} & \\multicolumn{4}{c}{After correction} & \\\\", "\\cmidrule(lr){3-5}\\cmidrule(lr){6-9}",
      "Library & $\\hat n$ (SD) & Bias \\% & Coverage & Type I \\% & Bias \\% & Coverage & Lowest & Type I \\% & RMSE ratio \\\\")
    for (fam in names(out_lab)) { L <- c(L, "\\midrule", hd(paste(out_lab[fam], "outcome"))); for (k in names(lib_lab)) { i <- inf[family == fam & setting == k & method == "TreeIPF"]; L <- c(L, line(p[family == fam & setting == k], lib_lab[k], i$n_hat_mean, i$n_hat_sd)) } }
    if (!is.null(q)) for (fam in names(out_lab)) { L <- c(L, "\\midrule", hd(paste0(out_lab[fam], " outcome, default training settings"))); for (k in names(lib_lab)) { i <- qi[family == fam & setting == k]; if (nrow(i)) L <- c(L, line(q[family == fam & setting == k], lib_lab[k], i$n_hat, i$n_hat_sd)) } }
    if (!is.null(w)) { L <- c(L, "\\midrule", hd("Rare binary outcome, class weights (undone by \\TreeIPF{})")); for (k in names(lib_lab)[1:3]) { i <- wi[setting == k]; L <- c(L, line(w[setting == k], lib_lab[k], i$n_hat, i$n_hat_sd)) } }
    L <- c(L, "\\botrule", "\\end{tabular*}", "\\par\\vspace{2pt}\\noindent{\\scriptsize $n=1500$, $\\rho=0.4$, 100 cohorts per row, two rounds of 30 refits by the same library. $\\hat n$ (SD): mean and SD, over the cohorts, of the cohort size from the file. Bias, coverage and RMSE ratio (after/before): medians over the four predictors with an effect; Lowest: lowest of the four coverages. Type I: Type I error, the rejection rate for the null predictor $X_5$. Monte Carlo SE of a coverage near 0.95: 0.022. All predictors one by one: Additional file~1, Tables~\\ref{SUPlibs}, \\ref{SUPweights} and~\\ref{SUPdefcoef}.}", "\\end{table*}")
    write_tab(L, "tab_libs_boot.tex") },
  weights = function() {
    w <- rd("rev_weights_performance.csv"); if (is.null(w)) return(invisible()); g <- function(m, k) { x <- w[method == m, .(setting, term, b = rel_bias, s = se_sd, c = coverage, r = reject)]; setnames(x, c("b", "s", "c", "r"), paste0(c("b", "s", "c", "r"), k)); x }
    z <- Reduce(function(a, b) merge(a, b, by = c("setting", "term")), list(g("TreeIPF, weights ignored", 0), g("TreeIPF", 1), g("TreeIPF + bootstrap", 2), g("Oracle", 3))); z[, s := factor(lib_lab[setting], lib_lab)]; setorder(z, s, term); z[, s := as.character(s)]
    for (k in 0:3) { z[, paste0("B", k) := ifelse(term == "X5", "--", sgn(get(paste0("b", k))))]; z[, paste0("S", k) := two(get(paste0("s", k)))]; z[, paste0("C", k) := two(get(paste0("c", k)))] }
    longtab(z, c("s", "term", "B0", "S0", "C0", "B1", "S1", "C1", "B2", "S2", "C2", "C3"), c("File", "Term", h2("Ignored:", "bias \\%"), "SE/SD", "cover", h2("Undone:", "bias \\%"), "SE/SD", "cover", h2("Corrected:", "bias \\%"), "SE/SD", "cover", h2("Full data:", "cover")),
      "Study 7, class weights: models for a rare outcome (about 11\\% events, $n=1500$, $\\rho=0.4$, 100 cohorts per library) trained with weights that balance the classes. Ignored: the file is read as if it had no weights. Undone: Section~\\ref{sec:cw}. Corrected: undone, after the bootstrap. For X5, one minus the coverage is the Type I error.", "tab:Sweights", "tab_r_weights.tex", "llrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3pt}")
    i <- rd("rev_weights_info.csv"); i[, s := factor(lib_lab[setting], lib_lab)]; setorder(i, s); i[, `:=`(s = as.character(s), a = sprintf("%s (%s)", f3(n_asis, 0), f3(n_asis_sd, 0)), b = sprintf("%s (%s)", f3(n_hat, 0), f3(n_hat_sd, 0)), c = pct(events, 1), d = pct(risk_asis, 1), e = pct(risk, 1), f = f3(shift, 2), g = f3(log_w, 2), h = f3(rounds, 0))]
    longtab(i, c("s", "h", "a", "b", "c", "d", "e", "f", "g"), c("File", "Trees", h2("$\\hat n$ (SD),", "ignored"), h2("$\\hat n$ (SD),", "undone"), h2("Events", "(\\%)"), h2("Mean risk (\\%),", "ignored"), h2("Mean risk (\\%),", "undone"), h2("Constant", "$a$"), "$\\log w$"),
      "Study 7, class weights: cohort size (true value 1{,}500) and mean risk from the file, and the constant subtracted on the log-odds scale; means over 100 cohorts.", "tab:Sweightsinfo", "tmpw.tex", "lrrrrrrrr", pre = "\\setlength{\\tabcolsep}{4pt}"); append_tab(c("tab_r_weights.tex", "tmpw.tex"), "tab_r_weights.tex") },
  leak = function() {
    w <- rd("rev_leak_performance.csv"); if (is.null(w)) return(invisible()); m <- c("TreeIPF" = 0, "TreeIPF + bootstrap, one round" = 1, "TreeIPF + bootstrap" = 2, "Full data inside" = 3); z <- w[method %in% names(m)]; z[, k := m[method]]
    z <- dcast(z, family + n + term ~ k, value.var = c("bias", "coverage", "rmse")); z[, f := factor(out_lab[family], out_lab)]; setorder(z, f, n, term); z[, f := as.character(f)]
    for (k in 0:3) { z[, paste0("B", k) := neg(f3(get(paste0("bias_", k))))]; z[, paste0("C", k) := two(get(paste0("coverage_", k)))] }
    longtab(z, c("f", "n", "term", "B0", "C0", "B1", "C1", "B2", "C2", "B3", "C3"), c("Outcome", "$n$", "Term", h2("No correction:", "bias"), "cover", h2("1 round:", "bias"), "cover", h2("2 rounds:", "bias"), "cover", h2("Full data inside:", "bias"), "cover"),
      "Study 4, second part: $X_5$ has no effect but a correlation of 0.7 with $X_1$ ($\\rho=0.4$, 100 cohorts per setting). For X5, one minus the coverage is the Type I error.", "tab:Sleak", "tab_r_leak.tex", "lrlrrrrrrrr", pre = "\\setlength{\\tabcolsep}{3.5pt}") },
  default = function() {
    p <- rd("rev_default_performance.csv"); if (is.null(p)) return(invisible()); g <- function(m, k) { x <- p[method == m, .(family, setting, term, b = rel_bias, s = se_sd, c = coverage)]; setnames(x, c("b", "s", "c"), paste0(c("b", "s", "c"), k)); x }
    z <- Reduce(function(a, b) merge(a, b, by = c("family", "setting", "term")), list(g("Ensemble on true X", 0), g("TreeIPF", 1), g("TreeIPF + bootstrap", 2))); z[, `:=`(f = factor(out_lab[family], out_lab), s = factor(lib_lab[setting], lib_lab))]; setorder(z, f, s, term); z[, `:=`(f = as.character(f), s = as.character(s))]
    for (k in 0:2) { z[, paste0("B", k) := ifelse(term == "X5", "--", sgn(get(paste0("b", k))))]; z[, paste0("S", k) := two(get(paste0("s", k)))]; z[, paste0("C", k) := two(get(paste0("c", k)))] }
    longtab(z, c("f", "s", "term", "B0", "B1", "S1", "C1", "B2", "S2", "C2"), c("Outcome", "File", "Term", h2("Model part", "(\\%)"), h2("TreeIPF:", "bias \\%"), "SE/SD", "cover", h2("+ bootstrap:", "bias \\%"), "SE/SD", "cover"),
      "Study 7, default training settings of the libraries ($n=1500$, $\\rho=0.4$, 100 cohorts per row). For X5, one minus the coverage is the Type I error.", "tab:Sdefcoef", "tab_r_default.tex", "lllrrrrrrr", pre = "\\setlength{\\tabcolsep}{4pt}") },
  markov = function() {
    i <- rd("rev_markov.csv"); if (is.null(i)) return(invisible()); i[, `:=`(a = pct(share), b = two(cosplit), c = two(true), d = sprintf("%s (%s)", two(rebuilt), two(sd)), e = two(true12), f = two(rebuilt12))]
    longtab(i, c("a", "b", "c", "d", "e", "f"), c(h2("Trees that split on both", "along one path (\\%)"), h2("Co-split", "mass"), h2("True correlation", "$X_2$, $X_3$"), h2("Rebuilt", "(SD)"), h2("True correlation", "$X_1$, $X_2$"), "Rebuilt"),
      "Rebuilt correlation and common paths: boosted files with 200 trees of depth two ($n=3{,}000$, 50 cohorts per row). A given share of the trees splits on $X_2$ and $X_3$ along one path; the other trees split on $X_1$ first and then on $X_2$ on one side and on $X_3$ on the other.", "tab:Smarkov", "tab_r_markov.tex", "rrrrrr") },
  nodes = function() {
    d <- rbindlist(lapply(c("physio", "pima", "diabetes"), function(k) rd(sprintf("rev_node_values_%s.csv", k))), fill = TRUE); if (!nrow(d)) return(invisible())
    if (!"first_tree_count" %in% names(d)) d[, first_tree_count := NA_real_]
    ex <- function(x) ifelse(is.na(x), "--", ifelse(x < 1e-15, "$<10^{-15}$", gsub("e-0?", "\\\\times10^{-", paste0("$", formatC(x, format = "e", digits = 0), "}$")))); big <- function(x, k) mapply(function(u, v) if (is.na(u)) "--" else gsub(",", "{,}", formatC(u, format = "f", digits = v, big.mark = ","), fixed = TRUE), x, k)
    d[, n1 := ifelse(is.na(first_tree_count), n_from_counts, first_tree_count)]
    d[, `:=`(fl = c(physio = "PhysioNet", pima = "Pima", "diabetes (published)" = "Diabetes*")[file], trees = as.character(trees), a = big(nodes, 0), b = ex(share_error_median), c = ex(share_error_max), e = big(round(n1, 1), ifelse(abs(n1 - round(n1)) < 0.05, 0, 1)), f = big(n_from_values, ifelse(library == "scikit-learn", 0, 1)), g = two(cor_counts), h = two(cor_values), m1 = ifelse(is.na(mean_err_counts), "--", f3(mean_err_counts, 3)), m2 = ifelse(is.na(mean_err_values), "--", f3(mean_err_values, 3)))]; d[g != "--", g := neg(g)]; d[h != "--", h := neg(h)]
    p <- rd("rev_node_values_published.csv")
    if (!is.null(p)) { p[, src := sub("_[0-4]$", "", file)]; q <- p[, .(e = big(stored[1], 0), f = big(computed[1], 1)), by = src]      # the five heart failure files differ by 0.1
      q[, `:=`(fl = c(clif = "Intensive care*", ecg_ai = "Heart failure* (five files)", covid_il_all = "COVID-19*, 8 predictors", covid_il_balanced = "COVID-19*, 5 predictors", lung = "Lung nodules*")[src], library = "LightGBM", a = "--", b = "--", c = "--", m1 = "--", m2 = "--", g = "--", h = "--")]; d <- rbind(d, q, fill = TRUE) }
    longtab(d, c("fl", "library", "a", "b", "c", "e", "f", "m1", "m2", "g", "h"), c("Data", "File", "Nodes", h2("Error:", "median"), "largest", h2("Size:", "counts"), "values", h2("Means:", "counts"), "values", h2("$r$:", "counts"), "values"),
      "Counts computed again from the node values after the counts had been deleted. Error: difference between the share of the patients in a node and the share computed from the node values. Size: cohort size read from the first tree, with its counts or covers and with the node values (and the gains, in boosted files); for the published LightGBM files the number of patients in the first tree. A star marks published files. Means: average error of the rebuilt predictor means in SD units. $r$: Pearson correlation between the true and the rebuilt pairwise correlations. LightGBM prints the values of inner nodes with six digits.", "tab:Snodes", "tab_r_nodes.tex", "llrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{2.5pt}\\scriptsize") },
  corr04 = function() {
    d <- rd("rev_corr04_performance.csv"); if (is.null(d)) return(invisible()); m <- c("Marg-IPF", "Marg-IPF + bootstrap", "Table 1 design", "Table 1 design + bootstrap", "TreeIPF", "TreeIPF + bootstrap")
    z <- Reduce(function(x, y) merge(x, y, by = c("family", "n", "term")), lapply(seq_along(m), function(k) { y <- d[method == m[k], .(family, n, term, b = rel_bias, c = coverage, r = rmse)]; setnames(y, c("b", "c", "r"), paste0(c("b", "c", "r"), k)); y }))
    z[, f := factor(fam_lab[family], fam_lab)]; setorder(z, f, n, term); z[, f := as.character(f)]; for (k in seq_along(m)) { z[, paste0("B", k) := ifelse(term == "X5", "--", sgn(get(paste0("b", k))))]; z[, paste0("C", k) := two(get(paste0("c", k)))]; z[, paste0("R", k) := f3(get(paste0("r", k)), 3)] }
    longtab(z, c("f", "n", "term", "B1", "C1", "B2", "C2", "R2", "B3", "C3", "B4", "C4", "R4", "B5", "C5", "B6", "C6", "R6"),
      c("Outcome", "$n$", "Term", h2("Marg-IPF", "bias \\%"), "cov.", h2("+ boot.", "bias \\%"), "cov.", "RMSE", h2("Table meth.", "bias \\%"), "cov.", h2("+ boot.", "bias \\%"), "cov.", "RMSE", h2("TreeIPF", "bias \\%"), "cov.", h2("+ boot.", "bias \\%"), "cov.", "RMSE"),
      "Marg-IPF, the baseline-table method (table method) and \\TreeIPF{} before and after their own bootstrap correction (+ boot., two rounds) at $\\rho=0.4$: relative bias, coverage (cov.) and RMSE. Same 100 cohorts per setting for all methods.", "tab:Scorrfour", "tab_r_corr04.tex", "lrlrrrrrrrrrrrrrrr", pre = "\\setlength{\\tabcolsep}{1.5pt}\\scriptsize") },
  events = function() {
    z <- data.table(source = c("Death in intensive care", "Lung nodules", "Diabetes", "Liver nodules (two files)", "Heart failure (five files)", "COVID-19 in Israel (two files)", "COVID-19 in South Africa"), lib = c("LightGBM", "LightGBM", "XGBoost", "XGBoost", "LightGBM", "LightGBM", "XGBoost"),
      share = c("6.179", "70.000", "1.971", "44.110", "5.486--5.496", "9.333", "--"), ev = c("1{,}059 of 17{,}139", "1{,}267 of 1{,}810", "2{,}922 of 148{,}283", "161 of 365", "513 or 514 of 9{,}352", "3{,}870 of 41{,}465", "--"), pub = c("1{,}059", "1{,}267", "2{,}922", "161", "(5.5\\%)", "(9.2\\%)", "(4.0\\%)"))
    longtab(z, names(z), c("Source", "File", h2("Share of events from", "starting value (\\%)"), h2("Events implied", "by the file"), h2("Published number", "of events")),
      "Number of patients with the outcome, computed from the starting value of the published models. The cohort sizes are those of the training sets (for the Israeli files and heart failure from the described split). XGBoost~2.1.4, which made the liver files, stores the result of one Newton step from 0.5, which was inverted. In brackets: published share in the whole cohort, where the number for the training set is not printed. The South African file starts from a fixed value, so its share of events (4.0\\%, main text) was computed from the node values of its first tree.", "tab:Sevents", "tab_r_events.tex", "llrll", pre = "\\setlength{\\tabcolsep}{4pt}") }
)
a <- commandArgs(TRUE); todo <- if (length(a)) strsplit(a[1], ",")[[1]] else names(rev_tabs)
for (nm in todo) tryCatch({ rev_tabs[[nm]](); cat(nm, "ok\n") }, error = function(e) cat(nm, "FAILED:", conditionMessage(e), "\n"))
