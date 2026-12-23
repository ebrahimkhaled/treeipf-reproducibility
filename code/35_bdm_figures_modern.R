# ==============================================================================
# 35_bdm_figures_modern.R  --  figures of the article (ggplot2), vector PDF, 170 mm wide
# In print the figures are 127 mm wide (three quarters of the file), so text is 9.4 to 11.5 pt here: 7 pt or more in print.
# Bold is kept for the panel letters and the four titles of Figure 1.
#
# usage: Rscript 35_bdm_figures_modern.R [names]
#   names: overview, bias, many, public, agree, stroke, disclosure (default: all)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(grid); library(ggrepel)
})
root_dir <- normalizePath(Sys.getenv("TREEIPF_ROOT", "."), winslash = "/")
res <- file.path(root_dir, "results"); fig <- file.path(root_dir, "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
which_figs <- if (length(args)) strsplit(args[1], ",")[[1]] else c("overview", "bias", "many", "public", "agree", "stroke", "disclosure")

# one colour for one thing in all figures
K <- c(full = "#2B2D42", tree = "#257DE0", boot = "#F26B2A", model = "#F2A600", rebuild = "#00A88A", marg = "#6A4CE2", naive = "#9AA1AC",
       lgb = "#5B7F00", xgb = "#C2367E", own = "#8A5A00")   # kinds of model files (Figures 4 and 6)
INK <- "#1F2A44"; INK2 <- "#565E73"; GRID <- "#E6E9EF"; BAND <- "#F4F6FB"; STRIP <- "#E8EEF9"
MINUS <- "\u2212"; RHO <- "\u03c1"
mn <- function(x) gsub("-", MINUS, x, fixed = TRUE)
B <- 11.5; SM <- 9.6 / 2.845276     # base size (pt) and small text inside the panels (mm)

theme_paper <- function(base = B) theme_minimal(base_size = base, base_family = "Arial") + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
  strip.background = element_rect(fill = STRIP, colour = NA), strip.text = element_text(colour = INK, size = base * 0.9, margin = margin(3, 3, 3, 3)),
  axis.text = element_text(colour = INK2, size = base * 0.84), axis.title = element_text(colour = INK, size = base * 0.92),
  plot.tag = element_text(face = "bold", size = base * 1.1, colour = "black"), plot.title = element_text(size = base * 0.92, colour = INK, hjust = 0.5),
  legend.text = element_text(size = base * 0.88, colour = INK), legend.title = element_blank(), legend.key.height = unit(4, "mm"), legend.key.width = unit(6, "mm"),
  legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0), plot.margin = margin(4, 5, 3, 3))
save_fig <- function(p, name, h, w = 6.69) { ggsave(file.path(fig, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf); cat("figure", name, "written\n") }

# ------------------------------------------------------------------------------
# bias and coverage in Study 1 (and Study 6 for the bootstrap)
# ------------------------------------------------------------------------------
fig_bias <- function() {
  pf <- fread(file.path(res, "sim_S1_performance.csv")); dc <- fread(file.path(res, "sim_S1_decomposition.csv")); bs <- fread(file.path(res, "sim_S6_bootstrap.csv"))
  cells <- CJ(rho = c(0, 0.4, 0.7), n = c(300L, 600L, 1500L)); cells[, x := .I + (rho == 0.4) * 0.7 + (rho == 0.7) * 1.4]
  tl <- c(X1 = 'X[1]~"(correlated)"', X2 = 'X[2]~"(correlated)"', X3 = 'X[3]~"(skewed)"', X4 = 'X[4]~"(binary)"')
  fl <- c(gaussian = "continuous\noutcome", binomial = "binary\noutcome"); lb <- labeller(fm = label_value, tm = label_parsed)
  lab <- function(d) d[, `:=`(tm = factor(tl[term], tl), fm = factor(fl[family], fl))][]
  d <- merge(cells, dc[term %in% names(tl)], by = c("rho", "n")); d <- merge(d, pf[method == "TreeIPF", .(family, term, rho, n, target)], by = c("family", "term", "rho", "n"))
  d[, `:=`(m = 100 * ensemble_part / target, r = 100 * (ensemble_part + reconstruction_part) / target)]
  bars <- lab(rbind(d[, .(family, term, x, lo = pmin(0, m), hi = pmax(0, m), part = "model part")], d[, .(family, term, x, lo = pmin(m, r), hi = pmax(m, r), part = "reconstruction part")]))
  bars[, part := factor(part, c("model part", "reconstruction part"))]
  mid <- cells[, .(x = mean(x)), by = rho]; zone <- data.table(lo = min(cells[rho == 0.4]$x) - 0.85, hi = max(cells[rho == 0.4]$x) + 0.85)
  sx <- scale_x_continuous(breaks = mid$x, labels = mid$rho, limits = c(0.2, 11.3), expand = c(0, 0))
  xl <- expression("correlation " * rho * " of " * X[1] * " and " * X[2])
  look <- theme(panel.grid.major.x = element_blank(), axis.ticks = element_blank(), panel.spacing.x = unit(2.2, "mm"), panel.spacing.y = unit(2.5, "mm"))
  a <- ggplot(bars) + geom_rect(data = zone, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), fill = BAND) +
    geom_rect(aes(xmin = x - 0.4, xmax = x + 0.4, ymin = lo, ymax = hi, fill = part)) + geom_hline(yintercept = 0, colour = INK2, linewidth = 0.4) +
    facet_grid(fm ~ tm, labeller = lb) + scale_fill_manual(values = c("model part" = K[["model"]], "reconstruction part" = K[["rebuild"]])) + sx +
    scale_y_continuous(breaks = c(-60, -40, -20, 0), labels = mn(c("-60", "-40", "-20", "0")), limits = c(-64, 4)) + labs(x = xl, y = "relative bias (%)", tag = "a") + theme_paper() + look + theme(legend.position = "top", strip.text.y = element_text(size = B * 0.84, lineheight = 0.9))
  cv <- merge(cells, pf[method %in% c("TreeIPF", "Oracle-interior") & term %in% names(tl), .(family, term, rho, n, method, coverage)], by = c("rho", "n"))
  bs <- bs[scenario == "linear" & term %in% names(tl)]; b <- merge(cells, bs[, .(family, term, rho, n, coverage = cov_bc, method = "TreeIPF + bootstrap")], by = c("rho", "n"))
  cv[bs, on = c("family", "term", "rho", "n"), same100 := i.cov_model]; cv[method == "TreeIPF" & !is.na(same100), coverage := same100]; cv[, same100 := NULL]   # both ends of a line: the 100 cohorts of Study 6
  cv <- lab(rbind(cv, b, use.names = TRUE)); cv[method == "Oracle-interior", method := "full-data regression, same region"]
  cv[, method := factor(method, c("TreeIPF", "TreeIPF + bootstrap", "full-data regression, same region"))]
  ar <- dcast(cv, family + term + rho + n + x + tm + fm ~ method, value.var = "coverage")[!is.na(`TreeIPF + bootstrap`)]
  ar <- ar[abs(`TreeIPF + bootstrap` - TreeIPF) > 0.06]
  p <- ggplot(cv) + geom_rect(data = zone, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), fill = BAND) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.95 - 2 * 0.0154, ymax = 0.95 + 2 * 0.0154, fill = "#CFD5E2", alpha = 0.7) +
    geom_segment(data = ar, aes(x = x - 0.24, xend = x + 0.24, y = TreeIPF, yend = `TreeIPF + bootstrap`), colour = K[["boot"]], linewidth = 0.45, alpha = 0.75) +
    geom_point(aes(x + c(-0.24, 0.24, 0)[as.integer(method)], coverage, colour = method, shape = method, size = method, stroke = 0.7)) + facet_grid(fm ~ tm, labeller = lb) +
    scale_colour_manual(values = c(K[["tree"]], K[["boot"]], K[["full"]])) + scale_shape_manual(values = c(16, 17, 1)) + scale_size_manual(values = c(1.9, 2.1, 1.5)) + sx +
    scale_y_continuous(breaks = c(0.25, 0.5, 0.75, 0.95), limits = c(0.18, 1.02)) + labs(x = xl, y = "coverage of 95% intervals", tag = "b") + theme_paper() + look + theme(legend.position = "top", strip.text.x = element_blank(), strip.text.y = element_text(size = B * 0.84, lineheight = 0.9))
  save_fig(a / p + plot_layout(heights = c(1, 1)), "fig_bias", 7.1)   # figure and legend together at most 225 mm high
}

# ------------------------------------------------------------------------------
# number of predictors (Study 9)
# ------------------------------------------------------------------------------
fig_many <- function() {
  p <- fread(file.path(res, "bdm_many_performance.csv")); i <- fread(file.path(res, "bdm_many_info.csv")); ps <- c(5, 12, 25, 50, 100)
  fl <- c(gaussian = "continuous outcome", binomial = "binary outcome"); F <- function(d) d[, `:=`(fm = factor(fl[family], fl), xp = match(p, ps))][]
  old <- "TreeIPF, plain grid, strict region"; look <- theme(legend.position = "top", legend.key.width = unit(5, "mm"), panel.spacing.y = unit(3, "mm"), strip.text = element_blank())
  sx <- scale_x_continuous(breaks = 1:5, labels = ps, limits = c(0.75, 5.25), expand = c(0, 0))
  w <- F(i[method %in% c("TreeIPF", old), .(family, p, method, v = w_true)]); w[, method := factor(ifelse(method == old, "without", "with relaxation rule"), c("with relaxation rule", "without"))]
  a <- ggplot(w, aes(xp, v, colour = method, linetype = method)) + geom_line(linewidth = 0.8) + geom_point(size = 2.1, aes(shape = method), fill = "white", stroke = 0.8) + facet_grid(fm ~ .) + sx +
    scale_colour_manual(values = c(K[["tree"]], K[["naive"]])) + scale_linetype_manual(values = c(1, 2)) + scale_shape_manual(values = c(16, 21)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = "number of predictors", y = "patients inside the region (share)", tag = "a") + theme_paper() + look + guides(colour = guide_legend(ncol = 1))
  ms <- c("Ensemble on true X" = "model part", "TreeIPF" = "TreeIPF", "TreeIPF + bootstrap" = "TreeIPF + bootstrap", "Oracle" = "full-data regression")
  cl <- c("model part" = K[["model"]], "TreeIPF" = K[["tree"]], "TreeIPF + bootstrap" = K[["boot"]], "full-data regression" = K[["full"]]); sh <- c("model part" = 15, "TreeIPF" = 16, "TreeIPF + bootstrap" = 17, "full-data regression" = 1)
  q <- F(p[method %in% names(ms), .(b = 100 * median(rel_bias), med = median(coverage), low = min(coverage)), by = .(family, p, method)]); q[, method := factor(ms[method], ms)]
  b <- ggplot(q[method != "full-data regression"], aes(xp, b, colour = method, shape = method)) + geom_hline(yintercept = 0, colour = INK2, linewidth = 0.4) + geom_line(linewidth = 0.8) + geom_point(size = 2.1) + facet_grid(fm ~ .) + sx +
    scale_colour_manual(values = cl, drop = TRUE) + scale_shape_manual(values = sh, drop = TRUE) + scale_y_continuous(limits = c(-42, 4), breaks = c(-40, -20, 0), labels = mn(c("-40", "-20", "0"))) +
    labs(x = "number of predictors", y = "median relative bias (%)", tag = "b") + theme_paper() + look + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
  cc <- q[method != "model part"]
  d <- ggplot(cc, aes(xp, med, colour = method, fill = method, shape = method)) + geom_ribbon(data = cc[method != "full-data regression"], aes(ymin = low, ymax = med), alpha = 0.16, colour = NA) +
    geom_hline(yintercept = 0.95, colour = INK2, linewidth = 0.4, linetype = 2) + geom_line(linewidth = 0.8) + geom_point(size = 2.1) + facet_grid(fm ~ .) + sx + scale_colour_manual(values = cl) + scale_fill_manual(values = cl, guide = "none") + scale_shape_manual(values = sh) +
    scale_y_continuous(limits = c(0.1, 1.01), breaks = c(0.25, 0.5, 0.75, 0.95)) + labs(x = "number of predictors", y = "coverage of 95% intervals", tag = "c") + theme_paper() + look + theme(strip.text = element_text(colour = INK, size = B * 0.9)) + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
  save_fig(a + b + d + plot_layout(widths = c(1, 1, 1.05)), "fig_many", 4.9)
}

# ------------------------------------------------------------------------------
# files published by other groups: rebuilt against published predictor means
# ------------------------------------------------------------------------------
swarm <- function(v, w) {                       # small beeswarm: shift points that would overlap
  o <- order(v); y <- numeric(length(v)); px <- py <- numeric(0)
  for (i in o) {
    for (s in c(0, as.vector(rbind(seq_len(60), -seq_len(60))) * 0.045)) if (!length(px) || all((abs(px - v[i]) / w)^2 + ((py - s) / 0.13)^2 >= 1)) break
    y[i] <- s; px <- c(px, v[i]); py <- c(py, s)
  }
  if (max(abs(y)) > 0.40) y <- y * 0.40 / max(abs(y))
  y
}
fig_public <- function() {
  d <- fread(file.path(res, "bdm_public_compare.csv")); tb <- fread(file.path(res, "bdm_public_table.csv"))
  g <- data.table(file = c("clif", paste0("ecg_ai_", 0:4), "covid_il_all", "covid_il_balanced", "lung", "covid_za", "liver_semantic", "liver_clinical", "diabetes_cn"),
    row = c("Death in intensive care", rep("Heart failure (5 files)", 5), "COVID-19 in Israel, 8 predictors", "COVID-19 in Israel, 5 predictors", "Lung nodules", "COVID-19 in South Africa", "Liver nodules, with imaging", "Liver nodules, without imaging", "Diabetes"),
    lib = c(rep("LightGBM files (counts)", 9), rep("XGBoost files (Hessian covers)", 4)))
  d <- merge(d, g, by = "file"); d[, z := sign(difference) * difference_sd]; lv <- rev(unique(g$row)); d[, y := match(row, lv)]
  d[, off := swarm(z, 0.012), by = row]
  s <- merge(tb, g, by = "file")[, .(n_pub = n_pub[1], n_hat = n_hat[1], k = sum(k), ok = sum(ok)), by = .(row, lib)][, y := match(row, lv)]
  big <- function(v) ifelse(is.na(v), "\u2013", format(round(v), big.mark = ",", trim = TRUE)); s[, `:=`(t1 = big(n_pub), t2 = big(n_hat), t3 = paste(ok, "of", k))]
  xr <- c(-0.25, 0.45); right <- 1.13; cols <- c(0.63, 0.85, 1.11)
  p <- ggplot(d) + geom_rect(data = s[y %% 2 == 1], aes(xmin = xr[1], xmax = right, ymin = y - 0.5, ymax = y + 0.5), fill = BAND) +
    annotate("rect", xmin = -0.1, xmax = 0.1, ymin = 0.5, ymax = 9.5, fill = "#CFD5E2", alpha = 0.6) + annotate("segment", x = 0, xend = 0, y = 0.5, yend = 9.5, colour = INK2, linewidth = 0.45) +
    geom_point(data = d[agree == TRUE], aes(z, y + off * 0.95, fill = lib), shape = 21, colour = "white", size = 2.1, stroke = 0.35) +
    geom_point(data = d[agree == FALSE], aes(z, y + off * 0.95, colour = lib), shape = 21, fill = "white", size = 1.75, stroke = 0.7) +
    geom_text(data = s, aes(cols[1], y, label = t1), hjust = 1, size = SM, colour = INK) + geom_text(data = s, aes(cols[2], y, label = t2), hjust = 1, size = SM, colour = INK) + geom_text(data = s, aes(cols[3], y, label = t3), hjust = 1, size = SM, colour = INK) +
    annotate("text", x = cols, y = 10.15, label = c("published\nsize", "size from\nthe file", "means that\nagree"), hjust = 1, vjust = 0.5, size = SM, lineheight = 0.9, colour = INK) +
    scale_colour_manual(values = c("LightGBM files (counts)" = K[["lgb"]], "XGBoost files (Hessian covers)" = K[["xgb"]]), guide = "none") +
    scale_fill_manual(values = c("LightGBM files (counts)" = K[["lgb"]], "XGBoost files (Hessian covers)" = K[["xgb"]])) +
    scale_y_continuous(breaks = seq_along(lv), labels = lv, limits = c(0.5, 10.6), expand = c(0, 0)) + scale_x_continuous(breaks = c(-0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4), labels = mn(c("-0.2", "-0.1", "0", "0.1", "0.2", "0.3", "0.4")), limits = c(xr[1], right), expand = c(0, 0)) +
    labs(x = "rebuilt minus published predictor mean (SD units)", y = NULL) + theme_paper() + theme(panel.grid.major = element_blank(), legend.position = "top", legend.justification = "left", axis.text.y = element_text(colour = INK, size = B * 0.86), axis.title.x = element_text(hjust = 0.12)) +
    guides(fill = guide_legend(override.aes = list(size = 2.8)))
  save_fig(p, "fig_published", 4.0)
}

# ------------------------------------------------------------------------------
# patient data: estimate from the file against the full-data regression
# ------------------------------------------------------------------------------
fig_agree <- function() {
  mo <- fread(file.path(res, "clinical_audit_moments.csv")); sdv <- mo[seed == 1 & cohort == "PhysioNet", .(term, emp_sd, var_type)]
  a <- merge(fread(file.path(res, "bdm_physio_coef.csv"))[file == "xgb" & term != "(Intercept)"], sdv, by = "term"); a[, `:=`(std = ifelse(var_type == "binary", est, est * emp_sd), run = seed)]
  g2 <- fread(file.path(res, "bdm_metabric_coef.csv"))[set == "all" & term != "(Intercept)"]; g2 <- merge(g2, unique(fread(file.path(res, "bdm_metabric_mom.csv"))[set == "all", .(term, sd)]), by = "term"); g2[, `:=`(std = est * sd, run = file)]
  ms <- c("TreeIPF" = "TreeIPF", "TreeIPF + bootstrap" = "TreeIPF + bootstrap", "Marg-IPF" = "Marg-IPF\n(marginals only)", "Naive-Unif" = "Naive-Unif\n(uniform inputs)"); cl <- setNames(c(K[["tree"]], K[["boot"]], K[["marg"]], K[["naive"]]), ms)
  ccc <- function(x, y) { k <- (length(x) - 1) / length(x); 2 * k * cov(x, y) / (k * (var(x) + var(y)) + (mean(x) - mean(y))^2) }
  nice <- data.table(term = c("bun10", "gcs_min", "creat_max"), lab = c("urea", "GCS", "creatinine"), dx = c(-0.02, 0.10, 0.12), dy = c(-0.33, -0.10, -0.17))
  one <- function(d, title, tag, last) {
    f <- d[method == "glm", .(x = mean(std)), by = term]; e <- merge(d[method %in% names(ms) & !is.na(std)], f, by = "term")
    cc <- e[, .(v = ccc(std, x)), by = .(method, run)][, .(v = median(v)), by = method]
    q <- e[, .(lo = quantile(std, 0.05), mid = median(std), hi = quantile(std, 0.95), x = x[1]), by = .(term, method)]; q[, m := factor(ms[method], ms)]; cc[, m := factor(ms[method], ms)]
    L <- max(abs(c(q$lo, q$hi, q$x))) * 1.06; cat(title, "concordance:", paste(cc$method, round(cc$v, 3)), "\n")
    wrong <- data.table(xmin = c(-L, 0), xmax = c(0, L), ymin = c(0, -L), ymax = c(L, 0)); tk <- if (L > 0.45) c(-0.5, 0, 0.5) else c(-0.2, 0, 0.2)
    ggplot(q) + geom_rect(data = wrong, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#FBEDEA") + geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.45, linetype = 2) +
      geom_linerange(aes(x, ymin = lo, ymax = hi, colour = m), linewidth = 0.7, alpha = 0.55) + geom_point(aes(x, mid, fill = m), shape = 21, colour = "white", size = 2.4, stroke = 0.45) +
      (if (last) NULL else geom_segment(data = merge(q[method == "TreeIPF"], nice, by = "term"), aes(x, mid, xend = x + dx * 0.8, yend = mid + dy * 0.72), linewidth = 0.3, colour = INK2)) +
      (if (last) NULL else geom_text(data = merge(q[method == "TreeIPF"], nice, by = "term"), aes(x + dx, mid + dy, label = lab, hjust = ifelse(term == "bun10", 0.5, 0)), vjust = 0.6, size = SM, colour = INK)) +
      geom_text(data = cc, aes(-L * 0.94, L * 0.76, label = sprintf("concordance\n%.2f", v)), hjust = 0, size = SM, lineheight = 0.95, colour = INK) +
      facet_wrap(~m, nrow = 1) + scale_colour_manual(values = cl, guide = "none") + scale_fill_manual(values = cl, guide = "none") + coord_fixed(xlim = c(-L, L), ylim = c(-L, L), expand = FALSE) +
      scale_x_continuous(breaks = tk, labels = mn(tk)) + scale_y_continuous(breaks = tk, labels = mn(tk)) + labs(x = if (last) "coefficient of the full-data regression (log odds per SD)" else NULL, y = paste0(title, "\nestimate from the file"), tag = tag) + theme_paper() +
      theme(panel.spacing.x = unit(2.4, "mm"), strip.text = if (last) element_blank() else element_text(size = B * 0.84, lineheight = 0.95), axis.title.y = element_text(lineheight = 1.05))
  }
  save_fig(one(a, "PhysioNet", "a", FALSE) / one(g2, "METABRIC", "b", TRUE), "fig_agreement", 4.7)
}

# ------------------------------------------------------------------------------
# stroke trial: pooled odds ratios from model files
# ------------------------------------------------------------------------------
fig_stroke <- function() {
  ma <- rbind(fread(file.path(res, "ist_meta_analysis.csv")), fread(file.path(res, "bdm_ist_xgb_meta.csv"))[strategy != "Gold: GLM in all 12"], fill = TRUE)
  lab <- c(consc_drowsy = "Impaired consciousness", rdef2 = "Arm or hand deficit", age10 = "Age (per 10 years)", rdef1 = "Facial deficit", ratrial = "Atrial fibrillation", ct_inf = "Infarct visible on CT", female = "Female sex", sbp10 = "Systolic BP (per 10 mmHg)")
  st <- data.table(strategy = c("Gold: GLM in all 12", "All 12 from ensembles: TreeIPF", "All 12 from ensembles: TreeIPF + bootstrap", "XGBoost files: TreeIPF", "XGBoost files: TreeIPF + bootstrap", "All 12 from ensembles: Naive-Unif"),
    kind = c("full-data regressions", "own boosting", "own boosting", "XGBoost files", "XGBoost files", "uniform inputs (Naive-Unif)"), fixed = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE), dy = c(0.30, 0.10, 0.10, -0.10, -0.10, -0.30))
  d <- merge(ma[term %in% names(lab)], st, by = "strategy"); g <- d[strategy == st$strategy[1]][order(OR)]$term; d[, y := match(term, g)]
  kl <- c("full-data regressions", "own boosting", "XGBoost files", "uniform inputs (Naive-Unif)"); d[, kind := factor(kind, kl)]; cl <- setNames(c(K[["full"]], K[["own"]], K[["xgb"]], K[["naive"]]), kl)
  ar <- dcast(d[kind %in% kl[2:3]], term + kind + y + dy ~ fixed, value.var = "OR"); setnames(ar, c("FALSE", "TRUE"), c("raw", "cor"))
  band <- data.table(y = seq(1, 7, 2))
  p <- ggplot(d) + geom_rect(data = band, aes(xmin = 0, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5), fill = BAND) + geom_vline(xintercept = 1, colour = INK2, linewidth = 0.45) +
    geom_linerange(data = d[fixed == TRUE], aes(xmin = OR_lb, xmax = OR_ub, y = y + dy, colour = kind), linewidth = 0.75) +
    geom_segment(data = ar, aes(x = raw, xend = cor, y = y + dy, yend = y + dy, colour = kind), linewidth = 0.4, linetype = 3) +
    geom_point(data = d[fixed == FALSE], aes(OR, y + dy, colour = kind), shape = 21, fill = "white", size = 1.9, stroke = 0.8, show.legend = FALSE) +
    geom_point(data = d[fixed == TRUE], aes(OR, y + dy, colour = kind, shape = kind), size = 2.3) + scale_colour_manual(values = cl) + scale_shape_manual(values = setNames(c(18, 16, 17, 4), kl)) +
    scale_x_log10(breaks = c(1, 1.5, 2, 3, 5), limits = c(0.88, 6.7), expand = c(0, 0)) + scale_y_continuous(breaks = seq_along(g), labels = lab[g], limits = c(0.5, 8.5), expand = c(0, 0)) +
    labs(x = "pooled odds ratio (log scale)", y = NULL, tag = "a") + theme_paper() + theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = B * 0.86)) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  h <- d[fixed == TRUE]; h[, col := match(kind, kl)]
  i2 <- ggplot(h, aes(col, y, fill = I2)) + geom_tile(width = 0.94, height = 0.9) + geom_text(aes(label = round(I2), colour = I2 > 55), size = SM) + scale_colour_manual(values = c("TRUE" = "white", "FALSE" = INK), guide = "none") +
    scale_fill_gradient(low = "#EEF3FC", high = "#1D4F9C", limits = c(0, 100), guide = "none") + scale_x_continuous(breaks = 1:4, labels = c("full data", "own", "XGBoost", "uniform"), position = "top", expand = c(0, 0)) + scale_y_continuous(limits = c(0.5, 8.5), expand = c(0, 0)) +
    labs(x = expression(I^2 ~ "(%)"), y = NULL, tag = "b") + theme_paper() + theme(axis.text.y = element_blank(), axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0), panel.grid.major = element_blank(), plot.margin = margin(4, 20, 3, 3))
  save_fig(p + i2 + plot_layout(widths = c(2.45, 1)), "fig_stroke", 4.8)
}

# ------------------------------------------------------------------------------
# what the counts disclose: heat maps over depth and leaf size
# ------------------------------------------------------------------------------
fig_disclosure <- function() {
  s <- fread(file.path(res, "bdm_small_leaves_refined.csv")); a <- s[, .(means = mean(L_mean), correlations = mean(cor_r)), by = .(cohort, depth, minleaf)]
  sp <- s[depth > 1, .(means = mean(L_split)), by = .(cohort, minleaf)]; ls <- c(5, 10, 25, 50, 100, 200)
  d <- melt(a, id.vars = c("cohort", "depth", "minleaf"), variable.name = "what", value.name = "v"); d[, row := paste("depth", depth)]
  d <- rbind(d[, .(cohort, minleaf, what, v, row)], sp[, .(cohort, minleaf, what = "means", v = means, row = "splits only")])
  rl <- c("splits only", "depth 1", "depth 2", "depth 3", "depth 4", "depth 6"); d[, `:=`(row = factor(row, rl), x = factor(minleaf, ls), w = factor(what, c("means", "correlations"), c("predictor means (score)", "correlations (Pearson r)")),
    co = factor(cohort, c("PhysioNet", "Pima"), c("PhysioNet (n = 11,607)", "Pima (n = 532)")))]
  p <- ggplot(d, aes(x, row, fill = pmax(pmin(v, 1), 0))) + geom_tile(width = 0.94, height = 0.92) + geom_text(aes(label = mn(sprintf("%.2f", v)), colour = v > 0.62), size = SM) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = INK), guide = "none") + facet_grid(w ~ co, scales = "free", space = "free") +
    scale_fill_gradientn(colours = c("#F3F6FC", "#C5DAF8", "#6CA8EE", "#257DE0", "#123F7C"), limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0 or less", "0.5", "1"), name = "disclosed") +
    labs(x = "minimum leaf size (patients)", y = NULL) + theme_paper() + theme(panel.grid.major = element_blank(), legend.position = "right", legend.title = element_text(size = B * 0.88, colour = INK), legend.key.height = unit(9, "mm"), legend.key.width = unit(3.5, "mm"),
      axis.text.y = element_text(colour = INK), legend.box.margin = margin(0, 0, 0, 0))
  save_fig(p, "fig_disclosure", 4.5)
}

RUN <- list(bias = fig_bias, many = fig_many, public = fig_public, agree = fig_agree, stroke = fig_stroke, disclosure = fig_disclosure)
if (file.exists(file.path(root_dir, "code", "35b_overview_figure.R"))) { source(file.path(root_dir, "code", "35b_overview_figure.R")); RUN$overview <- fig_overview }
if (sys.nframe() == 0L) for (k in which_figs) if (!is.null(RUN[[k]])) tryCatch(RUN[[k]](), error = function(e) message("figure ", k, ": ", conditionMessage(e)))
