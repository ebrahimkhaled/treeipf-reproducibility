# ==============================================================================
# 35b_overview_figure.R  --  Figure 1: from the shared file to coefficients and cohort statistics
# sourced by 35_bdm_figures_modern.R; every number comes from the stored toy example, nothing is smoothed
# ==============================================================================

# the toy example: 2,000 patients, two predictors with a correlation of 0.6, own boosting code; stored after the first run
toy_example <- function() {
  f <- file.path(res, "reps", "bdm_real", "toy_overview.rds")
  if (file.exists(f)) return(readRDS(f))
  set.seed(7); n <- 2000
  X <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .6, .6, 1), 2)); colnames(X) <- c("X1", "X2")
  y <- 1 + X[, 1] + 0.6 * X[, 2] + rnorm(n)
  set.seed(9); gb <- fit_cv_gbt(X, y, "gaussian", B_max = 120L, lr = 0.1, maxdepth = 2L, minbucket = 20L, nfolds = 3L)
  set.seed(10); fg <- tree_ipf(gb, M = 20000L, alpha = 0.05)
  set.seed(11); bt <- tree_ipf_boot(gb, fg, B_boot = 30L, M = 5000L, alpha = 0.05)
  o <- list(X = X, y = y, gb = gb, fg = fg, bt = bt, full = ipd_glm(X, y, "gaussian"))
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); saveRDS(o, f); o
}

fig_overview <- function() {
  source(file.path(root_dir, "code", "00_tree_ipf_lib.R")); source(file.path(root_dir, "code", "21_bdm_lib.R"))
  o <- toy_example(); X <- o$X; gb <- o$gb; fg <- o$fg; n <- nrow(X)
  both <- which(vapply(gb$trees, function(t) all(1:2 %in% t$feat), TRUE))[1:2]
  r2 <- readRDS(file.path(res, "reps", "bdm_real", "toy_overview_round2.rds")); est <- r2$est; se <- r2$se     # after the second round (49_rev_toy.R)
  BLUE <- "#1B5FB4"; LINE <- "#C3CAD8"

  # ---- panel a: drawn in mm ------------------------------------------------------------------------
  txt <- function(x, y, s, size = 9.6, col = INK, face = "plain", hj = 0.5, parse = FALSE, lh = 0.92) annotate("text", x = x, y = y, label = s, size = size / .pt, colour = col, fontface = face, hjust = hj, family = "Arial", parse = parse, lineheight = lh)
  rr <- function(x0, x1, y0, y1, fill, col = NA, r = 0.8, lwd = 0.8) annotation_custom(roundrectGrob(r = unit(r, "mm"), gp = gpar(fill = fill, col = col, lwd = lwd)), xmin = x0, xmax = x1, ymin = y0, ymax = y1)
  seg <- function(x, y, xe, ye, col = "#8A94AB", lw = 0.5) annotate("segment", x = x, y = y, xend = xe, yend = ye, colour = col, linewidth = lw)
  zone <- function(x0, x1, title, col) list(rr(x0, x1, 0.4, 66, "white", LINE, r = 1.1, lwd = 0.9), annotate("rect", xmin = x0 + 0.25, xmax = x1 - 0.25, ymin = 58.2, ymax = 65.2, fill = adjustcolor(col, 0.13)),
    seg(x0 + 0.6, 65.6, x1 - 0.6, 65.6, col, 1.2), txt((x0 + x1) / 2, 61.6, title, 10.5, INK, "bold"))
  to <- function(x) annotate("segment", x = x, xend = x + 5.1, y = 32, yend = 32, colour = INK2, linewidth = 0.6, arrow = arrow(length = unit(1.7, "mm"), type = "closed"))
  g <- ggplot() + coord_fixed(xlim = c(0, 170), ylim = c(0, 66.5), expand = FALSE) + theme_void(base_family = "Arial") + theme(plot.margin = margin(15, 0, 2, 0))

  # the cohort, which stays with its owner
  g <- g + zone(0, 31, "Training cohort", "#7C879E") + rr(1.4, 29.6, 21.6, 56.2, "white", LINE, r = 0.6) + seg(2.8, 50.2, 28.2, 50.2, LINE, 0.4); cx0 <- c(6.4, 15.5, 24.6)
  for (k in 1:3) g <- g + txt(cx0[k], 53.2, c("X[1]", "X[2]", "Y")[k], 10, INK, parse = TRUE) + txt(cx0[k], 24.2, "\u2026", 9.6, INK2)
  tb <- round(cbind(X, o$y)[1:5, ], 1); for (i in 1:5) for (k in 1:3) g <- g + txt(cx0[k] + 3.1, 52.4 - 4.95 * i, mn(formatC(tb[i, k], format = "f", digits = 1)), 9.4, INK2, hj = 1)
  g <- g + txt(15.5, 15.6, "2,000 patients", 9.8) + txt(15.5, 9.4, "not shared", 9.8, "#B5480F") + to(31.6)

  # the file: one tree with its counts
  g <- g + zone(37.3, 82.8, "Shared model file", K[["tree"]]) + rr(42.6, 81.7, 18.4, 54.4, "#EAF2FE", "#BCD3F6") + rr(40.6, 80.1, 17.2, 55.4, "#F3F8FF", "#BCD3F6") + rr(38.4, 78.5, 16, 56.4, "white", "#8DB7F2")
  tr <- gb$trees[[both[1]]]; xs <- c(58.45, 48.55, 68.35); ys <- c(51.6, 40.4, 40.4); rl <- tr$left[1]; rR <- tr$right[1]; cx <- list(c(43.6, 53.5), c(63.4, 73.3))
  lab <- function(r) sprintf('X[%d] < "%s"', tr$feat[r], mn(sprintf("%.2f", tr$thr[r]))); cap <- function(k, r) list(rr(xs[k] - 9.1, xs[k] + 9.1, ys[k] - 2.9, ys[k] + 2.9, "#F1F3F8", "#B9C3D6"), txt(xs[k], ys[k], lab(r), 9.6, parse = TRUE))
  for (k in 2:3) g <- g + seg(xs[1], ys[1] - 2.9, xs[k], ys[k] + 2.9)
  for (s in 1:2) { r <- c(rl, rR)[s]; kids <- c(tr$left[r], tr$right[r])
    for (k in 1:2) g <- g + seg(xs[s + 1], ys[s + 1] - 2.9, cx[[s]][k], 30.6) + rr(cx[[s]][k] - 4.6, cx[[s]][k] + 4.6, 18.2, 30.6, "#E6F0FE", K[["tree"]], r = 0.5) + txt(cx[[s]][k], 27, sprintf("%d", tr$size[kids[k]]), 10.2, BLUE, "bold") + txt(cx[[s]][k], 21.6, mn(sprintf("%+.1f", tr$value[kids[k]])), 9.4, INK2)
    g <- g + cap(s + 1, r) }
  g <- g + cap(1, 1L) + txt(60, 11.4, sprintf("%d trees with leaf values", length(gb$trees)), 9.6, INK2) + txt(60, 6.0, "and patients per leaf", 9.6, BLUE) + to(83.4)

  # the four steps
  g <- g + zone(89.1, 119.6, "TreeIPF", K[["rebuild"]]); st <- c("predictor\ndistribution", "regression", "standard\nerrors", "bootstrap\ncorrection"); t <- seq(0, 2 * pi, length.out = 60)
  for (k in 1:4) { y <- 50.6 - (k - 1) * 13.4; g <- g + rr(90.5, 118.2, y - 5.6, y + 5.6, "white", "#A9DCD0", r = 0.6) + annotate("polygon", x = 94.7 + 2.7 * cos(t), y = y + 2.7 * sin(t), fill = "#DDF3EE") + txt(94.7, y, k, 10, "#00765F") + txt(99, y, st[k], 9.6, INK, hj = 0) }
  g <- g + to(120.2)

  # what comes out
  g <- g + zone(125.9, 170, "Results", K[["full"]]) + rr(127.3, 168.6, 32.4, 56.6, "white", LINE, r = 0.6) + rr(127.3, 168.6, 1.8, 30.4, "white", LINE, r = 0.6); px <- function(v) 136 + (v - 0.5) / 0.6 * 30
  for (j in 1:2) { y <- 52.4 - (j - 1) * 6.8; g <- g + txt(131.4, y, sprintf("beta[%d]", j), 10.5, parse = TRUE) + seg(px(0.5), y, px(1.1), y, GRID) + annotate("point", x = px(o$full$est[j + 1]), y = y + 1.4, colour = K[["full"]], size = 2.7, shape = 18) +
    seg(px(est[j + 1] - 1.96 * se[j + 1]), y - 1.1, px(est[j + 1] + 1.96 * se[j + 1]), y - 1.1, K[["boot"]], 0.9) + annotate("point", x = px(est[j + 1]), y = y - 1.1, colour = K[["boot"]], size = 2.3, shape = 17) }
  for (v in c(0.6, 0.8, 1.0)) g <- g + txt(px(v), 40.8, sprintf("%.1f", v), 9.4, INK2)
  g <- g + annotate("point", x = 130.6, y = 35.6, colour = K[["full"]], size = 2.7, shape = 18) + txt(132.6, 35.6, "full data", 9.4, INK2, hj = 0) + annotate("point", x = 151.2, y = 35.6, colour = K[["boot"]], size = 2.2, shape = 17) + txt(153.2, 35.6, "TreeIPF", 9.4, INK2, hj = 0)
  g <- g + txt(155, 26.8, "full data", 9.4, INK2, hj = 1) + txt(167, 26.8, "file", 9.4, BLUE, hj = 1) + seg(128.8, 23.6, 167, 23.6, LINE, 0.4)
  rows <- list(c("size", format(n, big.mark = ","), format(gb$n_hat, big.mark = ",")), c("mean~X[1]", sprintf("%.2f", mean(X[, 1])), sprintf("%.2f", fg$moments$mean[1])), c("correlation", sprintf("%.2f", cor(X)[1, 2]), sprintf("%.2f", fg$moments$cor[1, 2])))
  for (i in 1:3) { y <- 26.2 - 6.3 * i; g <- g + txt(128.8, y, rows[[i]][1], 9.6, INK, hj = 0, parse = TRUE) + txt(155, y, rows[[i]][2], 9.6, INK, hj = 1) + txt(167, y, rows[[i]][3], 9.6, BLUE, hj = 1) }

  # ---- panels b to d: the example ------------------------------------------------------------------
  lim <- c(-3, 3); br <- c(-2, 0, 2); sx <- scale_x_continuous(breaks = br, labels = mn(br), expand = c(0, 0)); sy <- scale_y_continuous(breaks = br, labels = mn(br), expand = c(0, 0)); sq <- coord_cartesian(xlim = lim, ylim = lim)
  small <- theme(panel.grid.major = element_blank(), panel.border = element_rect(colour = "#8A94AB", fill = NA, linewidth = 0.4), plot.title = element_text(margin = margin(0, 0, 3, 0)), axis.title.y = element_text(margin = margin(0, 1, 0, 0)), plot.margin = margin(2, 4, 2, 2))
  boxes <- function(tr, r = 1L, b = c(-3, 3, -3, 3)) { if (tr$feat[r] == 0L) return(data.frame(x0 = b[1], x1 = b[2], y0 = b[3], y1 = b[4], share = tr$size[r] / tr$size[1]))
    j <- tr$feat[r]; h <- tr$thr[r]; bl <- b; bq <- b; if (j == 1L) { bl[2] <- min(b[2], h); bq[1] <- max(b[1], h) } else { bl[4] <- min(b[4], h); bq[3] <- max(b[3], h) }; rbind(boxes(tr, tr$left[r], bl), boxes(tr, tr$right[r], bq)) }
  pts <- data.frame(x = X[, 1], y = X[, 2])
  one <- function(k, tag) { bx <- boxes(gb$trees[[both[k]]]); bx$cx <- (bx$x0 + bx$x1) / 2; bx$cy <- (bx$y0 + bx$y1) / 2; bx$rot <- ifelse(bx$x1 - bx$x0 < 1.3, 90, 0)
    ggplot() + geom_rect(data = bx, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = share), colour = "white", linewidth = 1) + geom_point(data = pts, aes(x, y), size = 0.2, colour = INK, alpha = 0.16) +
      geom_label(data = bx, aes(cx, cy, label = sprintf("%.0f%%", 100 * share), angle = rot), size = SM, colour = INK, fill = alpha("white", 0.82), border.colour = NA, label.padding = unit(0.7, "mm")) +
      scale_fill_gradient(low = "#E3EDFC", high = "#6CA8EE", limits = c(0.10, 0.40), guide = "none") + sx + sy + sq + labs(x = expression(X[1]), y = expression(X[2]), title = sprintf("tree %d", both[k]), tag = tag) + theme_paper() + small }
  b1 <- one(1, "b"); b2 <- one(2, NULL) + labs(y = NULL)
  # the rebuilt distribution as it is: weights of the grid points added up in squares of 0.3; lines: the true distribution of the patients
  w <- 0.3; cell <- function(v) (floor(v / w) + 0.5) * w; q <- data.table(x = cell(fg$Z[, 1]), y = cell(fg$Z[, 2]), q = fg$q)[, .(q = sum(q)), by = .(x, y)][abs(x) < 3 & abs(y) < 3]
  th <- seq(0, 2 * pi, length.out = 200); L <- t(chol(matrix(c(1, 0.6, 0.6, 1), 2))); el <- rbindlist(lapply(c(0.50, 0.80, 0.95), function(p) { e <- L %*% rbind(cos(th), sin(th)) * sqrt(qchisq(p, 2)); data.table(x = e[1, ], y = e[2, ], p = p) }))
  c1 <- ggplot() + geom_tile(data = q, aes(x, y, fill = q), width = w, height = w) + geom_path(data = el, aes(x, y, group = p), colour = K[["boot"]], linewidth = 0.55) + scale_fill_gradientn(colours = c("#FFFFFF", "#CFE1FB", "#6CA8EE", "#257DE0", "#174F9C"), guide = "none") + sx + sy + sq +
    labs(x = expression(X[1]), y = NULL, title = sprintf("all %d trees", length(gb$trees)), tag = "c") + theme_paper() + small
  set.seed(13); xg <- seq(-3, 3, length.out = 241); bg <- fg$Z[sample.int(nrow(fg$Z), 400, TRUE, prob = fg$q), ]; pd <- sapply(xg, function(v) { b <- bg; b[, 1] <- v; mean(forest_link(gb, b)) }); lo <- fg$cuts$lo[1]; hi <- fg$cuts$hi[1]
  ins <- xg >= lo & xg <= hi; m0 <- mean(pd[ins]); c0 <- mean(xg[ins])
  d1 <- ggplot() + annotate("rect", xmin = c(-3, hi), xmax = c(lo, 3), ymin = -Inf, ymax = Inf, fill = "#EEF1F7") + geom_step(data = data.frame(x = xg, y = pd), aes(x, y), colour = INK, linewidth = 0.55) + seg(lo, m0 + fg$est[2] * (lo - c0), hi, m0 + fg$est[2] * (hi - c0), K[["tree"]], 1) +
    sx + scale_y_continuous(breaks = -1:3, labels = mn(-1:3)) + coord_cartesian(xlim = lim, ylim = range(pd) + c(-0.4, 0.4)) + labs(x = expression(X[1]), y = NULL, title = "prediction", tag = "d") + theme_paper() + small
  g <- g + labs(tag = "a") + theme(plot.tag = element_text(face = "bold", size = B * 1.1, family = "Arial"), plot.tag.position = c(0.004, 1.035))
  save_fig(wrap_elements(full = g) / (b1 + b2 + c1 + d1 + plot_layout(nrow = 1)) + plot_layout(heights = c(1.72, 1)), "fig_overview", 5.4)
  cat("toy: corrected", round(est[2:3], 3), "SE", round(se[2:3], 3), "full data", round(o$full$est[2:3], 3), "mass drawn in panel c", round(sum(q$q), 3), "\n")
}
