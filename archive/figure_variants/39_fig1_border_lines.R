# Fig. 1 (adopted): 10 border-line variations, black/grey x thickness x solid/dashed
# (Dec 14).
# Order of each vector: outer (+ education, diagnosis), middle (+ health, WMH), inner (cognitively unimpaired only).
outdir <- "plots_simplified/variants/border_lines"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
k <- "#191919"; dg <- "#5c5c5c"; g <- "#8c8c8c"; lg <- "#b3b3b3"
S <- "solid"; D <- "42"; P <- "12"
v <- list(
  B01_black_equal       = list(ring_cols = c(k, k, k),    ring_lw = c(1.0, 1.0, 1.0), ring_lt = c(S, S, S)),
  B02_black_steep       = list(ring_cols = c(k, k, k),    ring_lw = c(2.2, 1.2, 0.5), ring_lt = c(S, S, S)),
  B03_black_solid_dash_dot = list(ring_cols = c(k, k, k), ring_lw = c(1.6, 1.0, 0.7), ring_lt = c(S, D, P)),
  B04_black_to_lightgrey = list(ring_cols = c(k, g, lg),  ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, S, S)),
  B05_black_grey_grey   = list(ring_cols = c(k, g, g),    ring_lw = c(1.6, 1.0, 0.6), ring_lt = c(S, S, S)),
  B06_grey_outer_black_inner = list(ring_cols = c(g, k, k), ring_lw = c(2.0, 1.0, 0.5), ring_lt = c(S, S, S)),
  B07_black_then_grey_dashed = list(ring_cols = c(k, g, g), ring_lw = c(1.6, 1.0, 0.8), ring_lt = c(S, D, P)),
  B08_all_grey          = list(ring_cols = c(dg, dg, dg), ring_lw = c(1.6, 1.0, 0.5), ring_lt = c(S, S, S)),
  B09_black_dashed_middle = list(ring_cols = c(k, k, g),  ring_lw = c(1.6, 1.0, 0.6), ring_lt = c(S, D, S)),
  B10_thin_to_thick     = list(ring_cols = c(k, k, k),    ring_lw = c(0.5, 1.0, 1.6), ring_lt = c(S, S, S)))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
