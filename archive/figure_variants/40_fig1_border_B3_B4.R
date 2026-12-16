# Fig. 1 (adopted): 10 border variations mixing B03 (black; solid/dash/dot; 1.6/1.0/0.7) and
# B04 (black -> grey -> light grey; equal 1.2; solid). Dec 14.
# Vectors are outer (+ education, diagnosis), middle (+ health, WMH), inner (cognitively unimpaired only).
outdir <- "plots_simplified/variants/border_B3_B4"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
k <- "#191919"; dg <- "#5c5c5c"; g <- "#8c8c8c"; lg <- "#b3b3b3"
S <- "solid"; D <- "42"; P <- "12"
v <- list(
  H01_B3pattern_B4colours       = list(ring_cols = c(k, g, lg),  ring_lw = c(1.6, 1.0, 0.7), ring_lt = c(S, D, P)),
  H02_B3pattern_B4colours_equal = list(ring_cols = c(k, g, lg),  ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, D, P)),
  H03_B4_long_dashdot           = list(ring_cols = c(k, g, lg),  ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, "62", "13")),
  H04_B3_equal                  = list(ring_cols = c(k, k, k),   ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, D, P)),
  H05_B4_darker_greys           = list(ring_cols = c(k, dg, g),  ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, S, S)),
  H06_darker_greys_dashdot      = list(ring_cols = c(k, dg, g),  ring_lw = c(1.2, 1.2, 1.2), ring_lt = c(S, D, P)),
  H07_B3_heavier                = list(ring_cols = c(k, k, k),   ring_lw = c(2.0, 1.3, 1.0), ring_lt = c(S, D, P)),
  H08_B4_heavier                = list(ring_cols = c(k, g, lg),  ring_lw = c(1.6, 1.6, 1.6), ring_lt = c(S, S, S)),
  H09_black_dkgrey_grey_steps   = list(ring_cols = c(k, dg, g),  ring_lw = c(1.6, 1.2, 1.0), ring_lt = c(S, D, P)),
  H10_B3_long_dashes            = list(ring_cols = c(k, k, k),   ring_lw = c(1.6, 1.2, 0.9), ring_lt = c(S, "62", "13")))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
