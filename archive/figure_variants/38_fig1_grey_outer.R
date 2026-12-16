# Fig. 1 (adopted) with a thick grey outer border (Dec 14; five variations).
outdir <- "plots_simplified/variants/grey_outer"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
k <- "#191919"
v <- list(G1_light_grey = list(ring_cols = c("#b3b3b3", k, k), ring_lw = c(2.4, 1.0, 0.5)),
          G2_mid_grey   = list(ring_cols = c("#8c8c8c", k, k), ring_lw = c(2.4, 1.0, 0.5)),
          G3_dark_grey  = list(ring_cols = c("#5c5c5c", k, k), ring_lw = c(2.4, 1.0, 0.5)),
          G4_extra_thick = list(ring_cols = c("#8c8c8c", k, k), ring_lw = c(3.4, 1.0, 0.5)),
          G5_grey_dash_dot = list(ring_cols = c("#8c8c8c", k, k), ring_lw = c(2.4, 1.0, 0.7), ring_lt = c("solid", "42", "12")))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
