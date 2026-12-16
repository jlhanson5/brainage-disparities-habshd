# Fig. 1 (adopted) with the thickest (outer) border in a different colour (Dec 14).
# Five variations. Inner borders stay black.
outdir <- "plots_simplified/variants/outer_colour"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
k <- "#191919"
v <- list(C1_white  = list(ring_cols = c("#ffffff", k, k), ring_key_fill = "#bdbdbd"),
          C2_grey   = list(ring_cols = c("#8c8c8c", k, k)),
          C3_navy   = list(ring_cols = c("#1f3a68", k, k)),
          C4_purple = list(ring_cols = c("#6a3d9a", k, k)),
          C5_gold   = list(ring_cols = c("#e8b500", k, k)))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
