# Fig. 1 (adopted) with dotted borders (Dec 14).
outdir <- "plots_simplified/variants/dotted"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
v <- list(D1_all_dotted   = list(ring_lt = c("12", "12", "12")),
          D2_inner_dotted = list(ring_lt = c("solid", "solid", "12")),
          D3_solid_dash_dot = list(ring_lt = c("solid", "42", "12")))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
