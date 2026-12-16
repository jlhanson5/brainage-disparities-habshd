# Fig. 1 variant (Dec 14): with and without the marker for the analysis without scanner correction.
#   without_uncorrected: no bold/size marker for the analysis without scanner correction; text weight just follows the fill.
#   with_uncorrected:    the adopted Fig. 1 (bold, larger = also significant without scanner correction), for side-by-side comparison.
outdir <- "plots_simplified/variants/no_uncorrected"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
fig1_opt <- list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, "without_uncorrected"), bold_rung = NULL,
  subtitle = paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r (grey label) is secondary.",
    "\nBorders (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, when adding education and diagnosis,\nthen health and WMH, then in cognitively unimpaired participants only."))
source("scripts/figures/13_fig2_all_metrics.R")
fig1_opt <- list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, "with_uncorrected"))
source("scripts/figures/13_fig2_all_metrics.R")
rm(fig1_opt); cat("done\n")
