# Fig. 1 variant (Dec 14): read the figure as a ladder, least to most adjusted.
# Ladder order: no scanner correction, then scanner-corrected, then the demographic adjustments.
#   fill   = R1 matched, no scanner correction (95% CI rule; values are R1 estimates)
#   bold   = R2 + scanner correction (95% CI excludes 0; = the primary analysis, ladder estimate)
#   rings  = R3, R4, R5, each judged against the scanner-corrected direction (ring_base = 2), so a cell can be ringed even when its fill is grey
outdir <- "plots_simplified/variants/ladder_order"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
fig1_opt <- list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, "ladder_R1fill_R2bold"),
  base_rung = 1, bold_rung = 2, ring_base = 2,
  title = "Group differences by metric, from least to most adjusted",
  subtitle = paste0("Fill: matched 1:1, no scanner correction (solid = 95% CI excludes 0; grey = does not). CCC, MAE and bias are primary; r (grey label) is secondary.",
    "\nBold value (larger) = significant after scanner correction (95% CI excludes 0); plain value (smaller) = not.",
    "\nBorders (outer to inner): the scanner-corrected difference keeps a 95% CI excluding 0, in the same direction, when adding education and diagnosis,\nthen health and WMH, then in cognitively unimpaired participants only."),
  caption = paste0("MAE, bias in years. All analyses matched 1:1 on age, sex and scan quality. CCC, r: paired bootstrap (10,000); bias, MAE: paired differences. Values shown are without scanner correction.",
    "\nCaution: every African American participant was scanned on one scanner, so uncorrected comparisons involving African American participants mix scanner with group. WMH = white matter hyperintensities."))
source("scripts/figures/13_fig2_all_metrics.R")
rm(fig1_opt); cat("done\n")
