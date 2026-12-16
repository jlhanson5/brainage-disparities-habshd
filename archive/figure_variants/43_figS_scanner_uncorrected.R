# DROPPED from the supplement Dec 14 (redundant: same as Fig. 3 step 1). Kept as a variant.
# Was Fig. S5 (Dec 14): Fig. 2 (group differences grid) plus a marker for the analysis without scanner correction.
# Considered for the supplement, then dropped.
# Same as Fig. 2, except bold, larger values = also significant without scanner correction (ladder R1, 95% CI excludes 0).
fig1_opt <- list(use_adopted = TRUE, out = "plots_simplified/variants/figS5_scanner_uncorrected_dropped", pdf = FALSE, bold_rung = 1,
  title = "Group differences by metric, and which also hold without scanner correction",
  subtitle = paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r (grey label) is secondary.",
    "\nBold value (larger) = also significant without scanner correction (95% CI excludes 0); plain value (smaller) = not.",
    "\nBorders (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, when adding education and diagnosis,\nthen health and WMH, then in cognitively unimpaired participants only."))
source("scripts/figures/13_fig2_all_metrics.R")
rm(fig1_opt); cat("done\n")
