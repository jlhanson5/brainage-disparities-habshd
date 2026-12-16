# =============================================================================
# Fig. 1 (adopted V3, four metrics): five layout variations (Dec 14).
#   L1 rows ordered by size of group gap (mean |bias difference| across the 3 comparisons)
#   L2 columns reversed: Level | Error size | Agreement (bias first)
#   L3 quiet: values hidden where not significant (and not bold)
#   L4 metric-major: one panel per metric, the three comparisons as columns
#   L5 stacked: comparisons stacked vertically (single-column figure)
# Output: plots_simplified/variants/layout/
# =============================================================================
outdir <- "plots_simplified/variants/layout"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
abbr <- "\nAA = African American; MA = Mexican American; WA = White. WMH = white matter hyperintensities. RMSE, which tracks MAE closely, is reported in Table S_."
capM <- "MAE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner. CCC, r: paired bootstrap (10,000); bias, MAE: cluster-robust regression. BH correction within each metric (18 tests)."
v <- list(
  L1_gap_order = list(row_order = c("brainageR", "USC", "DeepBrainNet", "ENIGMA", "XGBoost", "Pyment"),
                      caption = paste0(capM, "\nAlgorithms ordered by the size of their group gaps (mean absolute bias difference across the three comparisons). WMH = white matter hyperintensities. RMSE is reported in Table S_.")),
  L2_bias_first = list(gx = c(Bias = 1, MAE = 2.35, CCC = 3.7, r = 4.7),
                       hdr = tibble::tibble(xm = c(1, 2.35, 4.2), lab = c("Level", "Error size", "Agreement"),
                                            x0 = c(0.55, 1.9, 3.25), x1 = c(1.45, 2.8, 5.15))),
  L3_quiet = list(hide_ns = TRUE),
  L4_metric_major = list(major = "metric", caption = paste0(capM, abbr)),
  L5_stacked = list(stack = TRUE, width = 6.4, height = 15.5,
    subtitle = paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected;\ngrey = not significant). r (grey label) is secondary.",
                      "\nBold value (larger) = also significant without scanner correction.",
                      "\nBorders (outer to inner): the difference keeps a 95% CI\nexcluding 0, in the same direction, when adding education and\ndiagnosis, then health and WMH, then in cognitively unimpaired\nparticipants only."),
    caption = "MAE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality;\nbrain age corrected for scanner. CCC, r: paired bootstrap (10,000); bias, MAE:\ncluster-robust regression. BH correction within each metric (18 tests).\nWMH = white matter hyperintensities. RMSE is reported in Table S_.",
    title = "Group differences by metric,\nand which adjustments each survives"))
for (nm in names(v)) {
  fig1_opt <- modifyList(list(use_adopted = TRUE, pdf = FALSE, out = file.path(outdir, nm)), v[[nm]])
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
