# =============================================================================
# Fig. 1, five variations (Dec 14): bold only if significant unadjusted
# for scanner; borders for further adjustments.
#   Fill = primary analysis (scanner-corrected; solid BH q < .05, pale p < .05 only, grey ns).
#   Bold value = matched analysis WITHOUT scanner correction has a 95% CI excluding 0 (ladder R1).
#   Borders = further adjustments, cumulative on the primary (ladder R3, R4, R5; V2 adds raw R0).
# Output: plots_simplified/variants/bold_scanner_borders/V1..V5
# =============================================================================
outdir <- "plots_simplified/variants/bold_scanner_borders"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
r3 <- c(h3 = "+ Education and diagnosis", h4 = "+ Health and WMH", h5 = "Cognitively unimpaired only")
base <- list(bias_split = TRUE, words = TRUE, bold_rung = 1, pdf = FALSE,
  cols = c(Worse = "#e5484d", Better = "#2f7fdc", Younger = "#d98c1f", Older = "#1f9e93"),
  lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Younger = "#f6dfbd", Older = "#c3e8e4"),
  labs = c(Worse = "Worse in first group", Better = "Better in first group",
           Younger = "Brain age set younger in first group", Older = "Brain age set older in first group"),
  title = "Group differences by metric, and which adjustments each survives",
  caption = "MAE, RMSE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner. CCC, r, RMSE: paired bootstrap (10,000); bias, MAE: cluster-robust regression. BH correction within each metric (18 tests).\nWMH = white matter hyperintensities.")
mksub <- function(ringline) paste0(
  "Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r and RMSE (grey labels) secondary.",
  "\nBold value (larger) = also significant without scanner correction (95% CI excludes 0); plain value (smaller) = not.",
  "\nBorders (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, ", ringline)
s3 <- "when adding education and diagnosis, then health and WMH, then in cognitively unimpaired participants only."
v <- list(
  V1_styles  = list(rings = r3, ring_lt = c("solid", "52", "12"), ring_lw = c(1.3, 0.9, 0.9), subtitle = mksub(s3)),
  V2_four    = list(rings = c(h0 = "Raw (no matching, no scanner correction)", r3), ring_lt = c("22", "solid", "52", "12"),
                    ring_lw = c(0.8, 1.3, 0.9, 0.9),
                    subtitle = mksub(paste("in the raw unmatched data, then", sub("cognitively", "\ncognitively", s3)))),
  V3_weights = list(rings = r3, ring_lt = c("solid", "solid", "solid"), ring_lw = c(1.6, 1.0, 0.5), subtitle = mksub(s3)),
  V4_greys   = list(rings = r3, ring_lt = c("solid", "solid", "solid"), ring_lw = c(1.3, 1.3, 1.3),
                    ring_cols = c("#111111", "#5c5c5c", "#a3a3a3"), subtitle = mksub(s3)),
  V5_bold    = list(rings = r3, ring_lt = c("solid", "82", "13"), ring_lw = c(1.3, 1.3, 1.3), ring_scale = 1.35,
                    ring_col = "#000000", subtitle = mksub(s3)))
for (nm in names(v)) {
  fig1_opt <- modifyList(base, c(v[[nm]], list(out = file.path(outdir, nm))))
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
