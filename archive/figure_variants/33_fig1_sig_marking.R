# =============================================================================
# Fig. 1, version (b) (scanner-corrected default, two rings), with significance marked in
# ways other than fill strength.
# Output: plots_simplified/variants/sig_marking/S1..S7
# =============================================================================
outdir <- "plots_simplified/variants/sig_marking"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
base <- list(bias_split = TRUE, words = TRUE,
  cols = c(Worse = "#e5484d", Better = "#2f7fdc", Younger = "#d98c1f", Older = "#1f9e93"),
  lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Younger = "#f6dfbd", Older = "#c3e8e4"),
  labs = c(Worse = "Worse in first group", Better = "Better in first group",
           Younger = "Brain age set younger in first group", Older = "Brain age set older in first group"),
  pdf = FALSE, ring_lt = c("solid", "12"), ring_lw = c(1.3, 0.9),
  rings = c(h1 = "Without scanner correction", h4 = "Fully adjusted (+ education, diagnosis, health, WMH)"),
  title = "Group differences by metric, and whether each holds without scanner correction and with full adjustment",
  caption = "MAE, RMSE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner. CCC, r, RMSE: paired bootstrap (10,000); bias, MAE: cluster-robust regression. BH correction within each metric (18 tests).")
ringtxt <- "\nRings: the difference keeps a 95% CI excluding 0, in the same direction, without scanner correction (outer) and after full adjustment (inner). CCC, MAE and bias are primary; r and RMSE (grey labels) secondary."
v <- list(
  S1_stars  = list(sig_mode = "stars",  sub = "Colour = direction (all cells). Significance: * q < .05, ** q < .01, *** q < .001 (BH); † p < .05 uncorrected only; no mark = not significant (grey text)."),
  S2_dot    = list(sig_mode = "dot",    sub = "Colour = direction (all cells). Significance: filled dot = BH q < .05; open dot = p < .05 uncorrected only; no dot = not significant (grey text)."),
  S3_alpha  = list(sig_mode = "alpha",  sub = "Colour = direction; colour strength = strength of evidence (BH q: faint near q = 1, full at q ≤ .001)."),
  S4_size   = list(sig_mode = "size",   sub = "Colour = direction. Full square = BH q < .05; small square = p < .05 uncorrected only; grey = not significant."),
  S5_border = list(sig_mode = "border", sub = "Solid square = BH q < .05; coloured outline only = p < .05 uncorrected only; grey = not significant."),
  S6_plain  = list(sig_mode = "plain",  sub = "No colour fill. Significance: * q < .05, ** q < .01, *** q < .001 (BH); † p < .05 uncorrected only; grey text = not significant."),
  S7_fill   = list(sig_mode = "fill",   sub = "Current: solid = BH q < .05; pale = p < .05 uncorrected only; grey = not significant."))
for (nm in names(v)) {
  fig1_opt <- modifyList(base, list(sig_mode = v[[nm]]$sig_mode, out = file.path(outdir, nm),
                                    subtitle = paste0(v[[nm]]$sub, ringtxt)))
  source("scripts/figures/13_fig2_all_metrics.R")
}
# Bold set (bold if significant unadjusted):
# bold value = p < .05 before BH correction; the separate uncorrected-only marker is dropped.
outb <- "plots_simplified/variants/sig_marking_bold"
dir.create(outb, recursive = TRUE, showWarnings = FALSE)
B <- "Bold value = p < .05 before correction; grey text = not significant. "
vb <- list(
  B1_stars  = list(sig_mode = "stars",  sub = paste0(B, "Colour = direction (all cells). Stars = BH-corrected: * q < .05, ** q < .01, *** q < .001.")),
  B2_dot    = list(sig_mode = "dot",    sub = paste0(B, "Colour = direction (all cells). Dot = BH q < .05.")),
  B3_alpha  = list(sig_mode = "alpha",  sub = paste0(B, "Colour = direction; colour strength = strength of evidence (BH q: faint near q = 1, full at q \u2264 .001).")),
  B6_plain  = list(sig_mode = "plain",  sub = paste0(B, "Stars = BH-corrected: * q < .05, ** q < .01, *** q < .001.")),
  B7_fill   = list(sig_mode = "fill",   sub = paste0(B, "Coloured fill = BH q < .05 (colour = direction).")))
for (nm in names(vb)) {
  fig1_opt <- modifyList(base, list(sig_mode = vb[[nm]]$sig_mode, bold_p = TRUE, out = file.path(outb, nm),
                                    subtitle = paste0(vb[[nm]]$sub, ringtxt)))
  source("scripts/figures/13_fig2_all_metrics.R")
}
rm(fig1_opt); cat("done\n")
