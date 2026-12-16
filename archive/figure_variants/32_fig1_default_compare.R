# =============================================================================
# Fig. 1 comparison (Dec 14): which analysis should be the default fill, with two rings.
# Two defaults compared side by side; two rings.
# Both use the same three analyses from the ladder: R1 matched, no scanner correction;
# R2 + scanner correction (= primary); R4 fully adjusted (+ education, diagnosis, health, WMH).
#   a_uncorrected_default: fill = R1 (95% CI rule; no BH exists for R1); rings = R2, R4.
#   b_corrected_default:   fill = primary (BH rule, as now); rings = R1, R4.
# Styling = bias option F (amber/teal + younger/older words).
# Output: plots_simplified/variants/default_compare/
# =============================================================================
outdir <- "plots_simplified/variants/default_compare"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
F_style <- list(bias_split = TRUE, words = TRUE,
  cols = c(Worse = "#e5484d", Better = "#2f7fdc", Younger = "#d98c1f", Older = "#1f9e93"),
  lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Younger = "#f6dfbd", Older = "#c3e8e4"),
  labs = c(Worse = "Worse in first group", Better = "Better in first group",
           Younger = "Brain age set younger in first group", Older = "Brain age set older in first group"),
  pdf = FALSE, ring_lt = c("solid", "12"), ring_lw = c(1.3, 0.9))
cap <- "MAE, RMSE, bias in years. All analyses matched 1:1 on age, sex and scan quality. CCC, r, RMSE: paired bootstrap (10,000); bias, MAE: paired differences / cluster-robust regression."

fig1_opt <- modifyList(F_style, list(
  base_rung = 1, out = file.path(outdir, "a_uncorrected_default"),
  rings = c(h2 = "Scanner-corrected", h4 = "Fully adjusted (+ education, diagnosis, health, WMH)"),
  title = "Group differences by metric: matched analysis without scanner correction, and what survives correction",
  subtitle = paste0("Fill: matched 1:1, no scanner correction (solid = 95% CI excludes 0; grey = does not). CCC, MAE and bias are primary; r and RMSE (grey labels) are secondary.",
                    "\nRings: the difference keeps a 95% CI excluding 0, in the same direction, after scanner correction (outer) and after full adjustment (inner). Drawn only where the fill's CI excludes 0."),
  caption = paste0(cap, "\nCaution: every African American participant was scanned on one scanner, so uncorrected comparisons involving African American participants mix scanner with group.")))
source("scripts/figures/13_fig2_all_metrics.R")

fig1_opt <- modifyList(F_style, list(
  out = file.path(outdir, "b_corrected_default"),
  rings = c(h1 = "Without scanner correction", h4 = "Fully adjusted (+ education, diagnosis, health, WMH)"),
  title = "Group differences by metric, and whether each holds without scanner correction and with full adjustment",
  subtitle = paste0("Fill: primary analysis, scanner-corrected (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r and RMSE (grey labels) are secondary.",
                    "\nRings: the difference keeps a 95% CI excluding 0, in the same direction, without scanner correction (outer) and after full adjustment (inner). Drawn only where the primary CI excludes 0."),
  caption = cap))
source("scripts/figures/13_fig2_all_metrics.R")
rm(fig1_opt)
cat("done\n")
