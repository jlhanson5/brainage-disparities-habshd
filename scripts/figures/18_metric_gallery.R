# =============================================================================
# Metric gallery (Dec 11). One figure per metric across every specification and
# all three pairs, plus r/RMSE forests, a primary-only metric overview and a
# matching-retention map. Reads results_simplified/; writes plots_simplified/metrics/.
# Shares labels, palette and theme with 15_figS_supplement.R (lines 10-42).
# Outlines mark uncorrected p < .05 (descriptive; BH applies to Primary only, A12).
# =============================================================================
src <- readLines("scripts/figures/15_figS_supplement.R")
eval(parse(text = src[10:42]))
out <- "plots_simplified/metrics"; dir.create(out, showWarnings = FALSE)
save3 <- function(p, f, w, h) {
  ggsave(file.path(out, paste0(f, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
  try(ggsave(file.path(out, paste0(f, ".pdf")), p, width = w, height = h, device = cairo_pdf), silent = TRUE)
}
spec_lab <- c(P_primary = "Primary", CB_combat = "ComBat", E_edu_cog = "+ Education\n+ diagnosis",
              CU_only = "Cognitively\nunimpaired", HW_health_wmh = "+ Health\n+ WMH",
              AGE_50_64 = "Age\n50-64", AGE_65plus = "Age\n65+", SEX_female = "Women", SEX_male = "Men",
              V1_vida1_uncorrected = "Vida1 only\n(uncorrected)")
red <- "#ec4647"; mid <- "#efefef"; blue <- "#257de0"
heat_theme <- theme_rev + theme(panel.grid = element_blank(), axis.text.x = element_text(lineheight = 0.9),
                                legend.position = "right", legend.title = element_text(colour = ink2),
                                strip.text = element_text(size = 11))

# Long table: Spec, Pair, Model, est, lo, hi, p (one row per cell)
ccc <- bind_rows(R("primary_ccc.csv"), R("supplement_ccc.csv"), R("combat_ccc.csv")) |>
  transmute(Spec, Pair, Model, est = delta_CCC, lo = ci_lo, hi = ci_hi, p)
reg <- bind_rows(R("primary_reg.csv"), R("supplement_reg.csv"), R("combat_reg.csv")) |>
  transmute(Spec, Pair, Model, Metric, est = estimate, lo = conf.low, hi = conf.high, p = p.value)
prep <- function(d) d |>
  filter(Spec %in% names(spec_lab)) |>
  mutate(Spec = factor(spec_lab[Spec], spec_lab), Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair), Sig = p < .05)

# ---- M1-M3: per-metric heatmaps, every spec x every pair ----------------------------
# worse_high: TRUE when larger values are worse for the focal group (MAE), so red = worse throughout.
heat <- function(d, fmt, name, title, subtitle, worse_high = FALSE, signed = TRUE) {
  d <- prep(d) |> mutate(lab = sprintf(fmt, est))
  lim <- max(abs(d$est))
  lo_col <- if (worse_high) blue else red; hi_col <- if (worse_high) red else blue
  ggplot(d, aes(Spec, Model, fill = est)) +
    geom_tile(colour = "white", linewidth = 1.5) +
    geom_tile(data = filter(d, Sig), fill = NA, colour = ink, linewidth = 0.8, width = 0.9, height = 0.86) +
    geom_text(aes(label = lab, fontface = ifelse(Sig, "bold", "plain")), size = 2.8, colour = ink) +
    scale_fill_gradient2(low = lo_col, mid = mid, high = hi_col, midpoint = 0, limits = c(-lim, lim), name = name) +
    facet_wrap(~ Pair, ncol = 1) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) + heat_theme
}
sub_out <- "Focal minus comparison group, within matched pairs. Outlined: p < .05 (uncorrected; descriptive outside Primary)."
save3(heat(ccc, "%+.2f", "ΔCCC", "Concordance (Lin's CCC) across every specification",
           paste0(sub_out, "\nRed: brain age agrees less with chronological age in the focal group.")),
      "M1_ccc_heatmap", 12, 10)
save3(heat(filter(reg, Metric == "Bias"), "%+.1f", "Δ bias\n(years)", "Signed error (bias) across every specification",
           paste0(sub_out, "\nRed: brain age underestimated more in the focal group; blue: underestimated less.")),
      "M2_bias_heatmap", 12, 10)
save3(heat(filter(reg, Metric == "MAE"), "%+.1f", "Δ MAE\n(years)", "Absolute error (MAE) across every specification",
           paste0(sub_out, "\nRed: larger absolute error in the focal group."), worse_high = TRUE),
      "M3_mae_heatmap", 12, 10)

# ---- M4: Pearson r and RMSE forests (Primary vs ComBat) -----------------------------
rr <- bind_rows(R("primary_r_rmse.csv") |> transmute(Version = "Primary", Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi),
                R("combat_r_rmse.csv")  |> transmute(Version = "ComBat", Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi)) |>
  mutate(Version = factor(Version, c("Primary", "ComBat")),
         Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair),
         Sig = ifelse(lo > 0 | hi < 0, "yes", "no"),
         Metric = factor(Metric, c("r", "RMSE"), c("r (neg. = weaker in focal)", "RMSE, yr (pos. = larger in focal)")))
vcols <- c(Primary = "#257de0", ComBat = "#f2a600"); vshp <- c(Primary = 16, ComBat = 18)
p4 <- ggplot(rr, aes(est, Model, colour = Version, shape = Version)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, position = position_dodge(width = 0.55)) +
  geom_point(aes(alpha = Sig), size = 2.6, position = position_dodge(width = 0.55)) +
  scale_alpha_manual(values = c(yes = 1, no = 0.45), guide = "none") +
  scale_colour_manual(values = vcols) + scale_shape_manual(values = vshp) +
  facet_wrap(~ Metric + Pair, nrow = 2, scales = "free_x") +
  labs(x = "Difference, focal minus comparison (95% bootstrap CI)", y = NULL,
       title = "Correlation (Pearson r) and RMSE differences by group",
       subtitle = "Matched pairs. Faded: 95% CI includes 0. Each panel has its own x-axis.") +
  theme_rev + theme(panel.spacing.x = unit(1.4, "lines"), strip.text = element_text(size = 9.5))
save3(p4, "M4_r_rmse_forest", 12, 7)

# ---- M5: primary-only overview, every metric -----------------------------------------
# Fill = strength of evidence |z| (one hue); the text carries the signed difference.
z_boot <- function(est, lo, hi) est / ((hi - lo) / (2 * 1.96))
pr <- R("primary_r_rmse.csv")
ov <- bind_rows(
  R("primary_ccc.csv") |> transmute(Pair, Model, Metric = "CCC", est = delta_CCC, z = z_boot(delta_CCC, ci_lo, ci_hi), p, fmt = "%+.2f"),
  R("primary_reg.csv") |> transmute(Pair, Model, Metric, est = estimate, z = statistic, p = p.value, fmt = "%+.1f"),
  pr |> transmute(Pair, Model, Metric, est = Difference, z = z_boot(Difference, ci_lo, ci_hi), p,
                  fmt = ifelse(Metric == "r", "%+.2f", "%+.1f"))) |>
  mutate(lab = sprintf(fmt, est), absz = pmin(abs(z), 8), Sig = p < .05,
         Metric = factor(Metric, c("CCC", "r", "Bias", "MAE", "RMSE"),
                         c("ΔCCC", "Δr", "ΔBias\n(yr)", "ΔMAE\n(yr)", "ΔRMSE\n(yr)")),
         Model = factor(Model, model_order, lab_model[model_order]), Pair = factor(Pair, names(lab_pair), lab_pair))
p5 <- ggplot(ov, aes(Metric, Model, fill = absz)) +
  geom_tile(colour = "white", linewidth = 1.5) +
  geom_tile(data = filter(ov, Sig), fill = NA, colour = ink, linewidth = 0.8, width = 0.9, height = 0.86) +
  geom_text(aes(label = lab, fontface = ifelse(Sig, "bold", "plain")), size = 3, colour = ink) +
  scale_fill_gradient(low = "#f4f4f4", high = "#7fb3ef", limits = c(0, 8), breaks = c(0, 2, 4, 6, 8),
                      labels = c("0", "2", "4", "6", "8+"), name = "|z|") +
  facet_wrap(~ Pair, nrow = 1) +
  labs(x = NULL, y = NULL, title = "Supplement: every metric, primary analysis",
       subtitle = "Focal minus comparison. Shade: strength of evidence (|z|); text: signed difference. Outlined: p < .05 (uncorrected).") +
  heat_theme
save3(p5, "M5_metric_overview_primary", 12, 4.6)
# (old Fig. S3 is now main Fig. 1: 13_fig2_all_metrics.R)

# ---- M6: who got matched -------------------------------------------------------------
ms <- bind_rows(R("matched_samples.csv"), R("combat_sizes.csv")) |> distinct(Spec, Pair, .keep_all = TRUE) |>
  filter(Spec %in% names(spec_lab)) |>
  mutate(Spec = factor(spec_lab[Spec], spec_lab), Pair = factor(Pair, rev(names(lab_pair)), rev(lab_pair)),
         lab = sprintf("%d / %d\n%.0f%%", Focal_matched, Focal_N, Focal_pct_retained))
p6 <- ggplot(ms, aes(Spec, Pair, fill = Focal_pct_retained)) +
  geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = lab), size = 2.8, colour = ink, lineheight = 0.9) +
  scale_fill_gradient(low = "#f4f4f4", high = "#7fb3ef", limits = c(0, 100), name = "% focal\nretained") +
  labs(x = NULL, y = NULL, title = "Matched sample size in every specification",
       subtitle = "Focal participants matched / eligible. 1:1 nearest-neighbour propensity matching, caliper 0.2 SD.") +
  heat_theme
save3(p6, "M6_matching_retention", 12, 3.6)
write_csv(ms |> arrange(Pair, Spec) |> transmute(Comparison = as.character(Pair), Specification = gsub("\n", " ", as.character(Spec)),
                  Focal_matched, Focal_eligible = Focal_N, Pct_retained = round(Focal_pct_retained, 1), Max_abs_SMD = round(Max_abs_SMD, 3)),
          "results_simplified/tableS_matching_retention.csv")
# Dec 14: retention is now Table S_ (results_simplified/tableS_matching_retention.csv), not a supplementary figure
cat("Done.\n")
