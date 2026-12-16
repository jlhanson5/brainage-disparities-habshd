# =============================================================================
# Figures for the simplified plan (Dec 11). Reads results_simplified/ (12) and
# results/ (scanner offsets, 07); writes plots_simplified/.
# Palette: reference categorical slots 1-4 (validated light: CVD worst adjacent
# dE 11.8, normal-vision 23.8; orange/aqua/yellow fall below 3:1 contrast, so every
# series also gets its own point shape). ComBat (07_combat.R) is the 4th series.
# Primary rows are faded by BH q; sensitivity rows are descriptive (A12), so they
# are faded by whether the 95% CI excludes zero.
# =============================================================================
suppressMessages(library(tidyverse))
dir.create("plots_simplified", showWarnings = FALSE)
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
ver_spec <- c(P_primary = "Primary (age, sex, Euler; scanner-corrected)",
              E_edu_cog = "+ Education and diagnosis",
              V1_vida1_uncorrected = "Vida1 only, uncorrected",
              CB_combat = "ComBat-harmonized (age, sex, Euler)")
lab_ver <- unname(ver_spec)
cols <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), lab_ver)
shp  <- setNames(c(16, 17, 15, 18), lab_ver)
ink <- "#191919"; ink2 <- "#666666"
theme_rev <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold", colour = ink),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0))
model_order <- rev(c("brainageR_BA", "USC_BA", "ANTS_BA", "ENIGMA_BA", "Kaufmann_BA", "Pyment_BA"))   # Fig. 2 order, top to bottom (Dec 14)
tidy_rows <- function(d, lo, hi, q, specs) d |>
  filter(Spec %in% specs) |>
  mutate(Sig = ifelse(Spec == "P_primary", {{ q }} < .05, {{ lo }} > 0 | {{ hi }} < 0),
         Sig = ifelse(Sig, "Significant / CI excludes 0", "n.s."),
         Version = factor(ver_spec[Spec], ver_spec[specs]),
         Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair))
alpha_sc <- scale_alpha_manual(values = c(`Significant / CI excludes 0` = 1, n.s. = 0.45), guide = "none")
sub_fade <- "Faded: primary not significant after BH; other rows CI includes 0."
forest <- function(d, x, lo, hi, xlab, title, subtitle, caption = NULL, pal = cols, shapes = shp) {
  ggplot(d, aes({{ x }}, Model, colour = Version, shape = Version, group = Version)) +
    geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
    geom_errorbarh(aes(xmin = {{ lo }}, xmax = {{ hi }}), height = 0, linewidth = 0.6,
                   position = position_dodge(width = 0.6)) +
    geom_point(aes(alpha = Sig), size = 2.6, position = position_dodge(width = 0.6)) +
    alpha_sc + scale_colour_manual(values = pal) + scale_shape_manual(values = shapes) +
    facet_wrap(~ Pair, nrow = 1) +
    labs(x = xlab, y = NULL, title = title, subtitle = subtitle, caption = caption) + theme_rev +
    theme(panel.spacing.x = unit(1.6, "lines"))
}
save2 <- function(p, f, w, h) {
  ggsave(paste0("plots_simplified/", f, ".png"), p, width = w, height = h, dpi = 200, bg = "white")
  try(ggsave(paste0("plots_simplified/", f, ".pdf"), p, width = w, height = h, device = cairo_pdf), silent = TRUE)
}
main_specs <- c("P_primary", "CB_combat", "E_edu_cog")          # main text
ccc_all <- bind_rows(R("primary_ccc.csv"), R("supplement_ccc.csv"), R("combat_ccc.csv"))
reg_all <- bind_rows(R("primary_reg.csv"), R("supplement_reg.csv"), R("combat_reg.csv")) |> filter(Metric == "Bias")
x_ccc  <- "Difference in concordance (ΔCCC, focal minus comparison)"
x_bias <- "Difference in signed error (years; negative = brain age underestimated more in focal group)"

# ---- 1. dCCC forest (main) ----------------------------------------------------
p1 <- forest(ccc_all |> tidy_rows(ci_lo, ci_hi, p_adj, main_specs), delta_CCC, ci_lo, ci_hi, x_ccc,
             "Concordance of brain age with chronological age, by group",
             paste("Matched pairs; 95% bootstrap CIs.", sub_fade))
# save2(p1, "fig2_ccc_forest", 11, 5.2)   # retired Dec 14: replaced by Fig. 2 adjustment ladder (27)

# ---- 2. Bias forest (main) ------------------------------------------------------
p2 <- forest(reg_all |> tidy_rows(conf.low, conf.high, p_adj, main_specs), estimate, conf.low, conf.high, x_bias,
             "Signed error (bias) of brain age, by group",
             paste("Matched pairs; 95% CIs, cluster-robust SEs by pair.", sub_fade))
# save2(p2, "fig3_bias_forest", 11, 5.2)  # retired Dec 14: replaced by Fig. 2 adjustment ladder (27)

# ---- S1 / S2. Vida1-only check with matching variants (supplement; 08_vida1_variants.R) ----
# Four series max (palette). Shown: base Vida1 match + three variants. Caliper 0.1 (near-identical
# to + education) and Mahalanobis + exact sex (94 AA-WA pairs, 15 MA-WA) are in Table S_ and the caption.
v1_spec <- c(V1_min = "Vida1: age, sex, Euler",
             V1_edu = "+ education and diagnosis",
             V1_full_edu = "Full matching, + education and diagnosis",
             V1_health = "+ health and WMH")
v1_cols <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), v1_spec)
v1_shp  <- setNames(c(16, 17, 15, 18), v1_spec)
v1 <- R("vida1_variants_metrics.csv") |>
  filter(Spec %in% names(v1_spec)) |>
  mutate(Sig = ifelse(ci_lo > 0 | ci_hi < 0, "Significant / CI excludes 0", "n.s."),
         Version = factor(v1_spec[Spec], v1_spec),
         Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair))
v1m <- function(sp, m, metric) with(filter(R("vida1_variants_metrics.csv"), Spec == sp, Pair == "AA_vs_WA",
                                           Model == m, Metric == metric), sprintf("%.3f", Difference))
cap_v1 <- paste0("Vida1 scans only, uncorrected brain age; each row re-matched within Vida1 (logit-PS caliper 0.2 SD unless full matching).\n",
                 "Within Vida1 the Mexican American comparisons are thin (full matching: MA-WA effective n = 15).\n",
                 "Not shown: caliper 0.1 (AA-WA ΔCCC brainageR ", v1m("V1_edu01", "brainageR_BA", "CCC"), ", USC ", v1m("V1_edu01", "USC_BA", "CCC"),
                 ") and Mahalanobis + exact sex (94 AA-WA pairs; brainageR ", v1m("V1_mahal_edu", "brainageR_BA", "CCC"),
                 ", USC ", v1m("V1_mahal_edu", "USC_BA", "CCC"), "), both CIs excluding 0.")
sub_v1 <- "Matched pairs (full matching: ATT weights); 95% bootstrap CIs. Faded: CI includes 0."
# Fig. S3 (Dec 14): CCC and bias merged into one two-panel figure (was S1 + S2)
pS3a <- forest(filter(v1, Metric == "CCC"), Difference, ci_lo, ci_hi, x_ccc, "A. Concordance", NULL, NULL, v1_cols, v1_shp) +
  guides(colour = guide_legend(nrow = 1))
pS3b <- forest(filter(v1, Metric == "Bias"), Difference, ci_lo, ci_hi, x_bias, "B. Signed error", NULL, NULL, v1_cols, v1_shp) +
  theme(legend.position = "none")
pS3 <- patchwork::wrap_plots(pS3a, pS3b, ncol = 1) +
  patchwork::plot_annotation(title = "Group differences within a single scanner (Vida1), across matching choices",
                             subtitle = sub_v1, caption = cap_v1,
                             theme = theme(plot.title = element_text(face = "bold", colour = ink, size = 13),
                                           plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0)))
save2(pS3, "figS3_vida1", 12, 10)

# ---- 3. Scanner offsets (unchanged from 10; input is the 07 within-group model) ---
off <- read_csv("results_simplified/scanner_effect_within_group.csv", show_col_types = FALSE) |>
  mutate(Model = factor(Model, model_order, lab_model[model_order]),
         Group = factor(recode(Group, WhiteAmerican = "White", MexicanAmerican = "Mexican American"), c("White", "Mexican American")))
# Dec 14: colours changed so blue/vermillion/green mean group only (Fig. 1)
gcols <- c(White = "#0072B2", `Mexican American` = "#009E73"); gshp <- c(White = 16, `Mexican American` = 17)
p3 <- ggplot(off, aes(Vida1_minus_Skyra, Model, colour = Group, shape = Group)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = Vida1_minus_Skyra - 1.96 * SE, xmax = Vida1_minus_Skyra + 1.96 * SE),
                 height = 0, linewidth = 0.6, position = position_dodge(width = 0.5)) +
  geom_point(size = 2.8, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = gcols) + scale_shape_manual(values = gshp) +
  labs(x = "Brain-age gap on Vida1 minus Skyra (years, 95% CI)", y = NULL,
       title = "Estimated scanner differences in brain age, by algorithm",
       subtitle = "White and Mexican American participants (scanned on both); adjusted for diagnosis,\nage, sex, education and Euler number. All African American participants were on Vida1.") +
  theme_rev
save2(p3, "figS2_scanner_offsets", 7.5, 4.4)

# ---- 4. Sensitivity heatmap (AA vs WA, every spec) ------------------------------------
spec_lab <- c(P_primary = "Primary", CB_combat = "ComBat", E_edu_cog = "+ Education\n+ diagnosis", CU_only = "Cognitively\nunimpaired",
              HW_health_wmh = "+ Health\n+ WMH", AGE_50_64 = "Age\n50-64", AGE_65plus = "Age\n65+",
              SEX_female = "Women", SEX_male = "Men",
              M_logit01 = "Caliper\n0.1", M_mahal = "Mahalanobis\n+ exact sex", M_full = "Full\nmatching")
mrob <- R("matching_robustness_metrics.csv") |> filter(Metric == "CCC", Spec %in% c("M_logit01", "M_mahal", "M_full")) |>
  transmute(Spec, Pair, Model, delta_CCC = Difference, ci_lo, ci_hi, p)
sens <- bind_rows(ccc_all, mrob) |> filter(Pair == "AA_vs_WA", Spec %in% names(spec_lab)) |>
  mutate(Spec = factor(spec_lab[Spec], spec_lab),
         Model = factor(Model, model_order, lab_model[model_order]),
         Sig = p < .05, lab = sprintf("%+.2f", delta_CCC))
cat("Heatmap p < .05 vs CI-excludes-0 disagreements:", sum(sens$Sig != (sens$ci_lo > 0 | sens$ci_hi < 0)), "\n")
lim <- max(abs(sens$delta_CCC))
p4 <- ggplot(sens, aes(Spec, Model, fill = delta_CCC)) +
  geom_tile(colour = "white", linewidth = 2) +
  geom_tile(data = filter(sens, Sig), fill = NA, colour = ink, linewidth = 0.9, width = 0.9, height = 0.88) +
  geom_text(aes(label = lab, fontface = ifelse(Sig, "bold", "plain")), size = 3.1, colour = ink) +
  scale_fill_gradient2(low = "#ec4647", mid = "#efefef", high = "#257de0", midpoint = 0,
                       limits = c(-lim, lim), name = "ΔCCC") +
  labs(x = NULL, y = NULL, title = "African American vs White concordance across every specification",
       subtitle = "Scanner: offset correction or ComBat. Matching: logit-PS caliper 0.2 SD unless the column says otherwise (last three).\nVida1-only check in Fig. S3. Outlined: p < .05 (bootstrap, uncorrected).") +
  theme_rev + theme(panel.grid = element_blank(), axis.text.x = element_text(lineheight = 0.9),
                    legend.position = "right")
save2(p4, "figS6_sensitivity_heatmap", 13, 4.5)
# ---- 5. IDP age-association differences (supplement) ---------------------------
idp_lab <- c(MeanThick = "Mean cortical\nthickness", MetaROI = "AD-signature\nthickness",
             BrainVol_ICV = "Brain volume\n/ ICV", Hippo_ICV = "Hippocampal\nvolume / ICV")
idp_ver <- lab_ver[c(1, 4, 3)]
idp <- bind_rows(R("idp_age_assoc_primary.csv") |> mutate(Version = lab_ver[1]),
                 R("idp_age_assoc_combat.csv")  |> mutate(Version = lab_ver[4]),
                 R("idp_age_assoc_vida1.csv")   |> mutate(Version = lab_ver[3])) |>
  mutate(Version = factor(Version, idp_ver), IDP = factor(idp_lab[IDP], rev(idp_lab)),
         Pair = factor(Pair, names(lab_pair), lab_pair))
p5 <- ggplot(idp, aes(delta_strength, IDP, colour = Version, shape = Version, group = Version)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.6, position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = cols[idp_ver]) + scale_shape_manual(values = shp[idp_ver]) +
  facet_wrap(~ Pair, nrow = 1) +
  labs(x = "Difference in strength of age association (-r, focal minus comparison; negative = weaker in focal group)", y = NULL,
       title = "Group differences in age associations of conventional brain measures",
       subtitle = "Same matched pairs as the primary analysis; 95% bootstrap CIs. No difference is significant after BH (all q >= .33).") +
  theme_rev
save2(p5, "figS4_idp_age_assoc", 11, 4.4)
cat("Done.\n")
