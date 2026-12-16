# =============================================================================
# Revision figures (Dec 11). Reads results/, results_sc/; writes plots_revision/.
# Colors: reference palette slots 1-3 (validated: CVD dE >= 12.6). Orange/aqua
# fall below 3:1 contrast, so every series also gets its own point shape.
# =============================================================================
suppressMessages(library(tidyverse))
dir.create("plots_revision", showWarnings = FALSE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Hispanic vs White",
              AA_vs_MA = "African American vs Hispanic")
lab_ver <- c("Scanner-corrected (primary)", "Uncorrected", "Vida1 only")
cols <- setNames(c("#257de0", "#f47230", "#00b894"), lab_ver)
shp  <- setNames(c(16, 17, 15), lab_ver)
ink <- "#191919"; ink2 <- "#666666"
theme_rev <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold", colour = ink),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0))
sig <- function(q) ifelse(q < .05, "q < .05", "n.s.")
model_order <- rev(c("Pyment_BA", "USC_BA", "ANTS_BA", "brainageR_BA", "Kaufmann_BA", "ENIGMA_BA"))

# ---- 1. dCCC forest -----------------------------------------------------------
ccc <- bind_rows(
  read_csv("results_sc/matched_stats_ccc.csv", show_col_types = FALSE) |> mutate(Version = lab_ver[1]),
  read_csv("results/matched_stats_ccc.csv", show_col_types = FALSE) |> mutate(Version = lab_ver[2]),
  read_csv("results/scanner_ccc.csv", show_col_types = FALSE) |> filter(Spec == "V_vida1_only") |>
    mutate(Version = lab_ver[3])) |>
  mutate(Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair), Version = factor(Version, lab_ver),
         Sig = sig(p_adj))
p1 <- ggplot(ccc, aes(delta_CCC, Model, colour = Version, shape = Version, group = Version)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.6,
                 position = position_dodge(width = 0.6)) +
  geom_point(aes(alpha = Sig), size = 2.6, position = position_dodge(width = 0.6)) +
  scale_alpha_manual(values = c(`q < .05` = 1, n.s. = 0.45), name = NULL) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  facet_wrap(~ Pair, nrow = 1) +
  labs(x = "Difference in concordance (ΔCCC, focal minus comparison)", y = NULL,
       title = "Concordance of brain age with chronological age, by group",
       subtitle = "Matched pairs; 95% bootstrap CIs. Faded points are not significant after BH correction.",
       caption = "Vida1 only: African American vs Hispanic is poorly balanced (max SMD .34) - do not interpret.") +
  theme_rev
ggsave("plots_revision/fig1_ccc_forest.png", p1, width = 11, height = 4.6, dpi = 200, bg = "white")
ggsave("plots_revision/fig1_ccc_forest.pdf", p1, width = 11, height = 4.6, device = cairo_pdf)

# ---- 2. Bias forest -------------------------------------------------------------
reg <- bind_rows(
  read_csv("results_sc/matched_stats_reg.csv", show_col_types = FALSE) |> mutate(Version = lab_ver[1]),
  read_csv("results/matched_stats_reg.csv", show_col_types = FALSE) |> mutate(Version = lab_ver[2]),
  read_csv("results/scanner_reg.csv", show_col_types = FALSE) |> filter(Spec == "V_vida1_only") |>
    mutate(Version = lab_ver[3])) |>
  filter(Metric == "Bias") |>
  mutate(Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair), Version = factor(Version, lab_ver),
         Sig = sig(p_adj))
p2 <- p1 %+% reg + aes(x = estimate) +
  labs(x = "Difference in signed error (years; negative = brain age underestimated more in focal group)",
       title = "Signed error (bias) of brain age, by group",
       subtitle = "Matched pairs; 95% CIs with cluster-robust SEs by pair. Faded points are not significant after BH correction.")
p2$layers[[2]] <- geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0, linewidth = 0.6,
                                 position = position_dodge(width = 0.6))
ggsave("plots_revision/fig2_bias_forest.png", p2, width = 11, height = 4.6, dpi = 200, bg = "white")
ggsave("plots_revision/fig2_bias_forest.pdf", p2, width = 11, height = 4.6, device = cairo_pdf)

# ---- 3. Scanner offsets ------------------------------------------------------------
off <- read_csv("results/scanner_effect_within_group.csv", show_col_types = FALSE) |>
  mutate(Model = factor(Model, model_order, lab_model[model_order]),
         Group = recode(Group, WhiteAmerican = "White", MexicanAmerican = "Hispanic"))
gcols <- c(White = "#257de0", Hispanic = "#f47230"); gshp <- c(White = 16, Hispanic = 17)
p3 <- ggplot(off, aes(Vida1_minus_Skyra, Model, colour = Group, shape = Group)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = Vida1_minus_Skyra - 1.96 * SE, xmax = Vida1_minus_Skyra + 1.96 * SE),
                 height = 0, linewidth = 0.6, position = position_dodge(width = 0.5)) +
  geom_point(size = 2.8, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = gcols) + scale_shape_manual(values = gshp) +
  labs(x = "Brain-age gap on Vida1 minus Skyra (years, 95% CI)", y = NULL,
       title = "The scanner alone shifts brain age",
       subtitle = "White and Hispanic participants (scanned on both); adjusted for diagnosis,\nage, sex, education and Euler number. All African American participants were on Vida1.") +
  theme_rev
ggsave("plots_revision/fig3_scanner_offsets.png", p3, width = 7.5, height = 4.4, dpi = 200, bg = "white")
ggsave("plots_revision/fig3_scanner_offsets.pdf", p3, width = 7.5, height = 4.4, device = cairo_pdf)

# ---- 4. Sensitivity heatmap (scanner-corrected, AA vs WA) ---------------------------
spec_lab <- c(S0_primary = "Primary", S1_cu_only = "Cognitively\nunimpaired", S2_health = "+ Health",
              S3_health_ses = "+ Health\n+ SES", S4_age_50_64 = "Age\n50-64", S5_age_65plus = "Age\n65+",
              S6_female = "Women", S7_male = "Men")
wmh <- read_csv("results_sc/additional_scanner_wmh_ccc.csv", show_col_types = FALSE) |>
  filter(Spec == "E_wmh_adjusted") |> mutate(Spec = "WMH")
vida <- read_csv("results/scanner_ccc.csv", show_col_types = FALSE) |> filter(Spec == "V_vida1_only") |>
  mutate(Spec = "Vida1 only\n(uncorrected)")
sens <- read_csv("results_sc/sensitivity_matched_ccc.csv", show_col_types = FALSE) |>
  mutate(Spec = spec_lab[Spec]) |> bind_rows(wmh, vida) |> filter(Pair == "AA_vs_WA") |>
  mutate(Spec = factor(Spec, c(spec_lab, "WMH", "Vida1 only\n(uncorrected)")),
         Model = factor(Model, model_order, lab_model[model_order]),
         lab = paste0(sprintf("%+.2f", delta_CCC), ifelse(p_adj < .05, "*", "")))
lim <- max(abs(sens$delta_CCC))
p4 <- ggplot(sens, aes(Spec, Model, fill = delta_CCC)) +
  geom_tile(colour = "white", linewidth = 2) +
  geom_text(aes(label = lab), size = 3.1, colour = ink) +
  scale_fill_gradient2(low = "#ec4647", mid = "#efefef", high = "#257de0", midpoint = 0,
                       limits = c(-lim, lim), name = "ΔCCC") +
  labs(x = NULL, y = NULL, title = "African American vs White concordance across every specification",
       subtitle = "ΔCCC on scanner-corrected brain age (except the Vida1-only column); * q < .05 (BH within specification).") +
  theme_rev + theme(panel.grid = element_blank(), axis.text.x = element_text(lineheight = 0.9),
                    legend.position = "right")
ggsave("plots_revision/fig4_sensitivity_heatmap.png", p4, width = 11, height = 4.2, dpi = 200, bg = "white")
ggsave("plots_revision/fig4_sensitivity_heatmap.pdf", p4, width = 11, height = 4.2, device = cairo_pdf)
cat("Done.\n")
