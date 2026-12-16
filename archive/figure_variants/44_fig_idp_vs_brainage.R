# Proposed main Fig. 3 (Dec 14): conventional brain measures vs brain age algorithms, same statistic.
# Adds a brain age measure to the conventional-measures figure for comparison.
# Both panels: difference in strength of age association (focal minus comparison; negative = weaker in focal group),
# primary matched pairs, 95% bootstrap CIs, BH within each family (IDPs: 12 tests; brain age r: 18 tests, as in Fig. 1).
# IDPs: -r (they fall with age), so the sign convention matches brain age r (rises with age).
suppressMessages(library(tidyverse))
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
ink <- "#191919"; ink2 <- "#666666"
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
lab_model <- c(brainageR_BA = "brainageR", USC_BA = "USC", ANTS_BA = "DeepBrainNet",
               ENIGMA_BA = "ENIGMA", Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment")   # Fig. 1 order
lab_idp <- c(MeanThick = "Mean cortical thickness", MetaROI = "AD-signature thickness",
             BrainVol_ICV = "Brain volume / ICV", Hippo_ICV = "Hippocampal volume / ICV")
sec <- c("Conventional measures", "Brain age")
d <- bind_rows(
  R("idp_age_assoc_primary.csv") |> transmute(Pair, Row = lab_idp[IDP], Section = sec[1], est = delta_strength, ci_lo, ci_hi, q = p_adj),
  R("idp_brainage_r_reference.csv") |> transmute(Pair, Row = lab_model[Model], Section = sec[2], est = Difference, ci_lo, ci_hi, q = p_adj)) |>
  mutate(Row = factor(Row, rev(c(lab_idp, lab_model))), Section = factor(Section, sec),
         Pair = factor(Pair, names(lab_pair), lab_pair),
         Sig = case_when(q < .05 & est < 0 ~ "Weaker in first group (BH q < .05)",
                         q < .05 ~ "Stronger in first group (BH q < .05)", TRUE ~ "Not significant"))
stopifnot(nrow(d) == 30, !anyNA(d$Row))
sig_cols <- c("Weaker in first group (BH q < .05)" = "#e5484d", "Stronger in first group (BH q < .05)" = "#2f7fdc", "Not significant" = "#9a9a9a")
p <- ggplot(d, aes(est, Row, colour = Sig)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.8) +
  geom_point(size = 2.8) +
  scale_colour_manual(values = sig_cols, breaks = names(sig_cols)[c(1, 3)], drop = FALSE) +
  facet_grid(Section ~ Pair, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Difference in how strongly the measure tracks age (r, first group minus second; negative = tracks age less well in first group)", y = NULL,
       title = "How strongly conventional brain measures and brain age track age, by group",
       subtitle = "Same matched pairs as the primary analysis; 95% bootstrap CIs. Conventional measures: sign flipped (-r) because they decline with age.",
       caption = "BH correction within each family (conventional measures: 12 tests, all q >= .35; brain age: 18 tests, as in Fig. 1). Conventional measures are available for fewer pairs (e.g. 462-584 vs 621-647 for African American vs White).\nThe conventional-measure result also holds after ComBat harmonization and within the Vida1 scanner alone (Fig. S_).") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text.x = element_text(face = "bold", colour = ink, hjust = 0),
        strip.text.y.left = element_text(face = "bold", colour = ink, angle = 90),
        strip.placement = "outside", panel.spacing.y = unit(1.1, "lines"),
        axis.text.y = element_text(colour = ink, size = 10), axis.text.x = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold", colour = ink), plot.title.position = "plot",
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0), plot.caption.position = "plot")
ggsave("plots_simplified/fig_idp_vs_brainage.png", p, width = 12, height = 5.6, dpi = 200, bg = "white")
try(ggsave("plots_simplified/fig_idp_vs_brainage.pdf", p, width = 12, height = 5.6, device = cairo_pdf), silent = TRUE)
print(d |> filter(q < .05) |> select(Pair, Row, est, q))
cat("done\n")
