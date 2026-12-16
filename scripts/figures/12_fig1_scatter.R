# Fig. 1: brain age vs chronological age, by algorithm and group.
# Shows the age relationship directly, with matched group differences as labels.
# Sample: full analytic sample (n = 2898; same inclusion as 03_primary_analysis.R), scanner-corrected brain age.
suppressMessages(library(tidyverse)); dir.create("plots_simplified", showWarnings = FALSE)
L <- readLines("scripts/analysis/03_primary_analysis.R"); i <- grep("stopifnot\\(nrow\\(df\\) == 2898\\)", L)
eval(parse(text = L[c(grep("^ba_models <-", L):grep("^R225_DIR", L), grep("^df <- read_csv", L)[1]:i)]))
lab_model <- c(brainageR_BA = "brainageR", USC_BA = "USC", ANTS_BA = "DeepBrainNet",
               ENIGMA_BA = "ENIGMA", Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment")   # Fig. 2 order
lab_grp <- c(WhiteAmerican = "White", AfricanAmerican = "African American", MexicanAmerican = "Mexican American")
gcol <- c("White" = "#0072B2", "African American" = "#D55E00", "Mexican American" = "#009E73")   # Okabe-Ito blue / vermillion / bluish green
d <- df |> select(Med_ID, Race_Ethnicity, Age = Age_interview, all_of(names(lab_model))) |>
  pivot_longer(all_of(names(lab_model)), names_to = "Model", values_to = "BA") |> filter(is.finite(BA)) |>
  mutate(Model = factor(lab_model[Model], lab_model), Group = factor(lab_grp[as.character(Race_Ethnicity)], names(gcol)))
# Labels: matched primary differences in brain-age gap (the Fig. 2 bias values), so the two figures agree.
pair_lab <- c(AA_vs_WA = "African American \u2212 White", MA_vs_WA = "Mexican American \u2212 White", AA_vs_MA = "African American \u2212 Mexican American")
st <- read_csv("results_simplified/primary_reg.csv", show_col_types = FALSE) |>
  filter(Spec == "P_primary", Metric == "Bias") |>
  transmute(Model = factor(lab_model[Model], lab_model), k = match(Pair, names(pair_lab)),
            lab = sprintf("%s: %+.1f y [%+.1f, %+.1f]", pair_lab[Pair], estimate, conf.low, conf.high))
stopifnot(nrow(st) == 18)
print(st |> arrange(Model, k), n = 18)
xl <- c(48, 95); yl <- c(25, 95)
p <- ggplot(d, aes(Age, BA, colour = Group)) +
  geom_point(alpha = 0.32, size = 0.8, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.1) +
  geom_text(data = st, aes(x = xl[2] - 0.8, y = yl[1] + 1.5 + (3 - k) * 0.065 * diff(yl), label = lab),
            inherit.aes = FALSE, hjust = 1, vjust = 0, size = 2.6, colour = "#191919") +
  scale_colour_manual(values = gcol) +
  coord_cartesian(xlim = xl, ylim = yl, expand = FALSE) +
  facet_wrap(~ Model, nrow = 2) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5, linewidth = 1.1))) +
  labs(x = "Chronological age (years)", y = "Brain age (years)",
       title = "Brain age against chronological age, by algorithm and group",
       subtitle = "Each point is one participant; lines are linear fits per group.\nText: matched difference in brain-age gap (brain age minus chronological age) between groups, years [95% CI], as in Fig. 2.",
       caption = "Full analytic sample (White n = 1120, African American n = 678, Mexican American n = 1100); brain age corrected for scanner.\nDifferences: primary analysis (matched 1:1 on age, sex and scan quality; cluster-robust regression).") +
  theme_minimal(base_size = 11) +
  theme(aspect.ratio = 1, panel.spacing = unit(1.2, "lines"), panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = "#191919", hjust = 0, size = 11.5),
        axis.text = element_text(colour = "#666666"), axis.title = element_text(colour = "#666666"),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.subtitle = element_text(colour = "#666666"), plot.caption = element_text(colour = "#666666", hjust = 0), plot.caption.position = "plot")
ggsave("plots_simplified/fig1_scatter_brainage_age.png", p, width = 11, height = 8.6, dpi = 200, bg = "white")
try(ggsave("plots_simplified/fig1_scatter_brainage_age.pdf", p, width = 11, height = 8.6, device = cairo_pdf), silent = TRUE)
cat("done\n")
