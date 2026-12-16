# Fig. 3 (was Fig. 2 until Dec 14): adjustment ladder, primary metrics only (CCC, bias, MAE) (Dec 14). Reads results_simplified/adjustment_ladder.csv (26).
suppressMessages(library(tidyverse)); dir.create("plots_simplified", showWarnings = FALSE)
lad <- read_csv("results_simplified/adjustment_ladder.csv", show_col_types = FALSE)
lab_model <- c(brainageR_BA = "brainageR", USC_BA = "USC", ANTS_BA = "DeepBrainNet",
               ENIGMA_BA = "ENIGMA", Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment")   # Fig. 2 order (Dec 14)
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
lab_met <- c(CCC = "ΔCCC\n(agreement)", Bias = "Δbias, yr\n(level)", MAE = "ΔMAE, yr\n(error size)")
ink <- "#191919"; ink2 <- "#666666"
# Dec 14: colours changed so blue/vermillion/green mean group only (Fig. 1)
cols <- setNames(c("#3d3d3d", "#7b4fa6", "#a8722e"), lab_pair); shp <- setNames(c(16, 17, 15), lab_pair)
d <- lad |> filter(Metric %in% names(lab_met)) |> mutate(x = as.integer(sub("R", "", Rung)) + c(AA_vs_WA = -0.18, MA_vs_WA = 0, AA_vs_MA = 0.18)[Pair],
                   Pair = factor(lab_pair[Pair], lab_pair), Model = factor(lab_model[Model], lab_model),
                   Metric = factor(lab_met[Metric], lab_met), Sig = ifelse(excl0, "CI excludes 0", "CI includes 0"))
p <- ggplot(d, aes(x, Difference, colour = Pair, group = Pair)) +
  annotate("rect", xmin = 2.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.35) +
  geom_line(linewidth = 0.5, alpha = 0.7) +
  geom_linerange(aes(ymin = ci_lo, ymax = ci_hi), linewidth = 0.45) +
  geom_point(aes(shape = Pair, alpha = Sig), size = 1.9) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  scale_alpha_manual(values = c(`CI excludes 0` = 1, `CI includes 0` = 0.35), guide = "none") +
  scale_x_continuous(breaks = 0:5, labels = c("0", "1", "2", "3", "4", "5")) +
  facet_grid(Metric ~ Model, scales = "free_y", switch = "y") +
  labs(x = "Adjustment rung (cumulative)", y = NULL, colour = NULL, shape = NULL,
       title = "Which differences persist as adjustment increases?",
       subtitle = paste0("0 raw (unmatched, uncorrected)  1 matched on age, sex, scan quality  2 + scanner correction (= primary)  |  shaded: ",
                         "3 + education & diagnosis  4 + vascular health & WMH  5 cognitively unimpaired only.\n",
                         "Each rung keeps everything below it. Faded points: 95% CI includes 0 (10,000 bootstrap resamples)."),
       caption = "African American vs White matched pairs by rung: 678 African American participants (raw, unmatched), 647, 647, 591, 436, 283; slightly fewer for algorithms with missing estimates. Intervals widen as fewer participants can be matched on more variables.") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#e6e6e6", linewidth = 0.3),
        strip.text.x = element_text(face = "bold", colour = ink, size = 10.5),
        strip.text.y.left = element_text(colour = ink, angle = 0, hjust = 1, size = 9.5),
        strip.placement = "outside", legend.position = "top",
        axis.text = element_text(colour = ink2, size = 8),
        plot.title = element_text(face = "bold", colour = ink, size = 14),
        plot.subtitle = element_text(colour = ink2, size = 9.5), plot.caption = element_text(colour = ink2, hjust = 0),
        panel.spacing = unit(0.7, "lines"))
ggsave("plots_simplified/fig3_adjustment_ladder.png", p, width = 15, height = 7.2, dpi = 200, bg = "white")
try(ggsave("plots_simplified/fig3_adjustment_ladder.pdf", p, width = 15, height = 7.2, device = cairo_pdf), silent = TRUE)
