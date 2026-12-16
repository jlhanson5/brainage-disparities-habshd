# Dropped from the paper 2026-12-15; the numbers are in Table S6.
# =============================================================================
# Fig. S3 (Dec 14: panel B only; was S4 with panels A + B): scanner tipping points (reads 10_scanner_bounds.R outputs).
# Panel A (CCC grid) is still built below but no longer saved.
# A: for each African American contrast that is significant in Primary, the region
#    of (AA-only offset delta, AA-only spread factor k) where the 95% CI of the CCC
#    difference still excludes 0. Dashed box = what we can measure: the largest
#    White vs Mexican American difference in the Vida1-Skyra offset (0.83 yr) and
#    USC's measured Vida/Skyra spread ratio (1.11).
# B: AA-only offset needed to bring each bias difference's CI to 0, vs the same
#    0.83-yr benchmark and each algorithm's own White vs Mexican American gap.
# =============================================================================
suppressMessages({ library(tidyverse); library(patchwork) })
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "AA vs White", AA_vs_MA = "AA vs Mexican American")
ink <- "#191919"; ink2 <- "#666666"
theme_rev <- theme_minimal(base_size = 10.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold", colour = ink),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0))

bench_d <- 0.83; bench_k <- R("scanner_variance.csv") |> filter(Model == "USC_BA") |> pull(SD_ratio)
tp <- R("scanner_bounds_ccc_tipping.csv")
g <- R("scanner_bounds_ccc_grid.csv") |>
  semi_join(tp, by = c("Pair", "Model")) |>
  filter(delta >= -1, delta <= 4) |>
  left_join(tp |> select(Pair, Model, dCCC0), by = c("Pair", "Model")) |>
  mutate(Region = case_when((dCCC0 < 0 & ci_hi < 0) | (dCCC0 > 0 & ci_lo > 0) ~ "Gap persists (CI excludes 0)",
                            (dCCC0 < 0 & ci_lo > 0) | (dCCC0 > 0 & ci_hi < 0) ~ "Overcorrected: gap reverses",
                            TRUE ~ "CI includes 0"),
         Region = factor(Region, c("Gap persists (CI excludes 0)", "CI includes 0", "Overcorrected: gap reverses")),
         Panel = factor(paste0(lab_model[Model], "\n", lab_pair[Pair]),
                        levels = paste0(rep(c("brainageR", "USC", "DeepBrainNet", "Pyment"), each = 2), "\n",
                                        rep(lab_pair, 4))))
g <- g |> filter(!is.na(Panel)) |> mutate(Panel = droplevels(Panel))
pA <- ggplot(g, aes(delta, k, fill = Region)) +
  geom_raster() +
  scale_fill_manual(values = c(`Gap persists (CI excludes 0)` = "#257de0", `CI includes 0` = "#efefef",
                               `Overcorrected: gap reverses` = "#f9b99a")) +
  annotate("rect", xmin = -bench_d, xmax = bench_d, ymin = 1, ymax = bench_k, fill = NA,
           colour = ink, linetype = "dashed", linewidth = 0.4) +
  annotate("point", x = 0, y = 1, colour = ink, size = 1.6) +
  facet_wrap(~ Panel, nrow = 1) +
  scale_x_continuous(breaks = c(0, 2, 4)) +
  labs(x = "Hypothetical extra scanner offset, AA only (years added to AA brain age)",
       y = "Extra spread factor, AA only",
       title = "A. Concordance: how large an AA-only scanner effect would erase each gap?",
       subtitle = "Dot: observed result. Dashed box: largest scanner differences we can measure (White vs Mexican American offset gap 0.83 yr; USC spread ratio 1.11).") +
  theme_rev + theme(panel.spacing.x = unit(1.2, "lines"))

b <- R("scanner_bounds_bias.csv") |> filter(excl0) |>
  mutate(need = abs(delta_to_ci0), own = abs(WA_MA_offset_diff),
         Model = factor(lab_model[Model], rev(c("brainageR", "USC", "DeepBrainNet", "ENIGMA", "XGBoost", "Pyment"))),
         Pair = factor(lab_pair[Pair], lab_pair),
         Dir = ifelse(estimate < 0, "Underestimated more in AA", "Underestimated less in AA"))
pB <- ggplot(b, aes(need, Model)) +
  geom_vline(xintercept = bench_d, colour = ink2, linetype = "dashed", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = need, yend = Model), colour = "#cfcfcf", linewidth = 0.6) +
  geom_point(aes(colour = Dir, shape = Dir), size = 2.8) +
  geom_point(aes(x = own), shape = 124, size = 4, colour = ink) +
  scale_colour_manual(values = c(`Underestimated more in AA` = "#d98c1f", `Underestimated less in AA` = "#1f9e93")) +  # Fig. 2 younger/older colours +
  scale_shape_manual(values = c(`Underestimated more in AA` = 16, `Underestimated less in AA` = 17)) +
  facet_wrap(~ Pair, nrow = 1) +
  labs(x = "AA-only scanner offset needed for the bias difference's 95% CI to reach 0 (years, absolute)", y = NULL,
       title = "B. Signed error: offset needed to erase each difference",
       subtitle = "Dashed line: largest White vs Mexican American offset gap (0.83 yr). Tick: that algorithm's own White vs Mexican American gap.") +
  theme_rev + theme(panel.grid.major.y = element_blank())

p <- pB + labs(title = "How large an African American-only scanner offset would erase each brain-age difference?",
               caption = "All African American participants were scanned on the Vida1, so an AA-specific scanner effect cannot be estimated. Primary matched pairs;\ncluster-robust CIs. Only differences significant in the primary analysis are shown. AA = African American.") +
  theme(plot.title = element_text(face = "bold", colour = ink, size = 13), plot.title.position = "plot", plot.caption.position = "plot")
ggsave("plots_simplified/figS3_scanner_tipping.png", p, width = 11.5, height = 4.6, dpi = 200, bg = "white")
try(ggsave("plots_simplified/figS3_scanner_tipping.pdf", p, width = 11.5, height = 4.6, device = cairo_pdf), silent = TRUE)
