# Figs. S1 (sample by scanner) and S5 (brain-age gap vs cognition)
#   A. Sample by group, scanner and age
#   B. Brain-age gap vs cognition, by group (reads supplement_bag_cognition.csv from 03_primary_analysis.R)
suppressMessages(library(tidyverse)); dir.create("plots_simplified", showWarnings = FALSE)
L <- readLines("scripts/analysis/03_primary_analysis.R"); i <- grep("stopifnot\\(nrow\\(df\\) == 2898\\)", L)
eval(parse(text = L[c(grep("^ba_models <-", L):grep("^R225_DIR", L), grep("^df <- read_csv", L)[1]:i)]))
ink <- "#191919"; ink2 <- "#666666"
lab_grp <- c(WhiteAmerican = "White", AfricanAmerican = "African American", MexicanAmerican = "Mexican American")
gcol <- c("White" = "#0072B2", "African American" = "#D55E00", "Mexican American" = "#009E73")   # Fig. 1 group colours
lab_model <- c(brainageR_BA = "brainageR", USC_BA = "USC", ANTS_BA = "DeepBrainNet",
               ENIGMA_BA = "ENIGMA", Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment")   # Fig. 2 order
th <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold", colour = ink), plot.title.position = "plot",
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0), plot.caption.position = "plot")

# ---- A. sample by group, scanner and age ----------------------------------------
scan <- read_csv("data/scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner)
ds <- df |> left_join(scan, by = "Med_ID") |>
  mutate(Group = factor(lab_grp[as.character(Race_Ethnicity)], names(gcol)), Scanner = factor(Scanner, c("Skyra", "Vida1")))
stopifnot(nrow(ds) == 2898, !anyNA(ds$Scanner))
n_tab <- ds |> count(Group, Scanner) |> group_by(Group) |>
  summarise(lab = paste0(paste0(Scanner, " n = ", n, collapse = "   "), "   (mean age ",
                         sprintf("%.1f", mean(ds$Age_interview[ds$Group == first(Group)])), ")"), .groups = "drop")
print(ds |> count(Group, Scanner))
pA <- ggplot(ds, aes(Age_interview, fill = Scanner)) +
  geom_histogram(binwidth = 2, boundary = 50, colour = "white", linewidth = 0.2) +
  geom_text(data = n_tab, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1.02, vjust = 1.5, size = 3.2, colour = ink) +
  scale_fill_manual(values = c(Skyra = "#b8b8b8", Vida1 = "#3d3d3d")) +
  facet_wrap(~ Group, ncol = 1) +
  labs(x = "Age at interview (years)", y = "Participants",
       title = "Who was scanned on which scanner, by group and age",
       subtitle = "Every African American participant was scanned on the Vida1; White and Mexican American participants were scanned on both.",
       caption = "Full analytic sample (n = 2,898).") +
  th + theme(strip.text = element_text(size = 11.5))
ggsave("plots_simplified/figS1_sample_scanner.png", pA, width = 9, height = 7, dpi = 200, bg = "white")
try(ggsave("plots_simplified/figS1_sample_scanner.pdf", pA, width = 9, height = 7, device = cairo_pdf), silent = TRUE)

# ---- B. brain-age gap vs cognition, by group --------------------------------------
lab_pred <- c(Impaired = "Cognitively impaired vs unimpaired", z_MMSE_worse = "Per 1 SD lower MMSE", z_SEVLT_worse = "Per 1 SD lower delayed recall")
cg <- read_csv("results_simplified/supplement_bag_cognition.csv", show_col_types = FALSE)
diffs <- cg |> filter(Type == "difference_vs_WA") |>
  transmute(Predictor, Model, Group = sub("_minus_WA$", "", Group), diff_q = p_adj)
dc <- cg |> filter(Type == "within_group") |> left_join(diffs, by = c("Predictor", "Model", "Group")) |>
  mutate(Diff = ifelse(!is.na(diff_q) & diff_q < .05, "Differs from White (BH q < .05)", "Does not differ from White / reference"),
         Group = factor(lab_grp[Group], names(gcol)), Model = factor(lab_model[Model], rev(lab_model)),
         Predictor = factor(lab_pred[Predictor], lab_pred))
stopifnot(nrow(dc) == 54)
pB <- ggplot(dc, aes(estimate, Model, colour = Group, group = Group)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0, linewidth = 0.55, position = position_dodge(width = 0.65)) +
  geom_point(aes(shape = Diff), size = 2.5, fill = "white", stroke = 0.9, position = position_dodge(width = 0.65)) +
  scale_colour_manual(values = gcol) +
  scale_shape_manual(values = c(`Differs from White (BH q < .05)` = 16, `Does not differ from White / reference` = 21)) +
  facet_wrap(~ Predictor, nrow = 1, scales = "free_x") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = "Change in brain-age gap (years; positive = brain age older with worse cognition)", y = NULL,
       title = "Does a larger brain-age gap mean worse cognition equally in every group?",
       subtitle = "Within-group association of brain-age gap with each cognitive measure; 95% CIs (HC3). Filled: the slope differs from White participants' (BH within measure).",
       caption = "Full sample, not matched; adjusted for age, sex, education, Euler number and interview language. White participants are the reference and are drawn open.") +
  th + theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(1.3, "lines"), legend.box = "vertical")
ggsave("plots_simplified/figS5_bag_cognition.png", pB, width = 12, height = 5.6, dpi = 200, bg = "white")
try(ggsave("plots_simplified/figS5_bag_cognition.pdf", pB, width = 12, height = 5.6, device = cairo_pdf), silent = TRUE)
cat("done\n")
