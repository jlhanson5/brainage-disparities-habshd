# =============================================================================
# Fig. 1 variants with adjustments folded in (Dec 14, drafts for choosing).
# Base: 13_fig2_all_metrics.R (primary analysis, BH q within metric).
# Adjustments: results_simplified/adjustment_ladder.csv (26), rungs cumulative:
#   0 raw | 1 matched | 2 + scanner correction (= primary) | 3 + education, diagnosis
#   4 + health, WMH | 5 cognitively unimpaired only.
# "Holds" at a rung = 95% CI excludes 0 with the same sign as the primary (rung 2).
# Ladder significance is descriptive (CI), as for all sensitivity analyses.
# Output: plots_simplified/variants/fig1_v{A,B,C,D}_*.png
# =============================================================================
suppressMessages(library(tidyverse))
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
dir.create("plots_simplified/variants", showWarnings = FALSE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
row_order <- c("brainageR", "USC", "DeepBrainNet", "Pyment", "ENIGMA", "XGBoost")
mets <- c("CCC", "r", "Bias", "MAE", "RMSE")
met_lab <- c(CCC = "Agreement\nΔCCC", r = "Tracking\nΔr", Bias = "Level\nΔbias (yr)",
             MAE = "Error size\nΔMAE (yr)", RMSE = "Large misses\nΔRMSE (yr)")
rung_lab <- c("Raw", "Matched", "+ Scanner\n(primary)", "+ Education,\ndiagnosis", "+ Health,\nWMH", "Unimpaired\nonly")
ink <- "#191919"; ink2 <- "#666666"; grey <- "#ececec"
dir_of <- function(m, e) case_when(m == "Bias" & e < 0 ~ "Underestimated more in first group",
                                   m == "Bias" ~ "Overestimated more in first group",
                                   m %in% c("CCC", "r") & e < 0 ~ "Worse in first group",
                                   m %in% c("MAE", "RMSE") & e > 0 ~ "Worse in first group",
                                   TRUE ~ "Better in first group")
base <- c(`Worse in first group` = "#ec4647", `Better in first group` = "#257de0",
          `Underestimated more in first group` = "#f47230", `Overestimated more in first group` = "#00b894")
light <- c(`Worse in first group` = "#f9c9c9", `Better in first group` = "#c3dbf7",
           `Underestimated more in first group` = "#fcd5c0", `Overestimated more in first group` = "#b8ece0")
mid <- c(`Worse in first group` = "#f38788", `Better in first group` = "#7cb1ec",
         `Underestimated more in first group` = "#f8a475", `Overestimated more in first group` = "#6dd3bb")

# ---- primary (identical to Fig. 1) -----------------------------------------
pri <- bind_rows(
  R("primary_ccc.csv") |> transmute(Pair, Model, Metric = "CCC", est = delta_CCC, p, q = p_adj),
  R("primary_reg.csv") |> transmute(Pair, Model, Metric, est = estimate, p = p.value, q = p_adj),
  R("primary_r_rmse.csv") |> transmute(Pair, Model, Metric, est = Difference, p, q = p_adj)) |>
  mutate(Dir = dir_of(Metric, est), Level = case_when(q < .05 ~ "strong", p < .05 ~ "light", TRUE ~ "ns"),
         Label = ifelse(Metric %in% c("CCC", "r"), sprintf("%+.2f", est), sprintf("%+.1f", est)),
         Label = sub("^[+-]0\\.00$", "0.00", Label))
stopifnot(nrow(pri) == 90)

# ---- ladder -----------------------------------------------------------------
lad <- R("adjustment_ladder.csv") |> mutate(k = as.integer(sub("R", "", Rung)))
sgn2 <- lad |> filter(k == 2) |> transmute(Pair, Model, Metric, s2 = sign(Difference))
lad <- lad |> left_join(sgn2, by = c("Pair", "Model", "Metric")) |>
  mutate(Dir = dir_of(Metric, Difference), holds = excl0 & sign(Difference) == s2)
# check: rung 2 = primary estimate
chk <- lad |> filter(k == 2) |> inner_join(pri, by = c("Pair", "Model", "Metric"))
stopifnot(nrow(chk) == 90)
cat("max |rung2 - primary| CCC/r/RMSE:", signif(max(abs(chk$Difference - chk$est)[chk$Metric %in% c("CCC", "r", "RMSE")]), 3),
    "| Bias/MAE:", signif(max(abs(chk$Difference - chk$est)[chk$Metric %in% c("Bias", "MAE")]), 3), "\n")
pers <- lad |> filter(k >= 2) |> group_by(Pair, Model, Metric) |> summarise(n_hold = sum(holds), .groups = "drop")

fac <- function(x) x |> mutate(MetricF = factor(met_lab[Metric], met_lab),
                               ModelF = factor(lab_model[Model], rev(row_order)),
                               PairF = factor(lab_pair[Pair], lab_pair))
d <- pri |> left_join(pers, by = c("Pair", "Model", "Metric")) |> fac() |>
  mutate(x = match(Metric, mets), y = as.integer(ModelF))
L <- lad |> fac() |> mutate(x = match(Metric, mets), y = as.integer(ModelF))

theme_f <- theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "top",
        strip.text = element_text(face = "bold", colour = ink, size = 11.5, hjust = 0),
        axis.text.x.top = element_text(colour = ink, size = 9, lineheight = 0.95),
        axis.text.y = element_text(colour = ink, size = 10.5),
        plot.title = element_text(face = "bold", colour = ink, size = 15),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0),
        panel.spacing.x = unit(1.4, "lines"), strip.placement = "outside")
sx <- scale_x_continuous(breaks = 1:5, labels = met_lab, position = "top", expand = c(0, 0.08))
sy <- scale_y_continuous(breaks = 1:6, labels = rev(row_order), expand = c(0, 0.08))
dir_fill <- scale_fill_manual(values = c(base, `Not significant` = grey), breaks = names(base), name = NULL)
cap_rungs <- "Rungs (cumulative): 0 raw; 1 matched on age, sex, scan quality; 2 + scanner correction (primary); 3 + education and diagnosis; 4 + health and WMH; 5 cognitively unimpaired only."
save <- function(p, f, w = 14, h = 6.4) ggsave(file.path("plots_simplified/variants", paste0(f, ".png")), p,
                                                width = w, height = h, dpi = 200, bg = "white")

# ---- A: Fig. 1 + six rung dots under each value -----------------------------
fillA <- c(setNames(base, paste(names(base), "strong", sep = "|")),
           setNames(light, paste(names(light), "light", sep = "|")), `Not significant` = "#f2f2f2")
dA <- d |> mutate(Fill = ifelse(Level == "ns", "Not significant", paste(Dir, Level, sep = "|")),
                  txt = ifelse(Level == "strong" & Dir %in% names(base)[1:2], "white", ifelse(Level == "ns", ink2, ink)),
                  dotc = ifelse(Level == "strong" & Dir %in% names(base)[1:2], "white", ink))
dots <- L |> left_join(dA |> select(Pair, Model, Metric, dotc), by = c("Pair", "Model", "Metric")) |>
  mutate(dx = x + (k - 2.5) * 0.11 + ifelse(k >= 2, 0.04, -0.04), dy = y - 0.24)
pA <- ggplot(dA) +
  geom_tile(aes(x, y, fill = Fill), colour = "white", linewidth = 1.2, width = 1, height = 1) +
  geom_text(aes(x, y + 0.12, label = Label, colour = I(txt), fontface = ifelse(Level == "strong", "bold", "plain")), size = 3.5) +
  geom_point(data = dots, aes(dx, dy, colour = I(dotc), shape = holds), size = 1.5, stroke = 0.45) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_fill_manual(values = fillA, breaks = paste(names(base), "strong", sep = "|"), labels = names(base), name = NULL) +
  facet_wrap(~ PairF, nrow = 1) + sx + sy + labs(x = NULL, y = NULL,
    title = "Group differences by metric, and whether each survives added adjustment",
    subtitle = paste0("Value and colour: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant).",
                      "\nDots under each value: adjustment rungs 0–5, left to right; filled = 95% CI excludes 0 in the same direction as the primary. Gap marks the primary (rung 2)."),
    caption = cap_rungs) + theme_f + guides(fill = guide_legend(nrow = 1))
save(pA, "fig1_vA_dots")

# ---- B: each cell is a six-segment strip (rungs 0-5) ------------------------
segB <- L |> mutate(Fill = ifelse(excl0, Dir, "Not significant"), w = 0.86 / 6,
                    xmin = x - 0.43 + k * w, xmax = xmin + w - 0.012, ymin = y - 0.40, ymax = y - 0.02)
pB <- ggplot() +
  geom_tile(data = d, aes(x, y), fill = "white", colour = "#dddddd", linewidth = 0.3, width = 0.96, height = 0.96) +
  geom_rect(data = segB, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Fill)) +
  geom_rect(data = filter(segB, k == 2), aes(xmin = xmin, xmax = xmax, ymin = ymin - 0.03, ymax = ymax + 0.03),
            fill = NA, colour = ink, linewidth = 0.45) +
  geom_text(data = d, aes(x, y + 0.22, label = Label, fontface = ifelse(Level == "strong", "bold", "plain"),
                          colour = I(ifelse(Level == "ns", ink2, ink))), size = 3.4) +
  dir_fill + facet_wrap(~ PairF, nrow = 1) + sx + sy + labs(x = NULL, y = NULL,
    title = "Group differences across every metric and every level of adjustment",
    subtitle = paste0("Number: primary estimate (bold = BH-significant). Strip: rungs 0–5 left to right; coloured = 95% CI excludes 0, grey = includes 0.",
                      "\nOutlined segment = primary analysis (rung 2). A strip that stays coloured to the right is a difference that persists under adjustment."),
    caption = cap_rungs) + theme_f + guides(fill = guide_legend(nrow = 1))
save(pB, "fig1_vB_strips")

# ---- C: fill strength = how many of rungs 2-5 hold ---------------------------
dC <- d |> mutate(Fill = case_when(n_hold == 4 ~ base[Dir], n_hold == 3 ~ mid[Dir],
                                   n_hold >= 1 ~ light[Dir], TRUE ~ "#f2f2f2"),
                  txt = ifelse(n_hold == 4 & Dir %in% names(base)[1:2], "white", ifelse(n_hold == 0, ink2, ink)))
keyC <- tibble(Dir = names(base))
pC <- ggplot(dC, aes(x, y)) +
  geom_tile(aes(fill = I(Fill)), colour = "white", linewidth = 1.2, width = 1, height = 1) +
  geom_point(data = keyC, aes(x = 1, y = 1, colour = Dir), alpha = 0, shape = 15, size = 5) +
  geom_text(aes(y = y + 0.12, label = Label, colour = I(txt), fontface = ifelse(Level == "strong", "bold", "plain")), size = 3.5) +
  geom_text(aes(y = y - 0.22, label = paste0(n_hold, "/4"), colour = I(txt)), size = 2.7) +
  scale_colour_manual(values = base, breaks = names(base), name = NULL) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 5))) +
  facet_wrap(~ PairF, nrow = 1) + sx + sy + labs(x = NULL, y = NULL,
    title = "How persistent is each group difference as adjustment increases?",
    subtitle = paste0("Value: primary estimate (bold = BH-significant). n/4: of the four adjusted analyses (rungs 2–5), how many keep a 95% CI excluding 0 in the same direction.",
                      "\nColour strength follows that count: solid 4/4, medium 3/4, pale 1–2/4, grey 0/4."),
    caption = cap_rungs) + theme_f
save(pC, "fig1_vC_persistence")

# ---- D: rungs as columns, one panel per metric ------------------------------
dD <- L |> mutate(Fill = ifelse(excl0, Dir, "Not significant"),
                  Row = factor(paste(PairF, ModelF, sep = " | "),
                               rev(as.vector(t(outer(lab_pair, row_order, paste, sep = " | "))))),
                  PairS = factor(c(AA_vs_WA = "AA vs White", MA_vs_WA = "MA vs White", AA_vs_MA = "AA vs MA")[Pair],
                                 c("AA vs White", "MA vs White", "AA vs MA")))
pD <- ggplot(dD, aes(k, Row, fill = Fill)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  annotate("rect", xmin = 1.5, xmax = 2.5, ymin = 0.5, ymax = 6.5, fill = NA, colour = ink, linewidth = 0.5) +
  dir_fill + facet_grid(PairS ~ MetricF, scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(breaks = 0:5, position = "top", expand = c(0, 0)) +
  scale_y_discrete(labels = function(x) sub(".* \\| ", "", x)) +
  labs(x = "Adjustment rung", y = NULL,
       title = "Where each group difference appears, and how far up the adjustment ladder it holds",
       subtitle = "Coloured = 95% CI excludes 0 (colour = direction); grey = includes 0. Outlined column = primary analysis (rung 2).\nRow blocks: AA = African American, MA = Mexican American; first-named group minus second.",
       caption = cap_rungs) +
  theme_f + theme(axis.text.y = element_text(size = 9), panel.spacing.x = unit(1, "lines"), panel.spacing.y = unit(0.8, "lines"),
                  strip.text.y.left = element_text(angle = 90, face = "bold", hjust = 0.5)) +
  guides(fill = guide_legend(nrow = 1))
save(pD, "fig1_vD_rung_columns", w = 14, h = 7.4)

cat("Persistence counts (rungs 2-5):\n"); print(table(d$Metric, d$n_hold))

# ---- E: Fig. 1 + border style = how far up the ladder it holds ---------------
# Solid black border: holds at all of rungs 2-5. Dashed: holds at rung 2 but not all of 3-5.
hold_at <- L |> select(Pair, Model, Metric, k, holds) |> pivot_wider(names_from = k, values_from = holds, names_prefix = "h")
dE <- dA |> left_join(hold_at, by = c("Pair", "Model", "Metric")) |>
  mutate(Border = case_when(h2 & h3 & h4 & h5 ~ "Holds under every added adjustment (rungs 3–5)",
                            h2 ~ "Lost under at least one added adjustment",
                            TRUE ~ "none"))
ins <- 0.40
pE <- ggplot(dE) +
  geom_tile(aes(x, y, fill = Fill), colour = "white", linewidth = 1.2, width = 1, height = 1) +
  geom_tile(data = filter(dE, Border != "none"), aes(x, y, linetype = Border),
            fill = NA, colour = ink, linewidth = 0.9, width = 2 * ins, height = 2 * ins) +
  geom_text(aes(x, y, label = Label, colour = I(txt), fontface = ifelse(Level == "strong", "bold", "plain")), size = 3.6) +
  scale_linetype_manual(values = c(`Holds under every added adjustment (rungs 3–5)` = "solid",
                                   `Lost under at least one added adjustment` = "22"), name = NULL) +
  scale_fill_manual(values = fillA, breaks = paste(names(base), "strong", sep = "|"), labels = names(base), name = NULL) +
  facet_wrap(~ PairF, nrow = 1) + sx + sy + labs(x = NULL, y = NULL,
    title = "Group differences by metric, and whether they survive added adjustment",
    subtitle = paste0("Colour: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant).",
                      "\nBorder: 95% CI excludes 0 in the primary analysis and stays so (same direction) after adding education and diagnosis, health and WMH, and restricting to unimpaired (solid),",
                      "\nor drops out under at least one of these (dashed). No border: CI includes 0 in the primary analysis."),
    caption = cap_rungs) + theme_f +
  guides(fill = guide_legend(nrow = 1, order = 1),
         linetype = guide_legend(nrow = 1, order = 2, override.aes = list(fill = "white", linewidth = 0.7))) +
  theme(legend.box = "vertical", legend.spacing.y = unit(0.1, "lines"))
save(pE, "fig1_vE_border_style", h = 6.8)

# ---- F: each side of the border = one adjustment ------------------------------
# top: holds without scanner correction (rung 1); right: + education, diagnosis (3);
# bottom: + health, WMH (4); left: unimpaired only (5). Side drawn = CI excludes 0, same direction as primary.
a <- 0.40
sides <- dE |> filter(h2) |> select(PairF, x, y, h1, h3, h4, h5) |>
  pivot_longer(c(h1, h3, h4, h5), names_to = "side", values_to = "on") |> filter(on) |>
  mutate(x0 = case_when(side == "h1" ~ x - a, side == "h3" ~ x + a, side == "h4" ~ x + a, TRUE ~ x - a),
         y0 = case_when(side == "h1" ~ y + a, side == "h3" ~ y + a, side == "h4" ~ y - a, TRUE ~ y - a),
         x1 = case_when(side == "h1" ~ x + a, side == "h3" ~ x + a, side == "h4" ~ x - a, TRUE ~ x - a),
         y1 = case_when(side == "h1" ~ y + a, side == "h3" ~ y - a, side == "h4" ~ y - a, TRUE ~ y + a))
pF <- ggplot(dE) +
  geom_tile(aes(x, y, fill = Fill), colour = "white", linewidth = 1.2, width = 1, height = 1) +
  geom_segment(data = sides, aes(x = x0, y = y0, xend = x1, yend = y1), colour = ink, linewidth = 1.1, lineend = "square") +
  geom_text(aes(x, y, label = Label, colour = I(txt), fontface = ifelse(Level == "strong", "bold", "plain")), size = 3.6) +
  scale_fill_manual(values = fillA, breaks = paste(names(base), "strong", sep = "|"), labels = names(base), name = NULL) +
  facet_wrap(~ PairF, nrow = 1) + sx + sy + labs(x = NULL, y = NULL,
    title = "Group differences by metric, and which adjustments each survives",
    subtitle = "Colour: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant).\nEach black side: the difference still has a 95% CI excluding 0, in the same direction, under that check (see key). \nFour sides = holds under all four. Sides are drawn only where the primary CI excludes 0.",
    caption = cap_rungs) + theme_f + guides(fill = guide_legend(nrow = 1))
key <- ggplot() +
  annotate("tile", x = 0, y = 0, width = 1, height = 1, fill = "#f2f2f2") +
  annotate("segment", x = c(-a, a, a, -a), y = c(a, a, -a, -a), xend = c(a, a, -a, -a), yend = c(a, -a, -a, a),
           colour = ink, linewidth = 1.1, lineend = "square") +
  annotate("text", x = 0, y = 0.62, label = "Top: without scanner correction", size = 3.1, colour = ink) +
  annotate("text", x = 0.62, y = 0, label = "Right: + education,\ndiagnosis", size = 3.1, colour = ink, hjust = 0) +
  annotate("text", x = 0, y = -0.62, label = "Bottom: + health, WMH", size = 3.1, colour = ink) +
  annotate("text", x = -0.62, y = 0, label = "Left: unimpaired\nonly", size = 3.1, colour = ink, hjust = 1) +
  coord_fixed(xlim = c(-2.9, 2.9), ylim = c(-0.8, 0.8)) + theme_void() +
  labs(title = "Key: border sides") + theme(plot.title = element_text(face = "bold", colour = ink, size = 10, hjust = 0.5))
pF2 <- patchwork::wrap_plots(pF, patchwork::wrap_plots(patchwork::plot_spacer(), key, patchwork::plot_spacer(), ncol = 1, heights = c(1, 0.9, 1)),
                             widths = c(1, 0.25))
save(pF2, "fig1_vF_border_sides", w = 16.5, h = 6.8)
cat("E borders:", table(dE$Border), "\n")

# ---- G: metrics grouped, 3 colours, one border style per adjustment ----------
# Groups: Agreement (CCC, r) | Error (MAE, RMSE) | Level (bias). Secondary metrics (r, RMSE) in grey labels.
# Colours: red = worse in first group, blue = better; purple = level shift (sign of the number gives direction).
# Rings, outer -> inner, each drawn if the difference keeps a 95% CI excluding 0 (same direction) when:
#   no scanner correction (1) | + education, diagnosis (3) | + health, WMH (4) | unimpaired only (5).
# Rings are drawn only where the primary CI excludes 0.
gx <- c(CCC = 1, r = 2, MAE = 3.35, RMSE = 4.35, Bias = 5.7)
gl <- c(CCC = "ΔCCC", r = "Δr", MAE = "ΔMAE", RMSE = "ΔRMSE", Bias = "Δbias")
colG <- c(Worse = "#e5484d", Better = "#2f7fdc", Level = "#7d5ac6")
lightG <- c(Worse = "#f6c4c5", Better = "#c4daf5", Level = "#dcd2f0")
adj_lab <- c(h1 = "Without scanner correction", h3 = "+ Education and diagnosis",
             h4 = "+ Health and WMH", h5 = "Cognitively unimpaired only")
adj_lt <- setNames(c("solid", "52", "12", "solid"), adj_lab)
adj_lw <- setNames(c(1.3, 0.65, 0.85, 0.4), adj_lab)
dG <- dE |>
  mutate(gxx = gx[Metric], Grp = ifelse(Metric == "Bias", "Level",
                                        ifelse(Dir == "Worse in first group", "Worse", "Better")),
         FillG = case_when(Level == "strong" ~ colG[Grp], Level == "light" ~ lightG[Grp], TRUE ~ "#f2f2f2"),
         txtG = ifelse(Level == "strong", "white", ifelse(Level == "ns", ink2, ink)))
hw <- c(h1 = 0.45, h3 = 0.375, h4 = 0.30, h5 = 0.225)
rings <- dG |> filter(h2) |> select(PairF, gxx, y, all_of(names(hw))) |>
  pivot_longer(all_of(names(hw)), names_to = "adj", values_to = "on") |> filter(on) |>
  mutate(a = hw[adj], Adj = factor(adj_lab[adj], adj_lab))
hdr <- tibble(xm = c(1.5, 3.85, 5.7), lab = c("Agreement", "Error size", "Level"),
              x0 = c(0.55, 2.9, 5.25), x1 = c(2.45, 4.8, 6.15))
lev <- c(Worse = "Worse in first group", Better = "Better in first group", Level = "Level shift (sign = direction)")
pG <- ggplot(dG) +
  geom_tile(aes(gxx, y, fill = FillG), colour = "white", linewidth = 1.2, width = 1, height = 1) +
  geom_rect(data = rings, aes(xmin = gxx - a, xmax = gxx + a, ymin = y - a, ymax = y + a, linetype = Adj, linewidth = Adj),
            fill = NA, colour = ink, lineend = "round") +
  geom_text(aes(gxx, y, label = Label, colour = I(txtG), fontface = ifelse(Level == "strong", "bold", "plain")), size = 3.2) +
  geom_text(data = hdr, aes(xm, 7.02, label = lab), fontface = "bold", size = 3.6, colour = ink) +
  geom_segment(data = hdr, aes(x = x0, xend = x1, y = 6.88, yend = 6.88), colour = ink2, linewidth = 0.4) +
  geom_text(data = tibble(Metric = names(gx), xx = gx), aes(xx, 6.68, label = gl[Metric],
            colour = I(ifelse(Metric %in% c("r", "RMSE"), ink2, ink))), size = 3.3) +
  scale_fill_manual(values = setNames(unique(c(colG, lightG, "#f2f2f2")), unique(c(colG, lightG, "#f2f2f2"))),
                    breaks = unname(colG), labels = unname(lev[names(colG)]), name = NULL) +
  scale_linetype_manual(values = adj_lt, name = "Ring = still holds:", drop = FALSE) +
  scale_linewidth_manual(values = adj_lw, name = "Ring = still holds:", drop = FALSE) +
  facet_wrap(~ PairF, nrow = 1) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0.08)) +
  scale_y_continuous(breaks = 1:6, labels = rev(row_order), expand = c(0, 0.05), limits = c(0.5, 7.15)) +
  labs(x = NULL, y = NULL,
       title = "Group differences by metric, and which adjustments each survives",
       subtitle = paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r and RMSE (grey labels) are secondary.",
                         "\nRings (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, under each alternative analysis. Four rings = holds under all. Drawn only where the primary CI excludes 0."),
       caption = "MAE, RMSE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner.") +
  theme_f +
  theme(legend.box = "vertical", legend.spacing.y = unit(0.05, "lines"), legend.key.size = unit(1.1, "lines")) +
  guides(fill = guide_legend(nrow = 1, order = 1, override.aes = list(colour = NA)),
         linetype = guide_legend(nrow = 1, order = 2, override.aes = list(fill = "white"), keywidth = unit(2, "lines"), keyheight = unit(1.6, "lines")),
         linewidth = guide_legend(nrow = 1, order = 2))
save(pG, "fig1_vG_rings_grouped", w = 16, h = 8.4)
