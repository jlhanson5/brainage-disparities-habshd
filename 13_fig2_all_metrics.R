# =============================================================================
# Fig. 2 (was Fig. 1 until Dec 14; the scatterplot 45 is now Fig. 1). Current look = fig1_adopted below (V3: amber/teal bias, bold = significant without scanner correction,
# three solid borders). Earlier: variant G from archive/28_fig1_variants.R; replaces the plain grid,
# old version in scratchpad 25_pre_G.R / plots_simplified/_superseded/fig1_all_metrics_v1_grid.png).
# Every metric, primary analysis, plus which adjustments each difference survives.
#   Columns grouped: Agreement (CCC, r) | Error size (MAE, RMSE) | Level (bias).
#   CCC, MAE, bias primary; r, RMSE secondary (grey labels).
#   Fill = primary analysis: solid if BH q < .05 (within metric, 18 tests), pale if p < .05 only, grey otherwise.
#     Red = worse in first-named group (lower CCC/r, higher MAE/RMSE); blue = better;
#     purple = bias difference (sign of the number gives direction).
#   Rings (outer -> inner), from adjustment_ladder.csv (26): the difference keeps a 95% CI excluding 0,
#     same sign as the primary (rung 2), when: no scanner correction (rung 1) | + education, diagnosis (3)
#     | + health, WMH (4) | cognitively unimpaired only (5). Drawn only where the rung-2 CI excludes 0.
#     Ladder significance is descriptive (CI), as for all sensitivity analyses.
# Note: ladder bias/MAE at rung 2 are paired differences on complete pairs; the printed values
# (primary_reg.csv) are cluster-robust regression estimates; they differ by <= 0.08 yr.
# Output: plots_simplified/fig1_all_metrics.{png,pdf}
# =============================================================================
suppressMessages(library(tidyverse)); dir.create("plots_simplified", showWarnings = FALSE)
# Optional override (used by archive/30_fig1_bias_colour_options.R): set `fig1_opt` before sourcing.
#   bias_split: colour bias by direction (Younger = first group's brain age set lower; Older = higher)
#   cols/lights/labs: named by Worse, Better, and Level or Younger/Older; words: print younger/older under bias values
#   base_rung: NULL = fill from the primary analysis (BH rule); an integer k = fill from ladder rung k (95% CI rule, no pale level)
#   sig_mode: how significance is marked: fill (solid/pale/grey, default) | stars | dot | alpha | size | border | plain
#   bold_p: bold value = p < .05 uncorrected; replaces the separate uncorrected-only marker (pale, dagger, open dot, small square, outline)
#   ring_base: integer k = draw rings where rung k holds, judged against rung k's sign (default: the fill's rung)
#   bold_rung: integer k = bold the value where ladder rung k has a 95% CI excluding 0 (either direction)
#   drop_rmse: leave RMSE out (four columns: CCC, r | MAE | bias)
#   layout: row_order (algorithm labels, top first) | gx, hdr (column positions / group headers) | hide_ns (blank
#     values that are not significant and not bold) | major = "metric" (one panel per metric, comparisons as columns)
#     | stack (comparisons stacked vertically) | div_off, width, height
#   rings: named labels, names h<k> (e.g. c(h2 = "Scanner-corrected", h4 = "Fully adjusted")); holds = CI excl 0, same sign as the fill
# ---- adopted Fig. 1 (Dec 14; V3_weights from archive/34_fig1_bold_scanner_borders.R) ----
# Used when the script runs on its own; variant scripts set `fig1_opt` and start from the plain defaults below.
fig1_adopted <- list(bias_split = TRUE, words = TRUE, drop_rmse = TRUE,   # no marker for the analysis without scanner correction (that version = Fig. S_, archive/43_figS_scanner_uncorrected.R)
  row_order = c("brainageR", "USC", "DeepBrainNet", "ENIGMA", "XGBoost", "Pyment"),  # L1, "yes, make it fig 1"
  cols = c(Worse = "#e5484d", Better = "#2f7fdc", Younger = "#d98c1f", Older = "#1f9e93"),
  lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Younger = "#f6dfbd", Older = "#c3e8e4"),
  labs = c(Worse = "Worse in first group", Better = "Better in first group",
           Younger = "Brain age set younger in first group", Older = "Brain age set older in first group"),
  rings = c(h3 = "+ Education and diagnosis", h4 = "+ Health and WMH", h5 = "Cognitively unimpaired only"),
  ring_lt = c("solid", "62", "13"), ring_lw = c(1.2, 1.2, 1.2), ring_cols = c("#191919", "#8c8c8c", "#b3b3b3"),
  title = "Group differences by metric, and which adjustments each survives",
  subtitle = paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r (grey label) is secondary.",
    "\nBorders (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, when adding education and diagnosis,\nthen health and WMH, then in cognitively unimpaired participants only."),
  caption = "MAE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner. CCC, r: paired bootstrap (10,000); bias, MAE: cluster-robust regression.\nBH correction by family: CCC (18 tests), bias and MAE together (36), r (18).\nAlgorithms ordered by the size of their group gaps (mean absolute bias difference across the three comparisons). WMH = white matter hyperintensities. RMSE is reported in Table S2.")
opt <- modifyList(list(bias_split = FALSE, words = FALSE,
                       cols = c(Worse = "#e5484d", Better = "#2f7fdc", Level = "#7d5ac6"),
                       lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Level = "#dcd2f0"),
                       labs = c(Worse = "Worse in first group", Better = "Better in first group", Level = "Level shift (sign = direction)"),
                       out = "plots_simplified/fig2_all_metrics", pdf = TRUE, title = NULL,
                       ring_col = "#191919", ring_scale = 1,
                       ring_lt = c("solid", "52", "12", "solid"), ring_lw = c(1.3, 0.65, 0.85, 0.4), ring_cols = NULL,
                       base_rung = NULL, ring_base = NULL, rings = NULL, subtitle = NULL, caption = NULL, sig_mode = "fill", bold_p = FALSE, bold_rung = NULL, drop_rmse = FALSE,
                       row_order = NULL, gx = NULL, hdr = NULL, hide_ns = FALSE, major = "pair", stack = FALSE,
                       div_off = 0.26, width = NULL, height = NULL, ring_key_fill = "white"),
                  if (!exists("fig1_opt")) fig1_adopted
                  else if (isTRUE(fig1_opt$use_adopted)) modifyList(fig1_adopted, fig1_opt) else fig1_opt)
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
row_order <- c("brainageR", "USC", "DeepBrainNet", "Pyment", "ENIGMA", "XGBoost")
ink <- "#191919"; ink2 <- "#666666"
if (!is.null(opt$row_order)) row_order <- opt$row_order

# ---- primary ------------------------------------------------------------------
d <- bind_rows(
  R("primary_ccc.csv") |> transmute(Pair, Model, Metric = "CCC", est = delta_CCC, p, q = p_adj),
  R("primary_reg.csv") |> transmute(Pair, Model, Metric, est = estimate, p = p.value, q = p_adj),
  R("primary_r_rmse.csv") |> transmute(Pair, Model, Metric, est = Difference, p, q = p_adj)) |>
  mutate(Grp = case_when(Metric == "Bias" & opt$bias_split ~ ifelse(est < 0, "Younger", "Older"),
                         Metric == "Bias" ~ "Level",
                         Metric %in% c("CCC", "r") & est < 0 ~ "Worse",
                         Metric %in% c("MAE", "RMSE") & est > 0 ~ "Worse", TRUE ~ "Better"),
         Level = case_when(q < .05 ~ "strong", p < .05 ~ "light", TRUE ~ "ns"),
         Label = ifelse(Metric %in% c("CCC", "r"), sprintf("%+.2f", est), sprintf("%+.1f", est)),
         Label = sub("^[+-]0\\.00$", "0.00", Label))
stopifnot(nrow(d) == 90, !anyNA(d$q))

# ---- ladder: holds at each rung, relative to the fill's direction --------------
lad <- R("adjustment_ladder.csv") |> mutate(k = as.integer(sub("R", "", Rung)))
kb <- if (is.null(opt$base_rung)) 2L else as.integer(opt$base_rung)
if (!is.null(opt$base_rung)) {           # fill from a ladder rung instead of the primary analysis
  d <- lad |> filter(k == kb) |> transmute(Pair, Model, Metric, est = Difference, p = ifelse(excl0, 0, 1), q = p) |>
    mutate(Grp = case_when(Metric == "Bias" & opt$bias_split ~ ifelse(est < 0, "Younger", "Older"),
                           Metric == "Bias" ~ "Level",
                           Metric %in% c("CCC", "r") & est < 0 ~ "Worse",
                           Metric %in% c("MAE", "RMSE") & est > 0 ~ "Worse", TRUE ~ "Better"),
           Level = ifelse(p < .05, "strong", "ns"),
           Label = ifelse(Metric %in% c("CCC", "r"), sprintf("%+.2f", est), sprintf("%+.1f", est)),
           Label = sub("^[+-]0\\.00$", "0.00", Label))
  stopifnot(nrow(d) == 90)
}
kr <- if (is.null(opt$ring_base)) kb else as.integer(opt$ring_base)   # rung whose sign and significance the rings are judged against
lad <- lad |> left_join(lad |> filter(k == kr) |> transmute(Pair, Model, Metric, sb = sign(Difference)),
                        by = c("Pair", "Model", "Metric")) |>
  mutate(holds = excl0 & sign(Difference) == sb)
hold_at <- lad |> select(Pair, Model, Metric, k, holds) |>
  pivot_wider(names_from = k, values_from = holds, names_prefix = "h")
d <- d |> inner_join(hold_at, by = c("Pair", "Model", "Metric")) |>
  mutate(hb = .data[[paste0("h", kr)]])
stopifnot(nrow(d) == 90)

# ---- layout -------------------------------------------------------------------
gx <- if (opt$drop_rmse) c(CCC = 1, r = 2, MAE = 3.35, Bias = 4.7) else c(CCC = 1, r = 2, MAE = 3.35, RMSE = 4.35, Bias = 5.7)
if (!is.null(opt$gx)) gx <- opt$gx
if (opt$drop_rmse) d <- d |> filter(Metric != "RMSE")
gl <- c(CCC = "ΔCCC", r = "Δr", MAE = "ΔMAE", RMSE = "ΔRMSE", Bias = "Δbias")
colG <- opt$cols; lightG <- opt$lights; lev <- opt$labs
adj_lab <- if (!is.null(opt$rings)) opt$rings else
  c(h1 = "Without scanner correction", h3 = "+ Education and diagnosis",
    h4 = "+ Health and WMH", h5 = "Cognitively unimpaired only")
adj_lt <- setNames(opt$ring_lt, adj_lab)
adj_lw <- setNames(opt$ring_lw * opt$ring_scale, adj_lab)
hw <- setNames(if (is.null(opt$rings)) c(0.45, 0.375, 0.30, 0.225) else 0.465 - 0.06 * (seq_along(adj_lab) - 1), names(adj_lab))

d <- d |> mutate(gxx = gx[Metric],
                 y = as.integer(factor(lab_model[Model], rev(row_order))),
                 PairF = factor(lab_pair[Pair], lab_pair), Facet = PairF,
                 FillG = case_when(Level == "strong" ~ colG[Grp], Level == "light" ~ lightG[Grp], TRUE ~ "#f2f2f2"),
                 txtG = ifelse(Level == "ns", ink2, ifelse(map_dbl(FillG, ~ drop(c(0.299, 0.587, 0.114) %*% (col2rgb(.x) / 255))) < 0.62, "white", ink)))
# ---- significance marking (sig_mode) -----------------------------------------
sm <- opt$sig_mode
blend <- function(hex, a) mapply(function(h, a) { m <- col2rgb(h)[, 1] / 255; tolower(rgb(1 - a * (1 - m)[1], 1 - a * (1 - m)[2], 1 - a * (1 - m)[3])) }, hex, a, USE.NAMES = FALSE)
lum <- function(hex) map_dbl(hex, ~ drop(c(0.299, 0.587, 0.114) %*% (col2rgb(.x) / 255)))
d <- d |> mutate(tw = 1, Stars = case_when(q < .001 ~ "***", q < .01 ~ "**", q < .05 ~ "*", p < .05 & !opt$bold_p ~ "\u2020", TRUE ~ ""))
if (sm %in% c("stars", "dot")) d <- d |> mutate(FillG = lightG[Grp], txtG = ifelse(p < .05, ink, ink2))
if (sm == "plain") d <- d |> mutate(FillG = "#f4f4f4", txtG = ifelse(p < .05, ink, ink2))
if (sm %in% c("stars", "plain")) d <- d |> mutate(Label = paste0(Label, Stars))
if (sm == "alpha") d <- d |> mutate(FillG = blend(colG[Grp], pmin(1, pmax(0.1, -log10(q) / 3))),
                                    txtG = ifelse(lum(FillG) < 0.62, "white", ifelse(p < .05, ink, ink2)))
if (sm == "size") d <- d |> mutate(FillG = ifelse(p < .05, colG[Grp], "#f2f2f2"), tw = ifelse(q < .05 | p >= .05, 1, 0.6),
                                   txtG = ifelse(p < .05, ifelse(lum(FillG) < 0.62, "white", ink), ink2))
if (sm == "border") d <- d |> mutate(FillG = ifelse(q < .05, colG[Grp], ifelse(p < .05, "#ffffff", "#f2f2f2")),
                                     txtG = ifelse(q < .05, ifelse(lum(FillG) < 0.62, "white", ink), ifelse(p < .05, ink, ink2)))
if (opt$bold_p && sm %in% c("fill", "size", "border")) {
  po <- d$p < .05 & d$q >= .05
  d$FillG[po] <- "#f2f2f2"; d$tw[po] <- 1; d$txtG[po] <- ink
}
d <- d |> mutate(Face = ifelse(if (opt$bold_p) p < .05 else Level == "strong", "bold", "plain"))
if (!is.null(opt$bold_rung)) {
  d <- d |> select(-any_of("eB")) |>
    left_join(lad |> filter(k == opt$bold_rung) |> transmute(Pair, Model, Metric, eB = excl0), by = c("Pair", "Model", "Metric")) |>
    mutate(Face = ifelse(eB, "bold", "plain"), txtG = ifelse(Level == "ns" & eB, ink, txtG))
}
if (opt$hide_ns) d <- d |> mutate(Label = ifelse(Level == "ns" & Face == "plain", "", Label))
pair_short <- c(AA_vs_WA = "AA\u2013WA", MA_vs_WA = "MA\u2013WA", AA_vs_MA = "AA\u2013MA")
met_lab <- c(CCC = "Agreement: \u0394CCC", r = "Agreement: \u0394r", MAE = "Error size: \u0394MAE", RMSE = "Error size: \u0394RMSE", Bias = "Level: \u0394bias")
if (opt$major == "metric") d <- d |> mutate(Facet = factor(met_lab[Metric], met_lab[names(gx)]), gxx = match(Pair, names(pair_short)))
leg_fill <- if (sm %in% c("stars", "dot")) lightG else colG
rings <- d |> filter(hb) |> select(Facet, gxx, y, all_of(names(hw))) |>
  pivot_longer(all_of(names(hw)), names_to = "adj", values_to = "on") |> filter(on) |>
  mutate(a = hw[adj], Adj = factor(adj_lab[adj], adj_lab))
hdr <- if (opt$drop_rmse) tibble(xm = c(1.5, 3.35, 4.7), lab = c("Agreement", "Error size", "Level"),
                                  x0 = c(0.55, 2.9, 4.25), x1 = c(2.45, 3.8, 5.15)) else
  tibble(xm = c(1.5, 3.85, 5.7), lab = c("Agreement", "Error size", "Level"),
         x0 = c(0.55, 2.9, 5.25), x1 = c(2.45, 4.8, 6.15))
if (!is.null(opt$hdr)) hdr <- opt$hdr
collab <- tibble(xx = gx, lab = gl[names(gx)], col = ifelse(names(gx) %in% c("r", "RMSE"), ink2, ink))
if (opt$major == "metric") {
  hdr <- hdr[0, ]
  collab <- tibble(xx = 1:3, lab = pair_short, col = ink)
}
fills <- unique(c(colG, lightG, "#f2f2f2", d$FillG))

p <- ggplot(d) +
  geom_tile(aes(gxx, y, fill = FillG, width = tw, height = tw), colour = "white", linewidth = 1.2) +
  (if (sm == "border") geom_tile(data = filter(d, q >= .05, p < .05, !opt$bold_p), aes(gxx, y, colour = I(colG[Grp])),
                                 fill = NA, width = 0.965, height = 0.965, linewidth = 3.2, show.legend = FALSE)) +
  (if (sm == "dot") geom_point(data = filter(d, p < .05, !opt$bold_p | q < .05), aes(gxx + 0.27, y + 0.27, shape = I(ifelse(q < .05, 16, 1))),
                               size = 2.6, stroke = 0.9, colour = ink, show.legend = FALSE)) +
  (if (is.null(opt$ring_cols))
     geom_rect(data = rings, aes(xmin = gxx - a, xmax = gxx + a, ymin = y - a, ymax = y + a, linetype = Adj, linewidth = Adj),
               fill = NA, colour = opt$ring_col, lineend = "round")
   else geom_rect(data = rings, aes(xmin = gxx - a, xmax = gxx + a, ymin = y - a, ymax = y + a, linetype = Adj, linewidth = Adj, colour = Adj),
                  fill = NA, lineend = "round")) +
  (if (!is.null(opt$ring_cols)) scale_colour_manual(values = setNames(opt$ring_cols, adj_lab), name = "Ring = still holds:", drop = FALSE)) +
  geom_text(aes(gxx, y + ifelse(opt$words & Metric == "Bias" & p < .05, 0.07, 0), label = Label, colour = I(txtG),
                fontface = Face, size = I(if (is.null(opt$bold_rung)) 3.2 else ifelse(Face == "bold", 3.5 * 1.15, 2.8))), show.legend = FALSE) +
  geom_text(data = filter(d, opt$words, Metric == "Bias", p < .05),
            aes(gxx, y - 0.11, label = ifelse(est < 0, "younger", "older"), colour = I(txtG)), size = 2.4, show.legend = FALSE) +
  geom_text(data = hdr, aes(xm, 7.02, label = lab), fontface = "bold", size = 3.6, colour = ink) +
  geom_segment(data = hdr, aes(x = x0, xend = x1, y = 6.88, yend = 6.88), colour = ink2, linewidth = 0.4) +
  geom_text(data = collab, aes(xx, 6.68, label = lab, colour = I(col)), size = 3.3, show.legend = FALSE) +
  scale_fill_manual(values = setNames(fills, fills), limits = fills, breaks = unname(leg_fill), labels = unname(lev[names(colG)]), name = NULL) +
  scale_linetype_manual(values = adj_lt, name = "Ring = still holds:", drop = FALSE) +
  scale_linewidth_manual(values = adj_lw, name = "Ring = still holds:", drop = FALSE) +
  (if (opt$stack) facet_wrap(~ Facet, ncol = 1) else facet_wrap(~ Facet, nrow = 1)) +
  (if (opt$stack) coord_fixed(clip = "off")) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0.08)) +
  scale_y_continuous(breaks = 1:6, labels = rev(row_order), expand = c(0, 0.05), limits = c(0.5, 7.15)) +
  labs(x = NULL, y = NULL,
       title = if (is.null(opt$title)) "Group differences by metric, and which adjustments each survives" else opt$title,
       subtitle = if (!is.null(opt$subtitle)) opt$subtitle else paste0("Fill: primary analysis (solid = BH-significant; pale = p < .05 uncorrected; grey = not significant). CCC, MAE and bias are primary; r and RMSE (grey labels) are secondary.",
                         "\nRings (outer to inner): the difference keeps a 95% CI excluding 0, in the same direction, under each alternative analysis. Four rings = holds under all. Drawn only where the primary CI excludes 0."),
       caption = if (!is.null(opt$caption)) opt$caption else "MAE, RMSE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner. CCC, r, RMSE: paired bootstrap (10,000); bias, MAE: cluster-robust regression.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "top", legend.box = "vertical",
        legend.spacing.y = unit(0.05, "lines"), legend.key.size = unit(1.1, "lines"),
        strip.text = element_text(face = "bold", colour = ink, size = 11.5, hjust = 0),
        axis.text.y = element_text(colour = ink, size = 13.5, face = "bold"),
        plot.title = element_text(face = "bold", colour = ink, size = 15),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0),
        panel.spacing.x = unit(2.6, "lines"), panel.spacing.y = unit(if (opt$stack) 1.6 else 0.5, "lines")) +
  (if (opt$stack) theme(plot.title.position = "plot", plot.caption.position = "plot", strip.clip = "off")) +
  guides(fill = if (sm == "plain") "none" else guide_legend(nrow = if (opt$stack) 2 else 1, order = 1, override.aes = list(colour = NA)),
         linetype = guide_legend(nrow = if (opt$stack) 3 else 1, order = 2, override.aes = list(fill = opt$ring_key_fill),
                                 keywidth = unit(2, "lines"), keyheight = unit(1.6, "lines")),
         linewidth = guide_legend(nrow = if (opt$stack) 3 else 1, order = 2, keywidth = unit(2, "lines"), keyheight = unit(1.6, "lines")),
         colour = guide_legend(nrow = if (opt$stack) 3 else 1, order = 2, keywidth = unit(2, "lines"), keyheight = unit(1.6, "lines"),
                               override.aes = list(fill = opt$ring_key_fill)))
# Vertical dividers between the three comparisons, centred in the gaps between panels,
# running from the top of the comparison titles to the bottom of the cells.
g <- ggplotGrob(p)
pan <- g$layout[grepl("^panel", g$layout$name), ]
strp <- g$layout[grepl("^strip-t", g$layout$name), ]
gap_cols <- sort(unique(pan$l))[-1] - 1
# The left panel carries ~0.26 in of empty x-range past its last cell, so the gap column alone sits
# right of the visual whitespace; shift left to centre between the last and first cells (measured on the PNG).
dx <- grid::unit(0.5, "npc") - grid::unit(opt$div_off, "inches")
if (!opt$stack) for (cc in gap_cols)
  g <- gtable::gtable_add_grob(g, grid::segmentsGrob(x0 = dx, x1 = dx, y0 = 0, y1 = 1,
                                 gp = grid::gpar(col = "#8c8c8c", lwd = 2.8, lineend = "butt")),
                               t = min(strp$t), b = max(pan$b), l = cc, name = paste0("divider-", cc), clip = "off")
p <- g
ggsave(paste0(opt$out, ".png"), p, width = if (!is.null(opt$width)) opt$width else if (opt$drop_rmse) 14 else 16, height = if (!is.null(opt$height)) opt$height else 8.4, dpi = 200, bg = "white")
cat("Cells: strong", sum(d$Level == "strong"), "| light", sum(d$Level == "light"), "| ns", sum(d$Level == "ns"),
    "| ringed (fill CI excl 0)", sum(d$hb), "| all rings", sum(d$hb & Reduce(`&`, d[names(hw)])), "\n")
if (opt$pdf) ggsave(paste0(opt$out, ".pdf"), p, width = if (!is.null(opt$width)) opt$width else if (opt$drop_rmse) 14 else 16, height = if (!is.null(opt$height)) opt$height else 8.4, device = cairo_pdf)
