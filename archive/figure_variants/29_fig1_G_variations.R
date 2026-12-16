# =============================================================================
# Ten variations on the adopted Fig. 1 (design G, 13_fig2_all_metrics.R), Dec 14, for choosing.
# Same data and rules as 25: fill from the primary analysis (BH q within metric), rings from
# adjustment_ladder.csv (CI excludes 0, same sign as primary; drawn only where the primary CI excludes 0).
# Output: plots_simplified/variants/G_variations/fig1_G{01..10}_*.png
# =============================================================================
suppressMessages(library(tidyverse))
R <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
out <- "plots_simplified/variants/G_variations"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
lab_model <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
               Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
row_order <- c("brainageR", "USC", "DeepBrainNet", "Pyment", "ENIGMA", "XGBoost")
ink <- "#191919"; ink2 <- "#666666"; nsfill <- "#f2f2f2"

# ---- data (identical to 25) ------------------------------------------------------
d0 <- bind_rows(
  R("primary_ccc.csv") |> transmute(Pair, Model, Metric = "CCC", est = delta_CCC, p, q = p_adj),
  R("primary_reg.csv") |> transmute(Pair, Model, Metric, est = estimate, p = p.value, q = p_adj),
  R("primary_r_rmse.csv") |> transmute(Pair, Model, Metric, est = Difference, p, q = p_adj)) |>
  mutate(Grp = case_when(Metric == "Bias" ~ "Level",
                         Metric %in% c("CCC", "r") & est < 0 ~ "Worse",
                         Metric %in% c("MAE", "RMSE") & est > 0 ~ "Worse", TRUE ~ "Better"),
         MGrp = case_when(Metric %in% c("CCC", "r") ~ "Agreement", Metric %in% c("MAE", "RMSE") ~ "Error size", TRUE ~ "Level"),
         Level = case_when(q < .05 ~ "strong", p < .05 ~ "light", TRUE ~ "ns"),
         Label = ifelse(Metric %in% c("CCC", "r"), sprintf("%+.2f", est), sprintf("%+.1f", est)),
         Label = sub("^[+-]0\\.00$", "0.00", Label))
lad <- R("adjustment_ladder.csv") |> mutate(k = as.integer(sub("R", "", Rung)))
lad <- lad |> left_join(lad |> filter(k == 2) |> transmute(Pair, Model, Metric, s2 = sign(Difference)),
                        by = c("Pair", "Model", "Metric")) |> mutate(holds = excl0 & sign(Difference) == s2)
d0 <- d0 |> inner_join(lad |> select(Pair, Model, Metric, k, holds) |>
                         pivot_wider(names_from = k, values_from = holds, names_prefix = "h"),
                       by = c("Pair", "Model", "Metric")) |>
  mutate(Model = lab_model[Model], PairF = factor(lab_pair[Pair], lab_pair))
stopifnot(nrow(d0) == 90)

adj_lab <- c(h1 = "Without scanner correction", h3 = "+ Education and diagnosis",
             h4 = "+ Health and WMH", h5 = "Cognitively unimpaired only")
gl <- c(CCC = "ΔCCC", r = "Δr", MAE = "ΔMAE", RMSE = "ΔRMSE", Bias = "Δbias")
lum <- function(h) { m <- col2rgb(h) / 255; drop(c(0.299, 0.587, 0.114) %*% m) }
mix <- function(h, t) { a <- col2rgb(h); b <- col2rgb(nsfill); rgb(t(a * t + b * (1 - t)), maxColorValue = 255) }

# ---- defaults (= adopted G) ------------------------------------------------------
G <- list(
  cols = c(Worse = "#e5484d", Better = "#2f7fdc", Level = "#7d5ac6"),
  lights = c(Worse = "#f6c4c5", Better = "#c4daf5", Level = "#dcd2f0"),
  leg = c(Worse = "Worse in first group", Better = "Better in first group", Level = "Level shift (sign = direction)"),
  fill_mode = "sig",                       # sig | magnitude | group
  ring_lt = c("solid", "52", "12", "solid"), ring_lw = c(1.3, 0.65, 0.85, 0.4),
  ring_col = rep(ink, 4), ring_on_dark = NULL, # colour override for rings on strong fills
  hw = c(0.45, 0.375, 0.30, 0.225), shape = "square",
  metrics = c("CCC", "r", "MAE", "RMSE", "Bias"), muted_secondary = FALSE,
  layout = "wide", txt_size = 3.2, w = 16, h = 8.4,
  title = "Group differences by metric, and which adjustments each survives", note = NULL)

# Position cells; metric groups separated by gaps
pos_metrics <- function(m) {
  grp <- c(CCC = "Agreement", r = "Agreement", MAE = "Error size", RMSE = "Error size", Bias = "Level")[m]
  x <- numeric(length(m)); cur <- 1
  for (i in seq_along(m)) { if (i > 1) cur <- cur + ifelse(grp[i] != grp[i - 1], 1.35, 1); x[i] <- cur }
  setNames(x, m)
}
ring_path <- function(cx, cy, a, shape) {
  if (shape == "circle") { t <- seq(0, 2 * pi, length.out = 73); tibble(px = cx + a * cos(t), py = cy + a * sin(t)) }
  else tibble(px = cx + a * c(-1, 1, 1, -1, -1), py = cy + a * c(1, 1, -1, -1, 1))
}

make_fig <- function(o, file) {
  o <- modifyList(G, o)
  d <- d0 |> filter(Metric %in% o$metrics)
  mx <- pos_metrics(o$metrics)
  # fill
  d <- d |> group_by(Metric) |> mutate(mag = abs(est) / max(abs(est))) |> ungroup() |>
    mutate(key = if (o$fill_mode == "group") MGrp else Grp,
           Fill = case_when(
             o$fill_mode == "magnitude" ~ ifelse(p < .05, map2_chr(o$cols[key], 0.25 + 0.75 * mag, mix), nsfill),
             Level == "strong" ~ o$cols[key], Level == "light" ~ o$lights[key], TRUE ~ nsfill),
             Fill = ifelse(o$muted_secondary & Metric %in% c("r", "RMSE"), ifelse(Level == "ns", nsfill, o$lights[key]), Fill),
             txt = ifelse(map_dbl(Fill, lum) < 0.6, "white", ifelse(Level == "ns", ink2, ink)),
             face = ifelse(Level == "strong", "bold", "plain"))
  # coordinates
  if (o$layout == "transpose") {
    d <- d |> mutate(cx = match(Model, row_order), cy = max(mx) + 1 - mx[Metric], Facet = PairF)
  } else {
    d <- d |> mutate(cx = mx[Metric], cy = 7 - match(Model, row_order), Facet = PairF)
  }
  sec <- d$Metric %in% c("r", "RMSE") & o$muted_secondary
  d$half <- ifelse(sec, 0.36, 0.5)
  # rings
  hw <- setNames(o$hw, names(adj_lab))
  rg <- d |> filter(h2) |> select(Facet, cx, cy, half, Fill, all_of(names(hw))) |>
    pivot_longer(all_of(names(hw)), names_to = "adj", values_to = "on") |> filter(on) |>
    mutate(a = hw[adj] * half / 0.5, Adj = factor(adj_lab[adj], adj_lab), id = row_number(),
           dark = map_dbl(Fill, lum) < 0.6)
  rp <- rg |> mutate(path = pmap(list(cx, cy, a), ring_path, shape = o$shape)) |> unnest(path)
  if (!is.null(o$ring_on_dark)) rp <- rp |> mutate(rc = ifelse(dark, o$ring_on_dark, ink)) else
    rp <- rp |> mutate(rc = setNames(o$ring_col, adj_lab)[as.character(Adj)])
  # cells
  cells <- if (o$shape == "circle") {
    d |> mutate(id = row_number(), path = pmap(list(cx, cy, half * 0.96), ring_path, shape = "circle")) |> unnest(path)
  } else d
  p <- ggplot()
  p <- if (o$shape == "circle") p + geom_polygon(data = cells, aes(px, py, group = id, fill = Fill), colour = NA) else
    p + geom_tile(data = d, aes(cx, cy, fill = Fill, width = 2 * half, height = 2 * half), colour = "white", linewidth = 1.2)
  p <- p + geom_path(data = rp, aes(px, py, group = id, linetype = Adj, linewidth = Adj, colour = I(rc)), lineend = "round") +
    geom_text(data = filter(d, half == 0.5), aes(cx, cy, label = Label, colour = I(txt), fontface = face), size = o$txt_size) +
    geom_text(data = filter(d, half < 0.5), aes(cx, cy, label = Label, colour = I(txt), fontface = face), size = o$txt_size * 0.78)
  # headers
  if (o$layout == "transpose") {
    p <- p + scale_x_continuous(breaks = 1:6, labels = row_order, position = "top", expand = c(0, 0.08)) +
      scale_y_continuous(breaks = max(mx) + 1 - mx, labels = paste0(c(CCC = "Agreement  ", r = "Agreement  ", MAE = "Error size  ",
                                                             RMSE = "Error size  ", Bias = "Level  ")[o$metrics], gl[o$metrics]),
                         expand = c(0, 0.08))
  } else {
    gr <- tibble(m = o$metrics, x = mx, g = c(CCC = "Agreement", r = "Agreement", MAE = "Error size", RMSE = "Error size", Bias = "Level")[m]) |>
      group_by(g) |> summarise(x0 = min(x) - 0.45, x1 = max(x) + 0.45, xm = mean(x))
    p <- p + geom_text(data = gr, aes(xm, 7.02, label = g), fontface = "bold", size = 3.6, colour = ink) +
      geom_segment(data = gr, aes(x = x0, xend = x1, y = 6.88, yend = 6.88), colour = ink2, linewidth = 0.4) +
      geom_text(data = tibble(m = o$metrics, x = mx), aes(x, 6.68, label = gl[m],
                colour = I(ifelse(m %in% c("r", "RMSE"), ink2, ink))), size = 3.3) +
      scale_x_continuous(breaks = NULL, expand = c(0, 0.08)) +
      scale_y_continuous(breaks = 1:6, labels = rev(row_order), expand = c(0, 0.05), limits = c(0.5, 7.15))
  }
  fills <- unique(c(d$Fill, o$cols, o$lights, nsfill))
  legk <- if (o$fill_mode == "group") c(Agreement = "Agreement (CCC, r)", `Error size` = "Error size (MAE, RMSE)", Level = "Level (bias)") else o$leg
  p <- p + scale_fill_manual(values = setNames(fills, fills), breaks = unname(o$cols[names(legk)]), labels = unname(legk), name = NULL) +
    scale_linetype_manual(values = setNames(o$ring_lt, adj_lab), name = "Ring = still holds:", drop = FALSE) +
    scale_linewidth_manual(values = setNames(o$ring_lw, adj_lab), name = "Ring = still holds:", drop = FALSE) +
    coord_cartesian(clip = "off")
  p <- p + if (o$layout == "tall") facet_wrap(~ Facet, ncol = 1) else
    if (o$layout == "transpose") facet_wrap(~ Facet, ncol = 1) else facet_wrap(~ Facet, nrow = 1)
  sub <- paste0("Fill: primary analysis (", if (o$fill_mode == "magnitude") "depth = size of the difference, coloured if p < .05; bold = BH-significant" else
                  "solid = BH-significant; pale = p < .05 uncorrected; grey = not significant",
                "). CCC, MAE and bias are primary; r and RMSE are secondary.",
                "\nRings (outer to inner): the difference keeps a 95% CI excluding 0, same direction, under each alternative analysis. Drawn only where the primary CI excludes 0.",
                if (!is.null(o$note)) paste0("\n", o$note) else "")
  if (o$w < 12) sub <- paste(map_chr(strsplit(sub, "\n")[[1]], ~ str_wrap(.x, width = round(o$w * 11))), collapse = "\n")
  p <- p + labs(x = NULL, y = NULL, title = o$title, subtitle = sub,
                caption = "MAE, RMSE, bias in years. Primary analysis: matched 1:1 on age, sex and scan quality; brain age corrected for scanner.") +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "top", legend.box = "vertical",
          legend.spacing.y = unit(0.05, "lines"), legend.key.size = unit(1.1, "lines"),
          strip.text = element_text(face = "bold", colour = ink, size = 11.5, hjust = 0),
          axis.text = element_text(colour = ink, size = 10.5),
          plot.title = element_text(face = "bold", colour = ink, size = 15),
          plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0),
          panel.spacing = unit(1.4, "lines")) +
    guides(fill = guide_legend(nrow = ifelse(o$w < 12, 2, 1), order = 1, override.aes = list(colour = NA)),
           linetype = guide_legend(nrow = ifelse(o$w < 12, 2, 1), order = 2, keywidth = unit(2, "lines"), keyheight = unit(1.4, "lines")),
           linewidth = guide_legend(nrow = ifelse(o$w < 12, 2, 1), order = 2))
  if (o$layout != "transpose" && o$shape == "circle") p <- p + coord_fixed(clip = "off", ylim = c(0.5, 7.15))
  ggsave(file.path(out, paste0(file, ".png")), p, width = o$w, height = o$h, dpi = 170, bg = "white")
  invisible(p)
}

# ---- the ten ------------------------------------------------------------------------
make_fig(list(cols = c(Worse = "#c0504d", Better = "#4f7fb8", Level = "#8a7aa8"),
              lights = c(Worse = "#ecc9c8", Better = "#cbd8ea", Level = "#dcd6e6"),
              title = "G01 · Muted palette (softer red, blue and lilac)"), "fig1_G01_muted")
make_fig(list(fill_mode = "group",
              cols = c(Agreement = "#2f6fbf", `Error size` = "#178f8a", Level = "#6f55b8"),
              lights = c(Agreement = "#c6d8ef", `Error size` = "#bfe3e1", Level = "#d8d0ee"),
              title = "G02 · Colour by metric group (hue = what the metric measures; sign gives direction)",
              note = "Here colour does not show better/worse: negative CCC/r and positive MAE/RMSE mean worse in the first group."), "fig1_G02_group_colour")
make_fig(list(cols = c(Worse = "#e5484d", Better = "#2f7fdc", Level = "#7d5ac6"),
              ring_on_dark = "white", title = "G03 · White rings on solid cells (lighter look)"), "fig1_G03_white_rings")
make_fig(list(ring_col = c(ink, "#3a3a3a", "#5c5c5c", "#7d7d7d"), ring_lt = c("solid", "solid", "solid", "solid"),
              ring_lw = c(1.4, 1.0, 0.7, 0.45),
              title = "G04 · Rings by weight only (thick = scanner check, thinnest = unimpaired only)"), "fig1_G04_ring_weights")
make_fig(list(shape = "circle", hw = c(0.45, 0.385, 0.32, 0.255), txt_size = 3.0, w = 16, h = 8.4,
              title = "G05 · Circles with concentric rings"), "fig1_G05_circles")
make_fig(list(metrics = c("CCC", "MAE", "Bias"), w = 13, h = 8.4, txt_size = 3.6,
              title = "G06 · Primary metrics only (CCC, MAE, bias); r and RMSE move to the supplement"), "fig1_G06_primary_only")
make_fig(list(muted_secondary = TRUE,
              title = "G07 · Secondary metrics shown smaller and paler"), "fig1_G07_muted_secondary")
make_fig(list(fill_mode = "magnitude",
              title = "G08 · Fill depth = size of the difference (within each metric)",
              note = "Red = worse in first group, blue = better, purple = bias (sign gives direction); deeper = larger difference relative to the largest for that metric."), "fig1_G08_magnitude")
make_fig(list(layout = "tall", w = 8.5, h = 17,
              title = "G09 · Comparisons stacked (portrait)"), "fig1_G09_stacked")
make_fig(list(layout = "transpose", w = 8, h = 17, txt_size = 3.1,
              title = "G10 · Transposed: algorithms across, metrics down"), "fig1_G10_transposed")
cat("done\n")
