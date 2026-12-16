# =============================================================================
# Figure gallery (Dec 11): every metric x figure type, numbered G01..., for
# choosing among. Reads results_simplified/; writes plots_simplified/gallery/
# plus gallery/index.html (contact sheet, images embedded).
# r and RMSE for every spec, and each group's own value for all five metrics, come
# from 09_allspec_boot.R (allspec_metrics_boot.csv). CCC/bias/MAE inference stays
# with the original tables (bootstrap CCC; cluster-robust bias/MAE).
# Fading follows 13: Primary by BH q < .05; every other spec by 95% CI excluding 0.
# =============================================================================
src <- readLines("scripts/figures/15_figS_supplement.R")
eval(parse(text = src[10:42]))                    # labels, palette, theme_rev, model_order
library(patchwork); library(base64enc)
out <- "plots_simplified/gallery"; dir.create(out, showWarnings = FALSE)
unlink(list.files(out, full.names = TRUE))
cat_log <- list()
gsave <- function(p, id, desc, w, h) {
  f <- sprintf("%s.png", id)
  ggsave(file.path(out, f), p, width = w, height = h, dpi = 150, bg = "white")
  cat_log[[length(cat_log) + 1]] <<- data.frame(id = id, desc = desc, file = f)
}

spec_short <- c(P_primary = "Primary", CB_combat = "ComBat", E_edu_cog = "+ Education & diagnosis",
                V1_vida1_uncorrected = "Vida1 only (uncorrected)", CU_only = "Cognitively unimpaired",
                HW_health_wmh = "+ Health & WMH", AGE_50_64 = "Age 50-64", AGE_65plus = "Age 65+",
                SEX_female = "Women", SEX_male = "Men", M_logit01 = "Caliper 0.1", M_mahal = "Mahalanobis + exact sex",
                M_full = "Full matching")
spec_heat <- c(P_primary = "Primary", CB_combat = "ComBat", E_edu_cog = "+ Education\n+ diagnosis",
               CU_only = "Cognitively\nunimpaired", HW_health_wmh = "+ Health\n+ WMH",
               AGE_50_64 = "Age\n50-64", AGE_65plus = "Age\n65+", SEX_female = "Women", SEX_male = "Men",
               V1_vida1_uncorrected = "Vida1 only\n(uncorrected)", M_logit01 = "Caliper\n0.1",
               M_mahal = "Mahalanobis\n+ exact sex", M_full = "Full\nmatching")
sets <- list(
  main     = list(specs = c("P_primary", "CB_combat", "E_edu_cog"), lab = "Primary vs ComBat vs + education & diagnosis"),
  scanner  = list(specs = c("P_primary", "CB_combat", "V1_vida1_uncorrected"), lab = "Scanner handling: offset vs ComBat vs Vida1 only"),
  clinical = list(specs = c("P_primary", "CU_only", "HW_health_wmh"), lab = "Clinical: cognitively unimpaired, + health & WMH"),
  age      = list(specs = c("P_primary", "AGE_50_64", "AGE_65plus"), lab = "Age strata"),
  sex      = list(specs = c("P_primary", "SEX_female", "SEX_male"), lab = "Sex strata"),
  matching = list(specs = c("P_primary", "M_logit01", "M_mahal", "M_full"), lab = "Matching algorithm"))
ser_cols <- c("#257de0", "#f47230", "#00b894", "#f2a600"); ser_shp <- c(16, 17, 15, 18)   # slot 1 = Primary always
grp_cols <- c(White = "#257de0", `Mexican American` = "#f47230", `African American` = "#00b894")
grp_shp  <- c(White = 16, `Mexican American` = 17, `African American` = 15)
red <- "#ec4647"; mid <- "#efefef"; blue <- "#257de0"
heat_theme <- theme_rev + theme(panel.grid = element_blank(), axis.text.x = element_text(lineheight = 0.9),
                                legend.position = "right", legend.title = element_text(colour = ink2))

# ---- tidy long table: Spec, Pair, Model, Metric, est, lo, hi, p, q -----------------
ccc <- bind_rows(R("primary_ccc.csv"), R("supplement_ccc.csv"), R("combat_ccc.csv")) |>
  transmute(Spec, Pair, Model, Metric = "CCC", est = delta_CCC, lo = ci_lo, hi = ci_hi, p, q = p_adj)
reg <- bind_rows(R("primary_reg.csv"), R("supplement_reg.csv"), R("combat_reg.csv")) |>
  transmute(Spec, Pair, Model, Metric, est = estimate, lo = conf.low, hi = conf.high, p = p.value, q = p_adj)
boot <- R("allspec_metrics_boot.csv")
rr  <- boot |> filter(Metric %in% c("r", "RMSE")) |>
  transmute(Spec, Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi, p, q = p_adj)
mrob <- R("matching_robustness_metrics.csv") |> filter(Spec != "M_logit02") |>
  transmute(Spec, Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi, p, q = p_adj)
all <- bind_rows(ccc, reg, rr, mrob) |>
  mutate(Sig = ifelse(Spec == "P_primary", q < .05, lo > 0 | hi < 0),
         Model = factor(Model, model_order, lab_model[model_order]),
         Pair = factor(Pair, names(lab_pair), lab_pair))
met <- list(
  CCC  = list(x = "ΔCCC (focal minus comparison; negative = less concordant in focal)", fmt = "%+.2f", worse_high = FALSE, name = "ΔCCC"),
  Bias = list(x = "Δ signed error, years (negative = underestimated more in focal)", fmt = "%+.1f", worse_high = FALSE, name = "Δ bias (yr)"),
  MAE  = list(x = "Δ MAE, years (positive = larger error in focal)", fmt = "%+.1f", worse_high = TRUE, name = "Δ MAE (yr)"),
  r    = list(x = "Δ Pearson r (negative = weaker tracking in focal)", fmt = "%+.2f", worse_high = FALSE, name = "Δr"),
  RMSE = list(x = "Δ RMSE, years (positive = larger error in focal)", fmt = "%+.1f", worse_high = TRUE, name = "Δ RMSE (yr)"))
met_title <- c(CCC = "Concordance (CCC)", Bias = "Signed error (bias)", MAE = "Absolute error (MAE)",
               r = "Pearson r", RMSE = "RMSE")

forest_g <- function(m, specs, title) {
  d <- all |> filter(Metric == m, Spec %in% specs) |>
    mutate(Version = factor(spec_short[Spec], spec_short[specs]))
  ggplot(d, aes(est, Model, colour = Version, shape = Version)) +
    geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.6, orientation = "y",
                  position = position_dodge(width = 0.6)) +
    geom_point(aes(alpha = Sig), size = 2.4, position = position_dodge(width = 0.6)) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.4), guide = "none") +
    scale_colour_manual(values = setNames(ser_cols[seq_along(specs)], spec_short[specs])) +
    scale_shape_manual(values = setNames(ser_shp[seq_along(specs)], spec_short[specs])) +
    facet_wrap(~ Pair, nrow = 1) +
    labs(x = met[[m]]$x, y = NULL, title = title,
         subtitle = "Matched pairs, 95% CIs. Faded: Primary q >= .05 (BH); other rows CI includes 0.") +
    theme_rev + theme(panel.spacing.x = unit(1.4, "lines"))
}
heat_g <- function(m, pairs, title) {
  d <- all |> filter(Metric == m, Pair %in% lab_pair[pairs], Spec %in% names(spec_heat)) |>
    mutate(Spec = factor(spec_heat[Spec], spec_heat), lab = sprintf(met[[m]]$fmt, est))
  lim <- max(abs(d$est))
  lo_c <- if (met[[m]]$worse_high) blue else red; hi_c <- if (met[[m]]$worse_high) red else blue
  ggplot(d, aes(Spec, Model, fill = est)) +
    geom_tile(colour = "white", linewidth = 1.5) +
    geom_tile(data = filter(d, Sig), fill = NA, colour = ink, linewidth = 0.8, width = 0.9, height = 0.86) +
    geom_text(aes(label = lab, fontface = ifelse(Sig, "bold", "plain")), size = 2.8, colour = ink) +
    scale_fill_gradient2(low = lo_c, mid = mid, high = hi_c, midpoint = 0, limits = c(-lim, lim), name = met[[m]]$name) +
    facet_wrap(~ Pair, ncol = 1) +
    labs(x = NULL, y = NULL, title = title,
         subtitle = "Focal minus comparison. Red = worse for focal group (bias: underestimated more).\nOutlined: Primary q < .05 (BH); others 95% CI excludes 0.") +
    heat_theme
}

n <- 0; nid <- function() { n <<- n + 1; sprintf("G%02d", n) }

# ---- A. Forests: metric x spec set (all five metrics x 5 sets) ----------------------
for (m in names(met)) for (s in names(sets)) {
  id <- nid(); t <- paste0(met_title[m], ": ", sets[[s]]$lab)
  gsave(forest_g(m, sets[[s]]$specs, t), id, paste("Forest |", t), 11, 4.8)
}
# ---- C. Forest: all five metrics, Primary only (one panel per metric) ---------------
pl <- lapply(names(met), function(m) {
  d <- all |> filter(Metric == m, Spec == "P_primary")
  ggplot(d, aes(est, Model, colour = Pair, shape = Pair)) +
    geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.6, orientation = "y", position = position_dodge(width = 0.6)) +
    geom_point(aes(alpha = Sig), size = 2.2, position = position_dodge(width = 0.6)) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.4), guide = "none") +
    scale_colour_manual(values = setNames(ser_cols[1:3], lab_pair)) + scale_shape_manual(values = setNames(ser_shp[1:3], lab_pair)) +
    labs(x = met[[m]]$name, y = NULL, title = met_title[m]) + theme_rev +
    theme(plot.title = element_text(size = 10))
})
id <- nid()
gsave(wrap_plots(pl, nrow = 1, guides = "collect") & theme(legend.position = "top"), id,
      "Forest | All five metrics, Primary, pairs as series", 15, 4.6)

# ---- D. Heatmaps: metric x (all pairs | AA-WA only) ---------------------------------
for (m in names(met)) {
  id <- nid(); gsave(heat_g(m, names(lab_pair), paste0(met_title[m], " across every specification, all pairs")),
                     id, paste("Heatmap |", met_title[m], "| all specs x all pairs"), 12, 10)
  id <- nid(); gsave(heat_g(m, "AA_vs_WA", paste0(met_title[m], ": African American vs White, every specification")),
                     id, paste("Heatmap |", met_title[m], "| all specs, AA vs WA only"), 12, 4.2)
}
# ---- E. Heatmap: all metrics, one per spec (algorithm x metric, |z| shading) -------
z_of <- function(est, lo, hi) est / ((hi - lo) / (2 * 1.96))
for (sp in names(spec_short)) {
ov <- all |> filter(Spec == sp) |>
  mutate(absz = pmin(abs(z_of(est, lo, hi)), 8), lab = ifelse(Metric %in% c("CCC", "r"), sprintf("%+.2f", est), sprintf("%+.1f", est)),
         Metric = factor(Metric, c("CCC", "r", "Bias", "MAE", "RMSE"), c("ΔCCC", "Δr", "ΔBias\n(yr)", "ΔMAE\n(yr)", "ΔRMSE\n(yr)")))
id <- nid()
gsave(ggplot(ov, aes(Metric, Model, fill = absz)) +
        geom_tile(colour = "white", linewidth = 1.5) +
        geom_tile(data = filter(ov, Sig), fill = NA, colour = ink, linewidth = 0.8, width = 0.9, height = 0.86) +
        geom_text(aes(label = lab, fontface = ifelse(Sig, "bold", "plain")), size = 3, colour = ink) +
        scale_fill_gradient(low = "#f4f4f4", high = "#7fb3ef", limits = c(0, 8), name = "|z|") +
        facet_wrap(~ Pair, nrow = 1) +
        labs(x = NULL, y = NULL, title = paste0("Every metric: ", spec_short[sp]),
             subtitle = paste("Shade: |z|; text: signed difference. Outlined:",
                              if (sp == "P_primary") "q < .05 (BH within each metric family)." else "95% CI excludes 0.")) + heat_theme,
      id, paste0("Heatmap | All five metrics, ", spec_short[sp], " (|z| shading)"), 12, 4.6)
}

# ---- F. Per-group values (not differences) ------------------------------------------
grp_of <- c(AA_vs_WA = "African American|White", MA_vs_WA = "Mexican American|White", AA_vs_MA = "African American|Mexican American")
per_group <- function(d, val_f, val_c, xlab, title, sub = "Primary analysis, matched pairs. Each line joins the two matched groups.") {
  d |> mutate(foc = sub("\\|.*", "", grp_of[Pair]), cmp = sub(".*\\|", "", grp_of[Pair])) |>
    transmute(Pair = factor(Pair, names(lab_pair), lab_pair), Model = factor(Model, model_order, lab_model[model_order]),
              f = .data[[val_f]], c = .data[[val_c]], foc, cmp) |>
    pivot_longer(c(f, c), values_to = "v") |>
    mutate(Group = factor(ifelse(name == "f", foc, cmp), names(grp_cols))) |>
    ggplot(aes(v, Model)) +
    geom_line(aes(group = Model), colour = "#cfcfcf", linewidth = 1.2) +
    geom_point(aes(colour = Group, shape = Group), size = 2.8) +
    scale_colour_manual(values = grp_cols) + scale_shape_manual(values = grp_shp) +
    facet_wrap(~ Pair, nrow = 1) +
    labs(x = xlab, y = NULL, title = title, subtitle = sub) +
    theme_rev + theme(panel.spacing.x = unit(1.4, "lines"))
}
val_lab <- c(CCC = "CCC with chronological age", r = "Pearson r with chronological age",
             Bias = "Mean signed error, years (brain age minus age)", MAE = "Mean absolute error, years", RMSE = "RMSE, years")
for (sp in c("P_primary", "CB_combat")) for (m in names(met)) {
  id <- nid()
  gsave(per_group(filter(boot, Spec == sp, Metric == m), "Value_focal", "Value_comparison", val_lab[m],
                  paste0(met_title[m], " in each group (values, not differences): ", spec_short[sp]),
                  sub = "Matched pairs. Each line joins the two matched groups."),
        id, paste0("Dumbbell | ", met_title[m], " per group, ", spec_short[sp]), 11, 4.4)
}
# per-group values across every spec, one figure per metric (rows = algorithm, cols = spec)
for (m in names(met)) {
  d <- boot |> filter(Metric == m) |>
    mutate(foc = sub("\\|.*", "", grp_of[Pair]), cmp = sub(".*\\|", "", grp_of[Pair])) |>
    transmute(Spec = factor(spec_short[Spec], spec_short), Pair = factor(Pair, names(lab_pair), lab_pair),
              Model = factor(Model, model_order, lab_model[model_order]), f = Value_focal, c = Value_comparison, foc, cmp) |>
    pivot_longer(c(f, c), values_to = "v") |> mutate(Group = factor(ifelse(name == "f", foc, cmp), names(grp_cols)))
  id <- nid()
  gsave(ggplot(d, aes(v, Model)) + geom_line(aes(group = Model), colour = "#cfcfcf", linewidth = 1) +
          geom_point(aes(colour = Group, shape = Group), size = 1.8) +
          scale_colour_manual(values = grp_cols) + scale_shape_manual(values = grp_shp) +
          facet_grid(Pair ~ Spec, labeller = label_wrap_gen(14)) +
          labs(x = val_lab[m], y = NULL, title = paste0(met_title[m], " in each group, every specification"),
               subtitle = "Matched pairs. Each line joins the two matched groups.") +
          scale_x_continuous(n.breaks = 3) +
          theme_rev + theme(strip.text = element_text(size = 8), axis.text.x = element_text(size = 6.5),
                            panel.spacing.x = unit(1.1, "lines")),
        id, paste0("Dumbbell grid | ", met_title[m], " per group, every spec x pair"), 18, 8)
}

# ---- G. Matched sample sizes ---------------------------------------------------------
ms <- bind_rows(R("matched_samples.csv"), R("combat_sizes.csv")) |> distinct(Spec, Pair, .keep_all = TRUE) |>
  filter(Spec %in% names(spec_heat)) |>
  mutate(Spec = factor(spec_heat[Spec], spec_heat), Pair = factor(Pair, rev(names(lab_pair)), rev(lab_pair)),
         lab = sprintf("%d / %d\n%.0f%%", Focal_matched, Focal_N, Focal_pct_retained))
id <- nid()
gsave(ggplot(ms, aes(Spec, Pair, fill = Focal_pct_retained)) + geom_tile(colour = "white", linewidth = 1.5) +
        geom_text(aes(label = lab), size = 2.8, colour = ink, lineheight = 0.9) +
        scale_fill_gradient(low = "#f4f4f4", high = "#7fb3ef", limits = c(0, 100), name = "% focal\nretained") +
        labs(x = NULL, y = NULL, title = "Matched sample size in every specification") + heat_theme,
      id, "Heatmap | Matched sample size, every spec x pair", 12, 3.6)
id <- nid()
gsave(ggplot(ms, aes(Spec, Max_abs_SMD, fill = Pair)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
        geom_hline(yintercept = 0.1, colour = ink2, linetype = "dashed") +
        scale_fill_manual(values = setNames(rev(ser_cols), levels(ms$Pair))) + guides(fill = guide_legend(reverse = TRUE)) +
        labs(x = NULL, y = "Max |SMD| after matching", title = "Covariate balance after matching",
             subtitle = "Dashed line: .10, a common balance threshold.") + theme_rev +
        theme(panel.grid.major.y = element_line(colour = "#ececec", linewidth = 0.3), panel.grid.major.x = element_blank()),
      id, "Bars | Max |SMD| balance, every spec x pair", 12, 4.2)

# ---- contact sheet -------------------------------------------------------------------
log <- bind_rows(cat_log); write_csv(log, file.path(out, "gallery_index.csv"))
cards <- vapply(seq_len(nrow(log)), function(i) sprintf(
  '<figure id="%s"><figcaption><b>%s</b> %s</figcaption><img loading="lazy" src="data:image/png;base64,%s" alt="%s"></figure>',
  log$id[i], log$id[i], log$desc[i], base64encode(file.path(out, log$file[i])), log$desc[i]), "")
toc <- paste(sprintf('<li><a href="#%s">%s</a> %s</li>', log$id, log$id, log$desc), collapse = "\n")
html <- paste0('<!DOCTYPE html><html><head><meta charset="utf-8"><title>Brain-age figure gallery</title><style>',
  'body{font-family:-apple-system,Helvetica,Arial,sans-serif;margin:24px;color:#191919;max-width:1300px}',
  'h1{font-size:22px}ol{columns:2;font-size:13px;line-height:1.5}figure{margin:28px 0;border-top:1px solid #ddd;padding-top:12px}',
  'figcaption{font-size:14px;margin-bottom:8px}img{max-width:100%;height:auto}a{color:#257de0}</style></head><body>',
  '<h1>Brain-age figure gallery (', nrow(log), ' figures)</h1>',
  '<p>Every metric × figure type. Pick by ID (e.g. "keep G03, G17"). Outlines/fading: Primary by BH q &lt; .05; every other spec by 95% CI excluding 0.</p><ol>',
  toc, '</ol>', paste(cards, collapse = "\n"), '</body></html>')
writeLines(html, file.path(out, "index.html"))
cat(nrow(log), "figures. Done.\n")
