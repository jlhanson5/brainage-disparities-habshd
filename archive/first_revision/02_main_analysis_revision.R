# =============================================================================
# Brain Age Analysis - Racial/Ethnic Disparities in Prediction Error
# CORE / PRIMARY ANALYSIS (IPW-led)
# =============================================================================
# Scope (three results, one comparability strategy):
#   Comparability : IPW (multigroup, ATE) only
#   Outcomes      : Signed bias, MAE, Concordance (CCC)
#   Inference     : between-group regression (Bias, MAE); bootstrap (CCC)
#
# Sections:
#   0.  Packages & setup
#   1.  Data loading & preparation
#   2.  IPW weighting (WeightIt, multigroup ATE; ebal fallback if ESS < 60%)
#   3.  Per-group metrics (weighted Bias, MAE, CCC)
#   4.  Between-group regressions: Bias / MAE ~ Race_Ethnicity (IPW, HC3-robust)
#   5.  CCC: per-group + bootstrapped pairwise differences
#   6.  Tables -> .docx
#   7.  Figures -> .pdf
#
# Matching, one-sample bias tests, Fisher z / Pearson r, RMSE/MSE, and the
# covariate-adjusted arm have been moved to a separate supplemental script.
# =============================================================================


# -- 0. Packages & setup ------------------------------------------------------

library(tidyverse)
library(WeightIt)
library(cobalt)       # love.plot balance diagnostics
library(sandwich)     # HC-robust vcov
library(lmtest)       # coeftest / coefci with custom vcov
library(gt)
library(officer)

set.seed(42)

pal <- c(
  WhiteAmerican   = "#4477AA",
  AfricanAmerican = "#EE6677",
  MexicanAmerican = "#228833"
)
grp_labels <- c(WhiteAmerican = "WA", AfricanAmerican = "AA", MexicanAmerican = "MA")
ref_group  <- "WhiteAmerican"

ba_models <- c("ANTS_BA", "brainageR_BA", "ENIGMA_BA",
               "Kaufmann_BA", "Pyment_BA", "USC_BA")

# BAG column name by stripping trailing "_BA" (avoids "ANTS_BA_BAG")
bag_of   <- function(model) paste0(str_remove(model, "_BA$"), "_BAG")
bag_vars <- bag_of(ba_models)

covars <- "CDX_Cog + Age_interview + Sex + ID_Education"

# -- Revision settings (R&R, Dec 2026) ---------------------------------------
# Age reference: Age_interview (decimal years; Age_scan is stored as whole
# years). Participants whose scan and interview ages disagree by more than
# AGE_GAP_MAX years are excluded: their scan-to-visit linkage can't be verified.
AGE_GAP_MAX <- 1.5

# Image QC (copied from _Euler_CAT12/). Cutoffs are those in the original
# submission (Participants section): exclude Euler number > 100 (FreeSurfer
# surface defects; higher = worse) and CAT12 grade < .80. Participants with no
# QC value are also excluded (quality can't be verified). Euler is added to
# the weighting model, as in the submitted sensitivity analysis.
EULER_FILE <- "data/HABS_Euler_Combined.csv"     # HABS_subject ("sub-####"), Euler_Number
CAT12_FILE <- "data/HABSHD_CAT12_Grades.xlsx"    # sheet "Sheet2": HABS_subID, CAT12_Grade
EULER_MAX  <- 100
CAT12_MIN  <- 0.80

# Ethnicity eligibility (original submission): Hispanic group restricted to
# Mexican American ancestry (ID_Hispanic == 2; 3 = Puerto Rican).

run_log <- character()
logln <- function(...) { msg <- paste0(...); run_log <<- c(run_log, msg); cat(msg, "\n") }

# Pairwise contrasts for CCC (group[1] = focal, group[2] = comparison)
contrasts_def <- list(
  AA_vs_WA = c("AfricanAmerican", "WhiteAmerican"),
  MA_vs_WA = c("MexicanAmerican", "WhiteAmerican"),
  AA_vs_MA = c("AfricanAmerican", "MexicanAmerican")
)
contrast_labels <- c(AA_vs_WA = "AA \u2212 WA",
                     MA_vs_WA = "MA \u2212 WA",
                     AA_vs_MA = "AA \u2212 MA")

dir.create("tables",  showWarnings = FALSE)
dir.create("plots",   showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)


# -- 1. Data loading & preparation --------------------------------------------

df <- read_csv("data/merged_brainAge_clinical.csv")

df <- df |>
  mutate(
    Race_Ethnicity = factor(Race_Ethnicity,
                            levels = c("WhiteAmerican", "AfricanAmerican", "MexicanAmerican")),
    CDX_Cog      = factor(CDX_Cog, levels = c("Normal", "MCI", "Dementia")),
    Sex          = factor(Sex),
    ID_Education = as.numeric(ID_Education)
  ) |>
  # BAG = predicted brain age - chronological age (positive = older-appearing)
  mutate(across(all_of(ba_models), ~ . - Age_interview,
                .names = "{str_remove(.col, '_BA$')}_BAG"))

logln("Loaded N = ", nrow(df))

# Age-linkage exclusion
age_gap_bad <- df |> filter(abs(Age_scan - Age_interview) > AGE_GAP_MAX)
logln("Excluded for |Age_scan - Age_interview| > ", AGE_GAP_MAX, " yr: n = ",
      nrow(age_gap_bad), " (Med_ID: ", paste(age_gap_bad$Med_ID, collapse = ", "), ")")
df <- df |> filter(!(Med_ID %in% age_gap_bad$Med_ID))

# Ethnicity eligibility: non-Mexican Hispanic ancestry
non_mex <- df |> filter(Race_Ethnicity == "MexicanAmerican", ID_Hispanic != 2)
logln("Excluded for non-Mexican Hispanic ancestry (ID_Hispanic != 2): n = ", nrow(non_mex),
      " (Med_ID: ", paste(non_mex$Med_ID, collapse = ", "), ")")
df <- df |> filter(!(Med_ID %in% non_mex$Med_ID))

# Image QC
euler <- read_csv(EULER_FILE, show_col_types = FALSE) |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subject)), Euler = Euler_Number)
cat12 <- readxl::read_excel(CAT12_FILE, sheet = "Sheet2") |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subID)), CAT12 = CAT12_Grade)
stopifnot(!anyDuplicated(euler$Med_ID), !anyDuplicated(cat12$Med_ID))
df <- df |> left_join(euler, by = "Med_ID") |> left_join(cat12, by = "Med_ID")

qc_tab <- df |> mutate(
  qc_reason = case_when(
    is.na(Euler) | is.na(CAT12)      ~ "missing QC value",
    Euler > EULER_MAX & CAT12 < CAT12_MIN ~ "Euler > 100 and CAT12 < .80",
    Euler > EULER_MAX                ~ "Euler > 100",
    CAT12 < CAT12_MIN                ~ "CAT12 < .80",
    TRUE ~ NA_character_))
qc_fail <- qc_tab |> filter(!is.na(qc_reason))
logln("Excluded for image QC: n = ", nrow(qc_fail), " | ",
      paste(names(table(qc_fail$qc_reason)), table(qc_fail$qc_reason), sep = ": ", collapse = "; "))
logln("  QC exclusions by group: ",
      paste(names(table(qc_fail$Race_Ethnicity)), table(qc_fail$Race_Ethnicity), sep = " = ", collapse = ", "))
write_csv(qc_fail |> select(Med_ID, Race_Ethnicity, Euler, CAT12, qc_reason),
          "results/excluded_qc.csv")
df <- df |> filter(!(Med_ID %in% qc_fail$Med_ID))
covars <- paste(covars, "+ Euler")
logln("Weighting covariates: ", covars)
logln("Analytic N = ", nrow(df), " | ",
      paste(names(table(df$Race_Ethnicity)), table(df$Race_Ethnicity), sep = " = ", collapse = ", "))

cat("-- Raw group sizes --\n")
print(table(df$Race_Ethnicity))


# -- 2. IPW weighting (WeightIt, multigroup ATE) ------------------------------

wt_formula <- as.formula(paste("Race_Ethnicity ~", covars))
wt_fit     <- weightit(wt_formula, data = df, method = "ps", estimand = "ATE")

cat("\n-- WeightIt balance (propensity score) --\n")
print(summary(wt_fit))
print(love.plot(wt_fit, threshold = 0.1, abs = TRUE, title = "Balance: IPW (ATE)"))

# ESS check - fall back to entropy balancing if any group ESS < 60%
ess_mat  <- summary(wt_fit)$effective.sample.size
ess_vals <- ess_mat["Weighted", ]
raw_n    <- table(df$Race_Ethnicity)[names(ess_vals)]
ess_pct  <- as.numeric(ess_vals) / as.numeric(raw_n) * 100
cat("\nESS %:\n"); print(round(ess_pct, 1))

if (any(ess_pct < 60)) {
  message("ESS below 60% for one or more groups - switching to entropy balancing (ebal)")
  wt_fit <- weightit(wt_formula, data = df, method = "ebal", estimand = "ATE")
  cat("\n-- WeightIt balance (ebal) --\n")
  print(summary(wt_fit))
  print(love.plot(wt_fit, threshold = 0.1, abs = TRUE, title = "Balance: IPW ebal (ATE)"))
}

logln("Propensity-score IPW ESS %: ",
      paste(names(ess_vals), round(ess_pct, 1), sep = " = ", collapse = ", "))
final_ess <- summary(wt_fit)$effective.sample.size["Weighted", ]
logln("Weighting method used: ", wt_fit$method,
      if (any(ess_pct < 60)) " (switched: PS ESS < 60%)" else "")
logln("Final ESS: ", paste(names(final_ess), " = ", round(final_ess, 1), " (",
      round(100 * final_ess / as.numeric(raw_n[names(final_ess)]), 1), "%)",
      sep = "", collapse = ", "))
bt <- cobalt::bal.tab(wt_fit, stats = "m", thresholds = c(m = .1), which.treat = .all)
max_smd <- max(abs(unlist(lapply(bt$Pair.Balance, function(p) p$Balance$Diff.Adj))), na.rm = TRUE)
logln("Max |SMD| after weighting (all pairs, all covariates): ", round(max_smd, 3))

df_ipw <- df |> mutate(w = wt_fit$weights, Sample = "IPW")


# Lin's weighted concordance correlation coefficient: agreement of predicted
# brain age with chronological age. CCC = r x a bias-correction factor, so it
# penalizes calibration AND tracking. method = "ML" matches Lin's /n convention.
ccc_w <- function(pred, age, w) {
  cw <- cov.wt(cbind(pred, age), wt = w, method = "ML")
  2 * cw$cov[1, 2] / (cw$cov[1, 1] + cw$cov[2, 2] + diff(cw$center)^2)
}


# -- 3. Per-group metrics (weighted Bias, MAE, CCC) ---------------------------

compute_metrics <- function(data, model, sample_label = "IPW") {
  bag_col <- bag_of(model)
  d <- data |>
    filter(is.finite(.data[[model]]), is.finite(Age_interview),
           is.finite(.data[[bag_col]]), is.finite(w))
  
  scalar <- d |>
    group_by(Race_Ethnicity) |>
    summarise(
      N    = n(),
      Bias = weighted.mean(.data[[bag_col]], w),
      MAE  = weighted.mean(abs(.data[[bag_col]]), w),
      .groups = "drop"
    )
  
  ccc <- d |>
    group_by(Race_Ethnicity) |>
    group_modify(~ tibble(CCC = ccc_w(.x[[model]], .x$Age_interview, .x$w))) |>
    ungroup()
  
  left_join(scalar, ccc, by = "Race_Ethnicity") |>
    mutate(Model = model, Sample = sample_label, .before = 1)
}

metrics_all <- map_dfr(ba_models, ~ compute_metrics(df_ipw, .x))
write_csv(metrics_all, "results/metrics_ipw.csv")
cat("\n-- Per-group metrics written to results/metrics_ipw.csv --\n")


# Inference helper: tidy a fit under a supplied robust vcov
robust_tidy <- function(fit, V) {
  ct <- lmtest::coeftest(fit, vcov. = V)
  ci <- lmtest::coefci(fit, vcov. = V)
  tibble(term = rownames(ct), estimate = ct[, 1], std.error = ct[, 2],
         statistic = ct[, 3], p.value = ct[, 4],
         conf.low = ci[, 1], conf.high = ci[, 2])
}


# -- 4. Between-group regressions: Bias / MAE ~ Race_Ethnicity ----------------
# IPW-weighted lm with HC3-robust SE; reference = White American; BH-adjusted.

run_group_regressions <- function(data, sample_label = "IPW") {
  map_dfr(ba_models, function(model) {
    bag_col <- bag_of(model)
    sub <- data |> filter(!is.na(.data[[bag_col]]), !is.na(Race_Ethnicity), !is.na(w))
    sub$Race_Ethnicity <- relevel(droplevels(sub$Race_Ethnicity), ref = ref_group)
    
    fit_metric <- function(lhs)
      lm(as.formula(paste(lhs, "~ Race_Ethnicity")), data = sub, weights = sub$w)
    
    fits <- list(
      Bias = fit_metric(bag_col),
      MAE  = fit_metric(paste0("abs(", bag_col, ")"))
    )
    
    map_dfr(names(fits), function(metric) {
      V <- sandwich::vcovHC(fits[[metric]], type = "HC3")
      robust_tidy(fits[[metric]], V) |>
        filter(str_detect(term, "Race_Ethnicity")) |>
        mutate(Sample = sample_label, Model = model, Metric = metric,
               Contrast = str_remove(term, "Race_Ethnicity")) |>
        select(Sample, Model, Metric, Contrast,
               estimate, conf.low, conf.high, std.error, statistic, p.value)
    })
  })
}

stats_reg <- run_group_regressions(df_ipw, "IPW") |>
  mutate(p_adj = p.adjust(p.value, method = "BH"))

write_csv(stats_reg, "results/stats_reg_ipw.csv")
cat("-- Bias/MAE regressions written --\n")


# -- 5. CCC: per-group + bootstrapped pairwise differences --------------------
# Weighted CCC per group; pairwise differences by stratified within-group
# bootstrap (IPW weights held fixed). Percentile 95% CI + BH-adjusted boot p.

n_boot <- 10000   # revision: was 1000; p-value floor 0.002 made BH unstable

run_ccc_bootstrap <- function(data, sample_label = "IPW") {
  present_grps    <- as.character(unique(data$Race_Ethnicity))
  valid_contrasts <- Filter(
    function(nm) all(contrasts_def[[nm]] %in% present_grps),
    names(contrasts_def)
  )
  
  map_dfr(ba_models, function(model) {
    ok   <- is.finite(data[[model]]) & is.finite(data$Age_interview) & is.finite(data$w)
    base <- data[ok, , drop = FALSE]
    
    map_dfr(valid_contrasts, function(contrast_name) {
      grps <- contrasts_def[[contrast_name]]
      keep <- as.character(base$Race_Ethnicity) %in% grps
      pred <- base[[model]][keep]
      age  <- base$Age_interview[keep]
      ww   <- base$w[keep]
      grp  <- as.character(base$Race_Ethnicity)[keep]
      g1   <- which(grp == grps[1])
      g2   <- which(grp == grps[2])
      if (length(g1) < 4 || length(g2) < 4) return(tibble())
      
      ccc_idx <- function(idx) ccc_w(pred[idx], age[idx], ww[idx])
      ccc1 <- ccc_idx(g1); ccc2 <- ccc_idx(g2)
      n1 <- length(g1); n2 <- length(g2)
      
      bvals <- map_dbl(seq_len(n_boot), function(b) {
        s1 <- g1[sample.int(n1, n1, replace = TRUE)]
        s2 <- g2[sample.int(n2, n2, replace = TRUE)]
        ccc_idx(s1) - ccc_idx(s2)
      })
      
      bb <- bvals[is.finite(bvals)]
      lo <- unname(quantile(bb, 0.025))
      hi <- unname(quantile(bb, 0.975))
      pb <- 2 * min((1 + sum(bb <= 0)) / (length(bb) + 1),
                    (1 + sum(bb >= 0)) / (length(bb) + 1))
      
      tibble(
        Sample    = sample_label, Model = model, Contrast = contrast_name,
        CCC1      = as.numeric(ccc1), CCC2 = as.numeric(ccc2),
        delta_CCC = as.numeric(ccc1 - ccc2),
        ci_lo     = as.numeric(lo), ci_hi = as.numeric(hi),
        p         = as.numeric(min(pb, 1)),
        sig_ci    = !between(0, lo, hi)
      )
    })
  })
}

cat("\nRunning CCC bootstrap (a few seconds)\u2026\n")
set.seed(42)
stats_ccc <- run_ccc_bootstrap(df_ipw, "IPW") |>
  mutate(p_adj = p.adjust(p, method = "BH"))

write_csv(stats_ccc, "results/stats_ccc_ipw.csv")
cat("-- CCC bootstrap written --\n")


# Per-group CCC with bootstrap 95% CI (for the figure). Resamples within each
# group and recomputes the weighted CCC; IPW weights held fixed.
run_ccc_pergroup_boot <- function(data, sample_label = "IPW") {
  map_dfr(ba_models, function(model) {
    ok   <- is.finite(data[[model]]) & is.finite(data$Age_interview) & is.finite(data$w)
    base <- data[ok, , drop = FALSE]
    grps <- as.character(unique(base$Race_Ethnicity))
    map_dfr(grps, function(g) {
      idx  <- which(as.character(base$Race_Ethnicity) == g)
      if (length(idx) < 4) return(tibble())
      pred <- base[[model]][idx]; age <- base$Age_interview[idx]; ww <- base$w[idx]
      n    <- length(idx)
      bv <- map_dbl(seq_len(n_boot), function(b) {
        s <- sample.int(n, n, replace = TRUE)
        ccc_w(pred[s], age[s], ww[s])
      })
      bb <- bv[is.finite(bv)]
      tibble(Sample = sample_label, Model = model, Race_Ethnicity = g,
             CCC   = ccc_w(pred, age, ww),
             ci_lo = unname(quantile(bb, 0.025)),
             ci_hi = unname(quantile(bb, 0.975)))
    })
  })
}

set.seed(42)
stats_ccc_group <- run_ccc_pergroup_boot(df_ipw, "IPW")
write_csv(stats_ccc_group, "results/stats_ccc_pergroup_ipw.csv")
cat("-- Per-group CCC CIs written --\n")


# -- 6. Tables -> .docx -------------------------------------------------------

fmt_p <- function(p) if_else(p < .001, "<.001", sprintf("%.3f", p))

is_sig <- function(p_str) {
  p_num <- if_else(p_str == "<.001", 0.0005,
                   suppressWarnings(as.numeric(as.character(p_str))))
  !is.na(p_num) & p_num < .05
}
add_percol_flags <- function(df, p_cols) {
  for (pc in p_cols) df[[paste0(".flag_", pc)]] <- is_sig(df[[pc]])
  df
}
apply_red_percol <- function(gt_tbl, p_cols) {
  for (pc in p_cols) {
    gt_tbl <- gt_tbl |>
      tab_style(style = cell_text(color = "#c0392b"),
                locations = cells_body(columns = all_of(pc),
                                       rows = !!sym(paste0(".flag_", pc))))
  }
  gt_tbl |> cols_hide(starts_with(".flag_"))
}
gt_base <- function(gt_tbl, title_text, subtitle_text = NULL) {
  gt_tbl |>
    tab_header(title = md(paste0("**", title_text, "**")),
               subtitle = if (!is.null(subtitle_text)) md(subtitle_text) else NULL) |>
    opt_row_striping() |>
    opt_table_font(font = google_font("Source Sans Pro")) |>
    tab_options(table.font.size = px(12), heading.title.font.size = px(14),
                heading.subtitle.font.size = px(11), row_group.font.weight = "bold",
                column_labels.font.weight = "bold", table.width = pct(100))
}
save_gt <- function(gt_tbl, filename) {
  path <- file.path("tables", filename)
  gtsave(gt_tbl, filename = path)
  cat(sprintf("  Saved %s\n", path))
}


# -- 6a. Bias / MAE regression table ------------------------------------------

reg_tbl <- stats_reg |>
  mutate(est_ci = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high),
         p_str  = fmt_p(p_adj),
         Model  = str_remove(Model, "_BA$")) |>
  select(Model, Contrast, Metric, est_ci, p_str) |>
  pivot_wider(names_from = Metric, values_from = c(est_ci, p_str),
              names_glue = "{Metric}_{.value}")

p_cols  <- c("Bias_p_str", "MAE_p_str")
reg_tbl <- add_percol_flags(reg_tbl, p_cols)

gt_reg <- reg_tbl |>
  gt(groupname_col = "Contrast", rowname_col = "Model") |>
  tab_spanner(label = md("**Signed bias**"), columns = starts_with("Bias_")) |>
  tab_spanner(label = md("**MAE**"),         columns = starts_with("MAE_")) |>
  cols_label(Bias_est_ci = md("\u03b2 [95%\u00a0CI]"), Bias_p_str = md("*p*~adj~"),
             MAE_est_ci  = md("\u03b2 [95%\u00a0CI]"), MAE_p_str  = md("*p*~adj~")) |>
  tab_source_note(md("\u03b2 = difference from White American (years), IPW-weighted, HC3-robust SE. Red = BH p\u202f<\u202f.05.")) |>
  gt_base("Group Differences in Prediction Error \u2014 IPW (ATE)",
          "lm(metric ~ Race_Ethnicity), inverse-probability weighted") |>
  apply_red_percol(p_cols)

save_gt(gt_reg, "table_ipw_bias_mae.docx")
print(gt_reg)


# -- 6b. CCC table ------------------------------------------------------------

ccc_tbl <- stats_ccc |>
  mutate(ccc1_str  = sprintf("%.3f", CCC1),
         ccc2_str  = sprintf("%.3f", CCC2),
         delta_str = sprintf("%+.3f [%.3f, %.3f]", delta_CCC, ci_lo, ci_hi),
         p_str     = fmt_p(p_adj),
         Model     = str_remove(Model, "_BA$")) |>
  select(Model, Contrast, ccc1_str, ccc2_str, delta_str, p_str) |>
  pivot_wider(names_from = Contrast,
              values_from = c(ccc1_str, ccc2_str, delta_str, p_str),
              names_glue = "{Contrast}_{.value}")

p_cols  <- names(ccc_tbl)[str_ends(names(ccc_tbl), "_p_str")]
ccc_tbl <- add_percol_flags(ccc_tbl, p_cols)

gt_ccc <- ccc_tbl |> gt(rowname_col = "Model")
for (ct in names(contrasts_def)) {
  if (any(str_starts(names(ccc_tbl), paste0(ct, "_"))))
    gt_ccc <- gt_ccc |>
      tab_spanner(label = md(paste0("**", contrast_labels[ct], "**")),
                  columns = starts_with(paste0(ct, "_")))
}
gt_ccc <- gt_ccc |>
  cols_label_with(fn = ~ {
    suffix <- str_remove(.x, "^[A-Za-z]+_vs_[A-Za-z]+_")
    case_when(
      suffix == "ccc1_str"  ~ "CCC\u2081",
      suffix == "ccc2_str"  ~ "CCC\u2082",
      suffix == "delta_str" ~ "\u0394CCC [95%\u00a0CI]",
      suffix == "p_str"     ~ "*p*~adj~",
      TRUE                  ~ .x
    )
  }) |>
  tab_source_note(md("CCC = Lin\u2019s weighted concordance (predicted vs chronological age). \u0394CCC = bootstrap difference, percentile 95% CI; red = BH p\u202f<\u202f.05. \u0394CCC inherits range dependence via its r component \u2014 report group age SDs alongside.")) |>
  gt_base("Concordance (CCC): Group Comparisons \u2014 IPW",
          "Agreement of predicted with chronological age; bootstrapped pairwise differences") |>
  apply_red_percol(p_cols)

save_gt(gt_ccc, "table_ipw_ccc.docx")
print(gt_ccc)

cat("\nAll tables saved to tables/\n")


# -- 7. Figures -> .pdf -------------------------------------------------------

theme_ba <- theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        legend.position  = "bottom",
        panel.grid.minor = element_blank())


# -- 7a. Forest plot: Bias & MAE coefficients ---------------------------------

forest_data <- stats_reg |>
  mutate(
    Contrast = factor(Contrast, levels = c("AfricanAmerican", "MexicanAmerican"),
                      labels = c("AA \u2212 WA", "MA \u2212 WA")),
    Metric   = factor(Metric, levels = c("Bias", "MAE"),
                      labels = c("Signed bias (yr)", "MAE (yr)")),
    Model    = str_remove(Model, "_BA$")
  )

p_forest <- ggplot(forest_data,
                   aes(x = estimate, y = Model, color = Contrast, shape = Contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.25, position = position_dodge(0.5)) +
  geom_point(size = 2.5, position = position_dodge(0.5)) +
  facet_wrap(~ Metric, scales = "free_x") +
  scale_color_manual(values = c("AA \u2212 WA" = unname(pal["AfricanAmerican"]),
                                "MA \u2212 WA" = unname(pal["MexicanAmerican"]))) +
  labs(x = "Difference from White American (years)", y = NULL,
       title = "Group differences in prediction error (IPW)",
       color = "Contrast", shape = "Contrast") +
  theme_ba

ggsave("plots/plot_ipw_forest.pdf", p_forest, width = 10, height = 5)
cat("-- Saved plot_ipw_forest.pdf --\n")


# -- 7b. Per-group CCC across models ------------------------------------------

pd_ccc <- position_dodge(width = 0.4)

p_ccc <- stats_ccc_group |>
  mutate(Model = str_remove(Model, "_BA$"),
         Race_Ethnicity = factor(Race_Ethnicity,
                                 levels = c("WhiteAmerican", "AfricanAmerican", "MexicanAmerican"))) |>
  ggplot(aes(x = Model, y = CCC, color = Race_Ethnicity, group = Race_Ethnicity)) +
  geom_line(linewidth = 0.7, position = pd_ccc) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.18, position = pd_ccc) +
  geom_point(size = 2.3, position = pd_ccc) +
  scale_color_manual(values = pal, labels = grp_labels) +
  labs(x = NULL, y = "CCC (predicted vs chronological age)", color = "Group",
       title = "Per-group concordance by model (IPW-weighted)",
       subtitle = "Error bars: bootstrap 95% CI") +
  theme_ba +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

ggsave("plots/plot_ipw_ccc.pdf", p_ccc, width = 9, height = 5)
cat("-- Saved plot_ipw_ccc.pdf --\n")


# -- Done ---------------------------------------------------------------------

writeLines(c(paste("Run:", Sys.time()), R.version.string,
             paste("WeightIt", packageVersion("WeightIt")),
             paste("cobalt", packageVersion("cobalt")), "", run_log),
           "results/run_log.txt")

cat("\nDone (core / IPW).\n")
cat("  Results -> results/\n  Tables  -> tables/\n  Plots   -> plots/\n")