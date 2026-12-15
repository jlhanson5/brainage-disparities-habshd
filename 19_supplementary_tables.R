# =============================================================================
# Supplementary tables S1-S10.
# Numbered by first mention in the manuscript. Reads results_simplified/
# (current pipeline) and, for two tables, results/ (earlier pipeline; flagged in the notes).
# Writes ../supplementary_tables/TableS<k>_<name>.csv and supplementary_tables.html.
# =============================================================================
suppressMessages(library(tidyverse))
R  <- function(f) read_csv(file.path("results_simplified", f), show_col_types = FALSE)
R0 <- function(f) read_csv(file.path("results", f), show_col_types = FALSE)
out <- "../supplementary_tables"; dir.create(out, showWarnings = FALSE)
lab_model <- c(brainageR_BA = "brainageR", USC_BA = "USC", ANTS_BA = "DeepBrainNet",
               ENIGMA_BA = "ENIGMA", Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment")   # Fig. 2 order
lab_pair <- c(AA_vs_WA = "African American vs White", MA_vs_WA = "Mexican American vs White",
              AA_vs_MA = "African American vs Mexican American")
lab_grp <- c(WhiteAmerican = "White", AfricanAmerican = "African American", MexicanAmerican = "Mexican American")
lab_spec <- c(P_primary = "Primary", CB_combat = "ComBat", E_edu_cog = "+ Education and diagnosis",
              CU_only = "Cognitively unimpaired only", HW_health_wmh = "+ Health and WMH",
              AGE_50_64 = "Age 50-64", AGE_65plus = "Age 65+", SEX_female = "Women", SEX_male = "Men",
              M_logit02 = "Logit PS, caliper 0.2 (primary)", M_logit01 = "Logit PS, caliper 0.1",
              M_mahal = "Mahalanobis + exact sex", M_full = "Full matching",
              V1_min = "Vida1: age, sex, Euler", V1_edu = "Vida1: + education and diagnosis",
              V1_edu01 = "Vida1: + education and diagnosis, caliper 0.1", V1_full_edu = "Vida1: full matching, + education and diagnosis",
              V1_health = "Vida1: + health and WMH", V1_mahal_edu = "Vida1: Mahalanobis + exact sex, + education and diagnosis",
              V1_vida1_uncorrected = "Vida1 only, uncorrected",
              C1_constant = "Constant offset (primary)", C2_age_varying = "Age-varying offset",
              C3_offset_lo95 = "Offset at lower 95% CI end", C3_offset_hi95 = "Offset at upper 95% CI end",
              C4_offset_WAonly = "Offset estimated in White participants only")
lab_met <- c(CCC = "CCC", r = "r", RMSE = "RMSE (years)", Bias = "Bias (years)", MAE = "MAE (years)")
f3 <- function(x) sprintf("%.3f", x); f2 <- function(x) sprintf("%.2f", x)
fp <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "<.001", sub("^0", "", sprintf("%.3f", p))))
fmt_diff <- function(d) d |> mutate(dig = ifelse(Metric %in% c("CCC", "r"), 3, 2),
  Difference = ifelse(dig == 3, f3(est), f2(est)),
  `95% CI` = ifelse(dig == 3, paste0("[", f3(lo), ", ", f3(hi), "]"), paste0("[", f2(lo), ", ", f2(hi), "]"))) |> select(-dig)
std <- function(d) { d <- d |> mutate(Comparison = factor(lab_pair[Pair], lab_pair)); if ("Model" %in% names(d)) d <- d |> mutate(Algorithm = factor(lab_model[Model], lab_model)); d }
reg_long <- function(d) d |> transmute(Spec, Pair, Model, Metric, est = estimate, lo = conf.low, hi = conf.high, p = p.value, q = p_adj)
ccc_long <- function(d) d |> transmute(Spec, Pair, Model, Metric = "CCC", est = delta_CCC, lo = ci_lo, hi = ci_hi, p, q = p_adj)
tabs <- list()
add <- function(k, name, title, note, d) { write_csv(d, file.path(out, sprintf("TableS%d_%s.csv", k, name)))
  tabs[[length(tabs) + 1]] <<- list(k = k, title = title, note = note, d = d) }

# ---- S2 primary analysis, every metric -----------------------------------------
s1 <- bind_rows(ccc_long(R("primary_ccc.csv")),
                R("primary_r_rmse.csv") |> transmute(Spec = "P_primary", Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi, p, q = p_adj),
                reg_long(R("primary_reg.csv"))) |>
  std() |> mutate(Metric = factor(Metric, names(lab_met))) |> arrange(Metric, Comparison, Algorithm) |> fmt_diff() |>
  transmute(Metric = lab_met[as.character(Metric)], Comparison, Algorithm, Difference, `95% CI`, p = fp(p), q = fp(q))
stopifnot(nrow(s1) == 90)
add(2, "primary_all_metrics", "Group differences in every metric, primary analysis",
    "Difference = first-named group minus second. Matched 1:1 on age, sex and Euler number; brain age corrected for scanner. CCC, r, RMSE: paired bootstrap (10,000); bias, MAE: cluster-robust regression. q: Benjamini-Hochberg within each family: CCC (18 tests), bias and MAE together (36), r (18), RMSE (18).", s1)

# ---- S5 sensitivity analyses (+ age-strata test) --------------------------------
sens_specs <- c("E_edu_cog", "CU_only", "HW_health_wmh", "AGE_50_64", "AGE_65plus", "SEX_female", "SEX_male")
s2 <- bind_rows(ccc_long(R("supplement_ccc.csv")), reg_long(R("supplement_reg.csv"))) |>
  filter(Spec %in% sens_specs, Metric %in% c("CCC", "Bias", "MAE")) |>
  left_join(R("matched_samples.csv") |> select(Spec, Pair, Pairs = Focal_matched), by = c("Spec", "Pair")) |>
  std() |> mutate(Analysis = factor(lab_spec[Spec], lab_spec[sens_specs]), Metric = factor(Metric, c("CCC", "Bias", "MAE"))) |>
  arrange(Analysis, Metric, Comparison, Algorithm) |> fmt_diff() |>
  transmute(Analysis, Metric = lab_met[as.character(Metric)], Comparison, Algorithm, `Matched pairs` = Pairs, Difference, `95% CI`, p = fp(p))
age <- R("supplement_age_test.csv") |> std() |> arrange(Comparison, Algorithm) |>
  transmute(Comparison, Algorithm, `ΔCCC, 50-64` = f3(dCCC_50_64), `ΔCCC, 65+` = f3(dCCC_65plus),
            `65+ minus 50-64` = f3(diff_old_minus_young), `95% CI` = paste0("[", f3(ci_lo), ", ", f3(ci_hi), "]"), p = fp(p), q = fp(p_adj),
            `Age SD 50-64 (first, second)` = paste0(sprintf("%.1f", AgeSD_focal_50_64), ", ", sprintf("%.1f", AgeSD_comp_50_64)),
            `Age SD 65+ (first, second)` = paste0(sprintf("%.1f", AgeSD_focal_65plus), ", ", sprintf("%.1f", AgeSD_comp_65plus)))
add(5, "sensitivity", "Sensitivity analyses: concordance, bias and MAE",
    "Each analysis re-matched separately; brain age corrected for scanner. Estimates and 95% CIs are descriptive (no multiplicity correction). Age strata: Table S5b tests whether the CCC gap differs between strata.", s2)
write_csv(age, file.path(out, "TableS5b_age_strata_test.csv"))
tabs[[length(tabs) + 1]] <- list(k = "5b", title = "Does the concordance gap differ by age stratum?",
  note = "Bootstrap test of the 65+ minus 50-64 difference in ΔCCC (10,000 resamples); q: BH across 18 tests. Age SDs show that matched groups covered similar age ranges within each stratum.", d = age)

# ---- S1 scanner by group --------------------------------------------------------
Lsrc <- readLines("03_primary_analysis.R"); i <- grep("stopifnot\\(nrow\\(df\\) == 2898\\)", Lsrc)[1]
eval(parse(text = Lsrc[c(grep("^ba_models <-", Lsrc):grep("^R225_DIR", Lsrc), grep("^df <- read_csv", Lsrc)[1]:i)]))
s3 <- df |> left_join(read_csv("scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner), by = "Med_ID") |>
  count(Group = factor(lab_grp[as.character(Race_Ethnicity)], lab_grp), Scanner) |>
  pivot_wider(names_from = Scanner, values_from = n, values_fill = 0) |>
  mutate(Total = Skyra + Vida1, `% Skyra` = sprintf("%.0f", 100 * Skyra / Total), `% Vida1` = sprintf("%.0f", 100 * Vida1 / Total)) |>
  select(Group, Skyra, Vida1, Total, `% Skyra`, `% Vida1`)
stopifnot(sum(s3$Total) == 2898)
add(1, "scanner_by_group", "Baseline scanner by group", "Full analytic sample (n = 2,898). Siemens Skyra and Vida (Vida1).", s3)

# ---- S7 scanner effects and scanner-correction variants ------------------------
off <- R("scanner_effect_within_group.csv") |>
  transmute(Group = lab_grp[Group], Algorithm = factor(lab_model[Model], lab_model), N,
            `Vida1 minus Skyra (years)` = f2(Vida1_minus_Skyra), `95% CI` = paste0("[", f2(Vida1_minus_Skyra - 1.96 * SE), ", ", f2(Vida1_minus_Skyra + 1.96 * SE), "]"),
            p = fp(p.value), q = fp(p_adj)) |> arrange(Algorithm, Group)
sv <- R("scanner_variance.csv") |> transmute(Algorithm = factor(lab_model[Model], lab_model), `n Skyra` = n_Skyra, `n Vida1` = n_Vida,
            `Residual SD ratio, Vida1/Skyra` = f2(SD_ratio), `95% CI` = paste0("[", f2(ratio_lo), ", ", f2(ratio_hi), "]"), `Spread test p` = fp(BF_p),
            `Slope difference (Vida1 - Skyra)` = f3(slope_diff_Vida), `Slope p` = fp(slope_diff_p)) |> arrange(Algorithm)
var_c <- bind_rows(ccc_long(R("scanner_offset_variants_ccc.csv")), reg_long(R("scanner_offset_variants_reg.csv"))) |>
  filter(Pair == "AA_vs_WA", Metric %in% c("CCC", "Bias", "MAE")) |> std() |>
  mutate(Variant = factor(lab_spec[Spec], lab_spec[c("C1_constant", "C2_age_varying", "C3_offset_lo95", "C3_offset_hi95", "C4_offset_WAonly")])) |>
  arrange(factor(Metric, c("CCC", "Bias", "MAE")), Variant, Algorithm) |> fmt_diff() |>
  transmute(Metric = lab_met[Metric], Variant, Algorithm, Difference, `95% CI`, q = fp(q))
cb <- bind_rows(ccc_long(R("combat_ccc.csv")), reg_long(R("combat_reg.csv"))) |> std() |>
  arrange(Metric, Comparison, Algorithm) |> fmt_diff() |> transmute(Metric = lab_met[Metric], Comparison, Algorithm, Difference, `95% CI`, q = fp(q))
dec <- R("combat_decomp_ccc.csv") |> std() |> mutate(Step = factor(c(C_mean = "Mean shift only", C_scale_ref = "Variance only (Skyra reference)", C_full = "Full ComBat")[Spec], c("Mean shift only", "Variance only (Skyra reference)", "Full ComBat"))) |> arrange(Step, Comparison, Algorithm) |>
  transmute(Step, Comparison, Algorithm, `ΔCCC` = f3(delta_CCC), `95% CI` = paste0("[", f3(ci_lo), ", ", f3(ci_hi), "]"))
for (x in list(list("e", "scanner_offsets", "Scanner offset in brain age, by algorithm", "White and Mexican American participants (scanned on both), adjusted for diagnosis, age, sex, education and Euler number (uncorrected brain age).", off),
               list("b", "scanner_spread", "Does the Vida1 change the spread or slope of brain age?", "Residual SD of brain age on chronological age; Brown-Forsythe test for spread; slope difference from an age x scanner interaction.", sv),
               list("a", "offset_variants", "Scanner-correction variants, African American vs White", "Primary matched pairs; brain age corrected with each offset variant. The constant offset reproduces the primary analysis. q: BH within metric and variant (18 tests).", var_c),
               list("c", "combat", "ComBat-harmonized brain age: concordance and bias", "Six uncorrected brain-age outputs harmonized with ComBat (Skyra reference); primary matching repeated. q: BH within metric.", cb),
               list("d", "combat_decomposition", "ComBat in two steps: concordance", "Mean shift only, variance only, and full ComBat, to separate the two adjustments.", dec))) {
  write_csv(x[[5]], file.path(out, sprintf("TableS7%s_%s.csv", x[[1]], x[[2]])))
  tabs[[length(tabs) + 1]] <- list(k = paste0("7", x[[1]]), title = x[[3]], note = x[[4]], d = x[[5]])
}

# ---- S6 Vida1-only analyses -------------------------------------------------------
v1s <- R("vida1_variants_sizes.csv") |> select(Spec, Pair, Pairs = Focal_matched, ESS = Comparison_ESS)
s5 <- R("vida1_variants_metrics.csv") |> transmute(Spec, Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi, p) |>
  filter(Metric %in% c("CCC", "Bias", "MAE")) |> left_join(v1s, by = c("Spec", "Pair")) |> std() |>
  mutate(Matching = factor(lab_spec[Spec], lab_spec[c("V1_min", "V1_edu", "V1_edu01", "V1_full_edu", "V1_health", "V1_mahal_edu")]),
         Metric = factor(Metric, c("CCC", "Bias", "MAE"))) |>
  arrange(Matching, Metric, Comparison, Algorithm) |> fmt_diff() |>
  transmute(Matching, Metric = lab_met[as.character(Metric)], Comparison, Algorithm,
            `Matched pairs (or ESS, full matching)` = ifelse(is.na(Pairs) | grepl("full", Spec), round(ESS), Pairs), Difference, `95% CI`, p = fp(p))
add(6, "vida1_only", "Within a single scanner: Vida1 scans only, uncorrected brain age",
    "Each row re-matched within the Vida1. Full matching uses ATT weights; its sample size is the effective sample size of the comparison group. Descriptive (no multiplicity correction).", s5)

# ---- S8 scanner tipping points ------------------------------------------------------
tp <- R("scanner_bounds_ccc_tipping.csv") |> std() |> arrange(Comparison, Algorithm) |>
  transmute(Comparison, Algorithm, `Observed ΔCCC` = f3(dCCC0), `95% CI` = paste0("[", f3(ci_lo0), ", ", f3(ci_hi0), "]"),
            `AA-only offset for CI to reach 0 (years)` = ifelse(is.na(delta_ci0), "> 4", f2(delta_ci0)),
            `AA-only spread factor for CI to reach 0` = ifelse(is.na(k_ci0), "> 1.5", f2(k_ci0)))
tb <- R("scanner_bounds_bias.csv") |> filter(excl0) |> std() |> arrange(Comparison, Algorithm) |>
  transmute(Comparison, Algorithm, `Bias difference (years)` = f2(estimate), `95% CI` = paste0("[", f2(conf.low), ", ", f2(conf.high), "]"),
            `AA-only offset for CI to reach 0 (years)` = f2(abs(delta_to_ci0)), `Algorithm's own White vs Mexican American offset gap` = f2(abs(WA_MA_offset_diff)),
            `Ratio to 0.83-year yardstick` = f2(ratio_to_benchmark))
for (x in list(list("a", "tipping_ccc", "Scanner tipping points: concordance (offset and spread)", "Smallest hypothetical African American-only scanner offset, or spread factor, at which the 95% CI of ΔCCC first includes 0 (grid up to 4 years and 1.5). Yardstick: largest measurable White vs Mexican American offset gap, 0.83 years; USC's measured Vida1/Skyra spread ratio, 1.11.", tp),
               list("b", "tipping_bias", "Scanner tipping points: bias", "Offset at which the bias difference's 95% CI first includes 0. Only differences significant in the primary analysis.", tb))) {
  write_csv(x[[5]], file.path(out, sprintf("TableS8%s_%s.csv", x[[1]], x[[2]])))
  tabs[[length(tabs) + 1]] <- list(k = paste0("8", x[[1]]), title = x[[3]], note = x[[4]], d = x[[5]])
}

# ---- S9 conventional brain measures --------------------------------------------------
lab_idp <- c(MeanThick = "Mean cortical thickness", MetaROI = "AD-signature thickness", BrainVol_ICV = "Brain volume / ICV", Hippo_ICV = "Hippocampal volume / ICV")
s7 <- bind_rows(R("idp_age_assoc_primary.csv"), R("idp_age_assoc_combat.csv"), R("idp_age_assoc_vida1.csv")) |> std() |>
  mutate(Version = factor(c(P_primary = "Primary (scanner-corrected)", CB_combat = "ComBat", V1_vida1_uncorrected = "Vida1 only, uncorrected")[Spec],
                          c("Primary (scanner-corrected)", "ComBat", "Vida1 only, uncorrected")),
         Measure = factor(lab_idp[IDP], lab_idp)) |> arrange(Version, Comparison, Measure) |>
  transmute(Version, Comparison, Measure, Pairs = N_pairs, `r first group` = f3(r_focal), `r second group` = f3(r_comparison),
            `Difference in strength (-r)` = f3(delta_strength), `95% CI` = paste0("[", f3(ci_lo), ", ", f3(ci_hi), "]"), p = fp(p), q = fp(p_adj))
add(9, "conventional_measures", "Age associations of conventional brain measures, by group",
    "Difference in strength of the age association (-r, first group minus second; negative = weaker in first group). Paired bootstrap; q: BH within version (12 tests).", s7)

# ---- S10 brain-age gap vs cognition ----------------------------------------------------
lab_pred <- c(Impaired = "Impaired vs unimpaired", z_MMSE_worse = "MMSE (per SD worse)", z_SEVLT_worse = "SEVLT delayed recall (per SD worse)",
              z_CDRSB_worse = "CDR Sum of Boxes (per SD worse)", z_TrailsB_worse = "Trails B (per SD worse)")
cg <- function(d, src) d |> mutate(Model = factor(lab_model[Model], lab_model), Outcome = factor(lab_pred[Predictor], lab_pred),
    Estimate = ifelse(Type == "within_group", paste0("Within ", lab_grp[Group]), paste0(lab_grp[sub("_minus_WA", "", Group)], " minus White")),
    Source = src) |>
  arrange(Outcome, Model, desc(Type)) |>
  transmute(Outcome, Algorithm = Model, Estimate, N, `Years per unit` = f2(estimate), `95% CI` = paste0("[", f2(conf.low), ", ", f2(conf.high), "]"), p = fp(p.value), q = fp(p_adj))
s8 <- bind_rows(cg(R("supplement_bag_cognition.csv"), "current"),
                cg(R("supplement_bag_cognition_extra.csv"), "current"))
add(10, "bag_cognition", "Brain-age gap and cognition, by group",
    "Brain-age gap regressed on each outcome within group, adjusted for age, sex, education, Euler number and interview language; HC3 CIs. Differences vs White from interaction models; q: BH within outcome and estimate type. Trails B time log-transformed before standardizing.", s8)

# ---- S4 matching robustness -------------------------------------------------------------
ms9 <- R("matching_robustness_sizes.csv") |> select(Spec, Pair, Pairs = Focal_matched, ESS = Comparison_ESS)
s9 <- R("matching_robustness_metrics.csv") |> transmute(Spec, Pair, Model, Metric, est = Difference, lo = ci_lo, hi = ci_hi, p) |>
  filter(Metric %in% c("CCC", "Bias", "MAE")) |> left_join(ms9, by = c("Spec", "Pair")) |> std() |>
  mutate(Matching = factor(lab_spec[Spec], lab_spec[c("M_logit02", "M_logit01", "M_mahal", "M_full")]), Metric = factor(Metric, c("CCC", "Bias", "MAE"))) |>
  arrange(Matching, Metric, Comparison, Algorithm) |> fmt_diff() |>
  transmute(Matching, Metric = lab_met[as.character(Metric)], Comparison, Algorithm,
            `Matched pairs (or ESS, full matching)` = ifelse(Spec == "M_full", round(ESS), Pairs), Difference, `95% CI`, p = fp(p))
add(4, "matching_robustness", "Robustness to the matching method", "Scanner-corrected brain age; age, sex and Euler number. Descriptive (no multiplicity correction).", s9)

# ---- S3 matched sample size -------------------------------------------------------------
add(3, "matched_sample_size", "Matched sample size and balance in every specification",
    "Focal participants matched / eligible; maximum absolute standardized mean difference after matching. 1:1 nearest-neighbour propensity matching, caliper 0.2 SD.",
    R("tableS_matching_retention.csv") |> rename(`Focal matched` = Focal_matched, `Focal eligible` = Focal_eligible, `% retained` = Pct_retained, `Max |SMD|` = Max_abs_SMD))

# ---- HTML -------------------------------------------------------------------------------
ks <- sapply(tabs, function(t) as.character(t$k))
tabs <- tabs[order(as.integer(gsub("[a-z]", "", ks)), ks)]   # sections above are not in table order
esc <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); gsub(">", "&gt;", x) }
html_tab <- function(t) { d <- t$d
  paste0('<section id="S', t$k, '"><h2>Table S', t$k, '. ', esc(t$title), '</h2><p class="note">', esc(t$note), '</p><table><thead><tr>',
         paste0("<th>", esc(names(d)), "</th>", collapse = ""), "</tr></thead><tbody>",
         paste0("<tr>", apply(d, 1, function(r) paste0("<td>", esc(r), "</td>", collapse = "")), "</tr>", collapse = ""), "</tbody></table></section>") }
nav <- paste0('<a href="#S', sapply(tabs, `[[`, "k"), '">S', sapply(tabs, `[[`, "k"), "</a>", collapse = " ")
writeLines(c('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>IMAG-25-0645 supplementary tables</title><style>',
  'body{font-family:-apple-system,Helvetica,Arial,sans-serif;max-width:1300px;margin:24px auto;padding:0 20px;color:#191919}',
  'h1{font-size:22px}h2{font-size:17px;margin:40px 0 4px}.note{color:#555;font-size:13px;margin:0 0 8px;max-width:1000px}',
  'nav a{margin-right:8px;color:#0072B2;text-decoration:none;font-size:14px}table{border-collapse:collapse;font-size:12.5px}',
  'th{text-align:left;border-bottom:1.5px solid #191919;padding:4px 10px;position:sticky;top:0;background:#fff}td{padding:3px 10px;border-bottom:1px solid #eee;white-space:nowrap}',
  '</style></head><body><h1>IMAG-25-0645: supplementary tables (draft)</h1><nav>', nav, '</nav>',
  sapply(tabs, html_tab), '</body></html>'), file.path(out, "supplementary_tables.html"))
cat("Tables:", paste(sapply(tabs, function(t) paste0("S", t$k, " (", nrow(t$d), ")")), collapse = ", "), "\n")
