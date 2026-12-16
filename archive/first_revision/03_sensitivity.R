# =============================================================================
# Brain Age Analysis - SENSITIVITY ANALYSES (R&R, Dec 2026)
# =============================================================================
# Re-runs the primary pipeline (archive/first_revision/02_main_analysis_revision.R) under alternative
# samples and weighting models, then tests whether brain-age gaps carry
# clinical signal equally across groups.
#
#   S0 primary        reproduction check: must equal 02's results exactly
#   S1 cu_only        cognitively unimpaired only
#   S2 health         + hypertension, diabetes, cholesterol,
#                       stroke, BMI in the weighting model
#   S3 health_ses     S2 + area deprivation, log household income
#   S4/S5 age strata  50-64 / 65+, weights re-estimated within
#   S6/S7 sex strata  female / male, weights re-estimated within
#   BY                Benjamini-Yekutieli q-values for S0
#   BAG-clinical      BAG ~ impairment / MMSE, by group
#
# Each spec: weights re-estimated (PS, ebal fallback if any ESS < 60%);
# Bias/MAE regressions (HC3) and bootstrapped dCCC, BH within spec.
#
# Function bodies are copied verbatim from 02 so S0 can be checked against it.
# Not run here: scanner (no per-participant scanner data) and FreeSurfer
# regional measures (no IDP file) - see response draft, Part A.
# =============================================================================

library(tidyverse)
library(WeightIt)
library(cobalt)
library(sandwich)
library(lmtest)

set.seed(42)
ref_group <- "WhiteAmerican"
ba_models <- c("ANTS_BA", "brainageR_BA", "ENIGMA_BA",
               "Kaufmann_BA", "Pyment_BA", "USC_BA")
bag_of    <- function(model) paste0(str_remove(model, "_BA$"), "_BAG")
contrasts_def <- list(
  AA_vs_WA = c("AfricanAmerican", "WhiteAmerican"),
  MA_vs_WA = c("MexicanAmerican", "WhiteAmerican"),
  AA_vs_MA = c("AfricanAmerican", "MexicanAmerican")
)
n_boot <- 10000

AGE_GAP_MAX <- 1.5
EULER_MAX   <- 100
CAT12_MIN   <- 0.80
CLIN_FILE   <- "data/RP_HD_7_Clinical.csv"   # baseline visit used
SENTINELS   <- c(9999, -9999, -999999, -777777, -888888, 8888, -8888)

dir.create("results", showWarnings = FALSE)


# -- 1. Analytic sample (same exclusions as 02) -------------------------------

df <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE) |>
  mutate(
    Race_Ethnicity = factor(Race_Ethnicity,
                            levels = c("WhiteAmerican", "AfricanAmerican", "MexicanAmerican")),
    CDX_Cog      = factor(CDX_Cog, levels = c("Normal", "MCI", "Dementia")),
    Sex          = factor(Sex),
    ID_Education = as.numeric(ID_Education)
  ) |>
  mutate(across(all_of(ba_models), ~ . - Age_interview,
                .names = "{str_remove(.col, '_BA$')}_BAG"))

euler <- read_csv("data/HABS_Euler_Combined.csv", show_col_types = FALSE) |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subject)), Euler = Euler_Number)
cat12 <- readxl::read_excel("data/HABSHD_CAT12_Grades.xlsx", sheet = "Sheet2") |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subID)), CAT12 = CAT12_Grade)

df <- df |>
  filter(abs(Age_scan - Age_interview) <= AGE_GAP_MAX) |>
  filter(!(Race_Ethnicity == "MexicanAmerican" & ID_Hispanic != 2)) |>
  left_join(euler, by = "Med_ID") |>
  left_join(cat12, by = "Med_ID") |>
  filter(!is.na(Euler), !is.na(CAT12), Euler <= EULER_MAX, CAT12 >= CAT12_MIN)

# Baseline clinical covariates (Visit_ID 1, matching how CDX_Cog was linked)
clin <- read_csv(CLIN_FILE, show_col_types = FALSE, guess_max = 7000) |>
  filter(Visit_ID == 1) |>
  select(Med_ID, CDX_Hypertension, IMH_Diabetes, IMH_HighCholesterol,
         IMH_Stroke, OM_BMI, MMSE_Total) |>
  mutate(across(-Med_ID, ~ replace(.x, .x %in% SENTINELS, NA)),
         OM_BMI = replace(OM_BMI, OM_BMI < 12 | OM_BMI > 80, NA))  # implausible
stopifnot(!anyDuplicated(clin$Med_ID))

df <- df |>
  left_join(clin, by = "Med_ID") |>
  mutate(
    # ADI is text: "GQ"/"PH"/"Invalid Address" are suppression codes -> NA
    ADI_NatRank = suppressWarnings(as.numeric(ADI_NatRank)),
    ADI_NatRank = replace(ADI_NatRank, ADI_NatRank %in% SENTINELS, NA),
    ID_Income   = replace(ID_Income,   ID_Income   %in% SENTINELS, NA),
    log_income  = log1p(ID_Income),
    Impaired    = as.integer(CDX_Cog != "Normal")
  )

cat("Analytic N =", nrow(df), "\n"); print(table(df$Race_Ethnicity))


# -- 2. Pipeline functions (copied from 02) -----------------------------------

ccc_w <- function(pred, age, w) {
  cw <- cov.wt(cbind(pred, age), wt = w, method = "ML")
  2 * cw$cov[1, 2] / (cw$cov[1, 1] + cw$cov[2, 2] + diff(cw$center)^2)
}

robust_tidy <- function(fit, V) {
  ct <- lmtest::coeftest(fit, vcov. = V)
  ci <- lmtest::coefci(fit, vcov. = V)
  tibble(term = rownames(ct), estimate = ct[, 1], std.error = ct[, 2],
         statistic = ct[, 3], p.value = ct[, 4],
         conf.low = ci[, 1], conf.high = ci[, 2])
}

fit_weights <- function(data, covars) {
  f   <- as.formula(paste("Race_Ethnicity ~", covars))
  fit <- weightit(f, data = data, method = "ps", estimand = "ATE")
  ess <- summary(fit)$effective.sample.size["Weighted", ]
  raw <- table(data$Race_Ethnicity)[names(ess)]
  pct <- as.numeric(ess) / as.numeric(raw) * 100
  method <- "ps"
  if (any(pct < 60)) {
    fit <- tryCatch(weightit(f, data = data, method = "ebal", estimand = "ATE"),
                    error = function(e) { message("ebal failed: ", conditionMessage(e)); NULL })
    method <- "ebal"
    if (is.null(fit)) return(NULL)
  }
  ess <- summary(fit)$effective.sample.size["Weighted", ]
  list(w = fit$weights, method = method,
       ess = tibble(Group = names(ess), N = as.numeric(raw[names(ess)]),
                    ESS = as.numeric(ess)))
}

run_group_regressions <- function(data, sample_label) {
  map_dfr(ba_models, function(model) {
    bag_col <- bag_of(model)
    sub <- data |> filter(!is.na(.data[[bag_col]]), !is.na(Race_Ethnicity), !is.na(w))
    sub$Race_Ethnicity <- relevel(droplevels(sub$Race_Ethnicity), ref = ref_group)
    fit_metric <- function(lhs)
      lm(as.formula(paste(lhs, "~ Race_Ethnicity")), data = sub, weights = sub$w)
    fits <- list(Bias = fit_metric(bag_col),
                 MAE  = fit_metric(paste0("abs(", bag_col, ")")))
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

run_ccc_bootstrap <- function(data, sample_label) {
  present_grps    <- as.character(unique(data$Race_Ethnicity))
  valid_contrasts <- Filter(function(nm) all(contrasts_def[[nm]] %in% present_grps),
                            names(contrasts_def))
  map_dfr(ba_models, function(model) {
    ok   <- is.finite(data[[model]]) & is.finite(data$Age_interview) & is.finite(data$w)
    base <- data[ok, , drop = FALSE]
    map_dfr(valid_contrasts, function(contrast_name) {
      grps <- contrasts_def[[contrast_name]]
      keep <- as.character(base$Race_Ethnicity) %in% grps
      pred <- base[[model]][keep]; age <- base$Age_interview[keep]
      ww   <- base$w[keep];        grp <- as.character(base$Race_Ethnicity)[keep]
      g1 <- which(grp == grps[1]); g2 <- which(grp == grps[2])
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
      lo <- unname(quantile(bb, 0.025)); hi <- unname(quantile(bb, 0.975))
      pb <- 2 * min((1 + sum(bb <= 0)) / (length(bb) + 1),
                    (1 + sum(bb >= 0)) / (length(bb) + 1))
      tibble(Sample = sample_label, Model = model, Contrast = contrast_name,
             CCC1 = as.numeric(ccc1), CCC2 = as.numeric(ccc2),
             delta_CCC = as.numeric(ccc1 - ccc2),
             ci_lo = as.numeric(lo), ci_hi = as.numeric(hi),
             p = as.numeric(min(pb, 1)), sig_ci = !between(0, lo, hi))
    })
  })
}


# -- 3. Specifications --------------------------------------------------------

base_cov   <- "CDX_Cog + Age_interview + Sex + ID_Education + Euler"
health_cov <- "CDX_Hypertension + IMH_Diabetes + IMH_HighCholesterol + IMH_Stroke + OM_BMI"
ses_cov    <- "ADI_NatRank + log_income"

specs <- list(
  S0_primary    = list(rows = TRUE,                         covars = base_cov),
  S1_cu_only    = list(rows = quote(CDX_Cog == "Normal"),
                       covars = "Age_interview + Sex + ID_Education + Euler"),
  S2_health     = list(rows = quote(complete.cases(CDX_Hypertension, IMH_Diabetes,
                                                   IMH_HighCholesterol, IMH_Stroke, OM_BMI)),
                       covars = paste(base_cov, "+", health_cov)),
  S3_health_ses = list(rows = quote(complete.cases(CDX_Hypertension, IMH_Diabetes,
                                                   IMH_HighCholesterol, IMH_Stroke, OM_BMI,
                                                   ADI_NatRank, log_income)),
                       covars = paste(base_cov, "+", health_cov, "+", ses_cov)),
  S4_age_50_64  = list(rows = quote(Age_interview < 65),  covars = base_cov),
  S5_age_65plus = list(rows = quote(Age_interview >= 65), covars = base_cov),
  S6_female     = list(rows = quote(Sex == "F"),
                       covars = "CDX_Cog + Age_interview + ID_Education + Euler"),
  S7_male       = list(rows = quote(Sex == "M"),
                       covars = "CDX_Cog + Age_interview + ID_Education + Euler")
)

all_ccc <- list(); all_reg <- list(); all_wts <- list()

for (nm in names(specs)) {
  sp  <- specs[[nm]]
  dat <- df |> filter(!!sp$rows) |> mutate(CDX_Cog = droplevels(CDX_Cog))
  cat("\n==", nm, "| N =", nrow(dat), "\n")
  wf <- fit_weights(dat, sp$covars)
  if (is.null(wf)) { cat("  weighting failed - skipped\n"); next }
  dat$w <- wf$w
  all_wts[[nm]] <- wf$ess |> mutate(Spec = nm, Method = wf$method, Covariates = sp$covars,
                                    .before = 1)
  all_reg[[nm]] <- run_group_regressions(dat, nm) |>
    mutate(p_adj = p.adjust(p.value, method = "BH"),
           p_BY  = p.adjust(p.value, method = "BY"))
  set.seed(42)
  all_ccc[[nm]] <- run_ccc_bootstrap(dat, nm) |>
    mutate(p_adj = p.adjust(p, method = "BH"),
           p_BY  = p.adjust(p, method = "BY"))
}

sens_ccc <- bind_rows(all_ccc)
sens_reg <- bind_rows(all_reg)
sens_wts <- bind_rows(all_wts)


# -- 4. Reproduction check: S0 must equal 02's saved results ------------------

chk <- function(a, b, cols) max(abs(as.matrix(a[cols]) - as.matrix(b[cols])))
main_ccc <- read_csv("results/stats_ccc_ipw.csv", show_col_types = FALSE)
main_reg <- read_csv("results/stats_reg_ipw.csv", show_col_types = FALSE)
d_ccc <- chk(filter(sens_ccc, Sample == "S0_primary"), main_ccc,
             c("delta_CCC", "ci_lo", "ci_hi", "p", "p_adj"))
d_reg <- chk(filter(sens_reg, Sample == "S0_primary"), main_reg,
             c("estimate", "conf.low", "conf.high", "p.value", "p_adj"))
cat("\nReproduction check vs 02: max |diff| CCC =", d_ccc, "| Bias/MAE =", d_reg, "\n")
if (d_ccc > 1e-10 || d_reg > 1e-10) stop("S0 does not reproduce 02 - do not use these results.")

write_csv(sens_ccc, "results/sensitivity_ccc.csv")
write_csv(sens_reg, "results/sensitivity_reg.csv")
write_csv(sens_wts, "results/sensitivity_weights.csv")


# -- 5. BAG-clinical associations --------------------------------------
# Does the brain-age gap separate impaired from unimpaired participants (and
# track MMSE) equally well in each group? Unweighted; adjusted for age, sex,
# education, Euler; HC3 SE. Within-group slopes from a nested parameterization;
# group differences in slope from the interaction model (vs White). BH across
# all interaction terms for each predictor.

bag_clinical <- map_dfr(c("Impaired", "MMSE_Total"), function(pred) {
  map_dfr(ba_models, function(model) {
    bag_col <- bag_of(model)
    sub <- df |> filter(!is.na(.data[[bag_col]]), !is.na(.data[[pred]]))
    sub$Race_Ethnicity <- relevel(droplevels(sub$Race_Ethnicity), ref = ref_group)
    adj <- "+ Age_interview + Sex + ID_Education + Euler"
    nested <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity + Race_Ethnicity:", pred, adj)),
                 data = sub)
    inter  <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity *", pred, adj)), data = sub)
    within <- robust_tidy(nested, vcovHC(nested, type = "HC3")) |>
      filter(str_detect(term, paste0(":", pred, "$"))) |>
      mutate(Group = str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), Type = "within_group")
    diffs  <- robust_tidy(inter, vcovHC(inter, type = "HC3")) |>
      filter(str_detect(term, paste0(":", pred, "$"))) |>
      mutate(Group = paste0(str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), "_minus_WA"),
             Type = "difference_vs_WA")
    bind_rows(within, diffs) |>
      mutate(Predictor = pred, Model = model,
             N = nrow(sub), .before = 1) |>
      select(Predictor, Model, N, Type, Group, estimate, conf.low, conf.high, p.value)
  })
}) |>
  group_by(Predictor, Type) |>
  mutate(p_adj = p.adjust(p.value, method = "BH")) |>
  ungroup()

write_csv(bag_clinical, "results/bag_clinical.csv")


# -- 6. Compact summary: which group differences survive each spec ------------

summary_tbl <- sens_ccc |>
  mutate(Model = str_remove(Model, "_BA$"),
         cell  = sprintf("%+.3f%s", delta_CCC, if_else(p_adj < .05, "*", ""))) |>
  select(Sample, Model, Contrast, cell) |>
  pivot_wider(names_from = Sample, values_from = cell) |>
  arrange(Contrast, Model)
write_csv(summary_tbl, "results/sensitivity_ccc_summary.csv")
print(summary_tbl, n = Inf, width = Inf)

cat("\nDone (sensitivity). Results -> results/sensitivity_*.csv, results/bag_clinical.csv\n")
