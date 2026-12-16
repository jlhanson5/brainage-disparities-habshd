# =============================================================================
# Brain Age Analysis - SENSITIVITY ANALYSES ON THE MATCHED PIPELINE
# (R&R, Dec 2026)
# =============================================================================
# Same specifications as archive/first_revision/03_sensitivity.R, but each one re-runs the primary
# matched analysis (scripts/setup/setup_1_reference_matching.R): pairwise 1:1 nearest-neighbor
# propensity matching, caliper 0.2 SD, re-matched within every subsample.
#
#   S0 primary        reproduction check: must equal 04's results exactly
#   S1 cu_only        cognitively unimpaired only
#   S2 health         + hypertension, diabetes, cholesterol,
#                       stroke, BMI in the propensity model
#   S3 health_ses     S2 + area deprivation, log household income
#   S4/S5 age strata  50-64 / 65+
#   S6/S7 sex strata  female / male
#
# BH and BY within each spec (18 CCC tests; 36 Bias/MAE tests).
# Function bodies copied from 04 so S0 can be checked against it.
# BAG-clinical associations are unweighted regressions on the full
# sample and stay in archive/first_revision/03_sensitivity.R.
# =============================================================================

library(tidyverse)
library(MatchIt)
library(cobalt)
library(sandwich)
library(lmtest)

ba_models <- c("ANTS_BA", "brainageR_BA", "ENIGMA_BA",
               "Kaufmann_BA", "Pyment_BA", "USC_BA")
bag_of <- function(model) paste0(str_remove(model, "_BA$"), "_BAG")
pairs_def <- list(
  AA_vs_WA = c("AfricanAmerican", "WhiteAmerican"),
  MA_vs_WA = c("MexicanAmerican", "WhiteAmerican"),
  AA_vs_MA = c("AfricanAmerican", "MexicanAmerican")
)
CALIPER <- 0.2
n_boot  <- 10000

AGE_GAP_MAX <- 1.5
EULER_MAX   <- 100
CAT12_MIN   <- 0.80
CLIN_FILE   <- "data/RP_HD_7_Clinical.csv"
SENTINELS   <- c(9999, -9999, -999999, -777777, -888888, 8888, -8888)

dir.create("results", showWarnings = FALSE)


# -- 1. Analytic sample (same as 03/04) ---------------------------------------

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

clin <- read_csv(CLIN_FILE, show_col_types = FALSE, guess_max = 7000) |>
  filter(Visit_ID == 1) |>
  select(Med_ID, CDX_Hypertension, IMH_Diabetes, IMH_HighCholesterol,
         IMH_Stroke, OM_BMI) |>
  mutate(across(-Med_ID, ~ replace(.x, .x %in% SENTINELS, NA)),
         OM_BMI = replace(OM_BMI, OM_BMI < 12 | OM_BMI > 80, NA))
stopifnot(!anyDuplicated(clin$Med_ID))

df <- df |>
  left_join(clin, by = "Med_ID") |>
  mutate(
    ADI_NatRank = suppressWarnings(as.numeric(ADI_NatRank)),   # GQ/PH/Invalid -> NA
    ADI_NatRank = replace(ADI_NatRank, ADI_NatRank %in% SENTINELS, NA),
    ID_Income   = replace(ID_Income, ID_Income %in% SENTINELS, NA),
    log_income  = log1p(ID_Income)
  )
stopifnot(nrow(df) == 2898)


# -- 2. Matched pipeline (copied from 04) -------------------------------------

ccc <- function(pred, age) {
  2 * cov(pred, age) * (length(age) - 1) / length(age) /
    (var(pred) * (length(pred) - 1) / length(pred) +
       var(age) * (length(age) - 1) / length(age) + (mean(pred) - mean(age))^2)
}

run_matched <- function(data, covars, label) {
  f <- as.formula(paste("trt ~", covars))
  matched <- list(); sizes <- list()

  for (nm in names(pairs_def)) {
    g <- pairs_def[[nm]]
    d <- data |> filter(Race_Ethnicity %in% g) |>
      mutate(trt = as.integer(Race_Ethnicity == g[1]),
             CDX_Cog = droplevels(CDX_Cog))
    m <- matchit(f, data = d, method = "nearest", distance = "glm",
                 ratio = 1, replace = FALSE, caliper = CALIPER)
    bt <- bal.tab(m, stats = "m", binary = "std")$Balance
    s  <- summary(m)$nn
    sizes[[nm]] <- tibble(
      Spec = label, Pair = nm,
      Focal_N = s["All", "Treated"], Focal_matched = s["Matched", "Treated"],
      Comparison_N = s["All", "Control"],
      Focal_pct_retained = 100 * s["Matched", "Treated"] / s["All", "Treated"],
      Max_abs_SMD = max(abs(bt$Diff.Adj[rownames(bt) != "distance"])))
    matched[[nm]] <- match.data(m) |> mutate(Pair = nm)
  }

  stats_reg <- imap_dfr(matched, function(d, nm) {
    g <- pairs_def[[nm]]
    d <- d |> mutate(focal = as.integer(Race_Ethnicity == g[1]))
    map_dfr(ba_models, function(model) {
      bag_col <- bag_of(model)
      sub <- d |> filter(is.finite(.data[[bag_col]]))
      fits <- list(Bias = lm(as.formula(paste(bag_col, "~ focal")), data = sub),
                   MAE  = lm(as.formula(paste0("abs(", bag_col, ") ~ focal")), data = sub))
      map_dfr(names(fits), function(metric) {
        V  <- vcovCL(fits[[metric]], cluster = ~ subclass)
        ct <- coeftest(fits[[metric]], vcov. = V)["focal", ]
        ci <- coefci(fits[[metric]], vcov. = V)["focal", ]
        tibble(Spec = label, Pair = nm, Model = model, Metric = metric,
               estimate = ct[1], conf.low = ci[1], conf.high = ci[2],
               std.error = ct[2], statistic = ct[3], p.value = ct[4])
      })
    })
  }) |>
    mutate(p_adj = p.adjust(p.value, method = "BH"),
           p_BY  = p.adjust(p.value, method = "BY"))

  set.seed(42)
  stats_ccc <- imap_dfr(matched, function(d, nm) {
    g <- pairs_def[[nm]]
    map_dfr(ba_models, function(model) {
      w <- d |> filter(is.finite(.data[[model]])) |>
        group_by(subclass) |> filter(n() == 2) |> ungroup() |>
        mutate(focal = Race_Ethnicity == g[1]) |>
        arrange(subclass, desc(focal))
      f1 <- w |> filter(focal);  f2 <- w |> filter(!focal)
      stopifnot(identical(as.character(f1$subclass), as.character(f2$subclass)))
      p1 <- f1[[model]]; a1 <- f1$Age_interview
      p2 <- f2[[model]]; a2 <- f2$Age_interview
      n  <- nrow(f1)
      obs <- ccc(p1, a1) - ccc(p2, a2)
      bv  <- vapply(seq_len(n_boot), function(b) {
        i <- sample.int(n, n, replace = TRUE)
        ccc(p1[i], a1[i]) - ccc(p2[i], a2[i])
      }, numeric(1))
      lo <- unname(quantile(bv, .025)); hi <- unname(quantile(bv, .975))
      pb <- 2 * min((1 + sum(bv <= 0)) / (n_boot + 1), (1 + sum(bv >= 0)) / (n_boot + 1))
      tibble(Spec = label, Pair = nm, Model = model, N_pairs = n,
             CCC_focal = ccc(p1, a1), CCC_comparison = ccc(p2, a2),
             delta_CCC = obs, ci_lo = lo, ci_hi = hi, p = min(pb, 1))
    })
  }) |>
    mutate(p_adj = p.adjust(p, method = "BH"),
           p_BY  = p.adjust(p, method = "BY"))

  list(sizes = bind_rows(sizes), reg = stats_reg, ccc = stats_ccc)
}


# -- 3. Specifications --------------------------------------------------------

base_cov   <- "CDX_Cog + Age_interview + Sex + ID_Education + Euler"
health_vars <- c("CDX_Hypertension", "IMH_Diabetes", "IMH_HighCholesterol", "IMH_Stroke", "OM_BMI")
health_cov <- paste(health_vars, collapse = " + ")
ses_cov    <- "ADI_NatRank + log_income"

specs <- list(
  S0_primary    = list(rows = quote(TRUE), covars = base_cov),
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

out <- imap(specs, function(sp, nm) {
  dat <- df |> filter(!!sp$rows)
  cat("==", nm, "| N =", nrow(dat), "\n")
  run_matched(dat, sp$covars, nm)
})

sens_sizes <- map_dfr(out, "sizes")
sens_reg   <- map_dfr(out, "reg")
sens_ccc   <- map_dfr(out, "ccc")


# -- 4. Reproduction check: S0 must equal 04's saved results ------------------

chk <- function(a, b, cols) max(abs(as.matrix(a[cols]) - as.matrix(b[cols])))
main_ccc <- read_csv("results/matched_stats_ccc.csv", show_col_types = FALSE)
main_reg <- read_csv("results/matched_stats_reg.csv", show_col_types = FALSE)
d_ccc <- chk(filter(sens_ccc, Spec == "S0_primary"), main_ccc,
             c("delta_CCC", "ci_lo", "ci_hi", "p", "p_adj", "N_pairs"))
d_reg <- chk(filter(sens_reg, Spec == "S0_primary"), main_reg,
             c("estimate", "conf.low", "conf.high", "p.value", "p_adj"))
cat("\nReproduction check vs 04: max |diff| CCC =", d_ccc, "| Bias/MAE =", d_reg, "\n")
if (d_ccc > 1e-10 || d_reg > 1e-10) stop("S0 does not reproduce 04 - do not use these results.")

write_csv(sens_sizes, "results/sensitivity_matched_samples.csv")
write_csv(sens_reg,   "results/sensitivity_matched_reg.csv")
write_csv(sens_ccc,   "results/sensitivity_matched_ccc.csv")

summary_tbl <- sens_ccc |>
  mutate(Model = str_remove(Model, "_BA$"),
         cell  = sprintf("%+.3f%s", delta_CCC, if_else(p_adj < .05, "*", ""))) |>
  select(Spec, Model, Pair, cell) |>
  pivot_wider(names_from = Spec, values_from = cell) |>
  arrange(Pair, Model)
write_csv(summary_tbl, "results/sensitivity_matched_ccc_summary.csv")

cat("\nDone (matched sensitivity).\n")
