# =============================================================================
# ComBat harmonization sensitivity analysis (Dec 11).
# Reuses 03_primary_analysis.R lines 19-232 (setup, S0 check, primary + check).
# Brain age: sva::ComBat (Johnson et al., 2007) on the six UNCORRECTED brain-age
#   outputs; batch = baseline scanner (Skyra / Vida1); ref.batch = Skyra (Skyra
#   values unchanged); protected covariates = ns(age, 3) + sex + race/ethnicity +
#   cognitive diagnosis + education + Euler (race protected, otherwise ComBat
#   would remove the AA difference, since AA are all on Vida1).
#   Standard ComBat (location + scale, parametric EB).
#   Then the primary minimal matching analysis is rerun on each.
# IDPs: ComBat across 68 regional thicknesses + meta-ROI + brain volume/ICV
#   + hippocampus/ICV, same design; mean thickness recomputed from harmonized
#   regions; age-association comparison on the primary matched pairs.
# Outputs: results_simplified/combat_*.csv, idp_age_assoc_combat.csv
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
AGE_GAP_MAX <- 1.5; EULER_MAX <- 100; CAT12_MIN <- 0.80
SENTINELS <- c(9999, -9999, -999999, -777777, -888888, 8888, -8888)
CLIN_FILE <- "../../_misc_data/RP_HD_7_Clinical.csv"
R225_DIR  <- "../../_misc_data/request-225"

dir.create("results_sc", showWarnings = FALSE)
log_lines <- character()
logln <- function(...) { m <- paste0(...); log_lines <<- c(log_lines, m); cat(m, "\n") }


# -- 1. Analytic sample (same as 04) + extra variables ------------------------

df <- read_csv("merged_brainAge_clinical_scannercorr.csv", show_col_types = FALSE) |>
  mutate(
    Race_Ethnicity = factor(Race_Ethnicity,
                            levels = c("WhiteAmerican", "AfricanAmerican", "MexicanAmerican")),
    CDX_Cog      = factor(CDX_Cog, levels = c("Normal", "MCI", "Dementia")),
    Sex          = factor(Sex),
    ID_Education = as.numeric(ID_Education)
  ) |>
  mutate(across(all_of(ba_models), ~ . - Age_interview,
                .names = "{str_remove(.col, '_BA$')}_BAG"))

euler <- read_csv("HABS_Euler_Combined.csv", show_col_types = FALSE) |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subject)), Euler = Euler_Number)
cat12 <- readxl::read_excel("HABSHD_CAT12_Grades.xlsx", sheet = "Sheet2") |>
  transmute(Med_ID = as.numeric(sub("^sub-", "", HABS_subID)), CAT12 = CAT12_Grade)

df <- df |>
  filter(abs(Age_scan - Age_interview) <= AGE_GAP_MAX) |>
  filter(!(Race_Ethnicity == "MexicanAmerican" & ID_Hispanic != 2)) |>
  left_join(euler, by = "Med_ID") |>
  left_join(cat12, by = "Med_ID") |>
  filter(!is.na(Euler), !is.na(CAT12), Euler <= EULER_MAX, CAT12 >= CAT12_MIN)
stopifnot(nrow(df) == 2898)

clin <- read_csv(CLIN_FILE, show_col_types = FALSE, guess_max = 7000) |>
  filter(Visit_ID == 1) |>
  select(Med_ID, Visit_Date, Interview_Language,
         MMSE_Total, SEVLT_DR_Total, CDR_Sum, Trails_B_Time) |>
  mutate(across(c(Interview_Language, MMSE_Total, SEVLT_DR_Total, CDR_Sum, Trails_B_Time),
                ~ replace(.x, .x %in% SENTINELS, NA)),
         Visit_Date = as.Date(as.numeric(Visit_Date), origin = "1899-12-30"))
stopifnot(!anyDuplicated(clin$Med_ID))

wmh_files <- list.files(R225_DIR, pattern = "^HD 1 .*\\.csv$", full.names = TRUE)
wmh_raw <- map_dfr(wmh_files, ~ read_csv(.x, show_col_types = FALSE,
                                         col_types = cols(.default = "c"))) |>
  transmute(Med_ID = as.numeric(Med_ID),
            WMH = suppressWarnings(as.numeric(`02_WMH_Volume_Raw`))) |>
  mutate(WMH = replace(WMH, WMH %in% SENTINELS, NA))
dup_wmh <- wmh_raw$Med_ID[duplicated(wmh_raw$Med_ID)]
logln("WMH: duplicated Med_IDs in Request 225 (first kept): ", paste(dup_wmh, collapse = ", "))
wmh <- wmh_raw |> distinct(Med_ID, .keep_all = TRUE)

df <- df |>
  left_join(clin, by = "Med_ID") |>
  left_join(wmh, by = "Med_ID") |>
  mutate(log_WMH  = log1p(WMH),
         Spanish  = as.integer(Interview_Language == 2),
         visit_year = as.numeric(format(Visit_Date, "%Y")))
stopifnot(nrow(df) == 2898)


# -- 2. Matched pipeline (copied from 05, split into match / analyze) ---------

ccc <- function(pred, age) {
  2 * cov(pred, age) * (length(age) - 1) / length(age) /
    (var(pred) * (length(pred) - 1) / length(pred) +
       var(age) * (length(age) - 1) / length(age) + (mean(pred) - mean(age))^2)
}

match_pairs <- function(data, covars, label, link = "logit") {   # "logit" = probability scale (S0 reproduction); specs use "linear.logit"
  f <- as.formula(paste("trt ~", covars))
  matched <- list(); sizes <- list()
  for (nm in names(pairs_def)) {
    g <- pairs_def[[nm]]
    d <- data |> filter(Race_Ethnicity %in% g) |>
      mutate(trt = as.integer(Race_Ethnicity == g[1]),
             CDX_Cog = droplevels(CDX_Cog))
    m <- matchit(f, data = d, method = "nearest", distance = "glm", link = link,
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
  list(matched = matched, sizes = bind_rows(sizes))
}

# Complete matched pairs for one model, focal first: aligned vectors
pair_arrays <- function(d, nm, model) {
  g <- pairs_def[[nm]]
  w <- d |> filter(is.finite(.data[[model]])) |>
    group_by(subclass) |> filter(n() == 2) |> ungroup() |>
    mutate(focal = Race_Ethnicity == g[1]) |>
    arrange(subclass, desc(focal))
  f1 <- w |> filter(focal); f2 <- w |> filter(!focal)
  stopifnot(identical(as.character(f1$subclass), as.character(f2$subclass)))
  list(p1 = f1[[model]], a1 = f1$Age_interview,
       p2 = f2[[model]], a2 = f2$Age_interview, n = nrow(f1))
}

analyze_matched <- function(matched, label) {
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
    map_dfr(ba_models, function(model) {
      a <- pair_arrays(d, nm, model)
      obs <- ccc(a$p1, a$a1) - ccc(a$p2, a$a2)
      bv  <- vapply(seq_len(n_boot), function(b) {
        i <- sample.int(a$n, a$n, replace = TRUE)
        ccc(a$p1[i], a$a1[i]) - ccc(a$p2[i], a$a2[i])
      }, numeric(1))
      lo <- unname(quantile(bv, .025)); hi <- unname(quantile(bv, .975))
      pb <- 2 * min((1 + sum(bv <= 0)) / (n_boot + 1), (1 + sum(bv >= 0)) / (n_boot + 1))
      tibble(Spec = label, Pair = nm, Model = model, N_pairs = a$n,
             CCC_focal = ccc(a$p1, a$a1), CCC_comparison = ccc(a$p2, a$a2),
             delta_CCC = obs, ci_lo = lo, ci_hi = hi, p = min(pb, 1))
    })
  }) |>
    mutate(p_adj = p.adjust(p, method = "BH"),
           p_BY  = p.adjust(p, method = "BY"))
  list(reg = stats_reg, ccc = stats_ccc)
}

base_cov <- "CDX_Cog + Age_interview + Sex + ID_Education + Euler"
all_sizes <- list()


# -- 3. S0 reproduction check -------------------------------------------------

m0 <- match_pairs(df, base_cov, "S0_primary"); all_sizes$S0 <- m0$sizes
r0 <- analyze_matched(m0$matched, "S0_primary")
chk <- function(a, b, cols) max(abs(as.matrix(a[cols]) - as.matrix(b[cols])))
d_ccc <- chk(r0$ccc, read_csv("results_sc/matched_stats_ccc.csv", show_col_types = FALSE),
             c("delta_CCC", "ci_lo", "ci_hi", "p", "p_adj", "N_pairs"))
d_reg <- chk(r0$reg, read_csv("results_sc/matched_stats_reg.csv", show_col_types = FALSE),
             c("estimate", "conf.low", "conf.high", "p.value", "p_adj"))
logln("Reproduction check vs 04: max |diff| CCC = ", d_ccc, " | Bias/MAE = ", d_reg)
if (d_ccc > 1e-10 || d_reg > 1e-10) stop("S0 does not reproduce 04 - stopping.")



OUT <- "results_simplified"; dir.create(OUT, showWarnings = FALSE)
wout <- function(x, f) write_csv(x, file.path(OUT, f))

# Extra variables: drop Request 225 sentinel IDs; health comorbidities (as in 05)
df <- df |> filter(Med_ID != 9999)
health_vars <- c("CDX_Hypertension", "IMH_Diabetes", "IMH_HighCholesterol", "IMH_Stroke", "OM_BMI")
hc <- read_csv(CLIN_FILE, show_col_types = FALSE, guess_max = 7000) |>
  filter(Visit_ID == 1) |> select(Med_ID, all_of(health_vars)) |>
  mutate(across(-Med_ID, ~ replace(.x, .x %in% SENTINELS, NA)),
         OM_BMI = replace(OM_BMI, OM_BMI < 12 | OM_BMI > 80, NA))
df <- df |> left_join(hc, by = "Med_ID")
stopifnot(nrow(df) == 2898)
scan <- read_csv("scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner)
df <- df |> left_join(scan, by = "Med_ID")

min_cov <- "Age_interview + Sex + Euler"
sizes <- list()
run <- function(data, covars, label) {
  m <- match_pairs(data, covars, label, link = "linear.logit"); sizes[[label]] <<- m$sizes
  c(analyze_matched(m$matched, label), list(matched = m$matched))
}

# -- PRIMARY ------------------------------------------------------------------
P <- run(df, min_cov, "P_primary")
ref20 <- read_csv("results_simplified/matching_robustness_metrics.csv", show_col_types = FALSE) |> filter(Spec == "M_logit02", Metric == "CCC")
chk_ret <- with(inner_join(P$ccc, ref20, by = c("Pair", "Model")), max(abs(c(delta_CCC - Difference, N_pairs - N_focal, nrow(ref20) - 18))))
logln("Primary (logit caliper) vs 02_matching_robustness M_logit02: max |diff| = ", chk_ret)
if (chk_ret > 1e-10) stop("Primary does not reproduce the logit-caliper match in 20.")

library(sva)
stopifnot(all(df$Scanner %in% c("Skyra", "Vida1")), !anyNA(df[c("ID_Education", "CDX_Cog", "Euler", "Sex")]))
mod <- model.matrix(~ splines::ns(Age_interview, 3) + Sex + Race_Ethnicity + CDX_Cog + ID_Education + Euler, data = df)
stopifnot(nrow(mod) == nrow(df))

# -- Brain age ------------------------------------------------------------------
raw <- read_csv("merged_brainAge_clinical.csv", show_col_types = FALSE) |> select(Med_ID, all_of(ba_models))
stopifnot(!anyDuplicated(raw$Med_ID))
X <- t(as.matrix(left_join(df |> select(Med_ID), raw, by = "Med_ID")[ba_models]))
cb <- list(
  CB_combat          = ComBat(X, batch = df$Scanner, mod = mod, par.prior = TRUE, ref.batch = "Skyra"))
# A mean.only = TRUE variant was dropped: with ref.batch it removed only 0.08-0.27 yr
# (all positive) against true shifts of -1.4 to +2.2, i.e. it did not behave as intended.
sky <- df$Scanner == "Skyra"; vida <- !sky
stopifnot(max(abs(cb$CB_combat[, sky] - X[, sky]), na.rm = TRUE) < 1e-8)   # reference batch untouched

off <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE) |> filter(!Varying, Groups == "WhiteAmerican+MexicanAmerican") |> select(Model, offset_08 = b_vida)
shift <- imap_dfr(cb, function(Y, nm) tibble(Version = nm, Model = ba_models,
  mean_shift = -rowMeans(Y[, vida] - X[, vida], na.rm = TRUE),             # amount removed from Vida
  sd_ratio_after_over_before = apply(Y[, vida], 1, sd, na.rm = TRUE) / apply(X[, vida], 1, sd, na.rm = TRUE))) |>
  left_join(off, by = "Model")
wout(shift, "combat_shift.csv")
print(as.data.frame(shift |> mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

cb_res <- imap(cb, function(Y, nm) {
  d <- df; for (m in ba_models) d[[m]] <- Y[m, ]
  d <- d |> mutate(across(all_of(ba_models), ~ . - Age_interview, .names = "{str_remove(.col, '_BA$')}_BAG"))
  run(d, min_cov, nm)
})
wout(bind_rows(map(cb_res, "ccc")), "combat_ccc.csv"); wout(bind_rows(map(cb_res, "reg")), "combat_reg.csv")
wout(bind_rows(sizes[names(cb)]), "combat_sizes.csv")

# r / RMSE for standard ComBat (same function as 12)
set.seed(42)
perf2 <- function(pred, age) { bag <- pred - age; c(r = cor(pred, age), RMSE = sqrt(mean(bag^2))) }
cb_metrics <- imap_dfr(cb_res$CB_combat$matched, function(d, nm) map_dfr(ba_models, function(model) {
  a <- pair_arrays(d, nm, model); s1 <- perf2(a$p1, a$a1); s2 <- perf2(a$p2, a$a2)
  bm <- vapply(seq_len(n_boot), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
    perf2(a$p1[i], a$a1[i]) - perf2(a$p2[i], a$a2[i]) }, numeric(2))
  tibble(Pair = nm, Model = model, N_pairs = a$n, Metric = names(s1), Difference = unname(s1 - s2),
         ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975))
}))
wout(cb_metrics, "combat_r_rmse.csv")

# -- IDPs ----------------------------------------------------------------
NI <- "../../_new_imaging"
rx <- function(f, sheet) readxl::read_excel(file.path(NI, f), sheet = sheet) |>
  mutate(Med_ID = as.numeric(Med_ID))
wb <- rx("HABS_HD_RP_8_Whole_Brain_Volume_Data_BraskieLab_20260501.xlsx", "Scan 1 Included") |>
  transmute(Med_ID, Scanner_IDP = Scanner_MRI, BrainVol_ICV = as.numeric(BrainSegNotVent) / as.numeric(ICV_HD))
ctr <- rx("HABS_HD_RP_8_CorticalThickness_Data_BraskieLab_20260501.xlsx", "Inclusions - Scan 1") |>
  select(Med_ID, ends_with("_thickavg")) |> mutate(across(-Med_ID, as.numeric))
mr <- rx("HABS_HD_RP_8_CorticalThickness_ATN_MetaROI_Data_BraskieLab_20260501.xlsx", "Scan 1 - Inclusions") |>
  transmute(Med_ID, MetaROI = as.numeric(CorticalThickness_MetaROI))
hp <- rx("HABS_HD_RP_8_Hippocampal_Volume_HippoDeep_Data_BraskieLab_20260501.xlsx", "Scan1 Inclusions") |>
  transmute(Med_ID, Hippo_ICV = (as.numeric(L_hippocampus) + as.numeric(R_hippocampus)) / as.numeric(ICV_HD))
for (x in list(wb, ctr, mr, hp)) stopifnot(!anyDuplicated(x$Med_ID))
regions <- setdiff(names(ctr), "Med_ID")
feats <- c(regions, "MetaROI", "BrainVol_ICV", "Hippo_ICV")
di <- df |> left_join(wb, by = "Med_ID") |> left_join(ctr, by = "Med_ID") |>
  left_join(mr, by = "Med_ID") |> left_join(hp, by = "Med_ID") |>
  mutate(across(all_of(feats), ~ replace(.x, !is.finite(.x) | .x <= 0, NA)))
stopifnot(nrow(di) == 2898)
Z <- t(as.matrix(di[feats]))
Zc <- ComBat(Z, batch = di$Scanner, mod = mod, par.prior = TRUE, ref.batch = "Skyra")
dh <- di; for (f in feats) dh[[f]] <- Zc[f, ]
dh <- dh |> mutate(MeanThick = rowMeans(across(all_of(regions))))
idps <- c("MeanThick", "MetaROI", "BrainVol_ICV", "Hippo_ICV")
# Age-association strength within matched pairs
strength <- function(x, age) -cor(x, age)
idp_compare <- function(matched, cols, label) {
  set.seed(42)
  imap_dfr(matched, function(d, nm) {
    g <- pairs_def[[nm]]
    map_dfr(cols, function(v) {
      w <- d |> filter(is.finite(.data[[v]])) |> group_by(subclass) |> filter(n() == 2) |> ungroup() |>
        mutate(focal = Race_Ethnicity == g[1]) |> arrange(subclass, desc(focal))
      x1 <- w[[v]][w$focal]; a1 <- w$Age_interview[w$focal]
      x2 <- w[[v]][!w$focal]; a2 <- w$Age_interview[!w$focal]; n <- length(x1)
      s1 <- strength(x1, a1); s2 <- strength(x2, a2)
      bv <- vapply(seq_len(n_boot), function(b) { i <- sample.int(n, n, replace = TRUE)
        strength(x1[i], a1[i]) - strength(x2[i], a2[i]) }, numeric(1))
      tibble(Spec = label, Pair = nm, IDP = sub("_raw$", "", v), N_pairs = n,
             r_focal = -s1, r_comparison = -s2, delta_strength = s1 - s2,
             ci_lo = quantile(bv, .025), ci_hi = quantile(bv, .975),
             p = min(1, 2 * min((1 + sum(bv <= 0)) / (n_boot + 1), (1 + sum(bv >= 0)) / (n_boot + 1))))
    })
  }) |> mutate(p_adj = p.adjust(p, "BH"))
}
Pm <- map(P$matched, ~ .x |> left_join(dh |> select(Med_ID, all_of(idps)), by = "Med_ID"))
idp_cb <- idp_compare(Pm, idps, "CB_combat")
wout(idp_cb, "idp_age_assoc_combat.csv")
writeLines(log_lines, file.path(OUT, "combat_run_log.txt"))
cat("Done (ComBat).\n")
