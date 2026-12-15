# =============================================================================
# Brain Age Analysis - ADDITIONAL ANALYSES AGREED DEC 11 (R&R)
# =============================================================================
# All on the matched pipeline from 04 (pairwise 1:1 nearest-neighbor PS
# matching, caliper 0.2 SD; re-matched within every subsample).
#
#   A. Scanner proxy  baseline visit in 2021 or later (all AA baselines are
#                     2021-2023; scanner variable not yet available)
#   B. Age test       bootstrap of dCCC(65+) - dCCC(50-64)
#   C. BAG-cognition  MMSE, SEVLT delayed recall, CDR-SB, Trails B (log);
#                     standardized so + = worse; adjusted for language
#   D. Metrics        r, CCC, bias, median error, MAE, RMSE, R2, calibration
#                     slope/intercept, SD of age-adjusted BAG; paired-
#                     bootstrap group differences
#   E. WMH            log WMH volume added to matching (complete cases),
#                     vs. the same sample without it
#
#   S0 reproduction check: primary spec must equal 04 exactly.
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

dir.create("results", showWarnings = FALSE)
log_lines <- character()
logln <- function(...) { m <- paste0(...); log_lines <<- c(log_lines, m); cat(m, "\n") }


# -- 1. Analytic sample (same as 04) + extra variables ------------------------

df <- read_csv("merged_brainAge_clinical.csv", show_col_types = FALSE) |>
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

match_pairs <- function(data, covars, label) {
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
d_ccc <- chk(r0$ccc, read_csv("results/matched_stats_ccc.csv", show_col_types = FALSE),
             c("delta_CCC", "ci_lo", "ci_hi", "p", "p_adj", "N_pairs"))
d_reg <- chk(r0$reg, read_csv("results/matched_stats_reg.csv", show_col_types = FALSE),
             c("estimate", "conf.low", "conf.high", "p.value", "p_adj"))
logln("Reproduction check vs 04: max |diff| CCC = ", d_ccc, " | Bias/MAE = ", d_reg)
if (d_ccc > 1e-10 || d_reg > 1e-10) stop("S0 does not reproduce 04 - stopping.")


# -- A. Scanner proxy: baseline visit 2021+ -----------------------------------

logln("Baseline visit year by group:")
log_lines <- c(log_lines, capture.output(print(table(df$visit_year, df$Race_Ethnicity))))
dA <- df |> filter(visit_year >= 2021)
logln("A. 2021+ subsample N = ", nrow(dA), " | ",
      paste(names(table(dA$Race_Ethnicity)), table(dA$Race_Ethnicity), sep = " = ", collapse = ", "))
mA <- match_pairs(dA, base_cov, "A_visit_2021plus"); all_sizes$A <- mA$sizes
rA <- analyze_matched(mA$matched, "A_visit_2021plus")


# -- E. WMH: same complete-case sample with and without log WMH --------------

dE <- df |> filter(!is.na(log_WMH))
logln("E. WMH complete-case N = ", nrow(dE), " | ",
      paste(names(table(dE$Race_Ethnicity)), table(dE$Race_Ethnicity), sep = " = ", collapse = ", "))
mE0 <- match_pairs(dE, base_cov, "E_wmh_sample_base"); all_sizes$E0 <- mE0$sizes
rE0 <- analyze_matched(mE0$matched, "E_wmh_sample_base")
mE1 <- match_pairs(dE, paste(base_cov, "+ log_WMH"), "E_wmh_adjusted"); all_sizes$E1 <- mE1$sizes
rE1 <- analyze_matched(mE1$matched, "E_wmh_adjusted")

write_csv(bind_rows(rA$ccc, rE0$ccc, rE1$ccc), "results/additional_scanner_wmh_ccc.csv")
write_csv(bind_rows(rA$reg, rE0$reg, rE1$reg), "results/additional_scanner_wmh_reg.csv")


# -- B. Age-stratum difference in dCCC ----------------------------------------

mY <- match_pairs(df |> filter(Age_interview < 65),  base_cov, "B_age_50_64"); all_sizes$BY <- mY$sizes
mO <- match_pairs(df |> filter(Age_interview >= 65), base_cov, "B_age_65plus"); all_sizes$BO <- mO$sizes

set.seed(42)
age_test <- map_dfr(names(pairs_def), function(nm) {
  map_dfr(ba_models, function(model) {
    y <- pair_arrays(mY$matched[[nm]], nm, model)
    o <- pair_arrays(mO$matched[[nm]], nm, model)
    dY <- ccc(y$p1, y$a1) - ccc(y$p2, y$a2)
    dO <- ccc(o$p1, o$a1) - ccc(o$p2, o$a2)
    bv <- vapply(seq_len(n_boot), function(b) {
      i <- sample.int(y$n, y$n, replace = TRUE); j <- sample.int(o$n, o$n, replace = TRUE)
      (ccc(o$p1[j], o$a1[j]) - ccc(o$p2[j], o$a2[j])) -
        (ccc(y$p1[i], y$a1[i]) - ccc(y$p2[i], y$a2[i]))
    }, numeric(1))
    pb <- 2 * min((1 + sum(bv <= 0)) / (n_boot + 1), (1 + sum(bv >= 0)) / (n_boot + 1))
    tibble(Pair = nm, Model = model, N_pairs_50_64 = y$n, N_pairs_65plus = o$n,
           dCCC_50_64 = dY, dCCC_65plus = dO, diff_old_minus_young = dO - dY,
           ci_lo = unname(quantile(bv, .025)), ci_hi = unname(quantile(bv, .975)),
           p = min(pb, 1),
           AgeSD_focal_50_64 = sd(y$a1), AgeSD_comp_50_64 = sd(y$a2),
           AgeSD_focal_65plus = sd(o$a1), AgeSD_comp_65plus = sd(o$a2))
  })
}) |>
  mutate(p_adj = p.adjust(p, method = "BH"))
write_csv(age_test, "results/additional_age_interaction.csv")


# -- D. Expanded accuracy metrics on the primary matched pairs ----------------

perf <- function(pred, age) {
  bag <- pred - age
  b_slope <- cov(pred, age) / var(age)
  c(r = cor(pred, age), CCC = ccc(pred, age),
    Bias = mean(bag), MedianError = median(bag), MAE = mean(abs(bag)),
    RMSE = sqrt(mean(bag^2)), R2 = 1 - sum(bag^2) / sum((age - mean(age))^2),
    Slope = b_slope, Intercept = mean(pred) - b_slope * mean(age),
    SD_adjBAG = sqrt(max(var(bag) - cov(bag, age)^2 / var(age), 0)))
}

set.seed(42)
metrics_D <- imap_dfr(m0$matched, function(d, nm) {
  g <- pairs_def[[nm]]
  map_dfr(ba_models, function(model) {
    a  <- pair_arrays(d, nm, model)
    s1 <- perf(a$p1, a$a1); s2 <- perf(a$p2, a$a2)
    bm <- vapply(seq_len(n_boot), function(b) {
      i <- sample.int(a$n, a$n, replace = TRUE)
      perf(a$p1[i], a$a1[i]) - perf(a$p2[i], a$a2[i])
    }, numeric(length(s1)))
    tibble(Pair = nm, Model = model, N_pairs = a$n, Metric = names(s1),
           Focal = g[1], Comparison = g[2],
           Value_focal = unname(s1), Value_comparison = unname(s2),
           Difference = unname(s1 - s2),
           ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975),
           p = apply(bm, 1, function(v)
             min(1, 2 * min((1 + sum(v <= 0)) / (n_boot + 1), (1 + sum(v >= 0)) / (n_boot + 1)))))
  })
}) |>
  group_by(Metric) |>
  mutate(p_adj = p.adjust(p, method = "BH")) |>
  ungroup()
write_csv(metrics_D, "results/additional_metrics_matched.csv")


# -- C. BAG vs. cognition (full sample; standardized, + = worse) --------------

dC <- df |>
  mutate(Impaired     = as.integer(CDX_Cog != "Normal"),
         z_MMSE_worse   = -as.numeric(scale(MMSE_Total)),
         z_SEVLT_worse  = -as.numeric(scale(SEVLT_DR_Total)),
         z_CDRSB_worse  =  as.numeric(scale(CDR_Sum)),
         z_TrailsB_worse = as.numeric(scale(log(Trails_B_Time))))
cog_preds <- c("Impaired", "z_MMSE_worse", "z_SEVLT_worse", "z_CDRSB_worse", "z_TrailsB_worse")

bag_cog <- map_dfr(cog_preds, function(pred) {
  map_dfr(ba_models, function(model) {
    bag_col <- bag_of(model)
    sub <- dC |> filter(!is.na(.data[[bag_col]]), !is.na(.data[[pred]]), !is.na(Spanish))
    sub$Race_Ethnicity <- relevel(droplevels(sub$Race_Ethnicity), ref = "WhiteAmerican")
    adj <- "+ Age_interview + Sex + ID_Education + Euler + Spanish"
    nested <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity + Race_Ethnicity:", pred, adj)), data = sub)
    inter  <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity *", pred, adj)), data = sub)
    tidy_hc <- function(fit) {
      V <- vcovHC(fit, type = "HC3"); ct <- coeftest(fit, vcov. = V); ci <- coefci(fit, vcov. = V)
      tibble(term = rownames(ct), estimate = ct[, 1], conf.low = ci[, 1],
             conf.high = ci[, 2], p.value = ct[, 4])
    }
    bind_rows(
      tidy_hc(nested) |> filter(str_detect(term, paste0(":", pred, "$"))) |>
        mutate(Group = str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), Type = "within_group"),
      tidy_hc(inter) |> filter(str_detect(term, paste0(":", pred, "$"))) |>
        mutate(Group = paste0(str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), "_minus_WA"),
               Type = "difference_vs_WA")
    ) |>
      mutate(Predictor = pred, Model = model, N = nrow(sub), .before = 1) |>
      select(Predictor, Model, N, Type, Group, estimate, conf.low, conf.high, p.value)
  })
}) |>
  group_by(Predictor, Type) |>
  mutate(p_adj = p.adjust(p.value, method = "BH")) |>
  ungroup()
write_csv(bag_cog, "results/additional_bag_cognition.csv")


# -- Sizes + log --------------------------------------------------------------

write_csv(bind_rows(all_sizes), "results/additional_matched_samples.csv")
writeLines(c(paste("Run:", Sys.time()), R.version.string, "", log_lines),
           "results/additional_run_log.txt")
cat("\nDone (additional analyses).\n")
