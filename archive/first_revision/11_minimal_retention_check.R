# =============================================================================
# Retention check for the SIMPLIFIED primary (interview Dec 11, draft A12).
# Minimal adjustment: age, sex, Euler (scan quality); scanner handled by the
# scanner-corrected brain age. Compares:
#   M1  pairwise 1:1 caliper matching on age + sex + Euler
#   R1  full-sample regression (bias, MAE) on age + sex + Euler, HC3
# CCC has no regression analogue (it depends on the age distribution), so R1
# reports bias/MAE only.
# Setup + S0 check copied from archive/first_revision/06_additional_analyses_sc.R (lines 23-206).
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
CLIN_FILE <- "data/RP_HD_7_Clinical.csv"
R225_DIR  <- "data/request-225"

dir.create("results_sc", showWarnings = FALSE)
log_lines <- character()
logln <- function(...) { m <- paste0(...); log_lines <<- c(log_lines, m); cat(m, "\n") }


# -- 1. Analytic sample (same as 04) + extra variables ------------------------

df <- read_csv("data/merged_brainAge_clinical_scannercorr.csv", show_col_types = FALSE) |>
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
d_ccc <- chk(r0$ccc, read_csv("results_sc/matched_stats_ccc.csv", show_col_types = FALSE),
             c("delta_CCC", "ci_lo", "ci_hi", "p", "p_adj", "N_pairs"))
d_reg <- chk(r0$reg, read_csv("results_sc/matched_stats_reg.csv", show_col_types = FALSE),
             c("estimate", "conf.low", "conf.high", "p.value", "p_adj"))
logln("Reproduction check vs 04: max |diff| CCC = ", d_ccc, " | Bias/MAE = ", d_reg)
if (d_ccc > 1e-10 || d_reg > 1e-10) stop("S0 does not reproduce 04 - stopping.")



min_cov <- "Age_interview + Sex + Euler"
m1 <- match_pairs(df, min_cov, "M1_minimal_match")
r1 <- analyze_matched(m1$matched, "M1_minimal_match")
bal <- imap_dfr(m1$matched, function(d, nm) {
  d |> group_by(Race_Ethnicity) |>
    summarise(Pair = nm, n = n(), age = mean(Age_interview), female = mean(Sex %in% c("F", "Female", 2)),
              edu = mean(ID_Education, na.rm = TRUE), impaired = mean(CDX_Cog != levels(CDX_Cog)[1]),
              euler = mean(Euler), .groups = "drop")
})
# R1: regression, all participants
R1 <- imap_dfr(pairs_def, function(g, nm) {
  d <- df |> filter(Race_Ethnicity %in% g) |> mutate(focal = as.integer(Race_Ethnicity == g[1]))
  map_dfr(ba_models, function(model) {
    b <- bag_of(model)
    map_dfr(c(Bias = "", MAE = "abs"), function(fn) {
      y <- if (fn == "abs") paste0("abs(", b, ")") else b
      f <- lm(as.formula(paste(y, "~ focal +", min_cov)), data = d)
      ct <- coeftest(f, vcov = vcovHC(f, type = "HC3"))["focal", ]
      tibble(Spec = "R1_minimal_regression", Pair = nm, Model = model, N = nrow(d),
             estimate = ct[1], conf.low = ct[1] - 1.96 * ct[2], conf.high = ct[1] + 1.96 * ct[2], p.value = ct[4])
    }, .id = "Metric")
  })
}) |> group_by(Spec) |> mutate(p_adj = p.adjust(p.value, "BH")) |> ungroup()
write_csv(bind_rows(m0$sizes, m1$sizes), "results_sc/minimal_retention_sizes.csv")
write_csv(bal, "results_sc/minimal_balance_means.csv")
write_csv(r1$ccc, "results_sc/minimal_match_ccc.csv")
write_csv(bind_rows(r1$reg, R1), "results_sc/minimal_reg.csv")
cat("Done (minimal retention check).\n")
