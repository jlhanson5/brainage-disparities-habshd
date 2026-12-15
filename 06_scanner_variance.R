# =============================================================================
# Does the Vida change the SPREAD of brain age (not just its mean)?
# WA + MA only (scanned on both). Residuals from the 08 offset model
# (brain age ~ Vida + CDX_Cog + age + sex + education + Euler + group), then:
#   - residual SD ratio Vida / Skyra, with Brown-Forsythe test (ANOVA on
#     |resid - scanner median|) and a bootstrap CI for the ratio
#   - slope of brain age on age by scanner (compression / expansion)
# Setup lines copied from 03_primary_analysis.R (19-96). Output: results_simplified/scanner_variance.csv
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
scan <- read_csv("scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner)
d <- df |> left_join(scan, by = "Med_ID") |>
  filter(Race_Ethnicity != "AfricanAmerican", Scanner %in% c("Skyra", "Vida1")) |>
  mutate(Vida = as.integer(Scanner == "Vida1"), Race_Ethnicity = droplevels(Race_Ethnicity))
set.seed(42)
res <- map_dfr(ba_models, function(m) {
  x <- d |> filter(is.finite(.data[[m]]), !is.na(CDX_Cog), !is.na(ID_Education))
  f <- lm(as.formula(paste(m, "~ Vida + CDX_Cog + Age_interview + Sex + ID_Education + Euler + Race_Ethnicity")), data = x)
  x$e <- resid(f)
  sdv <- sd(x$e[x$Vida == 1]); sds <- sd(x$e[x$Vida == 0])
  x$z <- abs(x$e - ave(x$e, x$Vida, FUN = median))
  bf <- summary(lm(z ~ Vida, data = x))$coefficients["Vida", ]
  bt <- vapply(1:2000, function(b) { i <- sample.int(nrow(x), replace = TRUE); xi <- x[i, ]
    sd(xi$e[xi$Vida == 1]) / sd(xi$e[xi$Vida == 0]) }, numeric(1))
  # raw spread and age slope by scanner (age range differs by era, so SD of raw BA is descriptive only)
  sl <- lm(as.formula(paste(m, "~ Age_interview * Vida + CDX_Cog + Sex + ID_Education + Euler + Race_Ethnicity")), data = x)
  ct <- coeftest(sl, vcov. = vcovHC(sl, type = "HC3"))
  tibble(Model = m, n_Skyra = sum(x$Vida == 0), n_Vida = sum(x$Vida == 1),
         resid_SD_Skyra = sds, resid_SD_Vida = sdv, SD_ratio = sdv / sds,
         ratio_lo = quantile(bt, .025), ratio_hi = quantile(bt, .975), BF_p = bf[4],
         slope_Skyra = coef(sl)["Age_interview"], slope_diff_Vida = ct["Age_interview:Vida", 1],
         slope_diff_p = ct["Age_interview:Vida", 4],
         ageSD_Skyra = sd(x$Age_interview[x$Vida == 0]), ageSD_Vida = sd(x$Age_interview[x$Vida == 1]))
})
write_csv(res, "results_simplified/scanner_variance.csv")
print(as.data.frame(res |> mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
