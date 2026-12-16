# =============================================================================
# Brain Age Analysis - WITHIN-SCANNER ANALYSES
# =============================================================================
# Baseline scanner comes from the Braskie Lab RP 8 MRI files in _new_imaging/,
# linked in scanner_baseline_lookup.csv (all 2,898 analysis IDs matched).
# Every African American participant was scanned on Vida1, so scanner cannot
# be a covariate in the full sample. Instead:
#   V. Vida1 only: all three pairs, re-matched within Vida1.
#   K. Skyra only: MA vs WA (no AA on Skyra), re-matched within Skyra.
#   S. Full sample, MA vs WA only, scanner added to the matching model.
# Setup, data prep, the matched pipeline and the S0 reproduction check are
# copied verbatim from archive/first_revision/06_additional_analyses.R (lines 20-203).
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

dir.create("results", showWarnings = FALSE)
log_lines <- character()
logln <- function(...) { m <- paste0(...); log_lines <<- c(log_lines, m); cat(m, "\n") }


# -- 1. Analytic sample (same as 04) + extra variables ------------------------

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



# -- Scanner ------------------------------------------------------------------

scan <- read_csv("data/scanner_baseline_lookup.csv", show_col_types = FALSE) |>
  select(Med_ID, Scanner)
df <- df |> left_join(scan, by = "Med_ID")
if (any(is.na(df$Scanner))) stop("Missing scanner for some analysis IDs.")
logln("Baseline scanner by group:")
log_lines <- c(log_lines, capture.output(print(table(df$Race_Ethnicity, df$Scanner))))

# V. Vida1 only, all pairs
dV <- df |> filter(Scanner == "Vida1")
mV <- match_pairs(dV, base_cov, "V_vida1_only"); all_sizes$V <- mV$sizes
rV <- analyze_matched(mV$matched, "V_vida1_only")

# K and S: MA vs WA only
pairs_all <- pairs_def
pairs_def <- pairs_all["MA_vs_WA"]
dK <- df |> filter(Scanner == "Skyra")
mK <- match_pairs(dK, base_cov, "K_skyra_only_MA_WA"); all_sizes$K <- mK$sizes
rK <- analyze_matched(mK$matched, "K_skyra_only_MA_WA")
mS <- match_pairs(df |> filter(Race_Ethnicity != "AfricanAmerican"),
                  paste(base_cov, "+ Scanner"), "S_full_scanner_cov_MA_WA")
all_sizes$S <- mS$sizes
rS <- analyze_matched(mS$matched, "S_full_scanner_cov_MA_WA")
pairs_def <- pairs_all

# W. Scanner effect on the brain-age gap within WA and MA (both scanners present)
scan_eff <- map_dfr(c("WhiteAmerican", "MexicanAmerican"), function(g) {
  map_dfr(ba_models, function(model) {
    d <- df |> filter(Race_Ethnicity == g)
    f <- lm(as.formula(paste(bag_of(model), "~ Scanner + CDX_Cog + Age_interview + Sex + ID_Education + Euler")), data = d)
    ct <- coeftest(f, vcov = vcovHC(f, type = "HC3"))["ScannerVida1", ]
    tibble(Group = g, Model = model, N = nrow(d), Vida1_minus_Skyra = ct[1],
           SE = ct[2], p.value = ct[4])
  })
}) |> mutate(p_adj = p.adjust(p.value, method = "BH"))
write_csv(scan_eff, "results/scanner_effect_within_group.csv")

write_csv(bind_rows(rV$ccc, rK$ccc, rS$ccc), "results/scanner_ccc.csv")
write_csv(bind_rows(rV$reg, rK$reg, rS$reg), "results/scanner_reg.csv")
write_csv(bind_rows(all_sizes), "results/scanner_matched_samples.csv")
writeLines(c(paste("Run:", Sys.time()), R.version.string, "", log_lines),
           "results/scanner_run_log.txt")
cat("\nDone (within-scanner analyses).\n")
