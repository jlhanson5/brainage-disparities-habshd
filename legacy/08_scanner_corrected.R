# =============================================================================
# Brain Age Analysis - SCANNER-CORRECTED BRAIN AGE (primary scanner adjustment)
# =============================================================================
# Every African American participant was scanned on Vida1, so scanner cannot
# be a covariate for AA comparisons. Instead:
#   1. In White + Hispanic participants (scanned on both Skyra and Vida1),
#      estimate each algorithm's Vida1 - Skyra offset in brain age, adjusted
#      for cognitive diagnosis, age, sex, education, Euler number and group.
#   2. Subtract that offset from every Vida1 brain age (all groups), recompute
#      the gap, and rerun the primary matched analysis on all 2,898.
# Matching does not use brain age, so the matched pairs are identical to 04.
# Specs:
#   C1  constant offset                         (primary scanner adjustment)
#   C2  age-varying offset (Scanner x age)      (robustness)
#   C3  constant offset at its 95% CI ends      (offset uncertainty)
#   C4  offset estimated in White participants only (robustness)
# Assumption (state it in the paper): the scanner offset is the same in AA
# participants as in White and Hispanic participants. Within-Vida1 results
# (07, Supplement) do not need this assumption.
# Setup, prep, pipeline and S0 check copied verbatim from 06 (lines 20-203).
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



# -- Scanner offsets ----------------------------------------------------------

scan <- read_csv("scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner)
df <- df |> left_join(scan, by = "Med_ID")
if (any(is.na(df$Scanner))) stop("Missing scanner for some analysis IDs.")
AGE_C <- mean(df$Age_interview)
adj <- "+ CDX_Cog + Age_interview + Sex + ID_Education + Euler"

fit_offsets <- function(groups, varying = FALSE) {
  d <- df |> filter(Race_Ethnicity %in% groups) |> mutate(vida = as.integer(Scanner == "Vida1"),
                                                         age_c = Age_interview - AGE_C)
  grp <- if (length(groups) > 1) "+ Race_Ethnicity" else ""
  map_dfr(ba_models, function(model) {
    rhs <- if (varying) paste("vida * age_c + CDX_Cog + Sex + ID_Education + Euler", grp)
           else paste("vida", adj, grp)
    f  <- lm(as.formula(paste(model, "~", rhs)), data = d)
    V  <- vcovHC(f, type = "HC3"); b <- coef(f)
    tibble(Model = model, Groups = paste(groups, collapse = "+"), Varying = varying,
           b_vida = b["vida"], se_vida = sqrt(V["vida", "vida"]),
           b_int = if (varying) b["vida:age_c"] else 0,
           se_int = if (varying) sqrt(V["vida:age_c", "vida:age_c"]) else 0,
           p_int = if (varying) coeftest(f, V)["vida:age_c", 4] else NA_real_)
  })
}
off_const <- fit_offsets(c("WhiteAmerican", "MexicanAmerican"))
off_vary  <- fit_offsets(c("WhiteAmerican", "MexicanAmerican"), varying = TRUE)
off_wa    <- fit_offsets("WhiteAmerican")
write_csv(bind_rows(off_const, off_vary, off_wa), "results/scanner_offsets.csv")
logln("Constant Vida1 - Skyra offsets (WA+MA):")
log_lines <- c(log_lines, capture.output(print(off_const |> select(Model, b_vida, se_vida))))

correct <- function(offsets, shift_se = 0) {
  d <- df
  for (i in seq_len(nrow(offsets))) {
    o <- offsets[i, ]; model <- o$Model
    off <- (o$b_vida + shift_se * o$se_vida) + o$b_int * (d$Age_interview - AGE_C)
    d[[model]] <- d[[model]] - off * (d$Scanner == "Vida1")
    d[[bag_of(model)]] <- d[[model]] - d$Age_interview
  }
  d
}

# Matched sets do not depend on brain age: reuse the S0 matching, swapping in
# corrected brain-age columns by Med_ID.
swap <- function(matched, dcorr) {
  cols <- c("Med_ID", ba_models, map_chr(ba_models, bag_of))
  map(matched, function(m) m |> select(-all_of(cols[-1])) |> left_join(dcorr[cols], by = "Med_ID"))
}
chk0 <- analyze_matched(swap(m0$matched, df), "C0_check")
d0 <- chk(chk0$ccc, r0$ccc, c("delta_CCC", "ci_lo", "ci_hi", "p_adj"))
logln("Swap check (uncorrected columns swapped back in) vs S0: max |diff| = ", d0)
if (d0 > 1e-10) stop("Column swap changes results - stopping.")

specs <- list(
  C1_constant      = correct(off_const),
  C2_age_varying   = correct(off_vary),
  C3_offset_lo95   = correct(off_const, -1.96),
  C3_offset_hi95   = correct(off_const, +1.96),
  C4_offset_WAonly = correct(off_wa))
res <- imap(specs, function(dc, lab) analyze_matched(swap(m0$matched, dc), lab))
write_csv(map_dfr(res, "ccc"), "results/scanner_corrected_ccc.csv")
write_csv(map_dfr(res, "reg"), "results/scanner_corrected_reg.csv")
writeLines(c(paste("Run:", Sys.time()), R.version.string, "", log_lines),
           "results/scanner_corrected_run_log.txt")
cat("\nDone (scanner-corrected brain age).\n")
