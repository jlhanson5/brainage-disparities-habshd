# =============================================================================
# All five metrics, every specification (Dec 11): paired bootstrap of CCC, r,
# bias, MAE and RMSE, with each group's own value, for Primary, ComBat and all 8
# sensitivity specs. Fills the gaps in the figure gallery (r/RMSE existed only
# for Primary and ComBat; per-group bias/MAE were never saved).
# Setup: evaluates 03_primary_analysis.R lines 19-232 (setup, S0 check, primary + check;
#   writes nothing). Spec samples rebuilt with match_pairs() exactly as in 12/16.
# Bootstrap: n_boot = 10,000 paired resamples; set.seed(42) before each spec, and
#   the same draw order as 12/16 (pair, then model), so Primary and ComBat r/RMSE
#   reproduce primary_r_rmse.csv / combat_r_rmse.csv exactly (checked below).
# Inference: bias/MAE keep their cluster-robust results in *_reg.csv; this file adds
#   bootstrap versions for completeness. BH within Spec x Metric (18 tests), as 12.
# Output: results_simplified/allspec_metrics_boot.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))

# ---- spec samples (as in 12 and 16) -------------------------------------------
hw <- df |> filter(if_all(all_of(c(health_vars, "log_WMH")), ~ !is.na(.x)))
off <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE) |>
  filter(Groups == "WhiteAmerican+MexicanAmerican", !Varying)
dV <- df |> filter(Scanner == "Vida1")
for (i in seq_len(nrow(off))) { v <- off$Model[i]
  dV[[v]] <- dV[[v]] + off$b_vida[i]; dV[[bag_of(v)]] <- dV[[v]] - dV$Age_interview }

library(sva)
mod <- model.matrix(~ splines::ns(Age_interview, 3) + Sex + Race_Ethnicity + CDX_Cog + ID_Education + Euler, data = df)
raw <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE) |> select(Med_ID, all_of(ba_models))
X <- t(as.matrix(left_join(df |> select(Med_ID), raw, by = "Med_ID")[ba_models]))
Y <- ComBat(X, batch = df$Scanner, mod = mod, par.prior = TRUE, ref.batch = "Skyra")
dC <- df; for (m in ba_models) dC[[m]] <- Y[m, ]

mp <- function(d, cov, lab) match_pairs(d, cov, lab, link = "linear.logit")$matched
specs <- list(
  P_primary            = P$matched,
  CB_combat            = mp(dC, min_cov, "CB_combat"),
  E_edu_cog            = mp(df, paste(min_cov, "+ ID_Education + CDX_Cog"), "E_edu_cog"),
  CU_only              = mp(df |> filter(CDX_Cog == "Normal"), min_cov, "CU_only"),
  HW_health_wmh        = mp(hw, paste(min_cov, "+", paste(health_vars, collapse = " + "), "+ log_WMH"), "HW_health_wmh"),
  AGE_50_64            = mp(df |> filter(Age_interview < 65), min_cov, "AGE_50_64"),
  AGE_65plus           = mp(df |> filter(Age_interview >= 65), min_cov, "AGE_65plus"),
  SEX_female           = mp(df |> filter(Sex == "F"), "Age_interview + Euler", "SEX_female"),
  SEX_male             = mp(df |> filter(Sex == "M"), "Age_interview + Euler", "SEX_male"),
  V1_vida1_uncorrected = mp(dV, min_cov, "V1_vida1_uncorrected"))

# ---- bootstrap ------------------------------------------------------------------
perf5 <- function(pred, age) { bag <- pred - age
  c(CCC = ccc(pred, age), r = cor(pred, age), Bias = mean(bag), MAE = mean(abs(bag)), RMSE = sqrt(mean(bag^2))) }
pboot <- function(v) min(1, 2 * min((1 + sum(v <= 0)) / (n_boot + 1), (1 + sum(v >= 0)) / (n_boot + 1)))
res <- imap_dfr(specs, function(matched, sp) {
  set.seed(42)
  t0 <- Sys.time()
  out <- imap_dfr(matched, function(d, nm) map_dfr(ba_models, function(model) {
    a <- pair_arrays(d, nm, model); s1 <- perf5(a$p1, a$a1); s2 <- perf5(a$p2, a$a2)
    bm <- vapply(seq_len(n_boot), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
      perf5(a$p1[i], a$a1[i]) - perf5(a$p2[i], a$a2[i]) }, numeric(5))
    tibble(Spec = sp, Pair = nm, Model = model, N_pairs = a$n, Metric = names(s1),
           Value_focal = unname(s1), Value_comparison = unname(s2), Difference = unname(s1 - s2),
           ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975), p = apply(bm, 1, pboot))
  }))
  logln(sp, ": ", nrow(out), " rows, ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
  out
}) |> group_by(Spec, Metric) |> mutate(p_adj = p.adjust(p, "BH")) |> ungroup()

# ---- reproduction checks ------------------------------------------------------------
tol <- 1e-10
# 1) r/RMSE for Primary and ComBat reproduce 12/16 exactly (same draws)
pr <- read_csv(file.path(OUT, "primary_r_rmse.csv"), show_col_types = FALSE)
cbr <- read_csv(file.path(OUT, "combat_r_rmse.csv"), show_col_types = FALSE)
j1 <- inner_join(res |> filter(Spec == "P_primary"), pr, by = c("Pair", "Model", "Metric"), suffix = c("", ".o"))
j2 <- inner_join(res |> filter(Spec == "CB_combat"), cbr, by = c("Pair", "Model", "Metric"), suffix = c("", ".o"))
d1 <- max(abs(c(j1$Difference - j1$Difference.o, j1$ci_lo - j1$ci_lo.o, j1$ci_hi - j1$ci_hi.o, j1$Value_focal - j1$Value_focal.o)))
d2 <- max(abs(c(j2$Difference - j2$Difference.o, j2$ci_lo - j2$ci_lo.o, j2$ci_hi - j2$ci_hi.o)))
logln("Check r/RMSE vs 12 (Primary): ", nrow(j1), " rows, max |diff| = ", signif(d1, 3))
logln("Check r/RMSE vs 16 (ComBat):  ", nrow(j2), " rows, max |diff| = ", signif(d2, 3))
stopifnot(nrow(j1) == 36, nrow(j2) == 36, d1 < tol, d2 < tol)
# 2) every spec's CCC values and N_pairs reproduce the saved CCC tables (samples identical)
cc <- bind_rows(read_csv(file.path(OUT, "primary_ccc.csv"), show_col_types = FALSE),
                read_csv(file.path(OUT, "supplement_ccc.csv"), show_col_types = FALSE),
                read_csv(file.path(OUT, "combat_ccc.csv"), show_col_types = FALSE))
j3 <- inner_join(res |> filter(Metric == "CCC"), cc, by = c("Spec", "Pair", "Model"), suffix = c("", ".o"))
d3 <- max(abs(c(j3$Value_focal - j3$CCC_focal, j3$Value_comparison - j3$CCC_comparison, j3$Difference - j3$delta_CCC)))
logln("Check CCC vs saved tables: ", nrow(j3), " rows, max |diff| = ", signif(d3, 3),
      "; N_pairs mismatches = ", sum(j3$N_pairs != j3$N_pairs.o))
stopifnot(nrow(j3) == 180, d3 < tol, all(j3$N_pairs == j3$N_pairs.o))
# 3) bias/MAE point differences agree with the regression estimates
rg <- bind_rows(read_csv(file.path(OUT, "primary_reg.csv"), show_col_types = FALSE),
                read_csv(file.path(OUT, "supplement_reg.csv"), show_col_types = FALSE),
                read_csv(file.path(OUT, "combat_reg.csv"), show_col_types = FALSE))
j4 <- inner_join(res |> filter(Metric %in% c("Bias", "MAE")), rg, by = c("Spec", "Pair", "Model", "Metric"))
# The regressions in 12 use every matched participant with a finite brain age (incomplete
# pairs included); the bootstrap uses complete pairs only. So the two must agree exactly
# wherever no pair is broken, and may differ only where some partner is missing.
n_finite <- imap_dfr(specs, function(matched, sp) imap_dfr(matched, function(d, nm)
  tibble(Spec = sp, Pair = nm, Model = ba_models,
         n_rows = vapply(ba_models, function(m) sum(is.finite(d[[m]])), numeric(1)))))
j4 <- j4 |> left_join(n_finite, by = c("Spec", "Pair", "Model")) |>
  mutate(diff = abs(Difference - estimate), broken = n_rows - 2 * N_pairs)
d4 <- max(j4$diff)
logln("Check bias/MAE difference vs regression estimate: ", nrow(j4), " rows, max |diff| = ", signif(d4, 3),
      "; cells with broken pairs = ", sum(j4$broken > 0), "; mismatches in intact cells = ", sum(j4$broken == 0 & j4$diff > 1e-8))
print(as.data.frame(j4 |> arrange(desc(diff)) |> head(6) |>
  select(Spec, Pair, Model, Metric, N_pairs, broken, boot = Difference, reg = estimate, diff)), row.names = FALSE)
stopifnot(nrow(j4) == 360, all(j4$diff[j4$broken == 0] < 1e-8))

write_csv(res, file.path(OUT, "allspec_metrics_boot.csv"))
logln("Wrote allspec_metrics_boot.csv: ", nrow(res), " rows")
