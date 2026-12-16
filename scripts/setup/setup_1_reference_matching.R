# =============================================================================
# Brain Age Analysis - PRIMARY ANALYSIS: PAIRWISE PROPENSITY MATCHING
# (R&R, Dec 2026)
# =============================================================================
# Decision (Dec 10): caliper matching is the primary analysis; entropy
# balancing on the full sample (archive/first_revision/02_main_analysis_revision.R) is the
# sensitivity check.
#
# Sample   : same exclusions as 02 (age linkage, Mexican American ancestry,
#            Euler > 100, CAT12 < .80, missing QC) -> N = 2,898
# Matching : MatchIt, separately for each pair (AA-WA, MA-WA, AA-MA);
#            1:1 nearest neighbor on a logistic propensity score, without
#            replacement, caliper = 0.2 SD of the propensity score.
#            Covariates: cognitive dx, age, sex, education, Euler.
#            Focal ("treated") group = first group of each pair; estimand =
#            ATT, i.e. the focal group's members who have a comparable match.
# Outcomes : signed bias, MAE (lm on matched pairs, cluster-robust SE by
#            pair); Lin's CCC (difference bootstrapped by resampling pairs,
#            10,000 resamples).
# Multiple : BH (and BY) across 18 CCC tests and across 36 Bias/MAE tests.
#
# NOTE: the MA-WA match retains ~40% of Mexican American participants (those
# whose education/age overlap with White participants). Report this.
# =============================================================================

library(tidyverse)
library(MatchIt)
library(cobalt)
library(sandwich)
library(lmtest)

set.seed(42)
ba_models <- c("ANTS_BA", "brainageR_BA", "ENIGMA_BA",
               "Kaufmann_BA", "Pyment_BA", "USC_BA")
bag_of <- function(model) paste0(str_remove(model, "_BA$"), "_BAG")
pairs_def <- list(
  AA_vs_WA = c("AfricanAmerican", "WhiteAmerican"),
  MA_vs_WA = c("MexicanAmerican", "WhiteAmerican"),
  AA_vs_MA = c("AfricanAmerican", "MexicanAmerican")
)
match_formula <- trt ~ CDX_Cog + Age_interview + Sex + ID_Education + Euler
CALIPER <- 0.2
n_boot  <- 10000

AGE_GAP_MAX <- 1.5
EULER_MAX   <- 100
CAT12_MIN   <- 0.80

dir.create("results", showWarnings = FALSE)
dir.create("plots",   showWarnings = FALSE)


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

cat("Analytic N =", nrow(df), "\n"); print(table(df$Race_Ethnicity))
stopifnot(nrow(df) == 2898)


# -- 2. Matching, one run per pair --------------------------------------------

ccc <- function(pred, age) {
  2 * cov(pred, age) * (length(age) - 1) / length(age) /
    (var(pred) * (length(pred) - 1) / length(pred) +
       var(age) * (length(age) - 1) / length(age) + (mean(pred) - mean(age))^2)
}

matched <- list(); balance <- list(); sizes <- list()

for (nm in names(pairs_def)) {
  g <- pairs_def[[nm]]
  d <- df |> filter(Race_Ethnicity %in% g) |>
    mutate(trt = as.integer(Race_Ethnicity == g[1]),
           CDX_Cog = droplevels(CDX_Cog))
  m <- matchit(match_formula, data = d, method = "nearest", distance = "glm",
               ratio = 1, replace = FALSE, caliper = CALIPER)

  bt <- bal.tab(m, un = TRUE, stats = c("m", "v"), binary = "std")$Balance
  balance[[nm]] <- bt |> rownames_to_column("Covariate") |>
    filter(Covariate != "distance") |>
    transmute(Pair = nm, Covariate, SMD_unmatched = Diff.Un, SMD_matched = Diff.Adj,
              VarRatio_matched = V.Ratio.Adj)

  s <- summary(m)$nn
  sizes[[nm]] <- tibble(
    Pair = nm, Focal = g[1], Comparison = g[2],
    Focal_N = s["All", "Treated"], Focal_matched = s["Matched", "Treated"],
    Comparison_N = s["All", "Control"], Comparison_matched = s["Matched", "Control"],
    Focal_pct_retained = 100 * s["Matched", "Treated"] / s["All", "Treated"],
    Max_abs_SMD = max(abs(balance[[nm]]$SMD_matched))
  )
  matched[[nm]] <- match.data(m) |> mutate(Pair = nm)

  # Who was dropped: describe focal participants without a match
  kept <- matched[[nm]]$Med_ID
  drop_desc <- d |> filter(trt == 1) |> mutate(Matched = Med_ID %in% kept) |>
    group_by(Matched) |>
    summarise(n = n(), Age = mean(Age_interview), Education = mean(ID_Education),
              Pct_impaired = 100 * mean(CDX_Cog != "Normal"), .groups = "drop") |>
    mutate(Pair = nm, .before = 1)
  sizes[[nm]] <- sizes[[nm]] |>
    mutate(Unmatched_focal_mean_edu = drop_desc$Education[!drop_desc$Matched],
           Matched_focal_mean_edu   = drop_desc$Education[drop_desc$Matched])
}

sizes   <- bind_rows(sizes)
balance <- bind_rows(balance)
write_csv(sizes,   "results/matched_samples.csv")
write_csv(balance, "results/matched_balance.csv")
print(sizes, width = Inf)


# -- 3. Per-group metrics in each matched sample ------------------------------

metrics <- imap_dfr(matched, function(d, nm) {
  map_dfr(ba_models, function(model) {
    bag_col <- bag_of(model)
    d |> filter(is.finite(.data[[model]])) |>
      group_by(Race_Ethnicity) |>
      summarise(N = n(), Bias = mean(.data[[bag_col]]), MAE = mean(abs(.data[[bag_col]])),
                CCC = ccc(.data[[model]], Age_interview),
                r = cor(.data[[model]], Age_interview), Age_SD = sd(Age_interview),
                .groups = "drop") |>
      mutate(Pair = nm, Model = model, .before = 1)
  })
})
write_csv(metrics, "results/matched_metrics.csv")


# -- 4. Bias / MAE: lm on matched pairs, cluster-robust SE by pair ------------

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
      tibble(Pair = nm, Model = model, Metric = metric,
             estimate = ct[1], conf.low = ci[1], conf.high = ci[2],
             std.error = ct[2], statistic = ct[3], p.value = ct[4])
    })
  })
}) |>
  mutate(p_adj = p.adjust(p.value, method = "BH"),
         p_BY  = p.adjust(p.value, method = "BY"))
write_csv(stats_reg, "results/matched_stats_reg.csv")


# -- 5. CCC difference: bootstrap over matched pairs --------------------------
# Only complete pairs (both members have a finite estimate for this model) are
# used, so the pair structure is preserved under resampling.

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
    tibble(Pair = nm, Model = model, N_pairs = n,
           CCC_focal = ccc(p1, a1), CCC_comparison = ccc(p2, a2),
           delta_CCC = obs, ci_lo = lo, ci_hi = hi, p = min(pb, 1))
  })
}) |>
  mutate(p_adj = p.adjust(p, method = "BH"),
         p_BY  = p.adjust(p, method = "BY"))
write_csv(stats_ccc, "results/matched_stats_ccc.csv")


# -- 6. Figure: group differences with 95% CIs --------------------------------

pair_lab <- c(AA_vs_WA = "African American − White",
              MA_vs_WA = "Hispanic − White",
              AA_vs_MA = "African American − Hispanic")
fig_dat <- bind_rows(
  stats_ccc |> transmute(Pair, Model, Metric = "ΔCCC", estimate = delta_CCC,
                         lo = ci_lo, hi = ci_hi, sig = p_adj < .05),
  stats_reg |> transmute(Pair, Model, Metric = paste(Metric, "(yr)"), estimate,
                         lo = conf.low, hi = conf.high, sig = p_adj < .05)
) |>
  mutate(Model = str_remove(Model, "_BA$"),
         Pair = factor(pair_lab[Pair], levels = pair_lab),
         Metric = factor(Metric, levels = c("ΔCCC", "Bias (yr)", "MAE (yr)")))

p <- ggplot(fig_dat, aes(x = estimate, y = Model, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2) +
  geom_point(size = 2.3) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16),
                     labels = c("BH q ≥ .05", "BH q < .05"), name = NULL) +
  facet_grid(Pair ~ Metric, scales = "free_x") +
  labs(x = "Difference (focal − comparison)", y = NULL,
       title = "Group differences in brain age performance (propensity-matched pairs)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", strip.background = element_rect(fill = "grey92"))
ggsave("plots/plot_matched_forest.pdf", p, width = 10, height = 7)


# -- 7. Run log ---------------------------------------------------------------

writeLines(c(
  paste("Run:", Sys.time()), R.version.string,
  paste("MatchIt", packageVersion("MatchIt"), "| cobalt", packageVersion("cobalt")),
  paste("Analytic N =", nrow(df)),
  paste("Caliper =", CALIPER, "SD of propensity score; 1:1 nearest, no replacement"),
  "", capture.output(print(as.data.frame(sizes)))
), "results/matched_run_log.txt")

cat("\nDone (matched primary).\n")
