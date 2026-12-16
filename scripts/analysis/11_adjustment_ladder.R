# =============================================================================
# Adjustment ladder (Dec 14). The same comparisons re-estimated as
# adjustments are added CUMULATIVELY (each rung keeps everything below it):
#   R0 Raw: unmatched, uncorrected brain age, whole groups
#   R1 Matched on age, sex, Euler (Primary pairs), uncorrected brain age
#   R2 + scanner offset correction  (= Primary)
#   R3 + education and cognitive diagnosis in the matching model
#   R4 + vascular health and log WMH (on top of R3)
#   R5 cognitively unimpaired only, matched as R4 (diagnosis dropped: constant)
# Rungs 1-2 correct measurement; rungs 3-5 adjust for possible explanations.
# Metrics: CCC, bias, MAE, r, RMSE (perf5). Matched rungs: paired bootstrap on
# complete pairs; R0: independent bootstrap within each group.
# NB = 10,000 resamples, as elsewhere. Matching: logit caliper as Primary.
# Setup: evaluates 03_primary_analysis.R lines 19-232 (writes nothing).
# Output: results_simplified/adjustment_ladder.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))
NB <- 10000

raw <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE) |> select(Med_ID, all_of(ba_models))
swap_raw <- function(d) { d <- d |> select(-all_of(ba_models)) |> left_join(raw, by = "Med_ID")
  for (m in ba_models) d[[bag_of(m)]] <- d[[m]] - d$Age_interview; d }
perf5 <- function(pred, age) { bag <- pred - age
  c(CCC = ccc(pred, age), r = cor(pred, age), Bias = mean(bag), MAE = mean(abs(bag)), RMSE = sqrt(mean(bag^2))) }
mp <- function(d, cov, lab) match_pairs(d, cov, lab, link = "linear.logit")$matched

hw <- df |> filter(if_all(all_of(c(health_vars, "log_WMH", "ID_Education")), ~ !is.na(.x)))
edu <- "+ ID_Education + CDX_Cog"; hv <- paste("+", paste(health_vars, collapse = " + "), "+ log_WMH")
rungs <- list(
  R1 = map(P$matched, swap_raw),
  R2 = P$matched,
  R3 = mp(df, paste(min_cov, edu), "R3"),
  R4 = mp(hw, paste(min_cov, edu, hv), "R4"),
  R5 = mp(hw |> filter(CDX_Cog == "Normal"), paste(min_cov, "+ ID_Education", hv), "R5"))

boot_matched <- function(matched, rung) imap_dfr(matched, function(d, nm) map_dfr(ba_models, function(model) {
  a <- pair_arrays(d, nm, model); s <- perf5(a$p1, a$a1) - perf5(a$p2, a$a2)
  bm <- vapply(seq_len(NB), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
    perf5(a$p1[i], a$a1[i]) - perf5(a$p2[i], a$a2[i]) }, numeric(5))
  tibble(Rung = rung, Pair = nm, Model = model, N = a$n, Metric = names(s), Difference = unname(s),
         ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975))
}))
boot_raw <- function(d0) imap_dfr(pairs_def, function(g, nm) map_dfr(ba_models, function(model) {
  d <- d0 |> filter(is.finite(.data[[model]]))
  x1 <- d |> filter(Race_Ethnicity == g[1]); x2 <- d |> filter(Race_Ethnicity == g[2])
  s <- perf5(x1[[model]], x1$Age_interview) - perf5(x2[[model]], x2$Age_interview)
  bm <- vapply(seq_len(NB), function(b) { i <- sample.int(nrow(x1), replace = TRUE); j <- sample.int(nrow(x2), replace = TRUE)
    perf5(x1[[model]][i], x1$Age_interview[i]) - perf5(x2[[model]][j], x2$Age_interview[j]) }, numeric(5))
  tibble(Rung = "R0", Pair = nm, Model = model, N = min(nrow(x1), nrow(x2)), Metric = names(s), Difference = unname(s),
         ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975))
}))

set.seed(42)
lad <- bind_rows(boot_raw(swap_raw(df)), imap_dfr(rungs, boot_matched)) |>
  mutate(excl0 = ci_lo > 0 | ci_hi < 0)
write_csv(lad, file.path(OUT, "adjustment_ladder.csv"))

# Check: R2 point estimates reproduce the Primary results (CCC; r/RMSE)
pc <- read_csv(file.path(OUT, "primary_ccc.csv"), show_col_types = FALSE)
j <- inner_join(lad |> filter(Rung == "R2", Metric == "CCC"), pc, by = c("Pair", "Model"))
logln("Check R2 CCC vs primary_ccc.csv: max |diff| = ", signif(max(abs(j$Difference - j$delta_CCC)), 3))
stopifnot(nrow(j) == 18, max(abs(j$Difference - j$delta_CCC)) < 1e-10)
logln("Pairs by rung (brainageR):")
print(lad |> filter(Metric == "CCC", Model == "brainageR_BA") |> select(Rung, Pair, N) |> pivot_wider(names_from = Pair, values_from = N))
