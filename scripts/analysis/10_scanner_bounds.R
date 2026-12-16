# =============================================================================
# Scanner: tipping-point bounds and a ComBat decomposition (Dec 12).
# Every African American (AA) participant was scanned on the Vida1, so an
# AA-specific scanner effect is not identifiable. Two analyses:
#
# A. Tipping point. On the Primary matched pairs, add a hypothetical AA-only
#    scanner effect to AA brain age: a mean shift delta (years) and a spread
#    factor k (AA residuals around AA's own linear age fit divided by k; k > 1
#    means scanner noise inflated AA spread). Find the delta / k at which each
#    AA difference stops having a 95% CI that excludes 0.
#    Benchmarks: how much the measured Vida1-Skyra offset differs between White
#    and Mexican American participants (results_simplified/scanner_effect_within_group.csv),
#    and the measured Vida/Skyra residual SD ratio (scanner_variance.csv).
#    Bias: delta tipping points are analytic (shifting AA by delta shifts the
#    paired bias difference by delta exactly; CIs from the cluster-robust fit).
#    CCC: grid delta x k with a fixed set of 2,000 paired bootstrap resamples.
#
# B. ComBat decomposition. Manual ComBat-style adjustment (no empirical Bayes;
#    with two batches of 1,700+ and 1,190 shrinkage is negligible; checked against
#    sva::ComBat below). Model per algorithm: raw BA ~ Scanner + ns(age,3) + sex +
#    race + diagnosis + education + Euler (same protected design as 16).
#      C_mean      location only
#      C_full      location + scale, Vida residual SD from all Vida scans (= ComBat)
#      C_scale_ref location + scale, Vida residual SD from White + Mexican American
#                  Vida scans only (scale cannot absorb any AA-specific spread)
#    Matching does not use brain age, so each variant reuses the Primary pairs
#    (P$matched) with brain age swapped in by Med_ID.
#
# Setup: evaluates 03_primary_analysis.R lines 19-232 (writes nothing).
# Outputs: results_simplified/scanner_bounds_{bias,ccc_grid,ccc_tipping}.csv,
#          results_simplified/combat_decomp_ccc.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))
library(sva)

aa_pairs <- c("AA_vs_WA", "AA_vs_MA")
lab <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
         Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")

# ---- benchmarks -------------------------------------------------------------------
wg <- read_csv("results_simplified/scanner_effect_within_group.csv", show_col_types = FALSE) |>
  select(Group, Model, Vida1_minus_Skyra) |> pivot_wider(names_from = Group, values_from = Vida1_minus_Skyra) |>
  mutate(WA_MA_offset_diff = WhiteAmerican - MexicanAmerican)
sv <- read_csv(file.path(OUT, "scanner_variance.csv"), show_col_types = FALSE) |> select(Model, SD_ratio)
logln("Benchmark |WA - MA| Vida1-Skyra offset: max ", round(max(abs(wg$WA_MA_offset_diff)), 2),
      " yr (", lab[wg$Model[which.max(abs(wg$WA_MA_offset_diff))]], ")")

# ---- A1. Bias tipping points (analytic) -----------------------------------------------
reg <- read_csv(file.path(OUT, "primary_reg.csv"), show_col_types = FALSE) |>
  filter(Metric == "Bias", Pair %in% aa_pairs)
bias_tp <- reg |>
  transmute(Pair, Model, estimate, conf.low, conf.high, p_adj,
            # delta (added to AA brain age) that brings the estimate / nearer CI end to 0
            delta_to_zero = -estimate,
            delta_to_ci0  = ifelse(estimate < 0, -conf.high, -conf.low)) |>
  left_join(wg |> select(Model, WA_MA_offset_diff), by = "Model") |>
  mutate(ratio_to_benchmark = abs(delta_to_ci0) / max(abs(wg$WA_MA_offset_diff)),
         excl0 = conf.low > 0 | conf.high < 0)
write_csv(bias_tp, file.path(OUT, "scanner_bounds_bias.csv"))

# ---- A2. CCC grid -------------------------------------------------------------------
ccc_cols <- function(P, A) {               # column-wise CCC, population moments
  mp <- colMeans(P); ma <- colMeans(A)
  vp <- colMeans(P^2) - mp^2; va <- colMeans(A^2) - ma^2
  cv <- colMeans(P * A) - mp * ma
  2 * cv / (vp + va + (mp - ma)^2)
}
deltas <- seq(-4, 4, by = 0.1); ks <- seq(1, 1.5, by = 0.02); NB <- 2000
set.seed(42)
grid <- map_dfr(aa_pairs, function(nm) map_dfr(ba_models, function(model) {
  a <- pair_arrays(P$matched[[nm]], nm, model)
  fit <- lm(a$p1 ~ a$a1); f1 <- fitted(fit); e1 <- resid(fit)
  I <- matrix(sample.int(a$n, a$n * NB, replace = TRUE), a$n)
  A1 <- matrix(a$a1[I], a$n); P2 <- matrix(a$p2[I], a$n); A2 <- matrix(a$a2[I], a$n)
  c2 <- ccc_cols(P2, A2)
  F1 <- matrix(f1[I], a$n); E1 <- matrix(e1[I], a$n)
  map_dfr(ks, function(k) map_dfr(deltas, function(dl) {
    p1 <- f1 + dl + e1 / k
    d0 <- ccc(p1, a$a1) - ccc(a$p2, a$a2)
    bd <- ccc_cols(F1 + dl + E1 / k, A1) - c2
    tibble(Pair = nm, Model = model, delta = dl, k = k, dCCC = d0,
           ci_lo = quantile(bd, .025), ci_hi = quantile(bd, .975))
  }))
}))
write_csv(grid, file.path(OUT, "scanner_bounds_ccc_grid.csv"))

# Sanity: delta = 0, k = 1 reproduces the Primary CCC difference
pc <- read_csv(file.path(OUT, "primary_ccc.csv"), show_col_types = FALSE)
chk <- inner_join(grid |> filter(abs(delta) < 1e-9, k == 1), pc, by = c("Pair", "Model"))
logln("Check grid(0,1) vs primary_ccc.csv: max |diff| = ", signif(max(abs(chk$dCCC - chk$delta_CCC)), 3))
stopifnot(nrow(chk) == 12, max(abs(chk$dCCC - chk$delta_CCC)) < 1e-10)

base <- grid |> filter(abs(delta) < 1e-9, k == 1) |> mutate(excl0 = ci_lo > 0 | ci_hi < 0) |>
  select(Pair, Model, dCCC0 = dCCC, ci_lo0 = ci_lo, ci_hi0 = ci_hi, excl0)
tp1 <- function(v, ok) { i <- which(ok); if (length(i)) v[i[which.min(abs(v[i]))]] else NA_real_ }
ccc_tp <- grid |> left_join(base, by = c("Pair", "Model")) |> filter(excl0) |>
  group_by(Pair, Model, dCCC0, ci_lo0, ci_hi0) |>
  summarise(
    # smallest |delta| (k = 1) at which the CI includes 0 / the point estimate crosses 0
    delta_ci0   = tp1(delta[k == 1], (ci_lo <= 0 & ci_hi >= 0)[k == 1]),
    delta_zero  = tp1(delta[k == 1], (sign(dCCC) != sign(dCCC0))[k == 1]),
    # smallest k (delta = 0) at which the CI includes 0
    k_ci0       = { s <- abs(delta) < 1e-9; kk <- k[s][ci_lo[s] <= 0 & ci_hi[s] >= 0]; if (length(kk)) min(kk) else NA_real_ },
    .groups = "drop") |>
  left_join(sv, by = "Model")
write_csv(ccc_tp, file.path(OUT, "scanner_bounds_ccc_tipping.csv"))

# ---- B. ComBat decomposition ---------------------------------------------------------------
raw <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE) |> select(Med_ID, all_of(ba_models))
dr <- left_join(df |> select(Med_ID, Scanner, Age_interview, Sex, Race_Ethnicity, CDX_Cog, ID_Education, Euler),
                raw, by = "Med_ID")
adj <- function(variant) {
  out <- dr |> select(Med_ID)
  for (m in ba_models) {
    ok <- is.finite(dr[[m]])
    d <- dr[ok, ] |> mutate(y = .data[[m]], vida = as.integer(Scanner == "Vida1"))
    fit <- lm(y ~ vida + splines::ns(Age_interview, 3) + Sex + Race_Ethnicity + CDX_Cog + ID_Education + Euler, data = d)
    e <- resid(fit); b <- coef(fit)[["vida"]]
    s_sky <- sd(e[d$vida == 0])
    s_vid <- if (variant == "C_scale_ref") sd(e[d$vida == 1 & d$Race_Ethnicity != "AfricanAmerican"]) else sd(e[d$vida == 1])
    y <- d$y
    v <- d$vida == 1
    y[v] <- y[v] - b                                    # location
    if (variant != "C_mean") y[v] <- y[v] - e[v] + e[v] * s_sky / s_vid   # scale
    out[[m]] <- NA_real_; out[[m]][ok] <- y
    logln(variant, " ", lab[m], ": Vida shift ", round(-b, 2), ", scale ", round(ifelse(variant == "C_mean", 1, s_sky / s_vid), 3))
  }
  out
}
variants <- c("C_mean", "C_full", "C_scale_ref")
adjd <- set_names(map(variants, adj), variants)

# Check: C_full vs sva::ComBat (same design; EB shrinkage should change little)
mod <- model.matrix(~ splines::ns(Age_interview, 3) + Sex + Race_Ethnicity + CDX_Cog + ID_Education + Euler, data = df)
X <- t(as.matrix(left_join(df |> select(Med_ID), raw, by = "Med_ID")[ba_models]))
Y <- ComBat(X, batch = df$Scanner, mod = mod, par.prior = TRUE, ref.batch = "Skyra")
cmp <- map_dbl(ba_models, function(m) max(abs(Y[m, ] - adjd$C_full[[m]][match(df$Med_ID, adjd$C_full$Med_ID)]), na.rm = TRUE))
logln("C_full vs sva::ComBat, max |diff| (years) by model: ", paste(round(cmp, 3), collapse = ", "))

swap <- function(matched, newba) map(matched, function(d) {
  d <- d |> select(-all_of(ba_models)) |> left_join(newba, by = "Med_ID")
  for (m in ba_models) d[[bag_of(m)]] <- d[[m]] - d$Age_interview
  d })
dec <- imap_dfr(adjd, function(nb, sp) {
  set.seed(42)
  imap_dfr(swap(P$matched, nb), function(d, nm) map_dfr(ba_models, function(model) {
    a <- pair_arrays(d, nm, model)
    bm <- vapply(seq_len(n_boot), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
      ccc(a$p1[i], a$a1[i]) - ccc(a$p2[i], a$a2[i]) }, numeric(1))
    tibble(Spec = sp, Pair = nm, Model = model, N_pairs = a$n,
           delta_CCC = ccc(a$p1, a$a1) - ccc(a$p2, a$a2),
           ci_lo = quantile(bm, .025), ci_hi = quantile(bm, .975))
  }))
}) |> mutate(excl0 = ci_lo > 0 | ci_hi < 0)
write_csv(dec, file.path(OUT, "combat_decomp_ccc.csv"))

# Compare with the saved 16 ComBat result
cb <- read_csv(file.path(OUT, "combat_ccc.csv"), show_col_types = FALSE)
j <- inner_join(dec |> filter(Spec == "C_full"), cb, by = c("Pair", "Model"), suffix = c("", ".cb"))
logln("C_full vs 16 ComBat dCCC: max |diff| = ", signif(max(abs(j$delta_CCC - j$delta_CCC.cb)), 3))

# ---- summary --------------------------------------------------------------------------------
fmt <- function(x) sprintf("%+.3f", x)
logln("\n== CCC under ComBat variants (AA pairs; * = CI excludes 0) ==")
print(dec |> filter(Pair %in% aa_pairs) |>
        mutate(v = paste0(fmt(delta_CCC), ifelse(excl0, "*", " "))) |>
        select(Pair, Model, Spec, v) |> pivot_wider(names_from = Spec, values_from = v) |>
        left_join(pc |> transmute(Pair, Model, Primary = paste0(fmt(delta_CCC), ifelse(p_adj < .05, "*", " "))), by = c("Pair", "Model")) |>
        mutate(Model = lab[Model]), n = 20)
logln("\n== CCC tipping points ==")
print(ccc_tp |> mutate(Model = lab[Model]), width = 200)
logln("\n== Bias tipping points ==")
print(bias_tp |> filter(excl0) |> mutate(Model = lab[Model]) |> select(Pair, Model, estimate, delta_ci0 = delta_to_ci0, WA_MA_offset_diff), n = 20)
writeLines(log_lines, file.path(OUT, "scanner_bounds_log.txt"))
