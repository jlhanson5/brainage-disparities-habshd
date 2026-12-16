# =============================================================================
# Age-spread check (Dec 12). CCC rises with the spread of chronological age, and
# in the Primary pairs the age SD differs a little between groups (AA vs MA:
# 7.8 vs 8.3). Re-match each pair as in Primary (logit-PS caliper 0.2 SD on age,
# sex, Euler) plus a 1-year caliper on age itself, so paired ages nearly coincide
# and the two groups' age means and SDs are close to equal. Then rerun the CCC
# paired bootstrap (10,000, seed 42).
# Setup: evaluates 03_primary_analysis.R lines 19-232 (writes nothing).
# Output: results_simplified/age_caliper_ccc.csv, age_caliper_sizes.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))

AGE_CAL <- 1
mm <- map(names(pairs_def), function(nm) {
  g <- pairs_def[[nm]]
  d <- df |> filter(Race_Ethnicity %in% g) |> mutate(trt = as.integer(Race_Ethnicity == g[1]))
  m <- matchit(as.formula(paste("trt ~", min_cov)), data = d, method = "nearest", distance = "glm",
               link = "linear.logit", ratio = 1, replace = FALSE,
               caliper = c(CALIPER, Age_interview = AGE_CAL), std.caliper = c(TRUE, FALSE))
  bt <- bal.tab(m, stats = "m", binary = "std")$Balance
  list(matched = match.data(m) |> mutate(Pair = nm),
       maxsmd = max(abs(bt$Diff.Adj[rownames(bt) != "distance"])))
}) |> set_names(names(pairs_def))
matched <- map(mm, "matched")

set.seed(42)
res <- imap_dfr(matched, function(d, nm) map_dfr(ba_models, function(model) {
  a <- pair_arrays(d, nm, model)
  bm <- vapply(seq_len(n_boot), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
    ccc(a$p1[i], a$a1[i]) - ccc(a$p2[i], a$a2[i]) }, numeric(1))
  tibble(Pair = nm, Model = model, N_pairs = a$n,
         age_mean_focal = mean(a$a1), age_mean_comp = mean(a$a2),
         age_sd_focal = sd(a$a1), age_sd_comp = sd(a$a2),
         delta_CCC = ccc(a$p1, a$a1) - ccc(a$p2, a$a2),
         ci_lo = quantile(bm, .025), ci_hi = quantile(bm, .975),
         p = min(1, 2 * min((1 + sum(bm <= 0)) / (n_boot + 1), (1 + sum(bm >= 0)) / (n_boot + 1))))
})) |> group_by(Pair) |> mutate(p_adj = p.adjust(p, "BH")) |> ungroup()
write_csv(res, file.path(OUT, "age_caliper_ccc.csv"))
write_csv(imap_dfr(mm, ~ tibble(Pair = .y, N_focal_matched = sum(.x$matched$trt), Max_abs_SMD = .x$maxsmd)),
          file.path(OUT, "age_caliper_sizes.csv"))

pc <- read_csv(file.path(OUT, "primary_ccc.csv"), show_col_types = FALSE)
lab <- c(ANTS_BA = "DeepBrainNet", brainageR_BA = "brainageR", ENIGMA_BA = "ENIGMA",
         Kaufmann_BA = "XGBoost", Pyment_BA = "Pyment", USC_BA = "USC")
cat("\nAge (brainageR complete pairs):\n")
print(res |> filter(Model == "brainageR_BA") |> select(Pair, N_pairs, starts_with("age_")) |> mutate(across(where(is.double), ~ round(.x, 2))))
cat("\nSizes:\n"); print(read_csv(file.path(OUT, "age_caliper_sizes.csv"), show_col_types = FALSE))
cat("\nCCC: Primary vs age caliper (* = BH q < .05):\n")
print(inner_join(pc |> transmute(Pair, Model, Primary = sprintf("%+.3f%s", delta_CCC, ifelse(p_adj < .05, "*", " "))),
                 res |> transmute(Pair, Model, AgeCal = sprintf("%+.3f%s [%+.3f, %+.3f]", delta_CCC, ifelse(p_adj < .05, "*", " "), ci_lo, ci_hi)),
                 by = c("Pair", "Model")) |> mutate(Model = lab[Model]), n = 20)
