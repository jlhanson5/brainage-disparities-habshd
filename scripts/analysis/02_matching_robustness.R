# =============================================================================
# Matching-algorithm robustness (Dec 11). Primary covariates (age, sex, Euler),
# scanner-corrected brain age, every pair; only the matching algorithm changes.
#   M_logit02   nearest 1:1, PS caliper 0.2 SD of the LOGIT (Austin 2011) = the primary
#               match since Dec 11 (previously 0.2 SD of the probability)
#   M_logit01   as above, caliper 0.1 SD of the logit
#   M_mahal     nearest 1:1 Mahalanobis on age + Euler, exact on sex,
#               calipers 0.2 SD on age and Euler (no propensity score)
#   M_full      full matching on the logit PS (optmatch), ATT weights; keeps everyone
# Pair variants: paired bootstrap (complete pairs), as 19. Full matching: weighted
# metrics, bootstrap resampling matched subclasses. n_boot = 10,000, set.seed(42) per spec.
# Setup: 03_primary_analysis.R lines 19-232 (writes nothing).
# Outputs: results_simplified/matching_robustness_{metrics,sizes}.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))

variants <- list(
  M_logit02 = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.2),
  M_logit01 = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.1),
  M_mahal   = list(method = "nearest", distance = "mahalanobis", exact = ~ Sex,
                   caliper = c(Age_interview = 0.2, Euler = 0.2), std.caliper = TRUE),
  M_full    = list(method = "full", distance = "glm", link = "linear.logit", estimand = "ATT"))
fml <- list(M_logit02 = trt ~ Age_interview + Sex + Euler, M_logit01 = trt ~ Age_interview + Sex + Euler,
            M_mahal = trt ~ Age_interview + Euler, M_full = trt ~ Age_interview + Sex + Euler)

match_v <- function(data, v) {
  out <- list(); sz <- list()
  for (nm in names(pairs_def)) {
    g <- pairs_def[[nm]]
    d <- data |> filter(Race_Ethnicity %in% g) |> mutate(trt = as.integer(Race_Ethnicity == g[1]))
    m <- do.call(matchit, c(list(formula = fml[[v]], data = d, ratio = 1, replace = FALSE)[
      if (variants[[v]]$method == "full") c("formula", "data") else c("formula", "data", "ratio", "replace")],
      variants[[v]]))
    bt <- bal.tab(m, stats = "m", binary = "std", addl = ~ Age_interview + Sex + Euler, data = d)$Balance
    md <- match.data(m)
    smd <- bt$Diff.Adj[rownames(bt) != "distance" & !duplicated(rownames(bt))]
    sz[[nm]] <- tibble(Spec = v, Pair = nm, Focal_N = sum(d$trt), Comparison_N = sum(!d$trt),
                       Focal_matched = sum(md$trt == 1), Comparison_matched = sum(md$trt == 0),
                       Comparison_ESS = sum(md$weights[md$trt == 0])^2 / sum(md$weights[md$trt == 0]^2),
                       Focal_pct_retained = 100 * sum(md$trt == 1) / sum(d$trt),
                       Max_abs_SMD = max(abs(smd), na.rm = TRUE))
    out[[nm]] <- md |> mutate(Pair = nm)
  }
  list(matched = out, sizes = bind_rows(sz))
}

perf5 <- function(pred, age) { bag <- pred - age
  c(CCC = ccc(pred, age), r = cor(pred, age), Bias = mean(bag), MAE = mean(abs(bag)), RMSE = sqrt(mean(bag^2))) }
perf5w <- function(pred, age, w) { w <- w / sum(w); bag <- pred - age
  mp <- sum(w * pred); ma <- sum(w * age)
  vp <- sum(w * (pred - mp)^2); va <- sum(w * (age - ma)^2); cv <- sum(w * (pred - mp) * (age - ma))
  c(CCC = 2 * cv / (vp + va + (mp - ma)^2), r = cv / sqrt(vp * va), Bias = sum(w * bag),
    MAE = sum(w * abs(bag)), RMSE = sqrt(sum(w * bag^2))) }
pboot <- function(v) min(1, 2 * min((1 + sum(v <= 0)) / (n_boot + 1), (1 + sum(v >= 0)) / (n_boot + 1)))

boot_pairs <- function(matched, sp) imap_dfr(matched, function(d, nm) map_dfr(ba_models, function(model) {
  a <- pair_arrays(d, nm, model); s1 <- perf5(a$p1, a$a1); s2 <- perf5(a$p2, a$a2)
  bm <- vapply(seq_len(n_boot), function(b) { i <- sample.int(a$n, a$n, replace = TRUE)
    perf5(a$p1[i], a$a1[i]) - perf5(a$p2[i], a$a2[i]) }, numeric(5))
  tibble(Spec = sp, Pair = nm, Model = model, N_focal = a$n, N_comparison = a$n, Metric = names(s1),
         Value_focal = unname(s1), Value_comparison = unname(s2), Difference = unname(s1 - s2),
         ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975), p = apply(bm, 1, pboot))
}))
boot_full <- function(matched, sp) imap_dfr(matched, function(d, nm) map_dfr(ba_models, function(model) {
  g <- pairs_def[[nm]]
  w <- d |> filter(is.finite(.data[[model]])) |> mutate(focal = Race_Ethnicity == g[1], sc = as.integer(factor(subclass)))
  rows <- split(seq_len(nrow(w)), w$sc); K <- length(rows)
  stat <- function(ix) { x <- w[ix, ]; f <- x$focal
    perf5w(x[[model]][f], x$Age_interview[f], x$weights[f]) - perf5w(x[[model]][!f], x$Age_interview[!f], x$weights[!f]) }
  f <- w$focal
  s1 <- perf5w(w[[model]][f], w$Age_interview[f], w$weights[f]); s2 <- perf5w(w[[model]][!f], w$Age_interview[!f], w$weights[!f])
  p_ <- w[[model]]; a_ <- w$Age_interview; wt <- w$weights
  bm <- vapply(seq_len(n_boot), function(b) { ix <- unlist(rows[sample.int(K, K, replace = TRUE)], use.names = FALSE)
    ff <- f[ix]; perf5w(p_[ix][ff], a_[ix][ff], wt[ix][ff]) - perf5w(p_[ix][!ff], a_[ix][!ff], wt[ix][!ff]) }, numeric(5))
  tibble(Spec = sp, Pair = nm, Model = model, N_focal = sum(f), N_comparison = sum(!f), Metric = names(s1),
         Value_focal = unname(s1), Value_comparison = unname(s2), Difference = unname(s1 - s2),
         ci_lo = apply(bm, 1, quantile, .025), ci_hi = apply(bm, 1, quantile, .975), p = apply(bm, 1, pboot))
}))

res <- list(); sizes <- list()
for (v in names(variants)) {
  t0 <- Sys.time()
  mv <- match_v(df, v); sizes[[v]] <- mv$sizes
  set.seed(42)
  res[[v]] <- if (v == "M_full") boot_full(mv$matched, v) else boot_pairs(mv$matched, v)
  logln(v, ": ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
}
res <- bind_rows(res) |> group_by(Spec, Metric) |> mutate(p_adj = p.adjust(p, "BH")) |> ungroup()
sizes <- bind_rows(sizes)
write_csv(res, file.path(OUT, "matching_robustness_metrics.csv"))
write_csv(sizes, file.path(OUT, "matching_robustness_sizes.csv"))
print(as.data.frame(sizes |> mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# Logit vs probability caliper (run before the Dec 11 switch, against the then-primary):
# max |shift| CCC = .0083, bias = 0.204 yr; 3 bootstrap-BH flips (AA-WA Pyment bias
# q .050 -> .072; MA-WA DeepBrainNet r .029 -> .074; MA-WA USC bias .065 -> .022).
# M_logit02 is now the primary match (03_primary_analysis.R checks that it reproduces it).
