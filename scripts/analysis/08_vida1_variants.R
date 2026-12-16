# =============================================================================
# Vida1-only check, several variants (Dec 11). Uncorrected brain age, Vida1 scans
# only (no scanner offset needed). Replaces the ad hoc "Vida1 + education/diagnosis"
# comparison (274 pairs, earlier matching) and adds options.
#   V1_min        logit-PS caliper 0.2, age + sex + Euler   (= supplement V1; checked)
#   V1_edu        + education + cognitive diagnosis
#   V1_edu01      + education + diagnosis, caliper 0.1
#   V1_mahal_edu  Mahalanobis on age, Euler, education; exact on sex and diagnosis;
#                 0.2 SD calipers on age, Euler, education
#   V1_full_edu   full matching on the education + diagnosis PS (ATT weights)
#   V1_health     + health comorbidities + log WMH (complete cases)
# Metrics: all five, 10,000 bootstrap resamples (pairs; subclasses for full), seed 42.
# Setup: 03_primary_analysis.R lines 19-232 (writes nothing).
# Output: results_simplified/vida1_variants_{metrics,sizes}.csv
# =============================================================================
src12 <- readLines("scripts/analysis/03_primary_analysis.R")
stopifnot(grepl("^if \\(chk_ret > 1e-10\\)", src12[232]))
eval(parse(text = src12[19:232]))
src20 <- readLines("scripts/analysis/02_matching_robustness.R")
i0 <- grep("^perf5 <- function", src20); i1 <- grep("^res <- list\\(\\)", src20) - 1
eval(parse(text = src20[i0:i1]))                 # perf5, perf5w, pboot, boot_pairs, boot_full

off <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE) |>
  filter(Groups == "WhiteAmerican+MexicanAmerican", !Varying)
dV <- df |> filter(Scanner == "Vida1")
for (i in seq_len(nrow(off))) { v <- off$Model[i]
  dV[[v]] <- dV[[v]] + off$b_vida[i]; dV[[bag_of(v)]] <- dV[[v]] - dV$Age_interview }
dVh <- dV |> filter(if_all(all_of(c(health_vars, "log_WMH")), ~ !is.na(.x)))

edu <- "Age_interview + Sex + Euler + ID_Education + CDX_Cog"
hlt <- paste("Age_interview + Sex + Euler +", paste(health_vars, collapse = " + "), "+ log_WMH")
V <- list(
  V1_min       = list(data = dV,  f = "Age_interview + Sex + Euler", args = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.2)),
  V1_edu       = list(data = dV,  f = edu, args = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.2)),
  V1_edu01     = list(data = dV,  f = edu, args = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.1)),
  V1_mahal_edu = list(data = dV,  f = "Age_interview + Euler + ID_Education",
                      args = list(method = "nearest", distance = "mahalanobis", exact = ~ Sex + CDX_Cog,
                                  caliper = c(Age_interview = 0.2, Euler = 0.2, ID_Education = 0.2), std.caliper = TRUE)),
  V1_full_edu  = list(data = dV,  f = edu, args = list(method = "full", distance = "glm", link = "linear.logit", estimand = "ATT")),
  V1_health    = list(data = dVh, f = hlt, args = list(method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.2)))
bal_f <- ~ Age_interview + Sex + Euler + ID_Education + CDX_Cog

res <- list(); sizes <- list()
for (v in names(V)) {
  out <- list()
  for (nm in names(pairs_def)) {
    g <- pairs_def[[nm]]
    d <- V[[v]]$data |> filter(Race_Ethnicity %in% g) |>
      mutate(trt = as.integer(Race_Ethnicity == g[1]), CDX_Cog = droplevels(CDX_Cog))
    a <- c(list(formula = as.formula(paste("trt ~", V[[v]]$f)), data = d), V[[v]]$args)
    if (a$method == "nearest") a <- c(a, list(ratio = 1, replace = FALSE))
    m <- suppressWarnings(do.call(matchit, a))
    bt <- bal.tab(m, stats = "m", binary = "std", addl = bal_f, data = d)$Balance
    md <- match.data(m)
    sizes[[paste(v, nm)]] <- tibble(Spec = v, Pair = nm, Focal_N = sum(d$trt), Comparison_N = sum(!d$trt),
      Focal_matched = sum(md$trt == 1), Comparison_matched = sum(md$trt == 0),
      Comparison_ESS = sum(md$weights[md$trt == 0])^2 / sum(md$weights[md$trt == 0]^2),
      Focal_pct_retained = 100 * sum(md$trt == 1) / sum(d$trt),
      Max_abs_SMD = max(abs(bt$Diff.Adj[rownames(bt) != "distance"]), na.rm = TRUE))
    out[[nm]] <- md |> mutate(Pair = nm)
  }
  set.seed(42)
  res[[v]] <- if (V[[v]]$args$method == "full") boot_full(out, v) else boot_pairs(out, v)
  logln(v, " done")
}
res <- bind_rows(res) |> group_by(Spec, Metric) |> mutate(p_adj = p.adjust(p, "BH")) |> ungroup()
sizes <- bind_rows(sizes)

# check: V1_min reproduces the supplement Vida1 spec (same match as 12)
s12 <- read_csv(file.path(OUT, "supplement_ccc.csv"), show_col_types = FALSE) |> filter(Spec == "V1_vida1_uncorrected")
j <- inner_join(res |> filter(Spec == "V1_min", Metric == "CCC"), s12, by = c("Pair", "Model"))
d1 <- max(abs(c(j$Difference - j$delta_CCC, j$N_focal - j$N_pairs)))
logln("V1_min vs supplement V1 (CCC, N): ", nrow(j), " rows, max |diff| = ", signif(d1, 3))
stopifnot(nrow(j) == 18, d1 < 1e-10)

write_csv(res, file.path(OUT, "vida1_variants_metrics.csv")); write_csv(sizes, file.path(OUT, "vida1_variants_sizes.csv"))
print(as.data.frame(sizes |> select(Spec, Pair, Focal_matched, Comparison_matched, Comparison_ESS, Focal_pct_retained, Max_abs_SMD) |>
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
