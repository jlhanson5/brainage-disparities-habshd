# =============================================================================
# Mexican American vs White scanner checks on the current matching (Dec 15).
# Replaces archive/first_revision/07 K and S specs (which matched on diagnosis + education too):
#   K  Skyra only, uncorrected brain age, matched on age + sex + Euler (logit caliper)
#   S  full sample (no African American participants), scanner-corrected brain age,
#      scanner added to the matching model
# Output: results_simplified/ma_wa_scanner_checks_{ccc,reg,sizes}.csv
# =============================================================================
L <- readLines("scripts/analysis/03_primary_analysis.R")
eval(parse(text = L[c(1:186, grep("^OUT <- ", L):(grep("^run <- function", L) + 3))]))   # setup + run()
off <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE) |> filter(Groups == "WhiteAmerican+MexicanAmerican", !Varying)
raw <- df
for (i in seq_len(nrow(off))) { v <- off$Model[i]
  raw[[v]] <- raw[[v]] + off$b_vida[i] * (raw$Scanner == "Vida1"); raw[[bag_of(v)]] <- raw[[v]] - raw$Age_interview }
pairs_def <- pairs_def["MA_vs_WA"]
K <- run(raw |> filter(Scanner == "Skyra"), min_cov, "K_skyra_only")
S <- run(df |> filter(Race_Ethnicity != "AfricanAmerican"), paste(min_cov, "+ Scanner"), "S_scanner_matched")
wout(bind_rows(K$ccc, S$ccc), "ma_wa_scanner_checks_ccc.csv"); wout(bind_rows(K$reg, S$reg), "ma_wa_scanner_checks_reg.csv")
wout(bind_rows(sizes), "ma_wa_scanner_checks_sizes.csv")
print(bind_rows(K$ccc, S$ccc) |> transmute(Spec, Model, N_pairs, d = sprintf("%.3f [%.3f, %.3f] q=%.3f", delta_CCC, ci_lo, ci_hi, p_adj)))
print(bind_rows(sizes))
