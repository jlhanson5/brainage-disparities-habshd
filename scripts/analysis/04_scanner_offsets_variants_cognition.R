# =============================================================================
# Rerun, on the current primary pipeline (03_primary_analysis.R), the three analyses
# that supplementary tables still took from the earlier pipeline (Dec 15):
#   A. Per-group Vida1 - Skyra offsets (was 07 -> results/scanner_effect_within_group.csv)
#   B. Offset-correction variants C1-C4 (was 08 -> results/scanner_corrected_*.csv,
#      matched on the old covariates/probability-scale caliper). Now: the primary
#      matched pairs (age + sex + Euler, logit caliper), with brain age corrected by
#      each variant offset. C1 must reproduce the primary analysis exactly.
#   C. BAG vs CDR-SB and Trails B (was 06 -> results/additional_bag_cognition.csv),
#      same model and BH family (predictor x type) as 12's supplement_bag_cognition.
# Outputs: results_simplified/scanner_effect_within_group.csv,
#          scanner_offset_variants_ccc.csv / _reg.csv, supplement_bag_cognition_extra.csv
# =============================================================================
L <- readLines("scripts/analysis/03_primary_analysis.R")
eval(parse(text = L[c(1:186, grep("^OUT <- ", L):grep("^if \\(chk_ret", L))]))   # setup + primary match (skips S0 check)

# -- A. Per-group offsets (uncorrected brain age) --------------------------------
off <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE)
off_const <- off |> filter(Groups == "WhiteAmerican+MexicanAmerican", !Varying)
raw <- df
for (i in seq_len(nrow(off_const))) { v <- off_const$Model[i]      # add the primary (C1) correction back
  raw[[v]] <- raw[[v]] + off_const$b_vida[i] * (raw$Scanner == "Vida1"); raw[[bag_of(v)]] <- raw[[v]] - raw$Age_interview }
chk_raw <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE) |> select(Med_ID, all_of(ba_models)) |>
  inner_join(raw |> select(Med_ID, all_of(ba_models)), by = "Med_ID", suffix = c("_file", "_rec"))
d_raw <- max(map_dbl(ba_models, ~ max(abs(chk_raw[[paste0(.x, "_file")]] - chk_raw[[paste0(.x, "_rec")]]), na.rm = TRUE)))
logln("Uncorrected brain age recovered from corrected file: max |diff| = ", d_raw)
stopifnot(d_raw < 1e-8)

scan_eff <- map_dfr(c("WhiteAmerican", "MexicanAmerican"), function(g) map_dfr(ba_models, function(model) {
  d <- raw |> filter(Race_Ethnicity == g)
  f <- lm(as.formula(paste(bag_of(model), "~ Scanner + CDX_Cog + Age_interview + Sex + ID_Education + Euler")), data = d)
  ct <- coeftest(f, vcov = vcovHC(f, type = "HC3"))["ScannerVida1", ]
  tibble(Group = g, Model = model, N = nobs(f), Vida1_minus_Skyra = ct[1], SE = ct[2], p.value = ct[4])
})) |> mutate(p_adj = p.adjust(p.value, method = "BH"))
wout(scan_eff, "scanner_effect_within_group.csv")

# -- B. Offset variants on the primary matched pairs --------------------------------
chk <- function(a, b, cols) max(abs(as.matrix(a[cols]) - as.matrix(b[cols])))   # from 12 (S0 section, skipped above)
AGE_C <- mean(raw$Age_interview)
correct <- function(o_tab, shift_se = 0) {
  d <- raw
  for (i in seq_len(nrow(o_tab))) { o <- o_tab[i, ]; v <- o$Model
    o_i <- (o$b_vida + shift_se * o$se_vida) + o$b_int * (d$Age_interview - AGE_C)
    d[[v]] <- d[[v]] - o_i * (d$Scanner == "Vida1"); d[[bag_of(v)]] <- d[[v]] - d$Age_interview }
  d
}
swap <- function(matched, dcorr) {
  cols <- c("Med_ID", ba_models, map_chr(ba_models, bag_of))
  map(matched, function(m) m |> select(-all_of(cols[-1])) |> left_join(dcorr[cols], by = "Med_ID"))
}
specs <- list(
  C1_constant      = correct(off_const),
  C2_age_varying   = correct(off |> filter(Groups == "WhiteAmerican+MexicanAmerican", Varying)),
  C3_offset_lo95   = correct(off_const, -1.96),
  C3_offset_hi95   = correct(off_const, +1.96),
  C4_offset_WAonly = correct(off |> filter(Groups == "WhiteAmerican")))
res <- imap(specs, function(dc, lab) analyze_matched(swap(P$matched, dc), lab))
d_c1 <- max(chk(res$C1_constant$ccc, P$ccc, c("delta_CCC", "ci_lo", "ci_hi", "p_adj")),
            chk(res$C1_constant$reg, P$reg, c("estimate", "conf.low", "conf.high", "p_adj")))
logln("C1 vs primary: max |diff| = ", d_c1)
stopifnot(d_c1 < 1e-10)
wout(map_dfr(res, "ccc"), "scanner_offset_variants_ccc.csv"); wout(map_dfr(res, "reg"), "scanner_offset_variants_reg.csv")

# -- C. BAG vs CDR-SB and Trails B (same model as 12; full sample, corrected brain age) ---
dC <- df |> mutate(z_CDRSB_worse = as.numeric(scale(CDR_Sum)),
                   z_TrailsB_worse = as.numeric(scale(log(Trails_B_Time))))
bag_cog2 <- map_dfr(c("z_CDRSB_worse", "z_TrailsB_worse"), function(pred) map_dfr(ba_models, function(model) {
  bag_col <- bag_of(model)
  sub <- dC |> filter(!is.na(.data[[bag_col]]), !is.na(.data[[pred]]), !is.na(Spanish))
  adj <- "+ Age_interview + Sex + ID_Education + Euler + Spanish"
  nested <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity + Race_Ethnicity:", pred, adj)), data = sub)
  inter  <- lm(as.formula(paste(bag_col, "~ Race_Ethnicity *", pred, adj)), data = sub)
  th <- function(fit) { V <- vcovHC(fit, type = "HC3"); ct <- coeftest(fit, vcov. = V); ci <- coefci(fit, vcov. = V)
    tibble(term = rownames(ct), estimate = ct[, 1], conf.low = ci[, 1], conf.high = ci[, 2], p.value = ct[, 4]) }
  bind_rows(
    th(nested) |> filter(str_detect(term, paste0(":", pred, "$"))) |>
      mutate(Group = str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), Type = "within_group"),
    th(inter) |> filter(str_detect(term, paste0(":", pred, "$"))) |>
      mutate(Group = paste0(str_extract(term, "(?<=Race_Ethnicity)[A-Za-z]+"), "_minus_WA"), Type = "difference_vs_WA")) |>
    mutate(Predictor = pred, Model = model, N = nrow(sub), .before = 1) |>
    select(Predictor, Model, N, Type, Group, estimate, conf.low, conf.high, p.value)
})) |> group_by(Predictor, Type) |> mutate(p_adj = p.adjust(p.value, "BH")) |> ungroup()
wout(bag_cog2, "supplement_bag_cognition_extra.csv")
writeLines(c(paste("Run:", Sys.time()), R.version.string, "", log_lines), file.path(OUT, "run_log_48.txt"))
cat("\nDone (48).\n")
