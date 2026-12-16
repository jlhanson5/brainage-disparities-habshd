# =============================================================================
# Build merged_brainAge_clinical_scannercorr.csv: every Vida1 brain age minus
# the constant Vida1 - Skyra offset estimated in White + Hispanic participants
# (scripts/setup/setup_2_scanner_offsets.R, spec C1). Scripts 02/03/04/05/06 are then rerun on
# this file as *_sc.R copies (paths -> results_sc/, plots_sc/, tables_sc/).
# IDs outside the 2,898 analysis sample have no scanner in the lookup; they
# are left uncorrected and are dropped by the same exclusions as before.
# =============================================================================
suppressMessages(library(tidyverse))
off  <- read_csv("results/scanner_offsets.csv", show_col_types = FALSE) |>
  filter(Groups == "WhiteAmerican+MexicanAmerican", !Varying)
scan <- read_csv("data/scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner)
m    <- read_csv("data/merged_brainAge_clinical.csv", show_col_types = FALSE)
mc   <- m |> left_join(scan, by = "Med_ID")
for (i in seq_len(nrow(off))) {
  v <- off$Model[i]
  mc[[v]] <- mc[[v]] - off$b_vida[i] * (mc$Scanner %in% "Vida1")
}
mc <- mc |> select(all_of(names(m)))
stopifnot(identical(names(mc), names(m)), nrow(mc) == nrow(m))
write_csv(mc, "data/merged_brainAge_clinical_scannercorr.csv")
cat("Corrected rows (Vida1):", sum(scan$Scanner == "Vida1"), "of", nrow(m), "\n")
