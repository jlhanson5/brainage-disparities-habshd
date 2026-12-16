# Run the whole analysis in order, from the top folder of this repository:
#   Rscript run_all.R                  everything
#   Rscript run_all.R figures tables   only these stages (setup, analysis, figures, tables)
# Each script runs in its own R session and logs to logs/. Stops at the first error.

stages <- c("setup", "analysis", "figures", "tables")
pick <- commandArgs(trailingOnly = TRUE)
if (length(bad <- setdiff(pick, stages))) stop("Unknown stage: ", paste(bad, collapse = ", "))
if (length(pick)) stages <- stages[stages %in% pick]

if (!dir.exists("scripts")) stop("Run this from the top folder of the repository.")
need <- file.path("data", c("merged_brainAge_clinical.csv", "HABS_Euler_Combined.csv", "HABSHD_CAT12_Grades.xlsx",
                            "scanner_baseline_lookup.csv", "RP_HD_7_Clinical.csv", "request-225", "new_imaging"))
if (any(miss <- !file.exists(need))) stop("Missing inputs (see data/README.md): ", paste(need[miss], collapse = ", "))

dir.create("logs", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
files <- unlist(lapply(stages, function(s) sort(list.files(file.path("scripts", s), pattern = "\\.R$", full.names = TRUE))))
for (f in files) {
  log <- file.path("logs", sub("\\.R$", ".log", basename(f)))
  t0 <- Sys.time()
  ok <- system2(rscript, f, stdout = log, stderr = log) == 0
  message(sprintf("%-60s %s  %.1f min", f, if (ok) "ok" else "FAILED", as.numeric(Sys.time() - t0, units = "mins")))
  if (!ok) stop("See ", log)
}
