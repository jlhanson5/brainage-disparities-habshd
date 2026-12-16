# Input data (not included)

HABS-HD data are available from the study under its data use agreement: https://apps.unthsc.edu/itr/habs-hd. Nothing in this folder except this file is tracked by git.

Put these here before running the code:

| File or folder | What it holds |
|---|---|
| `merged_brainAge_clinical.csv` | One row per participant: brain age from the six algorithms, age, sex, race and ethnicity, education, cognitive diagnosis |
| `HABS_Euler_Combined.csv` | FreeSurfer Euler number per scan |
| `HABSHD_CAT12_Grades.xlsx` | CAT12 image quality ratings (`Sheet2`) |
| `scanner_baseline_lookup.csv` | Baseline scanner (Skyra or Vida1) per participant |
| `RP_HD_7_Clinical.csv` | HABS-HD clinical release 7 |
| `request-225/` | HABS-HD data request files (white matter hyperintensities) |
| `new_imaging/` | HABS-HD imaging release 8 (cortical thickness, brain and hippocampal volume) |

`setup_3_scanner_corrected_input.R` adds `merged_brainAge_clinical_scannercorr.csv`, the scanner-corrected version used by the primary analysis.
