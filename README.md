# Racial and ethnic disparities in brain age algorithm performance

Analysis code for Sen, Adkins, & Hanson, "Racial and Ethnic Disparities in Brain Age Algorithm Performance: Investigating Bias Across Six Popular Methods" (Imaging Neuroscience, IMAG-25-0645, revision).

Six brain age algorithms (brainageR, USC, DeepBrainNet, ENIGMA, XGBoost [Kaufmann], Pyment) are compared across White, African American and Mexican American participants in HABS-HD (n = 2,898).

## Folders

```
run_all.R            runs everything in order
data/                input files go here (not included; see data/README.md)
scripts/
  setup/             scanner offsets and the scanner-corrected input file
  analysis/          primary, sensitivity and supplemental analyses
  figures/           Figures 1-3 and S1-S6
  tables/            Table 1 and Tables S1-S9
archive/             earlier pipelines and unused figure designs
```

## How to run

1. Get the HABS-HD data from the study and put the files in `data/` ([list](data/README.md)).
2. Install R 4.6.2 and the packages below.
3. From the top folder of the repository:

```bash
Rscript run_all.R
```

To run only some stages: `Rscript run_all.R figures tables`. To run one script: `Rscript scripts/figures/14_fig3_adjustment_ladder.R`. Always run from the top folder, because all paths start there.

Packages: MatchIt 4.8.2, cobalt, sandwich, lmtest, sva, readxl, tidyverse, patchwork and gtable.

Output goes to these folders, which git ignores: `results_simplified/` (results in the paper), `plots_simplified/` (figures), `supplementary_tables/`, `results/` and `results_sc/` (setup and checks), and `logs/`.

## Which script makes what

| Script | Purpose | Paper |
|---|---|---|
| **setup/** | | |
| `setup_1_reference_matching.R` | Reference results that step 2 reproduces as a check | |
| `setup_2_scanner_offsets.R` | Vida1 - Skyra offset for each algorithm, estimated in White and Mexican American participants | |
| `setup_3_scanner_corrected_input.R` | Subtracts the offsets to make the scanner-corrected input file | |
| `setup_4_reference_matching_corrected.R` | Reference results that `03` reproduces as a check | |
| **analysis/** | | |
| `02_matching_robustness.R` | Matching variants (caliper 0.1, Mahalanobis, full matching) | Fig. S6, Table S4 |
| `03_primary_analysis.R` | Primary analysis: 1:1 propensity matching on age, sex and Euler number (logit caliper 0.2); CCC, bias, MAE, r, RMSE; BH within metric. Also sensitivity analyses and brain-age gap vs cognition | Fig. 2, Tables S2, S5, S9 |
| `04_scanner_offsets_variants_cognition.R` | Per-group scanner offsets; offset-correction variants; CDR-SB and Trails B | Tables S7a, S7e, S9 |
| `05_idp.R` | Conventional brain measures vs age | Fig. S4, Table S8 |
| `06_scanner_variance.R` | Does the Vida1 change the spread or slope of brain age? | Table S7b |
| `07_combat.R` | ComBat-harmonized brain age | Table S7c |
| `08_vida1_variants.R` | Vida1-only analyses | Fig. S3, Table S6 |
| `09_allspec_boot.R` | Bootstrap of every metric across specifications (feeds the metric gallery) | |
| `10_scanner_bounds.R` | ComBat in steps; scanner tipping points (not reported in the paper) | Table S7d |
| `11_adjustment_ladder.R` | Adjustment ladder (raw to cognitively unimpaired only) | Figs. 2 (borders), 3 |
| `21_mexican_white_scanner_checks.R` | Mexican American vs White within the Skyra and with scanner matched | Supplementary Results |
| `22_age_caliper.R` | Primary matching plus a 1-year caliper on age | Supplementary Results |
| **figures/** | | |
| `12_fig1_scatter.R` | Brain age vs chronological age | Fig. 1 |
| `13_fig2_all_metrics.R` | Group differences in every metric | Fig. 2 |
| `14_fig3_adjustment_ladder.R` | Adjustment ladder | Fig. 3 |
| `15_figS_supplement.R` | Supplementary figures | Figs. S2, S3, S4, S6 |
| `17_figS1_S5_sample_cognition.R` | Age by scanner; brain-age gap vs cognition | Figs. S1, S5 |
| `18_metric_gallery.R` | Metric gallery; matched-sample retention table | Table S3 |
| **tables/** | | |
| `19_supplementary_tables.R` | Supplementary tables | Tables S1-S9 |
| `20_table1.R` | Sample characteristics with tests of group differences | Table 1 |

## Before you edit

Several scripts reuse the setup code in `03_primary_analysis.R` (lines 19-232) and `15_figS_supplement.R` (lines 10-42) by reading those lines directly. If you add or remove lines there, update the line numbers in the scripts that read them (search for `readLines`).

## License

The code is released under the MIT License (see `LICENSE`). The license covers the code only, not HABS-HD data.
