# Racial and ethnic disparities in brain age algorithm performance

Analysis code for Adkins & Hanson, "Racial and Ethnic Disparities in Brain Age Algorithm Performance" (Imaging Neuroscience, IMAG-25-0645, revision).

Six brain age algorithms (brainageR, USC, DeepBrainNet, ENIGMA, XGBoost [Kaufmann], Pyment) are compared across White, African American and Mexican American participants in HABS-HD (n = 2,898).

**Data are not included.** HABS-HD data are available from the study under its data use agreement. This repository holds only the R scripts. Run every script from this folder; they expect the input files (merged brain age and clinical data, Euler numbers, CAT12 grades, baseline scanner lookup) here.

## Run order

Prerequisites from the earlier pipeline (`legacy/`): `legacy/08_scanner_corrected.R` writes the scanner offsets (`results/scanner_offsets.csv`), and `legacy/04_main_matched_sc.R` writes the reference results that `03` reproduces as a check.

| Script | Purpose | Paper |
|---|---|---|
| `01_scanner_corrected_input.R` | Subtract each algorithm's Vida1 - Skyra offset (estimated in White and Mexican American participants) | |
| `02_matching_robustness.R` | Matching variants (caliper 0.1, Mahalanobis, full matching) | Fig. S6, Table S4 |
| `03_primary_analysis.R` | Primary analysis: 1:1 propensity matching on age, sex and Euler number (logit caliper 0.2); CCC, bias, MAE, r, RMSE; BH within metric. Sensitivity analyses; brain-age gap vs cognition | Fig. 2, Tables S2, S5, S10 |
| `04_scanner_offsets_variants_cognition.R` | Per-group scanner offsets; offset-correction variants; CDR-SB and Trails B | Tables S7a, S7e, S10 |
| `05_idp.R` | Conventional brain measures vs age | Fig. S4, Table S9 |
| `06_scanner_variance.R` | Does the Vida1 change the spread or slope of brain age? | Table S7b |
| `07_combat.R` | ComBat-harmonized brain age | Table S7c |
| `08_vida1_variants.R` | Vida1-only analyses | Fig. S3, Table S6 |
| `09_allspec_boot.R` | Bootstrap of every metric across specifications (feeds the metric gallery) | |
| `10_scanner_bounds.R` | Scanner tipping points; ComBat in steps | Tables S7d, S8 |
| `11_adjustment_ladder.R` | Adjustment ladder (raw to cognitively unimpaired only) | Figs. 2 (borders), 3 |
| `12_fig1_scatter.R` | Brain age vs chronological age | Fig. 1 |
| `13_fig2_all_metrics.R` | Group differences in every metric | Fig. 2 |
| `14_fig3_adjustment_ladder.R` | Adjustment ladder figure | Fig. 3 |
| `15_figS_supplement.R` | Supplementary figures | Figs. S2, S3, S4, S6 |
| `17_figS1_S5_sample_cognition.R` | Age by scanner; brain-age gap vs cognition | Figs. S1, S5 |
| `18_metric_gallery.R` | Metric gallery; matched-sample retention table | Table S3 |
| `19_supplementary_tables.R` | Supplementary tables S1-S10 | Tables S1-S10 |
| `20_table1.R` | Sample characteristics with tests of group differences | Table 1 |
| `21_mexican_white_scanner_checks.R` | Mexican American vs White within the Skyra and with scanner matched | Results 3.5 |

`legacy/` holds the original-submission and first-revision pipelines. `archive/` holds figure design variants and analyses that were not adopted, kept for the record.

R 4.6.2; MatchIt 4.8.2, cobalt, sandwich, lmtest, tidyverse, patchwork.

## License

The code is released under the MIT License (see `LICENSE`). The license covers the code only, not HABS-HD data.
