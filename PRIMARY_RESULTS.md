# September 2026 site–period analysis (v4.3)

This document records the September model and the sensitivity analyses that accompanied it. The September report called the two-call threshold “primary”. That designation followed inspection of the data. The [current overview](README.md#how-much-does-the-overall-time-test-depend-on-design) compares it with the one- and three-call thresholds and with continuous-time models.

## Categorical-period model

For each marker, a profile contains lineage frequencies at one locality in one country and period. Each eligible profile has equal weight. The reduced model fits country to the Hellinger-transformed frequencies. The full model adds period as a categorical predictor. Partial R² measures the fraction of the reduced model's residual variation accounted for by period. The test uses 9,999 null-imposed HC2 resamples with Rademacher signs shared within each country–locality cluster and a plus-one correction. Holm adjustment covers the two markers at each threshold.

| Minimum calls | Marker | Eligible / analysed profiles | Analysed calls | Sites analysed | Effect / residual df | Partial R² | Raw *P* | Holm *P* |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | mtDNA | 71 / 71 | 339 | 60 | 7 / 59 | 0.1200 | 0.2224 | 0.2224 |
| 2 | Y | 49 / 48 | 156 | 41 | 7 / 37 | 0.2872 | 0.0070 | 0.0140 |
| 3 | mtDNA | 40 / 40 | 277 | 38 | 7 / 28 | 0.2330 | 0.4203 | 0.4203 |
| 3 | Y | 23 / 22 | 104 | 21 | 6 / 12 | 0.5705 | 0.0360 | 0.0720 |

At both thresholds the Y analysis excludes one four-call profile from Tajikistan. This was the country's only eligible profile, so it had unit leverage in the reduced model. Raising the threshold changes the sites and individuals represented as well as the model degrees of freedom. [Profile tests](analysis_extensions/statistical_extensions_v4/results/stable_profile_cluster_tests.csv) · [Model dimensions](analysis_extensions/review_revision_v4_3/calibration_results/calibration_fixed_design_summary.csv)

## Direct dates and study exclusions

Profiles were rebuilt after restricting the catalogue to directly dated samples or omitting one of the 15 studies. The table gives the baseline, the direct-date subset and the exclusions of the two largest studies. Each row uses the two-call threshold.

| Subset | mtDNA profiles / sites | mtDNA Holm *P* | Y profiles / sites | Y Holm *P* |
|---|---:|---:|---:|---:|
| All eligible records | 71 / 60 | 0.2224 | 48 / 41 | 0.0140 |
| Directly dated records | 49 / 42 | 0.1218 | 31 / 26 | 0.1218 |
| Omit Narasimhan et al. (STUDY012) | 45 / 36 | 0.7739 | 31 / 24 | 0.1080 |
| Omit Gnecchi-Ruscone et al. (STUDY007) | 51 / 45 | 0.3587 | 35 / 32 | 0.0566 |

Direct dating follows the catalogue flag. Study exclusions change the number and composition of eligible profiles. Holm adjustment covers the two markers within each subset and threshold. [All 68 model rows](analysis_extensions/review_revision_v4_3/results/sensitivities_cluster_tests.csv) · [Figure S3](analysis_extensions/review_revision_v4_3/results/supplementary_figure_S3_primary_sensitivities.pdf)

A separate diagnostic fitted each profile's combination of contributing studies, with and without site fixed effects. The 16 designs retained all eligible profiles. Unit leverage or insufficient residual information prevented HC2 inference. The files report model ranks and descriptive sums of squares. [Study-adjusted designs](analysis_extensions/review_revision_v4_3/results/sensitivities_publication_identifiability.csv) · [Methods](analysis_extensions/review_revision_v4_3/results/SENSITIVITIES_METHODS.md)

## Calibration

Each combination of marker, threshold and null generator used 1,000 simulated data sets and 999 inner resamples. Country, period, site and profile size were fixed to their observed values. The table gives the fraction of simulated data sets rejected at nominal *P* = 0.05.

| Marker and minimum calls | HC2 Rademacher | HC2 Gaussian | Multinomial | Dirichlet–multinomial |
|---|---:|---:|---:|---:|
| mtDNA ≥2 | 0.031 | 0.049 | 0.035 | 0.030 |
| Y ≥2 | 0.039 | 0.044 | 0.036 | 0.042 |
| mtDNA ≥3 | 0.041 | 0.033 | 0.024 | 0.029 |
| Y ≥3 | 0.091 | 0.085 | 0.042 | 0.033 |

The sparse Y model at the three-call threshold exceeded the nominal rate under both HC2 generators. Wilson 95% intervals were 0.075–0.110 (Rademacher) and 0.069–0.104 (Gaussian). These simulations assess marker-specific rejection rates conditional on the observed designs. Selection of the threshold and joint error across markers fall outside the calibration. [Simulation methods](analysis_extensions/review_revision_v4_3/CALIBRATION_README.md) · [Rejection rates and intervals](analysis_extensions/review_revision_v4_3/calibration_results/calibration_type1_error_summary.csv)

Even under the null, partial R² can be substantial in a model with few profiles. For Y at the three-call threshold, mean null R² ranged from 0.322 to 0.450 across the four generators, compared with the observed 0.571. The calibration table reports these means, their Monte Carlo errors and the observed-minus-null differences. [Null distributions of partial R²](analysis_extensions/review_revision_v4_3/calibration_results/calibration_null_effect_summary.csv)

## Paired-marker turnover

The paired sample contains 216 men at 98 sites. Turnover is the mean total variation distance in lineage frequencies between adjacent periods. Using broad lineage categories, the Y-minus-mtDNA difference was −0.106 (95% percentile interval −0.267 to +0.002). Using 12 Y categories based on ISOGG prefixes gave −0.011 (−0.154 to +0.076). Both estimates use the same 50,000 site-cluster bootstrap draws. The prefix categories vary in phylogenetic depth. [Broad-category estimates](results/aadr-v66p1_2026-07-25/tables/paired_male_turnover_bootstrap_summary.csv) · [Y assignments by prefix](results/aadr-v66p1_2026-07-25/tables/paired_male_y_resolution_sensitivity.csv)

Two finite-sample adjustments changed the sign of the broad-category estimate. Subtracting the estimated sampling noise gave +0.024 (95% percentile interval −0.105 to +0.127), and plug-in bias correction gave +0.022 (−0.135 to +0.129). These intervals use 10,000 separate bootstrap draws and treat the estimated correction as fixed. Corrected transition distances are bounded below by zero. [Adjusted turnover estimates and intervals](analysis_extensions/statistical_extensions_v4/results/paired_male_tv_adjusted_cluster_bootstrap_summary.csv)

The [reproduction guide](REPRODUCTION.md) includes commands for the September models, their calibration and the earlier all-profile analysis.
