# September v4.3 results and their original analysis designation

This document records the September threshold choice. The [current results](README.md) report all three thresholds and three time models together with named lineage trajectories and sample-matched comparisons. Use this archive when reproducing the original estimates.

## Categorical-period analysis designated primary in September

The September analysis designated at least two marker calls per
country-locality-period profile as its primary threshold. This choice followed
the original audit. Each eligible profile receives equal weight. The response is the
Hellinger-transformed lineage composition; country is the reduced model and
categorical period is the added term. Rademacher signs are shared within each
country-locality cluster. Raw P uses 9,999 null-imposed HC2 resamples and a
plus-one correction; Holm adjustment covers the prespecified two-marker family within
each threshold.

| Marker | Input → analysed profiles | Analysed calls | Sites | Reduced/full rank | Effect/residual df | Partial R² | Raw P | Holm P |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mtDNA ≥2 | 71 → 71 | 339 | 60 | 5 / 12 | 7 / 59 | 0.120017 | 0.2224 | 0.2224 |
| Y ≥2 | 49 → 48 | 156 | 41 | 4 / 11 | 7 / 37 | 0.287234 | 0.0070 | 0.0140 |

The Y input contains 160 calls at 42 sites. Its sole eligible Tajikistan profile
has unit country-model leverage; excluding that four-call profile leaves the
48-profile inferential sample above. Analyses retaining all 49 input profiles
have a different sample and must not be assigned the 48-profile counts.

Partial R² is the fraction of the reduced model's residual Hellinger variation
associated with adding period. It is not a proportion of total population-genetic
variation. At this threshold, the categorical-period result meets the two-marker
Holm criterion for Y only. The [full grid](README.md) shows how the mtDNA
result changes with the inclusion threshold and with the choice of a linear
time trend. Comparing the two marker-specific P values cannot establish a
difference in turnover rates.

Exact sources: [stable-profile tests](analysis_extensions/statistical_extensions_v4/results/stable_profile_cluster_tests.csv),
[fixed-design parity and dimensions](analysis_extensions/review_revision_v4_3/calibration_results/calibration_fixed_design_summary.csv).

## Rebuilt subset sensitivities

Filtering precedes profile reconstruction and thresholding. All 15 recorded
study labels are omitted individually. Together with baseline and direct-date
subsets, two thresholds and two markers yield 68 model rows. Each
scenario/threshold has a two-marker Holm family; multiplicity across all
exclusions and specifications is not controlled. These are exploratory checks,
not 68 independent confirmatory claims.

| ≥2 scenario | mtDNA analysed profiles/sites | mtDNA Holm P | Y analysed profiles/sites | Y Holm P |
|---|---:|---:|---:|---:|
| Baseline | 71 / 60 | 0.2224 | 48 / 41 | 0.0140 |
| Direct dates only | 49 / 42 | 0.1218 | 31 / 26 | 0.1218 |
| Omit STUDY012 | 45 / 36 | 0.7739 | 31 / 24 | 0.1080 |
| Omit STUDY007 | 51 / 45 | 0.3587 | 35 / 32 | 0.0566 |

The direct-date flag is a catalogue classification, not a radiocarbon-posterior
model. Loss of significance can arise from reduced precision, different eligible
profiles or changed composition; it does not demonstrate that a study caused
a spurious effect. All exclusion results are retained, including exclusions
that leave the fitted profiles and original random stream unchanged.

The 16 publication-identifiability diagnostics separately examine baseline and
direct-date profiles at both thresholds, with country plus contributing-study
combination factors and with additional site fixed effects. They retain all
eligible rows. Unit reduced-model leverage and other rank/residual limitations
make the requested HC2 inferences nonestimable; no numerical P is invented.
Their OLS decompositions are descriptive structural diagnostics. A factor for
a profile's combination of studies is not a separate individual-level estimate
of each publication's contribution.

Sources: [all 68 model rows](analysis_extensions/review_revision_v4_3/results/sensitivities_cluster_tests.csv),
[publication diagnostics](analysis_extensions/review_revision_v4_3/results/sensitivities_publication_identifiability.csv),
[methods](analysis_extensions/review_revision_v4_3/results/SENSITIVITIES_METHODS.md).
The [Figure S3 PDF](analysis_extensions/review_revision_v4_3/results/supplementary_figure_S3_primary_sensitivities.pdf)
displays all 34 ≥2 rows, their Holm P values and analysed-profile counts;
it does not select exclusions by their statistical result.

## Higher-threshold sensitivity and calibration

| Marker | Input → analysed profiles | Analysed calls | Sites | Reduced/full rank | Effect/residual df | Partial R² | Holm P |
|---|---:|---:|---:|---:|---:|---:|---:|
| mtDNA ≥3 | 40 → 40 | 277 | 38 | 5 / 12 | 7 / 28 | 0.232995 | 0.4203 |
| Y ≥3 | 23 → 22 | 104 | 21 | 4 / 10 | 6 / 12 | 0.570548 | 0.0720 |

The same four-call Tajikistan profile is excluded from the Y ≥3 HC2 model.
The larger R² occurs in a different, much smaller model and sample; it does
not establish a larger biological effect.

The new calibration uses the four exact observed designs above and four null
generators, with 1,000 outer datasets and 999 inner resamples per combination:
16,000 datasets and 15,984,000 inner draws. Model dimensions, exclusions and
original 9,999-resample raw P values passed a parity gate before simulation.
The fixed plan and named RNG seeds are recorded.

| Design | HC2 Rademacher rejection | HC2 Gaussian rejection | Multinomial rejection | Dirichlet–multinomial rejection |
|---|---:|---:|---:|---:|
| mtDNA ≥2 | 0.031 | 0.049 | 0.035 | 0.030 |
| Y ≥2 | 0.039 | 0.044 | 0.036 | 0.042 |
| mtDNA ≥3 | 0.041 | 0.033 | 0.024 | 0.029 |
| Y ≥3 | **0.091** | **0.085** | 0.042 | 0.033 |

Rates are at nominal 0.05. For Y ≥3, the two HC2 rates have Wilson 95%
intervals 0.0747–0.1104 and 0.0693–0.1039. At nominal 0.025, both reject in
0.053 of simulated datasets (0.0407–0.0687). These scenarios show excess
rejection for that sparse model and strengthen its sensitivity-only status.
The ≥2 models show no excess rejection in the tested scenarios, which supports
these conditional checks rather than universal validity.

Countries, periods, sites, sample sizes and fitted null parameters are fixed.
Multiplier scenarios can leave the composition simplex; count scenarios can
create unequal Hellinger means through unequal sample sizes. Cross-marker
dependence, joint Holm family-wise error, threshold selection and power are
not calibrated. Rejection at 0.025 is a marginal diagnostic, not proof that
the joint Holm procedure is calibrated. Historical Figure S1 assessed only
all-profile models; new Figure S2 assesses these revised designs.

### What the additional R² columns mean

| Design | Observed R² | Simulated null mean range | Observed minus null mean range | Isotropic iid df reference |
|---|---:|---:|---:|---:|
| mtDNA ≥2 | 0.1200 | 0.1041–0.1109 | 0.0091–0.0159 | 7 / 66 = 0.1061 |
| Y ≥2 | 0.2872 | 0.1536–0.1905 | 0.0968–0.1336 | 7 / 44 = 0.1591 |
| mtDNA ≥3 | 0.2330 | 0.1901–0.2290 | 0.0040–0.0429 | 7 / 35 = 0.2000 |
| Y ≥3 | 0.5705 | 0.3215–0.4505 | 0.1200–0.2490 | 6 / 18 = 0.3333 |

The simulated null mean depends on the generator. Observed minus that mean
is an untruncated descriptive diagnostic, not an unbiased population effect,
omega squared, or a replacement for the observed result. The iid reference
uses actual ranks, `df_effect / (n_profiles − rank_reduced)`; it is not the
expected R² under every clustered multivariate null. The sensitivity suite's
degrees-of-freedom adjustment is also descriptive. Neither null R² quantiles
nor its mean's Monte Carlo uncertainty form a confidence interval for the
observed effect. Historical all-profile jackknife intervals must not be
attached to the ≥2 or ≥3 estimates.

Sources: [calibration guide](analysis_extensions/review_revision_v4_3/CALIBRATION_README.md),
[rejection summaries](analysis_extensions/review_revision_v4_3/calibration_results/calibration_type1_error_summary.csv),
[null-effect summaries](analysis_extensions/review_revision_v4_3/calibration_results/calibration_null_effect_summary.csv).

## Paired-marker turnover remains uncertain

The principal paired analysis uses the same 216 men from 98 sites and 50,000
shared cluster bootstrap draws. Broad-L1 Δ(Y−mtDNA) is −0.106381, with a
95% percentile interval −0.267291 to 0.002024. The AADR ISOGG-prefix encoding
gives −0.011292, with interval −0.154022 to 0.075681. These 12 prefix categories
are nomenclature groupings, not a uniform phylogenetic depth.

Finite-sample sensitivities use separate 10,000-draw bootstrap streams.
Broad-L1 noise-floor subtraction gives Δ = +0.023726 (percentile interval
−0.104996 to +0.126519); plug-in bias correction gives +0.021784
(−0.134562 to +0.128687). All six raw/adjusted percentile intervals in that
extension, across both encodings, contain zero. The different raw interval
endpoints in the 10,000-draw extension and 50,000-draw main analysis must not
be conflated.

Both corrections truncate corrected transition TV at zero in the point and
bootstrap calculations. Their fixed correction terms do not propagate
uncertainty in the working model. For the observed plug-in-corrected transitions,
none required truncation; bootstrap truncation can still matter. Basic,
percentile and median-centred intervals are separately labelled; the statement
that all percentile intervals include zero does not imply all interval types
do. A sign change after correction demonstrates sensitivity to its assumptions,
not that a biological contrast is absent or completely explained by bias.

Source: [adjusted TV summaries](analysis_extensions/statistical_extensions_v4/results/paired_male_tv_adjusted_cluster_bootstrap_summary.csv).

## Archival results and scope

The all-profile categorical-period models, all-profile 1,999-resample global
sensitivities, all-profile effect intervals and historical Figure S1 remain
available for transparent comparison. Figure S1 calibrates that all-profile
design. Figure S2 assesses the September thresholds. The AmtDB v1.009 audit and Figure 6
remain historical because the exact original metadata CSV is missing. None
of the v4.3 statistical checks requires a new AmtDB export or adds new source
individuals.
