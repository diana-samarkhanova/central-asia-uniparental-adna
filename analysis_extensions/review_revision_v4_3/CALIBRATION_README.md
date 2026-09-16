# Revised fixed-design calibration (v4.3)

This is a new calibration for the revised **≥2-call primary** and **≥3-call sensitivity** categorical-period models. Historical Figure S1 remains an archival calibration of the previous all-profile models; it is not evidence for these revised fits.

## Reproduction

From the repository root:

```bash
python analysis_extensions/review_revision_v4_3/calibrate_revised_models.py
python -m unittest discover -s analysis_extensions/review_revision_v4_3 -p test_revised_calibration.py -v
```

The script defaults to verified `stable_profile_vectors.csv` and `stable_profile_cluster_tests.csv`. The optional `--profiles` and `--reference` arguments accept regenerated copies; SHA-256 must match the input hashes recorded in `calibration_plan.json`. `--check-only` checks model/statistic/raw-P parity without running the outer calibration. Other simulation sizes require a separate `--outdir` and are not the prespecified reported run.

The simulation plan was saved before examining calibration outcomes. Its settings are 1,000 outer datasets and 999 inner HC2 cluster-Rademacher resamples for each of four null generators in each of four observed designs (16,000 outer datasets; 15,984,000 inner draws), seed 20260914. Scenario-specific named random streams do not depend on execution order; exact per-replicate inner seeds are retained.

## Model parity

| Marker / threshold | Input profiles | Analysed profiles | Sites | Reduced / full rank | Effect / residual df | Observed partial R² | Raw P |
|---|---:|---:|---:|---:|---:|---:|---:|
| mtDNA ≥2 | 71 | 71 | 60 | 5 / 12 | 7 / 59 | 0.120017 | 0.2224 |
| Y ≥2 | 49 | 48 | 41 | 4 / 11 | 7 / 37 | 0.287234 | 0.0070 |
| mtDNA ≥3 | 40 | 40 | 38 | 5 / 12 | 7 / 28 | 0.232995 | 0.4203 |
| Y ≥3 | 23 | 22 | 21 | 4 / 10 | 6 / 12 | 0.570548 | 0.0360 |

The one Tajikistan Y profile is excluded at both thresholds because its country has only one eligible profile and therefore unit reduced-model leverage. This reproduces the frozen inferential exclusion; its four calls are excluded from both Y tests. All four observed pseudo-F, partial R², degrees of freedom, input/analysed counts, site counts, exclusions and original 9,999-resample raw P values pass the parity gate before any simulated datasets are generated.

The fast computation is algebraically equivalent to the explicit residual-matrix test: both residual makers annihilate the reduced fitted response, and squared Rademacher weights are one. Country/site cluster contributions to the reduced and full projections are accumulated once per outer dataset. Independent tests compare this shortcut with explicit least-squares refitting, check invariance to category rotation and country-only translation, confirm batch-size invariance and preserve count-simplex constraints.

## Null generators and limits

1. **HC2 Rademacher:** fit the observed country-only Hellinger response; multiply its leverage-adjusted residual vector by one shared ±1 weight per country–site cluster.
2. **HC2 Gaussian:** the same working model with one shared standard-normal multiplier per cluster. The inner test remains Rademacher in every scenario.
3. **Multinomial:** reconstruct integer category counts from the profile vectors; estimate one count-weighted probability vector per country with Jeffreys 0.5 smoothing per category; simulate independent counts at each observed profile size, then take square roots of proportions.
4. **Dirichlet–multinomial:** use the same country probabilities, with one latent Dirichlet probability vector per site shared across its periods; simulate counts at the observed sizes. The common method-of-moments overdispersion is estimated once from the observed design, bounded to [10⁻⁶, 0.95], and its concentration is (1 / rho) − 1. Estimates are saved in the design table.

Countries, periods, sites, profile sizes, category sets and eligible-row exclusions are fixed. Fitted null parameters are held fixed across outer datasets. The HC2 multiplier scenarios may leave the composition simplex and assess the linear working model. Conversely, country-only count probabilities plus unequal profile sizes and the nonlinear Hellinger transform need not produce a country-only Hellinger mean: the count scenarios also stress this mismatch. These four generators are conditional sensitivity checks, not an exhaustive model of archaeological sampling.

Rejection is tabulated at **0.05 and 0.025**, each with a binomial Monte Carlo standard error and a two-sided Wilson 95% interval. Intervals are per scenario, not simultaneous. The 0.025 check is relevant to a two-test Bonferroni boundary but does **not** validate the joint Holm family: cross-marker dependence, selection of the thresholds and power were not simulated. No marker-independence assumption is used.

## Results

At nominal 0.05, rejection rates were:

| Design | HC2 Rademacher | HC2 Gaussian | Multinomial | Dirichlet–multinomial |
|---|---:|---:|---:|---:|
| mtDNA ≥2 | 0.031 | 0.049 | 0.035 | 0.030 |
| Y ≥2 | 0.039 | 0.044 | 0.036 | 0.042 |
| mtDNA ≥3 | 0.041 | 0.033 | 0.024 | 0.029 |
| Y ≥3 | **0.091** | **0.085** | 0.042 | 0.033 |

The ≥2 tests show no excess rejection in these conditional scenarios and are sometimes conservative. This supports the conditional procedure checks but does not establish general validity. The sparse Y ≥3 model has excess rejection in the two HC2 multiplier scenarios: 0.091 (Wilson 95% 0.0747–0.1104) and 0.085 (0.0693–0.1039) at nominal 0.05. At nominal 0.025, both reject in 0.053 of datasets (0.0407–0.0687). This limitation strengthens the need to treat the ≥3 Y result as a sensitivity finding, not an independent confirmation or evidence that the larger raw R² means a stronger biological effect.

The simulated null mean of partial R² also depends strongly on model size and generator:

| Design | Observed partial R² | Range of null mean R² | Range of observed minus null mean |
|---|---:|---:|---:|
| mtDNA ≥2 | 0.1200 | 0.1041–0.1109 | 0.0091–0.0159 |
| Y ≥2 | 0.2872 | 0.1536–0.1905 | 0.0968–0.1336 |
| mtDNA ≥3 | 0.2330 | 0.1901–0.2290 | 0.0040–0.0429 |
| Y ≥3 | 0.5705 | 0.3215–0.4505 | 0.1200–0.2490 |

The observed-minus-null-mean quantity is **untruncated and model-specific**. It is a descriptive simulation diagnostic, not an unbiased population effect, omega squared, a confidence interval, a bias correction that should replace the original result, or a direct comparison of the two markers. The scalar isotropic degrees-of-freedom reference `df_effect / (n_profiles − rank_reduced)` is provided separately as an illustrative benchmark (Y ≥3: 6/18 = 0.3333); it is not the expected R² under all clustered multivariate nulls. Null R² quantiles describe simulated null variation, and the MCSE quantifies uncertainty in its estimated mean; neither is an uncertainty interval for the observed effect.

## Outputs

All generated results are under `calibration_results/`:

- `calibration_fixed_design_summary.csv`: four designs, parity, ranks, counts, observed F/R²/raw P and fitted count-null parameters.
- `calibration_replicates.csv`: all 16,000 outer replicates, raw inner P, F, R² and inner seed.
- `calibration_type1_error_summary.csv`: 32 rejection summaries, including Monte Carlo uncertainty.
- `calibration_null_effect_summary.csv`: 16 model/generator R² summaries with null mean and untruncated observed-minus-null-mean diagnostic.
- `supplementary_figure_S2_revised_calibration.png` and `.pdf`: the same exact rejection data at nominal 0.05; the PDF retains vector elements.
- `calibration_run_metadata.json`: input, source, fixed-plan and output hashes; actual software environment, settings and runtime.

Figure S2 was visually inspected after generation; all four panels, scenario labels, target lines and intervals are visible without clipping. No historical statistical output is replaced by these new diagnostic files.
