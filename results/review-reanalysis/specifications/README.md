# Global period tests and their sensitivity to study design

All results use the repository's 489-individual analytical input, AADR v66.p1. They describe the published record in five Central Asian countries. No new archaeological people or haplogroup calls were added.

## Analysis history

The first archived categorical test included every nonempty site–period profile (minimum one call). The September v4.3 analysis designated a minimum of two calls after examining residuals against profile size. The three-call rule was a stringent sensitivity. No preregistration of the two-call threshold is documented. The original paper describes its calendar bins as defined in advance. That is separate from the later change in minimum profile size. The present grid is a retrospective check with its combinations determined from the existing design. It cannot confer prospective primary status on any result.

## Specification grid

The [306-row table](specification_grid.csv) crosses two markers, minimum 1/2/3 calls per site–period, three time bases and 17 sample definitions (entire catalogue, direct dates only, each of the 15 contributing studies omitted in turn). The time bases are an eight-level period factor, a single linear term for mean calendar year, and a cubic B-spline with four quantile knots for mean year. The country-adjusted null model is identical across time bases on a given analytical sample. The factor tests any difference among represented periods, the linear term tests for a linear component of the multivariate mean, and the spline allows nonlinear time variation. None of these models estimates a rate of lineage replacement or compares the two markers directly.

Within each subset, we rebuild profiles from qualified persons. We first determine the marker-specific composition and mean year of each country–site–period profile and then apply its minimum-call rule. For HC2 inference, countries with just one eligible profile are removed because their null model leverage is one. Each retained profile has equal weight. The response is the componentwise square root of observed category frequencies. Conditional on country, we compute the multivariate pseudo-F statistic and partial R², the relative reduction in residual sum of squares when adding time. The partial R² denominator changes with threshold and subset.

We use 9,999 reduced-model HC2 wild-bootstrap samples per estimable test, with a Rademacher sign shared by every profile from the same site and a plus-one P value. Time is standardized, and spline knots chosen, on eligible profiles before the singleton-country exclusion, following the archived code. We implement the same test as a quadratic form and verify parity with the original outputs. We suppress inference when effect degrees of freedom are nonpositive, residual degrees of freedom are below five, or the fit is otherwise degenerate. The table includes every attempted model. One of 306 is nonestimable: Y, direct dates, ≥3 and spline, with 11 sites and three residual degrees of freedom.

Holm adjustment is within the two-marker family at a given subset, threshold and time basis. The family retains size two if one test is nonestimable. Results are exploratory across the 153 families. Several study omissions leave the fitted sample unchanged and therefore reuse the same randomization stream. A count of models below 0.05 would treat redundant models as independent evidence. We instead provide site, study, country, period and call coverage for each fit. Across [86 comparisons](reference_parity.csv) with the September stable-profile, continuous-time and rebuilt-subset tables, the 9,999-resample run agreed on profile/site counts, degrees of freedom and all raw P values. The maximum absolute difference in partial R² was below 4 × 10⁻¹⁶.

### Full-sample categorical tests

| Marker | Minimum | Calls / fitted profiles | Sites / repeated sites | Studies | Partial R² | Two-marker Holm P |
|---|---:|---:|---:|---:|---:|---:|
| mtDNA | 1 | 438 / 170 | 132 / 31 | 13 | 0.0825 | 0.0002 |
| mtDNA | 2 | 339 / 71 | 60 / 8 | 10 | 0.1200 | 0.2224 |
| mtDNA | 3 | 277 / 40 | 38 / 1 | 10 | 0.2330 | 0.4203 |
| Y | 1 | 229 / 118 | 101 / 14 | 12 | 0.1302 | 0.0009 (extension seed) |
| Y | 2 | 156 / 48 | 41 / 5 | 10 | 0.2872 | 0.0140 |
| Y | 3 | 104 / 22 | 21 / 1 | 9 | 0.5705 | 0.0720 |

The [first archived all-profile test](../../aadr-v66p1_2026-07-25/tables/global_composition_cluster_tests.csv) gave Holm P = 0.0012 for Y ≥1. The separately seeded extension reproduced its partial R² and gave 0.0009. The table uses the extension stream throughout. For Y ≥2, 49 eligible profiles (160 calls, 42 sites) become 48 fitted profiles after excluding one four-call Tajikistan profile.

At ≥2, mtDNA gives Holm P = 0.0124 for the linear term and 0.0422 for the spline, whereas Y gives 0.5534 and 0.0422 respectively. On directly dated persons the categorical tests give ≥1 Holm P = 0.0004 (mtDNA) and 0.0007 (Y), then 0.1218 for both at ≥2. At ≥2 the Y categorical test gives 0.0566 and 0.1080 when omitting STUDY007 and STUDY012 respectively. The altered site and study composition and reduced sample size accompany these restrictions, so these results cannot isolate a single explanation.

## Calibration and conditional detection rates

The existing [S2 calibration](../../../analysis_extensions/review_revision_v4_3/CALIBRATION_README.md) assessed marginal rejection under four null generators on each of the ≥2/≥3 fixed designs using 1,000 outer simulations and 999 inner resamples. At nominal 0.05 the four rejection rates ranged from 3.0% to 4.9% for mtDNA ≥2 and 3.6% to 4.4% for Y ≥2. At ≥3, Y rejected 9.1% and 8.5% under the two HC2 residual generators. These are calibration checks on the specified designs. Power, threshold-selection uncertainty and joint two-marker Holm error were outside their design.

The new matched simulation in [run_power.py](run_power.py) directly compares minimum one versus minimum two on the same synthetic individuals. Fix countries, sites, periods and marker-qualified person counts as observed. For each marker smooth country abundances by adding 0.5 to each category count. Draw one latent broad-haplogroup composition per site from a Dirichlet distribution about its country's probabilities. Sites retain the same latent composition across their periods. The concentration (mtDNA 25.02, Y 6.81) comes from the corresponding ≥2 design in the [archived calibration](../../../analysis_extensions/review_revision_v4_3/calibration_results/calibration_fixed_design_summary.csv) and is held identical across thresholds. Given the site probabilities, draw one category per eligible individual. The synthetic late-period intervention multiplies the odds of U (mtDNA) or R (Y) in B4–B8 by 1, 2 or 4, then renormalizes probabilities. The chosen categories and direction define illustrative alternatives; they do not assert that either shift historically occurred. Common random draws couple the three alternatives.

Each cohort supplies both threshold fits. Simulations retain all qualified observed profiles for ≥1, and select ≥2 from the same people. Each test fits the global categorical period term with country adjustment and the same HC2 site-cluster test as above. We use 500 simulated cohorts per marker and odds ratio, 499 inner sign draws per fit, and 50 independent blocks of ten cohorts. Within each block and marker the same sign bank serves both thresholds and all odds ratios. Monte Carlo standard errors use block means; the paired rate contrast uses discordant detections within each simulated cohort. The approximate 95% Monte Carlo intervals quantify simulation precision, conditional on the chosen parameterization. They do not include uncertainty in the source data, concentration or choice of effect. The implementation checks its fast calculation against the direct quadratic-form test.

Read the [marginal rejection rates](power_detection_rates.csv) alongside the [paired differences](power_paired_contrasts.csv). OR = 1 gives null rejection for this generator; OR = 2 and 4 give conditional detection under the defined alternatives. The two reported marginal cutoffs (0.025 and 0.05) bracket the cutoffs relevant to a two-test Holm procedure. The two markers were simulated separately. The simulation does not model their joint dependence or estimate the actual Holm rejection probability, selection bias, demographic power in general, or power for the paired turnover comparison. Sparse countries, unequal Hellinger sampling error, site heterogeneity and the constructed effect pattern all influence how the two thresholds compare.

## Reproduction

Run from the repository root with Python, NumPy and pandas. Both scripts read the public analytical input and existing reference files by repository-relative path.

```sh
python results/review-reanalysis/specifications/run_specs.py
python results/review-reanalysis/specifications/run_power.py
```

These scripts write only their named CSVs in this directory by default. An alternate output directory can be supplied via `--output`.
