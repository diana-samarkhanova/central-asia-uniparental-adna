# Shape of the mtDNA frequency trajectory

This R script implements H1 of the [dated analysis plan](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/360579e2163634db28a3a23f5378f1bfa1cb4dbb/ANALYSIS_PLAN.md). This is a sensitivity analysis of already-inspected samples. Its results do not identify a historical breakpoint.

Run the following with base R. Replace the paths with the location of the script, the published repository checkout and an output directory.

```sh
Rscript trend.R --repo /path/to/repository --out /path/to/results
```

The repository supplies the AADR-based encoded input, the source-resolved lineage table and the aggregate mtDNA counts from the earlier publication-enriched analysis. No personal records are written. The reference interval uses the existing numeric scale, 1950 minus the central date in years BP, and the existing B1–B8 boundaries. The full region for these checks comprises Kazakhstan and Kyrgyzstan.

- **Linear probability models.** Each person contributes a binary response, with country, coordinates and source fixed effects wherever they vary. Reuse of the repository's `fit_time` preserves the common support and the site-clustered CR1 covariance with t-based intervals. Each hinge model is continuous at its stated boundary. A segment slope is reported in percentage points per millennium. The single-hinge equality test and the joint two-hinge test are reported separately. The alternative hinges are sensitivity checks; no optimal date is selected. A two-segment model is left blank when either side has fewer than two distinct dates or sites. Within-study and Kazakhstan-only late-only models fit the dates from 900 BCE onwards directly.
- **Logistic models.** The same outcome, geography, study adjustments and knots are used. Study cells that have no variation in the response are removed. Their intercepts otherwise diverge; their removal restricts the estimand to the informative studies. The reported sample-size columns distinguish complete input from information used. The site-score sandwich uses the CR1 finite-sample factor and t quantiles with number of sites minus one degrees of freedom. The slopes are odds ratios per millennium on the two sides. Their ratio across periods is tested on the log-odds scale. Linear and logistic estimates therefore have different units. Failed fits are retained with a reason.
- **Lineage definitions.** The eight labels are A, B, C, D, F, G, Y and Z. Omitting one lineage, or using D or F alone, leaves its carriers within the classifiable denominator. The expanded set follows the original source-resolved M10/M11/N9 definition. An extra D-plus-F row is provided to describe their combined contribution. No new lineage was inferred. Period intervals are percentile intervals from 9,999 resamples of whole sites (seed 20261202). Intervals are blank if fewer than three sites contribute or the observed proportion is invariant across sites. The interval does not propagate uncertainty in dates or haplogroup assignment.
- **External contrast.** For B4 minus B3 and B6–B8 minus B3 the script subtracts the aggregate counts for the same source-completed AADR people from the full expansion to recover the separate 65-record series. It repeats this for the scenario omitting both possible Birlik duplicates. In the same-people and combined scenarios it reads the corresponding counts directly. The contrasts are descriptive. Additional records were already inspected in revision 3. Source labels and individual matching rules remain in the source supplement. Empty intervals are reported as unestimable.

The marker-definition comparisons are overlapping sensitivity analyses. Individual nominal intervals and tests do not account for the retrospective choice of these lineage sets.

An optional source-supplement check aggregates the 65 additional records directly from the publication-by-site table, independently of the archived total subtraction.

```sh
Rscript additional_h1.R --data /path/to/additional_site_counts.csv --out /path/to/external-results
```

Its output reports the study contribution within each period. The contrast interval draws whole sites from the union of the two periods, carrying each selected site's records in both periods. The reported percentile interval uses the finite draws only. The small number of B3 sites and the concentration in one publication limit its interpretation. The default public run uses the aggregate subtraction and requires no supplementary input.