# Expected within-site sharing under permutation

The H3 statistic compares two differences. For each marker, subtract the probability of a match between sites from the probability within sites. Subtract the mtDNA difference from the Y difference. Sites, unordered pairs of sites and eligible country–period cells receive equal weight at their respective steps. The tables here express H3 in percentage points.

In the AADR sample across all periods, H3 is +14.92 points. Its exact conditional expectation is −3.69 and the mean of 9,999 permutations is −3.72. In the combined late sample, the observed value of −3.58 lies above its expectation of −10.27. The study mix at each site affects the expectation, so the sign of H3 alone can be misleading.

## Calculation

Within a country, period and publication, each man's two marker labels move together. Site sample sizes and the distribution of publications across sites remain fixed.

For two positions from the same publication, average over all distinct pairs of men from that publication in the cell. For positions from different publications, average over all combinations from the two groups. Applying the original weights to these averages gives the exact conditional mean. The script computes it using rational arithmetic. Separately, it obtains random permutations from `cell_structure` in [joint.py](../joint/joint.py) and checks eligibility, estimates and p values against [the main comparisons](../joint/results/plan_tests.csv).

## Outputs

| Table | Public run | With source data | Contents |
| --- | ---: | ---: | --- |
| [h3_null_means.csv](results/h3_null_means.csv) | 13 | 28 | Overall and window estimates have an empty `omitted_cell`. Ten AADR rows each omit one cell from the full series. |
| [h3_cell_means.csv](results/h3_cell_means.csv) | 10 | 45 | Single-cell diagnostics. Cohorts overlap. |
| [h3_early_leave_one_out.csv](results/h3_early_leave_one_out.csv) | 4 | 8 | Each of four early cells omitted in turn from B1–B3, for AADR and, with source data, the combined sample. |

The early omissions were added on 4 December 2026 to assess the influence of individual cells. They do not test an early versus late difference.

`observed_pp`, `expected_exact_pp` and `expected_mc_pp` give the observed H3, its exact expectation and the simulated mean. `observed_minus_expected_pp` retains the sign of the deviation. `null_sd_pp` quantifies variation among permutations. `mc_se_mean_pp` measures only the simulation error of the mean.

The two-sided `p_perm` doubles the smaller inclusive tail probability, with one added to the numerator and denominator of each tail and an upper limit of one. These p values are descriptive and unadjusted. If no distinct labels can move between sites, `draws` is zero. An invariant statistic has no p value. When no cell qualifies, only the counts are populated.

## Reproduce

The [main runner](../README.md) includes these tables. For a standalone check from the repository root, choose a new output directory.

```sh
python analysis_extensions/planned_analysis/h3_expectation/h3_permutation_audit.py --project . --out ../h3-results
```

For all cohorts, add `--data SOURCE_DIRECTORY` pointing directly to the directory containing `sources.json`.
