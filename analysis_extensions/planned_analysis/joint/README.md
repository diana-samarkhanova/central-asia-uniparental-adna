# Contrasts and permutation tests for Table 4

The [plan](../../../ANALYSIS_PLAN.md) uses different samples for H2 and H3. In [plan_tests.csv](results/plan_tests.csv), select rows with an empty `omitted_cell` for the main comparisons. Ten other AADR rows each omit one country–period cell from the overall H3 estimate. The [deviation log](../../../ANALYSIS_DEVIATIONS.md) dates the additional tests. All p values are descriptive.

| Comparison | Sample and statistic |
| --- | --- |
| H1 | All classifiable mtDNA calls in Kazakhstan and Kyrgyzstan. The fraction assigned to A/B/C/D/F/G/Y/Z in B4 minus the fraction in B3. See the [separate regression estimates](../trend/results/trend_linear_probability.csv) for time slopes. |
| H2 | All men with both classifiable markers in the same two countries, including singletons. The Y C/D/N/O/Q frequency minus the mtDNA set frequency. The second definition excludes Q from the set but keeps its carriers in the denominator. |
| H3 | Paired men from eligible sites across the study region. Each country–period cell needs at least two sites with two or more paired men per site. The estimate subtracts the mtDNA excess of within-site matching from the Y excess. |

Estimates and interval limits use proportions. Multiply by 100 for percentage points. The early and late H3 estimates use subsets of the original cells. Comparing their p values does not test whether H3 changed over time.

## Joint resampling of sites

H1 compares B4 with B3. H2 compares B4–B8 with B1–B3. In each of 9,999 draws, sample with replacement from the union of sites in the two windows, preserving the size of that union. Apply each selected site's multiplicity to both windows.

In each window, divide the total number of carriers (H1) or the sum of signed paired differences (H2) by the eligible count. Subtract the early ratio from the late ratio. The columns `early_sum`, `late_sum`, `early_n` and `late_n` give the observed totals. `shared_sites` counts sites in both windows.

Only draws with both denominators positive contribute to the 2.5th and 97.5th percentiles. The table records their number in `valid_draws`. We withhold change intervals when either window has fewer than five sites. This affects the additional series. Its [original H1 bootstrap results](../trend/external/additional_cluster_contrasts.csv) remain available.

## Tests and uncertainty

**H2.** Within each window, the interval uses the same 9,999 whole-site draws as the [paired counts](../social/results/h2_paired.csv). For the test, reverse the signs of all men's paired differences at a site together across periods. Under the null either sign of a site's total is equally likely, independently across sites. For up to 16 sites with nonzero contributions, enumerate every configuration. Otherwise use 9,999 random configurations with one added to the extreme count and denominator. If every site total is zero, no test is reported.

**H3.** Match probabilities use equal weights for sites, unordered site pairs and eligible cells at their respective steps. The jackknife omits one site across all periods. The interval requires every original cell to retain two sites after each omission. The permutation moves complete pairs of labels within country, period and publication. It preserves site sizes, the study mix at each site and the association of the two markers within men. The [conditional expectation](../h3_expectation/README.md) can differ from zero.

The H3 p value doubles the smaller inclusive tail probability for 9,999 permutations, adding one to each tail count and denominator and capping the result at one. If no study block permits an exchange across sites or the statistic is invariant, the table gives the reason for omitting the test. `permutable_units` counts sites with nonzero totals for H2 or study blocks with multiple sites and distinct label pairs for H3.

## Shared-sample sensitivity

[h2_h3_joint.csv](results/h2_h3_joint.csv) applies the H3 site requirements to both outcomes in Kazakhstan and Kyrgyzstan. In B4–B8 this retains 46 of the 106 AADR men eligible for H2. The Holm correction covers two comparisons in this subset before family filtering, H2 with Q and H3 macrogroup matching. The other p values are unadjusted.

The macro panel requires both macrogroups. The stem panel also requires numbered mtDNA branches and Y branches resolved to the depth of R1a. The [classification rules](../../../analysis/lineage_rules.tsv) define both depths. The panels compare the two Y sets and labels absent from [early reference lists](../social/README.md). The stem panel adds branch-level matching and a branch-level comparison with early labels.

The family sensitivity retains the first eligible identifier per documented family within each window and panel. Unreported kinship is unknown. `pairs_before_site_filter` gives the initial count. The columns `paired_men`, `sites` and `cells` describe the common sample. Sites count once across periods within a country. DA56 is a singleton at the recorded locality.

## Reproduce

Run either command from the repository root. For the second, point `SOURCE_DIRECTORY` directly to the directory containing [sources.json](../README.md#refit-the-additional-series).

```sh
python analysis_extensions/planned_analysis/joint/joint.py --out ../joint-aadr --check
python analysis_extensions/planned_analysis/joint/joint.py --out ../joint-sources --private-data-dir SOURCE_DIRECTORY --check
```

The public run checks 20 main and influence rows plus 120 shared-sample rows. The full run checks 70 and 1,440 rows respectively. The combined series includes updated assignments for previously catalogued individuals as well as additional people.
