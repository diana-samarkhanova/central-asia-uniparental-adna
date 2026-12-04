# Paired marker frequencies, changes over time and within-site sharing

The [plan](../../../ANALYSIS_PLAN.md) uses distinct samples for H2 and H3. The [test results](results/plan_tests.csv) contain one row per cohort, comparison and window. For the main estimates, keep rows where `omitted_cell` is empty. The ten remaining AADR rows each omit one country–period cell from the overall H3 comparison. The [deviation log](../../../ANALYSIS_DEVIATIONS.md) records which analyses followed inspection of the data. All permutation probabilities are descriptive.

## Samples used in Table 4

* H1 compares the proportion of A/B/C/D/F/G/Y/Z among people with classifiable mtDNA in B4 and B3 in Kazakhstan and Kyrgyzstan. The [regression table](../trend/results/trend_linear_probability.csv) gives the separate time slopes and site-clustered intervals.
* H2 uses all men with both classifiable markers from these two countries. A single man at a site contributes. The two definitions differ only in the inclusion of Q in the Y set. For each window, the intervals use the same random draws as the [paired counts](../social/results/h2_paired.csv).
* H3 starts with paired men from the five study countries. Each eligible country–period cell contains at least two sites with at least two men each. H3 compares exact macrogroup matches. The early and late estimates use fixed subsets of the original cells. A difference in their permutation probabilities does not test the change between them.

## Resampling the change over time

For H1 (`B4-B3`) and H2 (`change`, B4–B8 minus B1–B3), the sampling frame is the union of sites in the two windows. Each of 9,999 bootstrap samples draws as many sites as in that union, with replacement. Each selected site's multiplicity applies in both windows. The statistic is the later ratio of pooled sums minus the earlier ratio. The sums count carriers for H1 and signed paired differences for H2. The denominators are the eligible people in each window. Columns `early_sum`, `late_sum`, `early_n` and `late_n` give these quantities. `shared_sites` counts sites contributing to both windows.

Only samples with both denominators positive enter the 2.5th and 97.5th percentiles. The table reports the number used in `valid_draws`. We withhold change intervals where either window contains fewer than five sites. This reporting choice affects the sparse additional series. Its original H1 bootstrap output remains in the [additional-source table](../trend/external/additional_cluster_contrasts.csv).

## Shared-sample sensitivity

The [sensitivity table](results/h2_h3_joint.csv) applies the H3 site requirements to both outcomes in Kazakhstan and Kyrgyzstan. The macro panel requires a classifiable macrogroup for each marker. The stem panel also requires an explicit numbered mtDNA branch and an explicit Y branch at the depth of R1a. The [classification rules](../../../analysis/lineage_rules.tsv) define both depths. When records of relatedness are available, the family sensitivity keeps the first eligible individual in ID order from each documented family in that window and panel. Unreported kinship is unknown.

For both panels, each country–period cell must contain at least two sites with at least two eligible men each. The `pairs_before_site_filter` column counts eligible men before those site and cell requirements. The `paired_men`, `sites` and `cells` columns describe the sample used for **both** H2 and H3. Sites are identified within countries and counted once across repeated periods. DA56 is a singleton at the locality recorded by AADR and does not enter these comparisons.

## Outcomes and uncertainty

* **H2.** Each man contributes two binary membership indicators. The estimate is the fraction positive for Y minus the fraction positive for mtDNA. Both panels compare mtDNA A/B/C/D/F/G/Y/Z with Y C/D/N/O/Q and repeat the comparison after removing Q from the set while keeping its carriers in the denominator. They also compare lineages absent from the respective early AADR macrogroup dictionaries. The stem panel adds the analogous comparison using the early stem dictionaries. The dictionaries use all classifiable early calls of each marker in the region (B1–B3). If tested men overlap the dictionary's reference individuals, the novelty comparison is descriptive.
* **H2 interval and test.** The 95% interval resamples whole sites 9,999 times, keeping all observations at each sampled site together. For the two-sided test, the sign of the Y-minus-mtDNA difference is flipped simultaneously for all men at a site, across all its periods. Under the null, each site's signed difference has either orientation with equal probability, independently across sites. This is a symmetry assumption about these chosen binary definitions. The test enumerates every configuration for up to 16 sites with nonzero differences. With more sites it uses 9,999 random configurations and adds one to the extreme count and denominator. Zero observed differences at every site give a point estimate without a test.
* **H3.** Marker matches use equality of the actual macrogroup labels and, in a separate stem-panel row, equality of the stem labels. Sites receive equal weight for within-site matching. Unordered pairs of sites receive equal weight for between-site matching. The cell statistic is the Y excess of within- over between-site matching minus the corresponding mtDNA excess. Cells receive equal weight. H3 describes lineage agreement between two men. H2 describes carrier frequencies in individual men. Both estimates are stored as differences in probability. Multiply by 100 to express them in percentage points.
* **H3 interval and test.** The 95% jackknife interval omits a site in every period where it occurs. An interval is reported only if every original cell retains at least two sites after each deletion. The permutation assigns complete pairs of marker labels to fixed positions within country, period and publication. It preserves sample sizes at each site, publication-specific lineage frequencies and the association between the two markers within men. Under the null, paired labels are exchangeable across these positions. The test therefore assesses spatial structure conditional on study **for this contrast**. It cannot isolate a social or demographic cause. The two-sided p value doubles the smaller inclusive tail of 9,999 draws, each tail including the observed assignment with a plus-one correction. The result is capped at one. If no study block can vary across sites, or if the statistic is invariant over the sampled permutations, the reason replaces the p value.

The `permutable_units` column counts sites with nonzero sign contributions for H2, and country–period–publication blocks containing different pairs of labels at multiple sites for H3. The `permutations` column counts evaluated sign configurations or random allocations. Holm adjustment covers exactly two comparisons in the AADR macro panel, B4–B8, before family filtering: the five-lineage Y definition for H2 and macrogroup matching for H3. All other permutation p values are nominal and exploratory.

## Reproduce

From the repository root, after installing the pinned Python dependencies:

```sh
python analysis_extensions/planned_analysis/joint/joint.py --out ../joint-aadr --check
python analysis_extensions/planned_analysis/joint/joint.py --out ../joint-sources --private-data-dir SOURCE_DIRECTORY --check
```

The public run checks 20 plan and influence rows plus 120 shared-sample rows. With the [source supplement](../README.md), it checks 70 and 1,440 rows, respectively. The additional series was available before the analysis plan was written. The combined sample includes updated assignments for previously catalogued individuals as well as additional people.
