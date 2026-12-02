# Paired marker frequencies and within-site sharing in the same men

The [deviation log](../../../ANALYSIS_DEVIATIONS.md) specifies this retrospective comparison. The [results table](results/h2_h3_joint.csv) reports the two outcomes on exactly the same men for each cohort, family filter, time window and panel. Each row specifies a maternal and a paternal lineage definition.

## Eligibility

The geographic scope is Kazakhstan and Kyrgyzstan. Both markers must be classifiable in a man. The **macro** panel requires a macrogroup for both markers. The **stem** panel also requires an explicit numbered mtDNA branch and an explicit Y branch at the depth of R1a. The [classification rules](../../../analysis/lineage_rules.tsv) define both depths. When records of relatedness are available, the family sensitivity keeps the first eligible individual in ID order from each documented family in that window and panel. Unreported kinship is unknown.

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

The first command checks the 120 AADR rows for all eligible pairs. The second uses the [source file manifest](../README.md) and checks all 1,440 rows, including corrections to the same individuals, the separate additional series, their combination, the two possible duplicate records and the documented-family sensitivities. The output contains aggregate counts. The original [H2 and H3 tables](../social/README.md) give estimates on the samples specified before this matched analysis.
