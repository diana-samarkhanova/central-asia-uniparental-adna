# H1. Change in mtDNA frequency before and after 900 BCE

H1 compares the rates of change in the combined frequency of mtDNA A/B/C/D/F/G/Y/Z in Kazakhstan and Kyrgyzstan. The investigators chose the region, lineage set and period contrasts after examining the data. The [analysis plan](../../../ANALYSIS_PLAN.md) fixes the definitions for this comparison.

Use the [main runner](../README.md) from the repository root. It applies the catalogue corrections before running [trend.R](trend.R).

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../trend-results
```

## Period counts and time models

[Period frequencies](results/trend_period_frequencies.csv) give carrier counts, classifiable calls and contributing sites. The eight periods contain 279 classifiable calls. The coordinate-adjusted model uses 278, because the location of DA56 is uncertain. Period intervals use 9,999 whole-site bootstrap draws with seed 20261202, treating dates and calls as given. Intervals are blank for fewer than three sites or identical proportions across sites.

[Linear probability models](results/trend_linear_probability.csv) report percentage points per millennium. Each individual contributes one observation, dated as 1950 minus years BP. Models adjust for latitude, longitude, country and study where estimable. Intervals use site-clustered CR1 standard errors and a t reference with one fewer degree of freedom than the number of sites.

The two lines meet at 900 BCE. Select `KZ_KG`, `mt8`, `piecewise`, `-900`, `after` for the post-900 slope. The column `p_difference_slopes` tests the difference between slopes. Alternative fits place the boundary at 1200 or 600 BCE. These fixed dates do not estimate the onset of a change. A two-segment slope requires at least two sites and two distinct dates on each side. The Kazakhstan and Gnecchi-Ruscone (2021) subsets also have separate fits from 900 BCE onward.

The [two-boundary model](results/trend_two_knots.csv) tests jointly for slope changes at 900 BCE and 301 CE. [Logistic models](results/trend_logistic.csv) give odds ratios per millennium and test changes in log-odds slopes. Only studies with both carriers and noncarriers contribute to models with study intercepts. The table records denominators and reasons for unavailable estimates. The same site-cluster correction and t reference apply.

Sensitivity analyses omit each lineage in turn, examine D and F separately and together, and add M10, M11 and N9. Carriers of an omitted lineage remain in the denominator. Intervals and tests are nominal. The rows labelled `KZ_KG_without_Berel_Eleke_Sazy` omit Berel and Eleke Sazy, where locations differ between sources.

## Additional published series

The [period contrasts](results/trend_validation_contrasts.csv) compare B4 and pooled B6–B8 with B3. The public calculation subtracts counts for AADR individuals with supplemented calls from combined counts. A second calculation excludes two possible Birlik duplicates. The additional series was known before the analysis plan was written.

To recalculate from site counts, supply `--private-data-dir` to the main runner or run

```sh
Rscript analysis_extensions/planned_analysis/trend/additional_h1.R --data PATH_TO_COUNTS/additional_site_counts.csv --out ../additional-trend
```

[Study counts](external/additional_source_support.csv) identify the contributing publications. The [bootstrap contrasts](external/additional_cluster_contrasts.csv) resample sites jointly across periods, retaining draws with classifiable observations in both. Only three sites contribute to B3 in the additional series, and 19 of 21 observations come from Koken. [Table 4 methods](../joint/README.md#joint-resampling-of-sites) explain why this interval is withheld.
