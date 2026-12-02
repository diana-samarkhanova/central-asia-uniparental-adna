# mtDNA lineage frequencies before and after 900 BCE

H1 asks whether the frequency of eight mtDNA lineages (A, B, C, D, F, G, Y and Z) changed at different rates before and after 900 BCE in Kazakhstan and Kyrgyzstan. The region, lineages and period contrasts were chosen after inspection of the data. The [analysis plan](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/360579e2163634db28a3a23f5378f1bfa1cb4dbb/ANALYSIS_PLAN.md) records the definitions used in this reanalysis.

## Run from the repository root

Use a terminal, including the Terminal tab in RStudio. The public analysis needs base R and the files in this repository.

```sh
Rscript analysis_extensions/planned_analysis/trend/trend.R --repo . --out ../mtDNA-trend
```

## Read the output

- [Period frequencies](results/trend_period_frequencies.csv) give the number of carriers, the classifiable denominator and the number of sites for each period. The 95% intervals come from 9,999 whole-site bootstrap samples (seed 20261202). A blank interval means fewer than three contributing sites or the same observed frequency at every site. The bootstrap treats dates and lineage calls as given.
- [Linear probability models](results/trend_linear_probability.csv) give slopes in percentage points per millennium. Each row of the input represents one individual, dated on the scale 1950 minus years BP. The models adjust for latitude, longitude, country and study wherever estimable. Intervals use site-clustered CR1 standard errors and a t reference with one fewer degree of freedom than the number of sites. The fitted lines meet at 900 BCE. Separate fits move that boundary to 1200 or 600 BCE to assess sensitivity. These dates were specified in the plan. None was estimated from the data.
- The linear table reports the test for a slope difference on either side of a single boundary. The [two-boundary model](results/trend_two_knots.csv) tests for changes at 900 BCE and 301 CE jointly. A two-segment slope is omitted when either side has fewer than two sites or two distinct dates. Kazakhstan-only and Gnecchi-Ruscone 2021 estimates include a separate slope fitted from 900 BCE onward.
- [Logistic models](results/trend_logistic.csv) express each slope as an odds ratio per millennium and test the change in slope on the log-odds scale. Only studies containing both carriers and noncarriers contribute to the model with study intercepts. The table records how many individuals and studies contributed, along with reasons for fits that could not be estimated. Intervals use the same site-cluster correction and t reference as the linear models.

Sensitivity analyses omit each of the eight lineages in turn, examine D and F separately and together, and expand the set to include M10, M11 and N9. Individuals carrying an omitted lineage still count in the denominator. These overlapping comparisons report nominal intervals and tests.

The rows labelled `KZ_KG_without_Berel_Eleke_Sazy` repeat the eight-lineage model at 900 BCE after omitting Berel (SITE0011) and Eleke-Sazy-2 (SITE0024), where the reported coordinates differ between sources.

## Additional published individuals

The [period contrasts](results/trend_validation_contrasts.csv) compare B4 and pooled B6–B8 with B3. To recover the contribution of the additional series, the script subtracts counts for the AADR individuals with supplemented marker calls from counts for the expanded sample. It repeats the calculation after excluding two possible Birlik duplicates. The additional series had already been examined before the analysis plan was written.

With the supplementary site counts, run the following command for a direct calculation. Replace the input path with the location of your copy.

```sh
Rscript analysis_extensions/planned_analysis/trend/additional_h1.R --data /path/to/additional_site_counts.csv --out ../mtDNA-additional
```

[Study counts](external/additional_source_support.csv) identify which publications contributed to each period. The [bootstrap contrasts](external/additional_cluster_contrasts.csv) resample sites across the two periods together. Each selected site carries its observations from both periods. Percentile intervals use only draws with classifiable observations in both periods. Few B3 sites and a large contribution from one study limit the precision of the comparison.
