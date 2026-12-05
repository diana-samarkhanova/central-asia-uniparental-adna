# Analysis plan for maternal and paternal lineages in Central Asia

**2 December 2026**  
[Starting revision 3662e41](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/3662e41ba7bc5efd71d39d8dc1dc1026a92bf109)  
[Original plan](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/360579e/ANALYSIS_PLAN.md)

This plan specifies the next analyses after version 3. We had already examined the data and results, including the Koken, Boz-Barmak and Ghalichi series and a sensitivity analysis excluding Berel and Eleke Sazy. The study is exploratory. This dated plan does not constitute preregistration of the original study. The [deviations log](ANALYSIS_DEVIATIONS.md) records subsequent changes to definitions, data processing and eligibility criteria.

## Samples

Retain AADR v66.p1, the dated catalogue of 489 individuals from five countries, the existing record matches and the calendar boundaries of B1–B8. Restrict H1 and H2 to Kazakhstan and Kyrgyzstan.

Report the original sample, the same individuals with calls supplemented from publications, and the 65 previously examined additional records with a date and at least one marker separately. Repeat the last analysis without the two possible Birlik duplicates. Use the combined sample for sensitivity analysis.

A newer public release or a new series can provide an independent test only after removing overlapping individuals, replicate libraries and calls already reported in the same publications. Give the periods, geographic coverage and denominators for each sample. Leave estimates blank and explain why if the necessary individuals or periods are missing.

## H1. Changes in maternal lineage frequencies over time

We expect the frequency of mtDNA A/B/C/D/F/G/Y/Z to rise in the later interval. We make no prediction about the earlier slope. Estimate the difference in frequency between B4 and B3 (B4 minus B3) in each sample. Also compare B3 with B6–B8 where both are represented.

Fit a continuous piecewise linear probability model with a knot at −900 on the common calendar scale (900 BCE). Adjust for country where it varies, geographic coordinates and source study. Cluster standard errors by site. Archaeological period boundaries vary across the region. Repeat the analysis with knots at −1200 and −600 without using the results to select a date. Report the joint test for two fixed knots at −900 and +301 separately from the single-knot test.

Fit a logistic model with the same covariates and clustering. Report odds ratios per millennium for each segment. For study fixed effects, omit studies with no outcome variation and report the change in sample size. Document weak identification, convergence failures and separation. Leave unidentified coefficients unestimated.

Report counts by period for Kazakhstan alone and for Gnecchi-Ruscone et al. (2021). Estimate slopes where the data permit, including a late slope when the early slope cannot be estimated. Examine D and F individually, omit each of the eight lineages in turn and repeat the analysis with the original expanded set including M10/M11/N9. Give frequencies with intervals that account for sampling by site. Retain full published labels. These lineage frequencies do not estimate genome-wide ancestry proportions.

## H2. Paired comparison of paternal and maternal lineages

In the later interval we expect Y-chromosomal C/D/N/O/Q to be less frequent than the eight mtDNA groups. Use all men with classifiable calls for both markers. For each period and for B1–B3 and B4–B8, estimate the paired difference in frequencies (Y minus mtDNA), report the 2 × 2 table and denominators, and resample sites for uncertainty estimates.

Repeat the analysis after removing Q from the Y set while retaining Q carriers in the denominator. Also analyse the additional records alone.

For a second comparison, use the same criterion for both markers. Count lineages absent from the corresponding B1–B3 reference list. Construct each list from all individuals with a classifiable call for that marker in the original AADR sample from Kazakhstan and Kyrgyzstan. Apply these lists unchanged to the later and additional samples.

- For macrohaplogroups, use published assignments and exclude unresolved calls.
- For mtDNA subclades, use the first letter and the complete string of digits immediately following it.
- For Y subclades, use the first letter, the following string of digits and the next letter of the ISOGG nomenclature under review.
- Treat calls lacking the required resolution and ambiguous SNP aliases as missing.

Report the denominators and coverage of each reference list. Absence from the early sample does not establish when a lineage first appeared in the region.

## H3. Lineage sharing within burial sites

The earlier observation of excess within-site matches for broad Y categories motivated this hypothesis and cannot serve as independent evidence for it.

Across the five countries, compare the same men with classifiable calls for both markers. For each marker, subtract the probability of a match between sites from the probability of a match within a site in the same country and period. H3 is the excess for Y minus the excess for mtDNA. Exclude the residual “other” category.

Each country × period cell must contain at least two sites with at least two eligible men each. Weight sites equally for within-site comparisons, distinct pairs of sites equally for between-site comparisons and eligible cells equally for the overall estimate.

Report estimates by period and overall, counts of eligible cells, sites and individuals, and estimates after omitting each site in turn. Report uncertainty where the data permit. Report the outcome for the additional series even if H3 cannot be estimated.

Repeat the calculation with one representative per documented kin group, selected by a fixed ordering of identifiers. Treat missing kinship information as unknown. Restrict analyses of social status to the categories explicitly assigned by the source authors (elite and commoner panels in Ghalichi et al., figure 3). Sharing a haplogroup does not establish genome-wide relatedness or patrilocal residence.

## Additional analyses and reporting

Use published numerical autosomal estimates from Damgaard et al. (2018a), Gnecchi-Ruscone et al. (2021) and other documented sources examined in exploratory analyses. Prefer individual matches and keep group comparisons separate. Compare carriers with non-carriers and compare periods only where the same reference component and a compatible model are available. Do not assign group means to individuals or interpret the Ghalichi model classes as percentages.

Record the published methods, phylogenetic tree or software versions, observed resolution of calls and missing information by study and marker. Repeat the analysis at a common resolution within each marker.

Report total variation (TV) and diversity in the supplement, including the null model, shared sites and correction for 14 comparisons. Refer to B3 as 1800–901 BCE. Archaeological attribution requires specialist assessment beyond the original AADR labels.

Provide runnable scripts, dependency versions and tables S1–S6 with the Russian manuscript. For each hypothesis, tabulate the original estimate, the estimate in the additional sample, any independent estimate available and the interpretation. Intervals and p-values for secondary analyses depend on the analytical choices. Report the family of comparisons without selecting rows by significance. Release original locality names, coordinates and individual records only as permitted by each source.
