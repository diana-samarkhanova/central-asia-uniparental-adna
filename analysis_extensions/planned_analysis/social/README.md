# Paired frequencies and lineage sharing at burial sites

H2 compares maternal and paternal lineage frequencies in the same men in Kazakhstan and Kyrgyzstan. H3 asks whether Y lineages show more within-site clustering than mtDNA. Five countries were considered for H3. Four have eligible AADR cells, with none in Tajikistan. The lineage sets, region and 65 additional records were known when the [plan](../../../ANALYSIS_PLAN.md) was written.

Use the [main runner](../README.md) from the repository root to apply catalogue corrections and check all six tables.

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../paired-and-site-results
```

Add `--private-data-dir SOURCE_DIRECTORY` to include published updates to existing records, the additional series, family links and burial contexts. Separate analyses exclude two possible Birlik duplicates. The [source crosswalk](../../../figures/expanded/README.md) describes site matches and updates. Grouping two records under a single site code affects both resampling in H2 and pair formation in H3. See also the [Eleke Sazy comparison](../sensitivity/README.md#eleke-sazy-site-codes).

## H2. Paired frequencies

Men must have classifiable calls for both markers at the depth being compared. Broad Y assignments F, K and P, including P1 and P1~, count as reported calls but are excluded from the paired analyses.

The frequency difference is `(y_only − mt_only) / paired_men`. Multiply by 100 for percentage points. The first comparison uses mtDNA A/B/C/D/F/G/Y/Z and Y C/D/N/O/Q. The second removes Q from the Y set while retaining its carriers in the denominator. Sites with one eligible man contribute to both comparisons.

The 95% percentile interval resamples whole sites 9,999 times, keeping each man's two calls together. The random seed depends on cohort and window. A single site gives no interval. With two sites or little variation, the limits reflect very few distinct bootstrap outcomes.

Two further comparisons count labels absent from the early AADR sample in the region. The B1–B3 reference lists include all classifiable calls for each marker, even when the other marker is missing.

| Classification | mtDNA labels / individuals | Y labels / men |
| --- | ---: | ---: |
| Macrogroup | 14 / 96 | 5 / 48 |
| Named branch | 30 / 94 | 5 / 44 |

For mtDNA the branch uses the root, including HV where applicable, and the following numeric block. For Y it uses the ISOGG root, numeric block and next letter. Basal or ambiguous calls are excluded at the relevant depth. The early AADR fraction absent from its own reference list is zero by construction. A late label may be missing from the early list because few early individuals were sampled or assignments differ in resolution.

## H3. Sharing within and between sites

An eligible country–period cell has at least two sites with two or more men with both markers at each site. Rare named macrogroups remain distinct. For each marker, the analysis averages match probabilities for distinct men within each site, weighting sites equally. The corresponding probability between sites weights unordered site pairs equally. The within-site excess is the difference between these two probabilities. H3 (`delta_excess`) averages the Y excess minus the mtDNA excess over cells with equal weight.

Each site is omitted in turn across all periods. At the primary threshold of two sites per cell, the tables show the range of estimable values after omission. For cells with at least three sites initially, all original cells survive any one deletion. The 95% jackknife interval for this subset uses a Student t quantile with one fewer degree of freedom than the number of distinct sites. It is approximate with few sites. A single cell with only two sites yields a point estimate but no omission range or interval.

See [paired tests](../joint/README.md) and [conditional expectations](../h3_expectation/README.md). A shared macrogroup alone cannot establish a particular kin relationship or a postmarital residence pattern.

## Kinship and burial context

The `one_per_documented_family` comparison chooses the first eligible man in identifier order from each family for each burial context across periods. The groups connect documented relatives through the second degree, accounting for matched identifiers. Unreported kinship remains unknown.

- **Koken.** [Gill et al., Data S4C](https://doi.org/10.1126/sciadv.adw8219) found no relatives through the third degree among the 19 Bronze Age individuals. The known Early Neolithic pair falls outside the sample.
- **Boz-Barmak.** [Rymbekova et al., Figure 1](https://doi.org/10.1038/s41598-026-62891-8) described three second-degree pairs. The two additional individuals have mtDNA only. The analysis links a pair when both identifiers can be resolved.
- **Ghalichi series.** The source fields `Relation_To` and `Relation_Degree` describe kinship. Burial context is available only for individuals matched to [Figure 3A and B](https://doi.org/10.1126/sciadv.aef0108).

## Output tables

| Table | Contents |
| --- | --- |
| [Cohort coverage](results/cohort_support.csv) | Individuals, countries, sites, calls and mtDNA carriers by region and period |
| [Early reference lists](results/early_reference_dictionary.csv) | Early AADR labels and carrier counts |
| [H2 pairs](results/h2_paired.csv) | Men, sites, four paired counts, differences and intervals for each definition |
| [H3 cells](results/h3_strata.csv) | Eligible sites and men, match probabilities and contrasts |
| [H3 summaries](results/h3_structure.csv) | Estimates, denominators, jackknife limits and omission ranges |
| [H3 site omissions](results/h3_omit_site.csv) | Estimates and retention of the original cells after each deletion. Site numbers are local to the sample and window. |

Frequencies and differences use the proportion scale. Empty estimate and interval fields indicate insufficient support.
