# Ancient mitochondrial and Y-chromosomal lineages in Central Asia

This repository contains published mitochondrial DNA (mtDNA) and Y-chromosome assignments from archaeological burials in Kazakhstan, Kyrgyzstan, Tajikistan, Turkmenistan and Uzbekistan. The catalogue covers 489 people at 136 sites dated to 3500 BCE–1500 CE. Of these, 451 have a call for at least one marker (438 mtDNA, 229 Y). Each row identifies the individual, the source study and the AADR record used for each marker. [Individual catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) · [Study citations](analysis_extensions/source_lineages/results/study_sources.csv)

## Reproduce the results

From the repository root, use Python 3.12 and R 4.6.1. Choose a new output directory outside the repository.

```sh
python -m pip install -r requirements.txt
python analysis_extensions/planned_analysis/reproduce.py --output ../central-asia-results
```

This command fits the regional mtDNA models, compares paired markers and estimates within-site lineage sharing from public inputs. It checks the resulting tables against the reference CSVs and writes `comparison.json`. Some comparisons use published aggregate counts. The source supplement is required to refit the additional series from individual records. [Inputs and command options](analysis_extensions/planned_analysis/README.md)

To redraw Figures 1–3 and S1–S2, follow the [RStudio instructions](analysis_extensions/manuscript_revision/README.md). The command creates an RStudio project, vector PDFs and 600 dpi PNGs with English captions.

## Exploratory lineage trajectories

The regional comparison uses Kazakhstan and Kyrgyzstan. Both the region and the lineage sets were chosen after the data had been examined. The [analysis plan of 2 December 2026](ANALYSIS_PLAN.md) records these choices and the subsequent sensitivity analyses. The 65 additional individuals from published studies had also been reviewed by that date.

![Observed lineage frequencies by period and paired marker comparisons in Kazakhstan and Kyrgyzstan](analysis_extensions/manuscript_revision/figure2_preview.png)

**Maternal lineages.** The combined frequency of mtDNA A, B, C, D, F, G, Y and Z fell across the first three periods and was higher in the later burials. The set occurred in 4/65 classifiable burials in 1800–901 BCE, 30/84 in 900–201 BCE and 39/59 in 301–1500 CE. Y lineages R1a or R1b occurred in 30/33 and 15/42 classifiable men in the first and last of these intervals. [Counts by period](results/review-reanalysis/trajectories/period_frequencies.csv) · [Named branches](results/review-reanalysis/trajectories/named_lineage_frequencies.csv)

A model with a fixed boundary at 900 BCE gave mtDNA slopes of −8.7 percentage points per millennium before the boundary (95% site-clustered interval −31.0 to +13.6) and +36.5 afterwards (+23.8 to +49.1), adjusting for country, coordinates and publication. With fixed boundaries at 900 BCE and 301 CE, the joint test for departure from a straight line gave nominal *P* = 0.0064. Among the 65 additional individuals, the set occurred in 2/21 in 1800–901 BCE and 21/44 in 900–201 BCE. Different studies contributed to the two periods. [Model estimates](analysis_extensions/planned_analysis/trend/results/trend_linear_probability.csv) · [Two-boundary model](analysis_extensions/planned_analysis/trend/results/trend_two_knots.csv) · [Additional series](analysis_extensions/planned_analysis/trend/results/trend_validation_contrasts.csv)

**Paired maternal and paternal markers.** Of 107 men dated to 900 BCE–1500 CE with both markers classified, 55 carried a lineage in the mtDNA set and 32 carried Y lineages C, D, N, O or Q. The difference (Y minus mtDNA) was −21.5 percentage points. Q accounted for 23 of the 32 Y assignments. In 3500–901 BCE the difference was +14.6 points. The estimate was +4.5 points in 22 Iron Age men from Ghalichi et al. These comparisons depend on how the two sets are defined. Each marker follows one line of descent, and the paired differences alone cannot establish sex-specific migration. [Paired counts by cohort](analysis_extensions/manuscript_revision/results/paired_contrasts.csv) · [Alternative lineage definitions](analysis_extensions/planned_analysis/social/results/h2_paired.csv) · [Published autosomal models](analysis_extensions/manuscript_revision/autosomal/README.md)

**Sharing within sites.** Both markers had to be classifiable in the same man. The Y comparison excluded unresolved calls and the broad assignments F, K and P. Across the five countries, 103 men belonged to ten country–period groups with at least two sites contributing at least two men each. The excess of within-site over between-site matches was 13.6 percentage points greater for Y than for mtDNA. Requiring at least three sites left 76 men in six groups and reduced the estimate to +6.6 points (95% site-jackknife interval −28.3 to +41.6). [Site and sample counts, estimates and intervals](analysis_extensions/planned_analysis/social/results/h3_structure.csv)

## How much does the overall time test depend on design?

The five-country models give each site–period profile equal weight and adjust for country. More stringent inclusion thresholds exclude many sites. Requiring two calls was a retrospective choice in the September analysis. The table shows Holm-adjusted *P* values across the two markers within each model.

| Minimum calls per profile | Analysed profiles, mtDNA / Y | Categorical period, mtDNA / Y | Linear year, mtDNA / Y | Spline year, mtDNA / Y |
|---:|---:|---:|---:|---:|
| 1 | 170 / 118 | 0.0002 / 0.0009 | 0.0002 / 0.1574 | 0.0002 / 0.0388 |
| 2 | 71 / 48 | 0.2224 / 0.0140 | 0.0124 / 0.5534 | 0.0422 / 0.0422 |
| 3 | 40 / 22 | 0.4203 / 0.0720 | 0.6500 / 0.6500 | 0.3968 / 0.3968 |

The categorical model allows the composition to vary freely among periods. The linear model tests for a directional trend with calendar year. For mtDNA at the two-call threshold, these tests give different answers. [Full model grid and effect sizes](results/review-reanalysis/specifications/specification_grid.csv) · [September estimates and calibration](PRIMARY_RESULTS.md)

## Sampling, turnover and continuity

Narasimhan et al. contributed 201 of 238 individuals before 900 BCE. From 900 BCE onwards, 33 of 251 came from outside Kazakhstan and Kyrgyzstan. Few sites span adjacent periods. None of the 14 broad-category turnover estimates met the Holm-adjusted threshold under a model that shuffled calls within country while preserving site–period sample sizes. [Geographic and publication counts](results/review-reanalysis/trajectories/geography_study_counts.csv) · [Turnover, diversity and drift models](results/review-reanalysis/turnover/README.md)

## Data and reproduction

The catalogue was reconstructed from the Allen Ancient DNA Resource (AADR) v66.p1, Harvard Dataverse version 14.0, file 13994518. AADR lists this annotation under CC0. Source-specific terms apply to the publication supplements. The original AmtDB v1.009 export is unavailable for the historical database-coverage audit. [Source registry](data/SOURCES.tsv) · [Software licence and data terms](LICENSES/README.md) · [Source citations](THIRD_PARTY_NOTICES.md)

- [Rebuild the catalogue and recover the reported marker assignments](analysis_extensions/source_lineages/README.md).
- [Compare additional publications, restored calls and possible duplicate burials](analysis_extensions/manuscript_revision/expanded/README.md).
- [Run the lineage, turnover and site–period analyses](REVIEW_REANALYSIS.md) or [reproduce the September models](REPRODUCTION.md).
