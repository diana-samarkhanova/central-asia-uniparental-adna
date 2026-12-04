# Ancient mitochondrial and Y-chromosomal lineages in Central Asia

This repository contains published mitochondrial DNA (mtDNA) and Y-chromosome assignments from archaeological burials in Kazakhstan, Kyrgyzstan, Tajikistan, Turkmenistan and Uzbekistan. The catalogue covers 489 people at 136 sites dated to 3500 BCE–1500 CE. Of these, 451 have a call for at least one marker (438 mtDNA, 229 Y). Each row identifies the individual, the source study and the AADR record used for each marker. [Individual catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) · [Study citations](analysis_extensions/source_lineages/results/study_sources.csv)

## Reproduce the results

The linked individual CSV is the original published snapshot. The commands below apply the documented lineage and locality corrections in a temporary working copy. To inspect the corrected catalogue yourself, run `python analysis_extensions/source_lineages/runtime.py --workspace ../central-asia-catalogue` and open `analysis_extensions/source_lineages/results/source_lineages.csv` in that directory. [Corrections and source records](analysis_extensions/source_lineages/README.md)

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

A model with a fixed boundary at 900 BCE gave an early mtDNA slope of −8.5 percentage points per millennium (95% site-clustered interval −30.8 to +13.9) and a later slope of +36.1 (+23.4 to +48.8), adjusting for country, coordinates and publication. The joint test at 900 BCE and 301 CE gave nominal *P* = 0.0074. In the additional series, the set occurred in 2/21 people in 1800–901 BCE and 21/44 in 900–201 BCE. Different studies contributed to the two periods. [Model estimates](analysis_extensions/planned_analysis/trend/results/trend_linear_probability.csv) · [Two-boundary model](analysis_extensions/planned_analysis/trend/results/trend_two_knots.csv) · [Additional series](analysis_extensions/planned_analysis/trend/results/trend_validation_contrasts.csv)

**Paired frequencies (H2).** From 900 BCE to 1500 CE, the Y set C/D/N/O/Q occurred in 32 of 106 men with both markers, compared with 55 of 106 for the mtDNA set. The difference was −21.7 percentage points (95% site-bootstrap interval −35.6 to −8.9, permutation *P* = 0.0023). Before 900 BCE it was +14.6 points in 48 men. The change was −36.3 points (−56.8 to −18.7) when sites were resampled jointly across both windows. [Paired counts](analysis_extensions/planned_analysis/social/results/h2_paired.csv) · [Window contrasts and tests](analysis_extensions/planned_analysis/joint/results/plan_tests.csv)

The choice of Y lineages matters. The 22 additional men from the later window gave +4.5 points with Q. Excluding Q from the set while retaining its carriers gave −43.4 points in AADR and −31.8 in the additional series. All six early paired Y-Q calls in AADR were Q1b, which also occurs later. These marker frequencies alone cannot establish the direction of sex-specific migration.

**Within-site sharing (H3).** Across the five countries surveyed, 10 country–period groups in four countries met the site requirements (102 men, 30 sites). The excess of within-site over between-site agreement was 14.9 points greater for Y than for mtDNA (*P* = 0.0144). The contrast was +26.9 points before 900 BCE and +6.9 later (*P* = 0.3104 for the later window). Omitting the early Turkmenistan group reduced the overall estimate to +7.9 points (*P* = 0.1048). The data offer little support for a persistent difference across periods. All *P* values are descriptive. [Site comparisons](analysis_extensions/planned_analysis/social/results/h3_structure.csv) · [Permutation tests and cell omissions](analysis_extensions/planned_analysis/joint/results/plan_tests.csv) · [Shared-sample sensitivity and Holm correction](analysis_extensions/planned_analysis/joint/README.md) · [Analysis decisions](ANALYSIS_DEVIATIONS.md)

## How much does the overall time test depend on design?

The five-country models give each site–period profile equal weight and adjust for country. More stringent inclusion thresholds exclude many sites. Requiring two calls was a retrospective choice in the September analysis. The table shows Holm-adjusted *P* values across the two markers within each model.

| Minimum calls per profile | Analysed profiles, mtDNA / Y | Categorical period, mtDNA / Y | Linear year, mtDNA / Y | Spline year, mtDNA / Y |
|---:|---:|---:|---:|---:|
| 1 | 170 / 118 | 0.0002 / 0.0009 | 0.0002 / 0.1600 | 0.0002 / 0.0363 |
| 2 | 71 / 48 | 0.2224 / 0.0130 | 0.0124 / 0.5457 | 0.0422 / 0.0422 |
| 3 | 40 / 22 | 0.4203 / 0.0792 | 0.6378 / 0.6378 | 0.3522 / 0.3522 |

The categorical model allows the composition to vary freely among periods. The linear model tests for a directional trend with calendar year. For mtDNA at the two-call threshold, these tests give different answers. [Full model grid and effect sizes](analysis_extensions/review_reanalysis/current_results/specification_grid.csv) · [September estimates and calibration](PRIMARY_RESULTS.md)

## Sampling, turnover and continuity

Narasimhan et al. contributed 201 of 238 individuals before 900 BCE. From 900 BCE onwards, 33 of 251 came from outside Kazakhstan and Kyrgyzstan. Few sites span adjacent periods. None of the 14 broad-category turnover estimates met the Holm-adjusted threshold under a model that shuffled calls within country while preserving site–period sample sizes. [Geographic and publication counts](results/review-reanalysis/trajectories/geography_study_counts.csv) · [Turnover, diversity and drift estimates](analysis_extensions/review_reanalysis/current_results)

## Data and reproduction

The reported Y call A1 for AIG001 is retained as basal for the analysis. The 10 Boz-Barmak records share one approximate site coordinate reconstructed from the published locality description. DA56 has conflicting site attributions and contributes to chronological comparisons only where its markers meet the inclusion criteria. Spatial analyses use coordinates for 488 people at 135 sites. [Source annotations and provenance](analysis_extensions/source_lineages/README.md)

The catalogue was reconstructed from the Allen Ancient DNA Resource (AADR) v66.p1, Harvard Dataverse version 14.0, file 13994518. AADR lists this annotation under CC0. Source-specific terms apply to the publication supplements. The original AmtDB v1.009 export is unavailable for the historical database-coverage audit. [Source registry](data/SOURCES.tsv) · [Software licence and data terms](LICENSES/README.md) · [Source citations](THIRD_PARTY_NOTICES.md)

- [Rebuild the catalogue and recover the reported marker assignments](analysis_extensions/source_lineages/README.md).
- [Compare additional publications, restored calls and possible duplicate burials](analysis_extensions/manuscript_revision/expanded/README.md).
- [Run the lineage, turnover and site–period analyses](REVIEW_REANALYSIS.md) or [reproduce the September models](REPRODUCTION.md).
