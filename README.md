# Ancient mitochondrial and Y-chromosomal lineages in Central Asia

This repository follows published maternal and paternal lineages across 3500 BCE–1500 CE in Kazakhstan, Kyrgyzstan, Tajikistan, Turkmenistan and Uzbekistan. The [individual-level catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) links 489 people at 136 archaeological sites to their original AADR and publication identifiers. It preserves the reported mtDNA and Y assignments, including alternative genetic representations used for individual markers. There are 438 mtDNA calls and 229 Y calls.

## Which lineages changed?

![Published mtDNA and Y-lineage frequencies by period, and the paired comparison in 107 men](results/review-reanalysis/trajectories/lineage_trajectories.svg)

The clearest descriptive contrasts are in Kazakhstan and Kyrgyzstan. In the late Bronze Age bin the available samples for this two-country comparison all come from Kazakhstan. Frequency estimates below weight individuals equally and give the denominator for each marker. The [frequency tables](results/review-reanalysis/trajectories/period_frequencies.csv) also report missing or unresolved calls, site counts and study counts.

| Lineage definition | 1800–901 BCE (B3) | 301–1500 CE (B6–B8) |
|---|---:|---:|
| mtDNA A, B, C, D, F, G, Y or Z | 4/65 (6.2%) | 39/59 (66.1%) |
| The same mtDNA set plus M10, M11 and N9 | 4/65 (6.2%) | 42/59 (71.2%) |
| Y assigned to R1a or R1b, among classifiable calls | 30/33 (90.9%) | 15/42 (35.7%) |

In a continuous-time model for Kazakhstan and Kyrgyzstan, the eight-label mtDNA set increased by 20.7 percentage points per millennium (95% site-cluster interval 6.7–34.6), conditional on country, coordinates and study. In directly dated samples the slope was 18.4 points (2.4–34.3). For Y R1a/R1b, the linear slope was −8.5 points (−26.0 to 9.0). Individual subclade trajectories and dates allow readers to examine which assignments contribute to these contrasts. [U4, U5, U7, R1a, R1b and R2 by country and period](results/review-reanalysis/trajectories/named_lineage_frequencies.csv) · [Time models and sensitivity analyses](results/review-reanalysis/trajectories/continuous_time.csv).

Among the **same 107 men at 65 sites** in Kazakhstan and Kyrgyzstan from 900 BCE–1500 CE, 55/107 (51.4%) carried an mtDNA lineage in the eight-label set and 32/107 (29.9%) carried a Y lineage in C, D, N, O or Q. The paired difference (Y minus mtDNA) was −21.5 percentage points (95% site-bootstrap interval −35.5 to −9.1). Removing Q from the Y set changes the magnitude considerably. These statistics describe membership of specified lineage sets. Genome-wide ancestry requires separate evidence. [Paired estimates and alternative definitions](results/review-reanalysis/trajectories/paired_male_contrasts.csv) · [Sample-matched autosomal examples from the source publications](analysis_extensions/source_lineages/autosomal_context.md).

## How much does the overall time test depend on design?

Each site–period profile has equal weight in these country-adjusted multivariate tests. The minimum-call requirement selects different samples. The two-call cutoff was chosen after inspecting the original analysis. The table gives **Holm-adjusted P across the two markers within each specification**. The full catalogue of specifications is exploratory.

| Minimum calls per profile | Profiles, mtDNA / Y | Categorical period, mtDNA / Y | Linear year, mtDNA / Y | Spline year, mtDNA / Y |
|---:|---:|---:|---:|---:|
| 1 | 170 / 118 | 0.0002 / 0.0009 | 0.0002 / 0.1574 | 0.0002 / 0.0388 |
| 2 | 71 / 48 | 0.2224 / 0.0140 | 0.0124 / 0.5534 | 0.0422 / 0.0422 |
| 3 | 40 / 22 | 0.4203 / 0.0720 | 0.6500 / 0.6500 | 0.3968 / 0.3968 |

The categorical test asks whether composition differs among periods. The linear test asks whether there is a directional component across mean calendar dates. The apparent mtDNA result changes with both the question and the inclusion rule. The original all-profile run used a different random stream. Exact legacy values and parity checks are available alongside the new grid. [306 specifications, effect sizes, denominators and raw P](results/review-reanalysis/specifications/specification_grid.csv) · [Calibration, paired power simulations and scope](results/review-reanalysis/specifications/README.md).

## Sampling, turnover and continuity

- One study provides 201/238 individuals (84.5%) dated before 900 BCE. From 900 BCE onward, only 33/251 individuals come from outside Kazakhstan and Kyrgyzstan. Of 487 records with interpretable date intervals consistent with the numeric AADR date, 187 (38.4%) span an internal period boundary. The interval calculation excludes two records with conflicting numeric and displayed dates. [Dating audit](results/review-reanalysis/trajectories/published_date_intervals.csv). [Geographic and publication coverage](results/review-reanalysis/trajectories/geography_study_counts.csv).
- Across seven transitions and two markers, none of the 14 broad-category turnover estimates cleared the Holm threshold in the country-conditioned sampling null. Few sites span adjacent periods. Restricting the drift model to countries represented by at least two sites in each period removed the only mtDNA transition that exceeded every upper model bound in the less restrictive design. Effective haploid population sizes in these models are sensitivity parameters. The sampling design cannot identify a unique demographic history. [Transition tests, site-standardized diversity and drift sensitivity](results/review-reanalysis/turnover/README.md).
- Within comparable country–period strata for men with calls at both markers, the probability of matching a Y category was 0.410 within sites and 0.259 between sites. For mtDNA it was 0.095 and 0.073. Marker resolution and cemetery sampling both affect these measures. [Site clustering and within-study sensitivity](results/review-reanalysis/turnover/site_structure.csv).

## Data and reproduction

The [manuscript figure project and additional checks](analysis_extensions/manuscript_revision/README.md) rebuild four primary figures and Supplementary Figure S1, including their numerical plot data. The same entry point reproduces the geographic restriction, restored mtDNA assignments, dating and model diagnostics reported in the manuscript.

1. Start with the [source-labelled catalogue](analysis_extensions/source_lineages/results/source_lineages.csv), [study citations](analysis_extensions/source_lineages/results/study_sources.csv) and [source reconstruction](analysis_extensions/source_lineages/README.md). The five-country AADR catalogue contains 501 people before applying the time window. The original [project-coded input](data/derived/central_asia_analysis_input_v1.csv) reproduces the historical models.
2. For the new analyses, use [the review reproduction instructions](REVIEW_REANALYSIS.md). For the historical analysis and revised-model calibrations, use [the archived reproduction routes](REPRODUCTION.md). [September estimates and their original analysis designation](PRIMARY_RESULTS.md).
3. Of 69 records from three publications without an exact AADR ID, 65 have a regional date in scope and at least one marker call. Four further records have aggregate evidence only. Koken could be examined separately: adding 19 Bronze Age individuals supplies one additional site; only six mtDNA calls and no Y calls have entire dating intervals inside B3. The 22 supplemental mtDNA calls belong to people already in the catalogue. [Supplement audit](analysis_extensions/source_lineages/results/supplement_audit.csv) · [Koken site sensitivity](analysis_extensions/source_lineages/results/koken_site_sensitivity.csv) · [Supplemental mtDNA assignments](analysis_extensions/source_lineages/results/mt_publication_crosswalk.csv).

The AADR v66.p1 annotation is pinned to Harvard Dataverse file 13994518, version 14.0. Its CC0 designation and citations are recorded in the [source registry](data/SOURCES.tsv). Other third-party resources retain their own terms. The historical AmtDB v1.009 export remains unavailable. This branch is a draft for scientific review. [Licensing and citations](THIRD_PARTY_NOTICES.md) · [Release checklist](PUBLIC_RELEASE_CHECKLIST.md).
