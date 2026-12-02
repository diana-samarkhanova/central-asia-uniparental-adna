# Ancient mitochondrial and Y-chromosomal lineages in Central Asia

This repository follows published maternal and paternal lineages across 3500 BCE–1500 CE in Kazakhstan, Kyrgyzstan, Tajikistan, Turkmenistan and Uzbekistan. The [individual-level catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) links 489 people at 136 archaeological sites to their original AADR and publication identifiers. It preserves the reported mtDNA and Y assignments, including alternative genetic representations used for individual markers. There are 438 mtDNA calls and 229 Y calls.

## Exploratory lineage trajectories

The eight mtDNA lineages, Y-lineage sets, Kazakhstan–Kyrgyzstan comparison and displayed period contrasts were selected after the data had been inspected. These analyses describe the sampled burials. Their confidence intervals and nominal tests are conditional on those choices and do not account for searching across possible regions, intervals and lineage definitions.

![Marker frequencies by period and paired descriptive contrasts](analysis_extensions/manuscript_revision/figure2_preview.png)

For the mtDNA set A, B, C, D, F, G, Y and Z, the proportion across the eight Kazakhstan–Kyrgyzstan time bins was 33%, 15%, 6%, 36%, 48%, 55%, 80% and 77% in chronological order. With a single fixed hinge at 900 BCE, the fitted slopes in percentage points per millennium were −8.7 before the boundary (95% site-cluster interval −31.0 to 13.6) and +36.5 after it (23.8 to 49.1), adjusted for country, coordinates and source publication. In the archived model with two fixed hinges (900 BCE and 301 CE), the joint test for nonlinearity gave nominal P = 0.0064. Both models use historical time-bin boundaries and do not estimate the date of population change. [Observed counts by bin](analysis_extensions/manuscript_revision/results/mt_period_profile.csv) · [Exploratory models](analysis_extensions/manuscript_revision/results/mt_time_models.csv).

| Lineage definition | Middle through Final Bronze, 1800–901 BCE (B3) | 301–1500 CE (B6–B8) |
|---|---:|---:|
| mtDNA A, B, C, D, F, G, Y or Z | 4/65 (6.2%) | 39/59 (66.1%) |
| The same mtDNA set plus M10, M11 and N9 | 4/65 (6.2%) | 42/59 (71.2%) |
| Y assigned to R1a or R1b, among classifiable calls | 30/33 (90.9%) | 15/42 (35.7%) |

All B3 samples in this comparison come from Kazakhstan, where 55 of 68 people in the bin have central dates earlier than 1300 BCE. Each person with a classifiable call contributes equally to the displayed frequencies. Country and period-specific tables give the actual marker denominator and the number of represented sites and publications. [B3 dating audit](analysis_extensions/manuscript_revision/results/bronze_interval_dates.csv) · [Named mtDNA and Y branches](results/review-reanalysis/trajectories/named_lineage_frequencies.csv) · [Lineage frequencies](results/review-reanalysis/trajectories/period_frequencies.csv).

Among the same 107 men in B4–B8, 55 carry an mtDNA lineage in the eight-label set and 32 carry a Y lineage in C, D, N, O or Q. The paired difference (Y minus mtDNA) is −21.5 percentage points (95% site-bootstrap interval −35.5 to −9.1). Of those 32 Y assignments, 23 are Q. The paired difference has the opposite sign in B1–B3 (+14.6 points); the separate Ghalichi B4 series has 8/22 mtDNA-set carriers and 9/22 Y-set carriers (+4.5 points). A difference between memberships of two differently defined genealogical sets cannot quantify sex-specific migration or an autosomal ancestry proportion. [Paired estimates across periods and Y definitions](analysis_extensions/manuscript_revision/results/fig02_paired_contrasts.csv) · [Published qpAdm model classes for sample-matched groups](analysis_extensions/manuscript_revision/autosomal/README.md) · [Three other sample-matched autosomal examples](analysis_extensions/source_lineages/autosomal_context.md).

## How much does the overall time test depend on design?

Each site–period profile has equal weight in these country-adjusted multivariate tests. The minimum-call requirement selects different samples. The two-call cutoff was chosen after inspecting the original analysis. The table gives **Holm-adjusted P across the two markers within each specification**. The full catalogue of specifications is exploratory.

| Minimum calls per profile | Profiles, mtDNA / Y | Categorical period, mtDNA / Y | Linear year, mtDNA / Y | Spline year, mtDNA / Y |
|---:|---:|---:|---:|---:|
| 1 | 170 / 118 | 0.0002 / 0.0009 | 0.0002 / 0.1574 | 0.0002 / 0.0388 |
| 2 | 71 / 48 | 0.2224 / 0.0140 | 0.0124 / 0.5534 | 0.0422 / 0.0422 |
| 3 | 40 / 22 | 0.4203 / 0.0720 | 0.6500 / 0.6500 | 0.3968 / 0.3968 |

The categorical test asks whether composition differs among periods. The linear test asks whether there is a directional component across mean calendar dates. The apparent mtDNA result changes with both the question and the inclusion rule. The original all-profile run used a different random stream. Exact legacy values and parity checks are available alongside the new grid. [306 specifications, effect sizes, denominators and raw P](results/review-reanalysis/specifications/specification_grid.csv) · [Calibration, paired power simulations and scope](results/review-reanalysis/specifications/README.md).

## Sampling, turnover and continuity

- One study provides 201/238 individuals (84.5%) dated before 900 BCE. From 900 BCE onward, only 33/251 individuals come from outside Kazakhstan and Kyrgyzstan. Under the original date encoding, 187 of 487 usable printed intervals (38.4%) span a period boundary. Two intervals have reversed limits. Mapping historical 1 BCE to astronomical year zero gives 189 of 487; one numeric date outside its printed range is flagged separately. [Dating audit](results/review-reanalysis/trajectories/published_date_intervals.csv). [Geographic and publication coverage](results/review-reanalysis/trajectories/geography_study_counts.csv).
- Across seven transitions and two markers, none of the 14 broad-category turnover estimates cleared the Holm threshold in the country-conditioned sampling null. Few sites span adjacent periods. Restricting the drift model to countries represented by at least two sites in each period removed the only mtDNA transition that exceeded every upper model bound in the less restrictive design. Effective haploid population sizes in these models are sensitivity parameters. The sampling design cannot identify a unique demographic history. [Transition tests, site-standardized diversity and drift sensitivity](results/review-reanalysis/turnover/README.md).
- Within comparable country–period strata for men with calls at both markers, the probability of matching a Y category was 0.410 within sites and 0.259 between sites. For mtDNA it was 0.095 and 0.073. Marker resolution and cemetery sampling both affect these measures. [Site clustering and within-study sensitivity](results/review-reanalysis/turnover/site_structure.csv).

## Data and reproduction

The [manuscript figure project and additional checks](analysis_extensions/manuscript_revision/README.md) rebuild four primary figures and Supplementary Figure S1, including their numerical plot data. The same entry point reproduces the geographic restriction, restored mtDNA assignments, dating and model diagnostics reported in the manuscript.

1. Start with the [source-labelled catalogue](analysis_extensions/source_lineages/results/source_lineages.csv), [study citations](analysis_extensions/source_lineages/results/study_sources.csv) and [source reconstruction](analysis_extensions/source_lineages/README.md). The five-country AADR catalogue contains 501 people before applying the time window. The original [project-coded input](data/derived/central_asia_analysis_input_v1.csv) reproduces the historical models.
2. For the new analyses, use [the review reproduction instructions](REVIEW_REANALYSIS.md). For the historical analysis and revised-model calibrations, use [the archived reproduction routes](REPRODUCTION.md). [September estimates and their original analysis designation](PRIMARY_RESULTS.md).
3. In the publication-enriched sensitivity, 65 further records met the regional, date and marker criteria. Five previously missing male Y calls at Berel and 21 eligible mtDNA calls were recovered for people already in the AADR catalogue. The full expansion gives 52/137 mtDNA-set carriers in B4 in Kazakhstan–Kyrgyzstan (AADR alone, 30/84) and a paired B4–B8 difference of −16.8 percentage points (137 men). Adding Ghalichi alone to AADR gives 50/126 and −17.1 points (129 men). Two possible duplicate burials are flagged and excluded in a separate scenario. Four Golden Horde records remain aggregate-only. [Cohort definitions and provenance](analysis_extensions/manuscript_revision/expanded/README.md) · [Counts by period](analysis_extensions/manuscript_revision/results/mt_fractions.csv) · [All paired contrasts](analysis_extensions/manuscript_revision/results/paired_contrasts.csv).

The AADR v66.p1 annotation is pinned to Harvard Dataverse file 13994518, version 14.0. Its CC0 designation and citations are recorded in the [source registry](data/SOURCES.tsv). Other third-party resources retain their own terms. The historical AmtDB v1.009 export remains unavailable. This branch is a draft for scientific review. [Licensing and citations](THIRD_PARTY_NOTICES.md) · [Release checklist](PUBLIC_RELEASE_CHECKLIST.md).
