# Time windows, geography and source models

These checks were added on 4 December 2026 after the investigators examined the results. The [deviation log](../../../ANALYSIS_DEVIATIONS.md) records the reasons and limits. The [main runner](../README.md) includes the checks supported by the supplied inputs.

## Periods and coordinates

From the repository root, run the four public tables separately with

```sh
python analysis_extensions/planned_analysis/sensitivity/time_geography.py . --out ../time-geography
```

The first argument can also be the path to the supplementary `S1_people.csv`. The repository input uses the [catalogue correction rules](../../source_lineages/build.py).

- [H2 by period](results/S4_H2_periods.csv) reports the common denominator of paired men, counts for each lineage set and Q, and the difference in percentage points.
- [H2 contrasts](results/S4_H2_contrasts.csv) compare B4 with B3 and B4–B8 with B1–B3, then omit one period at a time. Each resampled site carries the same multiplicity in both windows. Draws with an empty window are excluded. This check uses 99,999 draws. Table 4 uses the [main analysis](../joint/README.md) with 9,999 draws, so the percentile limits can differ slightly.
- [H1 by distance](results/S4_H1_radius.csv) retains people in Kazakhstan whose site has a site from the other period within 100, 200 or 300 km. The `same_site` rows require a shared site identifier. For Eleke Sazy, `aadr` uses the recorded position, `field` uses a [published point in the eastern burial field](https://www.gov.kz/api/v1/public/assets/2024/9/6/0421bc4ddfeacd05dc3dbfea792c198d_original.52517096.pdf#page=6), and `omit` excludes SITE0024. The field point does not locate specific graves. At 200 km the B3 counts are 4/49 under the recorded position and 4/58 under the field position. At 100 km the locations give the same counts.
- [H1 slopes](results/S4_H1_slope.csv) give post-900 BCE estimates for Kazakhstan and Kyrgyzstan, adjusting for coordinates, country and study. Confidence intervals account for clustering by site.

## Eleke Sazy site codes

Use `--private-data-dir` with the main runner. With the supplementary CSV tables available, the individual script also accepts

```sh
python analysis_extensions/planned_analysis/sensitivity/eleke_sensitivity.py --tables PATH_TO_TABLES --out ../eleke-results
```

The script checks nine combined-sample comparisons and produces [27 rows](results/S4_Eleke_sensitivity.csv) for three coding schemes. It combines the records, distinguishes sources or distinguishes burial sectors before determining eligibility. Distance plays no role in this comparison. Columns ending in `_pp` use percentage points. The estimate and interval columns without that suffix use proportions.

## Published qpAdm models

Download the original [Data file S4](https://www.science.org/doi/suppl/10.1126/sciadv.abe4414/suppl_file/abe4414_data_file_s4.xlsx) from [Gnecchi-Ruscone et al. (2021)](https://doi.org/10.1126/sciadv.abe4414). Supply it via `--s4` to the main runner or run

```sh
python analysis_extensions/planned_analysis/sensitivity/gnecchi_s4.py abe4414_data_file_s4.xlsx ../qpadm-results
```

The script checks the original workbook checksum and pairs models with the same three source labels for Tasmola and Sarmatians. The main comparison uses four pairs with BMAC or postBMAC as the southern source. The sensitivity analysis adds two pairs with Turan_ChL. The [ranges of Khovsgol coefficients and paired differences](results/S5_Gnecchi_ranges.csv) describe variation across models fitted to the same data. See the [source and terms of use](results/S5_source_rights_added.csv).
