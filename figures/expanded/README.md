# Additional published markers

These analyses examine the effect of adding published marker calls to the Kazakhstan and Kyrgyzstan series. The lineages, region and periods were chosen after data inspection. A difference in the frequencies of two sets of lineages cannot establish sex-specific migration.

## Run with local extracts

```sh
python figures/reproduce.py --output ../expanded-plots --private-data-dir PATH
```

Replace `PATH` with the local project containing `data/additional/additional_site_counts.csv` and `data/additional/berel_published_updates.csv`. Alternatively, use `--expanded-inputs` with the directory containing these two files. The first file records counts by site, source, sex, period, duplicate status and marker classification. It cannot reconstruct frequencies for arbitrary subclades.

The [cohort sizes](../results/cohort_sizes.csv) include unresolved calls. The [mtDNA fractions](../results/mt_fractions.csv) and [paired contrasts](../results/paired_contrasts.csv) require classifiable markers. In particular, an unresolved Y call such as A1 cannot enter a pair. The unit in the paired analysis is a male individual with both markers.

## Cohort definitions

- `AADR` uses the source-resolved calls. `AADR_plus_Ghalichi_only` adds the Ghalichi series to those records without recovering missing calls in the existing catalogue.
- `AADR_plus_21_mt` restores 12 Berel and nine Boz-Barmak mtDNA assignments. `AADR_plus_21_mt_and_Berel_sex_Y` also incorporates the published sex of twelve Berel individuals and Y calls for five of them.
- `expanded_65` adds 19 people at Koken, 44 with a marker in the Ghalichi series and two at Boz-Barmak to the corrected records. A separate scenario includes one additional low-coverage mtDNA call from Boz-Barmak.
- `expanded_exclude_2_possible_duplicates` omits Ghalichi BIR007 and BIR003 while retaining DA17 and I3867 in AADR. Burial numbers and compatible lineages suggest possible matches. These observations alone cannot establish identity.
- `Ghalichi_only` isolates the additional records from that publication. Of the men with both classifiable calls, one belongs to B3 and the rest to B4.

We use deposited central dates for Ghalichi and interval midpoints for Gill and Boz-Barmak. Additional calls for an existing AADR record retain its original period. The mtDNA set contains A/B/C/D/F/G/Y/Z. The two Y sets contain C/D/N/O/Q and C/D/N/O. Q remains in the denominator for both. The estimate is the mean of the two within-person indicators subtracted in the order Y minus mtDNA.

The intervals in this folder use 9,999 site bootstrap draws with NumPy seed 20261202. For the manuscript's paired estimates and joint resampling of the two time windows, use the [analysis-plan results](../../analysis_extensions/planned_analysis/joint/results/plan_tests.csv). Whole-site resampling accounts for clustering. It cannot resolve duplicate records or differences in ascertainment among sources.

## Primary sources and attribution

- Gill et al., 2025. Science Advances Data S1 (published workbook; the curated extraction comes via the historical evidence ledger). [Article](https://doi.org/10.1126/sciadv.adw8219) and [Dryad deposit](https://doi.org/10.5061/dryad.4xgxd25nx).
- Rymbekova et al., 2026. Table 2 in [Scientific Reports](https://doi.org/10.1038/s41598-026-62891-8). BB.K.4 and BB.K8 supply the two additional mt calls. Table 2 lists 7× and 9× mt coverage. Their marker use is separate from the source's genome-wide thresholds.
- Ghalichi et al., 2026. [Science Advances](https://doi.org/10.1126/sciadv.aef0108) and [pinned author-linked metadata](https://github.com/poseidon-framework/community-archive/blob/935288b577a018bdc18925eeaab8375e842d1cdf/2026_Ghalichi_IAEliteNomads/2026_Ghalichi_IAEliteNomads.janno). The original article specifies CC BY-NC 4.0. The public extension distributes grouped derived counts, not the source supplement.
- Gnecchi-Ruscone et al., 2025. [PNAS](https://doi.org/10.1073/pnas.2418485122) and [pinned author-linked metadata](https://github.com/poseidon-framework/community-archive/blob/e1a33e6ceb6ec138df4864c065c9187da26ded2e/2025_GnecchiRuscone_CarpathianBasinHunPeriod/2025_GnecchiRuscone_CarpathianBasinHunPeriod.janno), version 1.0.1.
