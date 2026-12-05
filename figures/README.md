# Figures and supporting analyses

Run the following from the repository root with Python 3.12 and R on your path. Choose a new output directory outside the checkout.

```sh
python figures/reproduce.py --output ../plots --plots-only
```

This command builds a self-contained RStudio project from public files. It renders five figures, then compares the four plotting tables with the [reference tables](results/). For a custom R installation, add `--rscript /path/to/Rscript`. The plots use base R with Cairo, PNG and TIFF support. The manuscript used R 4.6.1 and Arial. Font substitutions may change text spacing.

To redraw a panel, open `Central_Asia_Figures.Rproj` **in the output directory**, edit `make_figures.R` and click **Source**. The script writes vector PDFs and 600 dpi PNG and TIFF files to `figures/`. The input files are in `data/`. See the [English captions](figure_legends_EN.txt) for marker definitions and uncertainty intervals.

| Figure | Content | Plotting data |
| --- | --- | --- |
| 1 | Burial sites by period. The diamond marks the approximate position of Boz-Barmak. The square flags the disputed AADR location of Eleke Sazy. DA56 has conflicting locality information and is omitted from the map. | Locally generated map table and [checksum](results/map.sha256) |
| 2 | Maternal and paternal lineages in Kazakhstan and Kyrgyzstan. Panel B compares the same men across markers. The early and late windows share site resampling weights for the change estimate. | [Frequencies](results/lineage_estimates_and_intervals.csv) and [paired contrasts](results/fig02_paired_contrasts.csv) |
| 3 | U4, U5, U7, R1a, R1b and R2 by region and period | [Lineage estimates](results/lineage_estimates_and_intervals.csv) |
| S1 | Country-adjusted period effects relative to a degrees-of-freedom benchmark | [Model grid](results/figS1_df_benchmark.csv) |
| S2 | Adjacent-period differences and diversity at equal sampling effort | [Null distributions](../analysis_extensions/review_reanalysis/current_results/adjacent_nulls.csv) and [diversity](../analysis_extensions/review_reanalysis/current_results/standardized_diversity.csv) |

## Supporting analyses

Omit `--plots-only` to rerun the calendar, sampling, spatial and temporal checks. Install the [Python dependencies](../requirements.txt) first. Add `--private-data-dir PATH` to include the [three cohort tables](expanded/README.md) that depend on local publication extracts. Neither the additional records nor these extracts are needed for the plots.

The [temporal models](results/mt_time_models.csv) use a breakpoint at 900 BCE and an alternative with a second breakpoint at 301 CE. The [geographic comparison here](results/kazakhstan_spatial_overlap.csv) covers B3 and B6–B8. For the B3–B4 comparison, use the [separate radius analysis](../analysis_extensions/planned_analysis/sensitivity/results/S4_H1_radius.csv). The [autosomal summary](autosomal/README.md) describes published ancestry model classes.

Map outlines come from [Natural Earth Admin 0 Countries, 1:110 million, v5.1.1](https://github.com/nvkelso/natural-earth-vector/blob/v5.1.1/geojson/ne_110m_admin_0_countries.geojson). Natural Earth places its map data in the [public domain](https://www.naturalearthdata.com/about/terms-of-use/).
