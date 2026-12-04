# Manuscript figures and additional sensitivity analyses

From the repository root, install the pinned Python dependencies and run:

```sh
python -m pip install -r requirements.txt
python analysis_extensions/manuscript_revision/reproduce.py --output ../manuscript-figure-run
```

Use Python 3.12 and base R 4.6.1 with Cairo graphics. Choose a new output directory outside the repository. If Rscript is outside PATH, supply `--rscript /path/to/Rscript`. The default run builds all five figures for the current manuscript from public files, recalculates the temporal checks and compares the plotting tables and estimates with the archived values.

To redraw in RStudio, open `Central_Asia_Figures.Rproj` **in the output directory**. Open `make_figures.R` and click **Source**. English captions are in `figure_legends_EN.txt`. Each figure is saved in `figures/` as a vector PDF and a 600 dpi PNG. The files in `tables/` give the plotted data, and `checks/` contains the diagnostics.

| Figure | File stem | Content |
| --- | --- | --- |
| 1 | `fig01` | Locations by period. The map includes 488 of 489 people at 135 of the 136 sites. The open diamond marks the estimated position of Boz-Barmak near Balykchy (ten people). DA56 is omitted from the map because the catalogue locality conflicts with the published burial identification. |
| 2 | `fig02` | Lineage frequencies in Kazakhstan and Kyrgyzstan and paired differences in all 48 early and 106 late men with both markers. The lower panel compares both definitions of the Y set across time. |
| 3 | `fig03` | Frequencies of six named mtDNA and Y lineages. Rows n1 and n2 give the denominators for each geographic group. |
| S1 | `figS1` | Period effects relative to the degrees-of-freedom benchmark. |
| S2 | `figS2` | Turnover and diversity across adjacent periods. |

Figure 2B uses the [H2 estimates and intervals](../planned_analysis/joint/results/plan_tests.csv) from the AADR sample. The R script checks all four window estimates against the marker calls and the original counts in `paired_male_contrasts.csv`. For each definition of the Y set, the two windows share one set of site resampling weights in each draw of the late-minus-early difference. In `tables/fig02_paired_contrasts.csv`, the two rows labelled `change` give this difference and its interval. Their person counts and site counts are blank because each window has its own denominator.

An earlier draft labelled the turnover and diversity figure as Figure 4. For scripts that expect the old filenames, append `--legacy-figure-4` to the Python command to copy Figure S2 to `fig04.pdf` and `fig04.png`.

To also reproduce the three publication-enriched cohort tables, use `--expanded-inputs PATH` with the directory containing `additional_site_counts.csv` and `berel_published_updates.csv`. See the [expanded cohort methods](expanded/README.md).

| Component | Input and interpretation |
| --- | --- |
| Autosomal context | Published proxy-model classes from Ghalichi et al. Fig. 3 are joined to source marker calls for the same individuals. The public table reports counts by model class from the 75 matches. The full ID crosswalk and its reproduction files accompany the manuscript. [Input, model definitions and limits](autosomal/README.md). |
| Publication-enriched cohort | Additional marker records, recovered calls in the existing catalogue and possible duplicate burials have separate roles. The tables give denominators, concordant and discordant pairs, Q counts and site-block bootstrap intervals by scenario. [Definitions and data provenance](expanded/README.md). |
| Shape of the mtDNA trajectory | AADR-only and restored-call inputs are analysed separately. The single-hinge model reports an early and a later slope at 900 BCE with site-cluster uncertainty. After restoring publication calls, the one-hinge model is also fitted with Boz-Barmak omitted to assess the effect of its estimated coordinates. The original two-hinge test at 900 BCE and 301 CE tests both extra terms jointly. Both are exploratory. The same script checks B3 dates and enumerates the three Y-call sites shared by B2 and B3. |
| Map, lineage trajectories, paired comparisons and adjacent-period changes | The figure script reads the source-labelled AADR catalogue, the historical coded input and the public trajectory, turnover and specification tables. Full assignments and grouping functions come from the source workflow. Legends specify sample scope, weighting and resampling. |
| Reference partial R-squared in Figure S1 | For categorical time, the degrees-of-freedom benchmark is effect df divided by the sum of effect and residual df. The panel subtracts this benchmark from the observed partial R-squared. The benchmark is descriptive and makes no country- or site-specific sampling model. |
| Supplemented mtDNA profiles | Four overlap scenarios use the existing source-ID crosswalk for 22 previously missing assignments. Models are refit after rebuilding eligible site-period profiles. Source scope and QC are recorded in the crosswalk. The baseline values are checked against the existing retrospective specification grid. |
| Spatially restricted Kazakhstan comparison | Inclusion requires at least one site in the opposite period within each specified great-circle radius. Each site contributes once. Distances use the rounded public coordinates. The descriptive named localities are selected using explicit AADR locality labels. They are not an archaeological regionalization of all 489 people. |
| Dispersion and untransformed proportions | A fixed-design multinomial simulation checks how profile size and changes in centroid affect two diagnostics. The reference JSON records draws, seeds are in the code and Monte Carlo outcomes refer to the tested designs. The raw-proportion sensitivity uses the same site clusters and random signs as the corresponding Hellinger fit. |
| Dating boundaries | The source-date check compares the nominal BCE encoding used by the original parser and the historical-calendar translation with 1 BCE corresponding to astronomical zero. Two printed intervals have reversed limits. One other numeric date falls outside its printed bounds. |

Map boundaries were derived from Natural Earth Admin 0 Countries 1:110 million, version 5.1.1. The included CSV gives geographic coordinates grouped into polygon rings, cropped to the figure area by the plotting script. Natural Earth makes its map data available in the public domain. [Versioned GeoJSON](https://github.com/nvkelso/natural-earth-vector/blob/v5.1.1/geojson/ne_110m_admin_0_countries.geojson) · [Terms of use](https://www.naturalearthdata.com/about/terms-of-use/).

The reference directory contains the aggregate outputs and generated plotting tables. Full individual identifiers, reported calls and marker-specific provenance remain in the [existing source table](../source_lineages/results/source_lineages.csv). [Source and study attribution](../source_lineages/README.md) · [Preserved statistical analysis](../../REVIEW_REANALYSIS.md).
