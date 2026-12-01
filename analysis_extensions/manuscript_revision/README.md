# Manuscript figures and additional sensitivity analyses

From the repository root, install the pinned Python dependencies and run:

```sh
python -m pip install -r requirements.txt
python analysis_extensions/manuscript_revision/reproduce.py --output ../manuscript-figure-run
```

The output directory must be new. The runner uses Python 3.12 and base R 4.6.1 with Cairo graphics. Use `--rscript` to provide the Rscript executable when it is outside PATH. It copies the public analytical inputs and the figure script into the output directory. To redraw in RStudio, open that directory as a project and source `make_figures.R` using UTF-8. `figures/` contains the vector PDFs and 600 dpi PNGs, `tables/` the numerical plot data and `checks/` the diagnostics. English captions are in `figure_legends_EN.txt`. The render checks verify the existence of all ten graphics. Plot data and estimates are validated numerically because typography and PDF metadata can vary by renderer.

| Component | Input and interpretation |
| --- | --- |
| Map, lineage trajectories, paired comparisons and adjacent-period changes | The figure script reads the source-labelled AADR catalogue, the historical coded input and the public trajectory, turnover and specification tables. Full assignments and grouping functions come from the source workflow. Legends specify sample scope, weighting and resampling. |
| Reference partial R-squared in Figure S1 | For categorical time, the degrees-of-freedom benchmark is effect df divided by the sum of effect and residual df. The panel subtracts this benchmark from the observed partial R-squared. The benchmark is descriptive and makes no country- or site-specific sampling model. |
| Supplemented mtDNA profiles | Four overlap scenarios use the existing source-ID crosswalk for 22 previously missing assignments. Models are refit after rebuilding eligible site-period profiles. Source scope and QC are recorded in the crosswalk. The baseline values are checked against the existing retrospective specification grid. |
| Spatially restricted Kazakhstan comparison | Inclusion requires at least one site in the opposite period within each specified great-circle radius. Each site contributes once. Distances use the rounded public coordinates. The descriptive named localities are selected using explicit AADR locality labels. They are not an archaeological regionalization of all 489 people. |
| Dispersion and untransformed proportions | A fixed-design multinomial simulation checks how profile size and changes in centroid affect two diagnostics. The reference JSON records draws, seeds are in the code and Monte Carlo outcomes refer to the tested designs. The raw-proportion sensitivity uses the same site clusters and random signs as the corresponding Hellinger fit. |
| Dating boundaries | The source-date check compares the nominal BCE encoding used by the original parser and the historical-calendar translation with 1 BCE corresponding to astronomical zero. Two printed intervals have reversed limits. One other numeric date falls outside its printed bounds. |

Map boundaries were derived from Natural Earth Admin 0 Countries 1:110 million, version 5.1.1. The included CSV gives geographic coordinates grouped into polygon rings, cropped to the figure area by the plotting script. Natural Earth makes its map data available in the public domain. [Versioned GeoJSON](https://github.com/nvkelso/natural-earth-vector/blob/v5.1.1/geojson/ne_110m_admin_0_countries.geojson) · [Terms of use](https://www.naturalearthdata.com/about/terms-of-use/).

The reference directory contains the aggregate outputs and generated plotting tables. Full individual identifiers, reported calls and marker-specific provenance remain in the [existing source table](../source_lineages/results/source_lineages.csv). [Source and study attribution](../source_lineages/README.md) · [Preserved statistical analysis](../../REVIEW_REANALYSIS.md).
