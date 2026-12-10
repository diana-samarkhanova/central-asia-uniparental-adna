# Reproducing the article

Run commands from the repository root. The analyses use Python 3.12 and R 4.6.1. Install the [Python packages](requirements.txt) in a separate environment. The R code uses base packages and Cairo graphics.

```sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests
python reproduce.py --output ../article --include-background
```

Use an unused path outside the checkout. For Windows, a short checkout path reduces the risk of hitting the filesystem path limit. If R is absent from PATH, supply `--rscript` followed by the full path to Rscript.

Without `--include-background` the command uses the distributed model grid for Table 3. The full command refits the grid and repeats the analyses of sampling variation, turnover, lineage trajectories and power. It compares the results with the reference tables. The three primary estimates and the post hoc checks are described in the [analysis plan](ANALYSIS_PLAN.md) and [decisions](ANALYSIS_DEVIATIONS.md).

## Data and optional inputs

The [AADR snapshot](analysis_extensions/source_lineages/results/source_lineages.csv) preserves the published calls. The [catalogue code](analysis_extensions/source_lineages/) reconstructs the analysis version, including basal Y calls and the Boz-Barmak and DA56 locality notes. To inspect the corrected table separately, run

```sh
python analysis_extensions/source_lineages/runtime.py --workspace ../catalogue-copy
```

Open `../catalogue-copy/analysis_extensions/source_lineages/results/source_lineages.csv`. To rebuild from the original [Dataverse annotation](https://doi.org/10.7910/DVN/FFIDCW), use `python analysis_extensions/source_lineages/build.py --aadr PATH_TO_ANNOTATION --out ../rebuilt`. The optional raw-input test accepts the same file through `ADNA_AADR_FIXTURE`.

To refit the publication cohorts and re-extract the published ancestry models, supply both inputs or either one separately.

```sh
python reproduce.py --output ../local-study --private-data-dir ../project --s4 ../abe4414_data_file_s4.xlsx
```

- The local project has a `data/sources.json` file. See the [input key list](analysis_extensions/planned_analysis/README.md) for the required source annotations, local transcriptions and files used to resolve potential duplicates. The public checkout includes group summaries. The 65 additional records, original workbooks, family relationships and files with the `_private.csv` suffix stay local. Do not upload the output directory.
- [Gnecchi-Ruscone et al. Data file S4](https://www.science.org/doi/suppl/10.1126/sciadv.abe4414/suppl_file/abe4414_data_file_s4.xlsx) supplies the qpAdm estimates. Use the original workbook without resaving it. The main range spans four model pairs. A sensitivity comparison includes two further pairs with Turan_ChL.
- `hypotheses/comparison.json` distinguishes checks performed from those skipped for missing source files. The public run checks the published aggregate relationships across cohorts, but only refits the rows supported by available individual data.

## Tables and figures

| Item | Script | Reference and scope |
| --- | --- | --- |
| Tables 1–2, S1–S2 | [article_tables.py](analysis/article_tables.py) | Counts by [country](results/table1.csv) and [period](results/table2.csv) from the corrected catalogue. Period site counts overlap. |
| Table 3, S3 | [current_broad.py](analysis_extensions/review_reanalysis/current_broad.py) | [Model grid](analysis_extensions/review_reanalysis/current_results/specification_grid.csv) with updated A1 coding. [Table 3](results/table3.csv) uses the two-marker Holm adjustment within each specification. |
| Table 4, H1 | [trend.R](analysis_extensions/planned_analysis/trend/trend.R) | [Slopes](analysis_extensions/planned_analysis/trend/results/trend_linear_probability.csv) and [B4 versus B3](analysis_extensions/planned_analysis/trend/results/trend_validation_contrasts.csv). |
| Table 4, H2–H3 | [joint.py](analysis_extensions/planned_analysis/joint/joint.py) and [permutation expectations](analysis_extensions/planned_analysis/h3_expectation/) | [Plan estimates](analysis_extensions/planned_analysis/joint/results/plan_tests.csv) and [24-row comparison](results/table4.csv). The [test](tests/test_table4.py) cross-checks the reference values against their components. |
| S4 | [Sensitivity analyses](analysis_extensions/planned_analysis/sensitivity/) | [Results](analysis_extensions/planned_analysis/sensitivity/results/). Period contrasts use 99,999 draws. [Site definitions and AADR quality](analysis_extensions/planned_analysis/sensitivity/quality_results/) use the Table 4 procedure (9,999 draws for resampled intervals). |
| S5 | [Cohort](analysis_extensions/planned_analysis/cohort/), [Y-Q labels](analysis_extensions/planned_analysis/q/) and [qpAdm](analysis_extensions/planned_analysis/sensitivity/gnecchi_s4.py) | [Group estimates](analysis_extensions/planned_analysis/autosomal/extended/S5_autosomal_group_profiles.csv). The [SNP crosswalk](analysis_extensions/planned_analysis/q/README.md) with IDs is generated locally. |
| S6 | [Assignment depth](analysis_extensions/planned_analysis/autosomal/depth_sensitivity.py) | [Study methods](analysis_extensions/planned_analysis/autosomal/S6_verified_methods.tsv) and [sensitivity results](analysis_extensions/planned_analysis/autosomal/results/). |
| Figures 1–3, S1–S2 | [R script](figures/make_figures.R) | [RStudio instructions](figures/README.md), [captions](figures/figure_legends_EN.txt) and [plotted data](figures/results/). |

## Earlier analyses

The [earlier code and results](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/66109c29b665fceb62b57ba7f35e258ebb0204a9) remain available at their original commit. Five [reference tables](data/comparisons/) from those models support numerical comparisons. Use the corrected grid linked above for the article.

`python analysis/verify_release.py` checks the public catalogue, local paths, file types and checksums of the reference data. After a deliberate change to a reference table, review its values and run `python analysis/generate_checksums.py`. Editorial changes do not require new data checksums.
