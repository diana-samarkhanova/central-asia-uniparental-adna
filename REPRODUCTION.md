# Reproducing the analyses

Run the commands from the repository root with Python 3.12 and base R 4.6.1. The figure scripts use Cairo graphics. Install the pinned Python packages once per environment. Give each run a new output directory outside the checkout.

```sh
python -m pip install -r requirements.txt
```

## Lineages, paired comparisons and site structure

The public run refits the temporal models, recomputes paired-marker and site-sharing estimates for the AADR cohort, checks marker resolution and reconstructs the Ulytau sensitivity from the published counts. It writes the tables and their comparison with the reference values to the output directory.

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../lineage-results
```

The [analysis plan](ANALYSIS_PLAN.md) records which comparisons were chosen after the regional data had been examined. To repeat the publication-cohort analyses from individual source records, add `--private-data-dir PATH` with the source supplement. The [H1–H3 guide](analysis_extensions/planned_analysis/README.md) lists the required files and explains which estimates can be rebuilt from public aggregates.

Two other commands reproduce the original lineage comparisons and the paper's figures. The first covers the specification grid, power, turnover, diversity and neutral continuity. The second creates the RStudio project for Figures 1–3 and S1–S2, vector PDFs, 600 dpi PNGs, plot data and English captions. Both accept `--rscript PATH` if Rscript is outside the system path. [Lineage methods](REVIEW_REANALYSIS.md) · [Figures and RStudio instructions](analysis_extensions/manuscript_revision/README.md)

```sh
python analysis/reproduce_lineage_review.py --output ../lineage-review
python analysis_extensions/manuscript_revision/reproduce.py --output ../manuscript-figures
```

## Corrected broad-category analyses

The current composition, turnover, diversity and continuity tables use the source catalogue to assign basal Y calls. The December data correction moves one call, A1, from the original pooled category to the basal category. The command also checks every current CSV against its reference.

```sh
python analysis_extensions/review_reanalysis/current_broad.py --output ../broad-categories --check
```

The main H1–H3 command above includes the paired-marker and site-sharing comparisons in the same men. The [deviations log](ANALYSIS_DEVIATIONS.md) gives the sampling, weighting and permutation decisions for this analysis.

## September site-by-period models

The `derived` route starts with the included 489-person input and regenerates 20 main and 12 extension CSVs. It reads category definitions and source metadata from `results_summary.json` and `analysis_manifest.json` and carries forward the historical country-level database coverage table. The result report identifies these three inputs by hash.

```sh
python analysis/reproduce.py --mode derived --include-review-revision --output ../september-models
```

With `--include-review-revision`, the runner also regenerates six CSVs for profile sensitivity and calibration. The sensitivity analysis refits profiles at thresholds of two and three marker calls. Calibration uses four observed designs, four null generators and 1,000 datasets per combination, with 999 resamples per dataset. Omit the flag to run only the original 32 tables. [September methods and calibration plan](analysis_extensions/review_revision_v4_3/README.md)

The runner writes `reproduction_report.json` and a log for each stage. Comparisons require matching columns, row order, labels and integer fields. Floating-point comparisons use relative tolerance 1e-9 and absolute tolerance 1e-12. The report also gives byte identity, maximum numeric difference and the [documented corrections for floating-point ties](validation/portable_reference_changes.csv).

## Rebuild the input from AADR

The exact annotation is AADR v66.p1, Harvard Dataverse version 14.0, datafile 13994518. Its SHA-256 is `98eec5d897a6feedd274c91b476c4d416e60d12d171409018925522679ba316c`. This command downloads the annotation, verifies it and reconstructs the 501-person regional catalogue and 489-person dated input before fitting the September models. Omit `--fetch` if the registered files are already in the source directory.

```sh
python analysis/reproduce.py --mode aadr --fetch --include-review-revision --source-root ../central-asia-sources --output ../models-from-aadr
```

The expected dated input has SHA-256 `692a69cf38cc736f96ea5aa6b3b15024a9a49d50c03ae3e1470a8dc475504cc3`. To recover individual identifiers and full haplogroup calls, follow the [source catalogue instructions](REVIEW_REANALYSIS.md#rebuild-source-identifiers-and-full-calls). The [source registry](data/SOURCES.tsv) lists versions, paths, checksums and citations.

## Historical database coverage and Figure 6

The three-source `raw` route also uses aYChr-DB v5.00 and AmtDB v1.009. The original AmtDB export has no verified download location. If you have a copy matching the registered SHA-256, the following command imports it and retrieves the other two inputs. The historical audit and Figure 6 depend on that exact export.

```sh
python analysis/reproduce.py --mode raw --fetch --amtdb /path/to/original-v1.009.csv --include-review-revision --source-root ../central-asia-sources --output ../three-source-run
```

## Tests and recorded runs

Run the unit tests and check the packaged files from a clean checkout. Set `PYTHONDONTWRITEBYTECODE=1` in your environment before running the tests so local bytecode caches do not appear in the file inventory. To include the source extraction test, set `ADNA_AADR_FIXTURE` to the verified AADR annotation.

```sh
python -B -m unittest discover -s tests -v
python -B analysis_extensions/review_revision_v4_3/test_revised_calibration.py
python -B analysis/verify_release.py
```

The [CI workflow](.github/workflows/integrity.yml) lists the additional saved-output checks and the full analysis commands. The [September validation record](AS_IS_STATUS.md) gives the runs completed at that time, including the AADR reconstruction, the 32-table comparison and the separate calibration runs.
