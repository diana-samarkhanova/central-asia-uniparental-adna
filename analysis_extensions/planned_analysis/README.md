# Maternal and paternal lineages across periods and burial sites

The [analysis plan](../../ANALYSIS_PLAN.md) records the hypotheses and definitions used in Table 4. The investigators had seen the regional patterns and the 65 additional published records before writing the plan. All three comparisons are exploratory. The [deviation log](../../ANALYSIS_DEVIATIONS.md) dates subsequent changes.

| Question | Sample and estimate | Results |
| --- | --- | --- |
| [H1. Change in mtDNA frequency](trend/README.md) | Kazakhstan and Kyrgyzstan. The two slopes meet at 900 BCE. The B4 minus B3 contrast uses period counts. | [Slopes](trend/results/trend_linear_probability.csv), [periods](trend/results/trend_period_frequencies.csv) |
| [H2. Paired marker frequencies](social/README.md) | Men with both markers in these two countries, including men from sites with no other eligible man. The late AADR sample contains 106 men. | [Paired counts](social/results/h2_paired.csv), [contrasts and tests](joint/results/plan_tests.csv) |
| [H3. Within-site sharing](h3_expectation/README.md) | Across five countries, four contribute eligible cells. Each country and period must have at least two sites with at least two paired men each. | [Site comparisons](social/results/h3_strata.csv), [conditional expectations](h3_expectation/results/h3_null_means.csv) |

The [shared-sample analysis](joint/README.md) restricts H2 to sites eligible for H3. Its two Holm-adjusted tests apply only to that sensitivity analysis. [Additional checks](sensitivity/README.md) vary the time window, site location and site code, and compare published qpAdm models.

## Run the public analyses

From the repository root, use Python 3.12, base R 4.6.1 and a new output directory outside the checkout.

```sh
python -m pip install -r requirements.txt
python analysis_extensions/planned_analysis/reproduce.py --output ../planned-results
```

Use `--rscript` to supply an executable outside PATH. The runner applies catalogue corrections in a temporary copy. It recalculates AADR results, the Ulitau comparison from [published counts](cohort/results/ulitau_component_counts.csv), and the four time and geography tables. The [additional H1 counts](trend/results/trend_validation_contrasts.csv) can be recovered by subtraction from published totals. Public files alone cannot reconstruct the 65 additional individuals.

See `comparison.json` for the comparisons and skipped steps. The runner checks the table structure, row order and text. It allows absolute and relative numeric differences up to `1e-8` in the model table comparisons.

## Refit the additional series

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../source-results --private-data-dir SOURCE_DIRECTORY
```

Use a directory with `sources.json` or its parent if the file is under `data/`. The configuration maps these keys to paths relative to the file.

| Key | Source |
| --- | --- |
| `catalogue` | AADR identifiers and documented family groups through the second degree |
| `extra` | Directory containing `additional_site_counts.csv`, `additional_marker_records.csv` and `berel_published_updates.csv` |
| `janno`, `status`, `kin_edges` | Ghalichi kinship records, burial status panel matches and additional family links |
| `aadr`, `historical_package` | AADR v66.p1 annotation and the original ZIP archive with its workbook |
| `ghalichi`, `berel` | Poseidon tables from the two source packages |
| `ulitau`, `birlik_overlaps` | Transcribed Table 1 and the two possible Birlik overlaps |

This run also checks source identifiers and dates, resamples the additional sites, fits the family and burial context comparisons, and varies the Eleke Sazy site code. Its output contains individual records. Keep it outside the public repository.

Add `--s4 PATH_TO_XLSX` to either run to compare the [Gnecchi-Ruscone models](sensitivity/README.md#published-qpadm-models).

## Y-Q assignments

The [subclade comparison](q/README.md) uses the local annotation and two publication sources. Only aggregate contrasts are distributed. The individual SNP crosswalk stays in the local output directory.

## Assignment depth

[Table S6](autosomal/results) summarises [methods by study](autosomal/S6_verified_methods.tsv). The study count `y_named` includes ancestral P calls. Regional comparisons exclude F, K and P. An assignment of R or R1 rules out C/D/N/O/Q and can contribute to `paired_men`, but cannot distinguish R1a or R1b from other R branches for `Y_total`. The `explicit_stem` analysis requires a named branch consistent with each reported macrogroup. [Autosomal profiles](autosomal/extended/S5_autosomal_group_profiles.csv) give published group estimates and counts of matched individuals.
