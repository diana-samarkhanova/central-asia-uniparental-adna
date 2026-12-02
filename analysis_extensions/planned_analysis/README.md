# H1–H3, source support and marker resolution

The [dated analysis plan](../../ANALYSIS_PLAN.md) fixes the new calculations after the first regional results had been examined. The 65 publication additions were already known. The pooled sample and the additions on their own provide sensitivity comparisons.

## Reproduce from public files

From the repository root, use Python 3.12 with [requirements.txt](../../requirements.txt) and base R 4.6.1. Choose a new output directory outside the checkout.

```sh
python -m pip install -r requirements.txt
python analysis_extensions/planned_analysis/reproduce.py --output ../planned-results
```

On a computer with several R installations, append `--rscript /path/to/Rscript`. The command refits the models, checks each result against its reference and writes `comparison.json`. CSV schema, row order, strings and integer counts must agree. Numeric comparisons use absolute and relative tolerances of 1e-8. GitHub Actions runs the public command in a fresh Linux environment.

| Analysis | Public inputs and results |
| --- | --- |
| [Temporal trajectory](trend/README.md) | Five tables cover fixed knots, logistic sensitivity, alternative lineages, period support and the retrospective comparisons across cohorts. The public route recovers the separate additions by subtraction of two archived aggregate tables. |
| [Paired lineages and site sharing](social/README.md) | Six tables give early reference dictionaries, paired 2×2 counts, site eligibility, point estimates, leave-one-site estimates and cohort support. The public run recomputes the AADR rows. For H3 it selects all statuses and all classifiable men before pruning documented relatives. |
| Source cohort | The published summary records inclusion, missing calls, suspected duplicates and corrections. Exact identities, kinship records and the source application of the status panels accompany the study supplement. |
| [Marker resolution](autosomal/results) | The command recalculates both S6 tables from the published AADR calls. [Methods by source](autosomal/S6_verified_methods.tsv) describe marker assignment. The [published autosomal models](autosomal/extended/S5_autosomal_group_profiles.csv) give group-level estimates and the counts of matched people for each group. |

## Refit with the source supplement

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../planned-source-results --private-data-dir SOURCE_DIRECTORY
```

The source directory contains `sources.json` mapping the following names to file paths relative to that directory. Run the full command locally because it also writes the two specimen-level source-audit tables to the new output directory.

| Source name | Required item |
| --- | --- |
| `catalogue` | The 489 dated AADR identifiers and documented second-degree family components. |
| `extra` | Directory with the source-derived additional site counts, additional marker records and the Berel update file from the expanded-cohort analysis. |
| `janno`, `status`, `kin_edges` | Ghalichi relationships, published status panel matches and documented additional family edges. |
| `aadr`, `historical_package` | The pinned AADR v66.p1 annotation and the historical supplement ZIP with its original workbook member. |
| `ghalichi`, `berel` | The full Poseidon tables from the pinned Ghalichi and Berel source packages. |
| `ulitau`, `birlik_overlaps` | Transcribed source Table 1 and the two possible overlap mappings used for conservative estimates. |

The optional source run checks the 65-person series directly with site resampling and repeats H2/H3 across the publication cohorts, including the documented-family and published-status strata. The cohort audit compares source identifiers, aliases and regional date eligibility. Grouped output preserves incomplete comparison periods and missing certainty about pedigree membership. Input and output data retain their original sources and licensing terms.
