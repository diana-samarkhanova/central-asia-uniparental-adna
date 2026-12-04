# Lineage frequencies over time and within sites

The [analysis plan](../../ANALYSIS_PLAN.md) records the methods for H1–H3. The regional patterns and the 65 additional individuals from published studies were known when the plan was written. Estimates for these 65 people show how the results vary by source.

The [contrasts and permutation tests](joint/results/plan_tests.csv) use all paired men in Kazakhstan and Kyrgyzstan for H2. H3 covers the five study countries and requires two or more sites with at least two eligible men in each country–period cell. The [matched-sample sensitivity](joint/results/h2_h3_joint.csv) retains the original two-test Holm adjustment. See the [resampling methods](joint/README.md). To reproduce both tables from public data, run `python analysis_extensions/planned_analysis/joint/joint.py --out ../joint-results --check` from the repository root.

## Reproduce from public files

From the repository root, use Python 3.12 with [requirements.txt](../../requirements.txt) and base R 4.6.1. Choose a new output directory outside the checkout.

```sh
python -m pip install -r requirements.txt
python analysis_extensions/planned_analysis/reproduce.py --output ../planned-results
```

If Rscript is outside your PATH, supply its location with `--rscript`. The command writes the recalculated tables and a file-by-file comparison in `comparison.json`. It checks column names, row order, text and integer counts. For model estimates it allows rounding differences (absolute and relative tolerances of 1e-8).

| Analysis | Public inputs and results |
| --- | --- |
| [Lineage frequencies over time (H1)](trend/README.md) | Five tables give frequencies by period and fits for alternative breakpoints, model types and lineage sets. Counts for the 65 additional people are recovered by subtracting counts for the same AADR individuals, with calls updated from publications, from the combined totals. |
| [Paired markers and within-site sharing (H2 and H3)](social/README.md) | Six tables include the early-period lineage lists, paired counts, eligible sites and estimates after omitting each site. The public H3 run uses all eligible AADR men with both markers, including documented relatives. The family and burial-status analyses require the source supplement. |
| [Individuals and sources](cohort/results) | The tables record inclusion decisions, missing calls and possible duplicates. The public command recalculates the effect of adding the Ulitau series from marker counts. |
| [Resolution of haplogroup assignments](autosomal/results) | The two S6 tables show which studies resolve named branches and how restricting the analysis to these calls changes lineage frequencies. See the [assignment methods by study](autosomal/S6_verified_methods.tsv). The [autosomal estimates](autosomal/extended/S5_autosomal_group_profiles.csv) are published group estimates with counts of matched individuals. |

In S6, `y_named` counts named Y macrogroups by study, including ancestral P calls. The regional comparisons exclude F, K and P. In the R1a/R1b frequency, `Y_total` counts assignments that distinguish membership in R1a or R1b: a call of R or R1 alone is insufficient. The paired comparison of C/D/N/O/Q uses a different denominator (`paired_men`), because a man assigned to R or R1 can be classified outside that set. Under `explicit_stem`, the depth filter also requires a named stem consistent with the reported macrogroup for each marker.

## Refit with the source supplement

```sh
python analysis_extensions/planned_analysis/reproduce.py --output ../planned-source-results --private-data-dir SOURCE_DIRECTORY
```

Supply a directory containing `sources.json`. Paths in that file are relative to the directory. This run also writes individual-level tables to the output directory.

| Source name | Required item |
| --- | --- |
| `catalogue` | The 489 dated AADR identifiers and documented second-degree family components. |
| `extra` | Directory with the source-derived additional site counts, additional marker records and the Berel update file from the expanded-cohort analysis. |
| `janno`, `status`, `kin_edges` | Ghalichi relationships, published status panel matches and documented additional family edges. |
| `aadr`, `historical_package` | The pinned AADR v66.p1 annotation and the historical supplement ZIP with its original workbook member. |
| `ghalichi`, `berel` | The full Poseidon tables from the pinned Ghalichi and Berel source packages. |
| `ulitau`, `birlik_overlaps` | Transcribed source Table 1 and the two possible overlap mappings used for conservative estimates. |

With these files the command reads the 65-person series directly, resamples sites for the H1 contrasts and recalculates H2 and H3 across cohorts. It also reruns the H3 comparisons by documented family and burial status, and checks specimen identifiers, aliases and dates against the source records.
