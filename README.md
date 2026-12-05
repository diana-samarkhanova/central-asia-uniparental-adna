# Ancient mitochondrial and Y-chromosomal lineages in Central Asia

How did maternal and paternal lineages change across Central Asia between 3500 BCE and 1500 CE? We compiled published assignments for 489 people buried at 136 sites in Kazakhstan, Kyrgyzstan, Tajikistan, Turkmenistan and Uzbekistan. The [catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) records the source used for each marker. The [study list](analysis_extensions/source_lineages/results/study_sources.csv) gives the original publications.

## Three comparisons

- **H1. Maternal lineages over time.** In Kazakhstan and Kyrgyzstan, how did the combined frequency of eight mitochondrial groups change before and after 900 BCE?
- **H2. Paired markers.** Among men with both assignments, how much did the frequency difference between the two marker sets depend on including Y haplogroup Q?
- **H3. Lineages within burial sites.** Within each country and period, did men from the same site share Y groups more often than expected from the corresponding pattern for mtDNA?

These comparisons are exploratory. The investigators had seen the initial results and the 65 additional published records before writing the [analysis plan](ANALYSIS_PLAN.md). The [deviation log](ANALYSIS_DEVIATIONS.md) records subsequent decisions. [Table 4](results/table4.csv) separates the AADR sample, the additional records and the combined series.

![Lineage frequencies and paired differences by period](figures/figure2_preview.png)

## Reproduce the paper

Use Python 3.12 and R with Cairo graphics. From the repository root, run

```sh
python -m pip install -r requirements.txt
python reproduce.py --output ../article --include-background
```

The command applies catalogue corrections in a temporary copy, refits the public models and creates five [figures](figures/README.md). Use a new output directory. Some comparisons need publication supplements held locally. The [reproduction guide](REPRODUCTION.md) lists the inputs, commands and checks for each table.

| Article | Code | Reference |
| --- | --- | --- |
| Tables 1 and 2 | [Coverage](analysis/article_tables.py) | [Countries](results/table1.csv), [periods](results/table2.csv) |
| Table 3 | [Composition models](analysis_extensions/review_reanalysis/current_broad.py) | [Estimates](results/table3.csv) |
| Table 4 | [Paired and site comparisons](analysis_extensions/planned_analysis/) | [Estimates](results/table4.csv), [cross-check](tests/test_table4.py) |

## Citation and reuse

Cite the [software](CITATION.cff) at the revision used, [AADR](https://doi.org/10.7910/DVN/FFIDCW) and the contributing studies. The [MIT license](LICENSE) covers original code and tests. See [data terms](THIRD_PARTY_NOTICES.md) for other material.

## AI assistance

ChatGPT, Codex and Claude assisted with code, documentation and statistical checks. Python and R compute the estimates and draw the figures.
