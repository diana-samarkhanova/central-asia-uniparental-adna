# Exploratory expansion with published uniparental markers

The reference cohort has 489 AADR v66.p1 people. Regional contrasts here are restricted to Kazakhstan and Kyrgyzstan. The groups of lineages, region and period contrasts were selected retrospectively. Fractions describe the represented burials. The two marker sets have different phylogenetic membership and do not measure sex-specific ancestry.

## Reproduce

The repository contains the aggregate estimates and the code for calculating them. Rebuilding from the publication-enriched cohort requires the manuscript supplement's two analytical inputs, `additional_site_counts.csv` and `berel_published_updates.csv`, in one local directory. The supplement supplies the scripts for preparing these files from the source publications. From the repository root, run the following, replacing INPUTS with that local directory.

```sh
python analysis_extensions/manuscript_revision/expanded/expanded_cohort.py --repo . --data INPUTS --out ../expanded-results
```

The checked-in [cohort sizes](../results/cohort_sizes.csv) count all reported calls, including unresolved Y calls. The [mtDNA fractions](../results/mt_fractions.csv) and [paired contrasts](../results/paired_contrasts.csv) use classifiable calls for their specified sets.

The rebuild verifies published annotation hashes, publication calls and the historical ledger version. The aggregate input preserves the joint marker states for every analysis in this directory. It cannot be used to reconstruct frequencies for other clades. The AADR screen for source IDs, sample aliases and skeletal codes is documented in the source-lineages extension. The extra 65 records comprise 19 at Koken (Gill), 44 with at least one marker in the Ghalichi package and two at Boz-Barmak (Rymbekova). Two earlier Neolithic Koken individuals fall outside the time range. Two other Ghalichi package entries have neither reportable marker. The four Golden Horde cases have aggregate-level evidence and do not enter this individual-based comparison.

## Cohorts and estimates

- `AADR` uses the original source-resolved calls. `AADR_plus_Ghalichi_only` reproduces the reviewer's B4 total of 50/126 and the B4–B8 paired difference of −17.1 percentage points (41 Y versus 63 mt among 129 men).
- `AADR_plus_21_mt` restores 12 Berel and 9 Boz-Barmak maternal calls for already catalogued individuals. `AADR_plus_21_mt_and_Berel_sex_Y` also uses the published sex for twelve Berel individuals (five M and seven F, previously U) and five reported Y calls (two Q, two R, one O). `expanded_65` adds all 65 candidate records to this cohort. B4 has 52/137 mt-set members. The paired B4–B8 difference is −16.8 points (44 Y versus 67 mt among 137 men). An additional low-coverage Boz-Barmak mt assignment is shown separately.
- `expanded_exclude_2_possible_duplicates` omits Ghalichi BIR007 (possible AADR DA17) and BIR003 (possible I3867), retaining the original AADR observations. This gives 51/135 in B4 and −16.9 points among 136 paired men in B4–B8. Burial number and compatible lineage support checking the matches. Genome-wide identity and repository/museum identifiers would resolve them. Other unrecognized matches remain possible.
- `Ghalichi_only` isolates the incremental study. In B4–B8, 8/22 paired men have an mt-set call and 9/22 have a Y-set call (eight are Q), giving +4.5 points. One further man in this series is dated to B3 by his deposited central date. Named calls are accepted as published for this expansion. Source-specific sequencing thresholds and mitochondrial coverage differ between studies.

Periods use the source's central date for Ghalichi, and interval midpoint for Gill and Boz-Barmak. The AADR bin already stored for each catalogued individual is retained even when another publication supplies the marker. This preserves denominator comparability with the reference analysis. The paired table requires both classifiable markers and a published male sex assignment.

The mt set is A/B/C/D/F/G/Y/Z. The alternative Y sets are C/D/N/O/Q and C/D/N/O. Q remains in the classifiable denominator when excluded from the set. Broad P/F/K and unresolved basal Y are excluded from the paired denominator. The paired contrast equals the within-man Y indicator minus the mt indicator, averaged over classifiable men. Intervals are exploratory 95% percentile intervals from 9,999 site-block bootstrap samples, resampling whole sites with replacement and preserving pairs (NumPy generator seed 20261202). The reference R analysis uses a different random-number generator, so its bootstrap endpoints can differ slightly. Coordinate differences and ambiguous historical site labels limit the identification of independent cemeteries. For resampling we group Akbeit I, Berel, Birlik, Eleke Sazy, Issyk, Serekty and Boz-Barmak with plausible corresponding AADR site blocks, and both Koktubek labels together. This conservative blocking does not establish individual identity. The bootstrap quantifies site sampling only; it does not resolve possible duplicates or source ascertainment.

## Primary sources and attribution

- Gill et al., 2025. Science Advances Data S1 (published workbook; the curated extraction comes via the historical evidence ledger). [Article](https://doi.org/10.1126/sciadv.adw8219) and [Dryad deposit](https://doi.org/10.5061/dryad.4xgxd25nx).
- Rymbekova et al., 2026. Table 2 in [Scientific Reports](https://doi.org/10.1038/s41598-026-62891-8). BB.K.4 and BB.K8 supply the two additional mt calls. Table 2 lists 7× and 9× mt coverage. Their marker use is separate from the source's genome-wide thresholds.
- Ghalichi et al., 2026. [Science Advances](https://doi.org/10.1126/sciadv.aef0108) and [pinned author-linked metadata](https://github.com/poseidon-framework/community-archive/blob/935288b577a018bdc18925eeaab8375e842d1cdf/2026_Ghalichi_IAEliteNomads/2026_Ghalichi_IAEliteNomads.janno). The original article specifies CC BY-NC 4.0. The public extension distributes grouped derived counts, not the source supplement.
- Gnecchi-Ruscone et al., 2025. [PNAS](https://doi.org/10.1073/pnas.2418485122) and [pinned author-linked metadata](https://github.com/poseidon-framework/community-archive/blob/e1a33e6ceb6ec138df4864c065c9187da26ded2e/2025_GnecchiRuscone_CarpathianBasinHunPeriod/2025_GnecchiRuscone_CarpathianBasinHunPeriod.janno), version 1.0.1.
