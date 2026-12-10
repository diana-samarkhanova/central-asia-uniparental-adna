# Changes to the H1–H3 analysis plan

The [plan](ANALYSIS_PLAN.md) dates from 2 December 2026. These entries record when we changed an analysis, which results we had seen and how the changes affected the estimates. The 65 additional records had already been examined by the time we wrote the plan. They do not provide an independent replication. All p-values are descriptive.

## 10 December 2026 — AADR assessments and site definitions

We added these checks to Table S4 after examining [Table 4](results/table4.csv). They retain the same lineage sets, time windows and primary analyses.

**AADR quality.** We repeated H1–H3 for primary records assessed as Pass or PROVISIONAL_PASS (429 of 489). The post-900 BCE H1 slope was +35.3 percentage points per millennium. Late H2 with Q was −17.0 points in 94 men. Across all periods H3 fell from +14.9 to +7.4 points (permutation p = 0.1544). In B1–B3, Turkmenistan B1 and Uzbekistan B3 lost eligibility. Only Kazakhstan B1 and B3 remained (32 men instead of 56). Their average was −0.8 points with a permutation expectation of −7.5. The filter changes geographic coverage, so this comparison cannot isolate the effect of call quality.

**Koktubek.** Three men in the additional series share a reported location. Their collection identifiers distinguish Koktubek I (one man) and II (two men). We used these identifiers for a sensitivity analysis because the short site names omit this distinction for two records. All three men remain in the person-level analyses. Only the pair at II remains eligible for the within-site comparison. Combined H3 changed from +7.26 to +7.35 points across all periods and from −3.58 to −3.44 in B4–B8. In the additional series alone it changed from +10.2 to +11.7 points.

**Cross-source matches.** We assigned separate codes to additional records at Berel, Birlik, Akbeit, Serekty and Eleke Sazy, where coordinates differ between sources. We split each match separately, then all five together, with and without the Koktubek split. Splitting all six gave +7.02 points overall and −3.97 in B4–B8 for the combined sample. We recomputed site-based intervals, permutation tests and exact H3 expectations where applicable. These checks do not directly compare early and late H3.

[Methods and aggregate estimates](analysis_extensions/planned_analysis/sensitivity/#site-definitions-and-quality-assessments)

## 4 December 2026 — Time windows, geographic coverage and site codes for Eleke Sazy

We added these sensitivity analyses after examining [revision 8ab680f](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/8ab680fdbc1a45054bbebd7da201aab73ce60b85). The lineage sets and samples in [plan 360579e](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/360579e/ANALYSIS_PLAN.md), the main intervals, permutation tests and Holm adjustment for the two supplementary comparisons remain unchanged. [Code and tables](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/66109c29b665fceb62b57ba7f35e258ebb0204a9/analysis_extensions/planned_analysis/sensitivity)

### H2 across adjacent periods

In the AADR sample from Kazakhstan and Kyrgyzstan, D is the frequency of Y C/D/N/O/Q minus the frequency of mtDNA A/B/C/D/F/G/Y/Z in the same men. D was −3.0 percentage points in B3 (33 men) and −14.3 in B4 (42 men). The B4 minus B3 change was −11.3 percentage points (95% interval −31.0 to +8.3). The corresponding change between the full windows, B4–B8 minus B1–B3, was −36.3 percentage points. The reversal in sign between the full windows does not date the change.

### H2 after omitting each period in turn

We kept the boundary between the two windows fixed. The change in D was negative in all eight analyses, ranging from −75.0 to −26.6 percentage points. Omitting B7 gave −28.6 percentage points.

For each contrast we drew 99,999 bootstrap samples with replacement from the union of sites in the two windows (NumPy `default_rng`, seed 41022). A site present in both windows had the same multiplicity in each. When omitting B3, we excluded 16 replicates with an empty early window. We report the 2.5th and 97.5th percentiles. The full-window comparison in this analysis used a different number of replicates. The main interval remains the one reported under the original resampling procedure.

### H1 in Kazakhstan during B3 and B4

For each radius we included all individuals with a known mtDNA call at a site within that distance of at least one site with mtDNA data from the other period. Multiple sites could share a neighbour. We calculated great-circle distances on a 0.1° grid to assess geographic coverage without imposing one-to-one matching.

We retained both the AADR and Ghalichi source fields for `SITE0024` (Eleke Sazy). Their coordinates differ by about 690 km. We also used a reference point in the eastern part of the burial field from [Samashev (2021), p. 4](https://www.gov.kz/api/v1/public/assets/2024/9/6/0421bc4ddfeacd05dc3dbfea792c198d_original.52517096.pdf#page=6). This reference point belongs to another period. The exact locations of the individual Saka burials remain uncertain.

| Treatment of SITE0024 | Within 100 km, B3 → B4 | Within 200 km | Within 300 km | H1 slope after 900 BCE, percentage points per 1000 years |
|---|---|---|---|---:|
| AADR coordinates | 4/45 → 15/44 | 4/49 → 26/65 | 4/65 → 26/65 | +36.13 |
| Burial field reference point | 4/45 → 15/44 | 4/58 → 26/65 | 4/65 → 26/65 | +36.01 |
| Site excluded | 4/45 → 15/44 | 4/49 → 25/62 | 4/65 → 25/62 | +36.15 |

At 200 km the reference point added nine B3 individuals from two sites. The 300 km radius included everyone eligible in each scenario. Requiring the same site code in both periods left four sites (1/10 → 2/5). The last column gives slopes from a separate model for Kazakhstan and Kyrgyzstan with the original covariates and no radius restriction.

### H2 and H3 in the combined sample

We compared a single Eleke Sazy code with two alternatives. First, we assigned the additional Ghalichi records a separate code by publication. Second, we used `Collection_ID` to distinguish sectors 2 and 4, retaining the original links in S1. Six of the ten additional records were from sector 2 and four from sector 4. All other site codes stayed the same. In B4–B8, H2 was −16.91 percentage points in all three scenarios (136 men). The blocks used for resampling and permutation changed.

| Site coding | H3, all periods (percentage points) | p | H3, B4–B8 (percentage points) | p | Men in late H3 |
|---|---:|---:|---:|---:|---:|
| Single code | +7.26 | 0.0148 | −3.58 | 0.4008 | 79 |
| By publication | +7.27 | 0.0154 | −3.57 | 0.4008 | 78 |
| By sector | +6.68 | 0.0210 | −4.49 | 0.4700 | 79 |

We reapplied the minimum number of eligible men per site after each change of code. Conditional expectations and two-sided p-values follow the original procedure. Coordinates and the definition of the main sample are unchanged.

### S5 and the Gnecchi-Ruscone et al. models

For `Tasmola_650BCE` and `Sarmatians_450BCE` we retained the four combinations of `Khovsgol`, either `steppe_MLBA_west` or `steppe_MLBA_central`, and either `BMAC` or `postBMAC`. The authors used these two southern sources in [figure 3A](https://doi.org/10.1126/sciadv.abe4414).

We then considered all models accepted for both groups with `Khovsgol` as the first source in sheet `3way_IA` of Data file S4. Two further pairs using `Turan_ChL` expanded the respective ranges from 49.8–51.5% and 12.2–15.1% to 49.8–51.7% and 12.2–15.7%. These ranges describe variation across source choices. S5 now includes the citation and terms of use.

## 4 December 2026 — Conditional expectation of H3 and influence of early cells

After examining [revision 315d67e](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/315d67e6fc5789c92021cc3e53dc9fe3b4962502), we added the conditional expectation of H3 and assessed the influence of individual B1–B3 cells. We retained the samples, weights, definitions of H1–H3 and two-sided permutation test. The combined sample includes previously examined records.

### Exact conditional expectation

During permutation we move each man's two markers together within country, period and publication. Each site retains its original number of men from each publication. For two positions from the same publication, we average matches over all pairs of distinct men from that publication in the cell. For positions from different publications, we use all pairs across the two groups. Applying the original weights for sites, pairs of sites and cells gives the exact conditional expectation E₀. We report the mean of 9,999 random permutations separately as a numerical check. Both H3 and E₀ are in percentage points.

| Sample | Period | Men | Cells | H3 | E₀ | p |
|---|---|---:|---:|---:|---:|---:|
| AADR | All | 102 | 10 | +14.92 | −3.69 | 0.0144 |
| AADR | B1–B3 | 56 | 4 | +26.94 | −3.75 | 0.0094 |
| AADR | B4–B8 | 46 | 6 | +6.90 | −3.66 | 0.3104 |
| Additional | All and B4–B8, one B4 cell | 21 | 1 | +10.19 | 0.00 | 0.5262 |
| Combined | All | 139 | 11 | +7.26 | −8.06 | 0.0148 |
| Combined | B1–B3 | 60 | 4 | +26.23 | −4.19 | 0.0088 |
| Combined | B4–B8 | 79 | 7 | −3.58 | −10.27 | 0.4008 |

### Influence of early cells

The earlier analysis omitted each AADR cell in turn across all periods. After observing the contribution of Geoksyur and Tepe Anau, we repeated this procedure for the four early cells in AADR and in the combined sample. Omitting Turkmenistan B1 left three early cells in each sample.

| Sample without Turkmenistan B1 | Period | Men | Cells | H3 | E₀ | p |
|---|---|---:|---:|---:|---:|---:|
| AADR | B1–B3 | 46 | 3 | +10.03 | −5.00 | 0.0880 |
| Combined | B1–B3 | 50 | 3 | +9.08 | −5.59 | 0.0944 |
| AADR | All | 92 | 9 | +7.94 | −4.10 | 0.1048 |

These diagnostic p-values have no adjustment for multiple comparisons. We did not test the difference between early and late H3.

The [script and public results](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/66109c29b665fceb62b57ba7f35e258ebb0204a9/analysis_extensions/planned_analysis/h3_expectation/) reproduce the AADR analysis. The other samples require the source tables from the original publications. S4 reports results by sample, by cell and for all eight early cell omissions.

### Q nomenclature in S5

We compared published SNP assignments after the main analysis. In an alternative classification at the selected resolution, we changed KKN093 (Q-L56) and BRE018 (Q-L53) from Q1a to Q1b. The main H2 lineage sets and H3 macrohaplogroups are unchanged. S5 reports both versions of the secondary subclade comparisons. In the combined B4–B8 sample the difference in frequencies of subclades absent from the early sample changed from −17.6 to −18.4 percentage points, with the same denominator of 125.

### Numerical source for S5

For `Tasmola_650BCE` and `Sarmatians_450BCE` we replaced estimates read from a figure with four pairs of models from Gnecchi-Ruscone et al. (2021), [Data file S4](https://www.science.org/doi/suppl/10.1126/sciadv.abe4414/suppl_file/abe4414_data_file_s4.xlsx), sheet `3way_IA`, column F, rows 271/177, 272/178, 277/180 and 278/181. This check left the sample and marker frequencies unchanged.

## 4 December 2026 — Planned samples and change in H2 over time

The main estimates follow the [2 December plan](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/360579e/ANALYSIS_PLAN.md). An earlier draft had given priority to the supplementary analysis of a common sample, excluding men with two classifiable markers at sparsely represented sites from H2. We recorded the following decisions after receiving an external recalculation and before rerunning the manuscript code. We already knew the sample composition and direction of the effects.

### H1

Retain the model with a knot at 900 BCE and the B4 minus B3 contrast. Account for clustering by site in the slope interval and resample whole sites for the difference in proportions.

### H2

Include all men with two classifiable markers in Kazakhstan and Kyrgyzstan, including men who are the only eligible individual at their site. Report the main Y set C/D/N/O/Q alongside the planned alternative C/D/N/O with identical denominators. Compare each with mtDNA A/B/C/D/F/G/Y/Z. Apply the site-level sign-flip test described below to the difference within each window.

### Change in H2

Subtract the B1–B3 paired difference from the B4–B8 paired difference. Draw 9,999 bootstrap samples with replacement from the union of sites in the two windows. Each draw contains as many sites as the original union, counting repeated sites. Use each site's multiplicity in both windows. In each replicate, divide the sum of paired differences in each window by the corresponding number of men.

Exclude replicates with an empty window only when calculating percentiles, and report the number of usable replicates. Give only a point estimate when either window contains fewer than five sites. Assess the change using the interval for the difference itself.

### H3

Consider all five countries. Include each country × period cell with at least two sites containing at least two eligible men each. Weight eligible cells equally. Report the overall estimate and estimates for B1–B3 and B4–B8. Permute paired calls within country, period and publication as described below. Repeat the test after omitting each original AADR cell in turn.

### Earlier common sample

Retain the two comparisons and their Holm adjustment recorded on 2 December as a sensitivity analysis in the supplement. In late AADR, this restriction changes the H2 sample. For H3, these same men comprise all eligible late cells under the plan. That H3 estimate contributes no separate evidence.

## 2 December 2026 — Common sample for H2 and H3

We recorded the [original plan](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/66109c29b665fceb62b57ba7f35e258ebb0204a9/ANALYSIS_PLAN.md) after examining regional results. H2 covers men from Kazakhstan and Kyrgyzstan. H3 draws on five countries. Estimates from these different samples cannot be compared directly. We specified this supplementary exploratory analysis before rerunning it, with prior knowledge of the effect directions and composition of the additional series.

### Eligibility and resolution

For both contrasts, restrict the sample to Kazakhstan and Kyrgyzstan. Within each cohort and time window, retain men with two classifiable markers. Each country × original period cell must include at least two sites with at least two eligible men each. In the analysis accounting for documented kinship, select one representative per kin group by a fixed ordering of identifiers after filtering on markers and before selecting sites.

The first panel requires two classifiable macrohaplogroups. The second requires both markers to reach the chosen subclade resolution for their respective marker. Within each panel use the same men for H2 and H3. Give each definition a separate row, including the variant excluding Q and the comparison with the early reference lists.

### Estimates and uncertainty

**H2** measures the frequency of the Y set minus the frequency of the mtDNA set in the same men. Flip the sign of all paired differences at a site together. Under the null, the two membership indicators within each pair are exchangeable when swapped simultaneously for the whole site. Use a two-sided test. Enumerate all sign assignments for up to 16 sites with a nonzero contribution. Otherwise use 9,999 random permutations with a finite-simulation correction. Report the 2.5th and 97.5th percentiles from 9,999 bootstrap samples of whole sites.

**H3** measures the difference (Y minus mtDNA) between the two excesses of within-site over between-site matches. Give equal weight to sites, distinct pairs of sites and eligible cells at their respective levels. Permute each man's paired mtDNA and Y assignments together among positions within the same country, original period and publication. This preserves group sizes and the association between markers in each man. Use 9,999 permutations. Double the smaller tail probability after the finite-simulation correction and cap the result at 1. If site membership cannot change or the statistic is invariant, give the reason in the table.

For the H3 interval, omit one site at a time and use a t critical value. Report the interval only if every original cell still permits a comparison of at least two sites after every omission. Otherwise leave it blank.

### Multiple comparisons

Apply Holm's adjustment to two macrohaplogroup comparisons in the original B4–B8 AADR sample with relatives retained. These are H2 for Y C/D/N/O/Q versus mtDNA A/B/C/D/F/G/Y/Z and H3 for macrohaplogroup matches. Other windows, sources and definitions are exploratory. If early AADR men contributed to their own reference list, do not interpret tests for absence from the early sample in an overlapping window.

### Source checks

Check the broad Y call A1 separately from mitochondrial assignments. Use a source with documented geographic precision for Boz-Barmak. Record the conflicting locality assignments for DA56, distinguishing eligibility for spatial models from eligibility for temporal marker comparisons. Preserve the original publication fields.

## Changes after recalculation

[Commit 440df1e](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/commit/440df1e57c7462dd1f47bcd1f433833d084ddeff) records the common sample and permutation rules. Checks against the source data led to the following clarifications.

- **AIG001.** We reassigned the broad Y call A1 from “other” to “basal/unresolved” for broad category frequencies. We excluded it from the denominator for named lineages because it does not resolve membership in the groups compared. The count of original Y calls remains 229. Mitochondrial A1a assignments are unchanged.
- **Boz-Barmak and DA56.** We assigned one approximate location to the ten individuals from Boz-Barmak using the published site description. For the sample with mtDNA calls recovered from publications, we also estimated the late H1 slope without that site. We recorded both locality assignments for DA56 and omitted the coordinates from spatial models and the map, retaining the markers and chronological period.
- **Common sample.** In B4–B8, 46 men from 14 sites in six cells met the joint criteria. Of 106 men with two classifiable markers, 60 failed the site representation requirement. The [joint results table](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/blob/66109c29b665fceb62b57ba7f35e258ebb0204a9/analysis_extensions/planned_analysis/joint/results/h2_h3_joint.csv) lists all definitions and units of analysis. Omitting a single site can remove an eligible cell, so the H3 interval is blank.
- **Broad Y categories.** We recalculated the profile models, turnover, diversity and drift comparisons using the corrected classification. The [recalculated tables](https://github.com/diana-samarkhanova/central-asia-uniparental-adna/tree/66109c29b665fceb62b57ba7f35e258ebb0204a9/analysis_extensions/review_reanalysis/current_results) accompany the revised manuscript. The September tables remain available in the historical revision for reproducing the earlier analysis.
