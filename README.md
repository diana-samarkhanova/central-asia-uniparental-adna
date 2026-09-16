# Central Asia uniparental ancient DNA

Reproducible secondary analysis of published ancient mitochondrial and
Y-chromosome assignments from Kazakhstan, Kyrgyzstan, Tajikistan,
Turkmenistan and Uzbekistan.

The current review revision, v4.3, retains the AADR evidence freeze of
25 July 2026 and adds code corrections, rebuilt-profile sensitivities and
calibration of the revised models. It is a pre-submission candidate, not an
archived citable release. See [AS_IS_STATUS.md](AS_IS_STATUS.md) for validation
status and the remaining publication steps.

## Primary result and its limits

The primary estimand requires **at least two marker calls per site-period
profile**. It describes equally weighted published site-period compositions,
not population lineage frequencies in ancient Central Asia. The model tests
categorical-period association after adjusting for country, with 9,999
null-imposed HC2 cluster-wild resamples and Holm adjustment across the two
markers.

| Marker | Analysed profiles | Sites | Partial R² | Holm P |
|---|---:|---:|---:|---:|
| mtDNA ≥2 | 71 | 60 | 0.120017 | 0.2224 |
| Y ≥2 | 48 | 41 | 0.287234 | 0.0140 |

The Y result is an association within the published evidence base. It is
sensitive to restricting the sample: with direct dates only, both markers have
Holm P = 0.1218; omitting STUDY012 or STUDY007 gives Y Holm P = 0.1080 or
0.0566, respectively. These exploratory changes involve smaller and altered
eligible samples and do not by themselves prove publication confounding.
A significant Y result and a nonsignificant mtDNA result are not a test of a
difference between markers. The categorical mtDNA result also does not rule
out every continuous-time association.

New calibration includes 16,000 simulated datasets across four fixed designs
and four working null generators. The ≥2 tests show no excess rejection at
nominal 0.05 in these conditional scenarios. The sparse **Y ≥3** sensitivity
rejects in 0.091 and 0.085 of datasets in the two HC2 multiplier scenarios.
This does not validate a joint Holm family, threshold selection, or all
possible sampling processes. The larger raw R² at ≥3 cannot be interpreted
as a stronger biological effect.

The paired-marker turnover analysis does not establish faster paternal
turnover. Its raw and finite-sample-adjusted percentile intervals all include
zero; changing the sign after a working-model correction does not demonstrate
that the original contrast was entirely an artefact. Full counts, degrees of
freedom, intervals and qualifications are in
[PRIMARY_RESULTS.md](PRIMARY_RESULTS.md).

The frozen AADR catalogue contains 501 individuals; the 3500 BCE–1500 CE
selection contains 489 individuals at 136 normalized country-locality sites,
with 438 mtDNA and 229 Y calls. No new individuals or AmtDB version were added.
The original AmtDB v1.009 CSV remains unavailable; its supplementary
cross-database audit and Figure 6 are historical inherited results.

## What changed in v4.3

1. Shared Holm correction preserves missing values, pandas labels and the
   prespecified family size. Three rejection-resampling loops now stop with
   an explicit error if complete-period draws cannot be obtained. Existing
   finite Holm results are unchanged.
2. Direct-date and all 15 leave-one-publication-out checks now rebuild profiles
   before applying the ≥2 and ≥3 thresholds: 68 model rows, plus 16 separate
   publication-identifiability diagnostics. Figure S3 displays all 34 ≥2 rows.
3. New fixed-design calibration evaluates the actual revised models and
   reports scenario-specific rejection rates, Monte Carlo uncertainty and
   simulated null R². Historical Figure S1 concerns only the old all-profile
   models; new Figure S2 concerns the revised thresholds.
4. Primary-result navigation now presents ≥2 inference first and reports R²
   with its sample size, ranks and degrees of freedom. Neither an iid rank
   benchmark nor observed-minus-null-mean R² is a validated population effect
   correction or omega squared.

Methods and exact output locations are in the
[v4.3 revision guide](analysis_extensions/review_revision_v4_3/README.md).

## Repository map

- [analysis](analysis): scientific analysis, input validation, shared statistical
  utilities, reproduction and integrity checks.
- [statistical_extensions_v4](analysis_extensions/statistical_extensions_v4):
  saved ≥2 primary and ≥3 sensitivity models, TV corrections, predictive and
  continuous-time checks. Its generated README describes that earlier
  extension run; use PRIMARY_RESULTS.md for the current interpretation.
- [review_revision_v4_3](analysis_extensions/review_revision_v4_3): rebuilt
  subset sensitivities, publication diagnostics and revised-model calibration.
- [results/aadr-v66p1_2026-07-25](results/aadr-v66p1_2026-07-25): main aggregate
  tables and figures. The all-profile cluster tests and older 1,999-resample
  global sensitivity tables are archival exploratory analyses, not the ≥2
  primary result. Figure 5 v4 distinguishes these analysis types.
- [data](data): acquisition instructions, immutable-source registry and the
  schema-locked AADR-derived input with project-coded records, sites and studies.
- [audits/source_scope_v4](audits/source_scope_v4),
  [results/post-v66-audit](results/post-v66-audit) and
  [literature_audit](literature_audit): source, locality and citation-level
  audits. The literature search is not a completed PRISMA review.
- [tests](tests): harmonization, statistical edge cases, source acquisition,
  verified extraction, provenance and output-preservation regressions.

## Check or reproduce

Use Python 3.12 and install the frozen dependencies:

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m unittest discover -s analysis_extensions/review_revision_v4_3 -p test_revised_calibration.py -v
python analysis/test_aggregate_release.py results/aadr-v66p1_2026-07-25
python analysis_extensions/statistical_extensions_v4/test_results.py
python analysis/test_review_revision_outputs.py
python analysis/verify_release.py
```

The saved-output checks validate recorded outputs and provenance; they do not
rerun the simulations. On 14 September 2026, all 73 tests passed, and a fresh
run with the corrected code reproduced the 32 legacy CSVs byte for byte.
The new sensitivity and calibration analyses were executed separately, with
their own manifests and output checks. See the
[v4.3 validation report](analysis_extensions/review_revision_v4_3/validation/validation_report.json).

For the complete statistical scope including this
revision, choose a new external directory:

```bash
python analysis/reproduce.py --mode derived --include-review-revision \
  --output ../central-asia-v4-3-reproduction
```

Add the AADR source-reconstruction step with:

```bash
python analysis/reproduce.py --mode aadr --fetch --include-review-revision \
  --source-root ../central-asia-sources \
  --output ../central-asia-aadr-v4-3-reproduction
```

Without `--include-review-revision`, the runner regenerates and compares the
32 legacy CSVs only. With the flag, it also regenerates and compares six new
CSV files: two sensitivity tables and four calibration tables. The runner
uses frozen settings, records commands and failures, and compares numerical
outputs with rtol = 1e-9 and atol = 1e-12 while recording byte identity.
Neither route reproduces the historical AmtDB audit or Figure 6. Detailed
commands, inherited metadata and the optional three-source route are in
[REPRODUCTION.md](REPRODUCTION.md).

## Data scope, licensing and citation

The included project-coded input is not anonymous: combinations of public
attributes can remain linkable to AADR. It excludes source person IDs,
locality strings, skeletal fields, exact coordinates and terminal haplogroup
calls. Coordinates are rounded to one decimal degree. Project-coded profile
vectors are derived from the same included input. Source-labelled catalogues
and exact-ID audit crosswalks are excluded; a restricted preprint is represented
only in a citation-level audit. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

No new sampling or destructive analysis of human remains was performed.
Genetic ancestry, archaeological culture, ethnicity and language are not
interchangeable. The unpublished manuscript is excluded pending authorship,
affiliations and coauthor approval.

Original code is MIT licensed under [LICENSES](LICENSES). Original documentation,
figures and curated tables are intended for CC BY 4.0 after coauthor approval;
third-party records retain their source terms. Author metadata, funding,
archaeological interpretation and final release review remain pending. No merge,
release tag or archival DOI is asserted. See
[PUBLIC_RELEASE_CHECKLIST.md](PUBLIC_RELEASE_CHECKLIST.md).
