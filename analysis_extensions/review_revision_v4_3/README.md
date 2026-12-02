# Statistical review revision v4.3

This revision addresses the confirmed statistical-code defects and the gap
between historical all-profile diagnostics and the revised ≥2-call primary
model. It retains the frozen AADR input and category encodings. No new source
individuals, database versions or demographic claims are added.

The current result summary is [PRIMARY_RESULTS.md](../../PRIMARY_RESULTS.md).
The categorical-period baseline retains Holm P = 0.2224 for mtDNA and 0.0140
for Y. New subset tests qualify that result, and new conditional calibration
identifies excess rejection for the sparse Y ≥3 model.

## 1. Holm and bounded resampling

`analysis/statistical_utils.py` is shared by the main and v4 extension scripts.
Missing P values remain missing. The default family includes missing entries;
explicit `family_size=2` retains the prespecified two-marker family even if one
hypothesis is not estimable. The main wrapper preserves pandas indices and
names, including duplicate labels; the extension keeps positional ndarray
assignment. Invalid P values and invalid family sizes fail explicitly.

Three complete-period rejection bootstraps now check required-bin coverage
and cap total proposals at `max(10_000, 100 * requested_draws)`, with a
keyword-only `max_attempts` override. An impossible target or exhausted budget
raises an error without a partial result. Successful RNG sequences are
unchanged. All 12 existing finite Holm families retain their saved results.

## 2. Rebuilt-profile sensitivities

[run_revised_sensitivities.py](run_revised_sensitivities.py) filters subject
rows, reconstructs profiles, and reapplies ≥2 and ≥3 thresholds. Baseline,
direct-date-only and all 15 individual study-label exclusions produce 68 rows.
A separate 16-row publication-identifiability audit uses country and
contributing-study-combination factors, with and without site fixed effects.

At ≥2, direct-date-only Holm P is 0.1218 for both markers. Y Holm P is 0.1080
without STUDY012 and 0.0566 without STUDY007. Subsets change profile counts,
eligibility and precision; a loss of significance does not demonstrate that
publication bias entirely explains the original result. Two-marker correction
is applied within each scenario/threshold, not across the whole exploratory
suite. Nonestimable publication-adjusted HC2 models keep missing P values;
no high-leverage publication rows are deleted to manufacture estimability.

See [methods](results/SENSITIVITIES_METHODS.md),
[model results](results/sensitivities_cluster_tests.csv),
[publication diagnostics](results/sensitivities_publication_identifiability.csv),
[baseline verification](results/sensitivities_baseline_verification.json) and
[manifest](results/sensitivities_manifest.json).
Figure S3 presents all 34 ≥2 rows as a
[vector PDF](results/supplementary_figure_S3_primary_sensitivities.pdf) and
[450-dpi PNG](results/supplementary_figure_S3_primary_sensitivities.png).
Its [plot manifest](results/sensitivities_figure_S3_manifest.json) records
every displayed P value and profile count. Plotting does not refit the models.

## 3. Revised-model calibration

[calibrate_revised_models.py](calibrate_revised_models.py) follows the saved
[calibration plan](calibration_plan.json), after verifying the four observed
model fits against the original v4 results. Four designs × four null generators
× 1,000 outer datasets × 999 inner resamples give 16,000 datasets and
15,984,000 inner draws.

The ≥2 designs show no excess nominal-0.05 rejection in these conditional
scenarios. For Y ≥3, rates are 0.091 and 0.085 in the HC2 Rademacher and Gaussian
scenarios, respectively; both yield 0.053 at nominal 0.025. The count-generator
rates differ. This is a limitation of that sparse sensitivity model, not evidence
that every procedure or dataset has those rates. Joint Holm family-wise error,
cross-marker dependence, threshold selection and power are not calibrated.

The separate [calibration guide](CALIBRATION_README.md) gives exact ranks,
counts, rejection intervals, null-generator assumptions and limitations.
Outputs and Figure S2 are in [calibration_results](calibration_results).
Historical Figure S1 remains an archival calibration of all-profile models.

## 4. Effect sizes and TV interpretation

Observed R² is reported with actual model ranks and sample counts. The large
Y ≥3 R² = 0.570548 accompanies only 22 analysed profiles, effect df = 6 and
residual df = 12. The illustrative iid rank reference is 6 / 18 = 0.3333;
it is not the universal null mean of a clustered multivariate model.

Observed-minus-simulated-null-mean R² is untruncated and generator-specific.
It is a descriptive diagnostic, not unbiased omega squared or a validated
population effect correction. Null quantiles and mean MCSE do not estimate
uncertainty in the observed R². The reported df adjustment is likewise
exploratory, and raw values across thresholds are not directly comparable.

Paired TV remains uncertain: every raw or adjusted percentile interval in the
existing v4 extension includes zero. A sign change after a finite-sample
correction does not establish that the contrast was completely artefactual.
Corrections retain their stated assumptions and fixed-term uncertainty limits;
other interval types are reported separately.

## Reproduction and checks

For the full current scope, use a new external output directory:

```bash
python analysis/reproduce.py --mode derived --include-review-revision \
  --output ../central-asia-v4-3-reproduction
```

The default runner without the flag covers 32 legacy CSVs. The flag adds two
sensitivity CSVs and four calibration CSVs, their actual reruns and integrity
checks. See [REPRODUCTION.md](../../REPRODUCTION.md) for the AADR reconstruction
route, dependency pins and inherited-source boundaries.

To run only this revision:

```bash
python analysis_extensions/review_revision_v4_3/run_revised_sensitivities.py \
  --input data/derived/central_asia_analysis_input_v1.csv \
  --outdir ../central-asia-review-sensitivities \
  --wild-resamples 9999 --seed 20260821 --minimum-calls 2 3
python analysis_extensions/review_revision_v4_3/plot_primary_sensitivities.py \
  --input ../central-asia-review-sensitivities/sensitivities_cluster_tests.csv \
  --outdir ../central-asia-review-sensitivities --dpi 450
python analysis_extensions/review_revision_v4_3/calibrate_revised_models.py \
  --outdir ../central-asia-review-calibration \
  --outer 1000 --inner 999 --seed 20260914 --batch-size 250
python analysis/test_review_revision_outputs.py \
  --results ../central-asia-review-sensitivities \
  --calibration-results ../central-asia-review-calibration
```

The calibration defaults to the saved, verified v4 profile vectors. The full
runner instead supplies newly regenerated copies and requires their frozen
hashes. Alternate simulation settings are diagnostic runs and cannot be
labelled the recorded calibration.

Focused tests and validation of saved outputs:

```bash
python -m unittest discover -s tests -v
python -m unittest discover -s analysis_extensions/review_revision_v4_3 -p test_revised_calibration.py -v
python analysis/test_review_revision_outputs.py
```

Saved-output checks re-derive summaries from retained simulation records;
they do not themselves resimulate them. The
[validation report](validation/validation_report.json) records 73 passing
tests, the actual new-analysis runs and a fresh corrected-code run reproducing
all 32 legacy CSVs byte for byte. The new analyses were executed separately;
the recorded validation is not a completed single-command 38-CSV run.
No release commit, tag or DOI is implied by this guide.
