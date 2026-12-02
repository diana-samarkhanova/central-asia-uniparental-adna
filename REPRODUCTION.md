# Reproduction routes — v4.3 review revision

For the later lineage-level reanalysis, use the [review reproduction route](REVIEW_REANALYSIS.md). This document describes the archived model families.

Use Python 3.12 and install `requirements.txt`. Outputs and source files belong
outside the repository. The AADR evidence freeze remains 25 July 2026; no
AmtDB update is used. The primary AADR analysis, revised-profile sensitivities
and new calibration use existing verified inputs. The separate AmtDB audit
remains historical. See [AS_IS_STATUS.md](AS_IS_STATUS.md) for completed-run
status and [PRIMARY_RESULTS.md](PRIMARY_RESULTS.md) for the original September
interpretation. The [current results](README.md) give the full specification
grid, named lineages and paired comparisons.

## Choose the scope explicitly

| Route / option | Starting point | Regenerated scope | Inherited or excluded scope |
|---|---|---|---|
| `derived` | Included 489-row project-coded input | 20 main and 12 v4 extension CSVs, associated statistics and figures | Fixed category/source metadata; historical database audit and Figure 6; historical S1 |
| `aadr` | Exact AADR v66.p1 annotation | Verified parsing, deduplication, locality normalization and input reconstruction, then the same 32 CSVs | Same separate database-audit and historical-calibration limitations |
| `--include-review-revision` with either route | The route's regenerated analytical input and profile vectors | Adds 68 sensitivity rows and 16 publication diagnostics in two CSVs; 16,000 calibration datasets and summaries in four CSVs; Figures S2 and S3 | Does not rerun S1, literature review or the missing-source audit |
| `raw` | Exact AADR, AmtDB v1.009 and aYChr inputs | Optional complete three-source route, including source catalogues and database audit | Currently blocked by the missing original AmtDB CSV; literature review and S1 remain separate |

Without `--include-review-revision`, success covers the 32 legacy CSVs only.
With it, the runner compares 38 CSVs: 20 main, 12 v4 extensions, two new
sensitivity tables and four new calibration tables. The new review analyses
are not silently included in a legacy success report.

## Reproduce the September statistical models

For an offline run from the included input:

```bash
python -m pip install -r requirements.txt
python analysis/reproduce.py --mode derived --include-review-revision \
  --output ../central-asia-v4-3-reproduction
```

To independently rebuild the input from AADR first:

```bash
python analysis/reproduce.py --mode aadr --fetch --include-review-revision \
  --source-root ../central-asia-sources \
  --output ../central-asia-aadr-v4-3-reproduction
```

Use a new, empty external output directory. The runner checks exact package
versions and frozen replicate settings, records commands, logs and failures,
and compares CSV schema, labels and numbers against the references with
rtol = 1e-9 and atol = 1e-12. It also reports byte identity and maximum numeric
differences. Numerical equivalence does not automatically mean identical CSV
serialization. Existing results are not overwritten by this runner.

The new sensitivity stage uses 9,999 wild resamples, seed 20260821 and both
thresholds. Figure S3 plots all 34 ≥2 rows from the resulting table without
statistical refitting. The calibration uses 1,000 outer datasets and 999 inner resamples
for each of 16 design/scenario combinations, seed 20260914, following
`calibration_plan.json`. It verifies observed-model parity first. The flag
also runs the new output-integrity gate. Generated new files are kept under
`review_revision/results/` and `review_revision/calibration_results/` in the
external run directory.

For the legacy scope alone, omit the flag:

```bash
python analysis/reproduce.py --mode derived \
  --output ../central-asia-legacy-reproduction
```

## Provenance and inherited initialization

Three initialization files are retained for the main derived route:
`results_summary.json`, `analysis_manifest.json`, and
`tables/database_coverage_by_country.csv`. Their hashes are recorded. The
first two supply fixed category definitions and original source metadata,
including information not recoverable from the 489-row input. The actual
rerun updates the statistical summary sections. No previously calculated
statistical CSV or figure is seeded as a new calculation.

Manifests record source hashes, including `analysis/statistical_utils.py`,
which supplies the shared Holm correction and bootstrap proposal limits.
Holm retains unestimable hypotheses in the default or declared family and
keeps their adjusted values missing. The three complete-period rejection
loops fail before drawing if a required period has no contributing cluster;
otherwise the total proposal budget is `max(10_000, 100 * requested_draws)`.
Exhaustion raises a contextual error without returning a partial bootstrap.
Unused limits do not alter the random draw sequence or accepted results.

The new sensitivity manifests record fitted-profile identity, category order,
RNG labels, source hashes and the fixed two-marker Holm family. The calibration
manifest records the prespecified plan, input/source/output hashes, actual
settings, scenario-specific seeds and runtime. Saved-output integrity checks
re-derive calibration summaries from its 16,000 records; this is distinct
from generating those records anew.

## Download or import exact sources

```bash
python analysis/fetch_sources.py --resource aadr --resource aychr \
  --output-root ../central-asia-sources --timeout 60 --retries 2 \
  --report ../source_acquisition.json
```

AADR is fixed to Dataverse version 14.0 (version ID 735358), datafile 13994518.
aYChr is pinned to commit `bc770a59ace8cd4c042c6f903d620d93ee751eb0`.
The registry is `data/SOURCES.tsv`. Files must match SHA-256 before atomic
installation. Incomplete downloads are discarded; conflicting existing files
are preserved. Only transient errors are retried. Acquiring two sources is
not reported as acquiring all three.

The required AADR SHA-256 is
`98eec5d897a6feedd274c91b476c4d416e60d12d171409018925522679ba316c`.
Its extractor rebuilds the 501-person catalogue and 489-person primary
selection, with 136 sites and 438 mtDNA/229 Y calls. The analytical input must
match `692a69cf38cc736f96ea5aa6b3b15024a9a49d50c03ae3e1470a8dc475504cc3`.
This route writes its source-labelled intermediate files to the external run
directory. The repository also includes the [source-resolved regional
catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) and
its [independent reconstruction instructions](REVIEW_REANALYSIS.md).

AmtDB v1.009 has no verified historical export URL. If the original file is
recovered, import it for the optional three-source route:

```bash
python analysis/fetch_sources.py --resource amtdb \
  --output-root ../central-asia-sources \
  --local amtdb=/absolute/path/to/original-v1.009.csv \
  --report ../amtdb_acquisition.json
```

Its required SHA-256 is
`531e8ee8fae181124f5a9b77b6fe8d677e64e35b815be2a3965020244fe31057`.
A live v1.010 export is not a substitute. Missing AmtDB is reported as blocked;
the all-source command exits nonzero. No request to database authors is needed
to run the verified AADR scope.

```bash
python analysis/reproduce.py --mode raw --fetch --include-review-revision \
  --source-root ../central-asia-sources \
  --amtdb /absolute/path/to/original-v1.009.csv \
  --output ../central-asia-three-source-reproduction
```

Omit `--fetch` and `--amtdb` when all exact sources are already present in their
expected locations. This route still verifies all three hashes before parsing.
No current fresh three-source success is claimed.

## Tests and saved-output checks

```bash
python -m unittest discover -s tests -v
python -m unittest discover -s analysis_extensions/review_revision_v4_3 -p test_revised_calibration.py -v
python analysis/test_aggregate_release.py results/aadr-v66p1_2026-07-25
python analysis_extensions/statistical_extensions_v4/test_results.py
python analysis/test_review_revision_outputs.py
python analysis/verify_release.py
```

One actual-source extraction test is skipped unless its verified fixture is
provided. To include it:

```bash
ADNA_AADR_FIXTURE=../central-asia-sources/data/raw/aadr_v66p1/v66.p1_2M.aadr.PUB.anno \
  python -m unittest discover -s tests -v
```

Statistical edge tests cover missing and invalid P values, duplicate labels,
nonestimable models, declared marker families and bounded resampling. The
calibration tests compare the fast calculation to explicit least-squares
refitting and check transformation and batching invariants. The [workflow
definition](.github/workflows/integrity.yml) lists the checks for each event.
An upstream-source reconstruction requires the corresponding verified inputs.

## Recorded verification and publication scope

The September v4.1 record in `validation/reproduction_v4_1.json` documents an
exact independent AADR input rebuild and 32 byte-identical regenerated CSVs,
with 39 then-existing tests passing. That historical record remains dated;
it is not relabelled as evidence for later code.

The [current v4.3 report](analysis_extensions/review_revision_v4_3/validation/validation_report.json)
records a fresh 14 September 2026 run with the corrected code: all 32 legacy
CSVs reproduced byte for byte in 1,323.442 seconds. The run's actual main,
global-sensitivity and extension manifests were installed with only path
locations normalized; calculated values and hashes were retained. All 73
tests passed with zero skips (66 discovered tests with the original AADR
fixture, plus seven dedicated calibration tests), and all three saved-output
gates passed.

New sensitivities and calibration were fully executed as separate recorded
runs, with 68 model rows, 16 publication diagnostics and 16,000 outer datasets.
Sixteen calibration datasets also passed independent literal-matrix replays.
This evidence is distinguished from a completed single-command 38-CSV run;
the `--include-review-revision` route documents the combined reproduction
option. [AS_IS_STATUS.md](AS_IS_STATUS.md) summarizes the current scope.

In September the ≥2 categorical-period model was designated primary after the
original analyses. Its ≥3 Y sensitivity has a calibration limitation. For the
current interpretation, use the [full grid of thresholds and time
models](README.md) alongside the source-level trajectories. Raw upstream files
stay external. Public AADR identifiers, reported lineages and coarse geography
are available in the regional catalogue.
Author metadata, coauthor approval, archaeological review and archival-release
steps remain outstanding. See [PUBLIC_RELEASE_CHECKLIST.md](PUBLIC_RELEASE_CHECKLIST.md).
