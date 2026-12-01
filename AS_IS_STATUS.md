# Existing-source scope and review revision — 14 September 2026

This is the September release-candidate record. See the [current analysis and validation scope](REVIEW_REANALYSIS.md).

The owner selected completion with the existing verified source data, without
requesting a missing file from database maintainers. The v4.3 review revision
keeps that scope: the AADR input and historical AmtDB v1.009 audit are retained,
with no adoption of AmtDB v1.010. This revision adds statistical code fixes and
analyses of the same frozen input.

| Component | Evidence and status |
|---|---|
| AADR input | Independently rebuilt from exact AADR v66.p1; the 489-row file and SHA-256 match the included input. The source-fixture regression remains available. |
| Historical v4.1 reproduction | The recorded September run reproduced 20 main and 12 extension CSVs byte for byte. Evidence remains in `validation/reproduction_v4_1.json`. |
| Holm and rejection-loop corrections | Shared Holm retains NaNs, labels and the declared family size. All 12 existing correction families retain their finite results. Three complete-period rejection loops have preflight checks and explicit proposal limits. |
| Revised-profile sensitivities | Completed: 68 model rows from baseline, direct-date and all 15 publication exclusions, at ≥2 and ≥3, plus 16 publication-identifiability diagnostics. Profiles are rebuilt after subject-level filtering. |
| Revised-model calibration | Completed: four observed designs × four conditional null generators × 1,000 datasets, with 999 inner resamples. All 16,000 replicate records, summaries, plan, hashes and Figure S2 are retained. |
| Current v4.3 unit validation | Passed 66 discovered tests with the verified AADR fixture and no skips, plus seven dedicated calibration tests: 73 tests in total. |
| Current v4.3 end-to-end reproduction | Passed on 14 September 2026 in 1,323.442 seconds: all 32 legacy CSVs are byte-identical after execution with the corrected code. Main, global-sensitivity and extension manifests come from this actual run. |
| Historical Figure S1 | Retained calibration of the old all-profile models only. It is not evidence for the ≥2 primary or ≥3 sensitivity models. |
| Historical AmtDB audit / Figure 6 | The exact original metadata CSV is missing. Its audit, coverage table and Figure 6 remain inherited; they were not freshly reconstructed. |

The analysed interval has 489 individuals from 136 sites, with 438 mtDNA and
229 Y calls. AmtDB and aYChr records are excluded from primary AADR inference.
The September ≥2 categorical model gave Holm P values of 0.2224 for mtDNA and
0.0140 for Y. The subset analyses and conditional calibration qualified those estimates:
direct-date-only Holm P is 0.1218 for both markers, and Y ≥3 has excess rejection
in the two HC2 multiplier scenarios. The analyses do not establish faster
Y-chromosome turnover. See [PRIMARY_RESULTS.md](PRIMARY_RESULTS.md).

The default `derived` and `aadr` routes compare the 32 legacy CSVs. Use
`--include-review-revision` to regenerate and compare the six new sensitivity
and calibration CSVs as well. The `aadr` route additionally reconstructs the
analytical input from the exact annotation. Neither route claims a fresh
three-source database audit. Commands and inherited metadata are documented
in [REPRODUCTION.md](REPRODUCTION.md).

The September validation consisted of the completed default 32-CSV run
and separate recorded executions of the new sensitivity and calibration
analyses. It is not described as a completed single-command 38-CSV run.
The [v4.3 validation report](analysis_extensions/review_revision_v4_3/validation/validation_report.json)
records each legacy file comparison, all 73 tests, new-analysis scope and
fresh-manifest provenance. All aggregate, extension and review-output gates
passed. Sixteen saved calibration datasets were additionally replayed with
independent literal-matrix calculations.

Recovery of the historical AmtDB CSV remains an optional extension of the
reproducibility scope. Its raw-source route requires the registered SHA-256
and stops if the file is absent or different. A live export cannot be relabelled
as v1.009.

The work remains a pre-submission candidate. Author metadata, coauthor approval,
archaeological interpretation and final licensing review are outstanding.
No merge, release tag or archival DOI is asserted by this status document.
