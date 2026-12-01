# Reproducing the lineage and sampling analyses

The review revision uses the same 489 AADR individuals selected for the September analysis. Two independent reconstructions of the [source-labelled table](analysis_extensions/source_lineages/results/source_lineages.csv) agreed byte for byte. One started directly from the verified Dataverse annotation, the other used the archived regional catalogue and rechecked every marker against the same annotation. The original 489-row coded input was also rebuilt from the annotation and matched its archived SHA-256.

## Run the new analyses

Install Python 3.12 with the repository requirements and R 4.6.1. The trajectory and figure scripts use base R. Run from the repository root. Choose an output directory that does not yet exist.

```sh
python -m pip install -r requirements.txt
python analysis/reproduce_lineage_review.py --output ../lineage-review-run
```

The runner constructs the specification grid, paired power simulations, lineage frequencies, time and paired-marker models, publication-call sensitivity, turnover reference distributions, site structure, diversity standardization and neutral continuity sensitivity. It writes a log for each step and compares the regenerated CSVs against the checked-in references. The R version in the provenance table is recorded for the current run. `--rscript` accepts the full path to Rscript when it is outside PATH. The static figure is drawn from the regenerated trajectory tables.

| Analysis | Data and definition |
|---|---|
| [Source-level clades and publications](analysis_extensions/source_lineages/README.md) | Raw marker labels, alternative genetic representations, source ID and QC checks. |
| [Omnibus, trend and power](results/review-reanalysis/specifications/README.md) | Original broad categories and equal site–period weights. The grid reports thresholds 1, 2 and 3, with separate categorical, linear and spline tests. Simulated threshold comparisons use the same synthetic individuals at both thresholds. |
| [Lineage trajectories and pairing](analysis_extensions/review_trajectories/README.md) | Individual-level calls. Region, marker set, ambiguous assignments, number of sites, study coverage, dating and weighting are specified for each analysis. |
| [Turnover, diversity, local structure and neutral model](results/review-reanalysis/turnover/README.md) | The original broad categories preserve comparability with the published TV estimates. Seven adjacent transitions are tested per marker. Each drift scenario specifies effective size, prior and sampling support. |
| [Additional data](analysis_extensions/source_lineages/results/supplement_audit.csv) | 69 candidate people without an exact AADR ID have row-level checks, four additional cases have aggregate evidence only. Of the 69, 65 have the required period and at least one called marker. Alternative identifiers, site eligibility and cohort overlap still affect admission. |

The [22 supplemental mtDNA measurements](analysis_extensions/source_lineages/results/mt_publication_crosswalk.csv) refer to people already in AADR. Publication/QC scenarios yield 447, 459 or 460 mtDNA calls among the same 489 people. For Berel the source is the authors’ Poseidon deposit. For Boz-Barmak the final article's Table 2 supplies the calls, including a low-coverage case separately flagged in the file.

A separate [Koken sensitivity](analysis_extensions/source_lineages/results/koken_site_sensitivity.csv) adds up to 19 Bronze Age people as one additional site. Midpoint dating places all 19 in B3; requiring the entire reported interval to fall inside B3 admits six mtDNA calls and no Y calls. The full table and source checks explain why adding every literature record without resolving aliases would change the population under study.

## Rebuild source identifiers and full calls

The immutable upstream file is Harvard Dataverse datafile 13994518, 13,450,350 bytes, SHA-256 `98eec5d897a6feedd274c91b476c4d416e60d12d171409018925522679ba316c`. From a fresh directory:

```sh
python analysis/fetch_sources.py --resource aadr --output-root ../review-sources
python analysis_extensions/source_lineages/build.py --aadr ../review-sources/data/raw/aadr_v66p1/v66.p1_2M.aadr.PUB.anno --out ../review-rebuilt-source
```

The expected source-labelled table SHA-256 is `94772d104693f926e217e57711ccbf20528d1aa1682f0397678af91d9e4b2ec5`. The project includes all 15 contributing study labels. Nine mtDNA calls came from an alternative genetic representation of the same individual. See the [manifest](analysis_extensions/source_lineages/results/source_manifest.json) for the checksummed source and derived inputs.

## Reproduce the September models

```sh
python analysis/reproduce.py --mode derived --include-review-revision --output ../historical-models-run
```

The [portable comparison record](validation/portable_reference_changes.csv) lists the historical cells affected by floating-point ties. It records the legacy value and the numerical correction for each affected cell. Integrity checks continue to verify original byte hashes for frozen source files. Regenerated numeric tables are compared by row, schema, exact discrete fields and numerical tolerance. The [Windows numerical validation](validation/portable_review_numeric_windows.json) covers all six September revision CSVs, including 16,000 simulated datasets. September's dated reports document the earlier implementation. The separate three-database audit still lacks its original AmtDB v1.009 export.
