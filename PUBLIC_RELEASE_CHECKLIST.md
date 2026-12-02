# Preparing a software release

The public code is on `main`. As of 2 December 2026, the repository has no tagged GitHub release or Zenodo DOI. The software release can be cited separately from the manuscript.

## Before tagging

- Run the [reproduction checks](REPRODUCTION.md) for the candidate commit. Inspect the table comparisons and the checks in the [CI workflow](.github/workflows/integrity.yml).
- Regenerate `SHA256SUMS.txt` after any file changes, then verify the exact files to be tagged.

```sh
python -B analysis/generate_checksums.py
python -B analysis/verify_release.py
```

- Check that the [AADR catalogue](analysis_extensions/source_lineages/results/source_lineages.csv) uses the published identifiers and coordinates rounded to 0.1 degrees. The [publication crosswalk](analysis_extensions/source_lineages/results/mt_publication_crosswalk.csv) gives the sources for the 22 restored mtDNA calls.
- Review the [license map](LICENSES/README.md), [source notices](THIRD_PARTY_NOTICES.md) and [Zenodo software metadata](.zenodo.json). Verify the version and reuse terms for any third-party files included in the archive. The Ulytau analysis distributes aggregate counts. Its specimen-level records stay with the source supplement.
- Describe the input versions and results covered by this release. The September AmtDB audit and Figure 6 require the original v1.009 export for independent reconstruction. The [source registry](data/SOURCES.tsv) gives the expected checksum.

## Archiving and citation

Publish a GitHub release for the reviewed commit with a version tag and release notes. Check that Zenodo archived the intended tag and that the software title, creators and license are correct. Record the version-specific DOI in the repository and in the paper's data and code availability statement.

## Before submitting the paper

Confirm manuscript authorship, affiliations, contributions, funding and competing interests with the authors. Ask an archaeologist to check period labels and cultural attributions in their local contexts. If reporting a systematic literature review, complete the institutional database searches and independent screening, and document those methods in the paper.
