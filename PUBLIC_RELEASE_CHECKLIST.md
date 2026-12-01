# Public release checklist

For the current analytical scope see the [repository overview](README.md) and
[reproduction instructions](REVIEW_REANALYSIS.md). The dated notes below
describe the September runs.

Revision note — 14 September 2026: code, revised calibration, threshold-matched
sensitivities, Figures S2/S3 and updated interpretation are included in v4.3.
All 32 original statistical CSVs remain byte-identical after the complete rerun;
73 tests passed with no skips. See `AS_IS_STATUS.md` and the revision validation
report. The dated v4.1 record below remains historical.


Scope clarification — 11 September 2026: the existing primary AADR analysis
and statistical extensions have been verified, including independent recovery
of the frozen 489-row input, 32 byte-identical CSV comparisons and 39 local
tests with the AADR fixture. Both regenerated Figure 5 PNGs and the v4
provenance are already public. The AmtDB cross-database audit is retained as
historical inherited output. No newer AmtDB version or fresh complete
three-source run is claimed. Author contact is not a condition of completing
this reproducibility package. See `AS_IS_STATUS.md` for the scope record.

- Confirm article author order, affiliations, corresponding author and ORCIDs.
- Confirm CRediT contributions, funding, acknowledgements and competing
  interests.
- Obtain archaeology-specialist review of period and cultural interpretations.
- Confirm package-specific Poseidon reuse terms and immutable commit.
- Keep the verified AADR v66.p1 locator pinned: Dataverse version 14.0
  (version id 735358), datafile id 13994518, immutable API endpoint, size,
  MD5 and SHA-256 recorded in `data/SOURCES.tsv`.
- Keep the AmtDB coverage/crosswalk audit and Figure 6 labelled as historical
  inherited outputs, outside the verified fresh primary-analysis scope.
  Recovery of the exact AmtDB v1.009 snapshot is optional future work. Before
  claiming complete three-source reproduction, supply its hash-matching
  bytes or verified immutable archive and pass the full raw-route checks.
  Do not substitute a newer database version under the historical label.
- Keep Ulytau person-level preprint rows excluded unless reuse permission is
  documented.
- Check the schema and counts for the September coded input, the 489-person
  [regional AADR catalogue](analysis_extensions/source_lineages/results/source_lineages.csv)
  and the [22 published mtDNA calls](analysis_extensions/source_lineages/results/mt_publication_crosswalk.csv).
  The catalogue intentionally includes public source IDs, published localities
  and reported lineages. The crosswalk identifies the publication and source
  for each added call. Keep private or restricted rows outside the release.
- Confirm that the regional catalogue and sampling map use coordinates rounded
  to one decimal place. The September site-profile vectors retain their
  released `SITE####`/`STUDY###` keys.
- Preserve the recorded full primary/extension rerun evidence and compare
  release checksums against the actual candidate. Do not describe passing
  saved-output checks or CI as a new complete three-source run.
- Complete institutional Scopus/Web of Science exports and independent
  screening before claiming PRISMA systematic-review status.
- Add CITATION.cff and Zenodo metadata only after authorship approval.
- Create a versioned release, archive it in Zenodo and add the DOI to Data and
  Code Availability.
- Keep interpretations limited to published individuals and sites.
