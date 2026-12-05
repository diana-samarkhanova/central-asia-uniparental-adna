#!/usr/bin/env python3
"""Check catalogue counts, protected inputs and public file types."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path, PurePosixPath

# The verifier must not create a cache file that its own release policy rejects.
sys.dont_write_bytecode = True
from catalogue_counts import EXPECTED

from generate_checksums import (
    CACHE_DIRECTORY_NAMES,
    CACHE_FILE_NAMES,
    CACHE_SUFFIXES,
    DEFAULT_CHECKSUM_NAME,
    release_files, reference_files,
    sha256,
)


FORBIDDEN_GRANULAR_TABLES = (
    "aadr_central_asia_unique_individual_catalogue.csv",
    "aadr_deduplication_audit.csv",
    "aadr_primary_analysis_catalogue.csv",
    "cross_database_exact_id_audit.csv",
    "extended_legacy_mtdna_not_in_aadr.csv",
    "site_profiles_mtdna.csv",
    "site_profiles_y.csv",
    "cluster_model_residual_diagnostics.csv",
    "dispersion_profiles_mtdna.csv",
    "dispersion_profiles_y.csv",
)
INDIVIDUAL_LEVEL_HEADER_FIELDS = frozenset(
    {
        "individual_id",
        "genetic_id",
        "persistent_genetic_id",
        "source_id",
        "aadr_individual_ids",
        "mt_call",
        "y_call",
        "mt_hg",
        "mt_haplogroup",
        "y_haplogroup",
    }
)
PUBLIC_INPUT = Path("data/derived/central_asia_analysis_input_v1.csv")
LINEAGE_DIRECTORY = Path("analysis_extensions/source_lineages/results")
SOURCE_TABLE = LINEAGE_DIRECTORY / "source_lineages.csv"
SUPPLEMENT_TABLE = LINEAGE_DIRECTORY / "mt_publication_crosswalk.csv"
SOURCE_COLUMNS = (
    "project_record_id individual_id genetic_id mt_call_genetic_id y_call_genetic_id "
    "country site_key locality study_key publication publication_doi group_id analysis_bin "
    "molecular_sex direct_date date_bp date_sd_bp date_display latitude_0_1deg "
    "longitude_0_1deg "
    "strict_qc kin_representative_mt kin_representative_y population_outlier "
    "mt_reported mt_macro mt_subclade mt_clade_name y_reported y_terminal_reported "
    "y_isogg_reported y_manual_reported y_macro y_subclade y_prefix y_explicit_unresolved "
    "y_placement_status"
).split()
SUPPLEMENT_COLUMNS = (
    "project_record_id individual_id publication_key mt_aadr_reported mt_publication_reported "
    "mt_macro source_locator source_doi verification_status primary_sensitivity_eligible qc_note"
).split()
PUBLIC_INPUT_COLUMNS = (
    "project_record_id",
    "country",
    "site_key",
    "analysis_bin",
    "study_key",
    "molecular_sex",
    "mt_category",
    "y_category",
    "y_prefix_category",
    "mt_called",
    "y_called",
    "strict_qc",
    "population_outlier",
    "direct_date",
    "date_bp",
    "date_sd_bp",
    "kin_representative_mt",
    "kin_representative_y",
    "latitude_0_1deg",
    "longitude_0_1deg",
)
RESTRICTED_IDENTIFIERS = tuple(f"CKZ{index:03d}" for index in range(1, 5))

FORBIDDEN_DOCUMENT_SUFFIXES = {
    ".doc",
    ".docx",
    ".odt",
    ".pdf",
    ".ppt",
    ".pptx",
    ".rtf",
    ".xls",
    ".xlsx",
}
FORBIDDEN_ARCHIVE_SUFFIXES = {
    ".7z",
    ".bz2",
    ".gz",
    ".rar",
    ".tar",
    ".tgz",
    ".xz",
    ".zip",
}
FORBIDDEN_RAW_SUFFIXES = {
    ".anno",
    ".bai",
    ".bam",
    ".bcf",
    ".cram",
    ".crai",
    ".fa",
    ".fasta",
    ".fastq",
    ".fq",
    ".geno",
    ".sam",
    ".vcf",
}
FORBIDDEN_TEMP_SUFFIXES = {".bak", ".orig", ".swp", ".tmp"}
FORBIDDEN_RAW_FILENAMES = {
    "v66.p1_2M.aadr.PUB.anno",
    "amtdb_v1.009_metadata.csv",
    "a-YChr-DB_V5.xlsx",
}
CHECKSUM_LINE = re.compile(r"^([0-9a-fA-F]{64}) ([ *])(.+)$")
LOCAL_PATHS = (
    re.compile(r"(?i)[a-z]:[\\/](?:users|documents and settings)[\\/][^\\/\s]+[\\/]"),
    re.compile(r"/(?:home|Users|root|private/var/folders)/[^/\s]+/"),
    re.compile(r"/(?:tmp|var/tmp)/[0-9a-f]{12,}[-_/]", re.I),
    re.compile(r"sand[b]ox:/"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Verify checksums, provenance, counts and release sanitization."
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Repository root (default: parent of the analysis directory).",
    )
    parser.add_argument(
        "--checksums",
        type=Path,
        default=Path(DEFAULT_CHECKSUM_NAME),
        help="Checksum manifest, relative to --root unless absolute.",
    )
    return parser.parse_args()


def resolve_inside(root: Path, value: Path, label: str) -> Path:
    path = value if value.is_absolute() else root / value
    path = path.resolve()
    try:
        path.relative_to(root)
    except ValueError as error:
        raise ValueError(f"{label} must be inside the repository root: {path}") from error
    return path


def verify_checksums(root: Path, checksum_path: Path, failures: list[str]) -> int:
    if not checksum_path.is_file():
        failures.append(f"missing checksum manifest: {checksum_path.relative_to(root)}")
        return 0

    declared: dict[str, str] = {}
    for line_number, line in enumerate(
        checksum_path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        match = CHECKSUM_LINE.fullmatch(line)
        if not match:
            failures.append(
                f"invalid SHA256SUMS line {line_number}; expected '<hash>  <path>'"
            )
            continue
        digest, _, name = match.groups()
        relative = PurePosixPath(name)
        if relative.is_absolute() or ".." in relative.parts or name.startswith("./"):
            failures.append(f"unsafe SHA256SUMS path on line {line_number}: {name!r}")
            continue
        canonical_name = relative.as_posix()
        if canonical_name in declared:
            failures.append(f"duplicate SHA256SUMS entry: {canonical_name}")
            continue
        declared[canonical_name] = digest.lower()

    try:
        current_files = reference_files(root, checksum_path)
    except ValueError as error:
        failures.append(str(error))
        return len(declared)
    current = {
        path.relative_to(root).as_posix(): path for path in current_files
    }
    for name in sorted(set(current) - set(declared)):
        failures.append(f"file missing from SHA256SUMS: {name}")
    for name in sorted(set(declared) - set(current)):
        failures.append(f"SHA256SUMS lists a missing or excluded file: {name}")
    for name in sorted(set(current) & set(declared)):
        observed = sha256(current[name])
        if observed != declared[name]:
            failures.append(
                f"checksum mismatch: {name} (expected {declared[name]}, observed {observed})"
            )
    return len(declared)


def verify_forbidden_files(root: Path, failures: list[str]) -> None:
    for path in root.rglob("*"):
        try:
            relative = path.relative_to(root)
        except ValueError:
            continue
        if ".git" in relative.parts:
            continue
        relative_name = relative.as_posix()
        if path.is_symlink():
            failures.append(f"symlink is not allowed in the release: {relative_name}")
            continue
        if any(part in CACHE_DIRECTORY_NAMES for part in relative.parts):
            continue
        if not path.is_file():
            continue
        suffix = path.suffix.lower()
        if path.name in FORBIDDEN_GRANULAR_TABLES or path.name.endswith("_private.csv"):
            failures.append(f"granular table is forbidden in GitHub release: {relative_name}")
        if path.name in CACHE_FILE_NAMES or suffix in CACHE_SUFFIXES:
            continue
        if "raw" in {part.lower() for part in relative.parts[:-1]}:
            failures.append(f"raw-data directory contains a file: {relative_name}")
        if path.name in FORBIDDEN_RAW_FILENAMES or suffix in FORBIDDEN_RAW_SUFFIXES:
            failures.append(f"raw scientific data file is present: {relative_name}")
        if suffix in FORBIDDEN_DOCUMENT_SUFFIXES:
            failures.append(f"rendered/office document is present: {relative_name}")
        if suffix in FORBIDDEN_ARCHIVE_SUFFIXES:
            failures.append(f"archive is present: {relative_name}")
        if suffix in FORBIDDEN_TEMP_SUFFIXES or path.name.endswith("~"):
            failures.append(f"temporary/backup file is present: {relative_name}")


def verify_sensitive_content(
    root: Path, checksum_path: Path, failures: list[str]
) -> None:
    try:
        files = release_files(root, checksum_path)
    except ValueError:
        return
    restricted = {
        identifier: identifier.encode("ascii")
        for identifier in RESTRICTED_IDENTIFIERS
    }
    for path in files:
        payload = path.read_bytes()
        relative = path.relative_to(root).as_posix()
        for identifier, encoded in restricted.items():
            if encoded in payload:
                failures.append(
                    f"restricted person identifier {identifier} is present in {relative}"
                )
        text = payload.decode("utf-8", errors="ignore")
        for pattern in LOCAL_PATHS:
            match = pattern.search(text)
            if match:
                failures.append(
                    f"local filesystem path is present in {relative}: "
                    f"{match.group(0)!r}"
                )


def verify_aggregate_csv_headers(root: Path, failures: list[str]) -> None:
    """Permit source identifiers in the two documented regional tables only."""
    for path in root.rglob("*.csv"):
        if ".git" in path.parts:
            continue
        try:
            with path.open("r", encoding="utf-8-sig", newline="") as stream:
                header = next(csv.reader(stream), [])
        except (OSError, csv.Error, UnicodeError) as error:
            failures.append(f"cannot inspect CSV header {path}: {error}")
            continue
        relative = path.relative_to(root)
        if relative in (SOURCE_TABLE, SUPPLEMENT_TABLE):
            expected = SOURCE_COLUMNS if relative == SOURCE_TABLE else SUPPLEMENT_COLUMNS
            if header != expected:
                failures.append(f"unexpected published source columns in {relative.as_posix()}")
            continue
        prohibited = sorted(INDIVIDUAL_LEVEL_HEADER_FIELDS.intersection(header))
        if prohibited:
            failures.append(
                "individual-level CSV header field(s) "
                f"{prohibited} in {path.relative_to(root).as_posix()}"
            )


def verify_public_analysis_input(root: Path, failures: list[str]) -> None:
    """Check the coded input against the AADR catalogue totals."""
    path = root / PUBLIC_INPUT
    rows = read_catalogue_without_coordinates(path, failures)
    if not rows:
        return
    observed_columns = tuple(rows[0])
    if observed_columns != PUBLIC_INPUT_COLUMNS:
        failures.append(
            "public analytical-input schema mismatch: "
            f"{observed_columns!r}"
        )
        return
    if len(rows) != EXPECTED["n_individuals"]:
        failures.append(
            f"public analytical input has {len(rows)} rows, expected {EXPECTED['n_individuals']}"
        )
    record_ids = [row["project_record_id"] for row in rows]
    if len(set(record_ids)) != len(record_ids) or any(
        re.fullmatch(r"CAU[0-9]{6}", value) is None for value in record_ids
    ):
        failures.append("project_record_id values are not unique CAU###### codes")
    if any(
        re.fullmatch(r"SITE[0-9]{4}", row["site_key"]) is None for row in rows
    ):
        failures.append("site_key values are not project SITE#### codes")
    if any(
        re.fullmatch(r"STUDY[0-9]{3}", row["study_key"]) is None for row in rows
    ):
        failures.append("study_key values are not project STUDY### codes")
    sites = {(row["country"], row["site_key"]) for row in rows}
    if len(sites) != EXPECTED["n_sites"]:
        failures.append(f"public analytical input has {len(sites)} sites, expected {EXPECTED['n_sites']}")
    if {row["molecular_sex"] for row in rows} - {"M", "F", "U"}:
        failures.append("public analytical input has an unexpected molecular-sex code")
    boolean_fields = (
        "mt_called",
        "y_called",
        "strict_qc",
        "population_outlier",
        "direct_date",
        "kin_representative_mt",
        "kin_representative_y",
    )
    if any(
        row[field].lower() not in {"true", "false"}
        for row in rows
        for field in boolean_fields
    ):
        failures.append("public analytical input contains a non-Boolean flag")
    mt_calls = sum(row["mt_called"].lower() == "true" for row in rows)
    y_calls = sum(row["y_called"].lower() == "true" for row in rows)
    if mt_calls != EXPECTED["mt_called"] or y_calls != EXPECTED["y_called"]:
        failures.append(
            f"public analytical input has {mt_calls}/{y_calls} mtDNA/Y calls, "
            f"expected {EXPECTED['mt_called']}/{EXPECTED['y_called']}"
        )
    if any(
        row["y_called"].lower() == "true" and row["molecular_sex"] != "M"
        for row in rows
    ):
        failures.append("a released Y call is assigned to a non-M row")
    if any(
        (row["latitude_0_1deg"] == "")
        != (row["longitude_0_1deg"] == "")
        for row in rows
    ):
        failures.append(
            "public analytical input has an unpaired missing coordinate"
        )
    for coordinate in ("latitude_0_1deg", "longitude_0_1deg"):
        for row in rows:
            if row[coordinate] == "":
                continue
            try:
                value = float(row[coordinate])
            except ValueError:
                failures.append(f"non-numeric {coordinate} in public analytical input")
                break
            if not math.isclose(value, round(value, 1), abs_tol=1e-12):
                failures.append(
                    f"{coordinate} is not rounded to 0.1 degree in public analytical input"
                )
                break


def verify_lineage_catalogues(root: Path, failures: list[str]) -> None:
    from hashlib import sha256 as sha256_bytes
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis_extensions/source_lineages"))
    from build import ANALYSIS_SHA, SNAPSHOT_SHA, read_rows
    from runtime import corrected_catalogue

    try:
        source = root / SOURCE_TABLE
        manifest = json.loads((source.parent / "source_manifest.json").read_text("utf-8"))
        if sha256_bytes(source.read_bytes()).hexdigest() != manifest["published_snapshot_sha256"] or (
                manifest["published_snapshot_sha256"] != SNAPSHOT_SHA):
            raise ValueError("published source snapshot checksum mismatch")
        current = corrected_catalogue(source)
        if sha256_bytes(current).hexdigest() != manifest["analysis_catalogue_sha256"] or (
                manifest["analysis_catalogue_sha256"] != ANALYSIS_SHA):
            raise ValueError("derived analysis catalogue checksum mismatch")
        rows = read_rows(current)
        counts = {
            "n_individuals": len(rows),
            "mt_called": sum(bool(r["mt_reported"]) for r in rows),
            "y_called": sum(bool(r["y_reported"]) for r in rows),
            "explicit_basal_y": sum(r["y_explicit_unresolved"] == "True" for r in rows),
            "spatial_people": sum(bool(r["latitude_0_1deg"] and r["longitude_0_1deg"]) for r in rows),
            "conflicting_locality": sum(r["coordinate_status"] == "conflicting_locality" for r in rows),
            "approximate_site_coordinates": sum(r["coordinate_status"] == "approximate_from_locality"
                                                for r in rows),
        }
        if any(manifest[k] != v for k, v in counts.items()):
            raise ValueError("analysis catalogue counts disagree with its manifest")
    except (OSError, KeyError, ValueError, csv.Error) as error:
        failures.append(f"source catalogue verification failed: {error}")


def read_catalogue_without_coordinates(
    path: Path, failures: list[str]
) -> list[dict[str, str]]:
    if not path.is_file():
        failures.append(f"missing CSV file: {path}")
        return []
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))
    except (OSError, csv.Error, UnicodeError) as error:
        failures.append(f"cannot read CSV file {path}: {error}")
        return []


def main() -> None:
    args = parse_args()
    root = args.root.resolve()
    if not root.is_dir():
        raise SystemExit(f"Repository root does not exist: {root}")
    try:
        checksum_path = resolve_inside(root, args.checksums, "checksum manifest")
    except ValueError as error:
        raise SystemExit(str(error)) from error

    failures: list[str] = []
    checksum_entries = verify_checksums(root, checksum_path, failures)
    verify_forbidden_files(root, failures)
    verify_sensitive_content(root, checksum_path, failures)
    verify_aggregate_csv_headers(root, failures)
    verify_lineage_catalogues(root, failures)
    verify_public_analysis_input(root, failures)

    if failures:
        unique_failures = list(dict.fromkeys(failures))
        print(
            f"Release verification failed with {len(unique_failures)} issue(s):",
            file=sys.stderr,
        )
        for failure in unique_failures:
            print(f"- {failure}", file=sys.stderr)
        raise SystemExit(1)
    print(f"Checked {checksum_entries} data files and the regional catalogue.")


if __name__ == "__main__":
    main()
