"""Build a local analysis copy from the published AADR catalogue snapshot."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from build import ANALYSIS_SHA, SNAPSHOT_SHA, location_fields, read_rows, y_levels


ROOT = Path(__file__).resolve().parents[2]
TABLE = Path("analysis_extensions/source_lineages/results/source_lineages.csv")


def corrected_catalogue(snapshot):
    """Return the exact input shared by the AADR rebuild and the analysis runners."""
    data = snapshot.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest == ANALYSIS_SHA:
        return data
    if digest != SNAPSHOT_SHA:
        raise ValueError(f"Unrecognized catalogue checksum: {snapshot}")
    rows = read_rows(data)
    columns = list(rows[0])
    after_lon = columns.index("longitude_0_1deg") + 1
    columns[after_lon:after_lon] = [
        "aadr_latitude_0_1deg", "aadr_longitude_0_1deg", "coordinate_status", "locality_note"
    ]
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, columns, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        row.update(location_fields(row["individual_id"], row["site_key"],
                                   row["latitude_0_1deg"], row["longitude_0_1deg"]))
        row["y_macro"], row["y_subclade"], row["y_prefix"], row["y_explicit_unresolved"] = y_levels(
            row["y_reported"], row["y_manual_reported"] or row["y_isogg_reported"]
        )
        writer.writerow(row)
    analytical = buf.getvalue().encode("utf-8")
    if hashlib.sha256(analytical).hexdigest() != ANALYSIS_SHA:
        raise ValueError("Analysis catalogue differs from the independent AADR rebuild")
    return analytical


def make_workspace(repo, target):
    """Copy the files in the release inventory, substituting the local analytical input."""
    if target.exists() or target.resolve().is_relative_to(repo):
        raise ValueError("Choose a new directory outside the repository")
    analytical = corrected_catalogue(repo / TABLE)
    # Use the same file selection as the repository integrity check. This also
    # lets a new script run locally before the next set of checksums is written.
    sys.path.insert(0, str(repo / "analysis"))
    from generate_checksums import release_files
    manifest = repo / "SHA256SUMS.txt"
    target.mkdir(parents=True)
    for source in release_files(repo, manifest):
        if source.name.endswith("_private.csv") or source.suffix.lower() not in {".csv", ".tsv", ".py", ".r", ".json", ".txt", ".rproj", ".md", ".sha256"}:
            continue
        destination = target / source.relative_to(repo)
        destination.parent.mkdir(parents=True, exist_ok=True)
        if source == repo / TABLE:
            destination.write_bytes(analytical)
        else:
            shutil.copyfile(source, destination)
    if manifest.exists():
        shutil.copyfile(manifest, target / manifest.name)


def run_analysis(main, entry, repo=ROOT):
    """Run a CLI against the analytical input while leaving the published file intact."""
    args = []
    for argument in sys.argv[1:]:
        flag, separator, value = argument.partition("=")
        if separator and flag in {"--output", "--out", "--repo"}:
            args.extend([flag, value])
        else:
            args.append(argument)
    if "-h" in args or "--help" in args:
        return main()
    if hashlib.sha256((repo / TABLE).read_bytes()).hexdigest() == ANALYSIS_SHA:
        return main()
    output_parent = None
    for index, option in enumerate(args[:-1]):
        if option in ("--output", "--out"):
            output = Path(args[index + 1]).resolve()
            if output.is_relative_to(repo):
                raise SystemExit(f"{option} must point outside the checkout")
            if option == "--out" and output.is_dir():
                output_parent = output
            else:
                output_parent = output.parent
    if output_parent is None:
        return main()  # The CLI reports missing required paths.
    output_parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="adna_", dir=output_parent) as directory:
        workspace = Path(directory) / "r"
        make_workspace(repo, workspace)
        if "--repo" in args and args.index("--repo") + 1 < len(args):
            index = args.index("--repo") + 1
            if Path(args[index]).resolve() != repo:
                raise SystemExit("--repo must identify the checkout containing this script")
            args[index] = str(workspace)
        script = workspace / Path(entry).resolve().relative_to(repo)
        result = subprocess.run([sys.executable, "-B", script, *args], check=False)
    raise SystemExit(result.returncode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True,
                        help="New directory outside the checkout, for standalone scripts and RStudio")
    destination = parser.parse_args().workspace.resolve()
    make_workspace(ROOT, destination)
    print(f"Analysis workspace: {destination}")
