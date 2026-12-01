"""Check source provenance against the release that actually produced an output."""
from functools import cache
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL_SUMS = ROOT / "validation/v4_3_original_SHA256SUMS.txt"
ORIGINAL_SUMS_SHA256 = "dc0106a077773ea98d98b5d8e81dd992be32b4edfef49bdf1ad4bac062c50da4"


@cache
def original_hashes() -> dict[str, str]:
    """Unmodified checksums from Git commit ad947f634c7c2bd02fe37474cac5927140cbfb1e."""
    payload = ORIGINAL_SUMS.read_bytes()
    if hashlib.sha256(payload).hexdigest() != ORIGINAL_SUMS_SHA256:
        raise ValueError("Original v4.3 checksum index has changed")
    records = (line.split("  ", 1) for line in payload.decode("utf-8").splitlines())
    return {path: digest for digest, path in records}


def original_manifest(manifest_path: Path) -> bool:
    index = original_hashes()
    digest = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    return any(value == digest and Path(name).name == manifest_path.name
               for name, value in index.items())


def source_hash(script: Path, manifest_path: Path, root: Path = ROOT) -> str:
    """Historical manifests attest pinned source; new manifests attest current source.

    The historical exception requires the complete manifest's bytes to match
    the independently pinned index. All ordinary source/output files remain
    subject to integrity checks in the current release's SHA256SUMS.
    """
    if original_manifest(manifest_path):
        return original_hashes()[script.resolve().relative_to(root.resolve()).as_posix()]
    return hashlib.sha256(script.read_bytes()).hexdigest()
