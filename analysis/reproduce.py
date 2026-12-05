"""Shared comparison and output checks for the paper analyses."""
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PUBLIC_INPUT = ROOT / "data/derived/central_asia_analysis_input_v1.csv"
FROZEN_INPUT_SHA256 = "692a69cf38cc736f96ea5aa6b3b15024a9a49d50c03ae3e1470a8dc475504cc3"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_analytical_input(path: Path) -> str:
    observed = sha256(path)
    if observed != FROZEN_INPUT_SHA256:
        raise ValueError("Analytical input SHA-256 differs from the original coded input")
    return observed


def reserve_output(output: Path, repo_root: Path = ROOT) -> None:
    output = output.resolve()
    if output.is_relative_to(repo_root.resolve()):
        raise ValueError("Use an output directory outside the repository; generated "
                         "source rows and results must not replace release files.")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"Output must be absent or empty: {output}")
    output.mkdir(parents=True, exist_ok=True)


def read_comparison_table(path: Path):
    """Keep empty fields and reject rows that do not fit the original header."""
    import pandas as pd
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, None)
        if not header or "" in header or len(header) != len(set(header)):
            raise ValueError(f"{path.name}: missing or duplicate column names")
        records = []
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"{path.name} line {reader.line_num}: "
                                 f"expected {len(header)} fields, found {len(row)}")
            records.append(row)
    return pd.DataFrame(records, columns=header, dtype=str)


def compare_csv(expected: Path, observed: Path, *, rtol: float = 1e-9,
                atol: float = 1e-12, corrections=None) -> dict:
    """Compare every row/column; tolerate only floating-point roundoff."""
    import numpy as np
    import pandas as pd
    if not observed.is_file():
        return {"file": expected.name, "status": "missing"}
    try:
        left = read_comparison_table(expected)
        right = read_comparison_table(observed)
    except (csv.Error, ValueError) as error:
        return {"file": expected.name, "status": "schema_mismatch", "detail": str(error)}
    if left.shape != right.shape or list(left) != list(right):
        return {"file": expected.name, "status": "schema_mismatch",
                "expected_shape": list(left.shape), "observed_shape": list(right.shape)}
    applied = []
    if corrections is not None:
        for row in corrections.itertuples(index=False):
            selection = left["marker"].eq(row.marker)
            if row.analysis:
                selection &= left["analysis"].eq(row.analysis)
            original = left.loc[selection, row.column]
            if len(original) != 1 or not np.isclose(float(original.iloc[0]), float(row.archived),
                                                    rtol=0, atol=5e-15):
                raise ValueError(f"Historical comparison cell does not match {row}")
            left.loc[selection, row.column] = str(row.corrected)
            applied.append({"marker": row.marker, "analysis": row.analysis, "column": row.column,
                            "archived": float(row.archived), "corrected": float(row.corrected)})
    differences = []
    max_error = 0.0
    for name in left:
        a, b = left[name], right[name]
        # Integer identifiers/seeds must remain exact. Converting uint64 seeds
        # to float first can conceal a changed low bit above 2**53.
        if a.ne("").any() and a[a.ne("")].str.fullmatch(r"[+-]?\d+").all():
            # Reject changed large integers even when a column also contains
            # missing cells. Never narrow an exact integer/seed to float64.
            exact_integer = b[b.ne("")].str.fullmatch(r"[+-]?\d+").all()
            if (not exact_integer or not a.eq("").equals(b.eq(""))
                    or [int(v) for v in a[a.ne("")]] != [int(v) for v in b[b.ne("")]]):
                differences.append(name)
            continue
        try:
            av = pd.to_numeric(a.mask(a.eq(""), float("nan")), errors="raise").to_numpy(float)
            bv = pd.to_numeric(b.mask(b.eq(""), float("nan")), errors="raise").to_numpy(float)
        except (ValueError, TypeError):
            if not a.equals(b):
                differences.append(name)
            continue
        finite = np.isfinite(av) & np.isfinite(bv)
        if finite.any():
            max_error = max(max_error, float(np.max(np.abs(av[finite] - bv[finite]))))
        if not np.isclose(av, bv, rtol=rtol, atol=atol, equal_nan=True).all():
            differences.append(name)
    return {"file": expected.name, "status": "match" if not differences else "different",
            "rows": len(left), "different_columns": differences,
            "maximum_absolute_numeric_difference": max_error,
            "byte_identical": sha256(expected) == sha256(observed),
            "documented_reference_changes": applied}


