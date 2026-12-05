"""Select one AADR record per person and prepare the regional marker catalogue.

The historical file name is retained for scripts that import these functions.
Run extract_aadr_input.py for coded data or source_lineages/build.py to
reconstruct the source-labelled table.
"""

from __future__ import annotations

import hashlib
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


COUNTRIES = [
    "Kazakhstan",
    "Kyrgyzstan",
    "Tajikistan",
    "Turkmenistan",
    "Uzbekistan",
]

BIN_EDGES = np.array([-3500, -2500, -1800, -900, -200, 301, 651, 1001, 1501])
BIN_LABELS = [
    "B1 3500-2501 BCE",
    "B2 2500-1801 BCE",
    "B3 1800-901 BCE",
    "B4 900-201 BCE",
    "B5 200 BCE-300 CE",
    "B6 301-650 CE",
    "B7 651-1000 CE",
    "B8 1001-1500 CE",
]

CONTEXT_EDGES = np.array(
    [-100000, -4500, -3500, -2500, -1800, -900, -200, 301, 651, 1001, 1501, 100000]
)
CONTEXT_LABELS = [
    "Earlier than 4500 BCE",
    "B0 4500-3501 BCE",
    *BIN_LABELS,
    "After 1500 CE",
]

MISSING = {"", ".", "..", "na", "n/a", "nan", "none", "unknown", "?"}

EXPECTED_INPUT_SHA256 = {
    "aadr": "98eec5d897a6feedd274c91b476c4d416e60d12d171409018925522679ba316c",
    "amtdb": "531e8ee8fae181124f5a9b77b6fe8d677e64e35b815be2a3965020244fe31057",
    "aychr": "e297110a18cba73d4044e8a95c0fae98d7f48633ad6ccfae1cd364e460eb1b3c",
}

# Spelling aliases used to define the
# country-locality cluster.  The source spelling is retained separately in
# ``locality_raw`` so that normalization is transparent and reversible.
SITE_LOCALITY_ALIASES = {
    (
        "Kazakhstan",
        "Biestamak (Kostanay Region, Auliekol District)",
    ): "Bestamak (Kostanay Region, Auliekol District)",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def named_rng(seed: int, name: str) -> np.random.Generator:
    """Create a stable RNG stream that is independent of call order."""
    digest = hashlib.sha256(name.encode("utf-8")).digest()
    entropy = [seed]
    entropy.extend(
        int.from_bytes(digest[index : index + 4], "little")
        for index in range(0, 16, 4)
    )
    return np.random.default_rng(np.random.SeedSequence(entropy))


def apply_site_locality_aliases(df: pd.DataFrame) -> pd.DataFrame:
    """Apply documented site aliases while preserving source locality text."""
    if not {"country", "locality"}.issubset(df.columns):
        raise ValueError("Site normalization requires country and locality columns")
    result = df.copy()
    if "locality_raw" not in result.columns:
        locality_position = result.columns.get_loc("locality") + 1
        result.insert(
            locality_position,
            "locality_raw",
            result["locality"].astype(str),
        )
    for (country, source_locality), normalized_locality in (
        SITE_LOCALITY_ALIASES.items()
    ):
        mask = result["country"].eq(country) & result["locality"].eq(
            source_locality
        )
        result.loc[mask, "locality"] = normalized_locality
    return result


def frozen_catalogue_order(df: pd.DataFrame) -> pd.DataFrame:
    """Use the released country/date order before allocating random draws.

    The original extraction selected canonical rows in individual-ID order,
    then wrote the catalogue in country/date order.  All subsequent catalogue
    reruns used that written order.  The individual-ID tie-break preserves the
    original stable ordering for records with the same country and date.
    Broad-category pooling must still precede this reorder: tied category
    counts in the original definition used canonical individual-ID order.
    """
    required = {"country", "date_bp", "individual_id"}
    if not required.issubset(df.columns):
        raise ValueError(
            f"Frozen catalogue order requires columns: {sorted(required)}"
        )
    return df.sort_values(
        ["country", "date_bp", "individual_id"],
        ascending=[True, False, True],
        kind="stable",
    ).reset_index(drop=True)


def mask_coordinates(data: pd.DataFrame, digits: int = 1) -> pd.DataFrame:
    """Round public archaeological coordinates to documented coarse precision."""
    result = data.copy()
    for column in ("latitude", "longitude"):
        if column in result:
            result[column] = pd.to_numeric(
                result[column], errors="coerce"
            ).round(digits)
    return result


def valid_call(value: object) -> bool:
    # Marker calls are scalar catalogue fields.  Check scalar-ness before
    # ``pd.isna`` so an accidentally supplied Series/array cannot trigger the
    # ambiguous-truth-value error produced by ``if pd.isna(array)``.
    if not pd.api.types.is_scalar(value):
        return False
    if pd.isna(value):
        return False
    s = str(value).strip()
    low = s.lower()
    return low not in MISSING and not low.startswith("n/a")


def find_col(df: pd.DataFrame, prefix: str) -> str:
    cols = [c for c in df.columns if c.startswith(prefix)]
    if len(cols) != 1:
        raise ValueError(f"Expected one column beginning {prefix!r}; found {cols}")
    return cols[0]


_BASAL_Y_ROOTS = {"BT", "CT", "CF", "F", "GHIJK", "HIJK", "IJK", "IJ", "K", "K2", "K2B"}


def is_basal_y(call: str) -> bool:
    """Recognize an unresolved basal root with or without a defining SNP."""
    root = re.split(r"[-\s(]", call.strip().upper(), maxsplit=1)[0].rstrip("*~?")
    return root in _BASAL_Y_ROOTS


def population_outlier_labels(groups: pd.Series) -> pd.Series:
    """Match labelled outlier tokens, including numbered and assay-suffixed forms."""
    return groups.fillna("").astype(str).str.contains(
        r"(?:^|[-_.])o\d*(?=$|[-_.])|outlier", case=False, regex=True
    )


def major_haplogroup(call: object, marker: str) -> str:
    """Create a deliberately broad, non-geographic lineage label.

    The mapping is deliberately explicit for compound roots. In particular,
    mitochondrial HV is not a subclade of H, and basal compound Y calls such
    as CF or IJK must not be assigned to their first letter.
    """
    if not valid_call(call):
        return ""
    s = str(call).strip().upper()
    s = s.replace("HAPLOGROUP", "").strip()
    if marker == "mt":
        if s.startswith("HV"):
            return "HV"
    if marker == "Y" and is_basal_y(s):
        return "Basal/unresolved"
    m = re.search(r"[A-Z]", s)
    if not m:
        return "Other/unresolved"
    return m.group(0)


def y_isogg_family_prefix(call: object) -> str:
    """Encode an AADR ISOGG-style Y call at a transparent prefix depth.

    The encoding retains the first letter, first integer and the immediately
    following branch letter (for example R1a1a1 -> R1a, J2a1a4b -> J2a).
    Single-letter or letter-number calls are retained, while basal compound
    roots use the same ``Basal/unresolved`` label as the primary L1 encoding.
    This is a nomenclature-prefix sensitivity, not a phylogenetic re-call; its
    depth is not guaranteed to be biologically uniform across haplogroups.
    """
    if not valid_call(call):
        return ""
    normalized = re.sub(r"\s+", "", str(call).upper()).rstrip("~*")
    if is_basal_y(str(call)):
        return "Basal/unresolved"
    match = re.match(r"^([A-Z])(\d+)([A-Z]?)", normalized)
    if match:
        branch = match.group(3).lower() if match.group(3) else ""
        return f"{match.group(1)}{match.group(2)}{branch}"
    match = re.match(r"^([A-Z])", normalized)
    return match.group(1) if match else "Other/unresolved"


def add_y_resolution_sensitivity_encoding(
    df: pd.DataFrame,
    minimum_category_count: int = 5,
) -> tuple[pd.DataFrame, list[str], str]:
    """Add a pooled ISOGG-prefix encoding without altering the primary Y call."""
    result = df.copy()
    source_column = (
        "y_isogg_call" if "y_isogg_call" in result.columns else "y_isogg"
    )
    encoded = result[source_column].map(y_isogg_family_prefix)
    # A family label is only eligible where the marker-specific Y call exists.
    encoded = encoded.where(result["y_call"].map(valid_call), "")
    result["y_isogg_prefix_family"] = encoded
    pooled, categories = pool_rare(encoded, minimum_category_count)
    result["y_isogg_prefix_family_pooled"] = pooled
    return result, categories, source_column


class UnionFind:
    def __init__(self, items: list[str]):
        self.parent = {x: x for x in items}

    def find(self, x: str) -> str:
        p = self.parent[x]
        if p != x:
            self.parent[x] = self.find(p)
        return self.parent[x]

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def derive_kin_components(df: pd.DataFrame, max_degree: float = 2.0) -> pd.Series:
    ids = df["individual_id"].astype(str).tolist()
    known = set(ids)
    uf = UnionFind(ids)
    for rel in df["family_relations"].fillna("").astype(str):
        if not valid_call(rel):
            continue
        for item in rel.split(","):
            parts = [p.strip() for p in item.split(":")]
            if len(parts) < 3:
                continue
            degree_match = re.match(r"([0-9.]+)d", parts[0])
            if not degree_match or float(degree_match.group(1)) > max_degree:
                continue
            a, b = parts[-2], parts[-1]
            if a in known and b in known:
                uf.union(a, b)
    roots = [uf.find(x) for x in ids]
    members: dict[str, list[str]] = defaultdict(list)
    for iid, root in zip(ids, roots):
        members[root].append(iid)
    label = {
        iid: ("KIN_" + "__".join(sorted(group)) if len(group) > 1 else iid)
        for group in members.values()
        for iid in group
    }
    return df["individual_id"].map(label)


def choose_canonical_aadr(aadr: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Apply sample eligibility, resolve duplicate records and retain marker provenance."""
    c = {
        "genetic_id": aadr.columns[0],
        "persistent_genetic_id": "Persistent Genetic ID",
        "individual_id": "Individual ID",
        "skeletal_code": "Skeletal code",
        "skeletal_element": "Skeletal element",
        "first_publication": find_col(aadr, "First publication:"),
        "publication": "Publication abbreviation",
        "doi": "doi for publication of this representation of the data",
        "repository": "Link to the most permanent repository hosting these data",
        "date_method": find_col(aadr, "Method for Determining Date"),
        "date_bp": find_col(aadr, "Date mean in BP"),
        "date_sd_bp": find_col(aadr, "Date standard deviation in BP"),
        "full_date": find_col(aadr, "Full Date"),
        "age_sex_osteo": "Age at death, Morphological sex from physical anthropology",
        "group_id": "Group ID",
        "locality": "Locality",
        "country": "Political Entity",
        "latitude": "Latitude",
        "longitude": "Longitude",
        "pulldown": "Pulldown Strategy",
        "data_suffix": "Suffices (indicating data types used for sources which can be a subset of that in bam)",
        "data_type": "Data type",
        "coverage": find_col(aadr, "Mean coverage on 1.15M"),
        "snp_2m": find_col(aadr, "SNPs hit on autosomal targets (Computed using easystats on enhance"),
        "molecular_sex": "Molecular Sex",
        "family_relations": "Family relations",
        "y_terminal": find_col(aadr, "Y haplogroup in terminal"),
        "y_isogg": find_col(aadr, "Y haplogroup  in ISOGG"),
        "y_manual": find_col(aadr, "Y haplogroup manually"),
        "mt_coverage": "mtDNA coverage (merged data)",
        "mt_haplogroup": "mtDNA haplogroup if >2x or published",
        "library_type": find_col(aadr, "Library type"),
        "assessment": "ASSESSMENT",
        "assessment_warnings": find_col(aadr, "ASSESSMENT WARNINGS"),
    }
    raw = aadr.rename(columns={v: k for k, v in c.items()})[list(c)].copy()
    raw = raw[raw["country"].isin(COUNTRIES)].copy()
    raw["date_bp"] = pd.to_numeric(raw["date_bp"], errors="coerce")
    raw["date_sd_bp"] = pd.to_numeric(raw["date_sd_bp"], errors="coerce")
    raw["snp_2m"] = pd.to_numeric(raw["snp_2m"], errors="coerce")
    raw["coverage"] = pd.to_numeric(raw["coverage"], errors="coerce")
    raw["mt_coverage"] = pd.to_numeric(raw["mt_coverage"], errors="coerce")
    raw["latitude"] = pd.to_numeric(raw["latitude"], errors="coerce")
    raw["longitude"] = pd.to_numeric(raw["longitude"], errors="coerce")
    raw = raw[raw["date_bp"] > 0].copy()
    raw["y_call_row"] = np.where(
        raw["y_manual"].map(valid_call),
        raw["y_manual"],
        np.where(raw["y_terminal"].map(valid_call), raw["y_terminal"], ""),
    )
    raw["mt_call_row"] = raw["mt_haplogroup"].where(
        raw["mt_haplogroup"].map(valid_call), ""
    )
    raw["representation_count"] = raw.groupby("individual_id")["individual_id"].transform(
        "size"
    )

    # AADR explicitly recommends using the representation with the greatest
    # number of hit autosomal targets when no representation is otherwise
    # privileged.
    metadata = (
        raw.assign(_snp=raw["snp_2m"].fillna(-1))
        .sort_values(["individual_id", "_snp"], ascending=[True, False])
        .drop_duplicates("individual_id")
        .drop(columns="_snp")
    )

    def best_marker(group: pd.DataFrame, marker: str) -> pd.Series:
        if marker == "mt":
            called = group[group["mt_call_row"].map(valid_call)].copy()
            if called.empty:
                return pd.Series(
                    {
                        "mt_call": "",
                        "mt_call_genetic_id": "",
                        "mt_call_coverage": np.nan,
                    }
                )
            called["_quality"] = called["mt_coverage"].fillna(-1)
            row = called.sort_values(
                ["_quality", "snp_2m"], ascending=[False, False]
            ).iloc[0]
            return pd.Series(
                {
                    "mt_call": row["mt_call_row"],
                    "mt_call_genetic_id": row["genetic_id"],
                    "mt_call_coverage": row["mt_coverage"],
                }
            )
        called = group[
            group["y_call_row"].map(valid_call)
            & group["molecular_sex"].astype(str).str.startswith("M")
        ].copy()
        if called.empty:
            return pd.Series({"y_call": "", "y_call_genetic_id": ""})
        called["_quality"] = called["snp_2m"].fillna(-1)
        row = called.sort_values("_quality", ascending=False).iloc[0]
        return pd.Series(
            {"y_call": row["y_call_row"], "y_call_genetic_id": row["genetic_id"]}
        )

    mt = raw.groupby("individual_id", sort=False).apply(
        lambda g: best_marker(g, "mt"), include_groups=False
    )
    y = raw.groupby("individual_id", sort=False).apply(
        lambda g: best_marker(g, "Y"), include_groups=False
    )
    canonical = metadata.drop(
        columns=["mt_call_row", "y_call_row"], errors="ignore"
    ).merge(mt, on="individual_id", how="left").merge(
        y, on="individual_id", how="left"
    )
    canonical["mt_call"] = canonical["mt_call"].fillna("")
    canonical["y_call"] = canonical["y_call"].fillna("")
    canonical["year_ce"] = 1950 - canonical["date_bp"]
    canonical["context_period"] = pd.cut(
        canonical["year_ce"],
        bins=CONTEXT_EDGES,
        labels=CONTEXT_LABELS,
        right=False,
    ).astype(str)
    canonical["analysis_bin"] = pd.cut(
        canonical["year_ce"],
        bins=BIN_EDGES,
        labels=BIN_LABELS,
        right=False,
    )
    canonical["analysis_included"] = canonical["analysis_bin"].notna()
    canonical["mt_l1"] = canonical["mt_call"].map(lambda x: major_haplogroup(x, "mt"))
    canonical["y_l1"] = canonical["y_call"].map(lambda x: major_haplogroup(x, "Y"))
    canonical["direct_date"] = canonical["date_method"].astype(str).str.startswith(
        "Direct", na=False
    )
    canonical["strict_qc"] = canonical["assessment"].isin(
        ["Pass", "PROVISIONAL_PASS"]
    )
    canonical["population_outlier"] = population_outlier_labels(canonical["group_id"])
    canonical["kin_component_2d"] = derive_kin_components(canonical, max_degree=2.0)
    canonical["kin_component_2_5d"] = derive_kin_components(
        canonical, max_degree=2.5
    )

    # Conflicts are retained, not silently overwritten.
    audit_rows = []
    for iid, g in raw.groupby("individual_id", sort=False):
        mt_calls = sorted(set(g.loc[g["mt_call_row"].map(valid_call), "mt_call_row"]))
        y_calls = sorted(set(g.loc[g["y_call_row"].map(valid_call), "y_call_row"]))
        audit_rows.append(
            {
                "individual_id": iid,
                "representation_count": len(g),
                "genetic_ids": ";".join(g["genetic_id"].astype(str)),
                "mt_calls_all": ";".join(mt_calls),
                "mt_call_discordant": len(mt_calls) > 1,
                "y_calls_all": ";".join(y_calls),
                "y_call_discordant": len(y_calls) > 1,
            }
        )
    audit = pd.DataFrame(audit_rows)
    return canonical, audit


def pool_rare(series: pd.Series, minimum: int = 5) -> tuple[pd.Series, list[str]]:
    counts = series[series != ""].value_counts()
    keep = counts[counts >= minimum].index.tolist()
    pooled = series.where(series.isin(keep), np.where(series.eq(""), "", "Other"))
    ordered = (
        pooled[pooled != ""].value_counts().sort_values(ascending=False).index.tolist()
    )
    return pooled, ordered


def prepare_aadr_catalogues(
    aadr: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[str], list[str]]:
    """Select the AADR sample and derive broad marker groups."""
    canonical, dedup_audit = choose_canonical_aadr(aadr)
    canonical = apply_site_locality_aliases(canonical)
    analysis = canonical[canonical["analysis_included"]].copy()
    analysis["mt_l1_pooled"], mt_categories = pool_rare(analysis["mt_l1"], 5)
    analysis["y_l1_pooled"], y_categories = pool_rare(analysis["y_l1"], 5)
    # Broad-category tie order is part of the original extraction definition.
    # Pool before sorting records into their subsequently released order.
    for marker, categories in (("mt", mt_categories), ("y", y_categories)):
        keep = set(categories) - {"Other"}
        column = f"{marker}_l1"
        canonical[f"{column}_pooled"] = canonical[column].where(
            canonical[column].isin(keep),
            np.where(canonical[column].eq(""), "", "Other"),
        )
    return (
        frozen_catalogue_order(canonical),
        frozen_catalogue_order(analysis),
        dedup_audit,
        mt_categories,
        y_categories,
    )


def unrelated_subset(df: pd.DataFrame, marker_call_col: str) -> pd.DataFrame:
    """Select the highest-coverage eligible record per kinship component."""
    quality = "mt_call_coverage" if marker_call_col.startswith("mt") else "snp_2m"
    use = df[df[marker_call_col] != ""].copy()
    use["_quality"] = pd.to_numeric(use[quality], errors="coerce").fillna(-1)
    return (
        use.sort_values(
            ["kin_component_2d", "_quality"], ascending=[True, False]
        )
        .drop_duplicates("kin_component_2d")
        .drop(columns="_quality")
    )
