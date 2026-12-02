"""Build the CC0 AADR individual/marker table from the exact regional source.

The default route uses the project's existing selection code on Harvard file
13994518. The optional archived-catalogue route independently validates marker
representations against the same original annotation and all project codes.
"""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import zipfile


ROOT = Path(__file__).resolve().parents[2]
SOURCE_SHA = "98eec5d897a6feedd274c91b476c4d416e60d12d171409018925522679ba316c"
SNAPSHOT_SHA = "94772d104693f926e217e57711ccbf20528d1aa1682f0397678af91d9e4b2ec5"
ANALYSIS_SHA = "b44a77b180d47c3b664105562f4bc8ffabc34f863c3fcf131eea8412787a06d6"
CODED_SHA = "692a69cf38cc736f96ea5aa6b3b15024a9a49d50c03ae3e1470a8dc475504cc3"
CATALOGUE_SHA = "59e5bb369046cc59f9ab10502d36c56b42b0e5c66070b785261da4f0fbe394a5"
CATALOGUE_MEMBER = "03_Historical_Diagnostics/inputs/aadr_primary_analysis_catalogue.csv"
MISSING = {"", "..", "na", "n/a", "unknown", "unassigned", "nan", "-"}
COUNTRIES = {"Kazakhstan", "Kyrgyzstan", "Tajikistan", "Turkmenistan", "Uzbekistan"}
BASAL = {"A1", "BT", "CT", "CF", "F", "GHIJK", "HIJK", "IJK", "IJ", "K", "K2", "K2B"}


def valid(s):
    s = str(s or "").strip()
    return s if s.lower() not in MISSING and not s.lower().startswith("n/a") else ""


def checked_bytes(path, expected):
    b = path.read_bytes()
    if hashlib.sha256(b).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256: {path.name}")
    return b


def read_rows(data, delimiter=","):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter=delimiter))


def write_rows(path, rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path.write_bytes(out.getvalue().encode("utf-8"))


def unique(rows, key):
    lookup = {r[key]: r for r in rows}
    if "" in lookup or len(lookup) != len(rows):
        raise ValueError(f"Nonunique or blank join key {key}")
    return lookup


def mt_levels(call):
    """Return macro, first named digit level, reported clade (mutations retained separately)."""
    if not valid(call):
        return "", "", ""
    label = call.strip()
    # Source 'C4 (C4a1/C4b8/C4+...)' determines C4, not any named alternative.
    # The original shared-branch notation, e.g. U2e1'2'3, remains intact.
    clade = re.split(r"[\s+(]", label, maxsplit=1)[0]
    if clade == "HV_CRS":
        return "HV", "HV", "HV_CRS"
    m = re.fullmatch(r"(HV|[A-Z])([0-9]*)([A-Za-z0-9']*)", clade)
    if not m:
        return "Unresolved", "Unresolved", clade
    return m[1], m[1] + m[2], clade


def y_levels(call, isogg):
    """Keep terminal SNP and ISOGG vocabularies separate; retain uncertain source positions."""
    if not valid(call):
        return "", "", "", False
    root = re.split(r"[-\s(]", call.strip().upper(), maxsplit=1)[0].rstrip("*~?")
    if root in BASAL:
        return "Basal/unresolved", "Basal/unresolved", root, True
    if not re.fullmatch(r"[A-T](?:\d+[A-Z0-9]*)?", root):
        return "Unresolved", "Unresolved", "", True
    macro = root[0]
    match = re.fullmatch(r"([A-T])(\d+)?([a-z]?)[a-z0-9]*[~*?]?", valid(isogg))
    if not match or match[1] != macro:
        return macro, macro, "", False
    subclade = match[1] + (match[2] or "") + (match[3] or "")
    return macro, subclade, subclade, False


def y_placement_status(call, isogg):
    if not call:
        return ""
    if any(c in str(isogg) for c in "~?") or any(c in call for c in "~?"):
        return "source_qualifier"
    if "*" in str(isogg) or "*" in call:
        return "source_star"
    return "as_reported"


def location_fields(iid, site, latitude, longitude):
    """Retain the rounded catalogue point alongside its spatial-analysis decision."""
    status = "aadr_rounded" if latitude and longitude else "missing"
    note = ""
    analytic_lat, analytic_lon = latitude, longitude
    if site == "SITE0103":
        if latitude or longitude:
            raise ValueError("Recheck the Boz-Barmak proxy against the new source coordinates")
        # Four kilometres southeast of Balykchy, rounded to the catalogue grid.
        # Source and derivation are documented in README.md.
        analytic_lat, analytic_lon = "42.4", "76.2"
        status = "approximate_from_locality"
        note = "Site estimate from the published distance and direction from Balykchy; no burial GPS."
    elif iid == "DA56":
        if (latitude, longitude) != ("43.1", "68.2"):
            raise ValueError("Recheck the DA56 locality discrepancy against the new source coordinates")
        analytic_lat, analytic_lon = "", ""
        status = "conflicting_locality"
        note = "AADR: Utrabat; the burial is identified as Keden K63 in the published-data crosswalk. Excluded from spatial analyses."
    return dict(latitude_0_1deg=analytic_lat, longitude_0_1deg=analytic_lon,
                aadr_latitude_0_1deg=latitude, aadr_longitude_0_1deg=longitude,
                coordinate_status=status, locality_note=note)


def outlier(group):
    return bool(re.search(r"(?:^|[-_.])o\d*(?=$|[-_.])|outlier", group or "", re.I))


def pick_column(fields, starts):
    cols = [c for c in fields if c.startswith(starts)]
    if len(cols) != 1:
        raise ValueError(f"Expected one AADR field starting {starts!r}, got {cols}")
    return cols[0]


def load_catalogue(aadr_path, archive):
    if archive:
        with zipfile.ZipFile(archive) as z:
            data = z.read(CATALOGUE_MEMBER)
        if hashlib.sha256(data).hexdigest() != CATALOGUE_SHA:
            raise ValueError("Archived regional catalogue checksum mismatch")
        return read_rows(data)
    sys.path.insert(0, str(ROOT / "analysis"))
    import pandas as pd
    from run_analysis import prepare_aadr_catalogues

    aadr = pd.read_csv(aadr_path, sep="\t", dtype=str, keep_default_na=False)
    _, primary, _, _, _ = prepare_aadr_catalogues(aadr)
    return read_rows(primary.to_csv(index=False, lineterminator="\n").encode())


def build(aadr_path, archive, dest):
    raw_bytes = checked_bytes(aadr_path, SOURCE_SHA)
    raw = read_rows(raw_bytes, delimiter="\t")
    fields = list(raw[0])
    gid = pick_column(fields, "Genetic ID (")
    called_mt = pick_column(fields, "mtDNA haplogroup if")
    y_term = pick_column(fields, "Y haplogroup in terminal")
    y_tree = pick_column(fields, "Y haplogroup  in ISOGG")
    y_manual = pick_column(fields, "Y haplogroup manually")
    raw = unique([r for r in raw if r["Political Entity"] in COUNTRIES], gid)
    archived = load_catalogue(aadr_path, archive)
    frozen = read_rows(checked_bytes(ROOT/"data/derived/central_asia_analysis_input_v1.csv", CODED_SHA))
    if len(archived) != 489 or len(frozen) != 489:
        raise ValueError("Primary sample must have 489 people")
    unique(archived, "individual_id")
    ordered = sorted(archived, key=lambda r:(r["country"], -float(r["date_bp"]), r["individual_id"]))
    # Deterministic release convention assigns codes after sorting by three stable keys.
    by_code = unique(frozen, "project_record_id")
    sites = sorted({(r["country"], r["locality"]) for r in archived})
    site_codes = {s: f"SITE{i:04d}" for i,s in enumerate(sites,1)}
    studies = sorted({r["publication"] for r in archived})
    study_codes = {s: f"STUDY{i:03d}" for i,s in enumerate(studies,1)}
    rows = []
    for index, rec in enumerate(ordered, 1):
        code = f"CAU{index:06d}"
        f = by_code[code]
        iid = rec["individual_id"]
        meta = raw[rec["genetic_id"]]
        mt_source = raw[rec["mt_call_genetic_id"]] if rec["mt_call_genetic_id"] else {}
        y_source = raw[rec["y_call_genetic_id"]] if rec["y_call_genetic_id"] else {}
        same = (meta["Individual ID"] == iid and
                all(r["Individual ID"] == iid for r in (mt_source,y_source) if r))
        if not same:
            raise ValueError(f"Inconsistent genetic representation for {code}")
        mt = valid(mt_source.get(called_mt))
        manual, terminal, isogg = (valid(y_source.get(k)) for k in (y_manual,y_term,y_tree))
        chosen = manual or terminal
        if mt != valid(rec["mt_call"]) or chosen != valid(rec["y_call"]):
            raise ValueError(f"Marker-level source disagrees with catalogue: {code}")
        mt_macro, mt_sub, mt_name = mt_levels(mt)
        # Never attach an automatic ISOGG subclade to an overriding manual call.
        selected_isogg = manual if manual else isogg
        y_macro, y_sub, y_prefix, basal = y_levels(chosen, selected_isogg)
        site, study = site_codes[rec["country"],rec["locality"]], study_codes[rec["publication"]]
        tests = [site == f["site_key"], study == f["study_key"],
                 rec["country"] == f["country"], rec["analysis_bin"] == f["analysis_bin"],
                 rec["molecular_sex"] == f["molecular_sex"],
                 float(rec["date_bp"]) == float(f["date_bp"]),
                 float(rec["date_sd_bp"] or 0) == float(f["date_sd_bp"]),
                 bool(mt) == (f["mt_called"]=="True"), bool(chosen) == (f["y_called"]=="True"),
                 rec["mt_l1_pooled"] == f["mt_category"], rec["y_l1_pooled"] == f["y_category"]]
        if not all(tests):
            raise ValueError(f"AADR source-to-coded-record cross-check failed: {code} checks {tests}")
        flag = outlier(meta["Group ID"])
        rows.append({
          "project_record_id":code,"individual_id":iid,"genetic_id":meta[gid],
          "mt_call_genetic_id":mt_source.get(gid,""),"y_call_genetic_id":y_source.get(gid,""),
          "country":f["country"],"site_key":site,"locality":rec["locality"],
          "study_key":study,"publication":meta["Publication abbreviation"],
          "publication_doi":valid(meta["doi for publication of this representation of the data"]),
          "group_id":meta["Group ID"],"analysis_bin":f["analysis_bin"],"molecular_sex":f["molecular_sex"],
          "direct_date":f["direct_date"],"date_bp":f["date_bp"],"date_sd_bp":f["date_sd_bp"],
          "date_display":valid(meta[pick_column(fields,"Full Date")]),
          **location_fields(iid, site, f["latitude_0_1deg"], f["longitude_0_1deg"]),
          "strict_qc":f["strict_qc"],"kin_representative_mt":f["kin_representative_mt"],
          "kin_representative_y":f["kin_representative_y"],
          "population_outlier":flag,"mt_reported":mt,"mt_macro":mt_macro,"mt_subclade":mt_sub,
          "mt_clade_name":mt_name,"y_reported":chosen,"y_terminal_reported":terminal,
          "y_isogg_reported":isogg,"y_manual_reported":manual,"y_macro":y_macro,
          "y_subclade":y_sub,"y_prefix":y_prefix,"y_explicit_unresolved":basal,
          "y_placement_status":y_placement_status(chosen,selected_isogg),
        })
    dest.mkdir(parents=True, exist_ok=True)
    write_rows(dest/"source_lineages.csv",rows)
    study_rows=[]
    for study in studies:
        selected=[r for r in rows if r["publication"]==study]
        study_rows.append({"study_key":study_codes[study],"publication":study,
                           "publication_dois":" | ".join(sorted({r["publication_doi"] for r in selected if r["publication_doi"]})),
                           "n_individuals":len(selected)})
    write_rows(dest/"study_sources.csv",study_rows)
    stats = {"n_individuals":len(rows),"n_sites":len(sites),"n_studies":len(studies),
             "spatial_people":sum(bool(r["latitude_0_1deg"]) for r in rows),
             "approximate_site_coordinates":sum(r["coordinate_status"]=="approximate_from_locality" for r in rows),
             "conflicting_locality":sum(r["coordinate_status"]=="conflicting_locality" for r in rows),
             "mt_called":sum(bool(r["mt_reported"]) for r in rows),
             "y_called":sum(bool(r["y_reported"]) for r in rows),
             "alternative_mt_representation":sum(bool(r["mt_reported"]) and r["mt_call_genetic_id"]!=r["genetic_id"] for r in rows),
             "alternative_y_representation":sum(bool(r["y_reported"]) and r["y_call_genetic_id"]!=r["genetic_id"] for r in rows),
             "outlier_flags":sum(r["population_outlier"] for r in rows),
             "outlier_flags_changed":sum(r["population_outlier"]!=(by_code[r["project_record_id"]]["population_outlier"]=="True") for r in rows),
             "explicit_basal_y":sum(r["y_explicit_unresolved"] for r in rows)}
    if (stats["mt_called"],stats["y_called"],stats["n_sites"]) != (438,229,136):
        raise ValueError(f"Unexpected counts {stats}")
    manifest={"source":"AADR v66.p1 2M annotation, Harvard Dataverse v14.0; CC0 1.0",
              "source_doi":"10.7910/DVN/FFIDCW","datafile":13994518,
              "source_sha256":SOURCE_SHA,"source_bytes":len(raw_bytes),"coded_sha256":CODED_SHA,
              "published_snapshot_sha256":SNAPSHOT_SHA,
              "analysis_catalogue_sha256":hashlib.sha256((dest/"source_lineages.csv").read_bytes()).hexdigest(),
              **stats}
    if manifest["analysis_catalogue_sha256"] != ANALYSIS_SHA:
        raise ValueError("Exact AADR rebuild differs from the analytical catalogue")
    (dest/"source_manifest.json").write_bytes((json.dumps(manifest,indent=2)+"\n").encode())
    print(json.dumps(manifest,indent=2))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--aadr",type=Path,required=True)
    p.add_argument("--historical-package",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    build(a.aadr,a.historical_package,a.out)
