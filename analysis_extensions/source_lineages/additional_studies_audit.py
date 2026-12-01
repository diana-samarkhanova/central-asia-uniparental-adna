"""Recheck the archived four-study count against public AADR and primary annotations.

Exports only counts. No identities from the aggregate-only Golden Horde study
are imported. A negative identifier search does not establish biological uniqueness.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
import io
from pathlib import Path
import re
import zipfile

import openpyxl

from build import COUNTRIES, SOURCE_SHA, checked_bytes, pick_column, read_rows, unique, write_rows
from publication_mt import BOZ_TABLE2, punctuation_key

SUPP_NAME="02_Supplement/Central_Asia_Uniparental_Supplement_v4_3.xlsx"
SUPP_SHA="f4ff36350d920b794f974c282425ed94b7f019af640530dd0158f7006f9becb9"
GHALICHI_SHA="0fa66b3b2b5c61b861ed5359607345fa9c4e1c46181f77190872907975b5b35d"


def rows(sheet):
    it=sheet.values
    fields=next(it)
    return [dict(zip(fields,r)) for r in it]


def indexed_ids(raw):
    first=pick_column(list(raw[0]),"Genetic ID (")
    records=defaultdict(set)
    for r in raw:
        for source_id in (r["Individual ID"],r[first],re.sub(r"(?:\.(?:AG|SG|DG|TW|WGC|HO|BY|AA|EC))+$","",r[first],flags=re.I)):
            records[punctuation_key(source_id)].add(r["Individual ID"])
    return records


def skeletal_ids(raw):
    """Find explicit mixed letter/number specimen identifiers; do not join on a bare grave number."""
    index=defaultdict(set)
    for r in raw:
        text=r["Skeletal code"] or ""
        chunks=[text,*re.split(r"[,;/()]",text),*text.split()]
        for word in chunks:
            token=punctuation_key(word)
            if len(token)>=4 and re.search("[A-Z]",token) and re.search("[0-9]",token):
                index[token].add(r["Individual ID"])
    return index


def audit(aadr,archive,ghalichi,out):
    raw=read_rows(checked_bytes(aadr,SOURCE_SHA),delimiter="\t")
    lookup=indexed_ids(raw)
    skeletal=skeletal_ids(raw)
    with zipfile.ZipFile(archive) as z:
        data=z.read(SUPP_NAME)
    if hashlib.sha256(data).hexdigest()!=SUPP_SHA:
        raise ValueError("Unexpected version of the archived supplement")
    wb=openpyxl.load_workbook(io.BytesIO(data),read_only=True,data_only=True)
    reg=rows(wb["Post-freeze"])
    summary=rows(wb["Post-freeze summary"])
    gb=unique(read_rows(checked_bytes(ghalichi,GHALICHI_SHA),delimiter="\t"),"Poseidon_ID")
    table2={punctuation_key(i):mt for i,mt,coverage in BOZ_TABLE2}
    report=[]
    for pub in sorted({r["publication_key"] for r in summary}):
        rset=[r for r in reg if r["publication_key"]==pub]
        archived={r["aadr_v66p1_status"]:int(r["n_unique_people"]) for r in summary if r["publication_key"]==pub}
        if not rset:
            if not pub.startswith("Askapuli") or archived!={"absent_no_exact_ID_hit":4}:
                raise ValueError("Unexpected aggregate-only study")
            report.append({"publication_key":pub,"archived_study_rows":4,"individual_rows_checked":0,
                "has_matched_aadr_id":"","no_exact_id_hit_in_archive":4,"verified_no_exact_id_hit":"",
                "in_region_nohit":"","in_window_nohit":"","in_window_nohit_mt":"","in_window_nohit_y":"",
                "in_window_nohit_either_marker":"","overlapping_existing_people_with_mt":"",
                "candidate_skeletal_or_accession_hits_requiring_review":"",
                "interpretation":"Aggregate-only source; no individual recheck or pooled inference"})
            continue
        st=Counter()
        for r in rset:
            sid=r["sample_id"]
            if pub.startswith("Ghalichi"):
                g=gb[sid]
                expected_mt=g["MT_Haplogroup"] if g["MT_Haplogroup"] not in {"n/a","low.cov"} else ""
                expected_y=g["Y_Haplogroup"] if g["Y_Haplogroup"]!="n/a" else ""
                if (expected_mt,expected_y,g["Country_ISO"])!=(r["mt_haplogroup"] or "",r["y_haplogroup"] or "","KZ"):
                    raise ValueError(f"Ghalichi primary annotation mismatch {sid}")
            if pub.startswith("Rymbekova") and table2[punctuation_key(sid)]!=r["mt_haplogroup"]:
                raise ValueError("Boz-Barmak Table 2 mismatch")
            ids=[sid]
            if r.get("sample_aliases"):
                # The Gill archive documents specifically named alternate elements.
                ids.extend(re.findall(r"\bKKN\d+\b",r["sample_aliases"]))
            if pub.startswith("Ghalichi"):
                # Include the deposited component labels for merged people.
                ids.extend(re.findall(r"\b[A-Z]{3}\d{3}\b",g.get("Library_Names","")))
            matches=set().union(*(lookup.get(punctuation_key(i),set()) for i in ids))
            if len(matches)>1:
                raise ValueError(f"Ambiguous AADR person match for {sid}")
            if matches:
                st["matched"]+=1
                st["overlap_mt"]+=bool(r["mt_haplogroup"])
                if r["aadr_v66p1_status"]!="present_exact_ID":
                    raise ValueError("Change in recorded primary identifier overlap")
                continue
            if r["aadr_v66p1_status"]!="absent_no_exact_ID_hit":
                raise ValueError("Expected previous overlap not recovered")
            st["nohit"]+=1
            names=ids.copy()
            if pub.startswith("Ghalichi"):
                names += [x for x in re.split(r";",g.get("Collection_ID","")) if x and x!="n/a"]
            skeletal_matches=set().union(*(skeletal.get(punctuation_key(i),set()) for i in names))
            st["skeletal_review"]+=bool(skeletal_matches)
            if r["country"] not in COUNTRIES:
                continue
            st["region"]+=1
            starts,ends=sorted([int(r["date_start_year"]),int(r["date_end_year"])])
            if starts < -3500 or ends>1500:
                continue
            st["window"]+=1
            st["mt"]+=bool(r["mt_haplogroup"])
            st["y"]+=bool(r["y_haplogroup"])
            st["either"]+=bool(r["mt_haplogroup"] or r["y_haplogroup"])
        if len(rset)!=sum(archived.values()) or st["nohit"]!=archived["absent_no_exact_ID_hit"]:
            raise ValueError("Inconsistent aggregate and individual study ledgers")
        report.append({"publication_key":pub,"archived_study_rows":len(rset),"individual_rows_checked":len(rset),
            "has_matched_aadr_id":st["matched"],"no_exact_id_hit_in_archive":archived["absent_no_exact_ID_hit"],
            "verified_no_exact_id_hit":st["nohit"],"in_region_nohit":st["region"],
            "in_window_nohit":st["window"],"in_window_nohit_mt":st["mt"],"in_window_nohit_y":st["y"],
            "in_window_nohit_either_marker":st["either"],"overlapping_existing_people_with_mt":st["overlap_mt"],
            "candidate_skeletal_or_accession_hits_requiring_review":st["skeletal_review"],
            "interpretation":"Study identifiers reviewed; an unrecognized alternate identifier could still refer to an AADR person"})
    out.parent.mkdir(parents=True,exist_ok=True)
    write_rows(out,report)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--aadr",type=Path,required=True);p.add_argument("--historical-package",type=Path,required=True)
    p.add_argument("--ghalichi-janno",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();audit(a.aadr,a.historical_package,a.ghalichi_janno,a.out)
