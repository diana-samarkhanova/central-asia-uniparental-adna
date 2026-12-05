"""Rebuild the private source catalogue and study flow using the original annotations."""
import argparse
import csv
import hashlib
import io
import json
import re
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from ulitau_aggregate import FIELDS, summarize

import openpyxl

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.lineage_rules import (
    LAST_YEAR, MT8, NORTH as SCOPE, PERIOD_STARTS, Y4, Y5, period_for_year as bins,
)

PLAN = "360579e2163634db28a3a23f5378f1bfa1cb4dbb"


def readcsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def writecsv(path, records):
    columns = list(dict.fromkeys(field for row in records for field in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def sheet(book, key):
    it = iter(book[key].values)
    columns = next(it)
    return [{k: "" if v is None else v for k, v in zip(columns, values)} for values in it]


def norm(value):
    return re.sub("[^A-Z0-9]", "", str(value).upper())


def run(a):
    src = a.repo / "analysis_extensions/source_lineages"
    ext = a.repo / "figures/expanded"
    sys.path[:0] = [str(src.resolve()), str(ext.resolve())]
    from additional_studies_audit import audit, indexed_ids, skeletal_ids, SUPP_NAME, SUPP_SHA, GHALICHI_SHA
    from build import read_rows, checked_bytes, SOURCE_SHA, mt_levels, y_levels
    from expanded_cohort import known_y, known_mt

    a.out.mkdir(exist_ok=True, parents=True)
    raw = read_rows(checked_bytes(a.aadr, SOURCE_SHA), delimiter="\t")
    ids, skeletal = indexed_ids(raw), skeletal_ids(raw)
    gid = next(k for k in raw[0] if k.startswith("Genetic ID ("))
    for r in raw:
        if r["Persistent Genetic ID"]:
            ids[norm(r["Persistent Genetic ID"])].add(r["Individual ID"])
    with zipfile.ZipFile(a.historical_package) as archive:
        blob = archive.read(SUPP_NAME)
    if hashlib.sha256(blob).hexdigest() != SUPP_SHA:
        raise ValueError("Historical workbook has changed")
    book = openpyxl.load_workbook(io.BytesIO(blob), read_only=True, data_only=True)
    audit(a.aadr,a.historical_package,a.ghalichi,a.out/"historical_match_check.csv")
    additions = {}
    overlaps = {r["source_id"]:r["possible_aadr_duplicate"] for r in readcsv(a.birlik_overlaps)}
    cross = {r["individual_id"]: r for r in readcsv(src / "results/mt_publication_crosswalk.csv")}
    berel_source = read_rows(checked_bytes(a.berel,"ca2e2fdc63252e328d9b4b793146e83b227a6cc773b2050b9dea2ea0de8490ed"),delimiter="\t")
    berel = {r["Poseidon_ID"]: dict(sex=r["Genetic_Sex"],y_call="" if r["Y_Haplogroup"]=="n/a" else r["Y_Haplogroup"],
                                    doi="10.1073/pnas.2418485122")
             for r in berel_source if r["Site"]=="Berel" and r["Poseidon_ID"] in cross
             and cross[r["Poseidon_ID"]]["mt_publication_reported"]==r["MT_Haplogroup"]}
    base = {r["individual_id"]: r for r in readcsv(src / "results/source_lineages.csv")}
    catalogue = sheet(book, "AADR Catalogue")
    dedup = {r["individual_id"]: r for r in sheet(book, "AADR dedup audit")}
    people, events, groups = {}, [], defaultdict(list)
    countries={r["country"] for r in catalogue}
    regional_all=[r for r in raw if r["Political Entity"] in countries]
    bp=next(key for key in raw[0] if key.startswith("Date mean in BP"))
    country_rows=[r for r in regional_all if re.fullmatch(r"-?\d+(\.\d+)?",r[bp]) and float(r[bp])>0]
    if {r[gid] for r in country_rows} != {x.strip() for v in dedup.values() for x in re.split(r"[;|,]",str(v["genetic_ids"]))}:
        raise ValueError("Regional representation ID sets differ from the historical deduplication")
    if {r["Individual ID"] for r in country_rows} != set(dedup):
        raise ValueError("Regional individual ID sets differ")
    entities = Counter(r["Individual ID"] for r in country_rows)
    history = sheet(book, "Post-freeze")
    gh={r["Poseidon_ID"]:r for r in read_rows(checked_bytes(a.ghalichi,GHALICHI_SHA),delimiter="\t")}
    for v in history:
        sid=v["sample_id"]
        if v["aadr_v66p1_status"]!="absent_no_exact_ID_hit":
            continue
        start,end=int(v["date_start_year"]),int(v["date_end_year"])
        if not PERIOD_STARTS[0] <= start <= end <= LAST_YEAR:
            continue
        mt,y=(value if value not in {"","low.cov","n/a"} else "" for value in (v["mt_haplogroup"],v["y_haplogroup"]))
        if not(mt or y):
            continue
        additions[sid]=dict(country=v["country"], mt_call=mt, y_call=y, sex=v["molecular_sex"] or "U",
            year_center=float(gh[sid]["Date_BC_AD_Median"]) if sid in gh else (start+end)/2,
            possible_aadr_duplicate=overlaps.get(sid,""))
    if not additions or not berel or not overlaps.keys() <= additions.keys() or not berel.keys() <= base.keys():
        raise ValueError("Check the additional records, Berel and Birlik against the source identifiers")
    for d in catalogue:
        sid = d["individual_id"]
        if entities[sid] != dedup[sid]["representation_count"]:
            raise ValueError("Representation count differs")
        lab = "included" if sid in base else "outside_date_window"
        b = base.get(sid, {})
        r = dict(source_id=sid, source="AADR v66.p1", doi=d["doi"], country=d["country"], site=d["locality"],
                 source_site_literal=d["locality_raw"], archaeological_context=d["group_id"],
                 date_source=d["full_date"], date_method=d["date_method"], year_center=d["year_ce"], period=d["analysis_bin"],
                 sex_original=d["molecular_sex"], mt_original=d["mt_call"], y_original=d["y_call"],
                 chosen_genetic_id=d["genetic_id"], representation_ids=dedup[sid]["genetic_ids"],
                 representation_count=entities[sid], skeletal_id=d["skeletal_code"], source_study=d["publication"],
                 date_in_window=sid in base, status=lab, unresolved_duplicate="",
                 relatedness=d["family_relations"], mt_source=d["mt_call_genetic_id"], y_source=d["y_call_genetic_id"],
                 qc=d["assessment"], qc_caveat=d["assessment_warnings"], coordinate_status="source_locator",
                 corrected_sex=d["molecular_sex"], corrected_mt=d["mt_call"], corrected_y=d["y_call"])
        if d["country"]=="Kyrgyzstan" and d["locality"].startswith("Utrabat"):
            r["coordinate_status"]="country_locality_conflict; omit from coordinate interpretation; Tien Shan only"
        mt_source = cross.get(sid)
        if mt_source:
            eligible=mt_source["primary_sensitivity_eligible"].lower()=="true"
            if eligible:
                r["corrected_mt"]=mt_source["mt_publication_reported"]
            r["mt_verification"] = "eligible" if eligible else "low_coverage_only"
            r["supplemental_mt_source"] = mt_source["source_doi"]
        if sid in berel:
            r["corrected_sex"]=berel[sid]["sex"]
            r["corrected_y"]=berel[sid]["y_call"]
            r["supplemental_sex_y_source"]=berel[sid]["doi"]
            events.append(dict(source="Gnecchi-Ruscone 2025",source_id=sid,state="existing_AADR_update",exact_match=sid))
        people[sid]=r
        events.append(dict(source="AADR v66.p1",source_id=sid,state=lab,representations=entities[sid]))
        if sid in base:
            item=dict(country=r["country"],site=b["site_key"],bin=int(b["analysis_bin"][1]),
                      sex=b["molecular_sex"],mt=b["mt_macro"],y=b["y_macro"],ysub=b["y_subclade"],dup=False)
            groups["AADR"].append(item)
            corr=item.copy()
            if r["corrected_mt"]!=r["mt_original"]:
                corr["mt"]=mt_levels(r["corrected_mt"])[0]
            if sid in berel:
                corr["sex"]=r["corrected_sex"]
                corr["y"],corr["ysub"],*_ = y_levels(r["corrected_y"],r["corrected_y"])
            groups["AADR_calls_corrected"].append(corr)
    incoming_ids=set()
    for v in history:
        sid=v["sample_id"]; study=v["publication_key"].split("_")[0]
        alt=[sid] + re.findall(r"\bKKN\d+\b",v["sample_aliases"])
        site = v["site"]
        if sid in gh:
            site=gh[sid]["Site"]
            alt.extend(re.findall(r"\b[A-Z]{3}\d{3}\b", gh[sid]["Library_Names"]))
        incoming_ids.update(norm(x) for x in alt)
        direct=set().union(*(ids.get(norm(x),set()) for x in alt))
        expected = v["aadr_v66p1_status"]=="present_exact_ID"
        if bool(direct)!=expected or len(direct)>1:
            raise ValueError("Unexpected incoming ID match")
        included=sid in additions
        start,end=int(v["date_start_year"]),int(v["date_end_year"])
        within = PERIOD_STARTS[0] <= start <= end <= LAST_YEAR
        overlap = additions.get(sid,{}).get("possible_aadr_duplicate","")
        review = list(alt)
        if sid in gh: review.extend(gh[sid]["Collection_ID"].split(";"))
        candidate = sorted(set().union(*(skeletal.get(norm(x),set()) for x in review)))
        decision=("existing_AADR_update" if direct else "outside_date_window" if not within else
                  "missing_both_markers" if not included else "possible_same_burial" if overlap else "addition")
        events.append(dict(source=study,source_id=sid,state=decision,exact_match=";".join(sorted(direct)),
                           alternate_ids=";".join(sorted(set(alt)-{sid})),skeletal_candidates=";".join(candidate),possible_same_burial=overlap))
        if direct: continue
        rr=additions.get(sid,{}); center=float(rr.get("year_center",(start+end)/2))
        if sid in people: raise ValueError("Publication identifier collision")
        people[sid]=dict(source_id=sid,source=study,doi=v["source_doi"],country=v["country"],site=site,
            archaeological_context=v["period"],date_source=v["date_display"],date_method=v["date_type"],
            year_start=start,year_center=center,year_end=end,period=f"B{bins(center)}" if within else "",
            sex_original=v["molecular_sex"],mt_original=v["mt_haplogroup"],y_original=v["y_haplogroup"],
            corrected_sex=v["molecular_sex"],corrected_mt=v["mt_haplogroup"],corrected_y=v["y_haplogroup"],
            representation_ids=v["sample_aliases"],skeletal_id=gh.get(sid,{}).get("Collection_ID",""),
            relatedness=v["relatedness_notes"],qc=v["qc_exclusion_status"],qc_caveat=v["qc_metrics"],
            date_in_window=within,status=decision,unresolved_duplicate=overlap)
        if included:
            mt=mt_levels(rr["mt_call"])[0]; y=rr["y_call"].split(" (",1)[0]; macro,sub,*_=y_levels(y,y)
            groups["65_previously_reviewed"].append(dict(country=rr["country"],site=site,bin=bins(center),
                sex=rr["sex"],mt=mt,y=macro,ysub=sub,dup=bool(overlap)))
    ulitau=readcsv(a.ulitau)
    if not ulitau or len({norm(row["source_id"]) for row in ulitau}) != len(ulitau):
        raise ValueError("The Ulitau source table must contain distinct identifiers")
    for u in ulitau:
        sid=u["source_id"]; n=norm(sid)
        if ids.get(n) or skeletal.get(n) or n in incoming_ids or sid in people:
            raise ValueError("Possible overlap in published Ulitau ID")
        site=u["site"]; start,end=int(u["year_start"]),int(u["year_end"]); center=(start+end)/2
        within = PERIOD_STARTS[0] <= start <= end <= LAST_YEAR
        for item in catalogue:
            if any(alias in str(item["locality"]).lower() for alias in site_synonyms(site)):
                raise ValueError("Possible Ulitau site-name match requires review")
        for item in history:
            if any(alias in str(item["site"]).lower() for alias in site_synonyms(site)):
                raise ValueError("Possible Ulitau site-name match with earlier extension")
        state="published_individual_correction" if within else "outside_date_window"
        events.append(dict(source="Askapuli2026",source_id=sid,state=state,exact_match=""))
        people[sid]=dict(source_id=sid,source="Askapuli2026",doi=u["source"],source_locator=u["source_locator"],
            country="Kazakhstan",site=site,date_source=f"{start}–{end} cal CE (95% range)",date_method="direct 14C",
            year_start=start,year_center=center,year_end=end,period=f"B{bins(center)}" if within else "",
            date_in_window=within,status=state,sex_original=u["sex"],mt_original=u["mt_call"],y_original=u["y_call"],
            corrected_sex=u["sex"],corrected_mt=u["mt_call"],corrected_y=u["y_call"],
            relatedness="published paternal kinship among the three male burials" if u["sex"]=="M" else "",
            qc_caveat="Table 1 calls as reported; no downstream paternal nomenclature substitutions",
            archaeological_context="mausoleum; direct specimen date determines eligibility")
        if within:
            y,sub,*_=y_levels(u["y_call"],u["y_call"])
            groups["Ulitau_only"].append(dict(country="Kazakhstan",site=site,bin=bins(center),
                sex=u["sex"],mt=mt_levels(u["mt_call"])[0],y=y,ysub=sub,dup=False))
    for v in sheet(book,"Legacy mtDNA"):
        events.append(dict(source=v["reference_name"]+"; AmtDB v1.009",source_id=v["identifier"],
            state="legacy_unresolved_identity_separate",alternate_ids=v["alternative_identifiers"]))
    groups["expanded_65"]=groups["AADR_calls_corrected"]+groups["65_previously_reviewed"]
    groups["AADR_plus_Ulitau"]=groups["AADR"]+groups["Ulitau_only"]
    groups["expanded_65_plus_Ulitau"]=groups["expanded_65"]+groups["Ulitau_only"]
    groups["expanded_conservative_plus_Ulitau"]=[r for r in groups["expanded_65_plus_Ulitau"] if not r["dup"]]
    expanded = groups["expanded_65_plus_Ulitau"]
    conservative = groups["expanded_conservative_plus_Ulitau"]
    if (len(people) != len(catalogue) + sum(r["aadr_v66p1_status"] != "present_exact_ID" for r in history) + len(ulitau)
            or len(expanded) != len(base) + len(additions) + len(groups["Ulitau_only"])
            or len(expanded) - len(conservative) != len(overlaps)):
        raise ValueError("Participant counts disagree with source records and overlap flags")
    writecsv(a.out/"S5_individuals_private.csv", list(people.values()))
    writecsv(a.out/"S5_source_records_private.csv", events)
    flow=Counter((r["source"],r["state"]) for r in events)
    writecsv(a.out/"source_flow.csv",[dict(source=s,state=k,count=v) for (s,k),v in sorted(flow.items())])
    components={"baseline":groups["AADR"],"corrected":groups["AADR_calls_corrected"],
                "new_unflagged":[r for r in groups["65_previously_reviewed"] if not r["dup"]],
                "new_possible_overlap":[r for r in groups["65_previously_reviewed"] if r["dup"]],
                "ulitau":groups["Ulitau_only"]}
    counts=[]
    for component, data in components.items():
        for p,bb in (("B1-3",{1,2,3}),("B4-7",{4,5,6,7}),("B8",{8})):
            g=[r for r in data if r["country"] in SCOPE and r["bin"] in bb]
            mt=[r for r in g if known_mt(r["mt"])]
            ys=[r for r in g if r["sex"]=="M" and known_y(r["y"])]
            pairs=[r for r in ys if known_mt(r["mt"])]
            paired_mt=sum(r["mt"] in MT8 for r in pairs)
            paired_y=sum(r["y"] in Y5 for r in pairs)
            paired_y4=sum(r["y"] in Y4 for r in pairs)
            counts.append(dict(component=component,period=p,n=len(g),mt_calls=len(mt),
                mt8=sum(r["mt"] in MT8 for r in mt),y_calls=len(ys),
                y_R1a_R1b=sum(r["ysub"] in {"R1a","R1b"} for r in ys),
                paired=len(pairs),paired_mt8=paired_mt,paired_y5=paired_y,paired_y4=paired_y4))
    writecsv(a.out/"ulitau_component_counts.csv",counts)
    writecsv(a.out/"ulitau_sensitivity.csv",list(summarize(counts)))
    report=dict(plan_commit=PLAN,aadr_sha256=SOURCE_SHA,historical_workbook_sha256=SUPP_SHA,
        ulitau_input_sha256=hashlib.sha256(a.ulitau.read_bytes()).hexdigest(),global_annotation_rows=len(raw),
        regional_all_representations=len(regional_all),region_positive_bp_representations=len(country_rows),region_people=len(catalogue),
        baseline_in_date_window=len(base),study_entries_including_updates=len(events),total_distinct_rows_reviewed=len(people),
        newly_verified_previously_indexed_in_window=len(groups["Ulitau_only"]),new_prospective_validation_people=None,
        validation_status="no independently eligible out-of-discovery series identified with adequate time/site support; estimate unavailable")
    (a.out/"cohort_manifest.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


def site_synonyms(site):
    aliases={"Alasha Khan":("alasha","alacha"),"Joshi":("joshi","jochi","zh os hi","zhoshy","juchi","dzhuchi"),
             "Ayakkamir":("ayakkamir","ayak-kamir","ajaqqamyr","ayakkamyr","ayakkhamyr"),
             "Bolghan Ana":("bolghan","bolgan","bolgana","bulghin","bulgan ana")}
    return aliases[site]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("repo","aadr","historical-package","ghalichi","berel","ulitau","birlik-overlaps","out"):
        p.add_argument("--"+opt,type=Path,required=True)
    run(p.parse_args())
