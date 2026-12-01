"""Audit published maternal calls for existing AADR identities; never overwrite the frozen table."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import re

from build import mt_levels, read_rows, unique, write_rows

HERE = Path(__file__).resolve().parent
BEREL_SHA = "ca2e2fdc63252e328d9b4b793146e83b227a6cc773b2050b9dea2ea0de8490ed"
BEREL_URL = "https://github.com/poseidon-framework/community-archive/blob/e1a33e6ceb6ec138df4864c065c9187da26ded2e/2025_GnecchiRuscone_CarpathianBasinHunPeriod/2025_GnecchiRuscone_CarpathianBasinHunPeriod.janno"
BOZ_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC13683032/#Tab2"
# Final article HTML, Table 2, not the initial reference-PDF extraction.
# The left column preserves spelling printed by the authors. BB.K.4 and BB.K8
# are outside the frozen AADR identities and are audited separately.
BOZ_TABLE2 = (
    ("BB.K.1","C4a1a3d",54),("BB.Obj.2","U4a",46),("BB.K.4","U5a1a1",7),
    ("BB.K.6","HV6",44),("BB.K8","C4a1a",9),("BB.K9","U5a1",22),
    ("BB.K10.1","U2e2",29),("BB.K10.2","HV6",1.5),("BB.K11","U4b1a4",88),
    ("BB.K12","K2a5b",46),("BB.K14","U2e2a1d",45),("BB.K15","U5a1a1",50),
)


def punctuation_key(s):
    return re.sub(r"[^A-Za-z0-9]","",s).upper()


def build_crosswalk(frozen, janno):
    data = janno.read_bytes()
    if hashlib.sha256(data).hexdigest() != BEREL_SHA:
        raise ValueError("Unexpected Poseidon package SHA-256; expected published 1.0.1 annotation")
    here = {punctuation_key(r["individual_id"]):r for r in frozen}
    if len(here) != len(frozen):
        raise ValueError("Punctuation-normalized AADR IDs are ambiguous")
    out=[]
    def add(individual,call,publication,doi,url,verification,eligible,note,expected_study):
        f = here[punctuation_key(individual)]
        if f["mt_reported"] or f["publication"]!=expected_study:
            raise ValueError(f"{individual}: AADR has an existing mt call or mismatched publication")
        out.append({"project_record_id":f["project_record_id"],"individual_id":f["individual_id"],
                    "publication_key":publication,"mt_aadr_reported":f["mt_reported"],
                    "mt_publication_reported":call,"mt_macro":mt_levels(call)[0],
                    "source_locator":url,"source_doi":doi,"verification_status":verification,
                    "primary_sensitivity_eligible":eligible,"qc_note":note})

    for source_id,call,coverage in BOZ_TABLE2:
        if punctuation_key(source_id) not in here:
            if source_id not in {"BB.K.4","BB.K8"}:
                raise ValueError(f"Unexpected unmatched publication ID: {source_id}")
            continue
        note = f"Table 2 mtDNA coverage {coverage}x"
        if coverage<2:
            note += "; publication also excluded from genome-wide analyses after low coverage/contamination"
        add(source_id,call,"Rymbekova2026","10.1038/s41598-026-62891-8",
            BOZ_URL,"primary_article_table_2",coverage>=2,note,
            "RymbekovaKuhlwilmBioRxiv2025")
    berel = [r for r in frozen if r["publication"]=="Gnecchi-RusconeHofmanováPNAS2025"]
    deposited=unique(read_rows(data,delimiter="\t"),"Poseidon_ID")
    for f in berel:
        r=deposited[f["individual_id"]]
        sex_disagreement = f["molecular_sex"] in {"F","M"} and f["molecular_sex"]!=r["Genetic_Sex"]
        if r["Country_ISO"]!="KZ" or r["Site"]!="Berel" or sex_disagreement:
            raise ValueError(f"Cross-source metadata changed: {f['individual_id']}")
        add(r["Poseidon_ID"],r["MT_Haplogroup"],"GnecchiRuscone2025","10.1073/pnas.2418485122",
            BEREL_URL,"author_deposited_poseidon_v1.0.1",True,
            "mt assignment in author-linked Janno; independent journal-workbook comparison not asserted",
            "Gnecchi-RusconeHofmanováPNAS2025")
    unique(out,"project_record_id")
    if len(out)!=22 or sum(r["primary_sensitivity_eligible"] for r in out)!=21:
        raise ValueError("Unexpected count of publication marker enrichments")
    return sorted(out,key=lambda r:r["project_record_id"])


def profiles(rows, calls):
    sites=defaultdict(Counter)
    for r in rows:
        call=calls.get(r["project_record_id"],r["mt_reported"])
        if call:
            sites[r["analysis_bin"],r["site_key"]][mt_levels(call)[0]]+=1
    period = defaultdict(list)
    for (interval,site),counts in sites.items():
        period[interval].append({k:n/sum(counts.values()) for k,n in counts.items()})
    p={}
    for interval,profiles_ in period.items():
        categories=set().union(*(v.keys() for v in profiles_))
        p[interval]={k:sum(v.get(k,0) for v in profiles_)/len(profiles_) for k in categories}
    return p, {k:len(v) for k,v in period.items()}


def summarize(rows,cross):
    scenarios={
        "frozen_aadr": [],
        "boz_article_qc": [r for r in cross if r["publication_key"]=="Rymbekova2026" and r["primary_sensitivity_eligible"]],
        "boz_and_berel_qc": [r for r in cross if r["primary_sensitivity_eligible"]],
        "all_22_reported": cross,
    }
    baseline,n_sites0=profiles(rows,{})
    result=[]
    for scenario,add in scenarios.items():
        change={r["project_record_id"]:r["mt_publication_reported"] for r in add}
        pr,n_sites=profiles(rows,change)
        for interval in sorted(pr):
            subset=[r for r in rows if r["analysis_bin"]==interval]
            categories=sorted(set(pr[interval])|set(baseline[interval]))
            deltas={k:pr[interval].get(k,0)-baseline[interval].get(k,0) for k in categories}
            biggest=max(categories,key=lambda k:abs(deltas[k]))
            result.append({"scenario":scenario,"analysis_bin":interval,
                "n_people":len(subset),"n_mt_called":sum(bool(change.get(r["project_record_id"],r["mt_reported"])) for r in subset),
                "n_calls_added":sum(r["project_record_id"] in change for r in subset),"n_sites":n_sites[interval],
                "n_sites_frozen":n_sites0[interval],"tv_from_frozen":f"{sum(abs(d) for d in deltas.values())/2:.9f}",
                "largest_changed_macro":biggest if any(deltas.values()) else "",
                "largest_signed_change_pp":f"{100*deltas[biggest]:.6f}"})
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--berel-janno",type=Path,required=True)
    p.add_argument("--source",type=Path,default=HERE/"results/source_lineages.csv")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    with a.source.open(encoding="utf-8",newline="") as f:
        source=list(csv.DictReader(f))
    cross=build_crosswalk(source,a.berel_janno)
    a.out.mkdir(parents=True,exist_ok=True)
    write_rows(a.out/"mt_publication_crosswalk.csv",cross)
    write_rows(a.out/"mt_enrichment_by_period.csv",summarize(source,cross))
